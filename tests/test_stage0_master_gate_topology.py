#!/usr/bin/env python3
"""
End-to-End CI Regression Suite for Read-Only Shadow-Mode Master Stage-0 Gate Topology (DEC-150).

Covers:
  1. Static topology integrity, DAG acyclicity, disk paths, and release-wide gate, graveyard and arm totals.
  2. Pure-stdlib / zero-assert / zero-wetlab_contract AST enforcement + -B vs -O -B byte determinism.
  3. Live end-to-end cross-gate handoff tests wired to real companion verifiers:
       - GATE-45 (verify_iip0068) -> GATE-36 (verify_iip0057) & Shadow Aggregator
       - GATE-39 (verify_iip0060) -> GATE-36 Cuff v2.0 & Shadow Aggregator
       - GATE-44 (verify_iip0067) -> GATE-31 (verify_iip0045) / P05 & Shadow Aggregator
  4. Adversarial bundle rejection: duplicate receipts, reordered invariance, interrupted/missing gates,
     cross-lot laundering, Design-A firewall (incl. whitespace & SA-FasL), Wave-6+ GATE-33 ban,
     DIAGNOSTIC_TRACE_ONLY & SYNTHETIC_FIXTURE scope non-promotion, and trackb_atg_triggered firewall.
  5. Provenance anchors for comparator notes IIP-0046 & IIP-0054 and SafeCell-2.0 canonical spec.
  6. CLI --check and --evaluate-release-bundle exit codes.
"""

from __future__ import annotations

import ast
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parent.parent
TOPO_PATH = ROOT / "data" / "protocols" / "stage0_master_gate_topology_v0.9.1.json"
SCRIPT_PATH = ROOT / "scripts" / "verify_stage0_master_gate_topology.py"
RECEIPT_PATH = ROOT / "data" / "extracted" / "stage0_master_gate_topology_verification_v0.9.1.json"


def _load_mod(rel_path: str, name: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / rel_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def test_01_ast_pure_stdlib_zero_assert_and_zero_wetlab_import() -> None:
    tree = ast.parse(SCRIPT_PATH.read_text(encoding="utf-8"), filename=str(SCRIPT_PATH))
    asserts = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
    assert asserts == [], f"Found forbidden ast.Assert nodes in {SCRIPT_PATH}: {len(asserts)}"

    allowed_stdlib = {
        "__future__", "argparse", "collections", "functools", "importlib", "hashlib", "json", "math", "pathlib", "re", "sys", "typing"
    }
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                top = alias.name.split(".")[0]
                assert top in allowed_stdlib, f"Unexpected non-stdlib import: {alias.name}"
                assert "wetlab_contract" not in alias.name
        elif isinstance(node, ast.ImportFrom):
            mod = (node.module or "").split(".")[0]
            assert mod in allowed_stdlib, f"Unexpected non-stdlib from-import: {node.module}"
            assert "wetlab_contract" not in (node.module or "")


def test_02_topology_integrity_release_totals_and_shadow_governance() -> None:
    mod = _load_mod("scripts/verify_stage0_master_gate_topology.py", "openislet_master_topo_t02")
    res = mod.verify_topology_integrity(ROOT)
    assert res["all_checks_passed"] is True, res["errors"]
    assert res["mode"] == "READ_ONLY_SHADOW_MODE"
    assert res["release_authorizing"] is False
    assert res["authority_scope"] == "SHADOW_DIAGNOSTIC_ONLY"
    assert res["live_odds_delta_pp"] == 0.0
    assert res["stage0_companion_gates_verified"] == 25
    assert res["frozen_core_gates_verified"] == 2
    assert res["reference_arms_verified"] == 6
    assert res["open_track_arms_verified"] == 6
    assert res["total_arms_verified"] == 12
    assert res["bidirectional_gate_coverage_verified"] is True
    assert res["bidirectional_arm_coverage_verified"] is True
    assert res["dag_verification"]["acyclic"] is True
    assert res["dag_verification"]["node_count"] == 27
    assert res["graveyard_totals_verified"] == {"grid": 10, "off_grid": 34, "total": 44}
    assert res["self_tests_all_passed"] is True and res["self_tests_total"] >= 38
    assert res["wetlab_contract_sha256"] == "6bb3955530f8f05d3b2e88f7a36c507804ddae2476dd1ebd685e39a945666de2"

    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))
    assert topo["release_wide_registry_invariants"]["safecell_2_0_canonical_architecture"] == "TBP::iCasp9 + B2M-/- CDK1::HSV-TK"
    notes = {n["iip_id"]: n for n in topo["provenance_linked_comparator_notes"]}
    assert notes["IIP-0046"]["execution_status"] == "HELD_NON_EXECUTABLE_COMPARATOR_NOTE"
    assert notes["IIP-0054"]["execution_status"] == "PROSE_COMPARATOR_NOTE_PENDING_STAGE0_BENCH"


def test_03_b_and_ob_cli_determinism_and_bundle_cli(tmp_path: Path) -> None:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    r_b = subprocess.run(
        [sys.executable, "-B", str(SCRIPT_PATH), "--check"],
        cwd=str(ROOT), env=env, capture_output=True, text=True, check=False,
    )
    r_ob = subprocess.run(
        [sys.executable, "-O", "-B", str(SCRIPT_PATH), "--check"],
        cwd=str(ROOT), env=env, capture_output=True, text=True, check=False,
    )
    assert r_b.returncode == 0, r_b.stderr
    assert r_ob.returncode == 0, r_ob.stderr
    assert r_b.stdout == r_ob.stdout

    # CLI --evaluate-release-bundle on valid vs tampered bundle
    mod = _load_mod("scripts/verify_stage0_master_gate_topology.py", "openislet_master_topo_t03")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))
    req_a = mod.compute_required_gates(topo, arm_code="A", route_id="R1")["required_gates"]
    good_bundle = {
        "lot_id": "LOT-CLI-A-001",
        "arm_code": "A",
        "product_id": "ISLET1_DESIGN_A_V080_REF",
        "route_id": "R1",
        "optional_modules": [],
        "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": [mod._mk_gate_receipt(g, "LOT-CLI-A-001", "ISLET1_DESIGN_A_V080_REF") for g in req_a],
    }
    good_p = tmp_path / "good_bundle.json"
    good_p.write_text(json.dumps(good_bundle), encoding="utf-8")
    rc_ok = subprocess.run(
        [sys.executable, "-O", "-B", str(SCRIPT_PATH), "--evaluate-release-bundle", str(good_p)],
        cwd=str(ROOT), env=env, capture_output=True, text=True, check=False,
    )
    assert rc_ok.returncode == 0, rc_ok.stderr
    parsed_ok = json.loads(rc_ok.stdout)
    assert parsed_ok["shadow_bundle_consistent"] is True
    assert parsed_ok["release_authorizing"] is False
    assert parsed_ok["authority_scope"] == "SHADOW_DIAGNOSTIC_ONLY"

    bad_bundle = dict(good_bundle, optional_modules=["SHIELD"])
    bad_p = tmp_path / "bad_bundle.json"
    bad_p.write_text(json.dumps(bad_bundle), encoding="utf-8")
    rc_bad = subprocess.run(
        [sys.executable, "-O", "-B", str(SCRIPT_PATH), "--evaluate-release-bundle", str(bad_p)],
        cwd=str(ROOT), env=env, capture_output=True, text=True, check=False,
    )
    assert rc_bad.returncode == 2
    parsed_bad = json.loads(rc_bad.stdout)
    assert parsed_bad["shadow_bundle_consistent"] is False
    assert any("FORBIDDEN_MODULE_ON_ARM_A" in v for v in parsed_bad["hard_violations"])


def test_04_live_end_to_end_cross_gate_handoffs() -> None:
    """
    Exercise real producer outputs from GATE-45 (verify_iip0068), GATE-39 (verify_iip0060),
    and GATE-44 (verify_iip0067) fed through the shadow topology evaluator.
    """
    topo_mod = _load_mod("scripts/verify_stage0_master_gate_topology.py", "openislet_master_topo_t04")
    v68 = _load_mod("scripts/verify_iip0068_gate32_parta_stratified_and_gate36_bridge.py", "openislet_v68_handoff_t04")
    v60 = _load_mod("scripts/verify_iip0060_cuff_stratum_coverage_gate.py", "openislet_v60_handoff_t04")
    v67 = _load_mod("scripts/verify_iip0067_po2_excursion_cadence_gate.py", "openislet_v67_handoff_t04")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))

    # (a) Live GATE-45 producer -> export_gate36_live_gate32_record -> Shadow Aggregator
    obs45 = v68.build_reference_passing_gate45_observation()
    lot_b = "LOT-HANDOFF-B-001"
    pid_b = "ISLET1_DESIGN_B_V090"
    obs45["assay_identity"] = {
        "record_id": "G45-REC-HANDOFF-001",
        "lot_id": lot_b,
        "product_id": pid_b,
        "bank_id": "BANK-B-001",
        "bank_origin": "allogeneic_hiPSC",
        "construct_manifest_sha256": "a" * 64,
        "canonical_arm_manifest_sha256": topo_mod._sha256_file(ROOT / "data/protocols/wave6_canonical_arm_manifest.json"),
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
    }
    res45 = v68.evaluate_gate45_stratified_debris_and_bridge(obs45)
    assert res45["verdict"] == "PASS_GATE_45_STRATIFIED_DEBRIS_RECALL_AND_BRIDGE"
    assert res45["trackb_atg_triggered"] is False
    exported45 = v68.export_gate36_live_gate32_record(res45)
    assert exported45 is not None
    assert exported45["producer_gate_id"] == "GATE-45"
    assert exported45["part_a_on_target_unblocked_u95"] <= 0.30
    assert exported45["trackb_atg_triggered"] is False
    # Test direct adaptation of exported45 WITHOUT manually injecting gate_id
    adapted45 = topo_mod.adapt_gate_envelope(exported45, topo)
    assert adapted45["gate_id"] == "GATE-45"
    assert adapted45["decision_passes"] is True
    assert adapted45["primary_digest_valid_hex64"] is True
    assert adapted45["scope_violations"] == []
    assert adapted45["release_authorizing"] is False

    # (b) Live GATE-39 producer -> Shadow Aggregator
    side39 = json.loads((ROOT / "data/protocols/iip0060_cuff_stratum_coverage_side_contract_v0.9.0.json").read_text(encoding="utf-8"))
    titers = [540.0 + 30.0 * i for i in range(8)] + [1050.0, 1250.0, 1600.0, 2400.0]
    obs39 = {
        "product_id": pid_b,
        "lot_id": lot_b,
        "assembled_device_lot_scope": "DEV-SCOPE-B-001",
        "cuff_present": True,
        "cuff_bioconjugation_arm": "CUFF_V2_ACELLULAR_SCR1_THBD_CD200",
        "streptavidin_free_cuff_verified": True,
        "streptavidin_free_verification_evidence": {
            "residual_sa_ng_per_cm2": 0.0,
            "assay_receipt_sha256": "b" * 64,
        },
        "stratum_batch_receipts": [
            {
                "cuff_serum_challenge_stratum": "NORMAL_DONOR_SERA",
                "lot_id": lot_b,
                "assembled_device_lot_scope": "DEV-SCOPE-B-001",
                "single_stratum_status": v60.CLEARED_STATUS,
                "obs_cuff_serum_donor_count": 12,
                "obs_cuff_serum_failing_donor_count": 0,
            },
            {
                "cuff_serum_challenge_stratum": "HIGH_ANTI_PEG_IGG_GT_500NG_ML",
                "lot_id": lot_b,
                "assembled_device_lot_scope": "DEV-SCOPE-B-001",
                "single_stratum_status": v60.CLEARED_STATUS,
                "obs_cuff_serum_donor_count": 12,
                "obs_cuff_serum_failing_donor_count": 0,
                "donor_anti_peg_igg_ng_ml": titers,
                "anti_peg_donors_ge_1000ng_ml": 4,
            },
        ],
    }
    res39 = v60.evaluate_gate39_cuff_coverage(obs39, side39)
    assert res39["pass"] is True, res39
    rec39 = {
        "gate_id": "GATE-39",
        "lot_id": lot_b,
        "product_id": pid_b,
        "decision": res39["verdict"],
        "cuff_present": True,
        "authority_scope": "COMPONENT_QUALIFICATION_ONLY",
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
        "observation_sha256": topo_mod._sha256_bytes(topo_mod._canonical_json(res39).encode("utf-8")),
    }
    adapted39 = topo_mod.adapt_gate_envelope(rec39, topo)
    assert adapted39["decision_passes"] is True and adapted39["scope_violations"] == [] and adapted39["release_authorizing"] is False

    # (c) Live GATE-44 producer with co-check=True vs co-check=False (DIAGNOSTIC_TRACE_ONLY)
    obs44 = {**v67.build_reference_passing_gate44_lot(), "design_family": "A"}
    res44_full = v67.evaluate_gate44_po2_excursion_cadence(obs44, run_gate31_co_check=True)
    assert res44_full["holds"] == ["HOLD_GATE31_MEASURED_GEOMETRY_SOP_UNRATIFIED"]
    assert res44_full["release_authorizing"] is False
    res44_diag = v67.evaluate_gate44_po2_excursion_cadence(obs44, run_gate31_co_check=False)
    assert res44_diag["verdict"] == "PASS_GATE_44_DIAGNOSTIC_TRACE_ONLY"
    assert res44_diag["release_authorizing"] is False
    assert res44_diag["component_scope"] == "DIAGNOSTIC_TRACE_ONLY"

    # (c-1) Preserve both producer outputs in the same archived-lot test envelope.
    v45 = _load_mod("scripts/verify_iip0045_cao2_coupled_gate31.py", "openislet_v45_handoff_t04")
    req_a = topo_mod.compute_required_gates(topo, arm_code="A", route_id="R1")["required_gates"]
    lot_a = obs44["lot_id"]
    historical = v45.evaluate_gate31_coupled_cao2_lot(v45._reference_passing_lot_fixture())
    assert historical["component_qualification_passed"] is False
    assert historical["release_authorizing"] is False
    # A baseline component result cannot replace the stricter DEC-134 co-check.
    assert topo_mod.adapt_gate_envelope(historical, topo)["decision_passes"] is False
    # Even an old-style passing claim cannot omit the DEC-134 scope.
    legacy = topo_mod.adapt_gate_envelope({
        **historical, "verdict": "PASS_GATE_31_COUPLED_CAO2_LOT", "exit_code": 0,
        "component_qualification_passed": True, "holds": [],
    }, topo)
    assert "GATE-31: DEC134_COMPONENT_QUALIFICATION_NOT_CONFIRMED" in legacy["scope_violations"]
    for arm in ("A", "X"):
        obs = {**obs44, "design_family": arm}
        result31 = v45.evaluate_gate31_stage0_release_dec134(obs)
        result44 = v67.evaluate_gate44_po2_excursion_cadence(obs)
        co = result44["diagnostics"]["gate31_dec134_co_check"]
        assert result31["component_qualification_passed"] is co["component_qualification_passed"] is False
        assert co["holds"] == [v45.GEOMETRY_HOLD]
        assert result31["release_authorizing"] is co["release_authorizing"] is False
        assert result31["authority_scope"] == co["authority_scope"] == "COMPONENT_QUALIFICATION_ONLY"
        assert result44["release_authorizing"] is False
        plan = topo_mod.compute_required_gates(topo, arm_code=arm, route_id="R1")
        pid = plan["product_id"]
        records = [
            topo_mod._mk_gate_receipt(g, lot_a, pid)
            for g in plan["required_gates"] if g not in {"GATE-31", "GATE-44"}
        ]
        for result in (result31, result44):
            records.append({
                **result, "lot_id": lot_a, "product_id": pid, "bank_id": f"BANK-{pid[:12]}",
                "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
                "observation_sha256": topo_mod._sha256_bytes(topo_mod._canonical_json(result).encode("utf-8")),
            })
        ev = topo_mod.evaluate_release_bundle(
            {"lot_id": lot_a, "arm_code": arm, "product_id": pid, "route_id": "R1", "bank_id": f"BANK-{pid[:12]}", "gate_receipts": records},
            topo,
        )
        assert ev["shadow_bundle_consistent"] is False, ev
        assert "GATE44_DIAGNOSTICS_COCHECK_COMPONENT_NOT_QUALIFIED" in ev["hard_violations"]
        assert ev["authority_scope"] == "SHADOW_DIAGNOSTIC_ONLY"
        assert ev["release_authorizing"] is False
        assert ev["live_odds_delta_pp"] == 0.0

    # (c-2) Diagnostic-only verify_iip0067 GATE-44 receipt rejected
    recs_a_diag = [topo_mod._mk_gate_receipt(g, lot_a, "ISLET1_DESIGN_A_V080_REF") for g in req_a if g != "GATE-44"]
    recs_a_diag.append({
        **res44_diag,
        "lot_id": lot_a,
        "product_id": "ISLET1_DESIGN_A_V080_REF",
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
        "observation_sha256": topo_mod._sha256_bytes(topo_mod._canonical_json(res44_diag).encode("utf-8")),
    })
    ev_diag = topo_mod.evaluate_release_bundle(
        {"lot_id": lot_a, "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": recs_a_diag},
        topo,
    )
    assert ev_diag["shadow_bundle_consistent"] is False
    assert any("GATE44_DIAGNOSTIC_TRACE_ONLY" in v for v in ev_diag["hard_violations"])
    assert any("GATE44_COCHECK_SKIPPED" in v for v in ev_diag["hard_violations"])


def test_05_non_finite_json_and_design_d_autologous_caveat() -> None:
    topo_mod = _load_mod("scripts/verify_stage0_master_gate_topology.py", "openislet_master_topo_t05")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))
    with pytest.raises(ValueError, match="non-finite"):
        topo_mod.evaluate_release_bundle({"lot_id": "L1", "bad": float("nan")}, topo)
    with pytest.raises(ValueError, match="integer magnitude"):
        topo_mod.evaluate_release_bundle({"lot_id": "L1", "huge": 10 ** 400}, topo)
    assert "B2M-/- CIITA-/-" in topo["arm_applicability_matrix"]["D"]["autologous_debris_scope_caveat"]


def test_06_red_team_adversarial_regressions_topology_and_registry() -> None:
    topo_mod = _load_mod("scripts/verify_stage0_master_gate_topology.py", "openislet_master_topo_t06")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))

    # Exact declined IIPs and IIP-0047 ceiling parity
    declined = {d["iip_id"] for d in topo["community_iip_provenance_registry"]["declined_iips"]}
    assert declined == {"IIP-0013", "IIP-0014", "IIP-0052", "IIP-0053"}
    notes = {n["iip_id"]: n for n in topo["provenance_linked_comparator_notes"]}
    assert "385,784" in notes["IIP-0047"]["safety_referrals"][0]

    # Arm A v0.9.0 candidate requires GATE-34; Arm B R1 requires NO CaO2 (GATE-31/GATE-44)
    req_a_v090 = topo_mod.compute_required_gates(
        topo, arm_code="A", route_id="R1", product_id="ISLET1_DESIGN_A_V090_TBP_CANDIDATE"
    )["required_gates"]
    assert "GATE-34" in req_a_v090
    req_b_r1 = topo_mod.compute_required_gates(topo, arm_code="B", route_id="R1")["required_gates"]
    assert "GATE-31" not in req_b_r1 and "GATE-44" not in req_b_r1

    # Non-list optional_modules on Design A rejected
    req_a = topo_mod.compute_required_gates(topo, arm_code="A", route_id="R1")["required_gates"]
    recs_a = [topo_mod._mk_gate_receipt(g, "LOT-ADV-1", "ISLET1_DESIGN_A_V080_REF") for g in req_a]
    ev_str = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-ADV-1", "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "optional_modules": "CUFF_V2", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": recs_a},
        topo,
    )
    assert ev_str["shadow_bundle_consistent"] is False
    assert any("INVALID_OPTIONAL_MODULES_TYPE" in v for v in ev_str["hard_violations"])

    # Evil bundle with zero-SHA, missing product_id/tier, contradictory verdict/pass, BANK_QUALIFICATION_ONLY release_authorizing=True
    evil = [topo_mod._mk_gate_receipt(g, "LOT-ADV-2", "ISLET1_DESIGN_A_V080_REF") for g in req_a]
    evil[0].pop("evidence_tier")
    evil[0].pop("product_id")
    evil[0]["archive_sha256"] = "0" * 64
    evil[0]["authority_scope"] = "BANK_QUALIFICATION_ONLY"
    evil[0]["release_authorizing"] = True
    evil[0]["verdict"] = "FAIL_HARD_STOP"
    evil[0]["pass"] = False
    ev_evil = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-ADV-2", "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": evil},
        topo,
    )
    assert ev_evil["shadow_bundle_consistent"] is False
    assert any("MISSING_PRODUCT_ID" in v for v in ev_evil["hard_violations"])
    assert any("MISSING_OR_INVALID_HEX64_DIGEST" in v for v in ev_evil["hard_violations"])
    assert any("SCOPE_PROMOTION_BLOCKED" in v for v in ev_evil["hard_violations"])
    assert any("CONTRADICTORY_DECISION_FIELDS" in v for v in ev_evil["hard_violations"])
    assert any("NON_CLINICAL_OR_UNSPECIFIED_EVIDENCE_TIER" in h for h in ev_evil["hold_reasons"])


def _mk_clean_bundle(topo_mod, topo, arm: str, pid: str, route: str, mods: list[str], lot: str) -> dict:
    req = topo_mod.compute_required_gates(topo, arm_code=arm, route_id=route, optional_modules=mods)["required_gates"]
    recs = [topo_mod._mk_gate_receipt(g, lot, pid) for g in req]
    by_g = {r["gate_id"]: r for r in recs}
    for dg in ("GATE-36", "GATE-42"):
        if dg in by_g and "GATE-45" in by_g:
            by_g[dg]["live_gate32_debris_recall_record"] = {
                "producer_gate_id": "GATE-45",
                "lot_id": lot,
                "product_id": pid,
                "decision": "PASS_DEBRIS_RECALL_FULL_CREDIT",
                "part_a_on_target_unblocked_u95": by_g["GATE-45"]["part_a_on_target_unblocked_u95"],
                "trackb_atg_triggered": False,
                "enrollment_roster_sha256": by_g["GATE-45"]["enrollment_roster_sha256"],
                "source_observation_sha256": by_g["GATE-45"]["source_observation_sha256"],
                "authority_scope": "CLINICAL_LOT_RELEASE",
                "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
            }
        if dg in by_g and "GATE-39" in by_g:
            by_g[dg]["gate39_cuff_stratum_coverage_record"] = {
                "lot_id": lot,
                "product_id": pid,
                "verdict": "PASS_GATE39_CUFF_STRATUM_COVERAGE",
                "cuff_present": True,
                "streptavidin_free_cuff_verified": True,
                "observation_sha256": by_g["GATE-39"]["archive_sha256"],
                "authority_scope": "COMPONENT_QUALIFICATION_ONLY",
                "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
            }
    return {
        "lot_id": lot,
        "arm_code": arm,
        "product_id": pid,
        "route_id": route,
        "optional_modules": list(mods),
        "bank_id": f"BANK-{pid[:12]}", "gate_receipts": recs,
    }


def test_07_stage1_redteam_high03_high04_high05_high07_high08_high12_high13_high14() -> None:
    topo_mod = _load_mod("scripts/verify_stage0_master_gate_topology.py", "openislet_master_topo_t07")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))

    # HIGH-03: Conflicting Cuff status aliases must NEVER overwrite FAIL with PASS
    rec_cuff_conflict = topo_mod._mk_gate_receipt("GATE-39", "LOT-H03", "ISLET1_DESIGN_B_V090")
    rec_cuff_conflict.pop("decision", None)
    rec_cuff_conflict["cuff_humoral_and_safety_status"] = "FAIL_CUFF_COMPLEMENT"
    rec_cuff_conflict["cuff_humoral_and_hepatocyte_gate_status"] = "PASS_GATE39"
    ad_h03 = topo_mod.adapt_gate_envelope(rec_cuff_conflict, topo)
    assert ad_h03["decision_passes"] is False
    assert any("CONFLICTING_ALIAS_KEYS_CUFF_STATUS" in v for v in ad_h03["scope_violations"])

    # HIGH-04: Non-release gate (GATE-39 / GATE-30 / GENOMIC-QC-GY006 / GATE-43) cannot self-promote
    for non_rel_gid in ("GATE-39", "GATE-30", "GENOMIC-QC-GY006", "GATE-43"):
        rec_promo = topo_mod._mk_gate_receipt(
            non_rel_gid,
            "LOT-H04",
            "ISLET1_DESIGN_B_V090",
            scope="CLINICAL_LOT_RELEASE",
            extra={"release_authorizing": True},
        )
        ad_h04 = topo_mod.adapt_gate_envelope(rec_promo, topo)
        assert any("SCOPE_PROMOTION_BLOCKED" in v for v in ad_h04["scope_violations"]), non_rel_gid

    # HIGH-05: GATE-44 truthiness bypass (run_gate31_co_check=True with omitted/None/string gate31_co_check_passed)
    for bad_g44_patch in (
        {"gate31_co_check_executed": None, "gate31_co_check_passed": None, "run_gate31_co_check": True},
        {"gate31_co_check_executed": True, "gate31_co_check_passed": "YES"},
        {"gate31_co_check_executed": True, "gate31_co_check_passed": None},
    ):
        b = _mk_clean_bundle(topo_mod, topo, "A", "ISLET1_DESIGN_A_V080_REF", "R1", [], "LOT-H05")
        for r in b["gate_receipts"]:
            if r["gate_id"] == "GATE-44":
                r.pop("gate31_co_check_executed", None)
                r.pop("gate31_co_check_passed", None)
                for k, v in bad_g44_patch.items():
                    if v is not None:
                        r[k] = v
        ev = topo_mod.evaluate_release_bundle(b, topo)
        assert ev["shadow_bundle_consistent"] is False
        assert any("GATE44_COCHECK_SKIPPED" in v for v in ev["hard_violations"])

    # HIGH-07: Conflicting top-level vs nested source_assay_identity / assay_identity rejected
    rec_h07 = topo_mod._mk_gate_receipt(
        "GATE-34",
        "LOT-GOOD",
        "ISLET1_DESIGN_B_V090",
        extra={
            "source_assay_identity": {"lot_id": "LOT-EVIL", "product_id": "ISLET1_DESIGN_X_V090", "bank_id": "BANK-EVIL"},
            "assay_identity": {"lot_id": "LOT-GOOD", "product_id": "ISLET1_DESIGN_B_V090"},
        },
    )
    ad_h07 = topo_mod.adapt_gate_envelope(rec_h07, topo)
    assert any("CONFLICTING_LOT_ID_ACROSS_IDENTITY_BLOCKS" in v for v in ad_h07["scope_violations"])
    assert any("CONFLICTING_PRODUCT_ID_ACROSS_IDENTITY_BLOCKS" in v for v in ad_h07["scope_violations"])
    assert any("CONFLICTING_BANK_ID_ACROSS_IDENTITY_BLOCKS" in v for v in ad_h07["scope_violations"])

    # HIGH-08: Lowercase diagnostic_trace_only AND non-string decision=False paired with status="PASS"
    rec_lc = topo_mod._mk_gate_receipt("GATE-44", "LOT-H08", "ISLET1_DESIGN_A_V080_REF", scope="diagnostic_trace_only")
    ad_lc = topo_mod.adapt_gate_envelope(rec_lc, topo)
    assert ad_lc["is_diagnostic_only"] is True
    assert any("NON_CANONICAL_SCOPE_CASING_REJECTED" in v for v in ad_lc["scope_violations"])

    rec_non_str = topo_mod._mk_gate_receipt("GATE-34", "LOT-H08B", "ISLET1_DESIGN_B_V090")
    rec_non_str["decision"] = False
    rec_non_str["status"] = "PASS"
    ad_ns = topo_mod.adapt_gate_envelope(rec_non_str, topo)
    assert ad_ns["decision_passes"] is False
    assert any("INVALID_DECISION_FIELD_TYPE" in v for v in ad_ns["scope_violations"])

    # HIGH-12: promotion_authorized=True on non-release/declared non-release, physical_qualification_complete=False, modeled_qualification_only=True
    rec_pa = topo_mod._mk_gate_receipt("GATE-39", "LOT-H12A", "ISLET1_DESIGN_B_V090", extra={"promotion_authorized": True})
    ad_pa = topo_mod.adapt_gate_envelope(rec_pa, topo)
    assert any("PROMOTION_AUTHORIZED_BLOCKED" in v for v in ad_pa["scope_violations"])

    rec_pa_badtype = topo_mod._mk_gate_receipt("GATE-34", "LOT-H12B", "ISLET1_DESIGN_B_V090", extra={"promotion_authorized": "yes"})
    assert any("promotion_authorized must be strict bool" in v for v in topo_mod.adapt_gate_envelope(rec_pa_badtype, topo)["scope_violations"])

    rec_pqc = topo_mod._mk_gate_receipt("GATE-0V", "LOT-H12C", "ISLET1_DESIGN_B_V090", extra={"physical_qualification_complete": False})
    assert any("PHYSICAL_QUALIFICATION_INCOMPLETE_BLOCKED" in v for v in topo_mod.adapt_gate_envelope(rec_pqc, topo)["scope_violations"])

    rec_mqo = topo_mod._mk_gate_receipt("GATE-34", "LOT-H12D", "ISLET1_DESIGN_B_V090", extra={"modeled_qualification_only": True})
    assert any("MODELED_QUALIFICATION_ONLY_BLOCKED" in v for v in topo_mod.adapt_gate_envelope(rec_mqo, topo)["scope_violations"])

    # HIGH-13: Conflicting gate_id vs gate_source (GATE-33 masquerading as GATE-34), whitespace-padded gate_id, GATE-45 omitted producer_gate_id
    with pytest.raises(ValueError, match="Conflicting gate identifiers"):
        topo_mod.adapt_gate_envelope(
            topo_mod._mk_gate_receipt("GATE-34", "LOT-H13", "ISLET1_DESIGN_B_V090", extra={"gate_source": "GATE-33"}),
            topo,
        )
    with pytest.raises(ValueError, match="Whitespace-padded"):
        topo_mod.adapt_gate_envelope(
            {**topo_mod._mk_gate_receipt("GATE-34", "LOT-H13", "ISLET1_DESIGN_B_V090"), "gate_id": " GATE-34 "},
            topo,
        )
    b_g45_no_prod = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["SHIELD"], "LOT-H13B")
    for r in b_g45_no_prod["gate_receipts"]:
        if r["gate_id"] == "GATE-45":
            r.pop("producer_gate_id", None)
    ev_g45_np = topo_mod.evaluate_release_bundle(b_g45_no_prod, topo)
    assert ev_g45_np["shadow_bundle_consistent"] is False
    assert any("GATE45_PRODUCER_ID_MISMATCH" in v for v in ev_g45_np["hard_violations"])

    # HIGH-14: GATE-38 wraps_or_supersedes == [] (Gate 0A ISR, NOT GATE-5)
    g38 = next(g for g in topo["gates"] if g["gate_id"] == "GATE-38")
    assert g38["wraps_or_supersedes"] == []
    assert "Gate 0A" in g38.get("upstream_blueprint_gate_provenance", "")


def test_08_stage1_redteam_high06_high10_high11_and_mediums() -> None:
    topo_mod = _load_mod("scripts/verify_stage0_master_gate_topology.py", "openislet_master_topo_t08")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))

    # HIGH-06: Failing/spoofed nested GATE-45 and GATE-39 on BOTH GATE-36 and GATE-42 rejected
    for dg in ("GATE-36", "GATE-42"):
        b_bad45 = _mk_clean_bundle(
            topo_mod, topo, "X", "ISLET1_DESIGN_X_V090", "R1", ["SHIELD", "CUFF_V2", "GY032_CHANNEL_C"], "LOT-H06A"
        )
        for r in b_bad45["gate_receipts"]:
            if r["gate_id"] == dg:
                r["live_gate32_debris_recall_record"]["decision"] = "HOLD_DEBRIS_RECALL_INSUFFICIENT"
                r["live_gate32_debris_recall_record"]["part_a_on_target_unblocked_u95"] = 0.75
                r["live_gate32_debris_recall_record"]["trackb_atg_triggered"] = True
                r["live_gate32_debris_recall_record"]["product_id"] = "ISLET1_DESIGN_B_V090"
        ev_bad45 = topo_mod.evaluate_release_bundle(b_bad45, topo)
        assert ev_bad45["shadow_bundle_consistent"] is False
        assert any(f"{dg}_HANDOFF_GATE45_VERDICT_NOT_PASSING" in v for v in ev_bad45["hard_violations"])
        assert any(f"{dg}_HANDOFF_GATE45_U95_OUT_OF_RANGE_OR_MISSING" in v for v in ev_bad45["hard_violations"])
        assert any(f"{dg}_HANDOFF_GATE45_TRACKB_ATG_FIREWALL_VIOLATION" in v for v in ev_bad45["hard_violations"])
        assert any(f"{dg}_HANDOFF_GATE45_PRODUCT_MISMATCH" in v for v in ev_bad45["hard_violations"])

        b_bad39 = _mk_clean_bundle(
            topo_mod, topo, "X", "ISLET1_DESIGN_X_V090", "R1", ["SHIELD", "CUFF_V2", "GY032_CHANNEL_C"], "LOT-H06B"
        )
        for r in b_bad39["gate_receipts"]:
            if r["gate_id"] == dg:
                r["gate39_cuff_stratum_coverage_record"]["verdict"] = "FAIL_GATE39_ANTI_PEG"
                r["gate39_cuff_stratum_coverage_record"]["cuff_present"] = False
                r["gate39_cuff_stratum_coverage_record"]["observation_sha256"] = "0" * 64
        ev_bad39 = topo_mod.evaluate_release_bundle(b_bad39, topo)
        assert ev_bad39["shadow_bundle_consistent"] is False
        assert any(f"{dg}_HANDOFF_GATE39_VERDICT_NOT_PASSING" in v for v in ev_bad39["hard_violations"])
        assert any(f"{dg}_HANDOFF_GATE39_CUFF_PRESENT_NOT_TRUE" in v for v in ev_bad39["hard_violations"])
        assert any(f"{dg}_HANDOFF_GATE39_INVALID_DIGEST_OBSERVATION_SHA256" in v for v in ev_bad39["hard_violations"])

    # HIGH-10: Omitting SHIELD/CUFF_V2 from optional_modules while smuggling GATE-36 with legacy GATE-32 & failing GATE-39
    b_smuggle = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", [], "LOT-H10")
    b_smuggle["gate_receipts"].append(
        topo_mod._mk_gate_receipt(
            "GATE-36",
            "LOT-H10",
            "ISLET1_DESIGN_B_V090",
            extra={
                "live_gate32_debris_recall_record": {
                    "producer_gate_id": "GATE-32",
                    "lot_id": "LOT-H10",
                    "product_id": "ISLET1_DESIGN_B_V090",
                    "decision": "PASS",
                    "part_a_on_target_unblocked_u95": 0.99,
                    "trackb_atg_triggered": True,
                    "source_observation_sha256": "a" * 64,
                    "enrollment_roster_sha256": "b" * 64,
                },
                "gate39_cuff_stratum_coverage_record": {
                    "lot_id": "LOT-H10",
                    "product_id": "ISLET1_DESIGN_B_V090",
                    "verdict": "FAIL_GATE39",
                    "cuff_present": False,
                    "observation_sha256": "c" * 64,
                },
            },
        )
    )
    ev_smug = topo_mod.evaluate_release_bundle(b_smuggle, topo)
    assert ev_smug["shadow_bundle_consistent"] is False
    assert any("UNDECLARED_OPTIONAL_MODULE_GATE_REJECTED: GATE-36" in v for v in ev_smug["hard_violations"])
    assert any("WRAPPED_GATE_BYPASS" in v for v in ev_smug["hard_violations"])
    assert any("GATE-36_HANDOFF_GATE45_U95_OUT_OF_RANGE_OR_MISSING" in v for v in ev_smug["hard_violations"])
    assert any("GATE-36_HANDOFF_GATE39_VERDICT_NOT_PASSING" in v for v in ev_smug["hard_violations"])

    # HIGH-11: trackb_atg_triggered=True rejected on GATE-30, GATE-36, GATE-37, GATE-42, and mandatory False on GATE-30
    for tb_gid in ("GATE-30", "GATE-36", "GATE-37", "GATE-42"):
        b_tb = _mk_clean_bundle(
            topo_mod, topo, "Z", "ISLET1_ARM_Z_ENSC_V090", "R4", ["SHIELD", "GY032_CHANNEL_C"], "LOT-H11"
        )
        for r in b_tb["gate_receipts"]:
            if r["gate_id"] == tb_gid:
                r["trackb_atg_triggered"] = True
        ev_tb = topo_mod.evaluate_release_bundle(b_tb, topo)
        assert ev_tb["shadow_bundle_consistent"] is False
        assert any(f"TRACKB_ATG_FIREWALL_VIOLATION_ON_{tb_gid}" in v for v in ev_tb["hard_violations"])

    b_g30_omit = _mk_clean_bundle(topo_mod, topo, "A", "ISLET1_DESIGN_A_V080_REF", "R1", [], "LOT-H11B")
    for r in b_g30_omit["gate_receipts"]:
        if r["gate_id"] == "GATE-30":
            r.pop("trackb_atg_triggered", None)
    ev_g30_omit = topo_mod.evaluate_release_bundle(b_g30_omit, topo)
    assert ev_g30_omit["shadow_bundle_consistent"] is False
    assert any("TRACKB_ATG_FIREWALL_VIOLATION_ON_GATE-30" in v for v in ev_g30_omit["hard_violations"])

    # MEDIUM-01: Canonical GATE-36-SHIELD / GATE-0V-KILL accepted; PENDING_LIVE_LEDGER rejected; JSON<->Python clinical scopes synced
    ad_g36s = topo_mod.adapt_gate_envelope(
        {
            "gate_source": "GATE-36-SHIELD",
            "lot_id": "LOT-M01",
            "product_id": "ISLET1_DESIGN_B_V090",
            "decision": "PASS_GATE_36_SHIELD",
            "authority_scope": "CLINICAL_LOT_RELEASE",
            "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
            "archive_sha256": "a" * 64,
        },
        topo,
    )
    assert ad_g36s["gate_id"] == "GATE-36" and ad_g36s["decision_passes"] is True and ad_g36s["scope_violations"] == []

    ad_g0vk = topo_mod.adapt_gate_envelope(
        {
            "gate_source": "GATE-0V-KILL",
            "lot_id": "LOT-M01",
            "product_id": "ISLET1_DESIGN_B_V090",
            "decision": "PASS_WHOLEGRAFT_LOT_RELEASE_SURROGATE",
            "authority_scope": "CLINICAL_LOT_RELEASE",
            "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
            "archive_sha256": "b" * 64,
        },
        topo,
    )
    assert ad_g0vk["gate_id"] == "GATE-0V" and ad_g0vk["decision_passes"] is True and ad_g0vk["scope_violations"] == []

    ad_pend = topo_mod.adapt_gate_envelope(
        topo_mod._mk_gate_receipt("GATE-40", "LOT-M01", "ISLET1_DESIGN_B_V090", decision="PASS_STAGE0_OFFLINE_VERIFIED_PENDING_LIVE_LEDGER"),
        topo,
    )
    assert ad_pend["decision_passes"] is False
    assert any("OFFLINE_PENDING_LIVE_LEDGER_CANNOT_AUTHORIZE_CLINICAL_RELEASE" in v for v in ad_pend["scope_violations"])
    assert set(topo["scope_non_promotion_rules"]["allowed_clinical_release_scopes"]) == set(topo_mod.CLINICAL_RELEASE_SCOPES)

    # MEDIUM-02: Whitespace-padded hex64 digest, nested IDs, arm_code, route_id rejected
    rec_ws_dig = topo_mod._mk_gate_receipt("GATE-34", "LOT-M02", "ISLET1_DESIGN_B_V090", extra={"archive_sha256": " " + "a" * 64})
    ad_ws_dig = topo_mod.adapt_gate_envelope(rec_ws_dig, topo)
    assert ad_ws_dig["primary_digest_valid_hex64"] is False
    assert any("INVALID_OR_ZERO_HEX64_DIGEST_ARCHIVE_SHA256" in v for v in ad_ws_dig["scope_violations"])

    rec_ws_nest = topo_mod._mk_gate_receipt(
        "GATE-34", "LOT-M02", "ISLET1_DESIGN_B_V090", extra={"source_assay_identity": {"lot_id": " LOT-M02 "}}
    )
    assert any("WHITESPACE_PADDED_LOT_ID_REJECTED" in v for v in topo_mod.adapt_gate_envelope(rec_ws_nest, topo)["scope_violations"])

    with pytest.raises(ValueError, match="Whitespace-padded arm_code"):
        topo_mod.compute_required_gates(topo, arm_code=" A ", route_id="R1")
    req_ws_rt = topo_mod.compute_required_gates(topo, arm_code="A", route_id=" R1 ")
    assert any("WHITESPACE_PADDED_ROUTE_ID_REJECTED" in v for v in req_ws_rt["violations"])

    # MEDIUM-06 & MEDIUM-10: Design A blocks GATE-42, GATE-43, GY032_CHANNEL_C; unknown product_id raises; omitted p05_lot_id/gate31_lot_id fails
    with pytest.raises(ValueError, match="Unknown product_id"):
        topo_mod.compute_required_gates(topo, arm_code="A", route_id="R1", product_id="ISLET1_UNKNOWN_FAKE")
    b_a_g42 = _mk_clean_bundle(topo_mod, topo, "A", "ISLET1_DESIGN_A_V080_REF", "R1", [], "LOT-M06")
    b_a_g42["gate_receipts"].append(topo_mod._mk_gate_receipt("GATE-42", "LOT-M06", "ISLET1_DESIGN_A_V080_REF"))
    b_a_g42["gate_receipts"].append(topo_mod._mk_gate_receipt("GATE-43", "LOT-M06", "ISLET1_DESIGN_A_V080_REF"))
    ev_a_g42 = topo_mod.evaluate_release_bundle(b_a_g42, topo)
    assert any("FORBIDDEN_GATE_FOR_ARM_A: GATE-42" in v for v in ev_a_g42["hard_violations"])
    assert any("FORBIDDEN_GATE_FOR_ARM_A: GATE-43" in v for v in ev_a_g42["hard_violations"])

    # MEDIUM-11: Non-str/whitespace p05_lot_id, secondary zero digest, non-dict identity blocks
    b_m11 = _mk_clean_bundle(topo_mod, topo, "A", "ISLET1_DESIGN_A_V080_REF", "R1", [], "LOT-M11")
    for r in b_m11["gate_receipts"]:
        if r["gate_id"] == "GATE-44":
            r["p05_lot_id"] = " LOT-M11 "
            r["gate31_lot_id"] = 12345
        if r["gate_id"] == "GATE-38":
            r["observation_sha256"] = "0" * 64
            r["source_assay_identity"] = "not-a-dict"
            r["derived_summary"] = ["also-not-a-dict"]
    ev_m11 = topo_mod.evaluate_release_bundle(b_m11, topo)
    assert ev_m11["shadow_bundle_consistent"] is False
    assert any("GATE44_WHITESPACE_PADDED_P05_LOT_ID_REJECTED" in v for v in ev_m11["hard_violations"])
    assert any("GATE44_MISSING_OR_INVALID_GATE31_LOT_ID" in v for v in ev_m11["hard_violations"])
    assert any("INVALID_OR_ZERO_HEX64_DIGEST_OBSERVATION_SHA256" in v for v in ev_m11["hard_violations"])
    assert any("INVALID_SOURCE_ASSAY_IDENTITY_TYPE" in v for v in ev_m11["hard_violations"])
    assert any("INVALID_DERIVED_SUMMARY_TYPE" in v for v in ev_m11["hard_violations"])

    # Self-review refinements:
    # (a) Valid CUFF_V2 + GY032_CHANNEL_C bundle WITHOUT SHIELD must NOT falsely demand GATE-45 handoff on GATE-42
    b_cuff_only = _mk_clean_bundle(
        topo_mod, topo, "X", "ISLET1_DESIGN_X_V090", "R1", ["CUFF_V2", "GY032_CHANNEL_C"], "LOT-CUFF-ONLY"
    )
    ev_cuff_only = topo_mod.evaluate_release_bundle(b_cuff_only, topo)
    assert ev_cuff_only["shadow_bundle_consistent"] is True, ev_cuff_only["hard_violations"]
    assert ev_cuff_only["shadow_status"] == "SHADOW_PASS_BUNDLE_CONSISTENT"

    # (b) Nested GATE-39 handoff self-promotion & modeled-only flags blocked; nested GATE-45 lowercase scope & modeled-only blocked
    b_nest_esc = _mk_clean_bundle(
        topo_mod, topo, "X", "ISLET1_DESIGN_X_V090", "R1", ["SHIELD", "CUFF_V2", "GY032_CHANNEL_C"], "LOT-NEST-ESC"
    )
    for r in b_nest_esc["gate_receipts"]:
        if r["gate_id"] == "GATE-42":
            r["gate39_cuff_stratum_coverage_record"]["authority_scope"] = "CLINICAL_LOT_RELEASE"
            r["gate39_cuff_stratum_coverage_record"]["release_authorizing"] = True
            r["gate39_cuff_stratum_coverage_record"]["physical_qualification_complete"] = False
            r["live_gate32_debris_recall_record"]["authority_scope"] = "clinical_lot_release"
            r["live_gate32_debris_recall_record"]["modeled_qualification_only"] = True
    ev_nest_esc = topo_mod.evaluate_release_bundle(b_nest_esc, topo)
    assert ev_nest_esc["shadow_bundle_consistent"] is False
    assert any("GATE-42_HANDOFF_GATE39_SCOPE_PROMOTION_OR_INVALID_SCOPE" in v for v in ev_nest_esc["hard_violations"])
    assert any("GATE-42_HANDOFF_GATE39_RELEASE_AUTHORIZING_BLOCKED" in v for v in ev_nest_esc["hard_violations"])
    assert any("GATE-42_HANDOFF_GATE39_PHYSICAL_QUALIFICATION_INCOMPLETE" in v for v in ev_nest_esc["hard_violations"])
    assert any("GATE-42_HANDOFF_GATE45_NON_CLINICAL_SCOPE" in v for v in ev_nest_esc["hard_violations"])
    assert any("GATE-42_HANDOFF_GATE45_MODELED_QUALIFICATION_ONLY" in v for v in ev_nest_esc["hard_violations"])


def test_09_stage2_redteam_nested_scope_verdict_wave7_and_downgrade_regressions() -> None:
    topo_mod = _load_mod("scripts/verify_stage0_master_gate_topology.py", "openislet_master_topo_t09")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))

    # 1A: Nested GATE-39 must reject disqualifying non-clinical scopes (SYNTHETIC, DIAGNOSTIC, LEGACY, RESEARCH_PILOT)
    for bad_scope in (
        "SYNTHETIC_SELF_TEST",
        "DIAGNOSTIC_TRACE_ONLY",
        "SHADOW_DIAGNOSTIC_ONLY",
        "LEGACY_V080_COMPARATOR_ONLY",
        "RESEARCH_PILOT_AND_GUARDRAIL",
    ):
        b = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["SHIELD", "CUFF_V2"], "LOT-S2-1A")
        for r in b["gate_receipts"]:
            if r["gate_id"] == "GATE-36":
                r["gate39_cuff_stratum_coverage_record"]["authority_scope"] = bad_scope
        ev = topo_mod.evaluate_release_bundle(b, topo)
        assert ev["shadow_bundle_consistent"] is False, bad_scope
        assert any("GATE-36_HANDOFF_GATE39_SCOPE_PROMOTION_OR_INVALID_SCOPE" in v for v in ev["hard_violations"]), bad_scope

    # 1B: cuff_stratum_verdict enforced on BOTH top-level GATE-39 and nested GATE-39 handoffs (FAIL rejected; PASS-only accepted)
    b_fail_nest = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["SHIELD", "CUFF_V2"], "LOT-S2-1B1")
    for r in b_fail_nest["gate_receipts"]:
        if r["gate_id"] == "GATE-36":
            r["gate39_cuff_stratum_coverage_record"]["cuff_stratum_verdict"] = "FAIL_ANTI_PEG_DONOR_STRATUM"
    ev_fail_nest = topo_mod.evaluate_release_bundle(b_fail_nest, topo)
    assert ev_fail_nest["shadow_bundle_consistent"] is False
    assert any("GATE-36_HANDOFF_GATE39_VERDICT_NOT_PASSING" in v for v in ev_fail_nest["hard_violations"])

    b_pass_real = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["SHIELD", "CUFF_V2"], "LOT-S2-1B2")
    for r in b_pass_real["gate_receipts"]:
        if r["gate_id"] == "GATE-36":
            rec = r["gate39_cuff_stratum_coverage_record"]
            rec.pop("verdict", None)
            rec["cuff_stratum_verdict"] = "PASS_GATE39_CUFF_STRATUM_COVERAGE"
    ev_pass_real = topo_mod.evaluate_release_bundle(b_pass_real, topo)
    assert ev_pass_real["shadow_bundle_consistent"] is True, ev_pass_real["hard_violations"]

    b_fail_top = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["SHIELD", "CUFF_V2"], "LOT-S2-1B3")
    for r in b_fail_top["gate_receipts"]:
        if r["gate_id"] == "GATE-39":
            r["cuff_stratum_verdict"] = "FAIL_CUFF_STRATUM_DONOR_FAILURE"
    ev_fail_top = topo_mod.evaluate_release_bundle(b_fail_top, topo)
    assert ev_fail_top["shadow_bundle_consistent"] is False
    assert any("CONTRADICTORY_DECISION_FIELDS" in v for v in ev_fail_top["hard_violations"])

    # 1C: Nested GATE-45 rejects component_scope downgrade, spoofed gate_id/gate_source, and nested identity mismatch
    b_g45_nest = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["SHIELD", "CUFF_V2"], "LOT-S2-1C")
    for r in b_g45_nest["gate_receipts"]:
        if r["gate_id"] == "GATE-36":
            g45r = r["live_gate32_debris_recall_record"]
            g45r.pop("authority_scope", None)
            g45r["component_scope"] = "DIAGNOSTIC_TRACE_ONLY"
            g45r["gate_id"] = "GATE-33"
            g45r["source_assay_identity"] = {"lot_id": "SPOOFED-LOT"}
    ev_g45_nest = topo_mod.evaluate_release_bundle(b_g45_nest, topo)
    assert ev_g45_nest["shadow_bundle_consistent"] is False
    assert any("GATE-36_HANDOFF_GATE45_NON_CLINICAL_SCOPE" in v for v in ev_g45_nest["hard_violations"])
    assert any("GATE-36_HANDOFF_GATE45_SPOOFED_GATE_ID" in v for v in ev_g45_nest["hard_violations"])
    assert any("GATE-36_HANDOFF_GATE45_NESTED_LOT_MISMATCH" in v for v in ev_g45_nest["hard_violations"])

    # 1D: Nested GATE-39 rejects nested identity mismatch, zero EXTRA_HEX64_KEYS, and digest mismatch vs top-level GATE-39
    b_g39_dig = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["SHIELD", "CUFF_V2"], "LOT-S2-1D")
    for r in b_g39_dig["gate_receipts"]:
        if r["gate_id"] == "GATE-36":
            r["gate39_cuff_stratum_coverage_record"]["source_assay_identity"] = {"lot_id": "WRONG-LOT"}
            r["gate39_cuff_stratum_coverage_record"]["construct_manifest_sha256"] = "0" * 64
            r["gate39_cuff_stratum_coverage_record"]["observation_sha256"] = "a" * 64
    ev_g39_dig = topo_mod.evaluate_release_bundle(b_g39_dig, topo)
    assert ev_g39_dig["shadow_bundle_consistent"] is False
    assert any("GATE-36_HANDOFF_GATE39_NESTED_LOT_MISMATCH" in v for v in ev_g39_dig["hard_violations"])
    assert any("GATE-36_HANDOFF_GATE39_INVALID_DIGEST_CONSTRUCT_MANIFEST_SHA256" in v for v in ev_g39_dig["hard_violations"])
    assert any("GATE-36_HANDOFF_GATE39_DIGEST_MISMATCH_WITH_TOP_LEVEL" in v for v in ev_g39_dig["hard_violations"])

    # 1E: Top-level GATE-45 trackb_atg_triggered=None must NOT be masked by derived_summary.trackb_atg_triggered=False
    b_mask = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["SHIELD"], "LOT-S2-1E")
    for r in b_mask["gate_receipts"]:
        if r["gate_id"] == "GATE-45":
            r["trackb_atg_triggered"] = None
            r["derived_summary"] = {"trackb_atg_triggered": False}
    ev_mask = topo_mod.evaluate_release_bundle(b_mask, topo)
    assert ev_mask["shadow_bundle_consistent"] is False
    assert any("TRACKB_ATG_FIREWALL_VIOLATION_ON_GATE-45" in v for v in ev_mask["hard_violations"])
    assert any("CONFLICTING_DERIVED_SUMMARY_TRACKB_ATG_TRIGGERED" in v for v in ev_mask["hard_violations"])

    # 1F: Release gate scope downgrade and RESEARCH_PILOT_AND_GUARDRAIL rejected on clinical release bundles
    b_down = _mk_clean_bundle(topo_mod, topo, "A", "ISLET1_DESIGN_A_V080_REF", "R1", [], "LOT-S2-1F1")
    for r in b_down["gate_receipts"]:
        if r["gate_id"] == "GATE-44":
            r["authority_scope"] = "COMPONENT_QUALIFICATION_ONLY"
    ev_down = topo_mod.evaluate_release_bundle(b_down, topo)
    assert ev_down["shadow_bundle_consistent"] is False
    assert any("RELEASE_GATE_DOWNGRADED_TO_NON_RELEASE_SCOPE" in v for v in ev_down["hard_violations"])

    b_res = _mk_clean_bundle(topo_mod, topo, "A", "ISLET1_DESIGN_A_V080_REF", "R1", [], "LOT-S2-1F2")
    for r in b_res["gate_receipts"]:
        if r["gate_id"] == "GATE-31":
            r["authority_scope"] = "RESEARCH_PILOT_AND_GUARDRAIL"
    ev_res = topo_mod.evaluate_release_bundle(b_res, topo)
    assert ev_res["shadow_bundle_consistent"] is False
    assert any("RESEARCH_PILOT_SCOPE_REJECTED_ON_NON_RESEARCH_GATE" in v for v in ev_res["hard_violations"])

    # 1G: Wave-7 GATE-42 active_drug_free_modules=["GATE-36-SHIELD"] & *_receipt alias smuggling blocked
    b_w7s = _mk_clean_bundle(topo_mod, topo, "X", "ISLET1_DESIGN_X_V090", "R1", ["GY032_CHANNEL_C"], "LOT-S2-1G1")
    for r in b_w7s["gate_receipts"]:
        if r["gate_id"] == "GATE-42":
            r["active_drug_free_modules"] = ["GATE-36-SHIELD"]
    ev_w7s = topo_mod.evaluate_release_bundle(b_w7s, topo)
    assert ev_w7s["shadow_bundle_consistent"] is False
    assert any("UNDECLARED_SHIELD_HANDOFF_ON_GATE-42" in v for v in ev_w7s["hard_violations"])

    b_w7r = _mk_clean_bundle(topo_mod, topo, "X", "ISLET1_DESIGN_X_V090", "R1", ["GY032_CHANNEL_C"], "LOT-S2-1G2")
    for r in b_w7r["gate_receipts"]:
        if r["gate_id"] == "GATE-42":
            r["live_gate32_debris_recall_receipt"] = {
                "producer_gate_id": "GATE-32",
                "lot_id": "WRONG",
                "debris_recall_verdict": "FAIL",
                "part_a_on_target_unblocked_u95": 0.99,
            }
            r["gate39_cuff_stratum_coverage_receipt"] = {
                "lot_id": "WRONG",
                "cuff_stratum_verdict": "FAIL_ANTI_PEG",
                "cuff_present": False,
            }
    ev_w7r = topo_mod.evaluate_release_bundle(b_w7r, topo)
    assert ev_w7r["shadow_bundle_consistent"] is False
    assert any("UNDECLARED_SHIELD_HANDOFF_ON_GATE-42" in v for v in ev_w7r["hard_violations"])
    assert any("UNDECLARED_CUFF_V2_HANDOFF_ON_GATE-42" in v for v in ev_w7r["hard_violations"])
    assert any("GATE-42_HANDOFF_GATE45_VERDICT_NOT_PASSING" in v for v in ev_w7r["hard_violations"])
    assert any("GATE-42_HANDOFF_GATE39_VERDICT_NOT_PASSING" in v for v in ev_w7r["hard_violations"])


def test_10_stage2_redteam_s2_high01_high02_medium01_medium03_and_low03() -> None:
    topo_mod = _load_mod("scripts/verify_stage0_master_gate_topology.py", "openislet_master_topo_t10")
    v67 = _load_mod("scripts/verify_iip0067_po2_excursion_cadence_gate.py", "openislet_v67_t10")
    v68 = _load_mod("scripts/verify_iip0068_gate32_parta_stratified_and_gate36_bridge.py", "openislet_v68_t10")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))

    # --- S2-HIGH-01: foundry_v2_gate36_evidence surfacing/conflicts/types, N/A sentinels, active_drug_free_modules allowlist ---
    # Malformed non-dict foundry_v2_gate36_evidence rejected
    for bad_fv2 in (None, "not-a-dict", ["list"]):
        ad_bad = topo_mod.adapt_gate_envelope(
            topo_mod._mk_gate_receipt("GATE-42", "LOT-S2H01", "ISLET1_DESIGN_Y_V3", extra={"foundry_v2_gate36_evidence": bad_fv2}),
            topo,
        )
        assert any("INVALID_FOUNDRY_V2_GATE36_EVIDENCE_TYPE" in v for v in ad_bad["scope_violations"])

    # Conflicting top-level vs nested foundry_v2_gate36_evidence active_drug_free_modules rejected
    ad_conf = topo_mod.adapt_gate_envelope(
        topo_mod._mk_gate_receipt(
            "GATE-42",
            "LOT-S2H01",
            "ISLET1_DESIGN_Y_V3",
            extra={
                "active_drug_free_modules": ["GATE-36-INS"],
                "foundry_v2_gate36_evidence": {"active_drug_free_modules": ["GATE-36-CUFF"]},
            },
        ),
        topo,
    )
    assert any("CONFLICTING_FOUNDRY_V2_ACTIVE_DRUG_FREE_MODULES" in v for v in ad_conf["scope_violations"])

    # Disallowed alias tokens & non-list types on active_drug_free_modules rejected
    for bad_dfm in (["ISLET-SHIELD"], ["CUFF"], ["GATE-36-CUFF-V2"], ["GATE-36-INVVAX"], [], "GATE-36-CUFF", ["GATE-36-CUFF", "GATE-36-CUFF"]):
        ad_dfm = topo_mod.adapt_gate_envelope(
            topo_mod._mk_gate_receipt("GATE-42", "LOT-S2H01", "ISLET1_DESIGN_Y_V3", extra={"active_drug_free_modules": bad_dfm}),
            topo,
        )
        assert any("ACTIVE_DRUG_FREE_MODULE" in v for v in ad_dfm["scope_violations"]), (bad_dfm, ad_dfm["scope_violations"])

    # WAVE7_G32_NA_SENTINEL / WAVE7_G39_NA_SENTINEL rejected when SHIELD or CUFF_V2 active (via foundry_v2_gate36_evidence)
    b_na = _mk_clean_bundle(topo_mod, topo, "X", "ISLET1_DESIGN_X_V090", "R1", ["CUFF_V2", "GY032_CHANNEL_C"], "LOT-S2H01-NA")
    for r in b_na["gate_receipts"]:
        if r["gate_id"] == "GATE-42":
            r.pop("gate39_cuff_stratum_coverage_record", None)
            r["foundry_v2_gate36_evidence"] = {
                "active_drug_free_modules": ["GATE-36-CUFF"],
                "live_gate32_debris_recall_receipt": topo_mod.WAVE7_G32_NA_SENTINEL,
                "gate39_cuff_stratum_coverage_receipt": topo_mod.WAVE7_G39_NA_SENTINEL,
            }
    ev_na = topo_mod.evaluate_release_bundle(b_na, topo)
    assert ev_na["shadow_bundle_consistent"] is False
    assert any("WAVE7_G32_NA_SENTINEL_REJECTED_WHEN_SHIELD_OR_CUFF_ACTIVE" in v for v in ev_na["hard_violations"])
    assert any("WAVE7_G39_NA_SENTINEL_REJECTED_WHEN_CUFF_ACTIVE" in v for v in ev_na["hard_violations"])

    # --- S2-HIGH-02: Clinical release gates reject release_authorizing=False & promotion_authorized=False; nested GATE-45 rejects release_authorizing=False ---
    for rel_g in ("GATE-0V", "GATE-34", "GATE-36", "GATE-45"):
        ad_rf = topo_mod.adapt_gate_envelope(
            topo_mod._mk_gate_receipt(rel_g, "LOT-S2H02", "ISLET1_DESIGN_B_V090", extra={"release_authorizing": False}),
            topo,
        )
        assert any("RELEASE_AUTHORIZING_FALSE_REJECTED_ON_CLINICAL_RELEASE_GATE" in v for v in ad_rf["scope_violations"]), rel_g
        ad_pf = topo_mod.adapt_gate_envelope(
            topo_mod._mk_gate_receipt(rel_g, "LOT-S2H02", "ISLET1_DESIGN_B_V090", extra={"promotion_authorized": False}),
            topo,
        )
        assert any("PROMOTION_AUTHORIZED_FALSE_REJECTED_ON_CLINICAL_RELEASE_GATE" in v for v in ad_pf["scope_violations"]), rel_g

    b_nest_rf = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["SHIELD"], "LOT-S2H02-N")
    for r in b_nest_rf["gate_receipts"]:
        if r["gate_id"] == "GATE-36":
            r["live_gate32_debris_recall_record"]["release_authorizing"] = False
    ev_nest_rf = topo_mod.evaluate_release_bundle(b_nest_rf, topo)
    assert ev_nest_rf["shadow_bundle_consistent"] is False
    assert any("GATE-36_HANDOFF_GATE45_RELEASE_AUTHORIZING_FALSE_REJECTED" in v for v in ev_nest_rf["hard_violations"])

    # --- S2-MEDIUM-01: Undeclared GATE-35/31/44/36-* sub-gates, distinct GATE-36-* sub-gates, envelope_family, non-release scope ---
    # Undeclared GATE-35 on non-R4 (Arm B R2)
    b_u35 = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", [], "LOT-M01-35")
    b_u35["gate_receipts"].append(topo_mod._mk_gate_receipt("GATE-35", "LOT-M01-35", "ISLET1_DESIGN_B_V090"))
    ev_u35 = topo_mod.evaluate_release_bundle(b_u35, topo)
    assert ev_u35["shadow_bundle_consistent"] is False
    assert any("UNDECLARED_ROUTE_OR_MODULE_GATE_REJECTED" in v for v in ev_u35["hard_violations"])

    # Undeclared GATE-31 & GATE-44 on non-CaO2 route (Arm B R1)
    b_u31 = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R1", [], "LOT-M01-31")
    b_u31["gate_receipts"].append(topo_mod._mk_gate_receipt("GATE-31", "LOT-M01-31", "ISLET1_DESIGN_B_V090"))
    b_u31["gate_receipts"].append(topo_mod._mk_gate_receipt("GATE-44", "LOT-M01-31", "ISLET1_DESIGN_B_V090"))
    ev_u31 = topo_mod.evaluate_release_bundle(b_u31, topo)
    assert ev_u31["shadow_bundle_consistent"] is False
    assert any("UNDECLARED_NON_CAO2_ROUTE_GATE_REJECTED: GATE-31" in v for v in ev_u31["hard_violations"])
    assert any("UNDECLARED_NON_CAO2_ROUTE_GATE_REJECTED: GATE-44" in v for v in ev_u31["hard_violations"])

    # Undeclared GATE-36-INVVAX when INVVAX not in optional_modules
    b_uinv = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["SHIELD"], "LOT-M01-INV")
    b_uinv["gate_receipts"] = [r for r in b_uinv["gate_receipts"] if r["gate_id"] != "GATE-36"]
    b_uinv["gate_receipts"].append({
        "gate_source": "GATE-36-SHIELD",
        "lot_id": "LOT-M01-INV",
        "product_id": "ISLET1_DESIGN_B_V090",
        "decision": "PASS_GATE_36_SHIELD",
        "authority_scope": "CLINICAL_LOT_RELEASE",
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
        "archive_sha256": "a" * 64,
        "live_gate32_debris_recall_record": {
            "producer_gate_id": "GATE-45",
            "lot_id": "LOT-M01-INV",
            "product_id": "ISLET1_DESIGN_B_V090",
            "decision": "PASS_DEBRIS_RECALL_FULL_CREDIT",
            "part_a_on_target_unblocked_u95": 0.2178,
            "trackb_atg_triggered": False,
            "enrollment_roster_sha256": next(r["enrollment_roster_sha256"] for r in b_uinv["gate_receipts"] if r["gate_id"] == "GATE-45"),
            "source_observation_sha256": next(r["source_observation_sha256"] for r in b_uinv["gate_receipts"] if r["gate_id"] == "GATE-45"),
            "authority_scope": "CLINICAL_LOT_RELEASE",
            "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
        },
    })
    b_uinv["gate_receipts"].append({
        "gate_source": "GATE-36-INVVAX",
        "lot_id": "LOT-M01-INV",
        "product_id": "ISLET1_DESIGN_B_V090",
        "decision": "PASS_GATE_36_INVVAX",
        "authority_scope": "CLINICAL_LOT_RELEASE",
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
        "archive_sha256": "b" * 64,
    })
    ev_uinv = topo_mod.evaluate_release_bundle(b_uinv, topo)
    assert ev_uinv["shadow_bundle_consistent"] is False
    assert any("UNDECLARED_GATE36_SUBGATE_REJECTED: GATE-36-INVVAX" in v for v in ev_uinv["hard_violations"])

    # Distinct GATE-36-SHIELD + GATE-36-CUFF on ["SHIELD", "CUFF_V2"] passes & is order-invariant; duplicate GATE-36-SHIELD fails
    b_multi = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["SHIELD", "CUFF_V2"], "LOT-M01-MULTI")
    old36 = next(r for r in b_multi["gate_receipts"] if r["gate_id"] == "GATE-36")
    b_multi["gate_receipts"] = [r for r in b_multi["gate_receipts"] if r["gate_id"] != "GATE-36"]
    rec_36_sh = {
        "gate_source": "GATE-36-SHIELD",
        "lot_id": "LOT-M01-MULTI", "bank_id": b_multi["bank_id"],
        "product_id": "ISLET1_DESIGN_B_V090",
        "decision": "PASS_GATE_36_SHIELD",
        "authority_scope": "CLINICAL_LOT_RELEASE",
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
        "archive_sha256": "c" * 64,
        "live_gate32_debris_recall_record": old36["live_gate32_debris_recall_record"],
    }
    rec_36_cf = {
        "gate_source": "GATE-36-CUFF",
        "lot_id": "LOT-M01-MULTI", "bank_id": b_multi["bank_id"],
        "product_id": "ISLET1_DESIGN_B_V090",
        "decision": "PASS_GATE_36_CUFF",
        "authority_scope": "CLINICAL_LOT_RELEASE",
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
        "archive_sha256": "d" * 64,
        "gate39_cuff_stratum_coverage_record": old36["gate39_cuff_stratum_coverage_record"],
    }
    b_multi["gate_receipts"].extend([rec_36_sh, rec_36_cf])
    ev_m1 = topo_mod.evaluate_release_bundle(b_multi, topo)
    assert ev_m1["shadow_bundle_consistent"] is True, ev_m1["hard_violations"]
    for split in (rec_36_sh, rec_36_cf):
        split["mcb_id"] = "MCB-CONFLICT"
        rejected = topo_mod.evaluate_release_bundle(b_multi, topo)
        assert not rejected["shadow_bundle_consistent"]
        assert any("CONFLICTING_BANK_ID" in v for v in rejected["hard_violations"])
        del split["mcb_id"]
    linked = rec_36_cf["gate39_cuff_stratum_coverage_record"]
    linked["mcb_id"] = "MCB-CONFLICT"
    assert not topo_mod.evaluate_release_bundle(b_multi, topo)["shadow_bundle_consistent"]
    del linked["mcb_id"]
    ev_m2 = topo_mod.evaluate_release_bundle({**b_multi, "gate_receipts": list(reversed(b_multi["gate_receipts"]))}, topo)
    assert ev_m2["bundle_evaluation_sha256"] == ev_m1["bundle_evaluation_sha256"]

    # True duplicate GATE-36-SHIELD still rejected
    b_dup_sub = {**b_multi, "gate_receipts": [*b_multi["gate_receipts"], dict(rec_36_sh, archive_sha256="e" * 64)]}
    ev_dup_sub = topo_mod.evaluate_release_bundle(b_dup_sub, topo)
    assert ev_dup_sub["shadow_bundle_consistent"] is False
    assert any("DUPLICATE_GATE_RECEIPT_REJECTED: GATE-36-SHIELD" in v for v in ev_dup_sub["hard_violations"])

    # Mismatched envelope_family rejected
    with pytest.raises(ValueError, match="envelope_family mismatch"):
        topo_mod.adapt_gate_envelope(
            topo_mod._mk_gate_receipt("GATE-39", "LOT-M01-EF", "ISLET1_DESIGN_B_V090", extra={"envelope_family": "v2_round5_unified"}),
            topo,
        )

    # Non-release gate scope swap rejected (e.g. GATE-30 claiming COMPONENT_QUALIFICATION_ONLY)
    ad_nr = topo_mod.adapt_gate_envelope(
        topo_mod._mk_gate_receipt("GATE-30", "LOT-M01-NR", "ISLET1_DESIGN_B_V090", scope="COMPONENT_QUALIFICATION_ONLY"),
        topo,
    )
    assert any("NON_RELEASE_GATE_SCOPE_MISMATCH" in v for v in ad_nr["scope_violations"])

    # --- S2-MEDIUM-03: No silent stripping on nested GATE-45/GATE-39, GATE-44 diagnostics co-check, GATE-45 derived_summary ---
    b_strip = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["SHIELD", "CUFF_V2"], "LOT-M03-STRIP")
    for r in b_strip["gate_receipts"]:
        if r["gate_id"] == "GATE-36":
            r["live_gate32_debris_recall_record"].pop("evidence_tier", None)
            r["live_gate32_debris_recall_record"].pop("authority_scope", None)
            r["gate39_cuff_stratum_coverage_record"].pop("evidence_tier", None)
            r["gate39_cuff_stratum_coverage_record"].pop("authority_scope", None)
    ev_strip = topo_mod.evaluate_release_bundle(b_strip, topo)
    assert ev_strip["shadow_bundle_consistent"] is False
    assert any("GATE-36_HANDOFF_GATE45_MISSING_CLINICAL_EVIDENCE_TIER" in v for v in ev_strip["hard_violations"])
    assert any("GATE-36_HANDOFF_GATE45_MISSING_AUTHORITY_SCOPE" in v for v in ev_strip["hard_violations"])
    assert any("GATE-36_HANDOFF_GATE39_MISSING_CLINICAL_EVIDENCE_TIER" in v for v in ev_strip["hard_violations"])
    assert any("GATE-36_HANDOFF_GATE39_MISSING_AUTHORITY_SCOPE" in v for v in ev_strip["hard_violations"])

    # Spoofed GATE-44 top-level booleans with failing diagnostics.gate31_dec134_co_check rejected
    b_g44d = _mk_clean_bundle(topo_mod, topo, "A", "ISLET1_DESIGN_A_V080_REF", "R1", [], "LOT-M03-G44")
    for r in b_g44d["gate_receipts"]:
        if r["gate_id"] == "GATE-44":
            r["diagnostics"] = {
                "gate31_dec134_co_check": {
                    "executed": False,
                    "exit_code": 3,
                    "release_authorizing": False,
                    "verdict": "FAIL_HARD_STOP_GATE_31_COUPLED_CAO2_LOT",
                }
            }
    ev_g44d = topo_mod.evaluate_release_bundle(b_g44d, topo)
    assert ev_g44d["shadow_bundle_consistent"] is False
    assert any("GATE44_DIAGNOSTICS_COCHECK_NOT_EXECUTED" in v for v in ev_g44d["hard_violations"])
    assert any("GATE44_DIAGNOSTICS_COCHECK_EXIT_CODE_FAILED" in v for v in ev_g44d["hard_violations"])
    assert any("GATE44_DIAGNOSTICS_COCHECK_COMPONENT_NOT_QUALIFIED" in v for v in ev_g44d["hard_violations"])
    assert any("GATE44_DIAGNOSTICS_COCHECK_VERDICT_NOT_PASSING" in v for v in ev_g44d["hard_violations"])

    # Poisoned derived_summary on BOTH top-level and nested GATE-45 rejected
    b_ds = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["SHIELD"], "LOT-M03-DS")
    for r in b_ds["gate_receipts"]:
        if r["gate_id"] == "GATE-45":
            r["derived_summary"] = {
                "verdict": "FAIL_PART_A",
                "exit_code": 3,
                "source_observation_sha256": "0" * 64,
            }
        if r["gate_id"] == "GATE-36":
            r["live_gate32_debris_recall_record"]["derived_summary"] = {
                "verdict": "HOLD_PART_A",
                "exit_code": 2,
                "enrollment_roster_sha256": "0" * 64,
            }
    ev_ds = topo_mod.evaluate_release_bundle(b_ds, topo)
    assert ev_ds["shadow_bundle_consistent"] is False
    assert any("DERIVED_SUMMARY_VERDICT_NOT_PASSING" in v for v in ev_ds["hard_violations"])
    assert any("DERIVED_SUMMARY_EXIT_CODE_NONZERO" in v for v in ev_ds["hard_violations"])
    assert any("INVALID_OR_ZERO_HEX64_DIGEST_DERIVED_SUMMARY_SOURCE_OBSERVATION_SHA256" in v for v in ev_ds["hard_violations"])
    assert any("GATE-36_HANDOFF_GATE45: INVALID_OR_ZERO_HEX64_DIGEST_DERIVED_SUMMARY_ENROLLMENT_ROSTER_SHA256" in v for v in ev_ds["hard_violations"])

    # --- S2-LOW-03: Direct raw verify_iip0067 & verify_iip0068 outputs adapt cleanly via adapt_gate_envelope ---
    raw67 = v67.evaluate_gate44_po2_excursion_cadence(v67.build_reference_passing_gate44_lot(), run_gate31_co_check=True)
    ad67 = topo_mod.adapt_gate_envelope(raw67, topo)
    assert ad67["gate_id"] == "GATE-44"
    assert ad67["decision_passes"] is False
    assert raw67["holds"] == ["HOLD_GATE31_MEASURED_GEOMETRY_SOP_UNRATIFIED"]
    assert ad67["lot_id"] == raw67["lot_id"]
    assert ad67["product_id"] == "ISLET1_DESIGN_X_V090"
    assert ad67["primary_digest_valid_hex64"] is True
    assert any("RELEASE_AUTHORIZING_FALSE" in code for code in ad67["scope_violations"])

    obs68 = v68.build_reference_passing_gate45_observation()
    obs68["assay_identity"] = {
        "record_id": "REC-RAW-68",
        "lot_id": "LOT-RAW-68",
        "product_id": "ISLET1_DESIGN_B_V090",
        "bank_id": "BANK-B-68",
        "bank_origin": "allogeneic_hiPSC",
        "construct_manifest_sha256": "a" * 64,
        "canonical_arm_manifest_sha256": topo_mod._sha256_file(ROOT / "data/protocols/wave6_canonical_arm_manifest.json"),
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
    }
    raw68 = v68.evaluate_gate45_stratified_debris_and_bridge(obs68)
    ad68 = topo_mod.adapt_gate_envelope(raw68, topo)
    assert ad68["gate_id"] == "GATE-45"
    assert ad68["normalized_payload"]["producer_gate_id"] == "GATE-45"
    assert ad68["decision_passes"] is True
    assert ad68["lot_id"] == "LOT-RAW-68"
    assert ad68["product_id"] == "ISLET1_DESIGN_B_V090"
    assert ad68["primary_digest_valid_hex64"] is True
    assert ad68["scope_violations"] == []


def test_11_live_end_to_end_producer_to_topology_interop_iip0057_cuff_and_wave7_gate42() -> None:
    """
    S2-HIGH-03 & S2-HIGH-05: Live end-to-end producer -> topology interop tests:
      1. verify_iip0057 Cuff v2.0 (make_authenticated_gate34_fixture_and_store + evaluate_gate36_cuff_v2) -> topology
      2. verify_wave7 GATE-42 (evaluate_gate42_gy032_channel_c_screen on CUFF_V2 without SHIELD) -> topology
    """
    topo_mod = _load_mod("scripts/verify_stage0_master_gate_topology.py", "openislet_master_topo_t11")
    v57 = _load_mod("scripts/verify_iip0057_foundry_v2_shield_invvax_insl82i_cuffv2.py", "openislet_v57_t11")
    v7 = _load_mod("scripts/verify_wave7_cellgemma_2p24_rebase.py", "openislet_v7_t11")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))

    # --- 1. Live verify_iip0057 Cuff -> verify_stage0_master_gate_topology interop (S2-HIGH-03) ---
    arm_manifest, _ = v57.load_and_verify_arm_manifest(ROOT / "data/protocols/wave6_canonical_arm_manifest.json")
    cf_obs, cf_store = v57.make_authenticated_gate34_fixture_and_store("cuff", arm_manifest=arm_manifest, store_key_mode="both")
    cf_res = v57.evaluate_gate36_cuff_v2(cf_obs, arm_manifest, trusted_evidence_store=cf_store)
    assert cf_res["decision"] == "PASS" and cf_res["promotion_authorized"] is True, cf_res

    lot_cf = cf_obs["lot_id"]
    pid_cf = cf_obs["product_id"]
    arm_cf = cf_obs["target_arm_id"]
    g39_prod_rec = dict(cf_obs["gate39_cuff_stratum_coverage_record"])
    g36_cuff_rec = {
        **cf_obs["current_assay_evidence_record"],
        "gate39_cuff_stratum_coverage_record": g39_prod_rec,
    }
    req_cf = topo_mod.compute_required_gates(topo, arm_code=arm_cf, route_id="R2", optional_modules=["CUFF_V2"])["required_gates"]
    cf_bundle_recs = [topo_mod._mk_gate_receipt(g, lot_cf, pid_cf) for g in req_cf if g not in ("GATE-36", "GATE-39")]
    for fixture in cf_bundle_recs:
        fixture["bank_id"] = g39_prod_rec["bank_id"]
    cf_bundle_recs.extend([g39_prod_rec, g36_cuff_rec])
    ev_cf = topo_mod.evaluate_release_bundle(
        {
            "lot_id": lot_cf,
            "arm_code": arm_cf,
            "product_id": pid_cf,
            "route_id": "R2",
            "optional_modules": ["CUFF_V2"],
            "bank_id": g39_prod_rec["bank_id"], "gate_receipts": cf_bundle_recs,
        },
        topo,
    )
    assert ev_cf["shadow_bundle_consistent"] is True, ev_cf
    assert ev_cf["shadow_status"] == "SHADOW_PASS_BUNDLE_CONSISTENT"
    assert ev_cf["release_authorizing"] is False

    # Self-promoted GATE-39 fails BOTH verify_iip0057 and topology
    g39_promo = v57.seal_evidence_record({
        **g39_prod_rec,
        "authority_scope": "CLINICAL_LOT_RELEASE",
        "bank_qualified": True,
        "promotion_authorized": True,
    })
    cf_obs_bad = {**cf_obs, "gate39_cuff_stratum_coverage_record": g39_promo}
    r_v57_bad = v57.evaluate_gate36_cuff_v2(
        cf_obs_bad, arm_manifest, trusted_evidence_store=v57.build_trusted_store_for_obs(cf_obs_bad, store_key_mode="both")
    )
    assert r_v57_bad["verdict"] == "FAIL" and r_v57_bad["promotion_authorized"] is False
    ev_cf_bad = topo_mod.evaluate_release_bundle(
        {
            "lot_id": lot_cf,
            "arm_code": arm_cf,
            "product_id": pid_cf,
            "route_id": "R2",
            "optional_modules": ["CUFF_V2"],
            "bank_id": f"BANK-{pid_cf[:12]}", "gate_receipts": [
                *(topo_mod._mk_gate_receipt(g, lot_cf, pid_cf) for g in req_cf if g not in ("GATE-36", "GATE-39")),
                g39_promo,
                {**cf_obs["current_assay_evidence_record"], "gate39_cuff_stratum_coverage_record": g39_promo},
            ],
        },
        topo,
    )
    assert ev_cf_bad["shadow_bundle_consistent"] is False
    assert any("SCOPE_PROMOTION_BLOCKED" in v or "SCOPE_PROMOTION_OR_INVALID_SCOPE" in v for v in ev_cf_bad["hard_violations"])

    # --- 2. Live verify_wave7 GATE-42 -> verify_stage0_master_gate_topology interop (S2-HIGH-05) ---
    # Construct canonical Wave-7 GATE-42 nested Foundry v2.0 evidence with CUFF_V2 active (NO exogenous SHIELD!)
    py, by, ly, ry = "ISLET1_DESIGN_Y_V3", "MCB-Y-W7", "LOT-Y-W7-INTEROP-001", "R3P"
    mat_y = v7._mk_r8_mat(py, by, ly, "2026-09-10T08:00:00Z")
    df_y = v7._sign_receipt({
        "stage": "DRUG_FREE_EXPOSURE",
        "verdict": "PASS",
        "product_id": py,
        "bank_id": by,
        "lot_id": ly,
        "route_id": ry,
        "evidence_scope": "exact_product",
        "recorded_at_utc": "2026-09-11T08:15:00Z",
        "parent_receipt_sha256": mat_y["receipt_sha256"],
        "route_coated": False,
        "added_drugs_count": 0,
    })
    g32_w7 = v7._sign_receipt({
        "stage": "GATE-32-DEBRIS-RECALL",
        "verdict": "PASS",
        "product_id": py,
        "bank_id": by,
        "lot_id": ly,
        "route_id": ry,
        "evidence_scope": "exact_product",
        "recorded_at_utc": "2026-09-12T07:30:00Z",
        "parent_receipt_sha256": mat_y["receipt_sha256"],
        "canonical_gate32_producer_sha256": "7" * 64,
        "producer_gate_id": "GATE-45",
        "part_a_on_target_unblocked_u95": 0.2831,
        "trackb_atg_triggered": False,
        "source_observation_sha256": "8" * 64,
        "enrollment_roster_sha256": "9" * 64,
        "debris_recall_verdict": "PASS_DEBRIS_RECALL_FULL_CREDIT",
        "debris_recall_l95_suppressed_frac": 0.88,
        "residual_class2_recall_u95_frac": 0.14,
        "unrelated_recall_preserved": True,
    })
    g39_w7 = v7._sign_receipt({
        "stage": "GATE-39-CUFF-STRATUM",
        "verdict": "PASS",
        "product_id": py,
        "bank_id": by,
        "lot_id": ly,
        "route_id": ry,
        "evidence_scope": "exact_product",
        "recorded_at_utc": "2026-09-12T08:00:00Z",
        "parent_receipt_sha256": mat_y["receipt_sha256"],
        "canonical_gate39_producer_sha256": "e" * 64,
        "source_observation_sha256": "f" * 64,
        "cuff_stratum_verdict": "PASS_GATE39_CUFF_STRATUM_COVERAGE",
        "cuff_present": True,
        "streptavidin_free_cuff_verified": True,
        "normal_sera_n": 12,
        "normal_sera_fail": 0,
        "high_anti_peg_sera_n": 12,
        "high_anti_peg_sera_fail": 0,
        "high_anti_peg_donors_ge_1000ng_ml": 4,
        "residual_sa_ng_per_cm2": 0.0,
    })
    g36_w7_cuff = v7._sign_receipt({
        "stage": "GATE-36-FOUNDRY-V2",
        "verdict": "PASS",
        "product_id": py,
        "bank_id": by,
        "lot_id": ly,
        "route_id": ry,
        "evidence_scope": "exact_product",
        "recorded_at_utc": "2026-09-13T08:00:00Z",
        "parent_receipt_sha256": mat_y["receipt_sha256"],
        "prerequisite_receipt_sha256s": {"DRUG_FREE_EXPOSURE": df_y["receipt_sha256"]},
        "canonical_gate36_producer_sha256": "6" * 64,
        "canonical_gate36_verdict": "PASS",
        "foundry_v2_module_scope": "INTRINSIC_CUFF_BIOLOGICS_NO_EXOGENOUS_SHIELD",
        "active_drug_free_modules": ["GATE-36-CUFF"],
        "module_producer_receipt_sha256s": {"GATE-36-CUFF": "a" * 64},
        "exogenous_shield_excluded_from_drug_free_scope": True,
        "live_gate32_debris_recall_receipt": g32_w7,
        "gate39_cuff_stratum_coverage_receipt": g39_w7,
        "matched_foundry_exposure_verified": True,
    })

    # Verify Wave-7 validator accepts our g36_w7_cuff / g32_w7 / g39_w7 cleanly with zero failures on Foundry/GATE-32/GATE-39 checks
    w7_probe = v7.evaluate_gate42_gy032_channel_c_screen({
        "target_arm": "Y",
        "product_id": py,
        "bank_id": by,
        "lot_id": ly,
        "route_id": ry,
        "target_gene": "PMAIP1+BCL2L11",
        "zero_fasta_minted": True,
        "materialization_evidence": mat_y,
        "drug_free_exposure_evidence": df_y,
        "foundry_v2_gate36_evidence": g36_w7_cuff,
    })
    assert w7_probe["failures"] == [], w7_probe["failures"]

    # Feed this exact Wave-7 GATE-42 foundry_v2_gate36_evidence into topology on CUFF_V2 + GY032_CHANNEL_C (NO SHIELD!)
    mods_w7 = ["CUFF_V2", "GY032_CHANNEL_C"]
    req_w7 = topo_mod.compute_required_gates(topo, arm_code="Y", route_id=ry, optional_modules=mods_w7)["required_gates"]
    w7_recs = [topo_mod._mk_gate_receipt(g, ly, py) for g in req_w7]
    by_g_w7 = {r["gate_id"]: r for r in w7_recs}
    # Align top-level GATE-39 digest with Wave-7 g39_w7 source_observation_sha256
    by_g_w7["GATE-39"]["source_observation_sha256"] = g39_w7["source_observation_sha256"]
    by_g_w7["GATE-36"]["gate39_cuff_stratum_coverage_record"] = {
        "lot_id": ly,
        "product_id": py,
        "verdict": "PASS_GATE39_CUFF_STRATUM_COVERAGE",
        "cuff_present": True,
        "streptavidin_free_cuff_verified": True,
        "source_observation_sha256": g39_w7["source_observation_sha256"],
        "authority_scope": "COMPONENT_QUALIFICATION_ONLY",
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
    }
    for fixture in w7_recs:
        fixture["bank_id"] = by
    by_g_w7["GATE-42"]["receipt_sha256"] = g36_w7_cuff["receipt_sha256"]
    by_g_w7["GATE-42"]["foundry_v2_gate36_evidence"] = g36_w7_cuff

    ev_w7_ok = topo_mod.evaluate_release_bundle(
        {"lot_id": ly, "arm_code": "Y", "product_id": py, "route_id": ry, "optional_modules": mods_w7, "bank_id": by, "gate_receipts": w7_recs},
        topo,
    )
    assert ev_w7_ok["shadow_bundle_consistent"] is True, ev_w7_ok
    assert ev_w7_ok["shadow_status"] == "SHADOW_PASS_BUNDLE_CONSISTENT"
    assert ev_w7_ok["release_authorizing"] is False

    # Legacy GATE-32 inside Wave-7 GATE-42 foundry_v2_gate36_evidence STILL rejected by BOTH wave7 and topology!
    g32_leg = v7._sign_receipt({**g32_w7, "producer_gate_id": "GATE-32"})
    g36_leg = v7._sign_receipt({**g36_w7_cuff, "live_gate32_debris_recall_receipt": g32_leg})
    w7_leg_probe = v7.evaluate_gate42_gy032_channel_c_screen({
        "target_arm": "Y",
        "product_id": py,
        "bank_id": by,
        "lot_id": ly,
        "route_id": ry,
        "target_gene": "PMAIP1+BCL2L11",
        "zero_fasta_minted": True,
        "materialization_evidence": mat_y,
        "drug_free_exposure_evidence": df_y,
        "foundry_v2_gate36_evidence": g36_leg,
    })
    assert "FAIL_FOUNDRY_V2_GATE36_LIVE_GATE32_NOT_GATE45_PRODUCER" in w7_leg_probe["failures"]

    w7_recs_leg = [dict(r) for r in w7_recs]
    for r in w7_recs_leg:
        if r["gate_id"] == "GATE-42":
            r["foundry_v2_gate36_evidence"] = g36_leg
    ev_w7_leg = topo_mod.evaluate_release_bundle(
        {"lot_id": ly, "arm_code": "Y", "product_id": py, "route_id": ry, "optional_modules": mods_w7, "bank_id": by, "gate_receipts": w7_recs_leg},
        topo,
    )
    assert ev_w7_leg["shadow_bundle_consistent"] is False
    assert any("GATE-42_HANDOFF_REJECTED_NON_GATE45_PRODUCER" in v for v in ev_w7_leg["hard_violations"])

    # The archived INS-only handoff remains internally consistent but cannot re-enter the current plan.
    g36_ins_only = v7._sign_receipt({
        **g36_w7_cuff,
        "active_drug_free_modules": ["GATE-36-INS"],
        "module_producer_receipt_sha256s": {"GATE-36-INS": "b" * 64},
        "live_gate32_debris_recall_receipt": topo_mod.WAVE7_G32_NA_SENTINEL,
        "gate39_cuff_stratum_coverage_receipt": topo_mod.WAVE7_G39_NA_SENTINEL,
    })
    mods_ins = ["INS_L82I", "GY032_CHANNEL_C"]
    req_ins = topo_mod.compute_required_gates(
        topo, arm_code="Y", route_id=ry, optional_modules=mods_ins, historical_replay=True,
    )["required_gates"]
    ins_recs = [topo_mod._mk_gate_receipt(g, ly, py) for g in req_ins]
    for r in ins_recs:
        r["bank_id"] = by
        if r["gate_id"] == "GATE-42":
            r["receipt_sha256"] = g36_ins_only["receipt_sha256"]
            r["foundry_v2_gate36_evidence"] = g36_ins_only
    ev_ins_ok = topo_mod.evaluate_release_bundle(
        {"lot_id": ly, "arm_code": "Y", "product_id": py, "route_id": ry, "optional_modules": mods_ins, "bank_id": by, "gate_receipts": ins_recs},
        topo, historical_replay=True,
    )
    assert ev_ins_ok["hard_violations"] == []
    assert ev_ins_ok["hold_reasons"] == ["DEC154_HISTORICAL_REPLAY_ONLY"]
    assert ev_ins_ok["shadow_bundle_consistent"] is False


def test_12_stage2_review_adversarial_hardening() -> None:
    """Adversarial review hardenings: strict foundry_v2_gate36_evidence completeness & self-hash, hidden CUFF bypass, quantitative GATE-45/GATE-39 bounds, derived_summary flags/stops, GATE-44 non-list stops, undeclared GATE-34 on Design A v0.8.0, bool/int alias equality, and 4-way GATE-36-* multi-module bundle."""
    topo_mod = _load_mod("scripts/verify_stage0_master_gate_topology.py", "openislet_master_topo_t12")
    v57 = _load_mod("scripts/verify_iip0057_foundry_v2_shield_invvax_insl82i_cuffv2.py", "openislet_v57_t12")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))

    # 1. Empty & poisoned foundry_v2_gate36_evidence, non-GATE-42 placement, pass/exit_code, non-exact_product evidence_scope
    b_empty = _mk_clean_bundle(topo_mod, topo, "Y", "ISLET1_DESIGN_Y_V3", "R3P", ["INS_L82I", "GY032_CHANNEL_C"], "LOT-R2-1A")
    for r in b_empty["gate_receipts"]:
        if r["gate_id"] == "GATE-42":
            r["foundry_v2_gate36_evidence"] = {}
    ev_empty = topo_mod.evaluate_release_bundle(b_empty, topo)
    assert ev_empty["shadow_bundle_consistent"] is False
    assert any("EMPTY_FOUNDRY_V2_GATE36_EVIDENCE_REJECTED" in v for v in ev_empty["hard_violations"])

    b_poison = _mk_clean_bundle(topo_mod, topo, "Y", "ISLET1_DESIGN_Y_V3", "R3P", ["INS_L82I", "GY032_CHANNEL_C"], "LOT-R2-1C")
    for r in b_poison["gate_receipts"]:
        if r["gate_id"] == "GATE-42":
            r["foundry_v2_gate36_evidence"] = {
                "active_drug_free_modules": ["GATE-36-INS"],
                "foundry_v2_module_scope": "EXOGENOUS_SHIELD_INCLUDED_VIOLATION",
                "module_producer_receipt_sha256s": {"GATE-36-INS": "0" * 64},
                "authority_scope": "SYNTHETIC_SELF_TEST",
                "promotion_authorized": True,
                "release_authorizing": True,
                "pass": False,
                "exit_code": 2,
                "evidence_scope": "proxy_arm",
                "live_gate32_debris_recall_receipt": topo_mod.WAVE7_G32_NA_SENTINEL,
                "gate39_cuff_stratum_coverage_receipt": topo_mod.WAVE7_G39_NA_SENTINEL,
            }
    ev_poison = topo_mod.evaluate_release_bundle(b_poison, topo)
    assert ev_poison["shadow_bundle_consistent"] is False
    for code in (
        "FOUNDRY_V2_GATE36_EVIDENCE_INVALID_MODULE_SCOPE",
        "FOUNDRY_V2_GATE36_EVIDENCE_INVALID_MODULE_PRODUCER_SHA256S",
        "FOUNDRY_V2_GATE36_EVIDENCE_INVALID_SCOPE",
        "FOUNDRY_V2_GATE36_EVIDENCE_RELEASE_AUTHORIZING_BLOCKED",
        "FOUNDRY_V2_GATE36_EVIDENCE_PROMOTION_AUTHORIZED_BLOCKED",
        "FOUNDRY_V2_GATE36_EVIDENCE_PASS_NOT_TRUE",
        "FOUNDRY_V2_GATE36_EVIDENCE_EXIT_CODE_NONZERO",
        "FOUNDRY_V2_GATE36_EVIDENCE_SCOPE_NOT_EXACT_PRODUCT",
    ):
        assert any(code in v for v in ev_poison["hard_violations"]), (code, ev_poison["hard_violations"])

    # Hidden CUFF_V2 in GATE-42 foundry_v2_gate36_evidence omits GATE-45 debris recall -> rejected
    b_hid = _mk_clean_bundle(topo_mod, topo, "Y", "ISLET1_DESIGN_Y_V3", "R3P", ["CUFF_V2", "INS_L82I", "GY032_CHANNEL_C"], "LOT-R2-1B")
    for r in b_hid["gate_receipts"]:
        if r["gate_id"] == "GATE-42":
            r["foundry_v2_gate36_evidence"] = {"active_drug_free_modules": ["GATE-36-INS"]}
    ev_hid = topo_mod.evaluate_release_bundle(b_hid, topo)
    assert ev_hid["shadow_bundle_consistent"] is False
    assert any("GATE-42_FOUNDRY_V2_MISSING_DECLARED_CUFF_MODULE" in v for v in ev_hid["hard_violations"])
    assert any("GATE-42_MISSING_MANDATORY_GATE45_HANDOFF_RECORD" in v for v in ev_hid["hard_violations"])

    # Non-GATE-42 carrying foundry_v2_gate36_evidence rejected
    b_non42 = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["CUFF_V2"], "LOT-R2-1J")
    for r in b_non42["gate_receipts"]:
        if r["gate_id"] == "GATE-36":
            r["foundry_v2_gate36_evidence"] = {"active_drug_free_modules": ["GATE-36-CUFF"]}
    ev_non42 = topo_mod.evaluate_release_bundle(b_non42, topo)
    assert ev_non42["shadow_bundle_consistent"] is False
    assert any("FOUNDRY_V2_GATE36_EVIDENCE_ONLY_ALLOWED_ON_GATE42" in v for v in ev_non42["hard_violations"])

    # 2. Forged Wave-7 content receipt (fake receipt_sha256="1"*64 without foundry_v2_gate36_evidence) cannot bypass scope/tier
    b_forge = _mk_clean_bundle(topo_mod, topo, "X", "ISLET1_DESIGN_X_V090", "R1", ["SHIELD", "GY032_CHANNEL_C"], "LOT-R2-1G")
    for r in b_forge["gate_receipts"]:
        if r["gate_id"] == "GATE-42":
            g45 = r["live_gate32_debris_recall_record"]
            g45.pop("authority_scope")
            g45.pop("evidence_tier")
            g45.update({
                "stage": "GATE-32-DEBRIS-RECALL",
                "evidence_scope": "exact_product",
                "receipt_sha256": "1" * 64,
                "canonical_gate32_producer_sha256": "2" * 64,
                "parent_receipt_sha256": "3" * 64,
                "recorded_at_utc": "2026-09-12T07:30:00Z",
            })
    ev_forge = topo_mod.evaluate_release_bundle(b_forge, topo)
    assert ev_forge["shadow_bundle_consistent"] is False
    assert any("GATE-42_HANDOFF_GATE45_MISSING_AUTHORITY_SCOPE" in v for v in ev_forge["hard_violations"])
    assert any("GATE-42_HANDOFF_GATE45_MISSING_CLINICAL_EVIDENCE_TIER" in v for v in ev_forge["hard_violations"])

    # Non-Wave-7 nested evidence_scope != exact_product rejected
    b_badscope = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["SHIELD", "CUFF_V2"], "LOT-R2-1G2")
    for r in b_badscope["gate_receipts"]:
        if r["gate_id"] == "GATE-36":
            r["live_gate32_debris_recall_record"]["evidence_scope"] = "proxy_arm"
            r["gate39_cuff_stratum_coverage_record"]["evidence_scope"] = "proxy_arm"
    ev_badscope = topo_mod.evaluate_release_bundle(b_badscope, topo)
    assert ev_badscope["shadow_bundle_consistent"] is False
    assert any("GATE-36_HANDOFF_GATE45_INVALID_WAVE7_EVIDENCE_SCOPE" in v for v in ev_badscope["hard_violations"])
    assert any("GATE-36_HANDOFF_GATE39_INVALID_WAVE7_EVIDENCE_SCOPE" in v for v in ev_badscope["hard_violations"])

    # 3. Quantitative safety bounds & zero Wave-7 digests on GATE-45 and GATE-39 + derived_summary flags/stops + GATE-44 non-list stops
    b_quant = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["SHIELD", "CUFF_V2"], "LOT-R2-1DI")
    for r in b_quant["gate_receipts"]:
        if r["gate_id"] == "GATE-45":
            r["unrelated_recall_preserved"] = False
            r["debris_recall_l95_suppressed_frac"] = 0.10
            r["derived_summary"] = {"release_authorizing": False, "authority_scope": "SYNTHETIC_SELF_TEST", "hard_stops": ["FAIL"]}
        if r["gate_id"] == "GATE-36":
            r["live_gate32_debris_recall_record"]["residual_class2_recall_u95_frac"] = 0.90
            r["live_gate32_debris_recall_record"]["parent_receipt_sha256"] = "0" * 64
            r["gate39_cuff_stratum_coverage_record"]["residual_sa_ng_per_cm2"] = 99.0
            r["gate39_cuff_stratum_coverage_record"]["high_anti_peg_sera_fail"] = 2
            r["gate39_cuff_stratum_coverage_record"]["canonical_gate39_producer_sha256"] = "0" * 64
    ev_quant = topo_mod.evaluate_release_bundle(b_quant, topo)
    assert ev_quant["shadow_bundle_consistent"] is False
    for code in (
        "GATE-45_UNRELATED_RECALL_NOT_PRESERVED",
        "GATE-45_DEBRIS_RECALL_L95_BELOW_0P70_OR_INVALID",
        "DERIVED_SUMMARY_RELEASE_AUTHORIZING_NOT_TRUE",
        "DERIVED_SUMMARY_CONTAINS_HARD_STOPS",
        "GATE-36_HANDOFF_GATE45_RESIDUAL_CLASS2_RECALL_U95_EXCEEDS_0P30",
        "GATE-36_HANDOFF_GATE45_INVALID_DIGEST_PARENT_RECEIPT_SHA256",
        "GATE-36_HANDOFF_GATE39_RESIDUAL_SA_EXCEEDS_0P10",
        "GATE-36_HANDOFF_GATE39_HIGH_ANTI_PEG_SERA_FAIL_NONZERO",
        "GATE-36_HANDOFF_GATE39_INVALID_DIGEST_CANONICAL_GATE39_PRODUCER_SHA256",
    ):
        assert any(code in v for v in ev_quant["hard_violations"]), (code, ev_quant["hard_violations"])

    b_g44nl = _mk_clean_bundle(topo_mod, topo, "A", "ISLET1_DESIGN_A_V080_REF", "R1", [], "LOT-R2-1F")
    for r in b_g44nl["gate_receipts"]:
        if r["gate_id"] == "GATE-44":
            r["diagnostics"] = {"gate31_dec134_co_check": {"verdict": "PASS_GATE_31_COUPLED_CAO2_LOT", "exit_code": 0, "release_authorizing": True, "hard_stops": "NONLIST"}}
    ev_g44nl = topo_mod.evaluate_release_bundle(b_g44nl, topo)
    assert ev_g44nl["shadow_bundle_consistent"] is False
    assert any("GATE44_DIAGNOSTICS_COCHECK_CONTAINS_HARD_STOPS_OR_HOLDS" in v for v in ev_g44nl["hard_violations"])

    # 4. Undeclared GATE-34 on Design A v0.8.0 & True==1 alias conflict blocked
    b_u34 = _mk_clean_bundle(topo_mod, topo, "A", "ISLET1_DESIGN_A_V080_REF", "R1", [], "LOT-R2-1Q")
    b_u34["gate_receipts"].append(topo_mod._mk_gate_receipt("GATE-34", "LOT-R2-1Q", "ISLET1_DESIGN_A_V080_REF"))
    ev_u34 = topo_mod.evaluate_release_bundle(b_u34, topo)
    assert ev_u34["shadow_bundle_consistent"] is False
    assert any("UNDECLARED_GATE34_REJECTED" in v for v in ev_u34["hard_violations"])

    ad_bool_int = topo_mod.adapt_gate_envelope(
        topo_mod._mk_gate_receipt("GATE-38", "LOT-R2-1R", "ISLET1_DESIGN_B_V090", extra={"joint": {"x": True}, "five_transgene_joint": {"x": 1}}),
        topo,
    )
    assert any("CONFLICTING_ALIAS_KEYS_JOINT" in v for v in ad_bool_int["scope_violations"])

    # 5. The historical four-module record remains order-invariant and stays on hold.
    mods4 = ["SHIELD", "CUFF_V2", "INS_L82I", "INVVAX"]
    b4 = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", mods4, "LOT-R2-4MOD")
    old36 = next(r for r in b4["gate_receipts"] if r["gate_id"] == "GATE-36")
    b4["gate_receipts"] = [r for r in b4["gate_receipts"] if r["gate_id"] != "GATE-36"]
    b4["gate_receipts"].extend([
        {"gate_source": "GATE-36-SHIELD", "lot_id": "LOT-R2-4MOD", "bank_id": b4["bank_id"], "product_id": "ISLET1_DESIGN_B_V090", "decision": "PASS_GATE_36_SHIELD", "authority_scope": "CLINICAL_LOT_RELEASE", "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB", "archive_sha256": "1" * 64, "live_gate32_debris_recall_record": old36["live_gate32_debris_recall_record"]},
        {"gate_source": "GATE-36-CUFF", "lot_id": "LOT-R2-4MOD", "bank_id": b4["bank_id"], "product_id": "ISLET1_DESIGN_B_V090", "decision": "PASS_GATE_36_CUFF", "authority_scope": "CLINICAL_LOT_RELEASE", "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB", "archive_sha256": "2" * 64, "gate39_cuff_stratum_coverage_record": old36["gate39_cuff_stratum_coverage_record"]},
        {"gate_source": "GATE-36-INS", "lot_id": "LOT-R2-4MOD", "bank_id": b4["bank_id"], "product_id": "ISLET1_DESIGN_B_V090", "decision": "PASS_GATE_36_INS", "authority_scope": "CLINICAL_LOT_RELEASE", "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB", "archive_sha256": "3" * 64},
        {"gate_source": "GATE-36-INVVAX", "lot_id": "LOT-R2-4MOD", "bank_id": b4["bank_id"], "product_id": "ISLET1_DESIGN_B_V090", "decision": "PASS_GATE_36_INVVAX", "authority_scope": "CLINICAL_LOT_RELEASE", "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB", "archive_sha256": "4" * 64},
    ])
    ev4_a = topo_mod.evaluate_release_bundle(b4, topo, historical_replay=True)
    ev4_b = topo_mod.evaluate_release_bundle(
        {**b4, "gate_receipts": list(reversed(b4["gate_receipts"]))}, topo, historical_replay=True,
    )
    assert ev4_a["hard_violations"] == []
    assert ev4_a["hold_reasons"] == ["DEC154_HISTORICAL_REPLAY_ONLY"]
    assert ev4_a["shadow_bundle_consistent"] is False
    assert ev4_a["bundle_evaluation_sha256"] == ev4_b["bundle_evaluation_sha256"]

    # The three retained modules still pass the current shadow check in either order.
    b3 = {
        **b4,
        "optional_modules": [m for m in mods4 if m != "INS_L82I"],
        "gate_receipts": [r for r in b4["gate_receipts"] if r.get("gate_source") != "GATE-36-INS"],
    }
    ev3 = topo_mod.evaluate_release_bundle(b3, topo)
    ev3_rev = topo_mod.evaluate_release_bundle({**b3, "gate_receipts": list(reversed(b3["gate_receipts"]))}, topo)
    assert ev3["shadow_bundle_consistent"] is True and ev3["release_authorizing"] is False
    assert ev3["bundle_evaluation_sha256"] == ev3_rev["bundle_evaluation_sha256"]

    # 6. verify_iip0057 <-> topology parity across COMPANION_CUFF_STRATUM_COVERAGE + release_authorizing=False vs True
    arm_m, _ = v57.load_and_verify_arm_manifest(ROOT / "data/protocols/wave6_canonical_arm_manifest.json")
    cf_obs, _ = v57.make_authenticated_gate34_fixture_and_store("cuff", arm_manifest=arm_m, store_key_mode="both")
    g39_comp_ok = v57.seal_evidence_record({
        **cf_obs["gate39_cuff_stratum_coverage_record"],
        "authority_scope": "COMPANION_CUFF_STRATUM_COVERAGE",
        "release_authorizing": False,
        "bank_qualified": False,
        "promotion_authorized": False,
    })
    obs_comp_ok = {**cf_obs, "gate39_cuff_stratum_coverage_record": g39_comp_ok}
    r57_ok = v57.evaluate_gate36_cuff_v2(obs_comp_ok, arm_m, trusted_evidence_store=v57.build_trusted_store_for_obs(obs_comp_ok, store_key_mode="both"))
    assert r57_ok["verdict"] == "PASS" and r57_ok["promotion_authorized"] is True
    assert topo_mod.adapt_gate_envelope(g39_comp_ok, topo)["scope_violations"] == []

    g39_comp_ra = v57.seal_evidence_record({
        **cf_obs["gate39_cuff_stratum_coverage_record"],
        "authority_scope": "COMPANION_CUFF_STRATUM_COVERAGE",
        "release_authorizing": True,
        "promotion_authorized": False,
    })
    obs_comp_ra = {**cf_obs, "gate39_cuff_stratum_coverage_record": g39_comp_ra}
    r57_bad = v57.evaluate_gate36_cuff_v2(obs_comp_ra, arm_m, trusted_evidence_store=v57.build_trusted_store_for_obs(obs_comp_ra, store_key_mode="both"))
    assert r57_bad["verdict"] == "FAIL" and r57_bad["promotion_authorized"] is False
    assert any("SCOPE_PROMOTION_BLOCKED" in v for v in topo_mod.adapt_gate_envelope(g39_comp_ra, topo)["scope_violations"])


def test_13_stage3_medium01_02_03_05_and_low02_03_05_regressions() -> None:
    """Comprehensive Stage-3 regressions closing S3-MEDIUM-01/02/03/05 and S3-LOW-02/03/05."""
    topo_mod = _load_mod("scripts/verify_stage0_master_gate_topology.py", "openislet_master_topo_t13")
    v57 = _load_mod("scripts/verify_iip0057_foundry_v2_shield_invvax_insl82i_cuffv2.py", "openislet_v57_t13")
    v67 = _load_mod("scripts/verify_iip0067_po2_excursion_cadence_gate.py", "openislet_v67_t13")
    v68 = _load_mod("scripts/verify_iip0068_gate32_parta_stratified_and_gate36_bridge.py", "openislet_v68_t13")
    v7 = _load_mod("scripts/verify_wave7_cellgemma_2p24_rebase.py", "openislet_v7_t13")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))

    # --- S3-MEDIUM-01: Unconditional fv2_ev checks (stage/lot_id/product_id/module_producer_receipt_sha256s/self-hash/stops) ---
    py, by, ly, ry = "ISLET1_DESIGN_Y_V3", "MCB-Y-S3", "LOT-Y-S3-001", "R3P"
    mat_y = v7._mk_r8_mat(py, by, ly, "2026-09-10T08:00:00Z")
    g32_w7 = v7._sign_receipt({
        "stage": "GATE-32-DEBRIS-RECALL",
        "verdict": "PASS",
        "product_id": py,
        "bank_id": by,
        "lot_id": ly,
        "route_id": ry,
        "evidence_scope": "exact_product",
        "recorded_at_utc": "2026-09-12T07:30:00Z",
        "parent_receipt_sha256": mat_y["receipt_sha256"],
        "canonical_gate32_producer_sha256": "7" * 64,
        "producer_gate_id": "GATE-45",
        "part_a_on_target_unblocked_u95": 0.2831,
        "trackb_atg_triggered": False,
        "source_observation_sha256": "8" * 64,
        "enrollment_roster_sha256": "9" * 64,
        "debris_recall_verdict": "PASS_DEBRIS_RECALL_FULL_CREDIT",
    })
    g39_w7 = v7._sign_receipt({
        "stage": "GATE-39-CUFF-STRATUM",
        "verdict": "PASS",
        "product_id": py,
        "bank_id": by,
        "lot_id": ly,
        "route_id": ry,
        "evidence_scope": "exact_product",
        "recorded_at_utc": "2026-09-12T08:00:00Z",
        "parent_receipt_sha256": mat_y["receipt_sha256"],
        "canonical_gate39_producer_sha256": "e" * 64,
        "source_observation_sha256": "f" * 64,
        "cuff_stratum_verdict": "PASS_GATE39_CUFF_STRATUM_COVERAGE",
        "cuff_present": True,
        "streptavidin_free_cuff_verified": True,
    })
    fv2_base = {
        "stage": "GATE-36-FOUNDRY-V2",
        "verdict": "PASS",
        "product_id": py,
        "bank_id": by,
        "lot_id": ly,
        "route_id": ry,
        "evidence_scope": "exact_product",
        "recorded_at_utc": "2026-09-13T08:00:00Z",
        "parent_receipt_sha256": mat_y["receipt_sha256"],
        "canonical_gate36_producer_sha256": "6" * 64,
        "canonical_gate36_verdict": "PASS",
        "foundry_v2_module_scope": "INTRINSIC_CUFF_BIOLOGICS_NO_EXOGENOUS_SHIELD",
        "active_drug_free_modules": ["GATE-36-CUFF"],
        "module_producer_receipt_sha256s": {"GATE-36-CUFF": "a" * 64},
        "exogenous_shield_excluded_from_drug_free_scope": True,
        "live_gate32_debris_recall_receipt": g32_w7,
        "gate39_cuff_stratum_coverage_receipt": g39_w7,
        "matched_foundry_exposure_verified": True,
    }
    fv2_missing = {k: v for k, v in fv2_base.items() if k not in ("stage", "lot_id", "product_id", "module_producer_receipt_sha256s")}
    fv2_missing["receipt_sha256"] = "1" * 64
    fv2_missing["hard_stops"] = ["STOP_FV2"]
    fv2_missing["holds"] = "NONLIST"
    fv2_missing["failures"] = ["FAIL_FV2"]
    ad_fv2_miss = topo_mod.adapt_gate_envelope(
        topo_mod._mk_gate_receipt("GATE-42", ly, py, extra={"foundry_v2_gate36_evidence": fv2_missing}),
        topo,
    )
    for code in (
        "FOUNDRY_V2_GATE36_EVIDENCE_STAGE_INVALID",
        "FOUNDRY_V2_GATE36_EVIDENCE_MISSING_OR_INVALID_LOT_ID",
        "FOUNDRY_V2_GATE36_EVIDENCE_MISSING_OR_INVALID_PRODUCT_ID",
        "FOUNDRY_V2_GATE36_EVIDENCE_RECEIPT_SHA256_TAMPERED",
        "FOUNDRY_V2_GATE36_EVIDENCE_INVALID_MODULE_PRODUCER_SHA256S",
        "FOUNDRY_V2_GATE36_EVIDENCE_CONTAINS_HARD_STOPS_OR_INVALID_TYPE",
        "FOUNDRY_V2_GATE36_EVIDENCE_CONTAINS_HOLDS_OR_INVALID_TYPE",
        "FOUNDRY_V2_GATE36_EVIDENCE_CONTAINS_FAILURES_OR_INVALID_TYPE",
    ):
        assert any(code in v for v in ad_fv2_miss["scope_violations"]), (code, ad_fv2_miss["scope_violations"])

    # Tampered Wave-7 self-hash on nested GATE-45 / GATE-39 cannot silently fall back even when authority_scope + evidence_tier are present
    g32_tampered = {**g32_w7, "authority_scope": "CLINICAL_LOT_RELEASE", "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB"}
    g39_tampered = {**g39_w7, "authority_scope": "COMPONENT_QUALIFICATION_ONLY", "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB"}
    b_tamp = _mk_clean_bundle(topo_mod, topo, "Y", py, ry, ["SHIELD", "CUFF_V2", "GY032_CHANNEL_C"], ly)
    for r in b_tamp["gate_receipts"]:
        if r["gate_id"] == "GATE-45":
            r["source_observation_sha256"] = g32_w7["source_observation_sha256"]
            r["enrollment_roster_sha256"] = g32_w7["enrollment_roster_sha256"]
            r["part_a_on_target_unblocked_u95"] = g32_w7["part_a_on_target_unblocked_u95"]
        if r["gate_id"] == "GATE-36":
            r["live_gate32_debris_recall_record"]["source_observation_sha256"] = g32_w7["source_observation_sha256"]
            r["live_gate32_debris_recall_record"]["enrollment_roster_sha256"] = g32_w7["enrollment_roster_sha256"]
            r["live_gate32_debris_recall_record"]["part_a_on_target_unblocked_u95"] = g32_w7["part_a_on_target_unblocked_u95"]
        if r["gate_id"] == "GATE-39":
            r["source_observation_sha256"] = g39_w7["source_observation_sha256"]
        if r["gate_id"] == "GATE-42":
            r["live_gate32_debris_recall_record"] = g32_tampered
            r["gate39_cuff_stratum_coverage_record"] = g39_tampered
    ev_tamp = topo_mod.evaluate_release_bundle(b_tamp, topo)
    assert ev_tamp["shadow_bundle_consistent"] is False
    assert any("GATE-42_HANDOFF_GATE45_WAVE7_RECEIPT_SHA256_TAMPERED" in v for v in ev_tamp["hard_violations"])
    assert any("GATE-42_HANDOFF_GATE39_WAVE7_RECEIPT_SHA256_TAMPERED" in v for v in ev_tamp["hard_violations"])

    # Signed top-level Wave-7 receipt passes self-hash; mutating any field fails WAVE7_RECEIPT_SHA256_TAMPERED
    w7_top_ok = v7._sign_receipt({
        **topo_mod._mk_gate_receipt("GATE-42", ly, py),
        "stage": "GATE-42-GY032-CHANNEL-C",
    })
    assert topo_mod.adapt_gate_envelope(w7_top_ok, topo)["scope_violations"] == []
    w7_top_bad = {**w7_top_ok, "bank_id": "TAMPERED-BANK"}
    assert any("WAVE7_RECEIPT_SHA256_TAMPERED" in v for v in topo_mod.adapt_gate_envelope(w7_top_bad, topo)["scope_violations"])

    # Nested identity containers reject '0'*64 and non-hex64 digests on top-level AND handoffs
    ad_id_dig = topo_mod.adapt_gate_envelope(
        topo_mod._mk_gate_receipt(
            "GATE-34",
            ly,
            py,
            extra={
                "source_assay_identity": {"construct_manifest_sha256": "0" * 64},
                "assay_identity": {"source_observation_sha256": "not-hex"},
                "derived_summary": {"enrollment_roster_sha256": "0" * 64},
            },
        ),
        topo,
    )
    assert any("INVALID_OR_ZERO_HEX64_DIGEST_SOURCE_ASSAY_IDENTITY_CONSTRUCT_MANIFEST_SHA256" in v for v in ad_id_dig["scope_violations"])
    assert any("INVALID_OR_ZERO_HEX64_DIGEST_ASSAY_IDENTITY_SOURCE_OBSERVATION_SHA256" in v for v in ad_id_dig["scope_violations"])
    assert any("INVALID_OR_ZERO_HEX64_DIGEST_DERIVED_SUMMARY_ENROLLMENT_ROSTER_SHA256" in v for v in ad_id_dig["scope_violations"])

    b_ndig = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["SHIELD", "CUFF_V2"], "LOT-S3-NDIG")
    for r in b_ndig["gate_receipts"]:
        if r["gate_id"] == "GATE-36":
            r["live_gate32_debris_recall_record"]["assay_identity"] = {"construct_manifest_sha256": "0" * 64}
            r["gate39_cuff_stratum_coverage_record"]["source_assay_identity"] = {"archive_sha256": "bad"}
    ev_ndig = topo_mod.evaluate_release_bundle(b_ndig, topo)
    assert ev_ndig["shadow_bundle_consistent"] is False
    assert any("GATE-36_HANDOFF_GATE45_INVALID_OR_ZERO_HEX64_DIGEST_IN_ASSAY_IDENTITY_CONSTRUCT_MANIFEST_SHA256" in v for v in ev_ndig["hard_violations"])
    assert any("GATE-36_HANDOFF_GATE39_INVALID_OR_ZERO_HEX64_DIGEST_IN_SOURCE_ASSAY_IDENTITY_ARCHIVE_SHA256" in v for v in ev_ndig["hard_violations"])

    # g42_w7_cuff_requires_g45 triggers whenever g42_cuff_mod is True EVEN WITHOUT foundry_v2_gate36_evidence
    b_cuff_nofv2 = _mk_clean_bundle(topo_mod, topo, "Y", py, ry, ["CUFF_V2", "GY032_CHANNEL_C"], "LOT-S3-NOFV2")
    for r in b_cuff_nofv2["gate_receipts"]:
        if r["gate_id"] == "GATE-42":
            r["active_drug_free_modules"] = ["GATE-36-CUFF"]
    ev_cuff_nofv2 = topo_mod.evaluate_release_bundle(b_cuff_nofv2, topo)
    assert ev_cuff_nofv2["shadow_bundle_consistent"] is False
    assert any("GATE-42_MISSING_MANDATORY_GATE45_HANDOFF_RECORD" in v for v in ev_cuff_nofv2["hard_violations"])

    # --- S3-MEDIUM-02: Catch-all UNDECLARED_GATE_FOR_ARM_OR_ROUTE_REJECTED + Arm A forbids GATE-37 ---
    assert "GATE-37" in topo["arm_applicability_matrix"]["A"]["forbidden_gates"]
    for arm_c, pid_c, rt_c in (
        ("A", "ISLET1_DESIGN_A_V080_REF", "R1"),
        ("B", "ISLET1_DESIGN_B_V090", "R2"),
        ("X", "ISLET1_DESIGN_X_V090", "R1"),
        ("Y", "ISLET1_DESIGN_Y_V3", "R3P"),
        ("D", "ISLET1_DESIGN_D1B_LEAN_K2", "R4"),
    ):
        b_g37 = _mk_clean_bundle(topo_mod, topo, arm_c, pid_c, rt_c, [], f"LOT-S3-G37-{arm_c}")
        b_g37["gate_receipts"].append(topo_mod._mk_gate_receipt("GATE-37", f"LOT-S3-G37-{arm_c}", pid_c))
        ev_g37 = topo_mod.evaluate_release_bundle(b_g37, topo)
        assert ev_g37["shadow_bundle_consistent"] is False, arm_c
        assert any("UNDECLARED_GATE_FOR_ARM_OR_ROUTE_REJECTED: GATE-37" in v for v in ev_g37["hard_violations"]), arm_c
        if arm_c == "A":
            assert any("FORBIDDEN_GATE_FOR_ARM_A: GATE-37" in v for v in ev_g37["hard_violations"])
    for arm_c, pid_c, rt_c in (
        ("Y", "ISLET1_DESIGN_Y_V3", "R3P"),
        ("D", "ISLET1_DESIGN_D1B_LEAN_K2", "R4"),
        ("Z", "ISLET1_ARM_Z_ENSC_V090", "R4"),
    ):
        b_g28 = _mk_clean_bundle(topo_mod, topo, arm_c, pid_c, rt_c, [], f"LOT-S3-G28-{arm_c}")
        b_g28["gate_receipts"].append(topo_mod._mk_gate_receipt("GATE-28", f"LOT-S3-G28-{arm_c}", pid_c))
        ev_g28 = topo_mod.evaluate_release_bundle(b_g28, topo)
        assert ev_g28["shadow_bundle_consistent"] is False, arm_c
        assert any("UNDECLARED_GATE_FOR_ARM_OR_ROUTE_REJECTED: GATE-28" in v for v in ev_g28["hard_violations"]), arm_c

    # --- S3-MEDIUM-03: Top-level stop lists, GATE-45 base verdict/retirement/cap_f, GATE-44 diagnostics lot/product & co-check decision ---
    for bad_stop in (
        {"hard_stops": ["HS1"]},
        {"holds": ["H1"]},
        {"failures": ["F1"]},
        {"hard_stops": "NOT_A_LIST"},
        {"reasons": ["FAIL_HIDDEN"]},
        {"reasons": ["HOLD_HIDDEN"]},
        {"reasons": ["BLOCK_HIDDEN"]},
        {"reasons": ["REJECT_HIDDEN"]},
        {"reasons": "NOT_A_LIST"},
    ):
        ad_st = topo_mod.adapt_gate_envelope(
            topo_mod._mk_gate_receipt("GATE-34", "LOT-S3-M03", "ISLET1_DESIGN_B_V090", extra=bad_stop),
            topo,
        )
        assert ad_st["decision_passes"] is False and len(ad_st["scope_violations"]) > 0, (bad_stop, ad_st)

    b_g45_f = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["SHIELD"], "LOT-S3-G45")
    for r in b_g45_f["gate_receipts"]:
        if r["gate_id"] == "GATE-45":
            r["gate32_base_verdict"] = "HOLD_PARTIAL_EPITOPE_COVERAGE_GRADED_CAP"
            r["trackb_retirement_authorized"] = False
            r["channel_a_credit_cap_f"] = 0.0
    ev_g45_f = topo_mod.evaluate_release_bundle(b_g45_f, topo)
    assert ev_g45_f["shadow_bundle_consistent"] is False
    assert any("GATE-45_GATE32_BASE_VERDICT_NOT_PASSING" in v for v in ev_g45_f["hard_violations"])
    assert any("GATE-45_TRACKB_RETIREMENT_NOT_AUTHORIZED" in v for v in ev_g45_f["hard_violations"])
    assert any("GATE-45_CHANNEL_A_CREDIT_CAP_F_INVALID_OR_NONPOSITIVE" in v for v in ev_g45_f["hard_violations"])

    b_g44_d = _mk_clean_bundle(topo_mod, topo, "A", "ISLET1_DESIGN_A_V080_REF", "R1", [], "LOT-S3-G44")
    for r in b_g44_d["gate_receipts"]:
        if r["gate_id"] == "GATE-44":
            r["applicable"] = False
            r["diagnostics"] = {
                "lot_id": "LOT-OTHER",
                "product_id": "ISLET1_DESIGN_X_V090",
                "gate31_dec134_co_check": {
                    "verdict": "PASS_GATE_31_COUPLED_CAO2_LOT",
                    "status": "FAIL_HARD_STOP",
                    "pass": False,
                    "exit_code": 0,
                    "release_authorizing": True,
                },
                "trace_metrics": {
                    "valid": False,
                    "min_po2_l95_mmhg": 8.5,
                    "conservative_upper_bound_h": 6.2,
                },
            }
    ev_g44_d = topo_mod.evaluate_release_bundle(b_g44_d, topo)
    assert ev_g44_d["shadow_bundle_consistent"] is False
    for code in (
        "GATE44_NOT_APPLICABLE_OR_INVALID",
        "GATE44_DIAGNOSTICS_LOT_ID_MISMATCH",
        "GATE44_DIAGNOSTICS_PRODUCT_ID_MISMATCH",
        "GATE44_DIAGNOSTICS_COCHECK: CONTRADICTORY_DECISION_FIELDS",
        "GATE44_DIAGNOSTICS_TRACE_METRICS_NOT_VALID",
        "GATE44_DIAGNOSTICS_TRACE_METRICS_MIN_PO2_L95_BELOW_10MMHG",
        "GATE44_DIAGNOSTICS_TRACE_METRICS_CONSERVATIVE_UPPER_BOUND_OUT_OF_RANGE",
    ):
        assert any(code in v for v in ev_g44_d["hard_violations"]), (code, ev_g44_d["hard_violations"])

    # --- S3-MEDIUM-05: Real verify_iip0068 keys, bank_qualified strict bool, nested stops/reasons, positive PASS reasons preserved ---
    obs68_ok = v68.build_reference_passing_gate45_observation()
    obs68_ok["assay_identity"] = {
        "record_id": "REC-S3-68",
        "lot_id": "LOT-S3-68",
        "product_id": "ISLET1_DESIGN_B_V090",
        "bank_id": "BANK-B-S3",
        "bank_origin": "allogeneic_hiPSC",
        "construct_manifest_sha256": "a" * 64,
        "canonical_arm_manifest_sha256": topo_mod._sha256_file(ROOT / "data/protocols/wave6_canonical_arm_manifest.json"),
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
    }
    raw68_ok = v68.evaluate_gate45_stratified_debris_and_bridge(obs68_ok)
    assert len(raw68_ok["reasons"]) >= 2
    ad68_ok = topo_mod.adapt_gate_envelope(raw68_ok, topo)
    assert ad68_ok["decision_passes"] is True and ad68_ok["scope_violations"] == []

    # Poison real verify_iip0068 quantitative keys inside derived_summary
    raw68_bad = json.loads(json.dumps(raw68_ok))
    raw68_bad["derived_summary"]["f_blockable_share_l95"] = 0.55
    raw68_bad["derived_summary"]["residual_unblocked_class_ii_u95"] = 0.45
    raw68_bad["derived_summary"]["unrelated_recall_retained_l95"] = 0.72
    raw68_bad["derived_summary"]["part_a_on_target_min_mean_suppression_pct"] = 62.0
    ad68_bad = topo_mod.adapt_gate_envelope(raw68_bad, topo)
    for code in (
        "F_BLOCKABLE_SHARE_L95_BELOW_0P70_OR_INVALID",
        "RESIDUAL_UNBLOCKED_CLASS_II_U95_EXCEEDS_0P30_OR_INVALID",
        "UNRELATED_RECALL_RETAINED_L95_BELOW_0P80_OR_INVALID",
        "PART_A_MIN_MEAN_SUPPRESSION_PCT_OUT_OF_RANGE",
    ):
        assert any(code in v for v in ad68_bad["scope_violations"]), (code, ad68_bad["scope_violations"])

    # bank_qualified checks (top-level & nested)
    ad_bq_false = topo_mod.adapt_gate_envelope(
        topo_mod._mk_gate_receipt("GATE-34", "LOT-BQ", "ISLET1_DESIGN_B_V090", extra={"bank_qualified": False}),
        topo,
    )
    assert any("BANK_QUALIFIED_FALSE_REJECTED_ON_CLINICAL_OR_BANK_SCOPE" in v for v in ad_bq_false["scope_violations"])
    ad_bq_bank = topo_mod.adapt_gate_envelope(
        topo_mod._mk_gate_receipt("GENOMIC-QC-GY006", "LOT-BQ", "ISLET1_DESIGN_B_V090", extra={"bank_qualified": False}),
        topo,
    )
    assert any("BANK_QUALIFIED_FALSE_REJECTED_ON_CLINICAL_OR_BANK_SCOPE" in v for v in ad_bq_bank["scope_violations"])
    ad_bq_nonbool = topo_mod.adapt_gate_envelope(
        topo_mod._mk_gate_receipt("GATE-34", "LOT-BQ", "ISLET1_DESIGN_B_V090", extra={"bank_qualified": 1}),
        topo,
    )
    assert any("bank_qualified must be strict bool" in v for v in ad_bq_nonbool["scope_violations"])
    ad_bq_g39 = topo_mod.adapt_gate_envelope(
        topo_mod._mk_gate_receipt("GATE-39", "LOT-BQ", "ISLET1_DESIGN_B_V090", extra={"bank_qualified": True}),
        topo,
    )
    assert any("BANK_QUALIFIED_TRUE_BLOCKED" in v for v in ad_bq_g39["scope_violations"])

    b_nst = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["SHIELD", "CUFF_V2"], "LOT-S3-NST")
    for r in b_nst["gate_receipts"]:
        if r["gate_id"] == "GATE-36":
            r["live_gate32_debris_recall_record"]["bank_qualified"] = False
            r["live_gate32_debris_recall_record"]["hard_stops"] = ["STOP_45"]
            r["live_gate32_debris_recall_record"]["reasons"] = ["FAIL_45_NESTED"]
            r["gate39_cuff_stratum_coverage_record"]["bank_qualified"] = True
            r["gate39_cuff_stratum_coverage_record"]["failures"] = ["FAIL_39"]
            r["gate39_cuff_stratum_coverage_record"]["reasons"] = ["HOLD_39_NESTED"]
    ev_nst = topo_mod.evaluate_release_bundle(b_nst, topo)
    assert ev_nst["shadow_bundle_consistent"] is False
    for code in (
        "GATE-36_HANDOFF_GATE45_BANK_NOT_QUALIFIED",
        "GATE-36_HANDOFF_GATE45: CONTAINS_HARD_STOPS",
        "GATE-36_HANDOFF_GATE45: REASONS_CONTAINS_FAILURE_OR_HOLD_CODE",
        "GATE-36_HANDOFF_GATE39_BANK_QUALIFIED_BLOCKED",
        "GATE-36_HANDOFF_GATE39: CONTAINS_FAILURES",
        "GATE-36_HANDOFF_GATE39: REASONS_CONTAINS_FAILURE_OR_HOLD_CODE",
    ):
        assert any(code in v for v in ev_nst["hard_violations"]), (code, ev_nst["hard_violations"])

    # An intact diagnostic trace cannot override the geometry hold
    raw67_ok = v67.evaluate_gate44_po2_excursion_cadence(v67.build_reference_passing_gate44_lot(), run_gate31_co_check=True)
    lot67 = raw67_ok["lot_id"]
    req_x = topo_mod.compute_required_gates(topo, arm_code="X", route_id="R1")["required_gates"]
    x_recs = [topo_mod._mk_gate_receipt(g, lot67, "ISLET1_DESIGN_X_V090") for g in req_x if g != "GATE-44"]
    x_recs.append({**raw67_ok, "bank_id": "BANK-ISLET1_DESIG", "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB"})
    ev_67_ok = topo_mod.evaluate_release_bundle(
        {"lot_id": lot67, "arm_code": "X", "product_id": "ISLET1_DESIGN_X_V090", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": x_recs},
        topo,
    )
    assert ev_67_ok["shadow_bundle_consistent"] is False
    assert "GATE44_DIAGNOSTICS_COCHECK_COMPONENT_NOT_QUALIFIED" in ev_67_ok["hard_violations"]
    assert "GATE44_TRACE_REPLAY_MISSING_OR_INCONSISTENT" not in ev_67_ok["hard_violations"]

    # --- S3-LOW-02: GATE-42 foundry_v2_gate36_evidence missing declared INS_L82I module rejected ---
    b_l02 = _mk_clean_bundle(topo_mod, topo, "Y", py, ry, ["CUFF_V2", "INS_L82I", "GY032_CHANNEL_C"], ly)
    fv2_cuff_only = v7._sign_receipt(fv2_base)
    for r in b_l02["gate_receipts"]:
        if r["gate_id"] == "GATE-39":
            r["source_observation_sha256"] = g39_w7["source_observation_sha256"]
        if r["gate_id"] == "GATE-36":
            r["gate39_cuff_stratum_coverage_record"]["source_observation_sha256"] = g39_w7["source_observation_sha256"]
        if r["gate_id"] == "GATE-42":
            r["bank_id"] = by
            r.pop("gate39_cuff_stratum_coverage_record", None)
            r["foundry_v2_gate36_evidence"] = fv2_cuff_only
    ev_l02 = topo_mod.evaluate_release_bundle(b_l02, topo, historical_replay=True)
    assert ev_l02["shadow_bundle_consistent"] is False
    assert any("GATE-42_FOUNDRY_V2_MISSING_DECLARED_INS_L82I_MODULE" in v for v in ev_l02["hard_violations"])

    # --- S3-LOW-03: GATE-36-FOUNDRY-V2 cannot satisfy SHIELD or INVVAX on multi-module bundles ---
    for excl_mod in ("SHIELD", "INVVAX"):
        mods_l03 = [excl_mod, "CUFF_V2"]
        b_l03 = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", mods_l03, f"LOT-S3-L03-{excl_mod}")
        old36 = next(r for r in b_l03["gate_receipts"] if r["gate_id"] == "GATE-36")
        b_l03["gate_receipts"] = [r for r in b_l03["gate_receipts"] if r["gate_id"] != "GATE-36"]
        fv2_g36 = {k: v for k, v in old36.items() if k != "gate_id"}
        fv2_g36["gate_source"] = "GATE-36-FOUNDRY-V2"
        b_l03["gate_receipts"].append(fv2_g36)
        ev_l03 = topo_mod.evaluate_release_bundle(b_l03, topo)
        assert ev_l03["shadow_bundle_consistent"] is False, excl_mod
        assert any("GATE36_FOUNDRY_V2_CANNOT_SATISFY_EXCLUDED_MODULES" in v for v in ev_l03["hard_violations"]), (excl_mod, ev_l03["hard_violations"])

    # --- S3-LOW-05 parity: bank_qualified=True on GATE-39 fails BOTH verify_iip0057 and topology ---
    arm_m, _ = v57.load_and_verify_arm_manifest(ROOT / "data/protocols/wave6_canonical_arm_manifest.json")
    cf_obs, _ = v57.make_authenticated_gate34_fixture_and_store("cuff", arm_manifest=arm_m, store_key_mode="both")
    for sc in ("COMPONENT_QUALIFICATION_ONLY", "COMPANION_CUFF_STRATUM_COVERAGE"):
        g39_bq = v57.seal_evidence_record({
            **cf_obs["gate39_cuff_stratum_coverage_record"],
            "authority_scope": sc,
            "bank_qualified": True,
            "promotion_authorized": False,
        })
        obs_bq = {**cf_obs, "gate39_cuff_stratum_coverage_record": g39_bq}
        r57_bq = v57.evaluate_gate36_cuff_v2(obs_bq, arm_m, trusted_evidence_store=v57.build_trusted_store_for_obs(obs_bq, store_key_mode="both"))
        assert r57_bq["verdict"] == "FAIL" and r57_bq["promotion_authorized"] is False, (sc, r57_bq)
        assert any("BANK_QUALIFIED_TRUE_BLOCKED" in v for v in topo_mod.adapt_gate_envelope(g39_bq, topo)["scope_violations"]), sc

    # --- Stage-3 Review Deepening Regressions (Attacks A/B/C/D/E/F) ---
    # 1. fv2_ev *_record alias bypass, omitted nested receipts under GATE-36-CUFF, route_id mismatch, bank_qualified=True
    g32_uns = {
        "producer_gate_id": "GATE-45", "lot_id": ly, "product_id": py,
        "decision": "PASS_DEBRIS_RECALL_FULL_CREDIT", "part_a_on_target_unblocked_u95": 0.25,
        "trackb_atg_triggered": False, "source_observation_sha256": "8" * 64, "enrollment_roster_sha256": "9" * 64,
        "authority_scope": "CLINICAL_LOT_RELEASE", "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
    }
    g39_uns = {
        "lot_id": ly, "product_id": py, "verdict": "PASS_GATE39_CUFF_STRATUM_COVERAGE",
        "cuff_present": True, "streptavidin_free_cuff_verified": True, "source_observation_sha256": "f" * 64,
        "authority_scope": "COMPONENT_QUALIFICATION_ONLY", "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
    }
    fv2_rec_alias = v7._sign_receipt({
        **{k: v for k, v in fv2_base.items() if k not in ("live_gate32_debris_recall_receipt", "gate39_cuff_stratum_coverage_receipt")},
        "route_id": "R4",
        "bank_qualified": True,
        "live_gate32_debris_recall_record": g32_uns,
        "gate39_cuff_stratum_coverage_record": g39_uns,
    })
    b_fv2_alias = _mk_clean_bundle(topo_mod, topo, "Y", py, ry, ["CUFF_V2", "GY032_CHANNEL_C"], ly)
    for r in b_fv2_alias["gate_receipts"]:
        if r["gate_id"] == "GATE-39":
            r["source_observation_sha256"] = "f" * 64
        if r["gate_id"] == "GATE-36":
            r["gate39_cuff_stratum_coverage_record"]["source_observation_sha256"] = "f" * 64
        if r["gate_id"] == "GATE-42":
            r["bank_id"] = by
            r.pop("gate39_cuff_stratum_coverage_record", None)
            r["foundry_v2_gate36_evidence"] = fv2_rec_alias
    ev_fv2_alias = topo_mod.evaluate_release_bundle(b_fv2_alias, topo)
    assert ev_fv2_alias["shadow_bundle_consistent"] is False
    for code in (
        "FOUNDRY_V2_GATE36_EVIDENCE_BANK_QUALIFIED_BLOCKED",
        "FOUNDRY_V2_GATE36_EVIDENCE_MISSING_GATE32_RECEIPT",
        "FOUNDRY_V2_GATE36_EVIDENCE_MISSING_GATE39_RECEIPT",
        "GATE-42_FOUNDRY_V2_ROUTE_ID_MISMATCH",
        "GATE-42_HANDOFF_GATE45_WAVE7_RECEIPT_SHA256_TAMPERED",
        "GATE-42_HANDOFF_GATE39_WAVE7_RECEIPT_SHA256_TAMPERED",
    ):
        assert any(code in v for v in ev_fv2_alias["hard_violations"]), (code, ev_fv2_alias["hard_violations"])

    # 2. Stripped receipt_sha256 on Wave-7 receipt carrying stage (top-level & nested)
    ad_strip_top = topo_mod.adapt_gate_envelope(
        {**topo_mod._mk_gate_receipt("GATE-42", ly, py), "stage": "GATE-42-GY032-CHANNEL-C"}, topo
    )
    assert any("WAVE7_RECEIPT_SHA256_TAMPERED" in v for v in ad_strip_top["scope_violations"])
    b_strip_n = _mk_clean_bundle(topo_mod, topo, "Y", py, ry, ["SHIELD", "CUFF_V2", "GY032_CHANNEL_C"], ly)
    for r in b_strip_n["gate_receipts"]:
        if r["gate_id"] == "GATE-45":
            r["source_observation_sha256"] = "8" * 64
            r["enrollment_roster_sha256"] = "9" * 64
            r["part_a_on_target_unblocked_u95"] = 0.25
        if r["gate_id"] == "GATE-36":
            r["live_gate32_debris_recall_record"]["source_observation_sha256"] = "8" * 64
            r["live_gate32_debris_recall_record"]["enrollment_roster_sha256"] = "9" * 64
            r["live_gate32_debris_recall_record"]["part_a_on_target_unblocked_u95"] = 0.25
        if r["gate_id"] == "GATE-39":
            r["source_observation_sha256"] = "f" * 64
        if r["gate_id"] == "GATE-42":
            r["live_gate32_debris_recall_record"] = {**g32_uns, "stage": "GATE-32-DEBRIS-RECALL"}
            r["gate39_cuff_stratum_coverage_record"] = {**g39_uns, "stage": "GATE-39-CUFF-STRATUM"}
    ev_strip_n = topo_mod.evaluate_release_bundle(b_strip_n, topo)
    assert ev_strip_n["shadow_bundle_consistent"] is False
    assert any("GATE-42_HANDOFF_GATE45_WAVE7_RECEIPT_SHA256_TAMPERED" in v for v in ev_strip_n["hard_violations"])
    assert any("GATE-42_HANDOFF_GATE39_WAVE7_RECEIPT_SHA256_TAMPERED" in v for v in ev_strip_n["hard_violations"])

    # 3. Top-level GATE-36-FOUNDRY-V2 and GATE-42 active_drug_free_modules module-coverage enforcement
    b_g36_dfm = _mk_clean_bundle(topo_mod, topo, "B", "ISLET1_DESIGN_B_V090", "R2", ["CUFF_V2", "INS_L82I"], "LOT-S3-DFM36")
    old36_dfm = next(r for r in b_g36_dfm["gate_receipts"] if r["gate_id"] == "GATE-36")
    b_g36_dfm["gate_receipts"] = [r for r in b_g36_dfm["gate_receipts"] if r["gate_id"] != "GATE-36"]
    b_g36_dfm["gate_receipts"].append(
        {**{k: v for k, v in old36_dfm.items() if k != "gate_id"}, "gate_source": "GATE-36-FOUNDRY-V2", "active_drug_free_modules": ["GATE-36-INS"]}
    )
    ev_g36_dfm = topo_mod.evaluate_release_bundle(b_g36_dfm, topo)
    assert ev_g36_dfm["shadow_bundle_consistent"] is False
    assert any("GATE36_FOUNDRY_V2_MISSING_DECLARED_CUFF_MODULE" in v for v in ev_g36_dfm["hard_violations"])

    b_g42_dfm = _mk_clean_bundle(topo_mod, topo, "Y", py, ry, ["CUFF_V2", "INS_L82I", "GY032_CHANNEL_C"], "LOT-S3-DFM42")
    for r in b_g42_dfm["gate_receipts"]:
        if r["gate_id"] == "GATE-42":
            r["active_drug_free_modules"] = ["GATE-36-INS"]
    ev_g42_dfm = topo_mod.evaluate_release_bundle(b_g42_dfm, topo)
    assert ev_g42_dfm["shadow_bundle_consistent"] is False
    assert any("GATE-42_FOUNDRY_V2_MISSING_DECLARED_CUFF_MODULE" in v for v in ev_g42_dfm["hard_violations"])
    assert any("GATE-42_MISSING_MANDATORY_GATE45_HANDOFF_RECORD" in v for v in ev_g42_dfm["hard_violations"])

    # 4. GATE-44 diagnostics design_family, co_check lot_id/reasons, and trace_metrics cadence/span/sha256
    b_g44_deep = _mk_clean_bundle(topo_mod, topo, "A", "ISLET1_DESIGN_A_V080_REF", "R1", [], "LOT-S3-G44-DEEP")
    for r in b_g44_deep["gate_receipts"]:
        if r["gate_id"] == "GATE-44":
            r["diagnostics"] = {
                "design_family": "X",
                "lot_id": "LOT-S3-G44-DEEP",
                "gate31_dec134_co_check": {
                    "verdict": "PASS_GATE_31_COUPLED_CAO2_LOT",
                    "exit_code": 0,
                    "release_authorizing": True,
                    "lot_id": "LOT-OTHER",
                    "reasons": ["FAIL_COCHECK_HIDDEN"],
                },
                "trace_metrics": {
                    "valid": True,
                    "min_po2_l95_mmhg": 15.0,
                    "conservative_upper_bound_h": 0.0,
                    "max_intersample_gap_h": 6.0,
                    "trace_start_h": 1.0,
                    "trace_end_h": 36.0,
                    "trace_sha256": "0" * 64,
                },
            }
    ev_g44_deep = topo_mod.evaluate_release_bundle(b_g44_deep, topo)
    assert ev_g44_deep["shadow_bundle_consistent"] is False
    for code in (
        "GATE44_DIAGNOSTICS_DESIGN_FAMILY_MISMATCH",
        "GATE44_DIAGNOSTICS_COCHECK_LOT_ID_MISMATCH",
        "GATE44_DIAGNOSTICS_COCHECK: REASONS_CONTAINS_FAILURE_OR_HOLD_CODE",
        "GATE44_DIAGNOSTICS_TRACE_METRICS_GAP_EXCEEDS_1H",
        "GATE44_DIAGNOSTICS_TRACE_METRICS_START_NONZERO",
        "GATE44_DIAGNOSTICS_TRACE_METRICS_SPAN_LT_72H",
        "GATE44_DIAGNOSTICS_TRACE_METRICS_INVALID_SHA256",
    ):
        assert any(code in v for v in ev_g44_deep["hard_violations"]), (code, ev_g44_deep["hard_violations"])

    # 5. GATE-45 top-level vs derived_summary quantitative parity + non-masked quantitative error alongside bad reasons
    raw68_conf = json.loads(json.dumps(raw68_ok))
    raw68_conf["f_blockable_share_l95"] = 0.72
    ad68_conf = topo_mod.adapt_gate_envelope(raw68_conf, topo)
    assert any("CONFLICTING_DERIVED_SUMMARY_F_BLOCKABLE_SHARE_L95" in v for v in ad68_conf["scope_violations"])
    raw68_dual = json.loads(json.dumps(raw68_ok))
    raw68_dual["reasons"] = ["FAIL_HIDDEN"]
    raw68_dual["channel_a_credit_cap_f"] = 0.0
    ad68_dual = topo_mod.adapt_gate_envelope(raw68_dual, topo)
    assert any("REASONS_CONTAINS_FAILURE_OR_HOLD_CODE" in v for v in ad68_dual["scope_violations"])
    assert any("CHANNEL_A_CREDIT_CAP_F_INVALID_OR_NONPOSITIVE" in v for v in ad68_dual["scope_violations"])


def test_stage4_real_gate51_producer_integration_and_tamper_rejection() -> None:
    """Live cross-producer test: unmodified real GATE-51 receipts into master topology aggregator (CRITICAL-02)."""
    topo_mod = _load_mod("scripts/verify_stage0_master_gate_topology.py", "openislet_master_topo_s4_g51")
    g51_mod = _load_mod("scripts/verify_iip0077_cd47_phagocytosis_waiver_governance.py", "openislet_g51_s4_live")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))
    req_a = topo_mod.compute_required_gates(topo, arm_code="A", route_id="R1")["required_gates"]
    assert "GATE-51" in req_a

    # 1. Real clean-pass GATE-51 receipt (Design A v0.8.0 canonical bridge) plugs directly into shadow bundle
    obs_clean = g51_mod._baseline_passing_stage0_observations()
    obs_clean["canonical_arm_product_id"] = "ISLET1_DESIGN_A_V080_REF"
    # R2-LATE-01: Default call with missing evidence_tier MUST fail closed (never release_authorizing)
    res51_missing_tier = g51_mod.evaluate_gate51_cd47_phagocytosis_waiver(obs_clean, repo_root=ROOT)
    assert res51_missing_tier["passed"] is False and res51_missing_tier["release_authorizing"] is False
    assert res51_missing_tier["verdict"] == "HOLD_DEC159_MISSING_EVIDENCE_TIER"
    res51_clean = g51_mod.evaluate_gate51_cd47_phagocytosis_waiver(
        obs_clean,
        evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB",
        trusted_archive_attestation=g51_mod._make_trusted_archive_attestation(obs_clean),
        repo_root=ROOT,
    )
    assert res51_clean["passed"] is True and res51_clean["verdict"] == "PASS_GATE51_NO_WAIVER_REQUIRED"
    lot_clean = res51_clean["lot_id"]
    recs_clean = [topo_mod._mk_gate_receipt(g, lot_clean, "ISLET1_DESIGN_A_V080_REF") for g in req_a if g != "GATE-51"]
    recs_clean.append({**res51_clean, "bank_id": "BANK-ISLET1_DESIG"})  # explicit synthetic envelope
    ev_clean = topo_mod.evaluate_release_bundle(
        {"lot_id": lot_clean, "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": recs_clean},
        topo,
    )
    assert ev_clean["shadow_bundle_consistent"] is True, ev_clean
    # The unaugmented producer does not currently attest a bank identity.
    bare = topo_mod.evaluate_release_bundle(
        {"lot_id": lot_clean, "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1",
         "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": [*recs_clean[:-1], res51_clean]}, topo,
    )
    assert "MISSING_BANK_ID_ON_GATE-51" in bare["hard_violations"]
    assert bare["shadow_bundle_consistent"] is False
    assert ev_clean["release_authorizing"] is False

    # 2. Real GATE-51 producer content inside an explicitly bank-bound synthetic envelope
    obs_wav, led_wav = g51_mod._make_fully_governed_cd47_waiver_fixture(
        185000.0, 1000.0, extra_obs={"canonical_arm_product_id": "ISLET1_DESIGN_A_V080_REF"}
    )
    res51_wav = g51_mod.evaluate_gate51_cd47_phagocytosis_waiver(
        obs_wav,
        trusted_waiver_ledger=led_wav,
        evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB",
        trusted_archive_attestation=g51_mod._make_trusted_archive_attestation(obs_wav),
        repo_root=ROOT,
    )
    assert res51_wav["passed"] is True and res51_wav["verdict"] == "PASS_GATE51_GOVERNED_CD47_SOFT_CLIFF_WAIVER"
    recs_wav = [topo_mod._mk_gate_receipt(g, res51_wav["lot_id"], "ISLET1_DESIGN_A_V080_REF") for g in req_a if g != "GATE-51"]
    recs_wav.append({**res51_wav, "bank_id": "BANK-ISLET1_DESIG"})  # explicit synthetic envelope
    ev_wav = topo_mod.evaluate_release_bundle(
        {"lot_id": res51_wav["lot_id"], "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": recs_wav},
        topo,
    )
    assert ev_wav["shadow_bundle_consistent"] is True, ev_wav

    # 3. Real failing GATE-51 receipt (10.0% phagocytosis) is rejected by shadow bundle
    obs_fail = g51_mod._baseline_passing_stage0_observations()
    obs_fail.update({
        "canonical_arm_product_id": "ISLET1_DESIGN_A_V080_REF",
        "obs_phagocytosis_index_pct": 10.0,
        "obs_phagocytosis_index_se": 0.05,
        "cd47_playbook_200k_and_5pct_phago_waiver_approved": True,
    })
    res51_fail = g51_mod.evaluate_gate51_cd47_phagocytosis_waiver(
        obs_fail,
        evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB",
        trusted_archive_attestation=g51_mod._make_trusted_archive_attestation(obs_fail),
        repo_root=ROOT,
    )
    assert res51_fail["passed"] is False
    recs_fail = [topo_mod._mk_gate_receipt(g, res51_fail["lot_id"], "ISLET1_DESIGN_A_V080_REF") for g in req_a if g != "GATE-51"]
    recs_fail.append(res51_fail)
    ev_fail = topo_mod.evaluate_release_bundle(
        {"lot_id": res51_fail["lot_id"], "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": recs_fail},
        topo,
    )
    assert ev_fail["shadow_bundle_consistent"] is False
    assert any("GATE_DID_NOT_PASS: GATE-51" in v for v in ev_fail["hard_violations"])

    # 4. Tampered GATE-51 receipt claiming PASS with clean pass/passed=True but corrupted safety metadata is rejected
    tamp = json.loads(json.dumps(res51_clean))
    tamp["phagocytosis_nonwaivable"] = False
    tamp["legacy_contract_lot_release_readiness_tier"] = "HOLD_FAILED_OR_INCOMPLETE_GATE"
    tamp["legacy_contract_hold_components"] = ["locus1_construct"]
    tamp["frozen_wetlab_contract_sha256"] = "0" * 64
    tamp["derived_metrics"]["obs_phagocytosis_index_pct"] = 10.0
    recs_tamp = [topo_mod._mk_gate_receipt(g, lot_clean, "ISLET1_DESIGN_A_V080_REF") for g in req_a if g != "GATE-51"]
    recs_tamp.append(tamp)
    ev_tamp = topo_mod.evaluate_release_bundle(
        {"lot_id": lot_clean, "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": recs_tamp},
        topo,
    )
    assert ev_tamp["shadow_bundle_consistent"] is False
    for tok in (
        "GATE-51_PHAGOCYTOSIS_NONWAIVABLE_NOT_TRUE",
        "GATE-51_LEGACY_CONTRACT_TIER_NOT_READY",
        "GATE-51_LEGACY_CONTRACT_HOLD_COMPONENTS_NONEMPTY_OR_INVALID",
        "GATE-51_FROZEN_WETLAB_CONTRACT_SHA256_MISMATCH",
        "GATE-51_PHAGOCYTOSIS_METRIC_EXCEEDS_5PCT_OR_INVALID",
    ):
        assert any(tok in v for v in ev_tamp["hard_violations"]), (tok, ev_tamp["hard_violations"])

    # 5. Stage-2 red-team regressions: decision=PASS shadowing, foreign PASS_GATE_38, cross-lot scope, sub-50k CD47, inverted upper95
    shad = json.loads(json.dumps(res51_wav))
    shad["decision"] = "PASS"
    shad["derived_metrics"]["bound_scope_key"] = "ISLET1_A4_ARM1B::MCB-01::BATCH-01::LOT-STOLEN-999"
    shad["derived_metrics"]["obs_phagocytosis_index_pct"] = 4.9
    shad["derived_metrics"]["obs_phagocytosis_index_upper95_pct"] = 3.1
    recs_shad = [topo_mod._mk_gate_receipt(g, res51_wav["lot_id"], "ISLET1_DESIGN_A_V080_REF") for g in req_a if g != "GATE-51"]
    recs_shad.append(shad)
    ev_shad = topo_mod.evaluate_release_bundle(
        {"lot_id": res51_wav["lot_id"], "arm_code": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "route_id": "R1", "bank_id": "BANK-ISLET1_DESIG", "gate_receipts": recs_shad},
        topo,
    )
    assert ev_shad["shadow_bundle_consistent"] is False
    for tok in (
        "GATE-51_INVALID_OR_FOREIGN_PASSING_VERDICT",
        "GATE-51_CONFLICTING_DECISION_KEYS",
        "GATE-51_INVERTED_PHAGOCYTOSIS_UPPER95_LT_MEAN",
        "GATE-51_GOVERNED_WAIVER_CROSS_LOT_SCOPE_MISMATCH",
    ):
        assert any(tok in v for v in ev_shad["hard_violations"]), (tok, ev_shad["hard_violations"])




def test_wave7_owner_route_scope_parity_and_dec154_retirements() -> None:
    """Enumerate every base plan and every single-module extension, including archived ones."""
    master = _load_mod("scripts/verify_stage0_master_gate_topology.py", "master_route_parity")
    owner = _load_mod("scripts/verify_wave7_cellgemma_2p24_rebase.py", "wave7_route_parity")
    topology = json.loads(TOPO_PATH.read_text(encoding="utf-8"))
    overlay = topology["historical_replay_overlay"]
    retired = overlay["module_gates"]
    assert retired == {"INS_L82I": ["GATE-36"], "PIRFENIDONE_H4": ["GATE-40"]}
    assert set(overlay["allowed_arms"]) == {"B", "X", "Y", "D", "Z"}
    assert overlay["retired_by"] == "DEC-154" and overlay["release_authorizing"] is False
    blocked = set()
    base_count = current_count = archive_count = 0
    for arm, spec in topology["arm_applicability_matrix"].items():
        options = spec["optional_module_gates"]
        assert retired.keys().isdisjoint(options)
        assert "GATE-40" in spec["forbidden_gates"]
        for route in spec["allowed_routes"]:
            pair = {"arm_code": arm, "route_id": route}
            base = master.compute_required_gates(topology, **pair)
            assert base["violations"] == []
            base_count += 1
            receipts = [
                master._mk_gate_receipt(g, "LOT-SCOPE", spec["product_id"]) for g in base["required_gates"]
            ]
            archive = retired if arm in overlay["allowed_arms"] else {}
            for name, gates in (options | archive).items():
                args = {**pair, "optional_modules": [name]}
                current = master.compute_required_gates(topology, **args)
                bundle = {**args, "lot_id": "LOT-SCOPE", "product_id": spec["product_id"], "gate_receipts": receipts}
                if name in retired:
                    archive_count += 1
                    assert any("RETIRED_MODULE" in v for v in current["violations"])
                    assert current["optional_modules"] == []
                    assert current["required_gates"] == base["required_gates"]
                    rejected = master.evaluate_release_bundle(bundle, topology)
                    assert any("RETIRED_MODULE" in v for v in rejected["hard_violations"])
                    plan = master.compute_required_gates(topology, **args, historical_replay=True)
                else:
                    current_count += 1
                    plan = current
                if name in ("PIRFENIDONE_H4", "DEUCRAVACITINIB_TYK2", "GY032_CHANNEL_C"):
                    coating = name != "GY032_CHANNEL_C"
                    # Query only the owning verifier's route classification. No evidence is supplied.
                    _, track, failures, *_ = owner._validate_canonical_binding_v6(
                        {**pair, "target_arm": arm, "product_id": spec["product_id"], "bank_id": "BANK-SCOPE", "lot_id": "LOT-SCOPE"},
                        allow_design_a=not coating, coating_gate=coating, phase="EXACT_PRODUCT",
                    )
                    out_of_scope = any(code in failures for code in (
                        "FAIL_OUT_OF_ACTIVE_GATE_SCOPE_PRODUCT_ROUTE",
                        "FAIL_DEFERRED_X_REQUIRES_R1_COUPLED_GATE31_SCOPE",
                    ))
                    if out_of_scope:
                        blocked.add((arm, route, name))
                        assert any("MODULE_ROUTE_NOT_ALLOWED" in v for v in plan["violations"])
                        assert plan["required_gates"] == base["required_gates"]
                        result = master.evaluate_release_bundle(bundle, topology, historical_replay=name in retired)
                        assert any("MODULE_ROUTE_NOT_ALLOWED" in v for v in result["hard_violations"])
                        continue
                    scope = plan["wave7_module_scopes"][name]
                    assert scope["route_track"] == (track if coating else "COMPARATOR_ONLY")
                assert plan["violations"] == []
                assert set(plan["required_gates"]) == set(base["required_gates"]) | set(gates)
    assert (base_count, current_count, archive_count) == (30, 76, 20)
    assert blocked == {
        (arm, route, name)
        for arm, route in (("B", "R1"), ("X", "R2"), ("D", "R3P"))
        for name in ("PIRFENIDONE_H4", "DEUCRAVACITINIB_TYK2")
    } | {("X", "R2", "GY032_CHANNEL_C")}


def test_archive_and_contingency_do_not_promote_to_current_shadow_pass() -> None:
    master = _load_mod("scripts/verify_stage0_master_gate_topology.py", "master_dec154")
    topology = json.loads(TOPO_PATH.read_text(encoding="utf-8"))
    pid = topology["arm_applicability_matrix"]["Z"]["product_id"]
    for name in ("INS_L82I", "PIRFENIDONE_H4", "DEUCRAVACITINIB_TYK2"):
        archived = name in topology["historical_replay_overlay"]["module_gates"]
        args = {"arm_code": "Z", "route_id": "R4", "optional_modules": [name]}
        plan = master.compute_required_gates(topology, **args, historical_replay=archived)
        receipts = [master._mk_gate_receipt(g, "LOT-REPLAY", pid) for g in plan["required_gates"]]
        bundle = {**args, "lot_id": "LOT-REPLAY", "product_id": pid, "bank_id": f"BANK-{pid[:12]}", "gate_receipts": receipts}
        result = master.evaluate_release_bundle(bundle, topology, historical_replay=archived)
        assert result["hard_violations"] == []
        assert result["shadow_status"] == "SHADOW_HOLD_INCOMPLETE_OR_NONCLINICAL_SCOPE"
        assert result["release_authorizing"] is False and result["live_odds_delta_pp"] == 0.0
        if archived:
            assert "DEC154_HISTORICAL_REPLAY_ONLY" in result["hold_reasons"]
            current = master.evaluate_release_bundle(bundle, topology)
            assert any("RETIRED_MODULE" in v for v in current["hard_violations"])
        else:
            assert result["wave7_module_scopes"][name]["policy"] == "TRACK1_COLD_STORAGE_CONTINGENCY_ONLY"
            assert "GATE-41_TRACK1_COLD_STORAGE_CONTINGENCY_ONLY" in result["hold_reasons"]


def test_r2_gates_02_native_gate0v_gate38_gate39_direct_shadow_adaptation() -> None:
    """R2-GATES-02: Native outputs from GATE-0V (composite_verdict), GATE-38 (verify_iip0059),
    and GATE-39 (verify_iip0060) adapt directly via adapt_gate_envelope() without synthetic
    _mk_gate_receipt wrappers, strictly preserving physical_qualification_complete=False & holds."""
    master = _load_mod("scripts/verify_stage0_master_gate_topology.py", "master_r2g02")
    g0v = _load_mod("scripts/evaluate_gate0v_composite_release.py", "g0v_r2g02")
    g38 = _load_mod("scripts/verify_iip0059_five_transgene_joint_coverage_gate.py", "g38_r2g02")
    g39 = _load_mod("scripts/verify_iip0060_cuff_stratum_coverage_gate.py", "g39_r2g02")
    topology = json.loads(TOPO_PATH.read_text(encoding="utf-8"))

    # 1. Native GATE-0V non-dict / hold output adapts cleanly without wrapper and preserves HOLD + physical_qualification_complete=False
    raw_0v_hold = g0v.evaluate_composite_clinical_release(
        "not_a_dict", legacy_evaluator=None, gate0v_evaluator=None
    )
    assert raw_0v_hold["gate_id"] == "GATE-0V" and raw_0v_hold["producer_gate_id"] == "GATE-0V"
    ad_0v_hold = master.adapt_gate_envelope(raw_0v_hold, topology)
    assert ad_0v_hold["gate_id"] == "GATE-0V"
    assert ad_0v_hold["decision"] == "HOLD_COMPOSITE_RELEASE"
    assert ad_0v_hold["decision_passes"] is False
    assert ad_0v_hold["release_authorizing"] is False
    assert any("PHYSICAL_QUALIFICATION_INCOMPLETE_BLOCKED" in v for v in ad_0v_hold["scope_violations"])

    # Native GATE-0V PASS_COMPOSITE_CLINICAL_RELEASE shape still preserves physical_qualification_complete=False blocking!
    raw_0v_pass_like = {
        "gate_id": "GATE-0V",
        "producer_gate_id": "GATE-0V",
        "composite_verdict": "PASS_COMPOSITE_CLINICAL_RELEASE",
        "release_authorizing": True,
        "physical_qualification_complete": False,
        "lot_binding": {"lot_id": "LOT-0V-NAT-01", "product_variant_id": "ISLET1_DESIGN_Y_V3", "mcb_id": "MCB-Y-01"},
        "hard_stops": [],
        "holds": [],
    }
    ad_0v_pass = master.adapt_gate_envelope(raw_0v_pass_like, topology)
    assert ad_0v_pass["gate_id"] == "GATE-0V"
    assert ad_0v_pass["decision"] == "PASS_COMPOSITE_CLINICAL_RELEASE"
    assert ad_0v_pass["lot_id"] == "LOT-0V-NAT-01"
    assert ad_0v_pass["product_id"] == "ISLET1_DESIGN_Y_V3"
    assert any("PHYSICAL_QUALIFICATION_INCOMPLETE_BLOCKED" in v for v in ad_0v_pass["scope_violations"])

    # 2. Native GATE-38 (verify_iip0059) output adapts directly without synthetic wrapper
    sc38 = json.loads((ROOT / "data/protocols/iip0059_five_transgene_joint_coverage_side_contract_v0.9.0.json").read_text(encoding="utf-8"))
    lot38 = {
        "product_id": "ISLET1_DESIGN_A_V080_REF",
        "lot_id": "LOT-G38-NAT-01",
        "obs_hour0_cd47_mean_molecules_per_cell": 366000.0,
        "obs_hypoxic_72h_biological_replicate_donors": [
            {"donor_id": "DON-A1", "n_cells": 500, "k_passing": 472},
            {"donor_id": "DON-A2", "n_cells": 500, "k_passing": 474},
            {"donor_id": "DON-A3", "n_cells": 500, "k_passing": 471},
        ],
        "obs_hypoxic_72h_per_axis_marginals_above_threshold": {
            "CD47_IgV_GPI": 0.968, "HLAE_SCT": 0.977, "PDL1": 0.999, "SERPINB9": 0.998, "iCasp9": 0.990,
        },
        "obs_hypoxic_72h_sigma_ln_by_axis": {
            "CD47_IgV_GPI": 0.26, "HLAE_SCT": 0.25, "PDL1": 0.22, "SERPINB9": 0.24, "iCasp9": 0.23,
        },
        "obs_hypoxic_72h_stress_o2_regime": "72h_2pct_O2_15mmHg_16p7mM_glc_cytokines_DEC050_052",
        "obs_hypoxic_72h_marginal_stress_o2_regime": "72h_2pct_O2_15mmHg_16p7mM_glc_cytokines_DEC050_052",
        "obs_hypoxic_72h_calibration_chains_verified": {
            "CD47_IgV_GPI": True, "HLAE_SCT": True, "PDL1": True, "SERPINB9": True, "iCasp9": True,
        },
        "obs_hypoxic_15mmhg_f_isr_translation_ratio": 0.85,
        "obs_hypoxic_15mmhg_f_isr_translation_ratio_se": 0.03,
    }
    raw_38 = g38.evaluate_gate38_lot(lot38, sc38)
    assert raw_38["gate_id"] == "GATE-38" and raw_38["producer_gate_id"] == "GATE-38"
    ad_38 = master.adapt_gate_envelope(raw_38, topology)
    assert ad_38["gate_id"] == "GATE-38"
    assert ad_38["decision"] == "PASS_GATE38_JOINT_COVERAGE_AND_DEPENDENCE"
    assert ad_38["decision_passes"] is True
    assert ad_38["lot_id"] == "LOT-G38-NAT-01"
    assert ad_38["product_id"] == "ISLET1_DESIGN_A_V080_REF"
    assert ad_38["scope_violations"] == []

    # 3. Native GATE-39 (verify_iip0060) output adapts directly without synthetic wrapper
    sc39 = json.loads((ROOT / "data/protocols/iip0060_cuff_stratum_coverage_side_contract_v0.9.0.json").read_text(encoding="utf-8"))
    lot39 = {
        "product_id": "ISLET1_DESIGN_Y_V3",
        "lot_id": "LOT-G39-NAT-01",
        "assembled_device_lot_scope": "DEV-SCOPE-NAT-01",
        "cuff_present": True,
        "cuff_bioconjugation_arm": "CUFF_V2_ACELLULAR_SCR1_THBD_CD200",
        "streptavidin_free_cuff_verified": True,
        "streptavidin_free_verification_evidence": {
            "residual_sa_ng_per_cm2": 0.0,
            "assay_receipt_sha256": "c" * 64,
        },
        "stratum_batch_receipts": [
            {
                "cuff_serum_challenge_stratum": "NORMAL_DONOR_SERA",
                "single_stratum_status": g39.CLEARED_STATUS,
                "obs_cuff_serum_donor_count": 12,
                "obs_cuff_serum_failing_donor_count": 0,
                "lot_id": "LOT-G39-NAT-01",
                "assembled_device_lot_scope": "DEV-SCOPE-NAT-01",
                "donor_ids": [f"NORM-{i:02d}" for i in range(1, 13)],
            },
            {
                "cuff_serum_challenge_stratum": "HIGH_ANTI_PEG_IGG_GT_500NG_ML",
                "single_stratum_status": g39.CLEARED_STATUS,
                "obs_cuff_serum_donor_count": 12,
                "obs_cuff_serum_failing_donor_count": 0,
                "lot_id": "LOT-G39-NAT-01",
                "assembled_device_lot_scope": "DEV-SCOPE-NAT-01",
                "donor_ids": [f"HPEG-{i:02d}" for i in range(1, 13)],
                "donor_anti_peg_igg_ng_ml": [550.0, 620.0, 710.0, 780.0, 820.0, 890.0, 910.0, 940.0, 980.0, 1150.0, 1420.0, 2100.0],
                "anti_peg_donors_ge_1000ng_ml": 3,
            },
        ],
    }
    raw_39 = g39.evaluate_gate39_cuff_coverage(lot39, sc39)
    assert raw_39["gate_id"] == "GATE-39" and raw_39["producer_gate_id"] == "GATE-39"
    ad_39 = master.adapt_gate_envelope(raw_39, topology)
    assert ad_39["gate_id"] == "GATE-39"
    assert ad_39["decision"] == "PASS_GATE39_CUFF_STRATUM_COVERAGE"
    assert ad_39["decision_passes"] is True
    assert ad_39["lot_id"] == "LOT-G39-NAT-01"
    assert ad_39["product_id"] == "ISLET1_DESIGN_Y_V3"
    assert ad_39["scope_violations"] == []


def test_r2_gates_04_gate41_dec154_contingency_pairs_reconciled_with_iip0072() -> None:
    """R2-GATES-04: Separate active DEC-154 contingency-eligible pairs ((Y, R3P), (B, R2)) matching
    ELIGIBLE_TRACK1_COATED_PAIRS in verify_iip0072 from historical/sensitivity coating routes."""
    master = _load_mod("scripts/verify_stage0_master_gate_topology.py", "master_r2g04")
    from scripts import verify_iip0072_simplification_zwit_dimbir as v72
    topology = json.loads(TOPO_PATH.read_text(encoding="utf-8"))
    assert v72.ELIGIBLE_TRACK1_COATED_PAIRS == frozenset({("ISLET1_DESIGN_Y_V3", "R3P"), ("ISLET1_DESIGN_B_V090", "R2")})

    for arm, route, exp_elig in (
        ("Y", "R3P", True),
        ("B", "R2", True),
        ("X", "R1", False),
        ("Y", "R4", False),
        ("D", "R4", False),
        ("Z", "R3P", False),
        ("Z", "R4", False),
    ):
        plan = master.compute_required_gates(
            topology, arm_code=arm, route_id=route, optional_modules=["DEUCRAVACITINIB_TYK2"]
        )
        g41_sc = plan["wave7_module_scopes"]["DEUCRAVACITINIB_TYK2"]
        assert g41_sc["dec154_current_contingency_eligible"] is exp_elig, (arm, route, g41_sc)
        if exp_elig:
            assert g41_sc["dec154_eligibility_tier"] == "DEC154_ACTIVE_CONTINGENCY_PAIR"
        else:
            assert g41_sc["dec154_eligibility_tier"] == "HISTORICAL_OR_SENSITIVITY_COATING_ROUTE_ONLY"
