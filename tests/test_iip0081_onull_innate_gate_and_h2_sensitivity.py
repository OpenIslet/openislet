#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""
Permanent CI regression suite for IIP-0081 / DEC-163 / GATE-52 (`GATE-46-ONULL`) / GY-043 / OQ-021:
Cloak-Free Class-I-Null Open-Arm (`Open-N` / `O-Null-v2` & `Arm-Z-Open-EP`) Innate NK Cytotoxicity &
Macrophage Phagocytosis Companion Gate, Baseline A10 Reconciliation, and Exact `H2 x phi_inc` Replay.

Verifies:
  1. Pure-stdlib AST hygiene, zero `ast.Assert`, zero bare `except:`, and Zero-LIMS-Touch SHA pins.
  2. Exact A10 baseline reconciliation (`63.7079` -> `63.71%` modular, `59.2798` -> `59.28%` locked),
     verified Hurdle-2 ordinal inversion (`80% > 78%`), exact `H2 x phi_inc` sensitivity slopes &
     2.85x 2-Arm No-X amplification, `GY-043` audit, and `88` or more shadow evaluator self-tests.
  3. Byte-exact `-B` vs `-O -B` CLI determinism, read-only `--check`, CRLF rejection, and
     adversarial `--evaluate-gate52-record` CLI checks (waiver/tamper/duplicate-key/NaN rejection).
  4. Live cross-producer integration: raw `SHADOW_DIAGNOSTIC_ONLY` `verify_iip0081` output is held
     until wrapped in an authenticated `COMPONENT_QUALIFICATION_ONLY` archive custody envelope,
     then passes `verify_stage0_master_gate_topology.evaluate_release_bundle(...)` on `Open-N` and
     `Arm-Z-Open-EP`, while omission, failing `GATE-52`, tampered `fail_reasons`/CMV sums/waivers/
     `subgate_id`/`live_odds_delta_pp`, and cross-arm use on `Open-S` / `A` all fail closed.
  5. Manifest pins, `blueprint_spec_registry.json`, `stage0_master_gate_topology_v0.9.1.json`,
     `stage0_decision_tree_v1.json`, `docs/GATE-52-ONULL-INNATE-NK-MACROPHAGE-PROTOCOL.md`,
     `ISLET-1-BLUEPRINT.md`, and `docs/PROJECT-DECISIONS-LOG.md` (`DEC-163`).
"""
from __future__ import annotations

import ast
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parent.parent
SCRIPT_PATH = ROOT / "scripts" / "verify_iip0081_onull_innate_gate_and_h2_sensitivity.py"
RECEIPT_PATH = ROOT / "data" / "extracted" / "iip0081_onull_innate_gate_and_h2_sensitivity_v0.9.1.json"
TOPO_SCRIPT = ROOT / "scripts" / "verify_stage0_master_gate_topology.py"
TOPO_PATH = ROOT / "data" / "protocols" / "stage0_master_gate_topology_v0.9.1.json"
REG_PATH = ROOT / "data" / "protocols" / "blueprint_spec_registry.json"
MANIFEST_PATH = ROOT / "manifest.json"
GATE52_DOC = ROOT / "docs" / "GATE-52-ONULL-INNATE-NK-MACROPHAGE-PROTOCOL.md"
DECISIONS_LOG = ROOT / "docs" / "PROJECT-DECISIONS-LOG.md"


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _load_mod(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, str(path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def test_01_ast_pure_stdlib_zero_assert_zero_bare_except_and_frozen_pins() -> None:
    tree = ast.parse(SCRIPT_PATH.read_text(encoding="utf-8"), filename=str(SCRIPT_PATH))
    allowed_stdlib = {
        "__future__", "argparse", "hashlib", "importlib", "json", "math", "pathlib", "re", "sys", "typing",
    }
    for node in ast.walk(tree):
        assert not isinstance(node, ast.Assert), "Production verifier must not contain ast.Assert"
        if isinstance(node, ast.ExceptHandler):
            assert node.type is not None, "Bare except: handler forbidden"
        elif isinstance(node, ast.Import):
            for alias in node.names:
                top = alias.name.split(".")[0]
                assert top in allowed_stdlib, f"Non-stdlib import rejected: {alias.name}"
                assert "wetlab_contract" not in alias.name
        elif isinstance(node, ast.ImportFrom):
            mod = (node.module or "").split(".")[0]
            assert mod in allowed_stdlib, f"Non-stdlib from-import rejected: {node.module}"
            assert "wetlab_contract" not in (node.module or "")

    mod = _load_mod(SCRIPT_PATH, "openislet_iip0081_ci_t01")
    for rel, expected in mod.FROZEN_SHA256_PINS.items():
        assert _sha256_file(ROOT / rel) == expected, f"Frozen SHA pin drifted: {rel}"


def test_02_receipt_a10_reconciliation_h2_x_phi_sweep_and_gy043_audit() -> None:
    mod = _load_mod(SCRIPT_PATH, "openislet_iip0081_ci_t02")
    rec = mod.build_verification_receipt(ROOT)
    assert rec["all_checks_passed"] is True
    assert rec["mode"] == "READ_ONLY_SHADOW_MODE"
    assert rec["release_authorizing"] is False
    assert rec["authority_scope"] == "SHADOW_DIAGNOSTIC_ONLY"
    assert rec["live_odds_delta_pp"] == 0.0
    assert rec["zero_lims_touch_compliant"] is True

    # Blueprint & topology alignment audit
    al = rec["blueprint_and_topology_alignment_audit"]
    assert al["alignment_audit_verified"] is True
    assert al["ordinal_inversion_vs_design_a_confirmed"] is True
    assert al["open_n_zero_nk_ligands_confirmed"] is True
    assert al["gate46_protocol_hla_e_mentions"] == 0
    assert al["gate46_fto13_present"] is True
    assert al["gate46_fto14_present"] is True
    assert al["hla_e_absent_from_open_n_forbidden_modules"] is True
    assert al["gate51_forbidden_on_open_n"] is True
    assert al["gate52_registered_in_master_topology"] is True
    assert "GATE-46-ONULL" in al["gate52_subgates"]
    assert al["gate52_required_on_open_n"] is True
    assert al["gate52_required_on_arm_z_open_ep"] is True
    assert al["gate52_forbidden_on_other_10_arms"] is True

    # A10 reconciliation & exact H2 x phi_inc sweep
    sw = rec["h2_x_phi_sensitivity_and_a10_reconciliation"]
    a10 = sw["a10_baseline_reconciliation"]
    assert a10["published_63p71_59p28_reconciles_exact_2dp"] is True
    assert a10["e3_3arm_phi_0p50_receipt_modular_pct_4dp"] == 63.7079
    assert a10["e3_3arm_phi_0p50_receipt_locked_pct_4dp"] == 59.2798
    assert sw["all_baseline_parity_verified"] is True
    assert sw["all_h2_monotone_verified"] is True
    assert sw["all_phi_monotone_verified"] is True
    assert sw["single_arm_affine_linearity_verified"] is True
    assert abs(sw["nox_to_3arm_h2_sensitivity_ratio"] - 2.8506) < 1e-4

    s3 = sw["scenarios"]["E3_Earned_3Arm_Locked_ZD"]
    assert s3["h2_grid"]["h2_0p80"]["phi_sweep"]["phi_0p50"]["modular_pct"] == 63.7079
    assert s3["h2_grid"]["h2_0p78"]["phi_sweep"]["phi_0p50"]["modular_pct"] == 63.6059
    assert s3["h2_grid"]["h2_0p60"]["phi_sweep"]["phi_0p50"]["modular_pct"] == 62.6882
    assert s3["h2_grid"]["h2_0p00"]["phi_sweep"]["phi_0p50"]["modular_pct"] == 59.629
    assert s3["slope_per_minus_0p10_h2_at_phi_0p50_modular_pp"] == -0.5099
    assert s3["joint_stress_h2_0p60_phi_0p75"]["modular_pct"] == 59.6498

    s2 = sw["scenarios"]["E3_Earned_2Arm_noX_ZD"]
    assert s2["h2_grid"]["h2_0p80"]["phi_sweep"]["phi_0p50"]["modular_pct"] == 61.8795
    assert s2["h2_grid"]["h2_0p60"]["phi_sweep"]["phi_0p50"]["modular_pct"] == 58.9727
    assert s2["h2_grid"]["h2_0p00"]["phi_sweep"]["phi_0p50"]["modular_pct"] == 50.2524
    assert s2["slope_per_minus_0p10_h2_at_phi_0p50_modular_pp"] == -1.4534
    assert s2["joint_stress_h2_0p60_phi_0p75"]["modular_pct"] == 57.3647

    s5 = sw["scenarios"]["E3_Staged_5Arm_FollowOn_ZD"]
    assert s5["h2_grid"]["h2_0p80"]["phi_sweep"]["phi_0p50"]["modular_pct"] == 66.8688
    assert s5["h2_grid"]["h2_0p60"]["phi_sweep"]["phi_0p50"]["modular_pct"] == 65.9931
    assert s5["h2_grid"]["h2_0p00"]["phi_sweep"]["phi_0p50"]["modular_pct"] == 62.8368
    assert s5["single_arm_affine_max_err_pp"] is None

    # GY-043 audit & internal self-tests
    gy = rec["gy043_graveyard_audit"]
    assert gy["gy043_audit_verified"] is True
    assert gy["graveyard_grid_count"] == 10
    assert gy["graveyard_off_grid_count"] >= 33
    assert gy["graveyard_total_count"] >= 43
    assert gy["gy043_severity_level"] == "WARN"
    assert len(gy["gy043_pmids"]) == 9
    assert rec["gate52_shadow_evaluator_self_tests"]["all_passed"] is True
    assert rec["gate52_shadow_evaluator_self_tests"]["total"] >= 154
    import re
    assert not re.search(r":\s*-0\.0(?:,|\s|$)", RECEIPT_PATH.read_text(encoding="utf-8"))


def test_03_b_vs_ob_determinism_crlf_guard_and_gate52_cli_adversarial(tmp_path: Path) -> None:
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

    # CRLF receipt must fail closed
    crlf_copy = tmp_path / "crlf_receipt.json"
    crlf_copy.write_bytes(RECEIPT_PATH.read_bytes().replace(b"\n", b"\r\n"))
    r_crlf = subprocess.run(
        [sys.executable, "-O", "-B", str(SCRIPT_PATH), "--check", "--out", str(crlf_copy)],
        cwd=str(ROOT), env=env, capture_output=True, text=True, check=False,
    )
    assert r_crlf.returncode != 0

    mod = _load_mod(SCRIPT_PATH, "openislet_iip0081_ci_t03")

    def _run_eval(text: str, fname: str) -> subprocess.CompletedProcess:
        p = tmp_path / fname
        p.write_text(text, encoding="utf-8")
        return subprocess.run(
            [sys.executable, "-O", "-B", str(SCRIPT_PATH), "--evaluate-gate52-record", str(p)],
            cwd=str(ROOT), env=env, capture_output=True, text=True, check=False,
        )

    # 1. Clean valid GATE-52 record passes via CLI
    rc_ok = _run_eval(json.dumps(mod.make_synthetic_valid_gate52_record()), "good.json")
    assert rc_ok.returncode == 0, rc_ok.stderr
    out_ok = json.loads(rc_ok.stdout)
    assert out_ok["decision"] == "PASS_GATE_52_ONULL_INNATE_CLEARED"
    assert out_ok["release_authorizing"] is False
    assert out_ok["gy043_auto_revoked"] is False

    # 2. NK waiver request rejected
    bad_nk_wav = mod.make_synthetic_valid_gate52_record()
    bad_nk_wav["nk_cytotoxicity"]["waiver_requested"] = True
    rc_nkw = _run_eval(json.dumps(bad_nk_wav), "bad_nk_wav.json")
    assert rc_nkw.returncode == 2
    assert any("NK_CYTOTOXICITY_WAIVER_FORBIDDEN" in x for x in json.loads(rc_nkw.stdout)["fail_reasons"])

    # 3. Donor-roster vs summary mean tampering rejected
    bad_mean = mod.make_synthetic_valid_gate52_record()
    for d in bad_mean["nk_cytotoxicity"]["donors"]:
        d["ifng_primed_lysis_pct"] = 55.0
    rc_mean = _run_eval(json.dumps(bad_mean), "bad_mean.json")
    assert rc_mean.returncode == 2
    assert any("MEAN_DISAGREES_WITH_DONORS" in x for x in json.loads(rc_mean.stdout)["fail_reasons"])

    # 4. Duplicate keys & NaN rejected
    assert _run_eval('{"lot_id": "A", "lot_id": "B"}', "dup.json").returncode != 0
    assert _run_eval('{"lot_id": "A", "positive_control_nk_lysis_pct": NaN}', "nan.json").returncode != 0

    # 5. R2-LATE-06: Per-donor phagocytosis recomputation & same-plate plate_id binding
    bad_phago_d = mod.make_synthetic_valid_gate52_record()
    bad_phago_d["macrophage_phagocytosis"]["donor_phagocytosis_pcts"] = [14.0, 15.0, 16.0]
    rc_pd = _run_eval(json.dumps(bad_phago_d), "bad_phago_donors.json")
    assert rc_pd.returncode == 2
    assert any("PHAGOCYTOSIS_MEAN_DISAGREES_WITH_DONORS" in x for x in json.loads(rc_pd.stdout)["fail_reasons"])

    bad_plate = mod.make_synthetic_valid_gate52_record()
    bad_plate["assay_controls"]["plate_id"] = "PLATE-MISMATCH"
    rc_pl = _run_eval(json.dumps(bad_plate), "bad_plate.json")
    assert rc_pl.returncode == 2
    assert any("ASSAY_CONTROLS_PLATE_ID_MISMATCH" in x for x in json.loads(rc_pl.stdout)["fail_reasons"])


def test_registry_successor_preserves_the_entire_iip0085_catalog(tmp_path: Path) -> None:
    mod = _load_mod(SCRIPT_PATH, "openislet_iip0081_registry")
    raw = REG_PATH.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == mod.CURRENT_REGISTRY_SHA256
    registry = json.loads(raw)

    def render() -> bytes:
        return (json.dumps(registry, indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode("utf-8")

    assert render() == raw
    version = registry["versioning"]
    assert (version["latest_iip"], version["latest_decision"], version["draft_revision"],
            version["last_updated"]) == ("IIP-0095", "DEC-178", "v0.8.0-iip0095", "2027-01-01")
    added = "data/extracted/iip0086_0087_open_track_two_pathway_frontier_v0.9.1.json"
    added_digest = registry["source_sha256"].pop(added)
    assert added_digest == _sha256_file(ROOT / added)
    registry["source_sha256"]["data/extracted/context_evidence_graph_v1.json"] = (
        "c16cf40c04e1c0d39fbe02aaca76fd98ebfda7a6f56ecfe9a7e187d596e1e4a3"
    )
    registry["source_sha256"]["data/graveyard/idea_graveyard_v0.5.json"] = (
        "a27fb47fe52a49bfbbcac0192e2ee7261e510b62bcac7c3408959e875658f0f6"
    )
    version.update(latest_iip="IIP-0085", latest_decision="DEC-169",
                   draft_revision="v0.8.0-iip0085", last_updated="2026-12-14")
    predecessor = render()
    assert hashlib.sha256(predecessor).hexdigest() == "8c5cd23657c8d47db2910571afba3bb19c58db0fc045728f9ea7c32a325982b4"

    # Neither a known older registry nor a byte change preserving every field is current.
    target = tmp_path / REG_PATH.relative_to(ROOT)
    target.parent.mkdir(parents=True)
    for invalid in (predecessor, raw + b" "):
        target.write_bytes(invalid)
        with pytest.raises(RuntimeError, match="Unexpected registry revision"):
            mod._ranker_successor(RECEIPT_PATH.read_bytes(), tmp_path)


def test_04_live_cross_producer_gate52_into_master_topology_aggregator() -> None:
    """Raw shadow GATE-52 output holds until wrapped in an authenticated COMPONENT_QUALIFICATION_ONLY custody envelope."""
    mod81 = _load_mod(SCRIPT_PATH, "openislet_iip0081_ci_t04")
    topo_mod = _load_mod(TOPO_SCRIPT, "openislet_topo_iip0081_ci_t04")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))

    for arm_code, pid, route_id in (("Open-N", "O-Null-v2", "R2-Open"), ("Arm-Z-Open-EP", "Arm-Z-Open-EP", "4A-OpenV3")):
        req = topo_mod.compute_required_gates(topo, arm_code=arm_code, route_id=route_id)["required_gates"]
        assert "GATE-52" in req

        lot_id = f"LOT-XPROD-{arm_code}"
        raw_g52 = mod81.evaluate_gate52_onull_innate_record(
            mod81.make_synthetic_valid_gate52_record(product_id=pid, lot_id=lot_id)
        )
        # 1. Unwrapped SHADOW_DIAGNOSTIC_ONLY record MUST be held (never silently promoted!)
        shadow_only_rec = dict(raw_g52)
        shadow_only_rec["evidence_tier"] = "AUTHENTICATED_ARCHIVED_WETLAB"
        shadow_only_rec["archive_sha256"] = hashlib.sha256(f"xprod-shadow:{lot_id}".encode("utf-8")).hexdigest()
        shadow_only_rec["bank_id"] = f"BANK-{pid[:12]}"
        recs_sh = [topo_mod._mk_gate_receipt(g, lot_id, pid, route_id=route_id) for g in req if g != "GATE-52"]
        recs_sh.append(shadow_only_rec)
        ev_sh = topo_mod.evaluate_release_bundle(
            {"lot_id": lot_id, "arm_code": arm_code, "product_id": pid, "route_id": route_id, "bank_id": f"BANK-{pid[:12]}", "gate_receipts": recs_sh},
            topo,
        )
        assert ev_sh["shadow_bundle_consistent"] is False
        assert any("SHADOW_DIAGNOSTIC_ONLY" in x or "NON_CLINICAL_SCOPE" in x for x in ev_sh["hold_reasons"] + ev_sh["hard_violations"])

        # 2. A simulated custody envelope cannot resolve the Z identity hold.
        wrapped_g52 = dict(raw_g52)
        wrapped_g52["authority_scope"] = "COMPONENT_QUALIFICATION_ONLY"
        wrapped_g52["evidence_tier"] = "AUTHENTICATED_ARCHIVED_WETLAB"
        wrapped_g52["archive_sha256"] = hashlib.sha256(f"xprod:{lot_id}".encode("utf-8")).hexdigest()
        wrapped_g52["bank_id"] = f"BANK-{pid[:12]}"

        recs = [topo_mod._mk_gate_receipt(g, lot_id, pid, route_id=route_id) for g in req if g != "GATE-52"]
        recs.append(wrapped_g52)
        ev = topo_mod.evaluate_release_bundle(
            {"lot_id": lot_id, "arm_code": arm_code, "product_id": pid, "route_id": route_id, "bank_id": f"BANK-{pid[:12]}", "gate_receipts": recs},
            topo,
        )
        if pid == "Arm-Z-Open-EP":
            assert raw_g52["decision"] == "HOLD_GATE_52_ONULL_INNATE"
            assert raw_g52["hold_reasons"] == ["HOLD_GATE52_UNRESOLVED_ARM_Z_INHERITANCE"]
            assert ev["shadow_bundle_consistent"] is False
        else:
            assert ev["shadow_bundle_consistent"] is True, f"{arm_code}: {ev['hard_violations']} / {ev['hold_reasons']}"

        # 3. Failing GATE-52 from verify_iip0081 rejected by topology
        bad_in = mod81.make_synthetic_valid_gate52_record(product_id=pid, lot_id=f"{lot_id}-FAIL")
        bad_in["macrophage_phagocytosis"]["mean_phagocytosis_pct"] = 18.0
        bad_in["macrophage_phagocytosis"]["u95_phagocytosis_pct"] = 22.0
        bad_g52 = mod81.evaluate_gate52_onull_innate_record(bad_in)
        bad_g52["authority_scope"] = "COMPONENT_QUALIFICATION_ONLY"
        bad_g52["evidence_tier"] = "AUTHENTICATED_ARCHIVED_WETLAB"
        bad_g52["archive_sha256"] = hashlib.sha256(f"xprod-fail:{lot_id}".encode("utf-8")).hexdigest()
        bad_g52["bank_id"] = f"BANK-{pid[:12]}"
        recs_f = [topo_mod._mk_gate_receipt(g, f"{lot_id}-FAIL", pid, route_id=route_id) for g in req if g != "GATE-52"]
        recs_f.append(bad_g52)
        ev_f = topo_mod.evaluate_release_bundle(
            {"lot_id": f"{lot_id}-FAIL", "arm_code": arm_code, "product_id": pid, "route_id": route_id, "bank_id": f"BANK-{pid[:12]}", "gate_receipts": recs_f},
            topo,
        )
        assert ev_f["shadow_bundle_consistent"] is False
        assert any("GATE_DID_NOT_PASS: GATE-52" in v for v in ev_f["hard_violations"])

        # 4. Tampered passing GATE-52 carrying fail_reasons / CMV sum mismatch / string waiver / spoofed subgate_id fails closed
        # Forge a PASS even on the held product to exercise the full payload checks.
        tamp_g52 = dict(wrapped_g52, decision="PASS_GATE_52_ONULL_INNATE_CLEARED",
                        passed=True, hold_reasons=[])
        tamp_g52["fail_reasons"] = ["FAIL_INJECTED"]
        tamp_g52["nk_cmv_pos_donors"] = 2
        tamp_g52["nk_cmv_neg_donors"] = 2
        tamp_g52["waiver_requested"] = "true"
        tamp_g52["subgate_id"] = "GATE-46-DOPEN"
        tamp_g52["live_odds_delta_pp"] = 5.0
        recs_t = [topo_mod._mk_gate_receipt(g, lot_id, pid, route_id=route_id) for g in req if g != "GATE-52"]
        recs_t.append(tamp_g52)
        ev_t = topo_mod.evaluate_release_bundle(
            {"lot_id": lot_id, "arm_code": arm_code, "product_id": pid, "route_id": route_id, "bank_id": f"BANK-{pid[:12]}", "gate_receipts": recs_t},
            topo,
        )
        assert ev_t["shadow_bundle_consistent"] is False
        assert any("CONTAINS_FAIL_REASONS" in v for v in ev_t["hard_violations"])
        assert any("NK_CMV_DONOR_SUM_MISMATCH" in v for v in ev_t["hard_violations"])
        assert any("WAIVER_FORBIDDEN_OR_INVALID_TYPE" in v for v in ev_t["hard_violations"])
        assert any("SPOOFED_OR_FOREIGN_SUBGATE_ID" in v for v in ev_t["hard_violations"])
        assert any("NONZERO_OR_INVALID_LIVE_ODDS_DELTA" in v for v in ev_t["hard_violations"])


def test_05_manifest_pins_registry_topology_docs_and_dec163_provenance() -> None:
    assert RECEIPT_PATH.is_file()
    assert GATE52_DOC.is_file()
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    artifacts = manifest.get("artifacts", {})
    for rel in (
        "docs/GATE-52-ONULL-INNATE-NK-MACROPHAGE-PROTOCOL.md",
        "data/extracted/iip0081_onull_innate_gate_and_h2_sensitivity_v0.9.1.json",
        "scripts/verify_iip0081_onull_innate_gate_and_h2_sensitivity.py",
        "tests/test_iip0081_onull_innate_gate_and_h2_sensitivity.py",
    ):
        assert rel in artifacts, f"Missing manifest pin for {rel}"
        assert artifacts[rel]["sha256"] == _sha256_file(ROOT / rel)

    reg = json.loads(REG_PATH.read_text(encoding="utf-8"))
    assert reg["counts"]["graveyard_total"] >= 43
    assert reg["counts"]["graveyard_offgrid"] >= 33
    assert reg["counts"]["stage0_shadow_topology_gates_count"] >= 27
    assert any(item["id"] == "GY-043" and item["severity_level"] == "WARN" for item in reg["graveyard_catalog"])

    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))
    assert "IIP-0081" in topo["community_iip_provenance_registry"]["merged_iips"]
    assert topo["release_wide_registry_invariants"]["total_registered_gates"] >= 27
    assert topo["release_wide_registry_invariants"]["graveyard_total_rules_exact"] >= 43

    if DECISIONS_LOG.exists():
        log_txt = DECISIONS_LOG.read_text(encoding="utf-8")
        assert "## DEC-163 —" in log_txt
        assert "IIP-0081" in log_txt
        assert "GATE-52" in log_txt
        assert "GY-043" in log_txt

def test_06_gate52_linkage_and_donor_vectors_are_required_even_with_matching_run_ids() -> None:
    mod = _load_mod(SCRIPT_PATH, "openislet_iip0081_ci_t06")
    cases = {"valid": "PASS", "null": "HOLD", "different": "FAIL",
             "one_missing": "HOLD", "both_missing": "HOLD",
             "aggregate": "HOLD", "inconsistent": "FAIL"}
    for case, expected in cases.items():
        rec = mod.make_synthetic_valid_gate52_record()
        nk, controls = rec["nk_cytotoxicity"], rec["assay_controls"]
        if case in ("one_missing", "both_missing"):
            nk["assay_run_id"] = controls["assay_run_id"] = "SYNTHETIC-1"
            nk.pop("plate_id")
            if case == "both_missing":
                controls.pop("plate_id")
        if case == "null":
            nk["plate_id"] = None
        if case == "different":
            controls["plate_id"] = "OTHER-PLATE"
        phago = rec["macrophage_phagocytosis"]
        if case == "aggregate":
            phago.pop("donor_phagocytosis_pcts")
        if case == "inconsistent":
            phago["donor_phagocytosis_pcts"] = [1.0, 2.0, 3.0]
        result = mod.evaluate_gate52_onull_innate_record(rec)
        if not result["decision"].startswith(expected + "_") or result["release_authorizing"] is not False:
            raise AssertionError((case, result))


def test_07_iip0091_complement_diagnostic_graded_hold_plate_binding_and_topology() -> None:
    """IIP-0091 / DEC-174: R1 rationale, dedicated macrophage plate binding, and graded-HOLD complement diagnostic."""
    mod = _load_mod(SCRIPT_PATH, "openislet_iip0081_ci_t07")
    topo_mod = _load_mod(TOPO_SCRIPT, "openislet_topo_iip0081_ci_t07")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))

    # 1. Clean baseline carries R1 rationale, verified NK & macrophage plates, and DIAGNOSTIC_CLEAR complement
    base = mod.make_synthetic_valid_gate52_record(product_id="O-Null-v2", lot_id="LOT-IIP0091-OK")
    assert base["macrophage_phagocytosis"]["plate_id"] != base["nk_cytotoxicity"]["plate_id"]
    ev_ok = mod.evaluate_gate52_onull_innate_record(base)
    assert ev_ok["decision"] == "PASS_GATE_52_ONULL_INNATE_CLEARED"
    assert ev_ok["phagocytosis_same_plate_verified"] is True
    assert ev_ok["phagocytosis_isogenic_wt_comparator_included"] is True
    assert ev_ok["complement_diagnostic_complete"] is True
    assert ev_ok["complement_serum_qualified"] is True
    assert ev_ok["complement_diagnostic_graded_hold"] is False
    assert ev_ok["complement_diagnostic_status"] == "DIAGNOSTIC_CLEAR"
    assert ev_ok["diagnostic_warnings"] == []
    rationale = ev_ok["interpretation_limits"]["macrophage_bound_rationale"]
    assert rationale["amended_by"] == "IIP-0091 / DEC-174"
    assert rationale["complement_endpoint_mode"] == "DIAGNOSTIC_GRADED_HOLD_NON_AUTHORIZING"
    assert "companion gates can tighten frozen bounds" in rationale["historical_reference"]

    # 2. Elevated complement phagocytosis emits GRADED HOLD (NEVER hard FAIL) and blocks topology pass
    elev = mod.make_synthetic_valid_gate52_record(product_id="O-Null-v2", lot_id="LOT-IIP0091-ELEV")
    elev["complement_phagocytosis_diagnostic"]["opsonized_donor_phagocytosis_pcts"] = [11.5, 12.0, 12.5]
    elev["complement_phagocytosis_diagnostic"]["mean_opsonized_phagocytosis_pct"] = 12.0
    elev["complement_phagocytosis_diagnostic"]["u95_opsonized_phagocytosis_pct"] = 13.5
    ev_elev = mod.evaluate_gate52_onull_innate_record(elev)
    assert ev_elev["decision"] == "HOLD_GATE_52_ONULL_INNATE"
    assert ev_elev["passed"] is False
    assert ev_elev["fail_reasons"] == []
    assert ev_elev["complement_diagnostic_graded_hold"] is True
    assert ev_elev["complement_diagnostic_status"] == "GRADED_HOLD_COMPLEMENT_ELEVATED"

    # 3. Forged PASS receipt claiming graded_hold=True or unqualified serum or missing macrophage plate fails closed in topology
    req = topo_mod.compute_required_gates(topo, arm_code="Open-N", route_id="R2-Open")["required_gates"]
    forged = dict(ev_ok)
    forged["authority_scope"] = "COMPONENT_QUALIFICATION_ONLY"
    forged["evidence_tier"] = "AUTHENTICATED_ARCHIVED_WETLAB"
    forged["archive_sha256"] = hashlib.sha256(b"iip0091-forged").hexdigest()
    forged["bank_id"] = "BANK-O-Null-v2"
    forged["phagocytosis_same_plate_verified"] = False
    forged["complement_serum_qualified"] = False
    forged["complement_diagnostic_graded_hold"] = True
    forged["complement_opsonized_phagocytosis_mean_pct"] = 12.0
    recs = [topo_mod._mk_gate_receipt(g, "LOT-IIP0091-OK", "O-Null-v2", route_id="R2-Open") for g in req if g != "GATE-52"]
    recs.append(forged)
    ev_topo = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-IIP0091-OK", "arm_code": "Open-N", "product_id": "O-Null-v2", "route_id": "R2-Open", "bank_id": "BANK-O-Null-v2", "gate_receipts": recs},
        topo,
    )
    assert ev_topo["shadow_bundle_consistent"] is False
    assert any("GATE-52_PHAGOCYTOSIS_PLATE_BINDING_NOT_VERIFIED" in v for v in ev_topo["hard_violations"])
    assert any("GATE-52_COMPLEMENT_SERUM_NOT_QUALIFIED" in v for v in ev_topo["hard_violations"])
    assert any("GATE-52_COMPLEMENT_DIAGNOSTIC_GRADED_HOLD_ACTIVE" in v for v in ev_topo["hard_violations"])
    assert any("GATE-52_COMPLEMENT_OPSONIZED_MEAN_EXCEEDS_GRADED_HOLD_OR_INVALID" in v for v in ev_topo["hard_violations"])


def test_08_iip0094_cmv_stratum_bounds_balance_and_topology() -> None:
    """IIP-0094 / DEC-177: Symmetric per-stratum CMV bounds (resting & primed), >=3 & >=1/3 balance, U95 watch & topology mirror."""
    mod = _load_mod(SCRIPT_PATH, "openislet_iip0081_ci_t08")
    topo_mod = _load_mod(TOPO_SCRIPT, "openislet_topo_iip0081_ci_t08")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))

    # 1. Baseline fixture reports all 8 per-stratum CMV fields and Rationale metadata
    base = mod.make_synthetic_valid_gate52_record(product_id="O-Null-v2", lot_id="LOT-IIP0094-OK")
    ev_ok = mod.evaluate_gate52_onull_innate_record(base)
    assert ev_ok["decision"] == "PASS_GATE_52_ONULL_INNATE_CLEARED"
    assert ev_ok["resting_cmv_pos_nk_mean_lysis_pct"] == pytest.approx(8.266667, abs=1e-6)
    assert ev_ok["resting_cmv_neg_nk_mean_lysis_pct"] == pytest.approx(6.733333, abs=1e-6)
    assert ev_ok["ifng_primed_cmv_pos_nk_mean_lysis_pct"] == pytest.approx(11.433333, abs=1e-6)
    assert ev_ok["ifng_primed_cmv_neg_nk_mean_lysis_pct"] == pytest.approx(9.7, abs=1e-6)
    assert ev_ok["ifng_primed_cmv_pos_nk_u95_lysis_pct"] == pytest.approx(12.530219, abs=1e-6)
    assert ev_ok["ifng_primed_cmv_neg_nk_u95_lysis_pct"] == pytest.approx(10.472556, abs=1e-6)
    assert ev_ok["diagnostic_warnings"] == []
    cmv_rat = ev_ok["interpretation_limits"]["cmv_stratum_bound_rationale"]
    assert cmv_rat["amended_by"] == "IIP-0094 / DEC-177"
    assert cmv_rat["per_stratum_mean_max_pct"] == 15.0
    assert cmv_rat["donor_balance_floor"]["min_cmv_pos_donors"] == 3
    assert cmv_rat["donor_balance_floor"]["min_each_stratum_proportion"] == "1/3"

    # 2. IEEE 754 exact 15.0 boundary ([14.7, 15.1, 15.2] -> raw float 15.000000000000002) passes BOTH evaluator and topology
    ieee_rec = mod.make_synthetic_valid_gate52_record(product_id="O-Null-v2", lot_id="LOT-IIP0094-IEEE")
    for idx, val in enumerate((14.7, 15.1, 15.2)):
        ieee_rec["nk_cytotoxicity"]["donors"][idx]["ifng_primed_lysis_pct"] = val
    for idx in range(3, 6):
        ieee_rec["nk_cytotoxicity"]["donors"][idx]["ifng_primed_lysis_pct"] = 10.0
    mp, u95p = mod._empirical_mean_and_u95([14.7, 15.1, 15.2, 10.0, 10.0, 10.0])
    ieee_rec["nk_cytotoxicity"]["ifng_primed_arm"] = {"mean_lysis_pct": round(mp, 4), "u95_lysis_pct": round(u95p, 4)}
    ieee_rec["reportable_stratifications"]["cmv_serostatus_lysis_pct"] = {"CMV_POS": 15.0, "CMV_NEG": 10.0}
    ev_ieee = mod.evaluate_gate52_onull_innate_record(ieee_rec)
    assert ev_ieee["decision"] == "PASS_GATE_52_ONULL_INNATE_CLEARED"
    assert ev_ieee["ifng_primed_cmv_pos_nk_mean_lysis_pct"] == 15.0

    req = topo_mod.compute_required_gates(topo, arm_code="Open-N", route_id="R2-Open")["required_gates"]
    wrapped_ieee = dict(ev_ieee)
    wrapped_ieee["authority_scope"] = "COMPONENT_QUALIFICATION_ONLY"
    wrapped_ieee["evidence_tier"] = "AUTHENTICATED_ARCHIVED_WETLAB"
    wrapped_ieee["archive_sha256"] = hashlib.sha256(b"iip0094-ieee").hexdigest()
    wrapped_ieee["bank_id"] = "BANK-O-Null-v2"
    recs_ieee = [topo_mod._mk_gate_receipt(g, "LOT-IIP0094-IEEE", "O-Null-v2", route_id="R2-Open") for g in req if g != "GATE-52"]
    recs_ieee.append(wrapped_ieee)
    ev_topo_ieee = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-IIP0094-IEEE", "arm_code": "Open-N", "product_id": "O-Null-v2", "route_id": "R2-Open", "bank_id": "BANK-O-Null-v2", "gate_receipts": recs_ieee},
        topo,
    )
    assert ev_topo_ieee["shadow_bundle_consistent"] is True, ev_topo_ieee["hard_violations"]

    # 3. Forged PASS receipt in topology with stratum >15%, <1/3 balance, or weighted-mean mismatch fails closed
    forged = dict(ev_ok)
    forged["authority_scope"] = "COMPONENT_QUALIFICATION_ONLY"
    forged["evidence_tier"] = "AUTHENTICATED_ARCHIVED_WETLAB"
    forged["archive_sha256"] = hashlib.sha256(b"iip0094-forged").hexdigest()
    forged["bank_id"] = "BANK-O-Null-v2"
    forged["nk_donors_verified"] = 10
    forged["nk_cmv_pos_donors"] = 3
    forged["nk_cmv_neg_donors"] = 7
    forged["ifng_primed_cmv_pos_nk_mean_lysis_pct"] = 22.0
    forged["resting_cmv_neg_nk_mean_lysis_pct"] = 16.5
    recs_f = [topo_mod._mk_gate_receipt(g, "LOT-IIP0094-OK", "O-Null-v2", route_id="R2-Open") for g in req if g != "GATE-52"]
    recs_f.append(forged)
    ev_topo_f = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-IIP0094-OK", "arm_code": "Open-N", "product_id": "O-Null-v2", "route_id": "R2-Open", "bank_id": "BANK-O-Null-v2", "gate_receipts": recs_f},
        topo,
    )
    assert ev_topo_f["shadow_bundle_consistent"] is False
    assert any("GATE-52_NK_CMV_POS_PROPORTION_BELOW_ONE_THIRD_FLOOR" in v for v in ev_topo_f["hard_violations"])
    assert any("GATE-52_IFNG_PRIMED_CMV_POS_MEAN_EXCEEDS_LIMIT_OR_INVALID" in v for v in ev_topo_f["hard_violations"])
    assert any("GATE-52_RESTING_CMV_NEG_MEAN_EXCEEDS_LIMIT_OR_INVALID" in v for v in ev_topo_f["hard_violations"])
    assert any("GATE-52_IFNG_PRIMED_CMV_WEIGHTED_MEAN_MISMATCH" in v for v in ev_topo_f["hard_violations"])


def test_09_iip0095_per_donor_nk_positive_control_target_and_topology() -> None:
    """IIP-0095 / DEC-178: Per-donor orthogonal NK effector competence control, target allowlist & topology mirror."""
    mod = _load_mod(SCRIPT_PATH, "openislet_iip0081_ci_t09")
    topo_mod = _load_mod(TOPO_SCRIPT, "openislet_topo_iip0081_ci_t09")
    topo = json.loads(TOPO_PATH.read_text(encoding="utf-8"))

    # 1. Baseline fixture reports all 4 per-donor positive control receipt fields and rationale metadata
    base = mod.make_synthetic_valid_gate52_record(product_id="O-Null-v2", lot_id="LOT-IIP0095-OK")
    ev_ok = mod.evaluate_gate52_onull_innate_record(base)
    assert ev_ok["decision"] == "PASS_GATE_52_ONULL_INNATE_CLEARED"
    assert ev_ok["positive_control_nk_min_donor_lysis_pct"] == 51.0
    assert ev_ok["positive_control_nk_donors_verified"] == 6
    assert ev_ok["positive_control_nk_all_donors_competent"] is True
    assert ev_ok["positive_control_target_type"] == "K562"
    pos_rat = ev_ok["interpretation_limits"]["nk_positive_control_rationale"]
    assert pos_rat["amended_by"] == "IIP-0095 / DEC-178"
    assert pos_rat["min_per_donor_lysis_pct"] == 30.0
    assert pos_rat["allowed_orthogonal_target_types"] == ["CYTOKINE_PRIMED_BARE_CLASS_I_NULL_CONTROL", "K562"]

    # 2. Issue #95 masking exploit ([17, 17, 0] x 2 with inactive donors at 10% K562, plate mean 43.33%) now FAILS closed
    exploit = mod.make_synthetic_valid_gate52_record(product_id="O-Null-v2", lot_id="LOT-IIP0095-EXPLOIT")
    vals = [17.0, 17.0, 0.0, 17.0, 17.0, 0.0]
    for idx, val in enumerate(vals):
        exploit["nk_cytotoxicity"]["donors"][idx]["ifng_primed_lysis_pct"] = val
    mp, u95p = mod._empirical_mean_and_u95(vals)
    exploit["nk_cytotoxicity"]["ifng_primed_arm"] = {"mean_lysis_pct": round(mp, 4), "u95_lysis_pct": round(u95p, 4)}
    exploit["reportable_stratifications"]["cmv_serostatus_lysis_pct"] = {"CMV_POS": round(mp, 4), "CMV_NEG": round(mp, 4)}
    exploit["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"] = {
        "NK_D01": 60.0, "NK_D02": 60.0, "NK_D03": 10.0,
        "NK_D04": 60.0, "NK_D05": 60.0, "NK_D06": 10.0,
    }
    exploit["assay_controls"]["positive_control_nk_lysis_pct"] = round((60.0 * 4 + 10.0 * 2) / 6.0, 4)
    ev_exp = mod.evaluate_gate52_onull_innate_record(exploit)
    assert ev_exp["decision"] == "FAIL_GATE_52_ONULL_INNATE"
    assert ev_exp["positive_control_nk_min_donor_lysis_pct"] == 10.0
    assert ev_exp["positive_control_nk_all_donors_competent"] is False
    assert any("FAIL_INACTIVE_NK_DONOR_POSITIVE_CONTROL" in x for x in ev_exp["fail_reasons"])

    # 3. Cross-producer 0.10 pp scalar rounding (all donors 50.0, scalar 49.90) passes BOTH evaluator and topology
    rnd_rec = mod.make_synthetic_valid_gate52_record(product_id="O-Null-v2", lot_id="LOT-IIP0095-ROUND")
    rnd_rec["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"] = {
        f"NK_D0{i}": 50.0 for i in range(1, 7)
    }
    rnd_rec["assay_controls"]["positive_control_nk_lysis_pct"] = 49.90
    rnd_rec["assay_controls"]["positive_control_target_type"] = "CYTOKINE_PRIMED_BARE_CLASS_I_NULL_CONTROL"
    ev_rnd = mod.evaluate_gate52_onull_innate_record(rnd_rec)
    assert ev_rnd["decision"] == "PASS_GATE_52_ONULL_INNATE_CLEARED"
    req = topo_mod.compute_required_gates(topo, arm_code="Open-N", route_id="R2-Open")["required_gates"]
    wrapped_rnd = dict(ev_rnd)
    wrapped_rnd["authority_scope"] = "COMPONENT_QUALIFICATION_ONLY"
    wrapped_rnd["evidence_tier"] = "AUTHENTICATED_ARCHIVED_WETLAB"
    wrapped_rnd["archive_sha256"] = hashlib.sha256(b"iip0095-round").hexdigest()
    wrapped_rnd["bank_id"] = "BANK-O-Null-v2"
    recs_rnd = [topo_mod._mk_gate_receipt(g, "LOT-IIP0095-ROUND", "O-Null-v2", route_id="R2-Open") for g in req if g != "GATE-52"]
    recs_rnd.append(wrapped_rnd)
    ev_topo_rnd = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-IIP0095-ROUND", "arm_code": "Open-N", "product_id": "O-Null-v2", "route_id": "R2-Open", "bank_id": "BANK-O-Null-v2", "gate_receipts": recs_rnd},
        topo,
    )
    assert ev_topo_rnd["shadow_bundle_consistent"] is True, ev_topo_rnd["hard_violations"]

    # 4. Forged PASS receipt in topology with sub-floor min, donor mismatch, incompetent flag, invalid target, or impossible scalar fails closed
    forged = dict(ev_ok)
    forged["authority_scope"] = "COMPONENT_QUALIFICATION_ONLY"
    forged["evidence_tier"] = "AUTHENTICATED_ARCHIVED_WETLAB"
    forged["archive_sha256"] = hashlib.sha256(b"iip0095-forged").hexdigest()
    forged["bank_id"] = "BANK-O-Null-v2"
    forged["positive_control_nk_min_donor_lysis_pct"] = 12.0
    forged["positive_control_nk_donors_verified"] = 5
    forged["positive_control_nk_all_donors_competent"] = False
    forged["positive_control_nk_lysis_pct"] = 95.0
    forged["positive_control_target_type"] = "O_NULL_TEST_GRAFT"
    recs_f = [topo_mod._mk_gate_receipt(g, "LOT-IIP0095-OK", "O-Null-v2", route_id="R2-Open") for g in req if g != "GATE-52"]
    recs_f.append(forged)
    ev_topo_f = topo_mod.evaluate_release_bundle(
        {"lot_id": "LOT-IIP0095-OK", "arm_code": "Open-N", "product_id": "O-Null-v2", "route_id": "R2-Open", "bank_id": "BANK-O-Null-v2", "gate_receipts": recs_f},
        topo,
    )
    assert ev_topo_f["shadow_bundle_consistent"] is False
    assert any("GATE-52_POSITIVE_CONTROL_MIN_DONOR_BELOW_30PCT_OR_INVALID" in v for v in ev_topo_f["hard_violations"])
    assert any("GATE-52_POSITIVE_CONTROL_DONOR_COUNT_MISMATCH_OR_BELOW_MIN" in v for v in ev_topo_f["hard_violations"])
    assert any("GATE-52_POSITIVE_CONTROL_ALL_DONORS_NOT_COMPETENT" in v for v in ev_topo_f["hard_violations"])
    assert any("GATE-52_POSITIVE_CONTROL_SCALAR_EXCEEDS_MAX_FEASIBLE_MEAN" in v for v in ev_topo_f["hard_violations"])
    assert any("GATE-52_POSITIVE_CONTROL_TARGET_TYPE_INVALID" in v for v in ev_topo_f["hard_violations"])
