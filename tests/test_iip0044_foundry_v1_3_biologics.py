#!/usr/bin/env python3
"""Standalone verification test suite for IIP-0044 / DEC-123 (CAND-035 / EXP-032):
OpenIslet Foundry v1.3 Clean-Room Tier-1 Protein Biologics Registration & IIP-0042 Alignment.

Covers both positive invariants AND Round-02 negative/adversarial probes for B1-B6 & M1-M4.
Works cleanly BOTH inside the full OpenIslet checkout AND inside an exported public bundle.
"""
from __future__ import annotations

import ast
import copy
import hashlib
import importlib.util
import json
import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

EXPECTED_ALL_LEADS_FASTA_SHA256 = "c4f7d79ea97efe578bb39c56e686eea927d5b36cd9351fc9502579ba41ad20e9"
EXPECTED_COMP2_COMPS_FASTA_SHA256 = "99375dcd8fd4033b1db59c9d6c28579169c041401a5eb84dcc84e5702a08fdd2"
# DEC-166 updates the evidence and cohort arithmetic for the full grid.
# The IIP-0048 regression independently pins both versions of the GY-009 reason on these inputs.
EXPECTED_CANONICAL_STACK_DIGEST = "6da26865e3de441bef80fb1a3b3ebeff5763d012f2ead3f47813a16b200d6082"
EXPECTED_PLAYBOOK_SEC4120_SHA256 = "e3fb5ec701678dfdeb62a77c15866327842b60b6b4c503cb86dfc79885a626a8"
# The earlier generated footer remains evidence for the archived side contracts.
HISTORICAL_EXPECTED_PLAYBOOK_FOOTER_SHA256 = "a7c7a27c7d6e28f22d0c131d61debcc627387c0720d0e75aa7d13a352041324c"
# Only the Layer 2 status and Layer 5 scope disclosures changed. §4.1.20 stays pinned separately.
EXPECTED_PLAYBOOK_FOOTER_SHA256 = "087422b5615ce7c767bbf9de69de3871eaa9a699619f78c33645d6bab53c708a"
_MISATTRIBUTED_UPSTREAM_PMID = "".join(("2222", "9122"))

PROTECTED_ZERO_LIMS_SHA256 = {
    "scripts/wetlab_contract.py": "6bb3955530f8f05d3b2e88f7a36c507804ddae2476dd1ebd685e39a945666de2",
    "scripts/ingest_wetlab_results.py": "e050593675170515382257ce379449db596c87cc06ffc26d31d128e127630cb1",
    "data/protocols/wetlab_endpoint_contract_v0.8.0.json": "757bc1d9c2722c129cc4fd5962e8995b9f5bc5f7035f8530f5716da9aa2ac26f",
    "data/extracted/islet1_combinatorial_pareto_and_ladder_v0.8.0.json": "75025051bfef79dc3b9930e359b2b76d66da730f2e6b0afab06ca951c2875bea",
    "data/extracted/islet1_multiparadigm_portfolio_v0.8.0.json": "3ed4d53f1756b8b8615fbbc4e9a15755b9ab4968d206da61160eeb04d833cd45",
    "data/extracted/iip0034_planar_and_portfolio_verification_v0.8.0.json": "1dfcb31aecddcb241ce3d272b6ef452dc36b82a41a1248c3d148eb32a1991cd4",
    "data/extracted/iip0033_bilayer_and_respirometry_verification_v0.8.0.json": "bf581a628a69efa41acfc4d5e01de08d36b1c52fc913a0a9c309a27b6b97807e",
    "data/extracted/islet1_5arm_autologous_portfolio_v0.8.0.json": "31320c0e6ac039773c2ca58160f064e8655d1a58b97050a713dfbf00d283ff99",
    "data/extracted/iip0035_d1b_auto_and_portfolio_verification_v0.8.0.json": "5156fbe2324a26a7d444a8ffb86340eabddb9f70ba904e04df3dce30eb72479d",
    "data/constructs/islet1_abx_cd64t_il1rn_modeb_v0.8.0.fasta": "77280c9a1bf8050b02e7aea0dba69ff40f4f71892e0bca23bc8b77c47601725e",
    "data/constructs/islet1_d1b_auto_v2_v0.8.0.fasta": "36b5c38181fd6d9409e82d53edee16130f4309e08c481a59055d705de4f01974",
    "data/constructs/islet1_design_b_complete_constructs_v0.8.0.fasta": "4bb20389773c76b2705031ba675487825dfbd94d920a692cde75b7d56af22aa4",
    "data/constructs/islet1_design_y_fullstack_v2_v0.8.0.fasta": "9826f7917c73f56b62f38db9df0fd61d2ffbf90da3f454392c9f415c16de336c",
    "data/constructs/islet1_design_y_wildcard_comparators_v0.8.0.fasta": "c7f54b824a73cf9d40247d4fd251cb5c28a8eca4a1530b9661284200bb4cbabc",
    "data/constructs/islet1_locus1_s10_modeb_comparators_v0.8.0.fasta": "a589ea72144cf1ad2cfa82e9b08c22e075746c63a9264e276a3bd4ec3f896854",
    "data/constructs/islet1_locus2_ciita_modeb_comparators_v0.8.0.fasta": "25ffcb10e2bad77a4b34725c7eff0532990ebf7b80864cf7217d33f5ccbe5b6d",
    "data/constructs/islet1_locus3_multimir_modeb_comparators_v0.8.0.fasta": "22df54a27ef3f68b646b63dc036b11f5a66a9fcadb50378dfb8057e108c79ffa",
    "data/constructs/islet1_scenario_a_constructs_v0.7.0.fasta": "b5ba4e2b4bbbcc7d6cf1138975c5fae5c6ab074dda43973f071c671cd8cd1d88",
    "data/constructs/nm_021999_5_archival_mrna.fasta": "4a4cb15d0544884a62d86ebf4137c5284edad8210b6e32e74c2eb0aff005d13e",
}


def _load_mod(rel: str, name: str) -> Any:
    spec = importlib.util.spec_from_file_location(name, ROOT / rel)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _clean_env() -> dict[str, str]:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


def test_01_deposited_cc_by_4_fastas_and_uniprot_p07204_m406l() -> None:
    leads_p = ROOT / "data" / "constructs" / "openislet_cleanroom_v1_3_all_leads.fasta"
    comp2_p = ROOT / "data" / "constructs" / "islet_shield_comp2_comparators_v1_3.fasta"
    assert leads_p.is_file() and comp2_p.is_file()
    assert hashlib.sha256(leads_p.read_bytes()).hexdigest() == EXPECTED_ALL_LEADS_FASTA_SHA256
    assert hashlib.sha256(comp2_p.read_bytes()).hexdigest() == EXPECTED_COMP2_COMPS_FASTA_SHA256

    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_test_mod")
    leads_res = v39.verify_fasta_file(leads_p, EXPECTED_ALL_LEADS_FASTA_SHA256, v39.EXPECTED_ALL_LEADS_SPECS)
    comp2_res = v39.verify_fasta_file(comp2_p, EXPECTED_COMP2_COMPS_FASTA_SHA256, v39.EXPECTED_COMP2_COMPS_SPECS)
    assert leads_res["sequence_count"] == 7 and comp2_res["sequence_count"] == 5
    assert leads_res["all_sequences_verified"] is True and comp2_res["all_sequences_verified"] is True

    thbd_res = v39.verify_thbd_p07204_m406l(v39.EXPECTED_ALL_LEADS_SPECS["IsletGUARD_THBD_M406L"]["seq"])
    assert thbd_res["passed"] is True
    assert thbd_res["cys_count"] == 18 and thbd_res["reference_disulfide_pairs_uniprot_p07204"] == 9
    assert thbd_res["reference_n_glyc_sequon_positions_1based"] == [20, 47]
    assert thbd_res["reference_n_glyc_uniprot_p07204_positions"] == [382, 409]
    assert thbd_res["product_glycan_and_disulfide_measured"] is False


def test_02_verifier_ast_safety_installed_check_byte_exact_and_fail_closed(tmp_path: Path) -> None:
    v39_script = ROOT / "scripts" / "verify_iip0044_foundry_v1_3_biologics.py"
    pinned_receipt = ROOT / "data" / "extracted" / "iip0044_foundry_v1_3_biologics_verification_v0.8.0.json"
    assert v39_script.is_file() and pinned_receipt.is_file()

    # Zero ast.Assert nodes and zero wetlab_contract imports
    src = v39_script.read_text(encoding="utf-8")
    tree = ast.parse(src)
    assert sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert)) == 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            assert all("wetlab_contract" not in a.name for a in node.names)
        elif isinstance(node, ast.ImportFrom):
            assert "wetlab_contract" not in (node.module or "")

    pinned_bytes = pinned_receipt.read_bytes()
    outputs: list[bytes] = []
    for flags in (["-B"], ["-O", "-B"]):
        r_chk = subprocess.run(
            [
                sys.executable,
                *flags,
                str(v39_script),
                "--installed-check",
                "--check",
                "--repo-root",
                str(ROOT),
                "--output",
                str(pinned_receipt),
            ],
            cwd=str(ROOT),
            env=_clean_env(),
            capture_output=True,
            text=True,
            check=True,
        )
        assert "PASS (--check byte-exact)" in r_chk.stdout

        out_p = tmp_path / f"v39_{''.join(flags).replace('-', '')}.json"
        r_gen = subprocess.run(
            [
                sys.executable,
                *flags,
                str(v39_script),
                "--installed-check",
                "--repo-root",
                str(ROOT),
                "--output",
                str(out_p),
            ],
            cwd=str(ROOT),
            env=_clean_env(),
            capture_output=True,
            text=True,
            check=True,
        )
        assert "PASS:" in r_gen.stdout
        gen_bytes = out_p.read_bytes()
        assert gen_bytes == pinned_bytes
        outputs.append(gen_bytes)

    assert outputs[0] == outputs[1]
    rec = json.loads(pinned_bytes.decode("utf-8"))
    assert rec["overall_status"] == "INSTALLED_CHECK_PASSED"
    assert rec["live_odds_credit_pp"] == 0.0
    assert rec["portable_receipt_no_interpreter_version_coupling"] is True
    assert rec["fasta_verification"]["total_sequences_verified"] == 12
    assert rec["iip0042_alignment_audit"]["aligned"] is True
    assert rec["iip0042_alignment_audit"]["independent_surface_enforcement"] is True
    assert "DEC-123::stage0_decision_tree_v1.json" in rec["gate_30_tos_quarantine_hygiene"]["file_hit_counts"]
    assert "test_iip0044_foundry_v1_3_biologics.py" in rec["gate_30_tos_quarantine_hygiene"]["file_hit_counts"]
    assert "iip0042_portfolio_and_trackb_side_contract_v0.8.0.json" in rec["gate_30_tos_quarantine_hygiene"]["file_hit_counts"]
    assert "GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md" in rec["gate_30_tos_quarantine_hygiene"]["file_hit_counts"]
    for key in (
        "verifier_script",
        "side_contract",
        "tier1_summary",
        "protocol_doc",
        "dec123_canonical_json",
        "iip0044_test_suite",
        "iip0042_side_contract",
        "iip0042_protocol_doc",
    ):
        assert key in rec["checked_inputs_sha256"]

    # Fail-closed CLI negative probes
    r_bad_root = subprocess.run(
        [sys.executable, "-B", str(v39_script), "--installed-check", "--repo-root", str(tmp_path / "missing_repo")],
        cwd=str(ROOT),
        env=_clean_env(),
        capture_output=True,
        text=True,
    )
    assert r_bad_root.returncode != 0

    r_missing_chk = subprocess.run(
        [
            sys.executable,
            "-B",
            str(v39_script),
            "--installed-check",
            "--check",
            "--repo-root",
            str(ROOT),
            "--output",
            str(tmp_path / "missing_receipt.json"),
        ],
        cwd=str(ROOT),
        env=_clean_env(),
        capture_output=True,
        text=True,
    )
    assert r_missing_chk.returncode != 0


def test_03_iip0042_independent_alignment_islet_guard_contract_binding_and_decision_tree() -> None:
    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_align_mod")

    sc37_txt = (ROOT / "data" / "protocols" / "iip0042_portfolio_and_trackb_side_contract_v0.8.0.json").read_text(encoding="utf-8")
    doc37_txt = (ROOT / "docs" / "GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8")
    align_res = v39.evaluate_iip0042_alignment(sc37_txt, doc37_txt)
    assert align_res["aligned"] is True, f"Unresolved IIP-0042 alignment gaps: {align_res['gaps']}"
    assert v39.run_iip0042_alignment_self_tests()["passed"] is True

    # B2 negative probe: deleting Comp2 controls from IIP-0042 side contract JSON ONLY (leaving protocol MD intact) MUST FAIL!
    sc37_mut = json.loads(sc37_txt)
    sc37_mut["executable_stage0_and_conditional_gates"]["Gate_30_SHIELD_SPR"]["mandatory_component2_bench_controls_iip0044"]["control_1_off_target_spr_analytes"] = []
    res_mut_sc = v39.evaluate_iip0042_alignment(json.dumps(sc37_mut), doc37_txt)
    assert res_mut_sc["aligned"] is False and "sc_ctrl1_all_3_offtarget_analytes" in res_mut_sc["gaps"]

    # B2 negative probe: deleting 0% cytotoxicity PASS rule from GATE-30 protocol MD ONLY (leaving JSON intact) MUST FAIL!
    doc37_mut = doc37_txt.replace("`0%` observed off-target APC cytotoxicity", "off-target APC cytotoxicity")
    res_mut_md = v39.evaluate_iip0042_alignment(sc37_txt, doc37_mut)
    assert res_mut_md["aligned"] is False and "md_unified_cytotoxicity_pass_and_hold_tiebreak" in res_mut_md["gaps"]

    # B3: Dynamic side-contract-bound Islet-GUARD (arm_id, route_id, construct_id) restriction
    sc39 = json.loads((ROOT / "data" / "protocols" / "iip0044_foundry_v1_3_biologics_side_contract_v0.8.0.json").read_text(encoding="utf-8"))
    assert v39.validate_islet_guard_eligibility("A", "ROUTE_1_CAO2_HYDROGEL", side_contract=sc39) is True
    assert v39.validate_islet_guard_eligibility("X", "ROUTE_1_CAO2_HYDROGEL", side_contract=sc39) is True
    # Wrong-route A/X MUST be rejected!
    for bad_route in ("ROUTE_2_ANGIOGENIC_POUCH", "ROUTE_3P_PASSIVE_MACRO", "ROUTE_3B_ACTIVE_IEOG"):
        assert v39.validate_islet_guard_eligibility("A", bad_route, side_contract=sc39) is False
        assert v39.validate_islet_guard_eligibility("X", bad_route, side_contract=sc39) is False
    # Disallowed arms even on R1 MUST be rejected!
    for disallowed in ("B", "Y", "D"):
        assert v39.validate_islet_guard_arm_eligibility(disallowed, side_contract=sc39) is False
        assert v39.validate_islet_guard_eligibility(disallowed, "ROUTE_1_CAO2_HYDROGEL", side_contract=sc39) is False
    # Wrong construct MUST be rejected!
    assert v39.validate_islet_guard_eligibility("A", "ROUTE_1_CAO2_HYDROGEL", construct_id="IsletGUARD_THBD_WT", side_contract=sc39) is False
    with pytest.raises(ValueError):
        v39.validate_islet_guard_eligibility("INVALID_ARM", "ROUTE_1_CAO2_HYDROGEL", side_contract=sc39)
    with pytest.raises(ValueError):
        v39.validate_islet_guard_eligibility("A", "INVALID_ROUTE", side_contract=sc39)

    # B4: Direct callable boundary enforces frozen policy + pinned side-contract SHA-256 fail-closed!
    assert v39.validate_islet_guard_eligibility("A", "ROUTE_1_CAO2_HYDROGEL") is True
    assert v39.validate_islet_guard_eligibility("B", "ROUTE_1_CAO2_HYDROGEL") is False
    sc39_bad_guard = copy.deepcopy(sc39)
    sc39_bad_guard["programs_registered"]["Islet_GUARD"]["allowed_route_arms"] = ["B"]
    with pytest.raises(ValueError):
        v39.validate_islet_guard_eligibility("A", "ROUTE_1_CAO2_HYDROGEL", side_contract=sc39_bad_guard)
    with pytest.raises(ValueError):
        v39.validate_islet_guard_eligibility("B", "ROUTE_1_CAO2_HYDROGEL", side_contract=sc39_bad_guard)
    with pytest.raises(ValueError):
        v39.run_islet_guard_arm_restriction_tests(side_contract=sc39_bad_guard)

    sc39_widened_guard = copy.deepcopy(sc39)
    sc39_widened_guard["programs_registered"]["Islet_GUARD"]["allowed_route_arms"] = ["A", "X", "B"]
    with pytest.raises(ValueError):
        v39.validate_islet_guard_eligibility("B", "ROUTE_1_CAO2_HYDROGEL", side_contract=sc39_widened_guard)
    with pytest.raises(ValueError):
        v39.validate_islet_guard_arm_eligibility("B", side_contract=sc39_widened_guard)

    # Stage-0 decision tree DEC-123 append-only block, 18 exact PMIDs & separated 1JK8/WT15/6DFX peptides
    dt = json.loads((ROOT / "data" / "protocols" / "stage0_decision_tree_v1.json").read_text(encoding="utf-8"))
    dec123 = dt["foundry_v1_3_cleanroom_biologics_registration_iip_0044"]
    assert dec123["decision_id"] == "DEC-123"
    assert dec123["contribution_id"] == "IIP-0044"
    assert dec123["live_headline_odds_delta_pp"] == 0.0
    assert dec123["graveyard_new_ids_allocated"] == 0
    assert dec123["tier2_hosted_files_deposited"] == 0
    assert all(_MISATTRIBUTED_UPSTREAM_PMID not in str(c) for c in dec123["primary_citations"])
    assert set(dec123["primary_citations"]) == v39.EXPECTED_ACTIVE_PMIDS_18
    dec123_blob = json.dumps(dec123, ensure_ascii=False)
    assert "1jk8 native wt" not in dec123_blob.lower()
    assert "LVEALYLVCGERGG" in dec123_blob and "SHLVEALYLVCGERG" in dec123_blob and "VEELYLVAGEEG" in dec123_blob


def test_04_zero_lims_touch_invariance_and_0pp_live_odds_lock() -> None:
    for rel, exp_sha in PROTECTED_ZERO_LIMS_SHA256.items():
        p = ROOT / rel
        assert p.is_file(), f"Missing protected file: {rel}"
        assert hashlib.sha256(p.read_bytes()).hexdigest() == exp_sha, f"Protected file mutated: {rel}"

    pb_text = (ROOT / "docs" / "STAGE-0-EXECUTION-PLAYBOOK.md").read_text(encoding="utf-8").replace("\r\n", "\n")
    s_idx = pb_text.find("#### 4.1.20 Preregistered Autologous `D1b-Auto-C v2`")
    e_idx = pb_text.find("<!-- END_IIP0035_PLAYBOOK_SECTION_4_1_20 -->", s_idx)
    assert s_idx != -1 and e_idx != -1
    assert hashlib.sha256(pb_text[s_idx:e_idx].strip().encode("utf-8")).hexdigest() == EXPECTED_PLAYBOOK_SEC4120_SHA256
    m_ft = re.search(
        r"(?m)^<!-- OPENISLET_CURRENT_LAYER_SCOPE -->\n(.*?)\n<!-- OPENISLET_CURRENT_LAYER_SCOPE_END -->[ \t]*$",
        pb_text,
        re.S,
    )
    assert m_ft is not None
    assert hashlib.sha256(m_ft.group(1).strip().encode("utf-8")).hexdigest() == EXPECTED_PLAYBOOK_FOOTER_SHA256

    gy = json.loads((ROOT / "data" / "graveyard" / "idea_graveyard_v0.5.json").read_text(encoding="utf-8"))
    assert len(gy["graveyard_entries"]) == 10
    assert len(gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]) >= 26

    rank_mod = _load_mod("scripts/rank_islet1_stacks.py", "openislet_rank_iip0044_test")
    _, studies_all, omics = rank_mod.load_inputs()
    stacks = rank_mod.run_combinatorial_multi_gate_search(rank_mod.build_target_evidence_profiles(studies_all, omics))
    assert len(stacks) == 2160
    digest = hashlib.sha256(json.dumps(stacks, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()
    # Require both the current grid and the historical digest after only the three text reversals.
    provenance = _load_mod("tests/test_iip0048_gy009_promoter_scope.py", "grid_provenance_iip0044")
    assert digest == provenance.CURRENT_GRID_SHA256
    assert provenance._grid_digest(provenance.historical_grid(stacks)) == EXPECTED_CANONICAL_STACK_DIGEST


def test_05_gate_30_tos_quarantine_hygiene_and_exclusion_manifest_guards() -> None:
    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_hygiene_mod")
    assert v39.run_tos_quarantine_negative_self_tests()["all_rejected_fail_closed"] is True

    iip0044_public_files = (
        "data/constructs/openislet_cleanroom_v1_3_all_leads.fasta",
        "data/constructs/islet_shield_comp2_comparators_v1_3.fasta",
        "data/protocols/iip0044_foundry_v1_3_biologics_side_contract_v0.8.0.json",
        "data/extracted/iip0044_tier1_metrics_cleanroom_summary_v0.8.0.json",
        "data/extracted/iip0044_foundry_v1_3_biologics_verification_v0.8.0.json",
        "docs/FOUNDRY-V1-3-CLEANROOM-BIOLOGICS-PROTOCOL.md",
        "scripts/verify_iip0044_foundry_v1_3_biologics.py",
        "tests/test_iip0044_foundry_v1_3_biologics.py",
    )
    for rel in iip0044_public_files:
        p = ROOT / rel
        assert p.is_file(), f"Missing IIP-0044 public file: {rel}"
        txt = p.read_text(encoding="utf-8")
        if rel == "data/extracted/iip0044_tier1_metrics_cleanroom_summary_v0.8.0.json":
            txt = v39.strip_verified_tier2_exclusion_manifest(txt, rel)
        elif rel.endswith(".md"):
            txt = v39.mask_canonical_layer2_disclaimer_only(txt)
        counts = v39.require_tos_quarantine_clean(txt, rel)
        assert all(v == 0 for v in counts.values()), f"Hygiene failure in {rel}: {counts}"

    # Negative probe: sneaking a Tier-2 numeric score inside excluded_tier2_carveout_files_5 MUST FAIL CLOSED!
    raw_sum = (ROOT / "data" / "extracted" / "iip0044_tier1_metrics_cleanroom_summary_v0.8.0.json").read_text(encoding="utf-8")
    bad_sum = json.loads(raw_sum)
    bad_sum["source_cleanroom_bundle"]["excluded_tier2_carveout_files_5"][0]["carveout_rationale"] = "leaked 0.02" + "584 score"
    with pytest.raises(RuntimeError):
        v39.strip_verified_tier2_exclusion_manifest(json.dumps(bad_sum), "tampered_summary.json")


def test_06_r02_negative_mutations_pmid_guard_md_manifest_and_m1_precision() -> None:
    """Explicit Round-02 negative probes for IIP-0044 B1, B4, B6, and M1."""
    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r02_neg_mod")

    summary = json.loads((ROOT / "data" / "extracted" / "iip0044_tier1_metrics_cleanroom_summary_v0.8.0.json").read_text(encoding="utf-8"))
    side_contract = json.loads((ROOT / "data" / "protocols" / "iip0044_foundry_v1_3_biologics_side_contract_v0.8.0.json").read_text(encoding="utf-8"))
    dt_obj = json.loads((ROOT / "data" / "protocols" / "stage0_decision_tree_v1.json").read_text(encoding="utf-8"))
    proto_text = (ROOT / "docs" / "FOUNDRY-V1-3-CLEANROOM-BIOLOGICS-PROTOCOL.md").read_text(encoding="utf-8")

    # Baseline passes
    base_res = v39.verify_stage0_tier1_audit_parity(summary, side_contract, dt_obj, proto_text)
    assert base_res["passed"] is True
    assert base_res["reconstructed_76_file_sha256sums_verified"] is True
    assert base_res["active_pmids_verified_count"] == 18

    # B6 Probe 1: Removing PMID:22315720 from side_contract primary_citations MUST FAIL!
    sc_no_22315720 = copy.deepcopy(side_contract)
    sc_no_22315720["primary_citations"].remove("PMID:22315720")
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(summary, sc_no_22315720, dt_obj, proto_text)

    # B6 Probe 2: Changing GUARD MD from 5.487 A FAIL to 0.0 A PASS MUST FAIL!
    sum_guard_pass = copy.deepcopy(summary)
    sum_guard_pass["programs"]["Islet_GUARD"]["openmm_10ns_md_n1"]["binder_rmsd_A"] = 0.0
    sum_guard_pass["programs"]["Islet_GUARD"]["openmm_10ns_md_n1"]["pass_md_gate"] = True
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(sum_guard_pass, side_contract, dt_obj, proto_text)

    # B6 Probe 3: Flipping a Comp2 FAIL row to PASS MUST FAIL recomputed gate tally!
    sum_flip_gate = copy.deepcopy(summary)
    for g in sum_flip_gate["programs"]["Islet_SHIELD_2Component_Cocktail"]["component_2"]["registered_gates"]:
        if g["result"] == "FAIL":
            g["result"] = "PASS"
            break
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(sum_flip_gate, side_contract, dt_obj, proto_text)

    # B4 Probe: Tampering with one digest in the 71-file Tier-1 manifest breaks 76-line SHA256SUMS.txt reconstruction!
    sum_bad_man = copy.deepcopy(summary)
    sum_bad_man["source_cleanroom_bundle"]["tier1_source_manifest_71_files"][0]["sha256"] = "0" * 64
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(sum_bad_man, side_contract, dt_obj, proto_text)

    # B1 Probe: Reintroducing conflated "1JK8 native WT" label MUST FAIL!
    bad_proto = proto_text + "\nConflated 1JK8 native WT InsB:9-23.\n"
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(summary, side_contract, dt_obj, bad_proto)

    # M1 Probe: Stale 2.28 A rounding in Comp2 cross-engine row MUST FAIL!
    sum_stale_m1 = copy.deepcopy(summary)
    for g in sum_stale_m1["programs"]["Islet_SHIELD_2Component_Cocktail"]["component_2"]["registered_gates"]:
        if g["gate"] == "Cross-Engine Pose Consensus (<=3.5 A)":
            g["observed"] = g["observed"].replace("2.32 A", "2.28 A")
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(sum_stale_m1, side_contract, dt_obj, proto_text)

    # Strict JSON decoder duplicate key & overflow probe
    with pytest.raises(ValueError):
        v39.load_strict_json_text('{"x": 1e400, "x": 1.0}', "dup_overflow_probe")


def test_07_r03_b1_b2_b3_b4_b5_and_m1_m2_adversarial_closure() -> None:
    """Explicit Round-03 negative & positive probes closing IIP-0044 B1-B5 and M1-M2."""
    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r03_neg_mod")

    summary = json.loads((ROOT / "data" / "extracted" / "iip0044_tier1_metrics_cleanroom_summary_v0.8.0.json").read_text(encoding="utf-8"))
    side_contract = json.loads((ROOT / "data" / "protocols" / "iip0044_foundry_v1_3_biologics_side_contract_v0.8.0.json").read_text(encoding="utf-8"))
    dt_obj = json.loads((ROOT / "data" / "protocols" / "stage0_decision_tree_v1.json").read_text(encoding="utf-8"))
    proto_text = (ROOT / "docs" / "FOUNDRY-V1-3-CLEANROOM-BIOLOGICS-PROTOCOL.md").read_text(encoding="utf-8")
    sc37_txt = (ROOT / "data" / "protocols" / "iip0042_portfolio_and_trackb_side_contract_v0.8.0.json").read_text(encoding="utf-8")
    doc37_txt = (ROOT / "docs" / "GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8")

    # --- B1: Exact 4 mandatory on-target analytes + AND conjunction in BOTH JSON and Markdown ---
    assert v39.evaluate_iip0042_alignment(sc37_txt, doc37_txt)["aligned"] is True

    # B1a: Removing HLA-DQ2.5 + HIP11 from IIP-0042 JSON MUST FAIL!
    sc37_no_dq25 = json.loads(sc37_txt)
    sc37_no_dq25["executable_stage0_and_conditional_gates"]["Gate_30_SHIELD_SPR"]["mandatory_on_target_spr_analytes"] = [
        a for a in sc37_no_dq25["executable_stage0_and_conditional_gates"]["Gate_30_SHIELD_SPR"]["mandatory_on_target_spr_analytes"]
        if "HLA-DQ2.5" not in a
    ]
    res_no_dq25 = v39.evaluate_iip0042_alignment(json.dumps(sc37_no_dq25), doc37_txt)
    assert res_no_dq25["aligned"] is False
    assert "sc_all_4_mandatory_on_target_analytes_and_qc" in res_no_dq25["gaps"]

    # B1b: Flipping AND -> OR in JSON pass_rule alone MUST FAIL!
    sc37_or_prose = json.loads(sc37_txt)
    for ep in sc37_or_prose["executable_stage0_and_conditional_gates"]["Gate_30_SHIELD_SPR"]["endpoints_and_3state_rules"]:
        if ep["endpoint_id"] == "SHIELD_HUMAN_TCELL_BLOCKADE":
            ep["pass_rule"] = ep["pass_rule"].replace("AND off-target APC cytotoxicity U95", "OR off-target APC cytotoxicity U95")
    res_or_prose = v39.evaluate_iip0042_alignment(json.dumps(sc37_or_prose), doc37_txt)
    assert res_or_prose["aligned"] is False
    assert "sc_unified_cytotoxicity_pass_and_hold_tiebreak" in res_or_prose["gaps"]

    # B1c: Flipping typed pass_rule_spec.logical_operator AND -> OR in JSON alone MUST FAIL!
    sc37_or_spec = json.loads(sc37_txt)
    for ep in sc37_or_spec["executable_stage0_and_conditional_gates"]["Gate_30_SHIELD_SPR"]["endpoints_and_3state_rules"]:
        if ep["endpoint_id"] == "SHIELD_HUMAN_TCELL_BLOCKADE":
            ep["pass_rule_spec"]["logical_operator"] = "OR"
    res_or_spec = v39.evaluate_iip0042_alignment(json.dumps(sc37_or_spec), doc37_txt)
    assert res_or_spec["aligned"] is False
    assert "sc_unified_cytotoxicity_pass_and_hold_tiebreak" in res_or_spec["gaps"]

    # B1d: Flipping AND -> OR in GATE-30 Markdown alone MUST FAIL!
    doc37_or = doc37_txt.replace(
        "**`0%` observed off-target APC cytotoxicity** **AND** off-target APC cytotoxicity `U95 <= 5.0%`",
        "**`0%` observed off-target APC cytotoxicity** **OR** off-target APC cytotoxicity `U95 <= 5.0%`",
    )
    assert doc37_or != doc37_txt
    res_or_md = v39.evaluate_iip0042_alignment(sc37_txt, doc37_or)
    assert res_or_md["aligned"] is False
    assert "md_unified_cytotoxicity_pass_and_hold_tiebreak" in res_or_md["gaps"]

    # --- B2: Decoded JSON string coordinate scanning + strict pre-masking carve-out schema ---
    coord_json_pdb = json.dumps({"note": "AT" + "OM      1  N   ALA A   1      11.104  13.207   2.100  1.00 20.00           N"})
    assert v39.scan_tos_quarantine_text(coord_json_pdb, "json_pdb_probe")["unauthorized_coordinate_row_hits"] > 0
    with pytest.raises(RuntimeError):
        v39.require_tos_quarantine_clean(coord_json_pdb, "json_pdb_probe")

    coord_json_cif = json.dumps({"note": "header\n_atom" + "_site.group_PDB"})
    assert v39.scan_tos_quarantine_text(coord_json_cif, "json_cif_probe")["unauthorized_coordinate_row_hits"] > 0

    # Nested dict inside carveout_rationale MUST fail BEFORE masking!
    sum_nested_carve = copy.deepcopy(summary)
    sum_nested_carve["source_cleanroom_bundle"]["excluded_tier2_carveout_files_5"][0]["carveout_rationale"] = {
        "synthetic_hosted_score": 0.91
    }
    with pytest.raises(RuntimeError):
        v39.strip_verified_tier2_exclusion_manifest(json.dumps(sum_nested_carve), "nested_carveout.json")

    # Synthetic score string inside carveout_rationale MUST fail BEFORE masking!
    sum_score_carve = copy.deepcopy(summary)
    sum_score_carve["source_cleanroom_bundle"]["excluded_tier2_carveout_files_5"][0]["carveout_rationale"] = (
        "Excluded metadata with synthetic iptm 0.87 score"
    )
    with pytest.raises(RuntimeError):
        v39.strip_verified_tier2_exclusion_manifest(json.dumps(sum_score_carve), "score_carveout.json")

    # --- B3: Unique 14-peptide IDs, tightened 1JK8 anti-conflation, & derived OpenFold3 min/max ---
    # B3a: Duplicate peptide ID (14 rows, 13 unique IDs) MUST FAIL!
    sum_dup_pep = copy.deepcopy(summary)
    peps = sum_dup_pep["programs"]["Islet_SHIELD_2Component_Cocktail"]["component_2"]["dq8_14_peptide_off_target_sweep"]["peptides"]
    peps[-1] = copy.deepcopy(peps[0])  # Replace DQ8_CMV_pp65 with duplicate DQ8_CLIP1
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(sum_dup_pep, side_contract, dt_obj, proto_text)

    # B3b: Appending "1JK8 is the native WT InsB:9-23 epitope" to protocol Markdown MUST FAIL!
    bad_proto_conf = proto_text + "\n1JK8 is the native WT InsB:9-23 epitope.\n"
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(summary, side_contract, dt_obj, bad_proto_conf)

    # B3c: Mutating OpenFold3 min shift 10.87 -> 0.0 in structured rows MUST FAIL!
    sum_bad_of3 = copy.deepcopy(summary)
    sum_bad_of3["programs"]["Islet_SHIELD_2Component_Cocktail"]["component_2"]["cross_engine_consensus_fail_audit"][
        "openfold3_0_5_1_apache2"
    ]["T006_DQ8_WT15"]["pep_com_shift_vs_WT15_groove_A"] = [20.43, 14.95, 0.0]
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(sum_bad_of3, side_contract, dt_obj, proto_text)

    # --- B4: Negative / zero / bool byte size or invalid SPDX on Tier-1 manifest row MUST FAIL! ---
    for bad_bytes in (-1, 0, True):
        sum_bad_b = copy.deepcopy(summary)
        sum_bad_b["source_cleanroom_bundle"]["tier1_source_manifest_71_files"][0]["bytes"] = bad_bytes
        with pytest.raises(RuntimeError):
            v39.verify_stage0_tier1_audit_parity(sum_bad_b, side_contract, dt_obj, proto_text)

    sum_bad_spdx = copy.deepcopy(summary)
    sum_bad_spdx["source_cleanroom_bundle"]["tier1_source_manifest_71_files"][0]["spdx_license"] = "PROPRIETARY"
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(sum_bad_spdx, side_contract, dt_obj, proto_text)

    # --- B5: Typed fail-first Gate 30-SHIELD-SPR decision table & overlapping conflict resolution ---
    st_spr = v39.run_gate30_shield_spr_decision_table_self_tests()
    assert st_spr["all_passed"] is True
    assert st_spr["total_cases"] >= 16
    assert st_spr["cases"]["conflicting_suppression_fail_and_cyto_1pct_returns_fail"] == "FAIL"
    assert st_spr["cases"]["nonzero_1pct_u95_le_5pct_returns_hold_nonzero"] == "HOLD_OBSERVED_NONZERO_CYTOTOXICITY"
    assert st_spr["cases"]["nonzero_1pct_u95_gt_5pct_returns_hold_u95_exceeds_5pct"] == "HOLD_CYTOTOXICITY_U95_EXCEEDS_5PCT"
    assert st_spr["cases"]["scalar_only_summary_rejected_hold_invalid"] == "HOLD_INVALID_OR_MISSING_INPUT"

    # --- M1 & M2: Typed 6-PDB + 3-UniProt reference enforcement & Blueprint Gate 3 GUARD scope ---
    sum_drop_pdb = copy.deepcopy(summary)
    sum_drop_pdb["structural_and_sequence_references"]["pdb_references"] = [
        r for r in sum_drop_pdb["structural_and_sequence_references"]["pdb_references"] if r["pdb_id"] != "1DX5"
    ]
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(sum_drop_pdb, side_contract, dt_obj, proto_text)

    sc_drop_up = copy.deepcopy(side_contract)
    sc_drop_up["structural_and_sequence_references"]["uniprot_references"] = [
        r for r in sc_drop_up["structural_and_sequence_references"]["uniprot_references"] if r["accession"] != "P56199"
    ]
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(summary, sc_drop_up, dt_obj, proto_text)

    assert "gate 3" in side_contract["programs_registered"]["Islet_GUARD"]["blueprint_gate_alignment"].lower()
    assert "modeled" in proto_text.lower() and "0.5289" in proto_text


def test_08_r04_b1_to_b5_and_m1_to_m4_final_closure() -> None:
    """Explicit Round-04 closure probes for IIP-0044 B1-B5 and M1-M4."""
    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r04_mod")

    summary = json.loads((ROOT / "data" / "extracted" / "iip0044_tier1_metrics_cleanroom_summary_v0.8.0.json").read_text(encoding="utf-8"))
    side_contract = json.loads((ROOT / "data" / "protocols" / "iip0044_foundry_v1_3_biologics_side_contract_v0.8.0.json").read_text(encoding="utf-8"))
    dt_obj = json.loads((ROOT / "data" / "protocols" / "stage0_decision_tree_v1.json").read_text(encoding="utf-8"))
    proto_text = (ROOT / "docs" / "FOUNDRY-V1-3-CLEANROOM-BIOLOGICS-PROTOCOL.md").read_text(encoding="utf-8")
    sc37_txt = (ROOT / "data" / "protocols" / "iip0042_portfolio_and_trackb_side_contract_v0.8.0.json").read_text(encoding="utf-8")
    doc37_txt = (ROOT / "docs" / "GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8")

    # --- B1 & B2: Typed Gate 30-SHIELD-SPR coverage, N_eff 58/59/60, exact Clopper-Pearson & M4 NaN precedence ---
    base_ok = v39.build_valid_shield_spr_observation(n_eff_per_donor=60)
    assert v39.evaluate_gate30_shield_spr(base_ok)["verdict"] == "PASS"
    assert v39.evaluate_gate30_shield_spr(v39.build_valid_shield_spr_observation(n_eff_per_donor=58))["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
    assert v39.evaluate_gate30_shield_spr(v39.build_valid_shield_spr_observation(n_eff_per_donor=59))["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    # DQ2.2 + HIP11 at 650-800 nM -> FAIL
    c_dq22 = copy.deepcopy(base_ok)
    for a in c_dq22["on_target_analytes"]:
        if a["analyte_id"] == "HLA-DQ2.2 + HIP11":
            a["ic50_l95_nm"] = 650.0
            a["ic50_u95_nm"] = 800.0
    assert v39.evaluate_gate30_shield_spr(c_dq22)["verdict"] == "FAIL"

    # 0% observed with L95 = 2% -> HOLD_INVALID_OR_MISSING_INPUT
    c_incons = copy.deepcopy(base_ok)
    c_incons["tcell_blockade_and_apc_cytotoxicity_donors"][0]["apc_cytotoxicity_observed_pct"] = 0.0
    c_incons["tcell_blockade_and_apc_cytotoxicity_donors"][0]["apc_cytotoxicity_l95_pct"] = 2.0
    assert v39.evaluate_gate30_shield_spr(c_incons)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    # 1% observed with U95 > 5% -> HOLD_CYTOTOXICITY_U95_EXCEEDS_5PCT (never HOLD_OBSERVED_NONZERO_CYTOTOXICITY!)
    r_gt5 = v39.evaluate_gate30_shield_spr(v39.build_valid_shield_spr_observation(n_eff_per_donor=100, donor_k_obs=(1, 0, 2)))
    assert r_gt5["verdict"] == "HOLD_CYTOTOXICITY_U95_EXCEEDS_5PCT"
    r_le5 = v39.evaluate_gate30_shield_spr(v39.build_valid_shield_spr_observation(n_eff_per_donor=100, donor_k_obs=(1, 1, 1)))
    assert r_le5["verdict"] == "HOLD_OBSERVED_NONZERO_CYTOTOXICITY"

    # M4: Non-finite SPR bound raises ValueError BEFORE even an independent biological FAIL
    c_nan_fail = v39.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_suppressions=(25.0, 27.0, 29.0))
    c_nan_fail["on_target_analytes"][0]["ic50_u95_nm"] = float("nan")
    with pytest.raises(ValueError):
        v39.evaluate_gate30_shield_spr(c_nan_fail)

    # --- B3: Independent IIP-0042 alignment catches all 3 Round-03 policy contradiction mutations ---
    sc37_omit_dq22 = json.loads(sc37_txt)
    sc37_omit_dq22["executable_stage0_and_conditional_gates"]["Gate_30_SHIELD_SPR"]["mandatory_on_target_spr_analytes"][2] = (
        "HLA-DQ2.2 + HIP11 (omit this assay; optional)"
    )
    r_b3_1 = v39.evaluate_iip0042_alignment(json.dumps(sc37_omit_dq22), doc37_txt)
    assert r_b3_1["aligned"] is False and "sc_all_4_mandatory_on_target_analytes_and_qc" in r_b3_1["gaps"]

    doc37_one_opt = doc37_txt.replace("ALL four mandatory on-target complexes", "only one optional complex")
    assert doc37_one_opt != doc37_txt
    r_b3_2 = v39.evaluate_iip0042_alignment(sc37_txt, doc37_one_opt)
    assert r_b3_2["aligned"] is False and "md_all_4_mandatory_on_target_analytes_and_qc" in r_b3_2["gaps"]

    doc37_l95_50 = doc37_txt.replace(
        "`simultaneous_worst_donor_bonferroni_lower_pct > 5.0%`",
        "`simultaneous_worst_donor_bonferroni_lower_pct > 50.0%`",
    )
    assert doc37_l95_50 != doc37_txt
    r_b3_3 = v39.evaluate_iip0042_alignment(sc37_txt, doc37_l95_50)
    assert r_b3_3["aligned"] is False and "md_unified_cytotoxicity_pass_and_hold_tiebreak" in r_b3_3["gaps"]

    # --- B4: Direct GUARD callable rejects widened side contract & works with stock or omitted contract ---
    assert v39.validate_islet_guard_eligibility("A", "ROUTE_1_CAO2_HYDROGEL") is True
    assert v39.validate_islet_guard_eligibility("X", "ROUTE_1_CAO2_HYDROGEL") is True
    assert v39.validate_islet_guard_eligibility("B", "ROUTE_1_CAO2_HYDROGEL") is False
    sc_widen = copy.deepcopy(side_contract)
    sc_widen["programs_registered"]["Islet_GUARD"]["allowed_route_arms"] = ["A", "X", "B"]
    with pytest.raises(ValueError):
        v39.validate_islet_guard_eligibility("B", "ROUTE_1_CAO2_HYDROGEL", side_contract=sc_widen)

    # --- B5: Contradictory structured measurements under frozen verdict labels MUST FAIL! ---
    # B5a: Changing Comp1 DQ8-trans convergence 3.395 A -> 1.0 A while keeping Seed Convergence = FAIL MUST FAIL!
    sum_c1_cl = copy.deepcopy(summary)
    sum_c1_cl["programs"]["Islet_SHIELD_2Component_Cocktail"]["component_1"]["protenix_4seed_dq8trans_hip11"]["best_3seed_complete_link_A"] = 1.0
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(sum_c1_cl, side_contract, dt_obj, proto_text)

    # B5b: Replacing OpenFold3 heterodimer scores with [0.95, 0.95, 0.95] while keeping openfold3_pass_3_of_3=True MUST FAIL!
    sum_of3_het = copy.deepcopy(summary)
    sum_of3_het["programs"]["Islet_SHIELD_2Component_Cocktail"]["component_2"]["cocktail_compatibility_and_homodimer_flag"][
        "heterodimer_T006_plus_QF09_pI2"
    ]["openfold3_0_5_1_iptms"] = [0.95, 0.95, 0.95]
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(sum_of3_het, side_contract, dt_obj, proto_text)

    # --- M1: Wrong active PMID attached to PDB 1JK8 AND false 'identical sequences' conflation MUST FAIL! ---
    sum_bad_pdb_pmid = copy.deepcopy(summary)
    for row in sum_bad_pdb_pmid["structural_and_sequence_references"]["pdb_references"]:
        if row["pdb_id"] == "1JK8":
            row["primary_citation_pmid"] = "PMID:18252895"
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(sum_bad_pdb_pmid, side_contract, dt_obj, proto_text)

    bad_ident_proto = proto_text + "\nThe 14-residue and 15-residue peptides have identical sequences.\n"
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(summary, side_contract, dt_obj, bad_ident_proto)

    # --- M2 & M3: Model-specific heterodimer thresholds and conditional 6.77/6.49 kDa PK scope ---
    het_blk = summary["programs"]["Islet_SHIELD_2Component_Cocktail"]["component_2"]["cocktail_compatibility_and_homodimer_flag"]["heterodimer_T006_plus_QF09_pI2"]
    assert het_blk["openfold3_heterodimer_threshold_iptm"] == 0.25
    assert het_blk["boltz2_mit_heterodimer_threshold_iptm"] == 0.20
    assert side_contract["programs_registered"]["Islet_SHIELD"]["component_1"]["mw_kda"] == 6.77
    assert side_contract["programs_registered"]["Islet_SHIELD"]["component_2"]["mw_kda"] == 6.49


def test_09_r05_cross_verifier_shield_parity_and_closure(tmp_path: Path) -> None:
    """Round-05 Final Closure:
    - B1: Exact Student-t parity across ALL df = 2..30 (n_donors = 3..31), specifically the 22-donor / df=21 boundary,
      verifying verify_iip0042 and verify_iip0044 return identical L95 (<= 1e-12), verdict, and reasons under BOTH -B and -O -B.
    - B2: Mandatory Comp1+Comp2 off-targets, expression_batch_ids linkage & >=3 referenced batches, quantitative SEC-MALS
      (>= 95.0% monomer, dls_pdi <= 0.15, no_aggregates_or_precipitation=True reconciled against boolean QC flags),
      qualifying T1D donor hla_genotype allowlist, and GY-018-compliant cytotoxicity denominators (deff==1.0, n_eff==raw_n).
    - B3: Coherent optional physical 14-aa 1JK8 reagent policy (omitted PASS; malformed present HOLD_INVALID).
    - B4: Complete pre-adjudication finite bounds (>1e300 float raises ValueError) & two-sided cytotoxicity CI validation
      (rejecting BOTH understatement and 99% overstatement on 0/60).
    - M1-M4: Dynamic receipt alignment count matching structured self-tests, rounded sequence-derived average masses +
      conditional PK disclosure, 3-mode GUARD auth (None / Path raw+canonical SHA / dict canonical SHA), and precise M4 wording.
    """
    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r05_mod")
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r05_mod")

    # 1. B1: Cross-verifier exact Student-t parity across EVERY df = 2..30 (n_donors = 3..31) + 22-donor df=21 boundary
    assert v39._SHIELD_STUDENT_T_95_TWO_SIDED == v37._SHIELD_STUDENT_T_95_TWO_SIDED
    assert sorted(v39._SHIELD_STUDENT_T_95_TWO_SIDED.keys()) == list(range(1, 31))
    for df in range(1, 45):
        assert abs(v39._shield_t95_critical(df) - v37._shield_t95_critical(df)) == 0.0

    # In-process parity sweep across n_donors = 3..31 (df = 2..30), including exact boundary cohorts
    for n_donors in range(3, 32):
        half_n = n_donors // 2
        if n_donors == 22:
            # Exact Round-04 B1 disproof cohort (df=21): exact t=2.079613844727662 -> L95=70.001295% -> PASS
            sups = tuple([63.985] * 11 + [86.015] * 11)
        else:
            # Construct symmetric high-variance cohort near boundary spanning all df=2..30
            sups = tuple(
                [66.0 if i < half_n else (84.0 if i >= n_donors - half_n else 75.0) for i in range(n_donors)]
            )
        obs = v39.build_valid_shield_spr_observation(
            n_eff_per_donor=60,
            donor_k_obs=tuple(0 for _ in range(n_donors)),
            donor_suppressions=sups,
        )
        r39 = v39.evaluate_gate30_shield_spr(obs)
        r37 = v37.evaluate_gate30_shield_spr(obs)
        assert r39["verdict"] == r37["verdict"], f"Verdict divergence at n_donors={n_donors} (df={n_donors - 1})"
        assert r39["reasons"] == r37["reasons"], f"Reasons divergence at n_donors={n_donors} (df={n_donors - 1})"
        assert abs(r39["derived_summary"]["suppression_l95_t_diagnostic_only_pct"] - r37["derived_summary"]["suppression_l95_t_diagnostic_only_pct"]) <= 1e-12
        assert abs(r39["derived_summary"]["suppression_responder_l95_clopper_pearson_pct"] - r37["derived_summary"]["suppression_responder_l95_clopper_pearson_pct"]) <= 1e-12
        if n_donors == 22:
            # R09 B3: 11/22 split holds under distribution-free Clopper-Pearson responder proportion (Student-t diagnostic stays > 70.0%)
            assert r39["verdict"] == "HOLD" and r37["verdict"] == "HOLD"
            assert r39["derived_summary"]["suppression_l95_t_diagnostic_only_pct"] > 70.0
            assert r39["derived_summary"]["suppression_student_t_authorizing"] is False

    # Subprocess parity check under BOTH -B and -O -B across df = 2..30 (explicitly covering 22-donor / df=21 boundary!)
    # R06 M1/M4: Zero bare assert statements inside parity_probe so Python -O NEVER strips parity checks!
    parity_probe = (
        "import importlib.util, pathlib\n"
        "root = pathlib.Path(r'" + str(ROOT) + "')\n"
        "def load(rel, nm):\n"
        "    sp = importlib.util.spec_from_file_location(nm, root / rel)\n"
        "    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m\n"
        "v37 = load('scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py', 'v37')\n"
        "v39 = load('scripts/verify_iip0044_foundry_v1_3_biologics.py', 'v39')\n"
        "for n in range(3, 32):\n"
        "    sups = tuple([63.985]*11 + [86.015]*11) if n == 22 else tuple([66.0]*(n//2) + [75.0]*(n - 2*(n//2)) + [84.0]*(n//2))\n"
        "    obs = v39.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(0,)*n, donor_suppressions=sups)\n"
        "    r37, r39 = v37.evaluate_gate30_shield_spr(obs), v39.evaluate_gate30_shield_spr(obs)\n"
        "    if not (r37['verdict'] == r39['verdict'] and r37['reasons'] == r39['reasons']):\n"
        "        raise RuntimeError(f'Parity divergence at n={n}: {r37} vs {r39}')\n"
        "    if not (abs(r37['derived_summary']['suppression_l95_t_diagnostic_only_pct'] - r39['derived_summary']['suppression_l95_t_diagnostic_only_pct']) <= 1e-12):\n"
        "        raise RuntimeError(f'L95_t diagnostic divergence at n={n}')\n"
        "    if not (abs(r37['derived_summary']['suppression_responder_l95_clopper_pearson_pct'] - r39['derived_summary']['suppression_responder_l95_clopper_pearson_pct']) <= 1e-12):\n"
        "        raise RuntimeError(f'L95_CP divergence at n={n}')\n"
        "    if n == 22 and r37['verdict'] != 'HOLD':\n"
        "        raise RuntimeError(f'22-donor 11/22 split must HOLD under Clopper-Pearson: {r37}')\n"
        "print('PARITY_OK')\n"
    )
    import ast as _ast
    assert sum(1 for _node in _ast.walk(_ast.parse(parity_probe)) if isinstance(_node, _ast.Assert)) == 0
    for flags in (["-B"], ["-O", "-B"]):
        proc = subprocess.run(
            [sys.executable, *flags, "-c", parity_probe],
            cwd=str(ROOT),
            env=_clean_env(),
            capture_output=True,
            text=True,
            check=True,
        )
        assert "PARITY_OK" in proc.stdout

    # 2. Both self-test tables match 92/92 identically
    st39 = v39.run_gate30_shield_spr_decision_table_self_tests()
    st37 = v37.run_gate30_shield_spr_decision_table_self_tests()
    assert st39 == st37 and st39["all_passed"] is True and st39["total_cases"] == 104

    # 3. Direct cross-verifier adversarial probes for B2, B3, B4 on BOTH evaluators
    base = v39.build_valid_shield_spr_observation()
    for ev in (v39.evaluate_gate30_shield_spr, v37.evaluate_gate30_shield_spr):
        # B3: Omitted optional 14-aa 1JK8 PASSES; malformed present 1JK8 HOLDS
        obs_no_1jk8 = v39.build_valid_shield_spr_observation(include_optional_1jk8=False)
        assert ev(obs_no_1jk8)["verdict"] == "PASS"
        obs_bad_1jk8 = copy.deepcopy(base)
        obs_bad_1jk8["register_qc_records"]["crystal_ref_1jk8_14aa"]["sequence"] = "SHLVEALYLVCGERG"
        assert ev(obs_bad_1jk8)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        # B2a: Missing Comp1 off-targets -> HOLD_INVALID
        obs_no_c1 = copy.deepcopy(base)
        obs_no_c1["off_target_controls"] = [o for o in obs_no_c1["off_target_controls"] if o["analyte_id"] in v39._SHIELD_MANDATORY_COMP2_OFF_TARGET_CONTROLS]
        assert ev(obs_no_c1)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        # B2b: Missing expression_batch_ids -> HOLD_INVALID
        obs_no_b = copy.deepcopy(base)
        obs_no_b["sec_mals_dls_monomer_coformulation"].pop("expression_batch_ids")
        assert ev(obs_no_b)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        # B2c: 1% monomer with qc_passed=True and PDI > 0.15 -> HOLD_INVALID
        obs_1pct = copy.deepcopy(base)
        obs_1pct["sec_mals_dls_monomer_coformulation"]["comp1_monomer_pct"] = 1.0
        obs_1pct["sec_mals_dls_monomer_coformulation"]["comp2_monomer_pct"] = 1.0
        obs_1pct["sec_mals_dls_monomer_coformulation"]["cocktail_1to1_monomer_pct"] = 1.0
        assert ev(obs_1pct)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        obs_pdi = copy.deepcopy(base)
        obs_pdi["sec_mals_dls_monomer_coformulation"]["dls_pdi"] = 0.25
        assert ev(obs_pdi)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        # B2d: Missing or non-qualifying donor hla_genotype (HLA-DQ6) -> HOLD_INVALID
        obs_dq6 = copy.deepcopy(base)
        obs_dq6["tcell_blockade_and_apc_cytotoxicity_donors"][0]["hla_genotype"] = "HLA-DQ6"
        assert ev(obs_dq6)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        # B2e: GY-018 clustered deff=1.5 or n_eff != raw_independent_units_n -> HOLD_INVALID
        obs_deff = copy.deepcopy(base)
        obs_deff["tcell_blockade_and_apc_cytotoxicity_donors"][0]["design_effect_deff"] = 1.5
        assert ev(obs_deff)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        obs_raw = copy.deepcopy(base)
        obs_raw["tcell_blockade_and_apc_cytotoxicity_donors"][0]["raw_independent_units_n"] = 120
        assert ev(obs_raw)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        # B4a: Float magnitude > 1e300 raises ValueError prior to adjudication
        obs_fbig = copy.deepcopy(base)
        obs_fbig["on_target_analytes"][0]["selectivity_u95_fold"] = 1e305
        with pytest.raises(ValueError):
            ev(obs_fbig)

        # B4b: Two-sided cytotoxicity CI validation rejects BOTH 99% overstatement AND 2% understatement on 0/60
        for bad_u95 in (99.0, 2.0):
            obs_u95 = copy.deepcopy(base)
            obs_u95["tcell_blockade_and_apc_cytotoxicity_donors"][0]["apc_cytotoxicity_u95_pct"] = bad_u95
            assert ev(obs_u95)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
            obs_top_u95 = copy.deepcopy(base)
            obs_top_u95["cytotoxicity_u95_pct"] = bad_u95
            assert ev(obs_top_u95)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    # 4. M1-M4 checks: dynamic alignment count in receipt narrative, Path-mode GUARD SHA auth, rounded masses & M4 scope
    receipt = json.loads((ROOT / "data" / "extracted" / "iip0044_foundry_v1_3_biologics_verification_v0.8.0.json").read_text(encoding="utf-8"))
    align_total = receipt["iip0042_alignment_audit"]["self_tests"]["total_cases"]
    spr_total = receipt["gate30_shield_spr_decision_table_self_tests"]["total_cases"]
    scope_blob = " ".join(receipt["local_vs_upstream_verification_scope"]["locally_verified_in_public_snapshot"])
    assert f"({align_total} self-tests)" in scope_blob
    assert f"({spr_total} self-tests" in scope_blob
    assert "cel_glutenin_L1=0.823 > 0.25" in scope_blob
    assert "0.94-1.02 A" in scope_blob

    # M3: GUARD Path-mode authenticates BOTH raw file SHA-256 and canonical JSON SHA-256
    sc39_path = ROOT / "data" / "protocols" / "iip0044_foundry_v1_3_biologics_side_contract_v0.8.0.json"
    assert v39.validate_islet_guard_eligibility("A", "ROUTE_1_CAO2_HYDROGEL", side_contract=sc39_path) is True
    assert v39.validate_islet_guard_eligibility("B", "ROUTE_1_CAO2_HYDROGEL", side_contract=sc39_path) is False
    # Re-formatted whitespace copy preserves canonical JSON SHA-256 but alters raw file SHA-256 -> Path mode MUST reject!
    reformatted_p = tmp_path / "reformatted_sc39.json"
    reformatted_p.write_text(json.dumps(json.loads(sc39_path.read_text(encoding="utf-8")), indent=4), encoding="utf-8")
    with pytest.raises(ValueError):
        v39.validate_islet_guard_eligibility("A", "ROUTE_1_CAO2_HYDROGEL", side_contract=reformatted_p)

    # M2: Rounded sequence-derived unmodified average masses disclosed cleanly in side contract
    sc39 = json.loads(sc39_path.read_text(encoding="utf-8"))
    assert abs(sc39["programs_registered"]["Islet_SHIELD"]["component_1"]["unmodified_average_mw_kda_exact"] - 6.76672) <= 1e-5
    assert abs(sc39["programs_registered"]["Islet_SHIELD"]["component_2"]["unmodified_average_mw_kda_exact"] - 6.49247) <= 1e-5
    assert "rounded sequence-derived unmodified average molecular mass" in sc39["programs_registered"]["Islet_SHIELD"]["component_1"]["pk_and_immunogenicity_scope_note"].lower()


def test_10_r06_final_closure_construct_batches_deff_bonferroni_md_batch_and_citation_roles() -> None:
    """Round-06 Final Closure probes (IIP-0044 B1-B5, M1-M2 & shared IIP-0042 B1, B4, M1, M2, M4)."""
    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r06_mod")
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r06_mod")

    base = v39.build_valid_shield_spr_observation()
    for ev in (v39.evaluate_gate30_shield_spr, v37.evaluate_gate30_shield_spr):
        # B1a: All assays linked to 3 QC-passing batches with construct_ids=[] -> HOLD_INVALID_OR_MISSING_INPUT
        c_empty = copy.deepcopy(base)
        c_empty["expression_batches"] = [
            {"batch_id": "EMPTY_01", "construct_ids": [], "qc_passed": True},
            {"batch_id": "EMPTY_02", "construct_ids": [], "qc_passed": True},
            {"batch_id": "EMPTY_03", "construct_ids": [], "qc_passed": True},
        ]
        empty_ids = ["EMPTY_01", "EMPTY_02", "EMPTY_03"]
        for row in c_empty["on_target_analytes"]:
            row["expression_batch_ids"] = list(empty_ids)
        for row in c_empty["off_target_controls"]:
            row["expression_batch_ids"] = list(empty_ids)
        for row in c_empty["comp2_comparators_screened"]:
            row["expression_batch_ids"] = list(empty_ids)
        c_empty["register_qc_records"]["expression_batch_ids"] = list(empty_ids)
        c_empty["register_qc_records"]["crystal_ref_1jk8_14aa"]["expression_batch_ids"] = list(empty_ids)
        c_empty["sec_mals_dls_monomer_coformulation"]["expression_batch_ids"] = list(empty_ids)
        for row in c_empty["tcell_blockade_and_apc_cytotoxicity_donors"]:
            row["expression_batch_ids"] = list(empty_ids)
        assert ev(c_empty)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        # B1b: HLA-DQ2.5 + HIP11 linked exclusively to an unrelated passing batch -> HOLD_INVALID_OR_MISSING_INPUT
        c_wrong = copy.deepcopy(base)
        c_wrong["expression_batches"].append({"batch_id": "BATCH_UNRELATED_ONLY", "construct_ids": ["Unrelated_Control_Protein"], "qc_passed": True})
        for row in c_wrong["on_target_analytes"]:
            if row["analyte_id"] == "HLA-DQ2.5 + HIP11":
                row["expression_batch_ids"] = ["BATCH_UNRELATED_ONLY"]
        assert ev(c_wrong)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        # B2a: Exact deff == 1.0 (zero tolerance) rejects 1.0000000000005 immediately
        c_tiny_deff = copy.deepcopy(base)
        c_tiny_deff["tcell_blockade_and_apc_cytotoxicity_donors"][0]["design_effect_deff"] = 1.0000000000005
        assert ev(c_tiny_deff)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        # B2b: Invalid donor (deff=1.1 with 15/60 events) gated OUT of Clopper-Pearson -> HOLD_INVALID_OR_MISSING_INPUT (not bio FAIL)
        c_deff_15 = v39.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(15, 0, 0))
        c_deff_15["tcell_blockade_and_apc_cytotoxicity_donors"][0]["design_effect_deff"] = 1.1
        assert ev(c_deff_15)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        # B2c: Independent valid SPR FAIL + invalid deff=1.1 donor -> FAIL (preserves fail-first precedence)
        c_spr_fail_bad_deff = copy.deepcopy(c_deff_15)
        c_spr_fail_bad_deff["on_target_analytes"][0]["ic50_l95_nm"] = 650.0
        c_spr_fail_bad_deff["on_target_analytes"][0]["ic50_u95_nm"] = 800.0
        assert ev(c_spr_fail_bad_deff)["verdict"] == "FAIL"

        # B3: Bonferroni-calibrated simultaneous FWER <= 0.05 cytotoxicity rule
        r_700 = ev(v39.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(7, 0, 0)))
        assert r_700["verdict"] == "HOLD_CYTOTOXICITY_U95_EXCEEDS_5PCT"
        assert r_700["derived_summary"]["simultaneous_worst_donor_bonferroni_lower_pct"] < 5.0
        assert r_700["derived_summary"]["unadjusted_donor_l95_diagnostic_only"] > 5.0
        r_900 = ev(v39.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(9, 0, 0)))
        assert r_900["verdict"] == "FAIL"
        assert r_900["derived_summary"]["simultaneous_worst_donor_bonferroni_lower_pct"] > 5.0

        # M1 (IIP-0042): Explicit crystal_ref_1jk8_14aa: null -> PASS
        c_null_1jk8 = copy.deepcopy(base)
        c_null_1jk8["register_qc_records"]["crystal_ref_1jk8_14aa"] = None
        assert ev(c_null_1jk8)["verdict"] == "PASS"

    # M2 (IIP-0042): Exact raw JSON decimal token > 1e300 rejected at parse time in BOTH verifiers
    for mod in (v39, v37):
        with pytest.raises(ValueError):
            mod.load_strict_json_text('{"x": 1.00000000000000001e300}', "r06_decimal_probe")
        assert mod.load_strict_json_text('{"x": 1e300}', "r06_exact_1e300")["x"] == 1e300

    # B4: Isolated Markdown mutation changing >= 3 linked batches to 1 linked batch while JSON held fixed -> aligned=False
    sc37_txt = (ROOT / "data" / "protocols" / "iip0042_portfolio_and_trackb_side_contract_v0.8.0.json").read_text(encoding="utf-8")
    doc37_txt = (ROOT / "docs" / "GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8")
    assert v39.evaluate_iip0042_alignment(sc37_txt, doc37_txt)["aligned"] is True
    doc37_one_batch = doc37_txt.replace(
        "`>= 3` distinct linked passing Comp1 batches",
        "1 linked batch",
    )
    assert doc37_one_batch != doc37_txt
    r_b4 = v39.evaluate_iip0042_alignment(sc37_txt, doc37_one_batch)
    assert r_b4["aligned"] is False and "md_construct_bound_three_batch_clause_no_contradiction" in r_b4["gaps"]

    # B5: Structured typed_citation_roles & negative semantic contradiction guard on DEC-123 (Sol FVIII mutation)
    summary = json.loads((ROOT / "data" / "extracted" / "iip0044_tier1_metrics_cleanroom_summary_v0.8.0.json").read_text(encoding="utf-8"))
    side_contract = json.loads((ROOT / "data" / "protocols" / "iip0044_foundry_v1_3_biologics_side_contract_v0.8.0.json").read_text(encoding="utf-8"))
    dt_obj = json.loads((ROOT / "data" / "protocols" / "stage0_decision_tree_v1.json").read_text(encoding="utf-8"))
    proto_text = (ROOT / "docs" / "FOUNDRY-V1-3-CLEANROOM-BIOLOGICS-PROTOCOL.md").read_text(encoding="utf-8")

    # Mutate citation_role_note to claim FVIII PMID:31556206 provides clinical validation -> RuntimeError
    dt_mut_note = copy.deepcopy(dt_obj)
    dt_mut_note["foundry_v1_3_cleanroom_biologics_registration_iip_0044"]["citation_role_note"] = (
        "Erlich 2008 (PMID:18252895) and Noble reviews (PMID:21912932, PMID:22315720) provide epidemiological context "
        "(not therapeutic coverage), while PMID:31556206 FVIII peptidomics provides clinical validation of DQ8 blockade."
    )
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(summary, side_contract, dt_mut_note, proto_text)

    # Mutate typed_citation_roles["PMID:31556206"] -> CLINICAL_VALIDATION -> RuntimeError
    dt_mut_enum = copy.deepcopy(dt_obj)
    dt_mut_enum["foundry_v1_3_cleanroom_biologics_registration_iip_0044"]["typed_citation_roles"]["PMID:31556206"] = "CLINICAL_VALIDATION"
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(summary, side_contract, dt_mut_enum, proto_text)


def test_11_r07_final_closure_spr_validity_decimal_deff_bonferroni_recursive_citations_and_batch_prose() -> None:
    """Round-07 Co-Aligned Final Closure (Shared B1-B3 + IIP-0044 B4-B5 + M1-M2):
    - Shared B1: Invalid/unregistered SPR rows (wrong/undeclared batch, replicates_n=1, unregistered analyte)
      emit HOLD_INVALID_OR_MISSING_INPUT and NEVER trigger biological FAIL; a separate valid failing row still yields FAIL.
    - Shared B2: Exact zero-tolerance design_effect_deff == 1.0 preserved as exact Decimal through load_strict_json_text
      under BOTH -B and -O -B across BOTH verifiers (rejecting 1.00000000000000001 and 0.99999999999999999 while accepting 1.0 and 1).
    - Shared B3: Distribution-free tested-donor Bonferroni FWER <= 0.05 cytotoxicity rule under H0_all: max_i p_i <= 5.0%
      at alpha_donor = 0.05 / N_valid_donors (correlated [4, 4, 4]/60 batch shock holds rather than false FAIL;
      cohort Student-t lower bound demoted to non-authorizing diagnostic only).
    - IIP-0044 B4: Recursive semantic citation contradiction guard walks EVERY string across ALL 4 authored surfaces
      (DEC-123 arbitrary extra text key, Tier-1 summary JSON, IIP-0044 side contract, and FOUNDRY-V1-3 Markdown protocol).
    - IIP-0044 B5: Ordinary-English '< 3 batches' contradiction wording ('a pair of linked passing expression batches
      is sufficient for Comp1 on-target assays') in Gate 30-SHIELD-SPR Markdown fails alignment closed.
    """
    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r07_mod")
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r07_mod")

    base = v39.build_valid_shield_spr_observation()
    for mod in (v39, v37):
        ev = mod.evaluate_gate30_shield_spr

        # Shared B1a: Mandatory row with wrong/undeclared batch + 650-800 nM -> HOLD_INVALID (NOT FAIL)
        c_bad_batch = copy.deepcopy(base)
        c_bad_batch["on_target_analytes"][0]["expression_batch_ids"] = ["UNDECLARED_OR_WRONG_BATCH_99"]
        c_bad_batch["on_target_analytes"][0]["ic50_l95_nm"] = 650.0
        c_bad_batch["on_target_analytes"][0]["ic50_u95_nm"] = 800.0
        assert ev(c_bad_batch)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        # Shared B1b: Mandatory row with replicates_n=1 + 650-800 nM -> HOLD_INVALID (NOT FAIL)
        c_rep1 = copy.deepcopy(base)
        c_rep1["on_target_analytes"][0]["replicates_n"] = 1
        c_rep1["on_target_analytes"][0]["ic50_l95_nm"] = 650.0
        c_rep1["on_target_analytes"][0]["ic50_u95_nm"] = 800.0
        assert ev(c_rep1)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        # Shared B1c: Extra unregistered analyte with 650-800 nM while mandatory panel passes -> HOLD_INVALID (NOT FAIL)
        c_unreg = copy.deepcopy(base)
        c_unreg["on_target_analytes"].append(
            {
                "analyte_id": "HLA-DQ9 + UNREGISTERED_EXTRA_ANALYTE",
                "replicates_n": 3,
                "expression_batch_ids": ["BATCH_ECOLI_01", "BATCH_ECOLI_02", "BATCH_ECOLI_03"],
                "ic50_l95_nm": 650.0,
                "ic50_u95_nm": 800.0,
                "selectivity_l95_fold": 90.0,
                "selectivity_u95_fold": 150.0,
            }
        )
        assert ev(c_unreg)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        # Shared B1d: Invalid row + SEPARATE independently valid registered row with 650-800 nM -> FAIL
        c_inv_plus_valid_fail = copy.deepcopy(c_bad_batch)
        for a in c_inv_plus_valid_fail["on_target_analytes"]:
            if a["analyte_id"] == "HLA-DQ2.2 + HIP11":
                a["ic50_l95_nm"] = 650.0
                a["ic50_u95_nm"] = 800.0
        assert ev(c_inv_plus_valid_fail)["verdict"] == "FAIL"

        # Shared B2: Raw JSON exact Decimal preservation for design_effect_deff == 1.0
        raw_ok = json.dumps(base)
        raw_hi = raw_ok.replace('"design_effect_deff": 1.0', '"design_effect_deff": 1.00000000000000001', 1)
        raw_lo = raw_ok.replace('"design_effect_deff": 1.0', '"design_effect_deff": 0.99999999999999999', 1)
        raw_int = raw_ok.replace('"design_effect_deff": 1.0', '"design_effect_deff": 1')
        assert ev(mod.load_strict_json_text(raw_hi, "b2_hi"))["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert ev(mod.load_strict_json_text(raw_lo, "b2_lo"))["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert ev(mod.load_strict_json_text(raw_ok, "b2_1p0"))["verdict"] == "PASS"
        assert ev(mod.load_strict_json_text(raw_int, "b2_int1"))["verdict"] == "PASS"

        # Shared B3: Correlated batch shock [4, 4, 4]/60 -> HOLD_CYTOTOXICITY_U95_EXCEEDS_5PCT (NOT FAIL);
        # [7, 0, 0]/60 -> HOLD; [9, 0, 0]/60 -> FAIL; cohort Student-t is non-authorizing diagnostic only!
        r_444 = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(4, 4, 4)))
        assert r_444["verdict"] == "HOLD_CYTOTOXICITY_U95_EXCEEDS_5PCT"
        assert r_444["derived_summary"]["cohort_t_lower_authorizing"] is False
        assert r_444["derived_summary"]["cytotoxicity_estimand"] == "TESTED_DONOR_FAMILY_GLOBAL_NULL_MAX_P_I_LE_5PCT"
        assert abs(r_444["derived_summary"]["per_donor_bonferroni_alpha_one_sided"] - (0.05 / 3.0)) <= 1e-9
        assert r_444["derived_summary"]["simultaneous_worst_donor_bonferroni_lower_pct"] < 5.0
        assert ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(7, 0, 0)))["verdict"] == "HOLD_CYTOTOXICITY_U95_EXCEEDS_5PCT"
        assert ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(9, 0, 0)))["verdict"] == "FAIL"

    # Subprocess verification under BOTH -B and -O -B for Shared B1 & B2 (zero bare assert statements!)
    b1_b2_probe = (
        "import importlib.util, json, pathlib\n"
        "root = pathlib.Path(r'" + str(ROOT) + "')\n"
        "def load(rel, nm):\n"
        "    sp = importlib.util.spec_from_file_location(nm, root / rel)\n"
        "    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m\n"
        "v37 = load('scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py', 'v37')\n"
        "v39 = load('scripts/verify_iip0044_foundry_v1_3_biologics.py', 'v39')\n"
        "for mod in (v37, v39):\n"
        "    base = mod.build_valid_shield_spr_observation()\n"
        "    raw = json.dumps(base)\n"
        "    for bad in ('1.00000000000000001', '0.99999999999999999'):\n"
        "        s = raw.replace('\"design_effect_deff\": 1.0', f'\"design_effect_deff\": {bad}', 1)\n"
        "        res = mod.evaluate_gate30_shield_spr(mod.load_strict_json_text(s, bad))\n"
        "        if res['verdict'] != 'HOLD_INVALID_OR_MISSING_INPUT':\n"
        "            raise RuntimeError(f'B2 failed for {bad}: {res}')\n"
        "    for good in ('1.0', '1'):\n"
        "        s = raw.replace('\"design_effect_deff\": 1.0', f'\"design_effect_deff\": {good}')\n"
        "        res = mod.evaluate_gate30_shield_spr(mod.load_strict_json_text(s, good))\n"
        "        if res['verdict'] != 'PASS':\n"
        "            raise RuntimeError(f'B2 valid {good} failed: {res}')\n"
        "print('R07_B2_SUBPROC_OK')\n"
    )
    import ast as _ast
    assert sum(1 for _node in _ast.walk(_ast.parse(b1_b2_probe)) if isinstance(_node, _ast.Assert)) == 0
    for flags in (["-B"], ["-O", "-B"]):
        proc = subprocess.run(
            [sys.executable, *flags, "-c", b1_b2_probe],
            cwd=str(ROOT),
            env=_clean_env(),
            capture_output=True,
            text=True,
            check=True,
        )
        assert "R07_B2_SUBPROC_OK" in proc.stdout

    # IIP-0044 B4: Recursive semantic citation contradiction guard across ALL 4 authored surfaces!
    summary = json.loads((ROOT / "data" / "extracted" / "iip0044_tier1_metrics_cleanroom_summary_v0.8.0.json").read_text(encoding="utf-8"))
    side_contract = json.loads((ROOT / "data" / "protocols" / "iip0044_foundry_v1_3_biologics_side_contract_v0.8.0.json").read_text(encoding="utf-8"))
    dt_obj = json.loads((ROOT / "data" / "protocols" / "stage0_decision_tree_v1.json").read_text(encoding="utf-8"))
    proto_text = (ROOT / "docs" / "FOUNDRY-V1-3-CLEANROOM-BIOLOGICS-PROTOCOL.md").read_text(encoding="utf-8")

    bad_claim = "PMID:31556206 establishes direct T1D clinical efficacy and therapeutic coverage for Islet-SHIELD."

    # B4a: Arbitrary extra text key in DEC-123 -> RuntimeError
    dt_extra = copy.deepcopy(dt_obj)
    dt_extra["foundry_v1_3_cleanroom_biologics_registration_iip_0044"]["unscanned_extra_note"] = bad_claim
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(summary, side_contract, dt_extra, proto_text)

    # B4b: Injected inside iip0044_tier1_metrics_cleanroom_summary_v0.8.0.json -> RuntimeError
    sum_extra = copy.deepcopy(summary)
    sum_extra["extra_audit_commentary"] = {"nested_note": bad_claim}
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(sum_extra, side_contract, dt_obj, proto_text)

    # B4c: Injected inside arbitrary extra key of iip0044 side contract -> RuntimeError
    sc_extra = copy.deepcopy(side_contract)
    sc_extra["additional_context_note"] = bad_claim
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(summary, sc_extra, dt_obj, proto_text)

    # B4d: Injected inside FOUNDRY-V1-3-CLEANROOM-BIOLOGICS-PROTOCOL.md -> RuntimeError
    with pytest.raises(RuntimeError):
        v39.verify_stage0_tier1_audit_parity(summary, side_contract, dt_obj, proto_text + "\n" + bad_claim + "\n")

    # IIP-0044 B5: Ordinary-English '< 3' batch contradiction in Gate 30-SHIELD-SPR Markdown -> aligned=False!
    sc37_txt = (ROOT / "data" / "protocols" / "iip0042_portfolio_and_trackb_side_contract_v0.8.0.json").read_text(encoding="utf-8")
    doc37_txt = (ROOT / "docs" / "GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8")
    assert v39.evaluate_iip0042_alignment(sc37_txt, doc37_txt)["aligned"] is True
    idx_sec23 = doc37_txt.index("### 2.3")
    doc37_pair_batches = (
        doc37_txt[:idx_sec23]
        + "- Note: a pair of linked passing expression batches is sufficient for Comp1 on-target assays.\n\n"
        + doc37_txt[idx_sec23:]
    )
    r_b5 = v39.evaluate_iip0042_alignment(sc37_txt, doc37_pair_batches)
    assert r_b5["aligned"] is False and "md_construct_bound_three_batch_clause_no_contradiction" in r_b5["gaps"]

    # IIP-0044 M1 & M2: Exact citation counts verified & public quick-start command present in protocol
    parity = v39.verify_stage0_tier1_audit_parity(summary, side_contract, dt_obj, proto_text)
    assert parity["active_pmids_verified_count"] == 18
    assert parity["typed_citation_roles_verified_count"] == 4
    assert parity["typed_pdb_references_verified_count"] == 6
    assert parity["typed_uniprot_references_verified_count"] == 3
    assert parity["recursive_citation_contradiction_surfaces_scanned"] == 4
    assert "--installed-check --check --repo-root ." in proto_text


def test_12_r08_final_closure_coaligned_shield_and_prose_regression() -> None:
    """Round-08 Co-Aligned Final Closure (Shared SHIELD B3/B4/B5 + IIP-0044 B4 prose reversals + AST parity):
    - Shared symbol parity: ALL shared SHIELD-SPR & Decimal JSON helpers are 100% source-identical across v37 and v39;
      ZERO ast.Assert nodes in either verifier script.
    - Shared SHIELD B3: Two-pass order-independent canonical key uniqueness BEFORE biological adjudication across
      all 5 evidence lists (duplicate [pass, 650-800 nM] and [650-800 nM, pass] both return HOLD_INVALID_OR_MISSING_INPUT;
      separate unambiguous valid failing row preserves fail-first FAIL).
    - Shared SHIELD B4: Fixed/pre-exclusion multiplicity denominator N_alpha_family = max(3, planned_t1d_donor_family_n or 0,
      submitted_donor_records_n) NEVER shrinks under outcome-dependent row exclusions (6-donor [8,0,0,0,0,0]/60 with 3 corrupt U95s
      -> N=6, L=4.860846% HOLD; 10-donor [8,0,...,0]/60 with 7 corrupt U95s -> N=10, L=4.453243% HOLD; planned=10 with 3 submitted
      [8,0,0]/60 -> N=10, L=4.453243% HOLD; genuine 9/60 at N=10 with 7 corrupt U95s -> FAIL).
    - Shared SHIELD B5: Mandatory typed T1D donor eligibility (t1d_diagnosis_confirmed=True, donor_clinical_cohort='T1D',
      non-empty unpadded t1d_prequalification_ref; rejects HEALTHY_CONTROL_* even with forged booleans; ineligible 15/60 donor
      excluded from bio FAIL without shrinking N_alpha_family).
    - IIP-0044 B4: Closes ALL THREE exact prose-reversal counterexamples across all 4 authored surfaces & GATE-30 Markdown,
      while honestly scoping automated prose checks as bounded deterministic regression guards complementing typed JSON fields.
    """
    import ast as _ast

    v39_path = ROOT / "scripts" / "verify_iip0044_foundry_v1_3_biologics.py"
    v37_path = ROOT / "scripts" / "verify_iip0042_master_multilayer_portfolio_crosswalk.py"
    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r08_mod")
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r08_mod")

    # 1. Zero ast.Assert nodes in BOTH verifier scripts & 100% character-for-character shared symbol identity
    def _extract_shared_sources(path: Path) -> dict[str, str]:
        src = path.read_text(encoding="utf-8")
        tree = _ast.parse(src)
        assert sum(1 for n in _ast.walk(tree) if isinstance(n, _ast.Assert)) == 0
        out: dict[str, str] = {}
        for node in tree.body:
            name = None
            if isinstance(node, _ast.FunctionDef):
                name = node.name
            elif isinstance(node, _ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], _ast.Name):
                name = node.targets[0].id
            elif isinstance(node, _ast.AnnAssign) and isinstance(node.target, _ast.Name):
                name = node.target.id
            if name and (
                name.startswith(("_shield", "_SHIELD", "_clopper"))
                or name in {
                    "build_valid_shield_spr_observation",
                    "evaluate_gate30_shield_spr",
                    "run_gate30_shield_spr_decision_table_self_tests",
                    "_EXACT_DECIMAL_PRESERVED_JSON_KEYS",
                    "_parse_strict_finite_float",
                    "_parse_strict_finite_int",
                    "_coerce_non_dict_decimals_to_float",
                }
            ):
                seg = _ast.get_source_segment(src, node)
                assert seg is not None
                out[name] = seg
        return out

    s39 = _extract_shared_sources(v39_path)
    s37 = _extract_shared_sources(v37_path)
    assert set(s39) == set(s37) and len(s39) == 77
    for sym_name in sorted(s39):
        assert s39[sym_name] == s37[sym_name], f"Shared symbol drift between v39 and v37: {sym_name}"

    # 2. Shared SHIELD B3, B4, B5 counterexamples on BOTH v39 and v37
    base = v39.build_valid_shield_spr_observation()
    for mod in (v39, v37):
        ev = mod.evaluate_gate30_shield_spr

        # B3: Duplicate canonical HLA-DQ2.5 + HIP11 in BOTH orders -> BOTH HOLD_INVALID_OR_MISSING_INPUT!
        adv_dq25 = copy.deepcopy(base["on_target_analytes"][0])
        adv_dq25["ic50_l95_nm"] = 650.0
        adv_dq25["ic50_u95_nm"] = 800.0
        c_pf = copy.deepcopy(base)
        c_pf["on_target_analytes"].append(copy.deepcopy(adv_dq25))
        c_fp = copy.deepcopy(base)
        c_fp["on_target_analytes"].insert(0, copy.deepcopy(adv_dq25))
        assert ev(c_pf)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert ev(c_fp)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        # Separate unambiguous valid failing analyte STILL triggers fail-first FAIL!
        c_fp_plus_valid = copy.deepcopy(c_fp)
        for a in c_fp_plus_valid["on_target_analytes"]:
            if a["analyte_id"] == "HLA-DQ2.2 + HIP11":
                a["ic50_l95_nm"] = 650.0
                a["ic50_u95_nm"] = 800.0
        assert ev(c_fp_plus_valid)["verdict"] == "FAIL"

        # B4a: 6 donors [8,0,0,0,0,0]/60 complete vs 3 corrupted U95s -> N_alpha_family stays 6 (L=4.860846% <= 5%, HOLD!)
        c6 = mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(8, 0, 0, 0, 0, 0))
        r6_full = ev(c6)
        assert r6_full["verdict"] == "HOLD_CYTOTOXICITY_U95_EXCEEDS_5PCT"
        assert r6_full["derived_summary"]["bonferroni_family_denominator_n"] == 6
        c6_corrupt = copy.deepcopy(c6)
        for d in c6_corrupt["tcell_blockade_and_apc_cytotoxicity_donors"][3:]:
            d["apc_cytotoxicity_u95_pct"] = 99.0
        r6_corrupt = ev(c6_corrupt)
        assert r6_corrupt["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r6_corrupt["derived_summary"]["bonferroni_family_denominator_n"] == 6
        assert r6_corrupt["derived_summary"]["submitted_donor_records_n"] == 6
        assert r6_corrupt["derived_summary"]["valid_donor_records_n"] == 3
        assert abs(r6_corrupt["derived_summary"]["simultaneous_worst_donor_bonferroni_lower_pct"] - 4.860846) <= 1e-4

        # B4b: 10 donors [8,0,...,0]/60 with 7 corrupted U95s -> N_alpha_family stays 10 (L=4.453243% <= 5%, HOLD!)
        c10 = mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(8, 0, 0, 0, 0, 0, 0, 0, 0, 0))
        for d in c10["tcell_blockade_and_apc_cytotoxicity_donors"][3:]:
            d["apc_cytotoxicity_u95_pct"] = 99.0
        r10_corrupt = ev(c10)
        assert r10_corrupt["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r10_corrupt["derived_summary"]["bonferroni_family_denominator_n"] == 10
        assert abs(r10_corrupt["derived_summary"]["simultaneous_worst_donor_bonferroni_lower_pct"] - 4.453243) <= 1e-4

        # B4c: Pre-declared planned_t1d_donor_family_n=10 with 3 submitted [8,0,0]/60 -> N_alpha_family=10, HOLD!
        r_plan10 = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(8, 0, 0), planned_t1d_donor_family_n=10))
        assert r_plan10["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_plan10["derived_summary"]["planned_t1d_donor_family_n"] == 10
        assert r_plan10["derived_summary"]["bonferroni_family_denominator_n"] == 10
        assert abs(r_plan10["derived_summary"]["simultaneous_worst_donor_bonferroni_lower_pct"] - 4.453243) <= 1e-4

        # B4d: Genuine 9/60 on valid eligible donor under N_alpha_family=10 with 7 corrupted U95s -> FAIL!
        c10_9 = mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(9, 0, 0, 0, 0, 0, 0, 0, 0, 0))
        for d in c10_9["tcell_blockade_and_apc_cytotoxicity_donors"][3:]:
            d["apc_cytotoxicity_u95_pct"] = 99.0
        r10_9 = ev(c10_9)
        assert r10_9["verdict"] == "FAIL"
        assert r10_9["derived_summary"]["bonferroni_family_denominator_n"] == 10

        # B5: Mandatory typed T1D donor eligibility (HEALTHY_CONTROL_1..3, forged booleans, ineligible 15/60 excluded from bio FAIL)
        c_hc = copy.deepcopy(base)
        for idx_h, d in enumerate(c_hc["tcell_blockade_and_apc_cytotoxicity_donors"], start=1):
            d["donor_id"] = f"HEALTHY_CONTROL_{idx_h}"
            d["t1d_diagnosis_confirmed"] = False
            d["donor_clinical_cohort"] = "HEALTHY_CONTROL"
        assert ev(c_hc)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        c_forged = copy.deepcopy(base)
        c_forged["tcell_blockade_and_apc_cytotoxicity_donors"][0]["donor_id"] = "HEALTHY_CONTROL_1"
        assert ev(c_forged)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        c_inelig15 = mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(15, 0, 0, 0))
        c_inelig15["tcell_blockade_and_apc_cytotoxicity_donors"][0]["t1d_diagnosis_confirmed"] = False
        c_inelig15["tcell_blockade_and_apc_cytotoxicity_donors"][0]["donor_clinical_cohort"] = "NON_T1D"
        r_inelig15 = ev(c_inelig15)
        assert r_inelig15["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_inelig15["derived_summary"]["bonferroni_family_denominator_n"] == 4

    # 3. Subprocess check under BOTH -B and -O -B (zero bare assert statements inside subprocess probe!)
    r08_probe = (
        "import copy, importlib.util, pathlib\n"
        "root = pathlib.Path(r'" + str(ROOT) + "')\n"
        "def load(rel, nm):\n"
        "    sp = importlib.util.spec_from_file_location(nm, root / rel)\n"
        "    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m\n"
        "v37 = load('scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py', 'v37')\n"
        "v39 = load('scripts/verify_iip0044_foundry_v1_3_biologics.py', 'v39')\n"
        "for mod in (v37, v39):\n"
        "    st = mod.run_gate30_shield_spr_decision_table_self_tests()\n"
        "    if not (st['all_passed'] is True and st['total_cases'] == 104):\n"
        "        raise RuntimeError(f'Unexpected SHIELD self-tests: {st}')\n"
        "    c6 = mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(8, 0, 0, 0, 0, 0))\n"
        "    for d in c6['tcell_blockade_and_apc_cytotoxicity_donors'][3:]:\n"
        "        d['apc_cytotoxicity_u95_pct'] = 99.0\n"
        "    r6 = mod.evaluate_gate30_shield_spr(c6)\n"
        "    if r6['verdict'] != 'HOLD_INVALID_OR_MISSING_INPUT' or r6['derived_summary']['bonferroni_family_denominator_n'] != 6:\n"
        "        raise RuntimeError(f'R08 B4 failed under optimize mode: {r6}')\n"
        "print('R08_SUBPROC_OK')\n"
    )
    assert sum(1 for _node in _ast.walk(_ast.parse(r08_probe)) if isinstance(_node, _ast.Assert)) == 0
    for flags in (["-B"], ["-O", "-B"]):
        proc = subprocess.run(
            [sys.executable, *flags, "-c", r08_probe],
            cwd=str(ROOT),
            env=_clean_env(),
            capture_output=True,
            text=True,
            check=True,
        )
        assert "R08_SUBPROC_OK" in proc.stdout

    # 4. IIP-0044 B4: ALL THREE exact Sol prose-reversal counterexamples across all 4 authored surfaces & GATE-30 Markdown!
    summary = json.loads((ROOT / "data" / "extracted" / "iip0044_tier1_metrics_cleanroom_summary_v0.8.0.json").read_text(encoding="utf-8"))
    side_contract = json.loads((ROOT / "data" / "protocols" / "iip0044_foundry_v1_3_biologics_side_contract_v0.8.0.json").read_text(encoding="utf-8"))
    dt_obj = json.loads((ROOT / "data" / "protocols" / "stage0_decision_tree_v1.json").read_text(encoding="utf-8"))
    proto_text = (ROOT / "docs" / "FOUNDRY-V1-3-CLEANROOM-BIOLOGICS-PROTOCOL.md").read_text(encoding="utf-8")

    probe_a = "The source is PMID:31556206. Its randomized type 1 diabetes trial clinically validated Islet-SHIELD."
    probe_b = "The 15-residue wild-type insulin B:9\u201323 peptide was crystallized in PDB 1JK8."
    probe_c = "For each component, the number of linked passing expression batches may be as low as two."

    for probe_txt in (probe_a, probe_b):
        dt_m = copy.deepcopy(dt_obj)
        dt_m["foundry_v1_3_cleanroom_biologics_registration_iip_0044"]["r08_prose_probe"] = probe_txt
        with pytest.raises(RuntimeError):
            v39.verify_stage0_tier1_audit_parity(summary, side_contract, dt_m, proto_text)

        sc_m = copy.deepcopy(side_contract)
        sc_m["r08_prose_probe"] = probe_txt
        with pytest.raises(RuntimeError):
            v39.verify_stage0_tier1_audit_parity(summary, sc_m, dt_obj, proto_text)

        sum_m = copy.deepcopy(summary)
        sum_m["r08_prose_probe"] = probe_txt
        with pytest.raises(RuntimeError):
            v39.verify_stage0_tier1_audit_parity(sum_m, side_contract, dt_obj, proto_text)

        with pytest.raises(RuntimeError):
            v39.verify_stage0_tier1_audit_parity(summary, side_contract, dt_obj, proto_text + "\n\n" + probe_txt + "\n")

    sc37_txt = (ROOT / "data" / "protocols" / "iip0042_portfolio_and_trackb_side_contract_v0.8.0.json").read_text(encoding="utf-8")
    doc37_txt = (ROOT / "docs" / "GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8")
    assert v39.evaluate_iip0042_alignment(sc37_txt, doc37_txt)["aligned"] is True
    idx_sec23 = doc37_txt.index("### 2.3")
    doc37_c = doc37_txt[:idx_sec23] + "- " + probe_c + "\n\n" + doc37_txt[idx_sec23:]
    r_c = v39.evaluate_iip0042_alignment(sc37_txt, doc37_c)
    assert r_c["aligned"] is False and "md_construct_bound_three_batch_clause_no_contradiction" in r_c["gaps"]
    with pytest.raises(RuntimeError):
        v37.verify_gate30_protocol_markdown_alignment(doc37_c)

    doc37_b = doc37_txt[:idx_sec23] + "- " + probe_b + "\n\n" + doc37_txt[idx_sec23:]
    r_b_md = v39.evaluate_iip0042_alignment(sc37_txt, doc37_b)
    assert r_b_md["aligned"] is False and "md_register_1jk8_wt15_6dfx_separated" in r_b_md["gaps"]
    with pytest.raises(RuntimeError):
        v37.verify_gate30_protocol_markdown_alignment(doc37_b)

    # Narrowed semantic-check scope honestly documented
    assert "bounded deterministic prose regression" in proto_text.lower()
    assert "bounded deterministic prose regression" in side_contract["cleanroom_source_bundle_provenance"]["verification_scope_note"].lower()


def test_13_r09_final_closure_mandatory_roster_clopper_pearson_suppression_and_gy018_justification() -> None:
    """Round-09 Co-Aligned Final Closure (Shared SHIELD Blocker 2, Blocker 3, Minor Note 1 & AST parity):
    - Blocker 2: Mandatory cryptographically SHA-256-pinned outcome-blind preregistered_donor_family_roster
      reconciled 100% against submitted donors + optional documented pre-assay excluded_donor_records;
      unpinned, tampered, incomplete, or unrostered submissions fail closed to non-authorizing
      HOLD_INVALID_OR_MISSING_INPUT for donor adjudication (NEVER overall PASS or donor-based FAIL,
      while independent valid non-donor SPR/physicochemical failures remain fail-first FAIL).
    - Blocker 3: Exact distribution-free finite-sample calibrated Clopper-Pearson responder-proportion
      suppression test over fixed N_roster (estimand P(suppression_pct >= 70.0%), min confirmatory N_roster=9,
      hard anti-enhancement guard min >= 0.0%, biological FAIL L95_CP(k_lt_40, N_roster) > 60.0%;
      Student-t strictly non-authorizing diagnostic closing the 3-donor [80, 80, 80] zero-variance false-PASS flaw).
    - Minor Note 1: Mandatory structured gy018_independence_justification per donor.
    """
    import ast as _ast

    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r09_mod")
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r09_mod")

    for mod in (v39, v37):
        ev = mod.evaluate_gate30_shield_spr

        # --- Blocker 2: Mandatory hash-pinned outcome-blind pre-registered donor roster ---
        # 2a. Missing roster on [8, 0, 0]/60 and [9, 0, 0]/60 -> HOLD_INVALID_OR_MISSING_INPUT (NEVER FAIL!)
        r_no_800 = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(8, 0, 0), include_preregistered_roster=False))
        r_no_900 = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(9, 0, 0), include_preregistered_roster=False))
        assert r_no_800["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_no_800["derived_summary"]["authorization_grade_fwer_bound_valid"] is False
        assert r_no_800["derived_summary"]["bonferroni_family_denominator_n"] is None
        assert r_no_900["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_no_900["derived_summary"]["authorization_grade_fwer_bound_valid"] is False

        # 2b. Tampered roster_sha256 -> HOLD_INVALID_OR_MISSING_INPUT
        c_tamp = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        sha0 = c_tamp["preregistered_donor_family_roster"]["roster_sha256"]
        c_tamp["preregistered_donor_family_roster"]["roster_sha256"] = ("a" if sha0[0] != "a" else "b") + sha0[1:]
        r_tamp = ev(c_tamp)
        assert r_tamp["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_tamp["derived_summary"]["authorization_grade_fwer_bound_valid"] is False

        # 2c. 10-donor roster with only 3 submitted [8, 0, 0]/60 (7 omitted) -> HOLD_INVALID (N=10, 4.453243%, NOT FAIL!)
        r_10_3 = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(8, 0, 0), planned_t1d_donor_family_n=10))
        assert r_10_3["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_10_3["derived_summary"]["bonferroni_family_denominator_n"] == 10
        assert abs(r_10_3["derived_summary"]["simultaneous_worst_donor_bonferroni_lower_pct"] - 4.453243) <= 1e-4
        assert r_10_3["derived_summary"]["authorization_grade_fwer_bound_valid"] is False
        assert len(r_10_3["derived_summary"]["missing_roster_donor_ids"]) == 7

        # 2d. Full 10-donor roster [8, 0, ..., 0]/60 -> HOLD_CYTOTOXICITY_U95_EXCEEDS_5PCT (N=10, 4.453243%)
        r_10_full = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(8, 0, 0, 0, 0, 0, 0, 0, 0, 0)))
        assert r_10_full["verdict"] == "HOLD_CYTOTOXICITY_U95_EXCEEDS_5PCT"
        assert r_10_full["derived_summary"]["bonferroni_family_denominator_n"] == 10
        assert r_10_full["derived_summary"]["authorization_grade_fwer_bound_valid"] is True
        assert abs(r_10_full["derived_summary"]["simultaneous_worst_donor_bonferroni_lower_pct"] - 4.453243) <= 1e-4
        assert "external outcome-blind custody" in r_10_full["derived_summary"]["fwer_external_custody_condition"].lower()

        # 2e. Unrostered extra donor ID -> HOLD_INVALID_OR_MISSING_INPUT
        c_extra = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        d_extra = copy.deepcopy(c_extra["tcell_blockade_and_apc_cytotoxicity_donors"][0])
        d_extra["donor_id"] = "T1D_DONOR_99"
        d_extra["apc_cytotoxicity_k_obs"] = 15
        c_extra["tcell_blockade_and_apc_cytotoxicity_donors"].append(d_extra)
        r_extra = ev(c_extra)
        assert r_extra["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_extra["derived_summary"]["authorization_grade_fwer_bound_valid"] is False
        assert r_extra["derived_summary"]["unrostered_submitted_donor_ids"] == ["T1D_DONOR_99"]

        # 2f. Reconciled 10-donor roster with [9, 0, 0]/60 + 7 documented pre-assay exclusions -> FAIL (N=10, 5.447415%)
        excl7 = [
            {
                "donor_id": f"T1D_DONOR_{i:02d}",
                "pre_assay_exclusion_reason": "Pre-assay leukopak viability QC failure prior to unblinding",
                "outcome_blind_exclusion_attested": True,
            }
            for i in range(4, 11)
        ]
        r_excl7 = ev(
            mod.build_valid_shield_spr_observation(
                n_eff_per_donor=60,
                donor_k_obs=(9, 0, 0),
                planned_t1d_donor_family_n=10,
                excluded_donor_records=excl7,
            )
        )
        assert r_excl7["verdict"] == "FAIL"
        assert r_excl7["derived_summary"]["bonferroni_family_denominator_n"] == 10
        assert abs(r_excl7["derived_summary"]["simultaneous_worst_donor_bonferroni_lower_pct"] - 5.447415) <= 1e-4

        # --- Blocker 3: Exact Clopper-Pearson donor responder-proportion suppression inference ---
        # 3a. Sol's exact N=3 [80, 80, 80] zero-variance heterogeneity counterexample -> HOLD (NEVER PASS!)
        r_3_80 = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(0, 0, 0), donor_suppressions=(80.0, 80.0, 80.0)))
        assert r_3_80["verdict"] == "HOLD"
        assert r_3_80["derived_summary"]["suppression_student_t_authorizing"] is False
        assert abs(r_3_80["derived_summary"]["suppression_responder_l95_clopper_pearson_pct"] - 36.840315) <= 1e-4

        # 3b. N=8 all 80% -> HOLD (68.7656%); N=9 all 80% -> PASS (71.6871%); N=9 with 8/9 at 80% + 1/9 at 40% -> HOLD (57.0864%)
        r_8_80 = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(0,) * 8, donor_suppressions=(80.0,) * 8))
        r_9_80 = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(0,) * 9, donor_suppressions=(80.0,) * 9))
        r_9_81 = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(0,) * 9, donor_suppressions=(80.0,) * 8 + (40.0,)))
        assert r_8_80["verdict"] == "HOLD"
        assert r_9_80["verdict"] == "PASS"
        assert abs(r_9_80["derived_summary"]["suppression_responder_l95_clopper_pearson_pct"] - 71.687116) <= 1e-4
        assert r_9_81["verdict"] == "HOLD"
        assert abs(r_9_81["derived_summary"]["suppression_responder_l95_clopper_pearson_pct"] - 57.086445) <= 1e-4

        # 3c. Anti-enhancement safety guard (min >= 0.0%): 9/10 at 80% + 1/10 at -5% -> HOLD; 19/20 at 80% + 1/20 at -5% -> HOLD
        r_enh10 = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(0,) * 10, donor_suppressions=(80.0,) * 9 + (-5.0,)))
        r_enh20 = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(0,) * 20, donor_suppressions=(80.0,) * 19 + (-5.0,)))
        assert r_enh10["verdict"] == "HOLD" and r_enh10["derived_summary"]["suppression_anti_enhancement_min_ge_0_passed"] is False
        assert r_enh20["verdict"] == "HOLD" and r_enh20["derived_summary"]["suppression_anti_enhancement_min_ge_0_passed"] is False
        assert r_enh20["derived_summary"]["suppression_responder_l95_clopper_pearson_pct"] >= 70.0

        # 3d. Zero-variance [30, 30, 30] at N=3 -> HOLD (not false FAIL!)
        r_3_30 = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(0, 0, 0), donor_suppressions=(30.0, 30.0, 30.0)))
        assert r_3_30["verdict"] == "HOLD"

        # --- Minor Note 1: Mandatory structured gy018_independence_justification ---
        c_no_j = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        c_no_j["tcell_blockade_and_apc_cytotoxicity_donors"][0].pop("gy018_independence_justification", None)
        assert ev(c_no_j)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        c_mis_j = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        c_mis_j["tcell_blockade_and_apc_cytotoxicity_donors"][0]["gy018_independence_justification"]["predeclared_per_donor_unit_count_n"] = 120
        assert ev(c_mis_j)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    # Subprocess execution under BOTH -B and -O -B (zero bare assert statements!)
    r09_probe = (
        "import importlib.util, pathlib\n"
        "root = pathlib.Path(r'" + str(ROOT) + "')\n"
        "def load(rel, nm):\n"
        "    sp = importlib.util.spec_from_file_location(nm, root / rel)\n"
        "    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m\n"
        "v37 = load('scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py', 'v37')\n"
        "v39 = load('scripts/verify_iip0044_foundry_v1_3_biologics.py', 'v39')\n"
        "for mod in (v37, v39):\n"
        "    r_no = mod.evaluate_gate30_shield_spr(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(8, 0, 0), include_preregistered_roster=False))\n"
        "    if r_no['verdict'] != 'HOLD_INVALID_OR_MISSING_INPUT':\n"
        "        raise RuntimeError(f'Unrostered [8,0,0] must HOLD_INVALID: {r_no}')\n"
        "    r_z3 = mod.evaluate_gate30_shield_spr(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(0, 0, 0), donor_suppressions=(80.0, 80.0, 80.0)))\n"
        "    if r_z3['verdict'] != 'HOLD':\n"
        "        raise RuntimeError(f'Zero-variance N=3 [80,80,80] must HOLD: {r_z3}')\n"
        "    r_p9 = mod.evaluate_gate30_shield_spr(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(0,)*9, donor_suppressions=(80.0,)*9))\n"
        "    if r_p9['verdict'] != 'PASS':\n"
        "        raise RuntimeError(f'Confirmatory N=9 9/9 must PASS: {r_p9}')\n"
        "print('R09_SUBPROC_OK')\n"
    )
    assert sum(1 for _node in _ast.walk(_ast.parse(r09_probe)) if isinstance(_node, _ast.Assert)) == 0
    for flags in (["-B"], ["-O", "-B"]):
        proc = subprocess.run(
            [sys.executable, *flags, "-c", r09_probe],
            cwd=str(ROOT),
            env=_clean_env(),
            capture_output=True,
            text=True,
            check=True,
        )
        assert "R09_SUBPROC_OK" in proc.stdout


def test_14_r10_coaligned_final_closure(tmp_path: Path) -> None:
    """Round-10 Co-Aligned Final Closure across ALL 7 blocking defects + minor notes in BOTH v37 & v39:
    1. XREACT linked-endpoint conflict quarantine (0037-B3): contradicted primary C3d=20% vs passing linked
       intact-IgG copy quarantined BEFORE BOTH point-level AND AUC adjudication -> HOLD_INVALID_OR_INCOMPLETE_ASSAY
       (NEVER biological FAIL!), while consistent 20% both sides and separate consistent lot still FAIL.
    2. Public-bundle marker enforcement (0037-B4): manifest.json declaring public_export_file_inventory
       WITHOUT a valid regular single-hardlink .openislet_public_bundle marker fails closed with
       invalid-public-marker (never falls back to research-checkout mode!).
    3. Raw-set roster integrity BEFORE deduplication (0039-B1): duplicating unrostered T1D_DONOR_99
       alongside 18/60 cytotoxicity stays in unrostered_submitted_donor_ids, keeps
       authorization_grade_fwer_bound_valid=False, and returns HOLD_INVALID_OR_MISSING_INPUT.
    4. 100%-measured full-roster cytotoxicity PASS (0037-B2): 13 valid 0/60 + 1 pre-assay exclusion
       withholds PASS -> HOLD (cytotoxicity_full_roster_u95_pct is None), while 9/60 + 1 exclusion at N=14 -> FAIL.
    5. Between-donor batch/run cluster-conservative suppression inference (0037-B1 & 0039-B2) +
       within-donor typed contradiction-guarded GY-018 justification (0039-B3).
    6. Unified fail-first precedence & explicit failure_domain (0039-B4): missing roster + valid SPR FAIL ->
       FAIL with failure_domain='INDEPENDENT_NON_DONOR_SPR'; missing roster + donor 18/60 -> HOLD_INVALID.
    7. Suppression assay acceptance range [-1000.0, 100.0]% & overflow-immune Student-t diagnostic (0039-B5):
       suppression_pct = -1e200 returns HOLD_INVALID_OR_MISSING_INPUT without OverflowError.
    Minor notes: external_preregistration_custody_required=True + local_json_replay_scope_note (0039-M1),
    WT15 peptide_sequence + peptide_reagent_lot_id linkage (0039-M2), and TN-10 stage 3 endpoint wording (0037-M2).
    """
    import ast as _ast

    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r10_mod")
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r10_mod")

    # 1. XREACT self-tests = 65/65 + direct R10 B1 probe (linked intact-IgG conflict quarantined from point & AUC!)
    xr_st = v37.run_gate30_atg_xreact_decision_table_self_tests()
    assert xr_st["all_passed"] is True and xr_st["total_cases"] == 74

    xr_conf = {
        "lots": [v37.build_valid_xreact_lot("LOT_A"), v37.build_valid_xreact_lot("LOT_B")],
        "controls": v37.build_valid_xreact_controls(),
    }
    for obs in xr_conf["lots"][0]["observations"]:
        if obs["stratum"] == "sc_islet_cd64t_null" and abs(float(obs["dose_ug_ml"]) - 15.0) <= 1e-9:
            obs["c3d_pct"] = 20.0
    r_xr_conf = v37.evaluate_gate30_atg_xreact(xr_conf)
    assert r_xr_conf["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert r_xr_conf["linked_endpoint_conflict_quarantine_enforced"] is True

    xr_consistent = copy.deepcopy(xr_conf)
    for obs in xr_consistent["lots"][0]["observations"]:
        if obs["stratum"] == "sc_islet_cd64t_null" and abs(float(obs["dose_ug_ml"]) - 15.0) <= 1e-9:
            obs["fab2_deconvolution"]["intact_igg_c3d_pct"] = 20.0
    assert v37.evaluate_gate30_atg_xreact(xr_consistent)["verdict"] == "FAIL"

    xr_sep_lot_fail = copy.deepcopy(xr_conf)
    for obs in xr_sep_lot_fail["lots"][1]["observations"]:
        if obs["stratum"] == "sc_islet_cd64t_null" and abs(float(obs["dose_ug_ml"]) - 15.0) <= 1e-9:
            obs["c3d_pct"] = 20.0
            obs["fab2_deconvolution"]["intact_igg_c3d_pct"] = 20.0
    assert v37.evaluate_gate30_atg_xreact(xr_sep_lot_fail)["verdict"] == "FAIL"

    # 2. Public-bundle marker enforcement (0037-B4): missing, symlinked, or corrupted .openislet_public_bundle -> RuntimeError
    pub_dir = tmp_path / "pub_missing_marker"
    pub_dir.mkdir()
    root_mf = json.loads((ROOT / "manifest.json").read_text(encoding="utf-8"))
    pub_mf = copy.deepcopy(root_mf)
    pub_mf["public_export_file_inventory"] = sorted(list(root_mf["artifacts"].keys())[:10])
    (pub_dir / "manifest.json").write_text(json.dumps(pub_mf, indent=2), encoding="utf-8")
    with pytest.raises(RuntimeError, match="invalid-public-marker"):
        v37.verify_gate30_tos_quarantine_full_inventory(pub_dir, require_manifest=True)

    # Corrupted bytes in .openislet_public_bundle -> invalid-public-marker
    (pub_dir / ".openislet_public_bundle").write_bytes(b"forged_marker\n")
    with pytest.raises(RuntimeError, match="invalid-public-marker"):
        v37.verify_gate30_tos_quarantine_full_inventory(pub_dir, require_manifest=True)

    # Symlinked .openislet_public_bundle -> invalid-public-marker
    (pub_dir / ".openislet_public_bundle").unlink()
    real_marker = tmp_path / "real_marker_target"
    real_marker.write_bytes(b"openislet_public_bundle_v0.8.0\n")
    (pub_dir / ".openislet_public_bundle").symlink_to(real_marker)
    with pytest.raises(RuntimeError, match="invalid-public-marker"):
        v37.verify_gate30_tos_quarantine_full_inventory(pub_dir, require_manifest=True)

    # 3-7 & Minor Notes on BOTH v39 AND v37 identically!
    for mod in (v39, v37):
        ev = mod.evaluate_gate30_shield_spr

        # 3 (0039-B1): Duplicated unrostered donor T1D_DONOR_99 alongside valid 18/60 -> HOLD_INVALID & fwer_valid=False
        c18 = mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(18,) + (0,) * 8)
        extra_d = copy.deepcopy(c18["tcell_blockade_and_apc_cytotoxicity_donors"][-1])
        extra_d["donor_id"] = "T1D_DONOR_99"
        extra_d["t1d_prequalification_ref"] = "PREQUAL_T1D_DONOR_99"
        c18_once = copy.deepcopy(c18)
        c18_once["tcell_blockade_and_apc_cytotoxicity_donors"].append(copy.deepcopy(extra_d))
        c18_twice = copy.deepcopy(c18_once)
        c18_twice["tcell_blockade_and_apc_cytotoxicity_donors"].append(copy.deepcopy(extra_d))
        for res_u in (ev(c18_once), ev(c18_twice)):
            assert res_u["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
            assert res_u["derived_summary"]["authorization_grade_fwer_bound_valid"] is False
            assert "T1D_DONOR_99" in res_u["derived_summary"]["unrostered_submitted_donor_ids"]

        # 4 (0037-B2): 14 rostered donors (13 measured 0/60 + 1 pre-assay exclusion) -> HOLD (NEVER PASS!)
        excl1 = [{
            "donor_id": "T1D_DONOR_14",
            "pre_assay_exclusion_reason": "Pre-assay leukopak viability QC failure prior to unblinding",
            "outcome_blind_exclusion_attested": True,
        }]
        r_13_of_14 = ev(
            mod.build_valid_shield_spr_observation(
                n_eff_per_donor=60,
                donor_k_obs=(0,) * 13,
                donor_suppressions=(84.0,) * 13,
                roster_donor_ids=[f"T1D_DONOR_{i:02d}" for i in range(1, 15)],
                excluded_donor_records=excl1,
            )
        )
        assert r_13_of_14["verdict"] == "HOLD"
        assert r_13_of_14["derived_summary"]["cytotoxicity_full_roster_measured_complete"] is False
        assert r_13_of_14["derived_summary"]["cytotoxicity_full_roster_u95_pct"] is None

        r_13_of_14_fail = ev(
            mod.build_valid_shield_spr_observation(
                n_eff_per_donor=60,
                donor_k_obs=(9,) + (0,) * 12,
                donor_suppressions=(84.0,) * 13,
                roster_donor_ids=[f"T1D_DONOR_{i:02d}" for i in range(1, 15)],
                excluded_donor_records=excl1,
            )
        )
        assert r_13_of_14_fail["verdict"] == "FAIL"
        assert r_13_of_14_fail["derived_summary"]["bonferroni_family_denominator_n"] == 14

        # 5A (0037-B1 & 0039-B2): Shared expression batches (3 clusters) & shared assay run (1 cluster) -> HOLD!
        r_3batch = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, shared_expression_batches_n=3))
        assert r_3batch["verdict"] == "HOLD"
        assert r_3batch["derived_summary"]["suppression_batch_clusters_n"] == 3
        assert abs(r_3batch["derived_summary"]["suppression_responder_l95_clopper_pearson_pct"] - 36.840315) <= 1e-4

        r_1run = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, shared_assay_runs_n=1))
        assert r_1run["verdict"] == "HOLD"
        assert r_1run["derived_summary"]["suppression_run_clusters_n"] == 1
        assert abs(r_1run["derived_summary"]["suppression_responder_l95_clopper_pearson_pct"] - 5.0) <= 1e-4

        c_no_des = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        c_no_des.pop("donor_sampling_and_independence_design")
        assert ev(c_no_des)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        # 5B (0039-B3): Contradictory GY-018 text & non-independent flags -> HOLD_INVALID_OR_MISSING_INPUT
        c_gy_bad = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        c_gy_bad["tcell_blockade_and_apc_cytotoxicity_donors"][0]["gy018_independence_justification"]["independent_experimental_unit"] = (
            "Single shared well with technical reads and no clustering controls"
        )
        assert ev(c_gy_bad)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        c_gy_flag = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        c_gy_flag["tcell_blockade_and_apc_cytotoxicity_donors"][0]["gy018_independence_justification"]["within_donor_units_physically_independent"] = False
        assert ev(c_gy_flag)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        # 6 (0039-B4): Unified precedence + failure_domain
        c_no_roster_spr = mod.build_valid_shield_spr_observation(n_eff_per_donor=60, include_preregistered_roster=False)
        c_no_roster_spr["on_target_analytes"][0]["ic50_l95_nm"] = 650.0
        c_no_roster_spr["on_target_analytes"][0]["ic50_u95_nm"] = 800.0
        r_nr_spr = ev(c_no_roster_spr)
        assert r_nr_spr["verdict"] == "FAIL"
        assert r_nr_spr["derived_summary"]["failure_domain"] == "INDEPENDENT_NON_DONOR_SPR"

        r_nr_cyto = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(18,) + (0,) * 8, include_preregistered_roster=False))
        assert r_nr_cyto["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_nr_cyto["derived_summary"]["failure_domain"] is None

        # 7 (0039-B5): -1e200 suppression -> HOLD_INVALID_OR_MISSING_INPUT without OverflowError!
        import math as _math
        c_huge_neg = mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_suppressions=(-1e200,) + (85.0,) * 8)
        r_huge_neg = ev(c_huge_neg)
        assert r_huge_neg["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        t_res = mod._shield_student_t_ci_pct([-1e200, 85.0, 85.0])
        assert len(t_res) >= 2 and all(isinstance(v, float) and _math.isfinite(v) for v in t_res)

        # Minor notes (0039-M1 & 0039-M2): External custody disclosure + WT15 peptide_sequence / peptide_reagent_lot_id
        r_pass = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60))
        assert r_pass["verdict"] == "PASS"
        assert r_pass["derived_summary"]["external_preregistration_custody_required"] is True
        assert "external" in r_pass["derived_summary"]["local_json_replay_scope_note"].lower()

        c_bad_wt_lot = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        for row in c_bad_wt_lot["on_target_analytes"]:
            if row["analyte_id"] == "HLA-DQ8 + native WT InsB:9-23":
                row["peptide_reagent_lot_id"] = "WT15_WRONG_LOT_99"
        assert ev(c_bad_wt_lot)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    # Minor note (0037-M2): TN-10 stage 3 endpoint wording
    sc37_txt = (ROOT / "data/protocols/iip0042_portfolio_and_trackb_side_contract_v0.8.0.json").read_text(encoding="utf-8").lower()
    doc37_txt = (ROOT / "docs/GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8").lower()
    assert "no diagnosed stage 3 t1d" in sc37_txt and "no diagnosed stage 3 t1d" in doc37_txt

    # Subprocess execution under BOTH -B and -O -B (zero bare assert statements!)
    r10_probe = (
        "import copy, importlib.util, pathlib\n"
        "root = pathlib.Path(r'" + str(ROOT) + "')\n"
        "def load(rel, nm):\n"
        "    sp = importlib.util.spec_from_file_location(nm, root / rel)\n"
        "    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m\n"
        "v37 = load('scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py', 'v37')\n"
        "v39 = load('scripts/verify_iip0044_foundry_v1_3_biologics.py', 'v39')\n"
        "xr = v37.run_gate30_atg_xreact_decision_table_self_tests()\n"
        "if not (xr['all_passed'] is True and xr['total_cases'] == 74):\n"
        "    raise RuntimeError(f'XREACT self-tests failed: {xr}')\n"
        "for mod in (v37, v39):\n"
        "    st = mod.run_gate30_shield_spr_decision_table_self_tests()\n"
        "    if not (st['all_passed'] is True and st['total_cases'] == 104):\n"
        "        raise RuntimeError(f'SHIELD self-tests failed: {st}')\n"
        "    r_3b = mod.evaluate_gate30_shield_spr(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, shared_expression_batches_n=3))\n"
        "    if r_3b['verdict'] != 'HOLD':\n"
        "        raise RuntimeError(f'3-batch clustering must HOLD: {r_3b}')\n"
        "    r_neg = mod.evaluate_gate30_shield_spr(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_suppressions=(-1e200,) + (85.0,)*8))\n"
        "    if r_neg['verdict'] != 'HOLD_INVALID_OR_MISSING_INPUT':\n"
        "        raise RuntimeError(f'-1e200 suppression must HOLD_INVALID: {r_neg}')\n"
        "print('R10_SUBPROC_OK')\n"
    )
    assert sum(1 for _node in _ast.walk(_ast.parse(r10_probe)) if isinstance(_node, _ast.Assert)) == 0
    for flags in (["-B"], ["-O", "-B"]):
        proc = subprocess.run(
            [sys.executable, *flags, "-c", r10_probe],
            cwd=str(ROOT),
            env=_clean_env(),
            capture_output=True,
            text=True,
            check=True,
        )
        assert "R10_SUBPROC_OK" in proc.stdout


def test_15_r11_coaligned_narrowing_closure() -> None:
    """Round-11 Co-Aligned Narrowing Closure (IIP-0044 B1/M1 + IIP-0042 B1/B2/B3/B4/M1):
    1. Shared SHIELD B1 narrowing: ONLY sampling_design_class == 'SIMPLE_RANDOM_OR_CONSECUTIVE_INDEPENDENT_T1D_COHORT'
       authorizes unweighted Clopper-Pearson suppression PASS/FAIL inference; 'STRATIFIED_INDEPENDENT_T1D_HLA_DQ_COHORT'
       sets suppression_inference_authorized_by_sampling_design=False and routes population suppression to HOLD
       (STRATIFIED_COHORT_REQUIRES_TARGET_WEIGHTED_SUPPRESSION_ESTIMATOR) for 8:1 9/9, 20:1 20/21, and 1:20 1/21 cohorts
       while preserving independent SPR FAIL, fixed-roster Bonferroni cytotoxicity FAIL, and anti-enhancement HOLD;
       legacy PROSPECTIVE_INDEPENDENT_T1D_DONOR_COHORT and quota designs fail closed to HOLD_INVALID_OR_MISSING_INPUT.
    2. XREACT B2: When global matched-IgG is invalid and fab_run != obs_run, linked Fab endpoints/AUC require valid
       traceable independent matched-IgG control specifically on fab_run (quarantining uncovered Fab to
       HOLD_INVALID_OR_INCOMPLETE_ASSAY while restoring FAIL once fab_run IgG is provided and preserving obs_run FAIL).
    3. XREACT B3: 0.0 ug/mL vehicle control validation runs strictly BEFORE point-level and 0-50 / 1-15 ug/mL AUC
       adjudication (4.9% positive-exposure C3d + 100% 0 ug/mL vehicle -> HOLD_INVALID_OR_INCOMPLETE_ASSAY, 0 FAIL
       reasons; restoring valid vehicle -> PASS; separate validated failing series -> FAIL).
    4. Residual wording & minor notes: TN-10 / PETITE-T1D stage-2 baseline enrollment and 'no diagnosed stage 3 T1D'
       endpoint wording enforced cleanly across IIP-0042 side contract & GATE-30 protocol; 'assay acceptance range'
       replaces legacy physical-domain terminology for [-1000%, 100%] suppression across contracts/protocols/verifiers;
       Track-A 'zero-drug' scope clarified in GATE-30 and IIP-0042 side contract; 77/77 shared AST parity and 0
       ast.Assert in both verifiers under -B and -O -B.
    """
    import ast as _ast

    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r11_mod")
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r11_mod")

    # 1. Shared SHIELD B1 counterexamples on BOTH v39 and v37 identically
    for mod in (v39, v37):
        ev = mod.evaluate_gate30_shield_spr
        # Baseline simple random / consecutive independent T1D cohort -> PASS
        r_sr = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60))
        assert r_sr["verdict"] == "PASS"
        assert r_sr["derived_summary"]["suppression_inference_authorized_by_sampling_design"] is True
        assert r_sr["derived_summary"]["suppression_assay_acceptance_range_pct"] == [-1000.0, 100.0]

        # 0037-B1: 8:1 stratified allocation, 9/9 responders across 9 disjoint batches/runs -> HOLD (NOT PASS!)
        r_8to1 = ev(
            mod.build_valid_shield_spr_observation(
                n_eff_per_donor=60,
                donor_suppressions=(80.0,) * 9,
                donor_k_obs=(0,) * 9,
                sampling_design_class="STRATIFIED_INDEPENDENT_T1D_HLA_DQ_COHORT",
            )
        )
        assert r_8to1["verdict"] == "HOLD"
        assert r_8to1["derived_summary"]["suppression_inference_authorized_by_sampling_design"] is False
        assert any("STRATIFIED_COHORT_REQUIRES_TARGET_WEIGHTED_SUPPRESSION_ESTIMATOR" in rs for rs in r_8to1["reasons"])

        # 0039-B1: 20:1 stratified allocation, 20/21 responders across 21 disjoint batches/runs -> HOLD (NOT PASS!)
        r_20to1 = ev(
            mod.build_valid_shield_spr_observation(
                n_eff_per_donor=60,
                donor_suppressions=(80.0,) * 20 + (0.0,),
                donor_k_obs=(0,) * 21,
                sampling_design_class="STRATIFIED_INDEPENDENT_T1D_HLA_DQ_COHORT",
            )
        )
        assert r_20to1["verdict"] == "HOLD"
        assert r_20to1["derived_summary"]["suppression_inference_authorized_by_sampling_design"] is False
        assert any("STRATIFIED_COHORT_REQUIRES_TARGET_WEIGHTED_SUPPRESSION_ESTIMATOR" in rs for rs in r_20to1["reasons"])

        # Symmetric 1:20 low-rate stratified cohort (1/21 responder, 20/21 non-responders, no SPR/cyto fail) -> HOLD (NOT FAIL!)
        r_1to20 = ev(
            mod.build_valid_shield_spr_observation(
                n_eff_per_donor=60,
                donor_suppressions=(80.0,) + (10.0,) * 20,
                donor_k_obs=(0,) * 21,
                sampling_design_class="STRATIFIED_INDEPENDENT_T1D_HLA_DQ_COHORT",
            )
        )
        assert r_1to20["verdict"] == "HOLD"
        assert r_1to20["derived_summary"]["suppression_inference_authorized_by_sampling_design"] is False
        assert not any(rs.startswith("[FAIL]") for rs in r_1to20["reasons"])

        # Safety preservation on stratified cohort: SPR FAIL and Bonferroni cytotoxicity FAIL MUST remain FAIL!
        c_strat_spr = mod.build_valid_shield_spr_observation(
            n_eff_per_donor=60,
            sampling_design_class="STRATIFIED_INDEPENDENT_T1D_HLA_DQ_COHORT",
        )
        c_strat_spr["on_target_analytes"][0]["ic50_l95_nm"] = 650.0
        c_strat_spr["on_target_analytes"][0]["ic50_u95_nm"] = 800.0
        r_strat_spr = ev(c_strat_spr)
        assert r_strat_spr["verdict"] == "FAIL"
        assert r_strat_spr["derived_summary"]["failure_domain"] == "INDEPENDENT_NON_DONOR_SPR"

        r_strat_cyto = ev(
            mod.build_valid_shield_spr_observation(
                n_eff_per_donor=60,
                donor_k_obs=(18,) + (0,) * 8,
                sampling_design_class="STRATIFIED_INDEPENDENT_T1D_HLA_DQ_COHORT",
            )
        )
        assert r_strat_cyto["verdict"] == "FAIL"
        assert r_strat_cyto["derived_summary"]["failure_domain"] == "ROSTERED_DONOR_COHORT"

        # Legacy PROSPECTIVE_INDEPENDENT_T1D_DONOR_COHORT & QUOTA designs rejected fail-closed -> HOLD_INVALID_OR_MISSING_INPUT
        for bad_des in ("PROSPECTIVE_INDEPENDENT_T1D_DONOR_COHORT", "QUOTA_ENRICHED_T1D_COHORT"):
            c_bad = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
            c_bad["donor_sampling_and_independence_design"]["sampling_design_class"] = bad_des
            assert ev(c_bad)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    # 2. XREACT B2: Cross-run linked Fab independent matched-IgG validation
    ctrl_bad_igg = v37.build_valid_xreact_controls()
    ctrl_bad_igg["normal_rabbit_igg_isotype_valid"] = False
    ctrl_bad_igg["fab2_vs_intact_igg_deconvolution"]["direct_fab_c3d_max_pct"] = 20.0
    lot_b_2run = v37.build_valid_xreact_lot("LOT-B")
    lot_b_2run["lot_positive_controls"] = [
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_PLATE_01", "cd3_pos_ctrl_pct": 94.0, "b6h12_pos_ctrl_pct": 95.0},
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_FAB_02", "cd3_pos_ctrl_pct": 94.0, "b6h12_pos_ctrl_pct": 95.0},
    ]
    lot_b_2run["independent_matched_igg_isotype_valid"] = True
    lot_b_2run["independent_matched_igg_isotype_lot_id"] = "IND-IGG-LOT-B"
    lot_b_2run["independent_matched_igg_controls"] = [
        v37.build_valid_xreact_independent_igg_control("LOT-B", "RUN_LOT-B_PLATE_01", "IND-IGG-LOT-B")
    ]
    for obs in lot_b_2run["observations"]:
        obs["fab2_deconvolution"]["plate_or_run_id"] = "RUN_LOT-B_FAB_02"
        if obs["stratum"] == "sc_islet_cd64t_null" and obs["dose_ug_ml"] > 0.0:
            obs["fab2_deconvolution"]["fab2_c3d_pct"] = 20.0
    r_b2_hold = v37.evaluate_gate30_atg_xreact(
        {"controls": ctrl_bad_igg, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_b_2run]}
    )
    assert r_b2_hold["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert not any(rs.startswith("[FAIL]") for rs in r_b2_hold["reasons"])
    assert any("CROSS_RUN_FAB_DECONVOLUTION_UNSUPPORTED_REQUIRES_SAME_RUN_PAIRED_CONTROL" in rs for rs in r_b2_hold["reasons"])
    # Under Round-13 pure subtraction (0037-B1), cross-run Fab stays withheld even with metadata control;
    # moving Fab onto the exact same run as parent observation (fab_run == obs_run) restores biological FAIL.
    lot_b_2run_meta = copy.deepcopy(lot_b_2run)
    lot_b_2run_meta["independent_matched_igg_controls"].append(
        v37.build_valid_xreact_independent_igg_control("LOT-B", "RUN_LOT-B_FAB_02", "IND-IGG-LOT-B")
    )
    r_b2_meta_hold = v37.evaluate_gate30_atg_xreact(
        {"controls": ctrl_bad_igg, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_b_2run_meta]}
    )
    assert r_b2_meta_hold["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert not any(rs.startswith("[FAIL]") for rs in r_b2_meta_hold["reasons"])
    lot_b_same_run = copy.deepcopy(lot_b_2run)
    for obs in lot_b_same_run["observations"]:
        obs["fab2_deconvolution"]["plate_or_run_id"] = "RUN_LOT-B_PLATE_01"
    assert v37.evaluate_gate30_atg_xreact(
        {"controls": ctrl_bad_igg, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_b_same_run]}
    )["verdict"] == "FAIL"

    # 3. XREACT B3: Pre-AUC 0.0 ug/mL vehicle control validation
    valid_ctrl = v37.build_valid_xreact_controls()
    lot_b_veh = v37.build_valid_xreact_lot("LOT-B")
    for obs in lot_b_veh["observations"]:
        if obs["stratum"] == "sc_islet_cd64t_null":
            val = 100.0 if obs["dose_ug_ml"] == 0.0 else 4.9
            obs["c3d_pct"] = val
            obs["fab2_deconvolution"]["intact_igg_c3d_pct"] = val
            obs["matched_rabbit_igg"]["c3d_pct"] = 0.4
    r_b3_hold = v37.evaluate_gate30_atg_xreact(
        {"controls": valid_ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_b_veh]}
    )
    assert r_b3_hold["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert not any(rs.startswith("[FAIL]") for rs in r_b3_hold["reasons"])
    lot_b_veh_fixed = copy.deepcopy(lot_b_veh)
    for obs in lot_b_veh_fixed["observations"]:
        if obs["stratum"] == "sc_islet_cd64t_null" and obs["dose_ug_ml"] == 0.0:
            obs["c3d_pct"] = 0.5
            obs["fab2_deconvolution"]["intact_igg_c3d_pct"] = 0.5
    assert v37.evaluate_gate30_atg_xreact(
        {"controls": valid_ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_b_veh_fixed]}
    )["verdict"] == "PASS"

    # 4. Wording & minor notes checks (0037-B4, 0039-M1, 0037-M1)
    sc37_txt = (ROOT / "data/protocols/iip0042_portfolio_and_trackb_side_contract_v0.8.0.json").read_text(encoding="utf-8")
    sc39_txt = (ROOT / "data/protocols/iip0044_foundry_v1_3_biologics_side_contract_v0.8.0.json").read_text(encoding="utf-8")
    doc37_txt = (ROOT / "docs/GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8")
    doc39_txt = (ROOT / "docs/FOUNDRY-V1-3-CLEANROOM-BIOLOGICS-PROTOCOL.md").read_text(encoding="utf-8")
    retired_tn10_phrase = "diabetes-" + "free"
    for txt in (sc37_txt, sc39_txt, doc37_txt, doc39_txt):
        assert retired_tn10_phrase not in txt.lower()
        assert "assay acceptance range" in txt.lower()
        assert "SIMPLE_RANDOM_OR_CONSECUTIVE_INDEPENDENT_T1D_COHORT" in txt
        assert "STRATIFIED_COHORT_REQUIRES_TARGET_WEIGHTED_SUPPRESSION_ESTIMATOR" in txt
    assert "zero chronic systemic recipient immunosuppression" in sc37_txt.lower()
    assert "zero chronic systemic recipient immunosuppression" in doc37_txt.lower()
    assert "track_a_zero_drug_scope_clarification" in json.loads(sc37_txt)["locked_owner_policy"]

    # 5. Subprocess verification under BOTH -B and -O -B (zero bare asserts!)
    r11_probe = (
        "import importlib.util, pathlib\n"
        "root = pathlib.Path(r'" + str(ROOT) + "')\n"
        "def load(rel, nm):\n"
        "    sp = importlib.util.spec_from_file_location(nm, root / rel)\n"
        "    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m\n"
        "v37 = load('scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py', 'v37')\n"
        "v39 = load('scripts/verify_iip0044_foundry_v1_3_biologics.py', 'v39')\n"
        "for mod in (v37, v39):\n"
        "    r = mod.evaluate_gate30_shield_spr(mod.build_valid_shield_spr_observation(\n"
        "        n_eff_per_donor=60, donor_suppressions=(80.0,)*20+(0.0,), donor_k_obs=(0,)*21,\n"
        "        sampling_design_class='STRATIFIED_INDEPENDENT_T1D_HLA_DQ_COHORT'))\n"
        "    if r['verdict'] != 'HOLD' or r['derived_summary']['suppression_inference_authorized_by_sampling_design'] is not False:\n"
        "        raise RuntimeError(f'Stratified 20:1 must HOLD: {r}')\n"
        "print('R11_SUBPROC_OK')\n"
    )
    assert sum(1 for _node in _ast.walk(_ast.parse(r11_probe)) if isinstance(_node, _ast.Assert)) == 0
    for flags in (["-B"], ["-O", "-B"]):
        proc = subprocess.run(
            [sys.executable, *flags, "-c", r11_probe],
            cwd=str(ROOT),
            env=_clean_env(),
            capture_output=True,
            text=True,
            check=True,
        )
        assert "R11_SUBPROC_OK" in proc.stdout


def test_16_r12_coaligned_final_closure() -> None:
    """Round-12 Co-Aligned Final Closure (0039-B1, 0037-B1, 0037-B2, 0037-B3, 0037-B4 + 0039-M1, 0039-M2, 0037-M2):
    1. Shared 0039-B1: Reconcile mandatory WT15/HIP11/6DFX register QC & reagent lot BEFORE WT15 biological
       adjudication and batch-linkage credit (Sol's 5-case matrix across both verifiers in -B and -O -B).
    2. Shared 0037-B2: Retain every submitted donor's validated expression_batch_ids and assay_run_id Union-Find
       links independently of unrelated per-donor optional APC CI failures (Sol's 14-donor 1-component bridge-donor
       counterexample stays 1 component and HOLD_INVALID, NEVER flipping to 14-cluster 70.33% suppression FAIL!).
    3. Shared 0037-B3: Narrow independent_experimental_unit, clustering_controls, and between_donor_independence_justification
       to strict 1:1 class-compatible canonical allowlists with closed schemas (kills free-text regex arms race;
       Sol's microscopy-fields string, arbitrary prose, cross-class mismatches, and extra keys all HOLD_INVALID).
    4. XREACT 0037-B1: 0.0 ug/mL vehicle validation enforces BOTH positive-control and matched-IgG control validity
       flags (for observation and linked Fab endpoints) strictly BEFORE point-level, 1-15 AUC, and 0-50 AUC
       biological adjudication (quarantines compromised HLA-E vehicle series with 0 [FAIL] reasons while preserving
       separate valid biological FAIL).
    5. XREACT 0037-B4: Enforce run-matched independent matched-IgG provenance UNCONDITIONALLY whenever
       fab_run != obs_run in BOTH global-IgG-valid and global-IgG-invalid states (uncovered -> HOLD_INVALID,
       covered -> PASS/FAIL as appropriate, valid obs_run FAIL preserved).
    6. Minor notes: 0039-M1 signed non-inverted Student-t suppression diagnostic on [-1000.0, 100.0]% (nine -5% ->
       L=-5.0%, mean=-5.0%, U=-5.0%); 0039-M2 explicit HLA-DQ T1D sampling frame & cluster dominance assumptions;
       0037-M2 Design A patient-facing scope clarifying ATG exclusion, zero chronic systemic immunosuppression,
       AP1903 fail-safe prodrug, and investigational SHIELD exposure; 77/77 shared AST parity and 0 ast.Assert.
    """
    import ast as _ast

    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r12_mod")
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r12_mod")

    assert v37.run_gate30_atg_xreact_decision_table_self_tests()["total_cases"] == 74
    st37 = v37.run_gate30_shield_spr_decision_table_self_tests()
    st39 = v39.run_gate30_shield_spr_decision_table_self_tests()
    assert st37 == st39 and st37["all_passed"] is True and st37["total_cases"] == 104

    # 1-3 & 0039-M1 across BOTH v39 and v37 identically
    for mod in (v39, v37):
        ev = mod.evaluate_gate30_shield_spr
        base = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        assert ev(base)["verdict"] == "PASS"

        # 0039-B1: Exact 5-case WT15 matrix
        c_wt_ok_fail = copy.deepcopy(base)
        c_wt_ok_fail["on_target_analytes"][3]["ic50_l95_nm"] = 650.0
        c_wt_ok_fail["on_target_analytes"][3]["ic50_u95_nm"] = 800.0
        assert ev(c_wt_ok_fail)["verdict"] == "FAIL"

        c_wt_mis_only = copy.deepcopy(base)
        c_wt_mis_only["on_target_analytes"][3]["peptide_reagent_lot_id"] = "REAGENT_WT15_MISMATCH_LOT99"
        r_mis_only = ev(c_wt_mis_only)
        assert r_mis_only["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert not any(rs.startswith("[FAIL]") for rs in r_mis_only["reasons"])

        c_wt_mis_fail = copy.deepcopy(c_wt_ok_fail)
        c_wt_mis_fail["on_target_analytes"][3]["peptide_reagent_lot_id"] = "REAGENT_WT15_MISMATCH_LOT99"
        r_mis_fail = ev(c_wt_mis_fail)
        assert r_mis_fail["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert not any(rs.startswith("[FAIL]") for rs in r_mis_fail["reasons"])
        assert r_mis_fail["analytes_verified_count"] == 3

        c_wt_mis_c1_fail = copy.deepcopy(c_wt_mis_only)
        c_wt_mis_c1_fail["on_target_analytes"][0]["ic50_l95_nm"] = 650.0
        c_wt_mis_c1_fail["on_target_analytes"][0]["ic50_u95_nm"] = 800.0
        r_mis_c1 = ev(c_wt_mis_c1_fail)
        assert r_mis_c1["verdict"] == "FAIL"
        assert r_mis_c1["derived_summary"]["failure_domain"] == "INDEPENDENT_NON_DONOR_SPR"

        # 0037-B2: Sol's 14-donor 1-component bridge-donor counterexample (with valid per-mixture bindings!)
        c_b14 = mod.build_valid_shield_spr_observation(
            n_eff_per_donor=60,
            donor_k_obs=(0,) * 14,
            donor_suppressions=(20.0,) * 14,
        )
        for idx_b14, d_b14 in enumerate(c_b14["tcell_blockade_and_apc_cytotoxicity_donors"]):
            b_idx = (idx_b14 // 2) + 1
            r_idx = ((idx_b14 + 1) // 2) + 1
            d_b14["cocktail_mixture_id"] = f"MIX_SHIELD_{b_idx:02d}"
            d_b14["expression_batch_ids"] = [f"BATCH_ECOLI_{b_idx:02d}"]
            d_b14["assay_run_id"] = f"SHIELD_ASSAY_RUN_{r_idx:02d}"
        r_b14_clean = ev(c_b14)
        assert r_b14_clean["verdict"] == "HOLD"
        assert r_b14_clean["derived_summary"]["suppression_independent_joint_clusters_n"] == 1

        c_b14_ci = copy.deepcopy(c_b14)
        for b_pos in (1, 3, 5, 7, 9, 11):
            c_b14_ci["tcell_blockade_and_apc_cytotoxicity_donors"][b_pos]["apc_cytotoxicity_l95_pct"] = 2.0
        r_b14_ci = ev(c_b14_ci)
        assert r_b14_ci["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_b14_ci["derived_summary"]["suppression_independent_joint_clusters_n"] == 1
        assert not any(rs.startswith("[FAIL]") for rs in r_b14_ci["reasons"])

        # 0037-B3: Sol's microscopy-fields string + arbitrary prose rejected via strict canonical allowlist
        for bad_unit in (
            "four microscopy fields within each replicate well",
            "arbitrary custom description of experimental wells",
            "INDEPENDENT_DROPLET_PARTITION",
        ):
            c_gy = copy.deepcopy(base)
            c_gy["tcell_blockade_and_apc_cytotoxicity_donors"][0]["gy018_independence_justification"][
                "independent_experimental_unit"
            ] = bad_unit
            assert ev(c_gy)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        # 0039-M1: Nine -5.0% observations -> non-inverted signed diagnostic [-5.0, -5.0]
        r_m1 = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_suppressions=(-5.0,) * 9))
        assert r_m1["derived_summary"]["suppression_mean_pct"] == -5.0
        assert r_m1["derived_summary"]["suppression_l95_t_diagnostic_only_pct"] == -5.0
        assert r_m1["derived_summary"]["suppression_u95_t_diagnostic_only_pct"] == -5.0

    # 4. XREACT 0037-B1: Vehicle 0.0 ug/mL positive-control & matched-IgG failure quarantine
    valid_ctrl = v37.build_valid_xreact_controls()
    lot_vpos = v37.build_valid_xreact_lot("LOT-B")
    lot_vpos["lot_positive_controls"] = [
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_PLATE_01", "cd3_pos_ctrl_pct": 94.0, "b6h12_pos_ctrl_pct": 95.0},
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_VEH_BAD", "cd3_pos_ctrl_pct": 50.0, "b6h12_pos_ctrl_pct": 95.0},
    ]
    for obs in lot_vpos["observations"]:
        if obs["stratum"] == "sc_islet_cd64t_null":
            if obs["dose_ug_ml"] == 0.0:
                obs["plate_or_run_id"] = "RUN_LOT-B_VEH_BAD"
                obs["fab2_deconvolution"]["plate_or_run_id"] = "RUN_LOT-B_VEH_BAD"
            elif obs["dose_ug_ml"] in (1.0, 5.0, 15.0):
                obs["hla_e_binding_retention_pct"] = 50.0
    r_vpos = v37.evaluate_gate30_atg_xreact({"controls": valid_ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_vpos]})
    assert r_vpos["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert not any(rs.startswith("[FAIL]") for rs in r_vpos["reasons"])
    assert r_vpos["per_lot_verdicts"]["LOT-B"]["vehicle_series_quarantined"] > 0

    # 5. XREACT 0037-B4 / R13 0037-B1: Cross-run Fab (fab_run != obs_run) unconditionally withheld -> HOLD_INVALID;
    # same-run Fab (fab_run == obs_run) -> PASS
    lot_xrun = v37.build_valid_xreact_lot("LOT-B")
    lot_xrun["lot_positive_controls"] = [
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_PLATE_01", "cd3_pos_ctrl_pct": 94.0, "b6h12_pos_ctrl_pct": 95.0},
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_FAB_02", "cd3_pos_ctrl_pct": 94.0, "b6h12_pos_ctrl_pct": 95.0},
    ]
    for obs in lot_xrun["observations"]:
        obs["fab2_deconvolution"]["plate_or_run_id"] = "RUN_LOT-B_FAB_02"
    r_xrun_hold = v37.evaluate_gate30_atg_xreact({"controls": valid_ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_xrun]})
    assert r_xrun_hold["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert any("CROSS_RUN_FAB_DECONVOLUTION_UNSUPPORTED_REQUIRES_SAME_RUN_PAIRED_CONTROL" in rs for rs in r_xrun_hold["reasons"])
    lot_xrun_meta = copy.deepcopy(lot_xrun)
    lot_xrun_meta["independent_matched_igg_controls"] = [
        v37.build_valid_xreact_independent_igg_control("LOT-B", "RUN_LOT-B_FAB_02", "IND-IGG-FAB-02")
    ]
    for obs in lot_xrun_meta["observations"]:
        obs["fab2_deconvolution"]["independent_matched_igg_isotype_valid"] = True
        obs["fab2_deconvolution"]["independent_matched_igg_isotype_lot_id"] = "IND-IGG-FAB-02"
    r_xrun_meta_hold = v37.evaluate_gate30_atg_xreact({"controls": valid_ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_xrun_meta]})
    assert r_xrun_meta_hold["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    lot_same_run_ok = copy.deepcopy(lot_xrun)
    for obs in lot_same_run_ok["observations"]:
        obs["fab2_deconvolution"]["plate_or_run_id"] = "RUN_LOT-B_PLATE_01"
    r_xrun_pass = v37.evaluate_gate30_atg_xreact({"controls": valid_ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_same_run_ok]})
    assert r_xrun_pass["verdict"] == "PASS"

    # 6. Minor notes wording checks (0039-M2 & 0037-M2)
    sc37_txt = (ROOT / "data/protocols/iip0042_portfolio_and_trackb_side_contract_v0.8.0.json").read_text(encoding="utf-8")
    sc39_txt = (ROOT / "data/protocols/iip0044_foundry_v1_3_biologics_side_contract_v0.8.0.json").read_text(encoding="utf-8")
    doc37_txt = (ROOT / "docs/GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8")
    doc39_txt = (ROOT / "docs/FOUNDRY-V1-3-CLEANROOM-BIOLOGICS-PROTOCOL.md").read_text(encoding="utf-8")
    for txt in (sc37_txt, sc39_txt, doc37_txt, doc39_txt):
        assert "informative cluster sizes" in txt.lower()
    for txt in (sc37_txt, doc37_txt):
        assert "ap1903" in txt.lower()
        assert "excludes atg/lymphodepleting induction" in txt.lower()

    # 7. Subprocess check under BOTH -B and -O -B (zero bare asserts!)
    r12_probe = (
        "import copy, importlib.util, pathlib\n"
        "root = pathlib.Path(r'" + str(ROOT) + "')\n"
        "def load(rel, nm):\n"
        "    sp = importlib.util.spec_from_file_location(nm, root / rel)\n"
        "    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m\n"
        "v37 = load('scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py', 'v37')\n"
        "v39 = load('scripts/verify_iip0044_foundry_v1_3_biologics.py', 'v39')\n"
        "for mod in (v37, v39):\n"
        "    b = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)\n"
        "    b['on_target_analytes'][3]['ic50_l95_nm'] = 650.0\n"
        "    b['on_target_analytes'][3]['ic50_u95_nm'] = 800.0\n"
        "    b['on_target_analytes'][3]['peptide_reagent_lot_id'] = 'REAGENT_WT15_WRONG99'\n"
        "    r = mod.evaluate_gate30_shield_spr(b)\n"
        "    if r['verdict'] != 'HOLD_INVALID_OR_MISSING_INPUT' or any(x.startswith('[FAIL]') for x in r['reasons']):\n"
        "        raise RuntimeError(f'0039-B1 failed: {r}')\n"
        "print('R12_SUBPROC_OK')\n"
    )
    assert sum(1 for _node in _ast.walk(_ast.parse(r12_probe)) if isinstance(_node, _ast.Assert)) == 0
    for flags in (["-B"], ["-O", "-B"]):
        proc = subprocess.run(
            [sys.executable, *flags, "-c", r12_probe],
            cwd=str(ROOT),
            env=_clean_env(),
            capture_output=True,
            text=True,
            check=True,
        )
        assert "R12_SUBPROC_OK" in proc.stdout


def test_17_r13_coaligned_final_closure() -> None:
    """Round-13 Co-Aligned Subtractive Closure (0039-B1/0037-B2, 0039-B2/0037-M1, 0037-B1, 0037-B3,
    0039-M1, 0039-M2, 0037-M2, 0037-M3):
    1. Shared 0039-B1 / 0037-B2:
       - HIP11 exchange QC requires BOTH hip11_dq25_dq8t_dq22_exchange_qc_passed=True AND valid parent
         register_qc_records.expression_batch_ids; invalid parent batch quarantines all 3 Comp1 HIP11
         on-target rows to HOLD_INVALID_OR_MISSING_INPUT (0 [FAIL] reasons, 0 Comp1 batch credit),
         while an independently valid non-HIP11 SPR failure still fires fail-first FAIL.
       - Cross-allele WT15 off-target row (HLA-DQ8-trans + WT InsB:9-23) binds exact peptide_sequence
         ('SHLVEALYLVCGERG') and exact unpadded peptide_reagent_lot_id to verified
         register_qc_records.native_wt_insb9_23_15aa strictly BEFORE selectivity FAIL adjudication
         and batch-linkage credit (missing/mismatched -> HOLD_INVALID_OR_MISSING_INPUT, 0 [FAIL] reasons,
         0 batch credit; matching lot preserves low-selectivity FAIL; separate valid on-target FAIL preserved).
    2. Shared 0039-B2 / 0037-M1:
       - Independent non-donor SPR failures emit failure_domain='INDEPENDENT_NON_DONOR_SPR'.
       - Valid out-of-spec physicochemical measurements (e.g., 92.0% monomer with consistent qc_passed=False)
         classify as unqualified material inputs (HOLD_INVALID_OR_MISSING_INPUT, failure_domain=None,
         physicochemical_out_of_spec_disposition='HOLD_INVALID_OR_MISSING_INPUT_UNQUALIFIED_MATERIAL',
         diagnostic PHYSICOCHEMICAL_OUT_OF_SPEC_MATERIAL_UNQUALIFIED_HOLD), distinct from absent/malformed/
         contradictory inputs (PHYSICOCHEMICAL_MISSING_OR_MALFORMED_INPUT_HOLD).
    3. XREACT 0037-B1 (Pure Subtraction):
       - ALL cross-run fab2_deconvolution endpoints (fab_run != obs_run) are unconditionally withheld
         (HOLD_INVALID_OR_INCOMPLETE_ASSAY, CROSS_RUN_FAB_DECONVOLUTION_UNSUPPORTED_REQUIRES_SAME_RUN_PAIRED_CONTROL,
         0 [FAIL] reasons) regardless of global or independent_matched_igg_controls metadata, while same-run
         Fab (fab_run == obs_run) and separate valid same-run lot FAIL work cleanly.
    4. Shared 0037-B3 (Machine-Checked trackb_shield_trigger_state, ZERO new input fields):
       - Any non-FAIL OR any concurrent non-FAIL hold/invalid reason (PASS, HOLD, HOLD_INVALID, partial FAIL
         with missing roster/HOLD) emits INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE.
       - Complete zero-hold Comp2-only SPR FAIL (Comp1 all pass + valid HIP11 QC + donor blockade passes)
         emits ELIGIBLE_CANDIDATE_SHIELD1_ONLY_COMP2_FAIL_PENDING_XREACT_AND_OWNER_REAUTH.
       - Complete zero-hold Comp1 SPR FAIL or donor T-cell blockade FAIL emits
         ELIGIBLE_CANDIDATE_OVERALL_SHIELD_FAIL_PENDING_XREACT_AND_OWNER_REAUTH.
    5. Minor notes: 0039-M1 suppression_responder_u95_scope, 0039-M2 fwer_bound_scope, 0037-M2 zero residual
       blanket drug-free policy wording across owned surfaces, 0037-M3 pinned CPython 3.12.12 byte-exact scope,
       exact 77/77 shared AST parity, 0 ast.Assert in v37/v39, and subprocess -B & -O -B checks.
    """
    import ast as _ast

    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r13_mod")
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r13_mod")

    # 0. Exact 77/77 AST parity & 0 ast.Assert in both verifiers
    for rel in (
        "scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py",
        "scripts/verify_iip0044_foundry_v1_3_biologics.py",
    ):
        tree = _ast.parse((ROOT / rel).read_text(encoding="utf-8"))
        assert sum(1 for n in _ast.walk(tree) if isinstance(n, _ast.Assert)) == 0

    xr_st = v37.run_gate30_atg_xreact_decision_table_self_tests()
    assert xr_st["all_passed"] is True and xr_st["total_cases"] == 74
    st37 = v37.run_gate30_shield_spr_decision_table_self_tests()
    st39 = v39.run_gate30_shield_spr_decision_table_self_tests()
    assert st37 == st39 and st37["all_passed"] is True and st37["total_cases"] == 104

    # 1, 2, 4, 0039-M1, 0039-M2 across BOTH v39 and v37 identically
    for mod in (v39, v37):
        ev = mod.evaluate_gate30_shield_spr
        base = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        r_pass = ev(base)
        assert r_pass["verdict"] == "PASS"
        ds_p = r_pass["derived_summary"]
        assert ds_p["hip11_register_qc_reconciled_before_bio"] is True
        assert ds_p["wt15_offtarget_register_qc_reconciled_before_bio"] is True
        assert ds_p["physicochemical_out_of_spec_disposition"] == "HOLD_INVALID_OR_MISSING_INPUT_UNQUALIFIED_MATERIAL"
        assert ds_p["suppression_responder_u95_scope"] == "DESCRIPTIVE_DIAGNOSTIC_ONLY_NO_MARGINAL_UPPER_COVERAGE_GUARANTEE"
        assert ds_p["fwer_bound_scope"] == "FIXED_ROSTER_DONOR_CYTOTOXICITY_FAMILY_ONLY_NOT_UNION_WITH_SPR_OR_SUPPRESSION"
        assert ds_p["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"
        assert ds_p["trackb_shield_trigger_adjudicator"] == (
            "GATE30_SHIELD_SPR_SOFTWARE_PLUS_GATE30_ATG_XREACT_PASS_PLUS_OWNER_REAUTHORIZATION"
        )

        # 0039-B1 / 0037-B2a: HIP11 parent-batch register-QC linkage failure quarantines Comp1 HIP11 rows
        c_hip_bad_batch = copy.deepcopy(base)
        c_hip_bad_batch["register_qc_records"]["expression_batch_ids"] = ["UNDECLARED_COMP2_BATCH_99"]
        c_hip_bad_batch["on_target_analytes"][0]["ic50_l95_nm"] = 650.0
        c_hip_bad_batch["on_target_analytes"][0]["ic50_u95_nm"] = 800.0
        r_hip_bad = ev(c_hip_bad_batch)
        assert r_hip_bad["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert not any(rs.startswith("[FAIL]") for rs in r_hip_bad["reasons"])
        assert r_hip_bad["analytes_verified_count"] == 0

        # Independent valid non-HIP11 SPR failure (e.g., Comp1 off-target HLA-DQ2.5 + CLIP1) still fires FAIL!
        c_hip_bad_sep_fail = copy.deepcopy(c_hip_bad_batch)
        c_hip_bad_sep_fail["off_target_controls"][0]["selectivity_l95_fold"] = 2.0
        c_hip_bad_sep_fail["off_target_controls"][0]["selectivity_u95_fold"] = 5.0
        r_hip_sep = ev(c_hip_bad_sep_fail)
        assert r_hip_sep["verdict"] == "FAIL"
        assert r_hip_sep["derived_summary"]["failure_domain"] == "INDEPENDENT_NON_DONOR_SPR"
        assert r_hip_sep["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"
        # Isolated HIP11 QC failure (with valid parent batch) quarantines all 3 Comp1 HIP11 rows while WT15 FAIL fires!
        c_hip_flag_wt_fail = copy.deepcopy(base)
        c_hip_flag_wt_fail["register_qc_records"]["hip11_dq25_dq8t_dq22_exchange_qc_passed"] = False
        c_hip_flag_wt_fail["on_target_analytes"][0]["ic50_l95_nm"] = 650.0
        c_hip_flag_wt_fail["on_target_analytes"][0]["ic50_u95_nm"] = 800.0
        r_hip_flag_only = ev(c_hip_flag_wt_fail)
        assert r_hip_flag_only["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert not any(rs.startswith("[FAIL]") for rs in r_hip_flag_only["reasons"])
        assert r_hip_flag_only["analytes_verified_count"] == 1
        c_hip_flag_wt_fail["on_target_analytes"][3]["ic50_l95_nm"] = 650.0
        c_hip_flag_wt_fail["on_target_analytes"][3]["ic50_u95_nm"] = 800.0
        r_hip_flag_wt = ev(c_hip_flag_wt_fail)
        assert r_hip_flag_wt["verdict"] == "FAIL"
        assert r_hip_flag_wt["derived_summary"]["failure_domain"] == "INDEPENDENT_NON_DONOR_SPR"

        # 0039-B1 / 0037-B2b: Cross-allele WT15 off-target row (HLA-DQ8-trans + WT InsB:9-23) lot & sequence binding
        c_ot_wt = copy.deepcopy(base)
        wt_ot_row = next(r for r in c_ot_wt["off_target_controls"] if r["analyte_id"] == "HLA-DQ8-trans + WT InsB:9-23")
        assert wt_ot_row["peptide_sequence"] == "SHLVEALYLVCGERG"
        assert wt_ot_row["peptide_reagent_lot_id"] == c_ot_wt["register_qc_records"]["native_wt_insb9_23_15aa"]["peptide_reagent_lot_id"]
        wt_ot_row["selectivity_l95_fold"] = 2.0
        wt_ot_row["selectivity_u95_fold"] = 5.0
        # Matching lot -> valid low-selectivity biological FAIL (complete zero-hold Comp2-only fail -> SHIELD-1-only eligible!)
        r_ot_wt_fail = ev(c_ot_wt)
        assert r_ot_wt_fail["verdict"] == "FAIL"
        assert r_ot_wt_fail["derived_summary"]["failure_domain"] == "INDEPENDENT_NON_DONOR_SPR"
        assert r_ot_wt_fail["derived_summary"]["trackb_shield_trigger_state"] == (
            "ELIGIBLE_CANDIDATE_SHIELD1_ONLY_COMP2_FAIL_PENDING_XREACT_AND_OWNER_REAUTH"
        )
        # Mismatched lot on WT15 off-target row -> quarantined to HOLD_INVALID (0 [FAIL], 0 batch credit)
        c_ot_wt_mis = copy.deepcopy(c_ot_wt)
        c_ot_wt_mis["expression_batches"].append(
            {"batch_id": "BATCH_ECOLI_COMP2_OT_PROBE", "qc_passed": True, "construct_ids": ["IsletSHIELD_Comp2_T006"]}
        )
        for r in c_ot_wt_mis["off_target_controls"]:
            if r["analyte_id"] == "HLA-DQ8-trans + WT InsB:9-23":
                r["expression_batch_ids"] = ["BATCH_ECOLI_COMP2_OT_PROBE"]
                r["peptide_reagent_lot_id"] = "REAGENT_WT15_WRONG_OT_LOT99"
        r_ot_mis = ev(c_ot_wt_mis)
        assert r_ot_mis["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert not any(rs.startswith("[FAIL]") for rs in r_ot_mis["reasons"])
        assert r_ot_mis["derived_summary"]["distinct_linked_comp2_assay_batches_count"] == (
            r_pass["derived_summary"]["distinct_linked_comp2_assay_batches_count"]
        )
        # Missing sequence on WT15 off-target row -> quarantined to HOLD_INVALID
        c_ot_wt_noseq = copy.deepcopy(c_ot_wt)
        for r in c_ot_wt_noseq["off_target_controls"]:
            if r["analyte_id"] == "HLA-DQ8-trans + WT InsB:9-23":
                r.pop("peptide_sequence", None)
        r_ot_noseq = ev(c_ot_wt_noseq)
        assert r_ot_noseq["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert not any(rs.startswith("[FAIL]") for rs in r_ot_noseq["reasons"])
        # Separate valid on-target SPR FAIL still fires fail-first FAIL alongside mismatched WT15 off-target row
        c_ot_mis_sep = copy.deepcopy(c_ot_wt_mis)
        c_ot_mis_sep["on_target_analytes"][0]["ic50_l95_nm"] = 650.0
        c_ot_mis_sep["on_target_analytes"][0]["ic50_u95_nm"] = 800.0
        assert ev(c_ot_mis_sep)["verdict"] == "FAIL"

        # 0039-B2 / 0037-M1: Physicochemical out-of-spec vs missing/malformed vs independent SPR FAIL
        c_phy_oos = copy.deepcopy(base)
        c_phy_oos["sec_mals_dls_monomer_coformulation"]["comp2_monomer_pct"] = 92.0
        c_phy_oos["sec_mals_dls_monomer_coformulation"]["comp2_t006_alone_monomer_qc_passed"] = False
        r_phy_oos = ev(c_phy_oos)
        assert r_phy_oos["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_phy_oos["derived_summary"]["failure_domain"] is None
        assert r_phy_oos["derived_summary"]["sec_mals_dls"]["physicochemical_qc_classification"] == (
            "OUT_OF_SPEC_MATERIAL_UNQUALIFIED_HOLD"
        )
        assert any("PHYSICOCHEMICAL_OUT_OF_SPEC_MATERIAL_UNQUALIFIED_HOLD" in rs for rs in r_phy_oos["reasons"])
        assert not any(rs.startswith("[FAIL]") for rs in r_phy_oos["reasons"])

        c_phy_mal = copy.deepcopy(base)
        c_phy_mal["sec_mals_dls_monomer_coformulation"]["comp2_monomer_pct"] = 92.0
        c_phy_mal["sec_mals_dls_monomer_coformulation"]["comp2_t006_alone_monomer_qc_passed"] = True
        r_phy_mal = ev(c_phy_mal)
        assert r_phy_mal["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_phy_mal["derived_summary"]["failure_domain"] is None
        assert any("PHYSICOCHEMICAL_MISSING_OR_MALFORMED_INPUT_HOLD" in rs for rs in r_phy_mal["reasons"])

        c_spr_nr = mod.build_valid_shield_spr_observation(n_eff_per_donor=60, include_preregistered_roster=False)
        c_spr_nr["on_target_analytes"][3]["ic50_l95_nm"] = 650.0
        c_spr_nr["on_target_analytes"][3]["ic50_u95_nm"] = 800.0
        r_spr_nr = ev(c_spr_nr)
        assert r_spr_nr["verdict"] == "FAIL"
        assert r_spr_nr["derived_summary"]["failure_domain"] == "INDEPENDENT_NON_DONOR_SPR"
        # Partial FAIL with missing roster -> INELIGIBLE for Track-B!
        assert r_spr_nr["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        # 0037-B3: Complete zero-hold Track-B trigger matrix
        # Complete zero-hold Comp2-only on-target FAIL -> SHIELD1_ONLY_COMP2_FAIL
        c_c2_fail = copy.deepcopy(base)
        c_c2_fail["on_target_analytes"][3]["ic50_l95_nm"] = 650.0
        c_c2_fail["on_target_analytes"][3]["ic50_u95_nm"] = 800.0
        r_c2_fail = ev(c_c2_fail)
        assert r_c2_fail["verdict"] == "FAIL"
        assert r_c2_fail["derived_summary"]["non_fail_hold_or_invalid_reasons_count"] == 0
        assert r_c2_fail["derived_summary"]["trackb_shield_trigger_state"] == (
            "ELIGIBLE_CANDIDATE_SHIELD1_ONLY_COMP2_FAIL_PENDING_XREACT_AND_OWNER_REAUTH"
        )
        # Complete zero-hold Comp1 on-target FAIL -> OVERALL_SHIELD_FAIL
        c_c1_fail = copy.deepcopy(base)
        c_c1_fail["on_target_analytes"][0]["ic50_l95_nm"] = 650.0
        c_c1_fail["on_target_analytes"][0]["ic50_u95_nm"] = 800.0
        r_c1_fail = ev(c_c1_fail)
        assert r_c1_fail["verdict"] == "FAIL"
        assert r_c1_fail["derived_summary"]["non_fail_hold_or_invalid_reasons_count"] == 0
        assert r_c1_fail["derived_summary"]["trackb_shield_trigger_state"] == (
            "ELIGIBLE_CANDIDATE_OVERALL_SHIELD_FAIL_PENDING_XREACT_AND_OWNER_REAUTH"
        )
        # Complete zero-hold donor T-cell blockade FAIL -> OVERALL_SHIELD_FAIL
        r_don_fail = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_suppressions=(20.0,) * 9))
        assert r_don_fail["verdict"] == "FAIL"
        assert r_don_fail["derived_summary"]["non_fail_hold_or_invalid_reasons_count"] == 0
        assert r_don_fail["derived_summary"]["trackb_shield_trigger_state"] == (
            "ELIGIBLE_CANDIDATE_OVERALL_SHIELD_FAIL_PENDING_XREACT_AND_OWNER_REAUTH"
        )
        # Any HOLD state -> INELIGIBLE
        r_hold = ev(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, shared_expression_batches_n=3))
        assert r_hold["verdict"] == "HOLD"
        assert r_hold["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

    # 3. XREACT 0037-B1: Pure subtractive cross-run Fab withholding (both global valid & invalid, even with metadata)
    valid_ctrl = v37.build_valid_xreact_controls()
    lot_xr = v37.build_valid_xreact_lot("LOT-B")
    lot_xr["lot_positive_controls"] = [
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_PLATE_01", "cd3_pos_ctrl_pct": 94.0, "b6h12_pos_ctrl_pct": 95.0},
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_FAB_02", "cd3_pos_ctrl_pct": 94.0, "b6h12_pos_ctrl_pct": 95.0},
    ]
    lot_xr["independent_matched_igg_controls"] = [
        v37.build_valid_xreact_independent_igg_control("LOT-B", "RUN_LOT-B_FAB_02", "IND-IGG-FAB-02")
    ]
    for obs in lot_xr["observations"]:
        obs["fab2_deconvolution"]["plate_or_run_id"] = "RUN_LOT-B_FAB_02"
        obs["fab2_deconvolution"]["independent_matched_igg_isotype_valid"] = True
        obs["fab2_deconvolution"]["independent_matched_igg_isotype_lot_id"] = "IND-IGG-FAB-02"
        if obs["stratum"] == "sc_islet_cd64t_null" and obs["dose_ug_ml"] > 0.0:
            obs["fab2_deconvolution"]["fab2_c3d_pct"] = 25.0
    r_xr_hold = v37.evaluate_gate30_atg_xreact({"controls": valid_ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_xr]})
    assert r_xr_hold["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert r_xr_hold["fab2_same_run_paired_control_required"] is True
    assert r_xr_hold["cross_run_fab2_deconvolution_withheld"] is True
    assert not any(rs.startswith("[FAIL]") for rs in r_xr_hold["reasons"])
    assert any("CROSS_RUN_FAB_DECONVOLUTION_UNSUPPORTED_REQUIRES_SAME_RUN_PAIRED_CONTROL" in rs for rs in r_xr_hold["reasons"])
    # Separate valid same-run Lot A biological FAIL still dominates -> FAIL
    lot_a_fail = v37.build_valid_xreact_lot("LOT-A")
    for obs in lot_a_fail["observations"]:
        if obs["stratum"] == "sc_islet_cd64t_null" and obs["dose_ug_ml"] > 0.0:
            obs["fab2_deconvolution"]["fab2_c3d_pct"] = 25.0
    assert v37.evaluate_gate30_atg_xreact({"controls": valid_ctrl, "lots": [lot_a_fail, lot_xr]})["verdict"] == "FAIL"

    # 5. Minor notes 0037-M2 & 0037-M3 wording & receipt checks
    sc37_txt = (ROOT / "data/protocols/iip0042_portfolio_and_trackb_side_contract_v0.8.0.json").read_text(encoding="utf-8")
    sc39_txt = (ROOT / "data/protocols/iip0044_foundry_v1_3_biologics_side_contract_v0.8.0.json").read_text(encoding="utf-8")
    doc37_txt = (ROOT / "docs/GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8")
    doc39_txt = (ROOT / "docs/FOUNDRY-V1-3-CLEANROOM-BIOLOGICS-PROTOCOL.md").read_text(encoding="utf-8")
    for txt in (sc37_txt, sc39_txt, doc37_txt, doc39_txt):
        assert "100% drug-free unconditionally" not in txt.lower()
        assert "100pct_drug_free" not in txt.lower()
        assert "INDEPENDENT_NON_DONOR_SPR_OR_PHYSICOCHEMICAL" not in txt
        assert "INDEPENDENT_NON_DONOR_SPR" in txt
        assert "trackb_shield_trigger_state" in txt
        assert "DESCRIPTIVE_DIAGNOSTIC_ONLY_NO_MARGINAL_UPPER_COVERAGE_GUARANTEE" in txt
        assert "FIXED_ROSTER_DONOR_CYTOTOXICITY_FAMILY_ONLY_NOT_UNION_WITH_SPR_OR_SUPPRESSION" in txt
    assert "CPython 3.12.12" in doc37_txt
    assert "CROSS_RUN_FAB_DECONVOLUTION_UNSUPPORTED_REQUIRES_SAME_RUN_PAIRED_CONTROL" in sc37_txt
    assert "CROSS_RUN_FAB_DECONVOLUTION_UNSUPPORTED_REQUIRES_SAME_RUN_PAIRED_CONTROL" in doc37_txt

    # 6. Subprocess verification under BOTH -B and -O -B (zero bare asserts!)
    r13_probe = (
        "import copy, importlib.util, pathlib\n"
        "root = pathlib.Path(r'" + str(ROOT) + "')\n"
        "def load(rel, nm):\n"
        "    sp = importlib.util.spec_from_file_location(nm, root / rel)\n"
        "    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m\n"
        "v37 = load('scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py', 'v37')\n"
        "v39 = load('scripts/verify_iip0044_foundry_v1_3_biologics.py', 'v39')\n"
        "for mod in (v37, v39):\n"
        "    b = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)\n"
        "    b['sec_mals_dls_monomer_coformulation']['comp2_monomer_pct'] = 92.0\n"
        "    b['sec_mals_dls_monomer_coformulation']['comp2_t006_alone_monomer_qc_passed'] = False\n"
        "    r = mod.evaluate_gate30_shield_spr(b)\n"
        "    if r['verdict'] != 'HOLD_INVALID_OR_MISSING_INPUT' or r['derived_summary']['failure_domain'] is not None or r['derived_summary']['sec_mals_dls']['physicochemical_qc_classification'] != 'OUT_OF_SPEC_MATERIAL_UNQUALIFIED_HOLD':\n"
        "        raise RuntimeError(f'0039-B2 failed: {r}')\n"
        "    b2 = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)\n"
        "    b2['on_target_analytes'][3]['ic50_l95_nm'] = 650.0\n"
        "    b2['on_target_analytes'][3]['ic50_u95_nm'] = 800.0\n"
        "    r2 = mod.evaluate_gate30_shield_spr(b2)\n"
        "    if r2['derived_summary']['trackb_shield_trigger_state'] != 'ELIGIBLE_CANDIDATE_SHIELD1_ONLY_COMP2_FAIL_PENDING_XREACT_AND_OWNER_REAUTH':\n"
        "        raise RuntimeError(f'0037-B3 failed: {r2}')\n"
        "print('R13_SUBPROC_OK')\n"
    )
    assert sum(1 for _node in _ast.walk(_ast.parse(r13_probe)) if isinstance(_node, _ast.Assert)) == 0
    for flags in (["-B"], ["-O", "-B"]):
        proc = subprocess.run(
            [sys.executable, *flags, "-c", r13_probe],
            cwd=str(ROOT),
            env=_clean_env(),
            capture_output=True,
            text=True,
            check=True,
        )
        assert "R13_SUBPROC_OK" in proc.stdout


def test_18_r14_coaligned_blocker_closure() -> None:
    """Round-14 Co-Aligned Blocker Closure (0037-B1, 0036-B2/GATE-30 §2.4, 0039-B1, 0039-B2, 0039-B3):
    1. IIP-0042 Blocker #1: Pre-assay donor exclusion (full_roster_cyto_measured_complete == False) ALWAYS blocks
       Track-B candidate eligibility (INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE) even when calibrated cytotoxicity
       FAIL triggers (19/20 responders at 84% + 1 exclusion + 20/60 cyto FAIL preserves verdict=FAIL & N_roster=20
       with Track-B INELIGIBLE; paired 20/20 complete measured roster yields ELIGIBLE_OVERALL_SHIELD_FAIL).
    2. IIP-0041 Blocker #2 (GATE-30 §2.4 scope alignment + 0037 Minor #2): GATE-30 §2.4 assigns complete manifest,
       public disk membership, 17/17 structures, 23 Wave-5 files & 4 DEC blocks to verify_iip0042 while explicitly
       scoping verify_iip0044's targeted 10-surface Foundry + aligned IIP-0042 hygiene scan in both doc & receipt,
       and distinguishing 1,648 full-checkout vs 865 public-bundle manifest artifact counts.
    3. IIP-0044 Blocker #1: Class-specific between_donor_independence_justification tokens paired 1:1 with
       sampling_design_class; contradictory combinations fail closed to HOLD_INVALID_OR_MISSING_INPUT for
       suppression in BOTH high- (84%) and low- (30%) suppression directions and BOTH cross-class directions,
       while retaining independent qualified SPR FAIL and fixed-roster Bonferroni cytotoxicity FAIL.
    4. IIP-0044 Blocker #2: HIP11 parent-QC requires both leads & batch coverage on register_qc_records plus typed
       hip11_peptide_reagent_lot_id bound to all 3 Comp1 HIP11 on-target rows; moving parent QC to a disjoint
       COMP2_QC_ONLY (or disjoint BOTH_QC_ONLY) batch CANNOT pass or grant Comp1 HIP11 QC credit; WT15 lot check
       preserved.
    5. IIP-0044 Blocker #3: Pre-adjudication SEC-MALS/DLS material qualification binds every SPR assay decision to
       its own construct's qualified batches BEFORE fail-first arbitration, so weak WT15 SPR on batches declared
       unqualified (92% Comp2 monomer, qc_passed=False) returns HOLD_INVALID_OR_MISSING_INPUT (failure_domain=None,
       0 [FAIL] reasons), while qualified Comp1 SPR failure and separate qualified Comp2 fixtures retain FAIL.
    """
    import ast as _ast

    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r14_mod")
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r14_mod")

    # 0. Exact 77/77 shared AST parity & 0 ast.Assert in both verifiers
    shared_exact_names = {
        "build_valid_shield_spr_observation",
        "evaluate_gate30_shield_spr",
        "run_gate30_shield_spr_decision_table_self_tests",
        "_EXACT_DECIMAL_PRESERVED_JSON_KEYS",
        "_parse_strict_finite_float",
        "_parse_strict_finite_int",
        "_coerce_non_dict_decimals_to_float",
    }
    sym_maps: list[dict[str, str | None]] = []
    for rel in (
        "scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py",
        "scripts/verify_iip0044_foundry_v1_3_biologics.py",
    ):
        src = (ROOT / rel).read_text(encoding="utf-8")
        tree = _ast.parse(src)
        assert sum(1 for n in _ast.walk(tree) if isinstance(n, _ast.Assert)) == 0
        smap: dict[str, str | None] = {}
        for node in tree.body:
            if isinstance(node, _ast.FunctionDef):
                nm = node.name
            elif isinstance(node, _ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], _ast.Name):
                nm = node.targets[0].id
            elif isinstance(node, _ast.AnnAssign) and isinstance(node.target, _ast.Name):
                nm = node.target.id
            else:
                continue
            if nm.startswith(("_shield", "_SHIELD", "_clopper")) or nm in shared_exact_names:
                smap[nm] = _ast.get_source_segment(src, node)
        sym_maps.append(smap)
    assert len(sym_maps[0]) == 77 and sym_maps[0] == sym_maps[1]

    st37 = v37.run_gate30_shield_spr_decision_table_self_tests()
    st39 = v39.run_gate30_shield_spr_decision_table_self_tests()
    assert st37 == st39 and st37["all_passed"] is True and st37["total_cases"] == 104

    # 1, 3, 4, 5 across BOTH v39 and v37 identically
    for mod in (v39, v37):
        ev = mod.evaluate_gate30_shield_spr
        base = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)

        # --- IIP-0042 Blocker #1: 19/20 pre-assay exclusion + 20/60 cyto FAIL vs paired 20/20 complete roster ---
        excl_d20 = [{
            "donor_id": "T1D_DONOR_20",
            "pre_assay_exclusion_reason": "Pre-assay leukopak viability QC failure prior to unblinding",
            "outcome_blind_exclusion_attested": True,
        }]
        r_excl_20 = ev(
            mod.build_valid_shield_spr_observation(
                n_eff_per_donor=60,
                donor_k_obs=(20,) + (0,) * 18,
                donor_suppressions=(84.0,) * 19,
                roster_donor_ids=[f"T1D_DONOR_{i:02d}" for i in range(1, 21)],
                excluded_donor_records=excl_d20,
            )
        )
        assert r_excl_20["verdict"] == "FAIL"
        assert r_excl_20["derived_summary"]["bonferroni_family_denominator_n"] == 20
        assert r_excl_20["derived_summary"]["failure_domain"] == "ROSTERED_DONOR_COHORT"
        assert r_excl_20["derived_summary"]["cytotoxicity_full_roster_measured_complete"] is False
        assert r_excl_20["derived_summary"]["non_fail_hold_or_invalid_reasons_count"] >= 1
        assert any("INCOMPLETE_ROSTER_CYTOTOXICITY_EXCLUSION_PRECLUDES_FULL_ROSTER_PASS" in rs for rs in r_excl_20["reasons"])
        assert r_excl_20["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        r_full_20 = ev(
            mod.build_valid_shield_spr_observation(
                n_eff_per_donor=60,
                donor_k_obs=(20,) + (0,) * 19,
                donor_suppressions=(84.0,) * 20,
                roster_donor_ids=[f"T1D_DONOR_{i:02d}" for i in range(1, 21)],
            )
        )
        assert r_full_20["verdict"] == "FAIL"
        assert r_full_20["derived_summary"]["bonferroni_family_denominator_n"] == 20
        assert r_full_20["derived_summary"]["cytotoxicity_full_roster_measured_complete"] is True
        assert r_full_20["derived_summary"]["non_fail_hold_or_invalid_reasons_count"] == 0
        assert r_full_20["derived_summary"]["trackb_shield_trigger_state"] == (
            "ELIGIBLE_CANDIDATE_OVERALL_SHIELD_FAIL_PENDING_XREACT_AND_OWNER_REAUTH"
        )

        # --- IIP-0044 Blocker #1: Class-specific sampling justification (cross-class contradiction matrix) ---
        for sup_val, expected_clean in ((84.0, "PASS"), (30.0, "FAIL")):
            clean_sd = mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_suppressions=(sup_val,) * 9)
            assert ev(clean_sd)["verdict"] == expected_clean

            # Direction 1: SRS class + stratified justification -> HOLD_INVALID (never PASS or suppression FAIL)
            mis_srs = copy.deepcopy(clean_sd)
            mis_srs["donor_sampling_and_independence_design"]["between_donor_independence_justification"] = (
                "STRATIFIED_DISJOINT_BATCH_AND_RUN_T1D_DONOR_COHORT"
            )
            r_mis_srs = ev(mis_srs)
            assert r_mis_srs["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
            assert r_mis_srs["derived_summary"]["donor_sampling_design_valid"] is False
            assert r_mis_srs["derived_summary"]["authorization_grade_suppression_inference_valid"] is False
            assert not any(rs.startswith("[FAIL]") for rs in r_mis_srs["reasons"])
            assert r_mis_srs["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

            # Matching stratified -> HOLD (design_valid=True, authorization=False)
            match_strat = copy.deepcopy(mis_srs)
            match_strat["donor_sampling_and_independence_design"]["sampling_design_class"] = (
                "STRATIFIED_INDEPENDENT_T1D_HLA_DQ_COHORT"
            )
            r_mstrat = ev(match_strat)
            assert r_mstrat["verdict"] == "HOLD"
            assert r_mstrat["derived_summary"]["donor_sampling_design_valid"] is True
            assert r_mstrat["derived_summary"]["authorization_grade_suppression_inference_valid"] is False

            # Direction 2: Stratified class + SRS justification -> HOLD_INVALID
            mis_strat = copy.deepcopy(match_strat)
            mis_strat["donor_sampling_and_independence_design"]["between_donor_independence_justification"] = (
                "DISJOINT_BATCH_AND_RUN_INDEPENDENT_T1D_DONOR_COHORT"
            )
            r_mis_strat = ev(mis_strat)
            assert r_mis_strat["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
            assert r_mis_strat["derived_summary"]["donor_sampling_design_valid"] is False
            assert not any(rs.startswith("[FAIL]") for rs in r_mis_strat["reasons"])

        # Contradictory sampling still retains independent qualified SPR FAIL and fixed-roster Bonferroni cyto FAIL
        c_mis_spr = copy.deepcopy(base)
        c_mis_spr["donor_sampling_and_independence_design"]["between_donor_independence_justification"] = (
            "STRATIFIED_DISJOINT_BATCH_AND_RUN_T1D_DONOR_COHORT"
        )
        c_mis_spr["on_target_analytes"][3].update(ic50_l95_nm=650.0, ic50_u95_nm=800.0)
        r_mis_spr = ev(c_mis_spr)
        assert r_mis_spr["verdict"] == "FAIL"
        assert r_mis_spr["derived_summary"]["failure_domain"] == "INDEPENDENT_NON_DONOR_SPR"
        assert r_mis_spr["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        c_mis_cyto = mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(18,) + (0,) * 8)
        c_mis_cyto["donor_sampling_and_independence_design"]["between_donor_independence_justification"] = (
            "STRATIFIED_DISJOINT_BATCH_AND_RUN_T1D_DONOR_COHORT"
        )
        r_mis_cyto = ev(c_mis_cyto)
        assert r_mis_cyto["verdict"] == "FAIL"
        assert r_mis_cyto["derived_summary"]["failure_domain"] == "ROSTERED_DONOR_COHORT"
        assert r_mis_cyto["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        # --- IIP-0044 Blocker #2: Disjoint parent QC batch & HIP11 reagent-lot binding ---
        c_disj_c2 = copy.deepcopy(base)
        c_disj_c2["expression_batches"].append(
            {"batch_id": "COMP2_QC_ONLY", "construct_ids": ["IsletSHIELD_Comp2_T006"], "qc_passed": True}
        )
        c_disj_c2["register_qc_records"]["expression_batch_ids"] = ["COMP2_QC_ONLY"]
        r_disj_c2 = ev(c_disj_c2)
        assert r_disj_c2["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_disj_c2["derived_summary"]["failure_domain"] is None

        c_disj_c2_bad_c1 = copy.deepcopy(c_disj_c2)
        c_disj_c2_bad_c1["on_target_analytes"][0].update(ic50_l95_nm=650.0, ic50_u95_nm=800.0)
        r_disj_c2_bad_c1 = ev(c_disj_c2_bad_c1)
        assert r_disj_c2_bad_c1["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_disj_c2_bad_c1["derived_summary"]["failure_domain"] is None
        assert not any(rs.startswith("[FAIL]") for rs in r_disj_c2_bad_c1["reasons"])
        assert r_disj_c2_bad_c1["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        # Even a disjoint dual-construct parent batch unreferenced by Comp1 HIP11 rows MUST HOLD_INVALID!
        c_disj_both = copy.deepcopy(base)
        c_disj_both["expression_batches"].append(
            {
                "batch_id": "BOTH_QC_ONLY",
                "construct_ids": ["IsletSHIELD_QF09_pI2", "IsletSHIELD_Comp2_T006"],
                "qc_passed": True,
            }
        )
        c_disj_both["register_qc_records"]["expression_batch_ids"] = ["BOTH_QC_ONLY"]
        c_disj_both["on_target_analytes"][0].update(ic50_l95_nm=650.0, ic50_u95_nm=800.0)
        r_disj_both = ev(c_disj_both)
        assert r_disj_both["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert not any(rs.startswith("[FAIL]") for rs in r_disj_both["reasons"])

        # Mismatched HIP11 peptide_reagent_lot_id on Comp1 HIP11 row -> HOLD_INVALID (0 [FAIL])
        c_bad_hip_lot = copy.deepcopy(base)
        c_bad_hip_lot["on_target_analytes"][0]["peptide_reagent_lot_id"] = "REAGENT_HIP11_WRONG_LOT99"
        c_bad_hip_lot["on_target_analytes"][0].update(ic50_l95_nm=650.0, ic50_u95_nm=800.0)
        r_bad_hip_lot = ev(c_bad_hip_lot)
        assert r_bad_hip_lot["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert not any(rs.startswith("[FAIL]") for rs in r_bad_hip_lot["reasons"])

        # --- IIP-0044 Blocker #3: SPR on unqualified Comp2 batches -> HOLD_INVALID; separate qualified -> FAIL ---
        c_qual_wt_fail = copy.deepcopy(base)
        c_qual_wt_fail["on_target_analytes"][3].update(ic50_l95_nm=650.0, ic50_u95_nm=800.0)
        r_qual_wt_fail = ev(c_qual_wt_fail)
        assert r_qual_wt_fail["verdict"] == "FAIL"
        assert r_qual_wt_fail["derived_summary"]["failure_domain"] == "INDEPENDENT_NON_DONOR_SPR"
        assert r_qual_wt_fail["derived_summary"]["trackb_shield_trigger_state"] == (
            "ELIGIBLE_CANDIDATE_SHIELD1_ONLY_COMP2_FAIL_PENDING_XREACT_AND_OWNER_REAUTH"
        )

        c_same_unqual_wt_fail = copy.deepcopy(c_qual_wt_fail)
        c_same_unqual_wt_fail["sec_mals_dls_monomer_coformulation"].update(
            comp2_monomer_pct=92.0, comp2_t006_alone_monomer_qc_passed=False
        )
        r_same_unqual = ev(c_same_unqual_wt_fail)
        assert r_same_unqual["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_same_unqual["derived_summary"]["failure_domain"] is None
        assert r_same_unqual["derived_summary"]["sec_mals_dls"]["physicochemical_qc_classification"] == (
            "OUT_OF_SPEC_MATERIAL_UNQUALIFIED_HOLD"
        )
        assert not any(rs.startswith("[FAIL]") for rs in r_same_unqual["reasons"])
        assert r_same_unqual["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        # Qualified Comp1 material (98.2%, c1_qc=True) failing Comp1 SPR alongside unqualified Comp2 -> independent FAIL
        c_qual_c1_fail_c2_unqual = copy.deepcopy(base)
        c_qual_c1_fail_c2_unqual["sec_mals_dls_monomer_coformulation"].update(
            comp2_monomer_pct=92.0, comp2_t006_alone_monomer_qc_passed=False
        )
        c_qual_c1_fail_c2_unqual["on_target_analytes"][0].update(ic50_l95_nm=650.0, ic50_u95_nm=800.0)
        r_qual_c1 = ev(c_qual_c1_fail_c2_unqual)
        assert r_qual_c1["verdict"] == "FAIL"
        assert r_qual_c1["derived_summary"]["failure_domain"] == "INDEPENDENT_NON_DONOR_SPR"
        assert r_qual_c1["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

    # 2. IIP-0041 Blocker #2: GATE-30 §2.4 & verify_iip0044 receipt scope alignment + 0037 Minor #2 count scope
    doc37_txt = (ROOT / "docs/GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8")
    assert "Enforced programmatically inside BOTH" not in doc37_txt
    assert "verify_gate30_tos_quarantine_full_inventory" in doc37_txt
    assert "TARGETED_10_SURFACE_FOUNDRY_AND_ALIGNED_IIP0042_SCAN_ONLY" in doc37_txt
    _live_manifest_cnt = f"{len(json.loads((ROOT / 'manifest.json').read_text(encoding='utf-8'))['artifacts']):,}"
    assert _live_manifest_cnt in doc37_txt and "865" in doc37_txt
    rec39 = json.loads(
        (ROOT / "data/extracted/iip0044_foundry_v1_3_biologics_verification_v0.8.0.json").read_text(encoding="utf-8")
    )
    hyg = rec39["gate_30_tos_quarantine_hygiene"]
    assert hyg["scan_scope"] == "TARGETED_10_SURFACE_FOUNDRY_AND_ALIGNED_IIP0042_SCAN_ONLY"
    assert hyg["full_public_manifest_and_disk_inventory_verified_here"] is False
    assert hyg["full_inventory_gate30_entry_point"] == (
        "scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py::verify_gate30_tos_quarantine_full_inventory"
    )
    assert hyg["scanned_files_count"] == 10

    # 6. Subprocess check under BOTH -B and -O -B (zero bare asserts!)
    r14_probe = (
        "import copy, importlib.util, pathlib\n"
        "root = pathlib.Path(r'" + str(ROOT) + "')\n"
        "def load(rel, nm):\n"
        "    sp = importlib.util.spec_from_file_location(nm, root / rel)\n"
        "    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m\n"
        "v37 = load('scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py', 'v37')\n"
        "v39 = load('scripts/verify_iip0044_foundry_v1_3_biologics.py', 'v39')\n"
        "for mod in (v37, v39):\n"
        "    ex = [{'donor_id': 'T1D_DONOR_20', 'pre_assay_exclusion_reason': 'Pre-assay viability QC failure', 'outcome_blind_exclusion_attested': True}]\n"
        "    r_ex = mod.evaluate_gate30_shield_spr(mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(20,)+(0,)*18, donor_suppressions=(84.0,)*19, roster_donor_ids=[f'T1D_DONOR_{i:02d}' for i in range(1,21)], excluded_donor_records=ex))\n"
        "    if r_ex['verdict'] != 'FAIL' or r_ex['derived_summary']['trackb_shield_trigger_state'] != 'INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE':\n"
        "        raise RuntimeError(f'0037-B1 failed: {r_ex}')\n"
        "    c_sd = mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_suppressions=(30.0,)*9)\n"
        "    c_sd['donor_sampling_and_independence_design']['between_donor_independence_justification'] = 'STRATIFIED_DISJOINT_BATCH_AND_RUN_T1D_DONOR_COHORT'\n"
        "    r_sd = mod.evaluate_gate30_shield_spr(c_sd)\n"
        "    if r_sd['verdict'] != 'HOLD_INVALID_OR_MISSING_INPUT' or any(x.startswith('[FAIL]') for x in r_sd['reasons']):\n"
        "        raise RuntimeError(f'0039-B1 failed: {r_sd}')\n"
        "    c_qc = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)\n"
        "    c_qc['expression_batches'].append({'batch_id': 'COMP2_QC_ONLY', 'construct_ids': ['IsletSHIELD_Comp2_T006'], 'qc_passed': True})\n"
        "    c_qc['register_qc_records']['expression_batch_ids'] = ['COMP2_QC_ONLY']\n"
        "    c_qc['on_target_analytes'][0].update(ic50_l95_nm=650.0, ic50_u95_nm=800.0)\n"
        "    r_qc = mod.evaluate_gate30_shield_spr(c_qc)\n"
        "    if r_qc['verdict'] != 'HOLD_INVALID_OR_MISSING_INPUT' or any(x.startswith('[FAIL]') for x in r_qc['reasons']):\n"
        "        raise RuntimeError(f'0039-B2 failed: {r_qc}')\n"
        "    c_unq = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)\n"
        "    c_unq['sec_mals_dls_monomer_coformulation'].update(comp2_monomer_pct=92.0, comp2_t006_alone_monomer_qc_passed=False)\n"
        "    c_unq['on_target_analytes'][3].update(ic50_l95_nm=650.0, ic50_u95_nm=800.0)\n"
        "    r_unq = mod.evaluate_gate30_shield_spr(c_unq)\n"
        "    if r_unq['verdict'] != 'HOLD_INVALID_OR_MISSING_INPUT' or r_unq['derived_summary']['failure_domain'] is not None or any(x.startswith('[FAIL]') for x in r_unq['reasons']):\n"
        "        raise RuntimeError(f'0039-B3 failed: {r_unq}')\n"
        "print('R14_SUBPROC_OK')\n"
    )
    assert sum(1 for _node in _ast.walk(_ast.parse(r14_probe)) if isinstance(_node, _ast.Assert)) == 0
    for flags in (["-B"], ["-O", "-B"]):
        proc = subprocess.run(
            [sys.executable, *flags, "-c", r14_probe],
            cwd=str(ROOT),
            env=_clean_env(),
            capture_output=True,
            text=True,
            check=True,
        )
        assert "R14_SUBPROC_OK" in proc.stdout


def test_19_r15_donor_material_and_comparator_coverage_closure(tmp_path: Path) -> None:
    """Round-15 closure for shared IIP-0042/IIP-0044 blockers and Minor #1 notes:
    1. Shared Blocker #1 (IIP-0042 B1 + IIP-0044 B1): positive explicit per-donor
       SEC-MALS/DLS co-formulation qualification linkage required BEFORE counting
       donor outcomes, triggering ROSTERED_DONOR_COHORT FAIL, awarding cocktail
       batch credit, or enabling Track-B candidacy (while preserving donor batch/run
       topology, fixed N_roster, and independent qualified SPR FAIL).
    2. Shared Blocker #2 (IIP-0044 B2): mandatory per-comparator WT15 AND 6DFX
       register-control coverage on every required comparator construct with
       construct-bound batches, distinct typed reagent lots, and unique per-condition
       evidence IDs (keeping physical 14-aa 1JK8 optional: omitted or null).
    3. Minor Note #1 (IIP-0044): sequence-derived IUPAC elemental average molecular
       weights computed directly inside verify_fasta_file() and cross-verified
       against the side contract (6.76672 / 6.77 kDa and 6.49247 / 6.49 kDa).
    4. Minor Note #1 (IIP-0042): portable cross-build verification (--check-portable
       and portable_payload_sha256 ignoring ONLY runtime_environment.python_version)
       verified fail-closed under -B and -O -B.
    """
    import ast as _ast

    v37_path = ROOT / "scripts" / "verify_iip0042_master_multilayer_portfolio_crosswalk.py"
    v39_path = ROOT / "scripts" / "verify_iip0044_foundry_v1_3_biologics.py"
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r15_mod")
    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r15_mod")

    # 0. Exact 0 ast.Assert, 77/77 identical shared AST symbols, 92/92 SHIELD + 65/65 XREACT self-tests
    for sp in (v37_path, v39_path):
        assert sum(1 for n in _ast.walk(_ast.parse(sp.read_text(encoding="utf-8"))) if isinstance(n, _ast.Assert)) == 0

    def _shared_ast(p: Path) -> dict[str, str]:
        src = p.read_text(encoding="utf-8")
        tree = _ast.parse(src)
        out: dict[str, str] = {}
        named = {
            "build_valid_shield_spr_observation",
            "evaluate_gate30_shield_spr",
            "run_gate30_shield_spr_decision_table_self_tests",
            "_EXACT_DECIMAL_PRESERVED_JSON_KEYS",
            "_parse_strict_finite_float",
            "_parse_strict_finite_int",
            "_coerce_non_dict_decimals_to_float",
        }
        for node in tree.body:
            if isinstance(node, _ast.FunctionDef):
                nm = node.name
            elif isinstance(node, _ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], _ast.Name):
                nm = node.targets[0].id
            elif isinstance(node, _ast.AnnAssign) and isinstance(node.target, _ast.Name):
                nm = node.target.id
            else:
                continue
            if nm.startswith(("_shield", "_SHIELD", "_clopper")) or nm in named:
                out[nm] = _ast.get_source_segment(src, node) or ""
        return out

    s37, s39 = _shared_ast(v37_path), _shared_ast(v39_path)
    assert len(s37) == 77 and s37 == s39

    st37 = v37.run_gate30_shield_spr_decision_table_self_tests()
    st39 = v39.run_gate30_shield_spr_decision_table_self_tests()
    assert st37["total_cases"] == 104 and st37["all_passed"] is True
    assert st39["total_cases"] == 104 and st39["all_passed"] is True
    xr37 = v37.run_gate30_atg_xreact_decision_table_self_tests()
    assert xr37["total_cases"] == 74 and xr37["all_passed"] is True

    # 1. Shared Blocker #1 & Shared Blocker #2 across BOTH v37 and v39
    for mod in (v37, v39):
        ev = mod.evaluate_gate30_shield_spr
        base = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        r_base = ev(base)
        assert r_base["verdict"] == "PASS"
        assert r_base["derived_summary"]["donor_material_qualification_reconciled_before_bio"] is True
        assert r_base["derived_summary"]["r6dfx_reagent_lot_reconciled_before_bio"] is True
        assert r_base["derived_summary"]["comparator_mandatory_register_coverage_verified"] is True
        assert r_base["derived_summary"]["comparator_wt15_and_6dfx_verified_count"] == 6
        sec_batches_base = set(base["sec_mals_dls_monomer_coformulation"]["expression_batch_ids"])
        donor_batches_base = {b for d in base["tcell_blockade_and_apc_cytotoxicity_donors"] for b in d["expression_batch_ids"]}
        assert donor_batches_base <= sec_batches_base

        # --- Blocker #1: Positive per-donor SEC-MALS/DLS co-formulation linkage ---
        # 1a. Partial SEC (only batches 01..03) on clean baseline -> HOLD_INVALID
        c_part = copy.deepcopy(base)
        c_part["sec_mals_dls_monomer_coformulation"]["expression_batch_ids"] = [
            "BATCH_ECOLI_01", "BATCH_ECOLI_02", "BATCH_ECOLI_03"
        ]
        r_part = ev(c_part)
        assert r_part["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_part["derived_summary"]["failure_domain"] is None
        assert r_part["derived_summary"]["valid_donors_count"] == 3
        assert r_part["derived_summary"]["distinct_linked_cocktail_comp1_batches_count"] == 3
        assert r_part["derived_summary"]["distinct_linked_cocktail_comp2_batches_count"] == 3
        assert not any(rs.startswith("[FAIL]") for rs in r_part["reasons"])
        assert r_part["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        # 1b. Adverse donor 04 (20/60) or donor 09 (30/60) on uncovered batch -> HOLD_INVALID (0 [FAIL])
        for idx, k_bad in ((3, 20), (8, 30)):
            c_uncov = copy.deepcopy(c_part)
            c_uncov["tcell_blockade_and_apc_cytotoxicity_donors"][idx]["apc_cytotoxicity_k_obs"] = k_bad
            r_uncov = ev(c_uncov)
            assert r_uncov["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
            assert r_uncov["derived_summary"]["failure_domain"] is None
            assert r_uncov["derived_summary"]["bonferroni_family_denominator_n"] == 9
            assert r_uncov["derived_summary"]["valid_donors_count"] == 3
            assert not any(rs.startswith("[FAIL]") for rs in r_uncov["reasons"])
            assert r_uncov["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        # 1c. Omitted SEC-MALS block with 20/60 or 30/60 -> HOLD_INVALID (valid_donors=0, 0 [FAIL])
        for k_bad in (20, 30):
            c_omit = copy.deepcopy(base)
            c_omit.pop("sec_mals_dls_monomer_coformulation")
            c_omit["tcell_blockade_and_apc_cytotoxicity_donors"][3]["apc_cytotoxicity_k_obs"] = k_bad
            r_omit = ev(c_omit)
            assert r_omit["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
            assert r_omit["derived_summary"]["failure_domain"] is None
            assert r_omit["derived_summary"]["valid_donors_count"] == 0
            assert r_omit["derived_summary"]["distinct_linked_cocktail_comp1_batches_count"] == 0
            assert not any(rs.startswith("[FAIL]") for rs in r_omit["reasons"])
            assert r_omit["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        # 1d. Disjoint passing SEC batches (10..12) with 20/60 on donor 04 -> HOLD_INVALID (valid_donors=0)
        c_disj = copy.deepcopy(base)
        for bid in ("BATCH_ECOLI_10", "BATCH_ECOLI_11", "BATCH_ECOLI_12"):
            c_disj["expression_batches"].append(
                {
                    "batch_id": bid,
                    "construct_ids": ["IsletSHIELD_QF09_pI2", "IsletSHIELD_Comp2_T006"],
                    "qc_passed": True,
                }
            )
        c_disj["sec_mals_dls_monomer_coformulation"]["expression_batch_ids"] = [
            "BATCH_ECOLI_10", "BATCH_ECOLI_11", "BATCH_ECOLI_12"
        ]
        c_disj["tcell_blockade_and_apc_cytotoxicity_donors"][3]["apc_cytotoxicity_k_obs"] = 20
        r_disj = ev(c_disj)
        assert r_disj["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_disj["derived_summary"]["failure_domain"] is None
        assert r_disj["derived_summary"]["valid_donors_count"] == 0
        assert not any(rs.startswith("[FAIL]") for rs in r_disj["reasons"])

        # 1e. Out-of-spec SEC (92% Comp2 monomer on 01..03) + 20/60 on donor 04 -> HOLD_INVALID
        c_oos_part = copy.deepcopy(c_part)
        c_oos_part["sec_mals_dls_monomer_coformulation"].update(
            comp2_monomer_pct=92.0, comp2_t006_alone_monomer_qc_passed=False
        )
        c_oos_part["tcell_blockade_and_apc_cytotoxicity_donors"][3]["apc_cytotoxicity_k_obs"] = 20
        r_oos_part = ev(c_oos_part)
        assert r_oos_part["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_oos_part["derived_summary"]["failure_domain"] is None
        assert r_oos_part["derived_summary"]["valid_donors_count"] == 0
        assert not any(rs.startswith("[FAIL]") for rs in r_oos_part["reasons"])

        # 1f. Out-of-spec 1:1 cocktail (90% monomer on 01..09) + 20/60 on donor 04 -> HOLD_INVALID
        c_oos_cock = copy.deepcopy(base)
        c_oos_cock["sec_mals_dls_monomer_coformulation"].update(
            cocktail_1to1_monomer_pct=90.0, cocktail_1to1_coformulation_qc_passed=False
        )
        c_oos_cock["tcell_blockade_and_apc_cytotoxicity_donors"][3]["apc_cytotoxicity_k_obs"] = 20
        r_oos_cock = ev(c_oos_cock)
        assert r_oos_cock["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_oos_cock["derived_summary"]["failure_domain"] is None
        assert r_oos_cock["derived_summary"]["valid_donors_count"] == 0
        assert not any(rs.startswith("[FAIL]") for rs in r_oos_cock["reasons"])

        # 1g. True bridge-donor Union-Find dependency topology retained when bridge donor batch is uncovered
        c_bridge = copy.deepcopy(base)
        c_bridge["sec_mals_dls_monomer_coformulation"]["expression_batch_ids"] = [
            f"BATCH_ECOLI_{i:02d}" for i in range(1, 9)
        ]
        # Donors 0..3 share RUN_A; donors 4..7 share RUN_B; uncovered donor 09 bridges RUN_A & BATCH_ECOLI_05 -> 1 cluster!
        for idx_b in range(4):
            c_bridge["tcell_blockade_and_apc_cytotoxicity_donors"][idx_b]["assay_run_id"] = "ASSAY_RUN_A"
        for idx_b in range(4, 8):
            c_bridge["tcell_blockade_and_apc_cytotoxicity_donors"][idx_b]["assay_run_id"] = "ASSAY_RUN_B"
        c_bridge["tcell_blockade_and_apc_cytotoxicity_donors"][8]["assay_run_id"] = "ASSAY_RUN_A"
        c_bridge["tcell_blockade_and_apc_cytotoxicity_donors"][8]["expression_batch_ids"] = [
            "BATCH_ECOLI_09", "BATCH_ECOLI_05"
        ]
        r_bridge = ev(c_bridge)
        assert r_bridge["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_bridge["derived_summary"]["suppression_independent_joint_clusters_n"] == 1
        assert not any(rs.startswith("[FAIL]") for rs in r_bridge["reasons"])

        # 1h. Qualified donor FAIL preserved: full 9 qualified -> Track-B candidate; partial 01..03 with donor 01 FAIL -> FAIL + INELIGIBLE
        c_qfail_all = copy.deepcopy(base)
        c_qfail_all["tcell_blockade_and_apc_cytotoxicity_donors"][3]["apc_cytotoxicity_k_obs"] = 20
        r_qfail_all = ev(c_qfail_all)
        assert r_qfail_all["verdict"] == "FAIL"
        assert r_qfail_all["derived_summary"]["failure_domain"] == "ROSTERED_DONOR_COHORT"
        assert r_qfail_all["derived_summary"]["trackb_shield_trigger_state"] == (
            "ELIGIBLE_CANDIDATE_OVERALL_SHIELD_FAIL_PENDING_XREACT_AND_OWNER_REAUTH"
        )

        c_qfail_part = copy.deepcopy(c_part)
        c_qfail_part["tcell_blockade_and_apc_cytotoxicity_donors"][0]["apc_cytotoxicity_k_obs"] = 20
        r_qfail_part = ev(c_qfail_part)
        assert r_qfail_part["verdict"] == "FAIL"
        assert r_qfail_part["derived_summary"]["failure_domain"] == "ROSTERED_DONOR_COHORT"
        assert r_qfail_part["derived_summary"]["bonferroni_family_denominator_n"] == 9
        assert r_qfail_part["derived_summary"]["valid_donors_count"] == 3
        assert r_qfail_part["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        # 1i. Independent qualified SPR FAIL preserved alongside uncovered donors
        c_spr_with_uncov = copy.deepcopy(c_part)
        c_spr_with_uncov["on_target_analytes"][3].update(ic50_l95_nm=650.0, ic50_u95_nm=800.0)
        r_spr_with_uncov = ev(c_spr_with_uncov)
        assert r_spr_with_uncov["verdict"] == "FAIL"
        assert r_spr_with_uncov["derived_summary"]["failure_domain"] == "INDEPENDENT_NON_DONOR_SPR"
        assert r_spr_with_uncov["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        # --- Blocker #2: Mandatory per-comparator WT15 AND 6DFX register-control coverage ---
        # 2a. WT15-only comparator screen (6DFX omitted) -> HOLD_INVALID
        c_wt_only = copy.deepcopy(base)
        for row in c_wt_only["comp2_comparators_screened"]:
            row["register_control_screens"].pop("engineered_6dfx_p8e9e_12aa")
        r_wt_only = ev(c_wt_only)
        assert r_wt_only["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_wt_only["derived_summary"]["comparator_mandatory_register_coverage_verified"] is False
        assert r_wt_only["derived_summary"]["comparator_wt15_and_6dfx_verified_count"] == 0
        assert not any(rs.startswith("[FAIL]") for rs in r_wt_only["reasons"])
        assert r_wt_only["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        # 2b. Extra untyped key (screened_register_controls=["WT15"]) rejected fail-closed
        c_extra_key = copy.deepcopy(base)
        for row in c_extra_key["comp2_comparators_screened"]:
            row["screened_register_controls"] = ["WT15"]
        r_extra_key = ev(c_extra_key)
        assert r_extra_key["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_extra_key["derived_summary"]["comparator_mandatory_register_coverage_verified"] is False

        # 2c. 6DFX-only comparator screen (WT15 omitted) -> HOLD_INVALID
        c_6dfx_only = copy.deepcopy(base)
        for row in c_6dfx_only["comp2_comparators_screened"]:
            row["register_control_screens"].pop("native_wt_insb9_23_15aa")
        r_6dfx_only = ev(c_6dfx_only)
        assert r_6dfx_only["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_6dfx_only["derived_summary"]["comparator_mandatory_register_coverage_verified"] is False

        # 2d. Single-comparator failures: screened=False, replicates_n=2, wrong sequence, wrong lot, duplicate evidence_id, wrong batch
        mutations = []
        m1 = copy.deepcopy(base)
        m1["comp2_comparators_screened"][0]["register_control_screens"]["engineered_6dfx_p8e9e_12aa"]["screened"] = False
        mutations.append(m1)

        m2 = copy.deepcopy(base)
        m2["comp2_comparators_screened"][0]["register_control_screens"]["engineered_6dfx_p8e9e_12aa"]["replicates_n"] = 2
        mutations.append(m2)

        m3 = copy.deepcopy(base)
        m3["comp2_comparators_screened"][0]["register_control_screens"]["engineered_6dfx_p8e9e_12aa"]["peptide_sequence"] = "SHLVEALYLVCGERG"
        mutations.append(m3)

        m4 = copy.deepcopy(base)
        m4["comp2_comparators_screened"][0]["register_control_screens"]["engineered_6dfx_p8e9e_12aa"]["peptide_reagent_lot_id"] = "REAGENT_6DFX_WRONG_LOT99"
        mutations.append(m4)

        m5 = copy.deepcopy(base)
        m5["register_qc_records"]["engineered_6dfx_p8e9e_12aa"]["peptide_reagent_lot_id"] = (
            m5["register_qc_records"]["native_wt_insb9_23_15aa"]["peptide_reagent_lot_id"]
        )
        for row in m5["comp2_comparators_screened"]:
            row["register_control_screens"]["engineered_6dfx_p8e9e_12aa"]["peptide_reagent_lot_id"] = (
                m5["register_qc_records"]["native_wt_insb9_23_15aa"]["peptide_reagent_lot_id"]
            )
        mutations.append(m5)

        m6 = copy.deepcopy(base)
        wt_ev = m6["comp2_comparators_screened"][0]["register_control_screens"]["native_wt_insb9_23_15aa"]["evidence_record_id"]
        m6["comp2_comparators_screened"][0]["register_control_screens"]["engineered_6dfx_p8e9e_12aa"]["evidence_record_id"] = wt_ev
        mutations.append(m6)

        m7 = copy.deepcopy(base)
        m7["comp2_comparators_screened"][1]["register_control_screens"]["engineered_6dfx_p8e9e_12aa"]["expression_batch_ids"] = [
            "BATCH_ECOLI_01"
        ]
        mutations.append(m7)

        m8 = copy.deepcopy(base)
        m8["comp2_comparators_screened"][0]["register_control_screens"]["engineered_6dfx_p8e9e_12aa"]["expression_batch_ids"] = [
            "BATCH_COMP_SHIELD2_QQ"
        ]
        mutations.append(m8)

        m9 = copy.deepcopy(base)
        m9["comp2_comparators_screened"][0]["register_control_screens"]["engineered_6dfx_p8e9e_12aa"]["expression_batch_ids"] = [
            "BATCH_ECOLI_09"
        ]
        mutations.append(m9)

        for idx_m, m_obs in enumerate(mutations):
            r_m = ev(m_obs)
            assert r_m["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT", f"Comparator mutation {idx_m} failed to HOLD_INVALID: {r_m}"
            assert not any(rs.startswith("[FAIL]") for rs in r_m["reasons"])

        # 2e. Optional physical crystal_ref_1jk8_14aa: omitted/None -> PASS; valid non-null -> PASS; non-null without QC -> HOLD_INVALID
        c_1jk8_null = copy.deepcopy(base)
        c_1jk8_null["register_qc_records"]["crystal_ref_1jk8_14aa"] = None
        for row in c_1jk8_null["comp2_comparators_screened"]:
            row["register_control_screens"]["crystal_ref_1jk8_14aa"] = None
        assert ev(c_1jk8_null)["verdict"] == "PASS"

        c_1jk8_valid = copy.deepcopy(base)
        c_1jk8_valid["register_qc_records"]["crystal_ref_1jk8_14aa"]["peptide_reagent_lot_id"] = "REAGENT_1JK8_LOT01"
        for row in c_1jk8_valid["comp2_comparators_screened"]:
            row["register_control_screens"]["crystal_ref_1jk8_14aa"] = {
                "screened": True,
                "peptide_sequence": "LVEALYLVCGERGG",
                "peptide_reagent_lot_id": "REAGENT_1JK8_LOT01",
                "replicates_n": 3,
                "expression_batch_ids": list(row["expression_batch_ids"]),
                "evidence_record_id": f"SPR-COMP-{row['comparator_id']}-1JK8",
            }
        assert ev(c_1jk8_valid)["verdict"] == "PASS"

        c_1jk8_badseq = copy.deepcopy(c_1jk8_valid)
        c_1jk8_badseq["comp2_comparators_screened"][0]["register_control_screens"]["crystal_ref_1jk8_14aa"]["peptide_sequence"] = "SHLVEALYLVCGER"
        assert ev(c_1jk8_badseq)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        c_1jk8_noqc = copy.deepcopy(c_1jk8_valid)
        c_1jk8_noqc["register_qc_records"]["crystal_ref_1jk8_14aa"] = None
        assert ev(c_1jk8_noqc)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

        # 2f. Independent qualified SPR FAIL preserved alongside WT15-only comparators
        c_wt_only_spr = copy.deepcopy(c_wt_only)
        c_wt_only_spr["on_target_analytes"][3].update(ic50_l95_nm=650.0, ic50_u95_nm=800.0)
        r_wt_only_spr = ev(c_wt_only_spr)
        assert r_wt_only_spr["verdict"] == "FAIL"
        assert r_wt_only_spr["derived_summary"]["failure_domain"] == "INDEPENDENT_NON_DONOR_SPR"
        assert r_wt_only_spr["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

    # 2. Minor Note #1 (IIP-0044): Sequence-derived IUPAC elemental average molecular weights
    leads_res = v39.verify_fasta_file(
        ROOT / "data" / "constructs" / "openislet_cleanroom_v1_3_all_leads.fasta",
        v39.EXPECTED_ALL_LEADS_FASTA_SHA256,
        v39.EXPECTED_ALL_LEADS_SPECS,
    )
    seq_by_hdr = leads_res["sequences"]
    assert seq_by_hdr["IsletSHIELD_QF09_pI2"]["unmodified_average_mw_kda"] == 6.76672
    assert seq_by_hdr["IsletSHIELD_QF09_pI2"]["unmodified_average_mw_kda_2dp"] == 6.77
    assert seq_by_hdr["IsletSHIELD_Comp2_T006"]["unmodified_average_mw_kda"] == 6.49247
    assert seq_by_hdr["IsletSHIELD_Comp2_T006"]["unmodified_average_mw_kda_2dp"] == 6.49

    rec39 = json.loads(
        (ROOT / "data" / "extracted" / "iip0044_foundry_v1_3_biologics_verification_v0.8.0.json").read_text(encoding="utf-8")
    )
    mw_blk = rec39["fasta_verification"]["sequence_derived_shield_lead_masses_kda"]
    assert mw_blk["matches_side_contract_masses"] is True
    assert mw_blk["IsletSHIELD_QF09_pI2"]["unmodified_average_mw_kda"] == 6.76672
    assert mw_blk["IsletSHIELD_QF09_pI2"]["unmodified_average_mw_kda_2dp"] == 6.77
    assert mw_blk["IsletSHIELD_Comp2_T006"]["unmodified_average_mw_kda"] == 6.49247
    assert mw_blk["IsletSHIELD_Comp2_T006"]["unmodified_average_mw_kda_2dp"] == 6.49

    # 3. Minor Note #1 (IIP-0042): Portable cross-build verification (--check-portable & portable_payload_sha256)
    help_proc = subprocess.run(
        [sys.executable, "-B", str(v37_path), "--help"],
        cwd=str(ROOT),
        env=_clean_env(),
        capture_output=True,
        text=True,
        check=True,
    )
    assert "--check-portable" in help_proc.stdout
    doc37_txt = (ROOT / "docs" / "GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8")
    assert "--check-portable" in doc37_txt and "portable_payload_sha256" in doc37_txt

    rec37 = v37.run_all(ROOT, standalone=True)
    assert isinstance(rec37["portable_payload_sha256"], str) and len(rec37["portable_payload_sha256"]) == 64
    assert rec37["runtime_environment"]["portable_comparison_ignored_fields"] == [
        "runtime_environment.python_version",
        "portable_payload_sha256",
    ]
    assert rec37["runtime_environment"]["portable_check_cli_flag"] == "--check-portable"

    rec_mut_pyver = copy.deepcopy(rec37)
    rec_mut_pyver["runtime_environment"]["python_version"] = "3.12.12 (main, Feb 12 2026, 00:42:34) [Clang 21.1.4 ]"
    p_mut_pyver = tmp_path / "v37_other_build.json"
    p_mut_pyver.write_text(json.dumps(rec_mut_pyver, indent=2) + "\n", encoding="utf-8")
    assert v37.verify_portable_receipt_file(p_mut_pyver, rec37) == rec37["portable_payload_sha256"]

    # Fail-closed checks on missing file, semantic tamper, python_version_info tamper, embedded SHA tamper, non-str pyver
    with pytest.raises(FileNotFoundError):
        v37.verify_portable_receipt_file(tmp_path / "does_not_exist.json", rec37)

    for mutate_fn in (
        lambda d: d.__setitem__("live_headline_delta_pp_today", 0.01),
        lambda d: d["runtime_environment"].__setitem__("python_version_info", [3, 12, 11]),
        lambda d: d.__setitem__("portable_payload_sha256", "0" * 64),
        lambda d: d["runtime_environment"].__setitem__("python_version", None),
    ):
        bad_d = copy.deepcopy(rec_mut_pyver)
        mutate_fn(bad_d)
        p_bad = tmp_path / "v37_bad_portable.json"
        p_bad.write_text(json.dumps(bad_d, indent=2) + "\n", encoding="utf-8")
        with pytest.raises(RuntimeError):
            v37.verify_portable_receipt_file(p_bad, rec37)

    # 4. Subprocess check under BOTH -B and -O -B (zero bare asserts in probe!)
    r15_probe = (
        "import copy, importlib.util, pathlib\n"
        "root = pathlib.Path(r'" + str(ROOT) + "')\n"
        "def load(rel, nm):\n"
        "    sp = importlib.util.spec_from_file_location(nm, root / rel)\n"
        "    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m\n"
        "v37 = load('scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py', 'v37')\n"
        "v39 = load('scripts/verify_iip0044_foundry_v1_3_biologics.py', 'v39')\n"
        "for mod in (v37, v39):\n"
        "    b = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)\n"
        "    if mod.evaluate_gate30_shield_spr(b)['verdict'] != 'PASS':\n"
        "        raise RuntimeError('Baseline PASS failed')\n"
        "    c1 = copy.deepcopy(b)\n"
        "    c1['sec_mals_dls_monomer_coformulation']['expression_batch_ids'] = ['BATCH_ECOLI_01', 'BATCH_ECOLI_02', 'BATCH_ECOLI_03']\n"
        "    c1['tcell_blockade_and_apc_cytotoxicity_donors'][3]['apc_cytotoxicity_k_obs'] = 20\n"
        "    r1 = mod.evaluate_gate30_shield_spr(c1)\n"
        "    if r1['verdict'] != 'HOLD_INVALID_OR_MISSING_INPUT' or r1['derived_summary']['failure_domain'] is not None or any(x.startswith('[FAIL]') for x in r1['reasons']):\n"
        "        raise RuntimeError(f'R15-B1 failed: {r1}')\n"
        "    c2 = copy.deepcopy(b)\n"
        "    for row in c2['comp2_comparators_screened']:\n"
        "        row['register_control_screens'].pop('engineered_6dfx_p8e9e_12aa')\n"
        "    r2 = mod.evaluate_gate30_shield_spr(c2)\n"
        "    if r2['verdict'] != 'HOLD_INVALID_OR_MISSING_INPUT' or r2['derived_summary']['comparator_mandatory_register_coverage_verified'] is not False:\n"
        "        raise RuntimeError(f'R15-B2 failed: {r2}')\n"
        "rec37_sub = v37.run_all(root, standalone=True)\n"
        "print('R15_SUBPROC_OK', rec37_sub['portable_payload_sha256'])\n"
    )
    assert sum(1 for _node in _ast.walk(_ast.parse(r15_probe)) if isinstance(_node, _ast.Assert)) == 0
    shas: list[str] = []
    for flags in (["-B"], ["-O", "-B"]):
        proc = subprocess.run(
            [sys.executable, *flags, "-c", r15_probe],
            cwd=str(ROOT),
            env=_clean_env(),
            capture_output=True,
            text=True,
            check=True,
        )
        assert "R15_SUBPROC_OK" in proc.stdout
        toks = [ln for ln in proc.stdout.splitlines() if ln.startswith("R15_SUBPROC_OK")]
        assert len(toks) == 1
        shas.append(toks[0].split()[1])
    assert shas[0] == shas[1] == rec37["portable_payload_sha256"]


def test_20_r16_mixture_shared_batch_fixed_n_and_xreact_ratio_closure(tmp_path: Path) -> None:
    """Round-16 co-aligned closure across ALL 4 blockers + 4 minor notes (IIP-0042 + IIP-0044):
      1. IIP-0042 Blocker #1: Uncapped paired ratios (100 * ATG / IgG) across HLA-E (point + 1..15 & 0..50 AUCs),
         CD47 AUCs, and SC-islet / iEC viability AUCs (Sol's 6-donor reproducer: 5 at 90/100 + 1 at 100/80 ->
         [90,90,90,90,90,125] -> L95_t = 80.8383% < 85.0% -> HOLD stating 85.0% paired lower-bound criterion).
      2. IIP-0042 Minor #1: Adjudicable same-run Fab maxima exclude withheld cross-run Fab rows (c3d stays 1.8%,
         withheld_cross_run_fab_maxima reports 4.0%, linked_fab2_deconvolution_reconciled=False).
      3. Shared Blocker #1 (IIP-0044 B1 + IIP-0042 B2): Per-mixture physical SEC-MALS/DLS co-formulation binding
         (qualified_coformulation_mixtures + donor cocktail_mixture_id); swapped Comp2 lots fail closed to
         HOLD_INVALID_OR_MISSING_INPUT with 0 donor credit & INELIGIBLE Track-B even with 20/60 cytotoxicity,
         preserving independent valid SPR FAIL.
      4. Shared Blocker #2 (IIP-0044 B2 + IIP-0042 B3): Mandatory non-empty shared comparator expression-batch
         intersection across BOTH WT15 and 6DFX on all 6 comparators before granting complete-comparator credit
         or Track-B candidacy, preserving independent valid SPR FAIL.
      5. Shared Blocker #3 (IIP-0044 B3 + IIP-0042 B4): Fixed per-donor sample size N & single-look horizon
         (planned_analysis_looks == 1, single_look_fixed_horizon_plan_locked == True) cryptographically locked
         inside roster_sha256; reusing the same digest at 17/170 after committing N=66 fails closed
         (HOLD_INVALID_OR_MISSING_INPUT, authorization_grade_fwer_bound_valid=False, 0 [FAIL] reasons).
      6. IIP-0044 Minor #1: Raw-byte --check comparison rejects LF-to-CRLF receipt conversion in -B and -O -B.
      7. IIP-0044 Minor #2: Tier-1 summary JSON retires stale max(3, planned, submitted) fallback prose for
         len(roster_donor_ids) + fixed-N / single-look plan custody boundary.
      8. IIP-0044 Minor #3: Optional non-null 1JK8 peptide_reagent_lot_id validated strictly whenever present
         (rejecting 17, None, True, '', padded, or reused WT15 lot while keeping 1JK8 omitted / null optional).
    """
    import ast as _ast

    v37_path = ROOT / "scripts" / "verify_iip0042_master_multilayer_portfolio_crosswalk.py"
    v39_path = ROOT / "scripts" / "verify_iip0044_foundry_v1_3_biologics.py"
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r16_mod")
    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r16_mod")

    # 0. Exact 0 ast.Assert, 77/77 identical shared AST symbols, 96/96 SHIELD + 67/67 XREACT self-tests
    for p in (v37_path, v39_path):
        tree = _ast.parse(p.read_text(encoding="utf-8"))
        assert sum(1 for n in _ast.walk(tree) if isinstance(n, _ast.Assert)) == 0

    def _shared_ast(path: Path) -> dict[str, str]:
        src = path.read_text(encoding="utf-8")
        tree = _ast.parse(src)
        out: dict[str, str] = {}
        named = {
            "build_valid_shield_spr_observation",
            "evaluate_gate30_shield_spr",
            "run_gate30_shield_spr_decision_table_self_tests",
            "_EXACT_DECIMAL_PRESERVED_JSON_KEYS",
            "_parse_strict_finite_float",
            "_parse_strict_finite_int",
            "_coerce_non_dict_decimals_to_float",
        }
        for node in tree.body:
            if isinstance(node, _ast.FunctionDef):
                nm = node.name
            elif isinstance(node, _ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], _ast.Name):
                nm = node.targets[0].id
            elif isinstance(node, _ast.AnnAssign) and isinstance(node.target, _ast.Name):
                nm = node.target.id
            else:
                continue
            if nm.startswith(("_shield", "_SHIELD", "_clopper")) or nm in named:
                out[nm] = _ast.get_source_segment(src, node) or ""
        return out

    s37, s39 = _shared_ast(v37_path), _shared_ast(v39_path)
    assert len(s37) == 77 and s37 == s39

    st37 = v37.run_gate30_shield_spr_decision_table_self_tests()
    st39 = v39.run_gate30_shield_spr_decision_table_self_tests()
    assert st37 == st39 and st37["total_cases"] == 104 and st37["all_passed"] is True
    xr37 = v37.run_gate30_atg_xreact_decision_table_self_tests()
    assert xr37["total_cases"] == 74 and xr37["all_passed"] is True

    # 1. IIP-0042 Blocker #1: Sol's exact 6-donor HLA-E uncapped paired ratio reproducer (5 at 90/100 + 1 at 100/80)
    ctrl_xr = v37.build_valid_xreact_controls()
    lot_b_xr = v37.build_valid_xreact_lot("LOT-B")
    donors_xr = sorted({r["donor_id"] for r in lot_b_xr["observations"]})
    for rec in lot_b_xr["observations"]:
        if rec["stratum"] == "sc_islet_cd64t_null":
            if rec["donor_id"] == donors_xr[-1]:
                rec["hla_e_binding_retention_pct"] = 100.0
                rec["matched_rabbit_igg"]["hla_e_binding_retention_pct"] = 80.0
            else:
                rec["hla_e_binding_retention_pct"] = 90.0
                rec["matched_rabbit_igg"]["hla_e_binding_retention_pct"] = 100.0
    r_xr_b1 = v37.evaluate_gate30_atg_xreact({"controls": ctrl_xr, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_b_xr]})
    assert r_xr_b1["verdict"] == "HOLD"
    assert r_xr_b1["uncapped_paired_ratios_enforced"] is True
    ep_b1 = r_xr_b1["per_lot_verdicts"]["LOT-B"]["endpoints"]
    for dose_pt in (1, 5, 15):
        pr = ep_b1["XREACT_HLA_E_BINDING_RETENTION"][f"sc_islet_cd64t_null@{dose_pt}"]["paired_atg_over_igg_pct"]
        assert pr["verdict"] == "HOLD" and abs(pr["l95_t"] - 80.8383) < 1e-4
    for auc_k in ("hla_e_auc_1_15@sc_islet_cd64t_null", "hla_e_auc_0_50@sc_islet_cd64t_null"):
        ar = ep_b1["XREACT_PER_DONOR_DOSE_AUC_VS_MATCHED_IGG"][auc_k]["paired_atg_over_igg_auc"]
        assert ar["verdict"] == "HOLD" and abs(ar["l95_t"] - 80.8383) < 1e-4
    assert any("85.0% paired lower-bound criterion" in rs for rs in r_xr_b1["reasons"])

    # 2. IIP-0042 Minor #1: Separated adjudicable vs withheld cross-run Fab maxima + reconciled=False
    lot_b_fab = v37.build_valid_xreact_lot("LOT-B")
    lot_b_fab["lot_positive_controls"] = [
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_PLATE_01", "cd3_pos_ctrl_pct": 94.0, "b6h12_pos_ctrl_pct": 95.0},
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_FAB_02", "cd3_pos_ctrl_pct": 94.0, "b6h12_pos_ctrl_pct": 95.0},
    ]
    for rec in lot_b_fab["observations"]:
        if rec["stratum"] == "sc_islet_cd64t_null" and rec["dose_ug_ml"] == 15.0:
            rec["fab2_deconvolution"]["plate_or_run_id"] = "RUN_LOT-B_FAB_02"
            rec["fab2_deconvolution"]["fab2_c3d_pct"] = 4.0
    ctrl_fab4 = copy.deepcopy(ctrl_xr)
    ctrl_fab4["fab2_vs_intact_igg_deconvolution"]["direct_fab_c3d_max_pct"] = 4.0
    r_fab_m1 = v37.evaluate_gate30_atg_xreact({"controls": ctrl_fab4, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_b_fab]})
    assert r_fab_m1["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert not any(rs.startswith("[FAIL]") for rs in r_fab_m1["reasons"])
    assert r_fab_m1["derived_direct_fab_maxima_pct"]["direct_fab_c3d_max_pct"] == 1.8
    assert r_fab_m1["withheld_cross_run_fab_maxima"]["direct_fab_c3d_max_pct"] == 4.0
    assert r_fab_m1["withheld_cross_run_fab_rows_count"] == 6
    assert r_fab_m1["linked_fab2_deconvolution_reconciled"] is False

    # 3, 4, 5, 8. Shared SHIELD Blockers #1, #2, #3 + Minor #3 across BOTH v37 and v39
    for mod in (v37, v39):
        ev = mod.evaluate_gate30_shield_spr

        # Shared Blocker #1: Per-mixture physical co-formulation binding (swapped Comp2 lots fail closed!)
        c_sep = mod.build_valid_shield_spr_observation(n_eff_per_donor=60, separate_comp1_comp2_batches=True)
        r_sep = ev(c_sep)
        assert r_sep["verdict"] == "PASS" and r_sep["derived_summary"]["valid_donors_count"] == 9
        assert r_sep["derived_summary"]["sec_mals_dls"]["qualified_coformulation_mixtures_count"] == 9

        c_cross = copy.deepcopy(c_sep)
        c_cross["tcell_blockade_and_apc_cytotoxicity_donors"][0]["expression_batch_ids"] = ["BATCH_C1_01", "BATCH_C2_02"]
        c_cross["tcell_blockade_and_apc_cytotoxicity_donors"][1]["expression_batch_ids"] = ["BATCH_C1_02", "BATCH_C2_01"]
        r_cross = ev(c_cross)
        assert r_cross["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_cross["derived_summary"]["valid_donors_count"] == 7
        assert not any(rs.startswith("[FAIL]") for rs in r_cross["reasons"])
        assert r_cross["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        c_cross_20 = copy.deepcopy(c_cross)
        c_cross_20["tcell_blockade_and_apc_cytotoxicity_donors"][0]["apc_cytotoxicity_k_obs"] = 20
        r_cross_20 = ev(c_cross_20)
        assert r_cross_20["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_cross_20["derived_summary"]["failure_domain"] is None
        assert r_cross_20["derived_summary"]["valid_donors_count"] == 7
        assert not any(rs.startswith("[FAIL]") for rs in r_cross_20["reasons"])
        assert r_cross_20["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        c_cross_spr = copy.deepcopy(c_cross_20)
        c_cross_spr["on_target_analytes"][0].update(ic50_l95_nm=650.0, ic50_u95_nm=800.0)
        r_cross_spr = ev(c_cross_spr)
        assert r_cross_spr["verdict"] == "FAIL"
        assert r_cross_spr["derived_summary"]["failure_domain"] == "INDEPENDENT_NON_DONOR_SPR"
        assert r_cross_spr["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        # Shared Blocker #2: Mandatory shared comparator expression batch across BOTH WT15 and 6DFX
        c_disj = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        for bi in range(4, 7):
            c_disj["register_qc_records"]["expression_batch_ids"].append(f"BATCH_ECOLI_{bi:02d}")
        for cp in c_disj["comp2_comparators_screened"]:
            cid_k = cp["comparator_id"]
            if cid_k == "IsletSHIELD_Comp2_T006":
                b_wt = ["BATCH_ECOLI_01", "BATCH_ECOLI_02", "BATCH_ECOLI_03"]
                b_6d = ["BATCH_ECOLI_04", "BATCH_ECOLI_05", "BATCH_ECOLI_06"]
                cp["expression_batch_ids"] = b_wt + b_6d
                cp["register_control_screens"]["native_wt_insb9_23_15aa"]["expression_batch_ids"] = b_wt
                cp["register_control_screens"]["engineered_6dfx_p8e9e_12aa"]["expression_batch_ids"] = b_6d
            else:
                b_wt_id = f"BATCH_COMP_{cid_k}"
                b_6d_id = f"BATCH_COMP_{cid_k}_6DFX_ONLY"
                c_disj["expression_batches"].append({"batch_id": b_6d_id, "construct_ids": [cid_k], "qc_passed": True})
                cp["expression_batch_ids"] = [b_wt_id, b_6d_id]
                cp["register_control_screens"]["native_wt_insb9_23_15aa"]["expression_batch_ids"] = [b_wt_id]
                cp["register_control_screens"]["engineered_6dfx_p8e9e_12aa"]["expression_batch_ids"] = [b_6d_id]
        r_disj = ev(c_disj)
        assert r_disj["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_disj["derived_summary"]["comparator_wt15_and_6dfx_verified_count"] == 0
        assert r_disj["derived_summary"]["comparator_mandatory_register_coverage_verified"] is False
        assert r_disj["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        c_disj_c2 = copy.deepcopy(c_disj)
        c_disj_c2["on_target_analytes"][3].update(ic50_l95_nm=650.0, ic50_u95_nm=800.0)
        r_disj_c2 = ev(c_disj_c2)
        assert r_disj_c2["verdict"] == "FAIL"
        assert r_disj_c2["derived_summary"]["failure_domain"] == "INDEPENDENT_NON_DONOR_SPR"
        assert r_disj_c2["derived_summary"]["comparator_wt15_and_6dfx_verified_count"] == 0
        assert r_disj_c2["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        # Shared Blocker #3: Fixed per-donor N & single-look locked inside roster_sha256
        c_l1 = mod.build_valid_shield_spr_observation(n_eff_per_donor=66, donor_k_obs=(9,) + (0,) * 8)
        r_l1 = ev(c_l1)
        assert r_l1["verdict"] == "FAIL"
        assert r_l1["derived_summary"]["authorization_grade_fwer_bound_valid"] is True
        assert r_l1["derived_summary"]["failure_domain"] == "ROSTERED_DONOR_COHORT"

        c_l2 = copy.deepcopy(c_l1)
        d0_l2 = c_l2["tcell_blockade_and_apc_cytotoxicity_donors"][0]
        d0_l2.update(apc_cytotoxicity_k_obs=17, apc_cytotoxicity_n_eff=170, raw_independent_units_n=170)
        d0_l2["gy018_independence_justification"]["predeclared_per_donor_unit_count_n"] = 170
        r_l2 = ev(c_l2)
        assert r_l2["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_l2["derived_summary"]["authorization_grade_fwer_bound_valid"] is False
        assert r_l2["derived_summary"]["failure_domain"] is None
        assert r_l2["derived_summary"]["roster_sample_size_plan_mismatched_donors"] == ["T1D_DONOR_01"]
        assert not any(rs.startswith("[FAIL]") for rs in r_l2["reasons"])
        assert r_l2["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        c_l2_tamp = copy.deepcopy(c_l2)
        c_l2_tamp["preregistered_donor_family_roster"]["predeclared_per_donor_unit_count_n"] = 170
        r_l2_tamp = ev(c_l2_tamp)
        assert r_l2_tamp["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_l2_tamp["derived_summary"]["preregistered_donor_roster_verified"] is False
        assert r_l2_tamp["derived_summary"]["authorization_grade_fwer_bound_valid"] is False

        c_mlook = copy.deepcopy(c_l1)
        c_mlook["preregistered_donor_family_roster"] = mod._shield_build_preregistered_roster(
            [f"T1D_DONOR_{i:02d}" for i in range(1, 10)],
            predeclared_per_donor_unit_count_n=66,
            planned_analysis_looks=2,
            single_look_fixed_horizon_plan_locked=True,
        )
        r_mlook = ev(c_mlook)
        assert r_mlook["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_mlook["derived_summary"]["authorization_grade_fwer_bound_valid"] is False
        assert not any(rs.startswith("[FAIL]") for rs in r_mlook["reasons"])

        # IIP-0044 Minor #3: Optional non-null 1JK8 peptide_reagent_lot_id strict validation
        for bad_lot in (17, None, True, "", " REAGENT_1JK8 ", "REAGENT_WT15_INSB9_23_LOT01"):
            c_1k_bad = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
            c_1k_bad["register_qc_records"]["crystal_ref_1jk8_14aa"]["peptide_reagent_lot_id"] = bad_lot
            r_1k_bad = ev(c_1k_bad)
            assert r_1k_bad["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        c_1k_ok = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        c_1k_ok["register_qc_records"]["crystal_ref_1jk8_14aa"]["peptide_reagent_lot_id"] = "REAGENT_1JK8_14AA_LOT01"
        assert ev(c_1k_ok)["verdict"] == "PASS"

    # 6. IIP-0044 Minor #1: Raw-byte --check rejects LF -> CRLF conversion in BOTH -B and -O -B!
    sealed_receipt = ROOT / "data" / "extracted" / "iip0044_foundry_v1_3_biologics_verification_v0.8.0.json"
    lf_bytes = sealed_receipt.read_bytes()
    assert b"\r\n" not in lf_bytes
    crlf_bytes = lf_bytes.replace(b"\n", b"\r\n")
    crlf_path = tmp_path / "receipt_crlf.json"
    crlf_path.write_bytes(crlf_bytes)
    crlf_sha = hashlib.sha256(crlf_bytes).hexdigest()
    for flags in (["-B"], ["-O", "-B"]):
        proc_ok = subprocess.run(
            [sys.executable, *flags, str(v39_path), "--installed-check", "--check", "--repo-root", str(ROOT)],
            cwd=str(ROOT),
            env=_clean_env(),
            capture_output=True,
            text=True,
            check=True,
        )
        assert "PASS (--check byte-exact)" in proc_ok.stdout
        proc_crlf = subprocess.run(
            [
                sys.executable,
                *flags,
                str(v39_path),
                "--installed-check",
                "--check",
                "--repo-root",
                str(ROOT),
                "--output",
                str(crlf_path),
            ],
            cwd=str(ROOT),
            env=_clean_env(),
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc_crlf.returncode != 0
        assert crlf_sha in (proc_crlf.stdout + proc_crlf.stderr)

    # 7. IIP-0044 Minor #2: Tier-1 summary retires stale fallback denominator prose
    t1_txt = (ROOT / "data" / "extracted" / "iip0044_tier1_metrics_cleanroom_summary_v0.8.0.json").read_text(encoding="utf-8")
    assert "max(3, planned_t1d_donor_family_n or 0, submitted_donor_records_n)" not in t1_txt
    assert "len(roster_donor_ids)" in t1_txt
    assert "planned_analysis_looks == 1" in t1_txt

    # 9. Zero-assert subprocess verification under BOTH -B and -O -B
    r16_probe = (
        "import copy, importlib.util, pathlib\n"
        "root = pathlib.Path(r'" + str(ROOT) + "')\n"
        "def load(rel, nm):\n"
        "    sp = importlib.util.spec_from_file_location(nm, root / rel)\n"
        "    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m\n"
        "v37 = load('scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py', 'v37')\n"
        "v39 = load('scripts/verify_iip0044_foundry_v1_3_biologics.py', 'v39')\n"
        "xr = v37.run_gate30_atg_xreact_decision_table_self_tests()\n"
        "if not (xr['all_passed'] is True and xr['total_cases'] == 74):\n"
        "    raise RuntimeError(f'XREACT self-tests failed: {xr}')\n"
        "for mod in (v37, v39):\n"
        "    st = mod.run_gate30_shield_spr_decision_table_self_tests()\n"
        "    if not (st['all_passed'] is True and st['total_cases'] == 104):\n"
        "        raise RuntimeError(f'SHIELD self-tests failed: {st}')\n"
        "print('R16_SUBPROC_OK')\n"
    )
    assert sum(1 for n in _ast.walk(_ast.parse(r16_probe)) if isinstance(n, _ast.Assert)) == 0
    for flags in (["-B"], ["-O", "-B"]):
        proc = subprocess.run(
            [sys.executable, *flags, "-c", r16_probe],
            cwd=str(ROOT),
            env=_clean_env(),
            capture_output=True,
            text=True,
            check=True,
        )
        assert "R16_SUBPROC_OK" in proc.stdout


def test_21_r16_final_blocker_and_minor_closure(tmp_path: Path) -> None:
    """Round-16 final blocker & minor closure across IIP-0042 and IIP-0044:
      1. IIP-0042 B1: Rejected/unlinked/wrong-donor/cross-run Fab rows NEVER quarantine a qualified
         primary XREACT failure (5-way regression matrix: same-run agree FAIL, same-run discord HOLD,
         missing linkage FAIL, wrong-donor FAIL, cross-run FAIL).
      2. IIP-0042 M1: Invalid-vehicle Fab rows (e.g., 6.0% Fab C3d at dose 0.0) are excluded from
         derived_direct_fab_maxima_pct, disclosed separately in invalid_vehicle_fab_maxima_pct, and
         set linked_fab2_deconvolution_reconciled=False.
      3. IIP-0042 M3: data/extracted/33632742.json carries nct_id='NCT01106157' and verifier enforces it.
      4. Shared B1 (IIP-0044 + IIP-0042): Fixed-horizon predeclared N check runs across ALL raw submitted
         rostered donor rows BEFORE duplicate-donor exclusion ([60,70], [70,60], [60,60], and [60,70]+SPR FAIL).
      5. IIP-0044 M1: Receipt scopes cocktail_mixture_id + component lot pair to donor cocktail rows while
         single-component SPR rows use component-level lot qualification.
      6. IIP-0044 M2: Closed per-mixture SEC-MALS/DLS schema supports validated optional 1:1 molar ratio
         laboratory-attestation metadata identically in both verifiers.
      7. IIP-0042 M2: GATE-30 protocol doc self-test counts match exact 73 XREACT / 101 SHIELD counts.
    """
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r16f_mod")
    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r16f_mod")

    # 1. XREACT 5-way rejected-Fab-linkage vs qualified 12% C3d primary FAIL matrix
    ctrl = v37.build_valid_xreact_controls()
    lot_agree = v37.build_valid_xreact_lot("LOT-B")
    for rec in lot_agree["observations"]:
        if rec["stratum"] == "sc_islet_cd64t_null" and rec["dose_ug_ml"] == 15.0:
            rec["c3d_pct"] = 12.0
            rec["fab2_deconvolution"]["intact_igg_c3d_pct"] = 12.0
    r_agree = v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_agree]})
    assert r_agree["verdict"] == "FAIL"
    assert r_agree["rejected_fab_linkage_excluded_from_primary_quarantine"] is True

    lot_disc = copy.deepcopy(lot_agree)
    for rec in lot_disc["observations"]:
        if rec["stratum"] == "sc_islet_cd64t_null" and rec["dose_ug_ml"] == 15.0:
            rec["fab2_deconvolution"]["intact_igg_c3d_pct"] = 1.2
    r_disc = v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_disc]})
    assert r_disc["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert not any(rs.startswith("[FAIL]") for rs in r_disc["reasons"])
    assert r_disc["per_lot_verdicts"]["LOT-B"]["linked_endpoint_conflicts_quarantined"] == 6

    lot_miss = copy.deepcopy(lot_disc)
    for rec in lot_miss["observations"]:
        if rec["stratum"] == "sc_islet_cd64t_null" and rec["dose_ug_ml"] == 15.0:
            rec["fab2_deconvolution"].pop("lot_id", None)
            rec["fab2_deconvolution"].pop("donor_id", None)
    r_miss = v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_miss]})
    assert r_miss["verdict"] == "FAIL"
    assert r_miss["per_lot_verdicts"]["LOT-B"]["linked_endpoint_conflicts_quarantined"] == 0

    lot_wrong = copy.deepcopy(lot_disc)
    for rec in lot_wrong["observations"]:
        if rec["stratum"] == "sc_islet_cd64t_null" and rec["dose_ug_ml"] == 15.0:
            rec["fab2_deconvolution"]["donor_id"] = "WRONG_DONOR_99"
    r_wrong = v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_wrong]})
    assert r_wrong["verdict"] == "FAIL"
    assert r_wrong["per_lot_verdicts"]["LOT-B"]["linked_endpoint_conflicts_quarantined"] == 0

    lot_xrun = copy.deepcopy(lot_disc)
    lot_xrun["lot_positive_controls"] = [
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_PLATE_01", "cd3_pos_ctrl_pct": 94.0, "b6h12_pos_ctrl_pct": 95.0},
        {"lot_id": "LOT-B", "plate_or_run_id": "RUN_LOT-B_FAB_02", "cd3_pos_ctrl_pct": 94.0, "b6h12_pos_ctrl_pct": 95.0},
    ]
    for rec in lot_xrun["observations"]:
        if rec["stratum"] == "sc_islet_cd64t_null" and rec["dose_ug_ml"] == 15.0:
            rec["fab2_deconvolution"]["plate_or_run_id"] = "RUN_LOT-B_FAB_02"
    r_xrun = v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_xrun]})
    assert r_xrun["verdict"] == "FAIL"
    assert r_xrun["per_lot_verdicts"]["LOT-B"]["linked_endpoint_conflicts_quarantined"] == 0

    # 2. XREACT M1: 6.0% Fab C3d vehicle row excluded from derived_direct_fab_maxima_pct
    lot_veh6 = v37.build_valid_xreact_lot("LOT-B")
    first_did = sorted({rec["donor_id"] for rec in lot_veh6["observations"]})[0]
    for rec in lot_veh6["observations"]:
        if rec["stratum"] == "sc_islet_cd64t_null" and rec["donor_id"] == first_did and rec["dose_ug_ml"] == 0.0:
            rec["fab2_deconvolution"]["fab2_c3d_pct"] = 6.0
    ctrl6 = copy.deepcopy(ctrl)
    ctrl6["fab2_vs_intact_igg_deconvolution"]["direct_fab_c3d_max_pct"] = 6.0
    r_veh6 = v37.evaluate_gate30_atg_xreact({"controls": ctrl6, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_veh6]})
    assert r_veh6["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert not any(rs.startswith("[FAIL]") for rs in r_veh6["reasons"])
    assert r_veh6["derived_direct_fab_maxima_pct"]["direct_fab_c3d_max_pct"] == 1.8
    assert r_veh6["invalid_vehicle_fab_maxima_pct"]["direct_fab_c3d_max_pct"] == 6.0
    assert r_veh6["withheld_invalid_vehicle_fab_rows_count"] == 5
    assert r_veh6["linked_fab2_deconvolution_reconciled"] is False

    # 3. IIP-0042 M3: 33632742.json NCT01106157 backfill & strict enforcement
    rec_33632742 = json.loads((ROOT / "data" / "extracted" / "33632742.json").read_text(encoding="utf-8"))
    assert rec_33632742["study_metadata"]["nct_id"] == "NCT01106157"
    cur_33632742_p = ROOT / "data" / "curated" / "33632742.json"
    if cur_33632742_p.is_file():
        cur_33632742 = json.loads(cur_33632742_p.read_text(encoding="utf-8"))
        assert cur_33632742["study_metadata"]["nct_id"] == "NCT01106157"

    # 4 & 6. Shared SHIELD B1 (pre-dedup raw-row fixed-N check) + 0039 M2 (per-mixture 1:1 attestation) on BOTH v37 & v39
    for mod in (v37, v39):
        ev = mod.evaluate_gate30_shield_spr
        c_base = mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(0, 10, 0, 0, 0, 0, 0, 0, 0))
        d70 = copy.deepcopy(c_base["tcell_blockade_and_apc_cytotoxicity_donors"][0])
        d70["raw_independent_units_n"] = 70
        d70["apc_cytotoxicity_n_eff"] = 70
        d70["gy018_independence_justification"]["predeclared_per_donor_unit_count_n"] = 70

        c_60_70 = copy.deepcopy(c_base)
        c_60_70["tcell_blockade_and_apc_cytotoxicity_donors"].append(copy.deepcopy(d70))
        r_60_70 = ev(c_60_70)
        assert r_60_70["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_60_70["derived_summary"]["roster_sample_size_plan_mismatched_donors"] == ["T1D_DONOR_01"]
        assert r_60_70["derived_summary"]["authorization_grade_fwer_bound_valid"] is False
        assert r_60_70["derived_summary"]["failure_domain"] is None
        assert not any(rs.startswith("[FAIL]") for rs in r_60_70["reasons"])

        c_70_60 = copy.deepcopy(c_base)
        c_70_60["tcell_blockade_and_apc_cytotoxicity_donors"].insert(0, copy.deepcopy(d70))
        r_70_60 = ev(c_70_60)
        assert r_70_60["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_70_60["derived_summary"]["roster_sample_size_plan_mismatched_donors"] == ["T1D_DONOR_01"]
        assert r_70_60["derived_summary"]["authorization_grade_fwer_bound_valid"] is False
        assert r_70_60["derived_summary"]["failure_domain"] is None

        c_60_60 = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        d60_k15 = copy.deepcopy(c_60_60["tcell_blockade_and_apc_cytotoxicity_donors"][0])
        d60_k15["apc_cytotoxicity_k_obs"] = 15
        c_60_60["tcell_blockade_and_apc_cytotoxicity_donors"].append(d60_k15)
        r_60_60 = ev(c_60_60)
        assert r_60_60["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert r_60_60["derived_summary"]["valid_donors_count"] == 8
        assert r_60_60["derived_summary"]["roster_sample_size_plan_mismatched_donors"] == []

        c_60_70_spr = copy.deepcopy(c_60_70)
        c_60_70_spr["on_target_analytes"][0].update(ic50_l95_nm=650.0, ic50_u95_nm=800.0)
        r_60_70_spr = ev(c_60_70_spr)
        assert r_60_70_spr["verdict"] == "FAIL"
        assert r_60_70_spr["derived_summary"]["failure_domain"] == "INDEPENDENT_NON_DONOR_SPR"
        assert r_60_70_spr["derived_summary"]["authorization_grade_fwer_bound_valid"] is False
        assert r_60_70_spr["derived_summary"]["roster_sample_size_plan_mismatched_donors"] == ["T1D_DONOR_01"]

        c_pass_att = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        r_pass_att = ev(c_pass_att)
        assert r_pass_att["verdict"] == "PASS"
        assert r_pass_att["derived_summary"]["sec_mals_dls"]["all_qualified_mixtures_equimolar_1to1_attested"] is True
        assert (
            r_pass_att["derived_summary"]["sec_mals_dls"]["coformulation_1to1_molar_ratio_verification_scope"]
            == "LABORATORY_ATTESTED_NOT_INDEPENDENTLY_MEASURED_BY_SEC_MALS_OR_DLS"
        )
        c_bad_att = copy.deepcopy(c_pass_att)
        c_bad_att["sec_mals_dls_monomer_coformulation"]["qualified_coformulation_mixtures"][0]["equimolar_1to1_molar_ratio_attested"] = False
        assert ev(c_bad_att)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    # 5. IIP-0044 M1: Receipt scopes cocktail_mixture_id to donor cocktail rows, component lots to SPR
    rec39 = json.loads((ROOT / "data" / "extracted" / "iip0044_foundry_v1_3_biologics_verification_v0.8.0.json").read_text(encoding="utf-8"))
    scope_txt = " ".join(rec39["local_vs_upstream_verification_scope"]["locally_verified_in_public_snapshot"])
    assert "requiring every SPR assay AND every rostered donor cocktail row's exact cocktail_mixture_id" not in scope_txt
    assert "requiring single-component SPR rows to use qualified component expression lots AND every rostered donor cocktail row's exact cocktail_mixture_id" in scope_txt

    # 7. IIP-0042 M2: GATE-30 protocol doc self-test counts kept synced to exact 74 XREACT / 104 SHIELD counts
    doc37_txt = (ROOT / "docs" / "GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8")
    assert "`74` XREACT + `104` SHIELD-SPR self-tests" in doc37_txt
    assert "`Gate 30-ATG-XREACT` self-tests [`74` cases]" in doc37_txt
    assert "`Gate 30-SHIELD-SPR` self-tests [`104` cases" in doc37_txt
    assert "`65` XREACT" not in doc37_txt and "`92` SHIELD" not in doc37_txt


def test_22_r17_final_pre_ship_closure(tmp_path: Path) -> None:
    """Round-17 final pre-ship co-aligned closure across ALL 5 blockers + 3 minor notes (IIP-0042 + IIP-0044):
      1. IIP-0042 Blocker #1: Per-endpoint linked Fab vehicle qualification runs strictly BEFORE same-run
         intact-IgG discordance quarantine so an invalid Fab vehicle (fab2_c3d_pct=6.0 or failed Fab vehicle
         positive control) + intact-IgG discordance RETAINS qualified primary C3d FAIL (0 conflicts quarantined),
         while valid Fab vehicle (including when only an unrelated endpoint Fab vehicle like lysis fails) still
         quarantines disputed C3d to HOLD_INVALID_OR_INCOMPLETE_ASSAY (6 conflicts quarantined, 0 [FAIL]).
      2. IIP-0042 Blocker #2. Pin the historical contracts to their generated footer and the live
         Playbook to its exact successor. Both versions have the same authored §4.1.20 body.
      3. IIP-0044 Blocker #1 (co-aligned in v37 & v39): register_qc_records NEVER credits Comp1 or Comp2 SPR
         assay batch counts — 1-batch and 2-batch Comp1 SPR hold (counts 1 & 2) and 1-batch Comp2 SPR holds
         (count 1) even when 3 passing batches appear in register_qc_records, while preserving independent
         qualified fail-first SPR FAIL.
      4. IIP-0044 Blocker #2 (co-aligned in v37 & v39): Pairwise-distinct peptide reagent lot IDs enforced across
         ALL mandatory peptide reagents (HIP11, WT15, 6DFX, plus optional 1JK8 when present) BEFORE dependent
         records receive biological or batch credit (HIP11==WT15, HIP11==6DFX, and 1JK8==HIP11 all hold with 0
         dependent FAIL/batch credit while independent qualified off-target/on-target SPR FAIL is preserved).
      5. IIP-0044 Blocker #3 (co-aligned in v37 & v39 + BOTH side contracts): Within-donor fixed-family
         Bonferroni cytotoxicity FAIL (failure_domain=ROSTERED_DONOR_COHORT, authorization_grade_fwer_bound_valid=True
         under valid fixed-N single-look preregistered roster) is preserved when between-donor
         donor_sampling_and_independence_design is missing, malformed, or valid stratified (while Track-B stays
         INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE and unweighted suppression PASS/FAIL + overall PASS strictly
         require valid SIMPLE_RANDOM_OR_CONSECUTIVE_INDEPENDENT_T1D_COHORT).
      6. Minors: DEC-123 counts updated (104/104, 0 stale 88 or 92/92) + donor material physical lot-pair / 1:1
         laboratory attestation scope + synced side-contract raw & canonical SHA-256 pins + GATE-30 & FOUNDRY-V1-3
         doc counts synced (`74` XREACT / `104` SHIELD-SPR) + 77/77 AST parity + 0 ast.Assert + -B/-O -B parity.
    """
    import ast as _ast

    v37_path = ROOT / "scripts" / "verify_iip0042_master_multilayer_portfolio_crosswalk.py"
    v39_path = ROOT / "scripts" / "verify_iip0044_foundry_v1_3_biologics.py"
    v37 = _load_mod("scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py", "openislet_v37_r17_mod")
    v39 = _load_mod("scripts/verify_iip0044_foundry_v1_3_biologics.py", "openislet_v39_r17_mod")

    # 0. Exact 0 ast.Assert, 77/77 identical shared AST symbols, 74/74 XREACT + 104/104 SHIELD self-tests
    for p in (v37_path, v39_path):
        tree = _ast.parse(p.read_text(encoding="utf-8"))
        assert sum(1 for n in _ast.walk(tree) if isinstance(n, _ast.Assert)) == 0

    def _shared_ast(path: Path) -> dict[str, str]:
        src = path.read_text(encoding="utf-8")
        tree = _ast.parse(src)
        out: dict[str, str] = {}
        named = {
            "build_valid_shield_spr_observation",
            "evaluate_gate30_shield_spr",
            "run_gate30_shield_spr_decision_table_self_tests",
            "_EXACT_DECIMAL_PRESERVED_JSON_KEYS",
            "_parse_strict_finite_float",
            "_parse_strict_finite_int",
            "_coerce_non_dict_decimals_to_float",
        }
        for node in tree.body:
            if isinstance(node, _ast.FunctionDef):
                nm = node.name
            elif isinstance(node, _ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], _ast.Name):
                nm = node.targets[0].id
            elif isinstance(node, _ast.AnnAssign) and isinstance(node.target, _ast.Name):
                nm = node.target.id
            else:
                continue
            if nm.startswith(("_shield", "_SHIELD", "_clopper")) or nm in named:
                out[nm] = _ast.get_source_segment(src, node) or ""
        return out

    s37, s39 = _shared_ast(v37_path), _shared_ast(v39_path)
    assert len(s37) == 77 and s37 == s39

    xr37 = v37.run_gate30_atg_xreact_decision_table_self_tests()
    assert xr37["all_passed"] is True and xr37["total_cases"] == 74
    st37 = v37.run_gate30_shield_spr_decision_table_self_tests()
    st39 = v39.run_gate30_shield_spr_decision_table_self_tests()
    assert st37 == st39 and st37["all_passed"] is True and st37["total_cases"] == 104

    # 1. IIP-0042 Blocker #1: Vehicle-invalid Fab link MUST NOT suppress qualified primary XREACT failure
    ctrl = v37.build_valid_xreact_controls()
    lot_valid_veh = v37.build_valid_xreact_lot("LOT-B")
    for rec in lot_valid_veh["observations"]:
        if rec["stratum"] == "sc_islet_cd64t_null" and rec["dose_ug_ml"] == 15.0:
            rec["c3d_pct"] = 12.0
            rec["fab2_deconvolution"]["intact_igg_c3d_pct"] = 1.2
    r_valid_veh = v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_valid_veh]})
    assert r_valid_veh["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert not any(rs.startswith("[FAIL]") for rs in r_valid_veh["reasons"])
    assert r_valid_veh["per_lot_verdicts"]["LOT-B"]["linked_endpoint_conflicts_quarantined"] == 6

    lot_inv_c3d_veh = copy.deepcopy(lot_valid_veh)
    for rec in lot_inv_c3d_veh["observations"]:
        if rec["stratum"] == "sc_islet_cd64t_null" and rec["dose_ug_ml"] == 0.0:
            rec["fab2_deconvolution"]["fab2_c3d_pct"] = 6.0
    r_inv_c3d_veh = v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_inv_c3d_veh]})
    assert r_inv_c3d_veh["verdict"] == "FAIL"
    assert r_inv_c3d_veh["vehicle_invalid_fab_excluded_from_primary_quarantine"] is True
    assert r_inv_c3d_veh["per_lot_verdicts"]["LOT-B"]["linked_endpoint_conflicts_quarantined"] == 0
    assert r_inv_c3d_veh["per_lot_verdicts"]["LOT-B"]["endpoints"]["XREACT_COMPLEMENT_C3D"]["sc_islet_cd64t_null@15"]["verdict"] == "FAIL"

    lot_inv_lysis_only = copy.deepcopy(lot_valid_veh)
    for rec in lot_inv_lysis_only["observations"]:
        if rec["stratum"] == "sc_islet_cd64t_null" and rec["dose_ug_ml"] == 0.0:
            rec["fab2_deconvolution"]["fab2_lysis_pct"] = 6.0
    r_inv_lysis_only = v37.evaluate_gate30_atg_xreact({"controls": ctrl, "lots": [v37.build_valid_xreact_lot("LOT-A"), lot_inv_lysis_only]})
    assert r_inv_lysis_only["verdict"] == "HOLD_INVALID_OR_INCOMPLETE_ASSAY"
    assert not any(rs.startswith("[FAIL]") for rs in r_inv_lysis_only["reasons"])
    assert r_inv_lysis_only["per_lot_verdicts"]["LOT-B"]["linked_endpoint_conflicts_quarantined"] == 6

    # 2. IIP-0042 Blocker #2. Match the archived contracts to their own generated footer,
    # then check the single permitted successor. The authored §4.1.20 remains unchanged.
    pb_text = (ROOT / "docs" / "STAGE-0-EXECUTION-PLAYBOOK.md").read_text(encoding="utf-8").replace("\r\n", "\n")
    m_ft = re.search(
        r"(?m)^<!-- OPENISLET_CURRENT_LAYER_SCOPE -->\n(.*?)\n<!-- OPENISLET_CURRENT_LAYER_SCOPE_END -->[ \t]*$",
        pb_text,
        re.S,
    )
    assert m_ft is not None
    live_footer_sha = hashlib.sha256(m_ft.group(1).strip().encode("utf-8")).hexdigest()
    assert live_footer_sha == EXPECTED_PLAYBOOK_FOOTER_SHA256

    sc42_path = ROOT / "data" / "protocols" / "iip0042_portfolio_and_trackb_side_contract_v0.8.0.json"
    sc44_path = ROOT / "data" / "protocols" / "iip0044_foundry_v1_3_biologics_side_contract_v0.8.0.json"
    dt_path = ROOT / "data" / "protocols" / "stage0_decision_tree_v1.json"
    sc42_txt = sc42_path.read_text(encoding="utf-8")
    sc44_txt = sc44_path.read_text(encoding="utf-8")
    assert "c5351de7" not in sc42_txt
    assert "c5351de7" not in sc44_txt
    sc42 = json.loads(sc42_txt)
    sc44 = json.loads(sc44_txt)
    dt = json.loads(dt_path.read_text(encoding="utf-8"))
    historical_sha = HISTORICAL_EXPECTED_PLAYBOOK_FOOTER_SHA256
    assert (historical_sha, live_footer_sha) == (
        "a7c7a27c7d6e28f22d0c131d61debcc627387c0720d0e75aa7d13a352041324c",
        "087422b5615ce7c767bbf9de69de3871eaa9a699619f78c33645d6bab53c708a",
    )
    assert sc42["zero_lims_touch_implementation_compliance"]["stage0_execution_playbook_sec4120_sha256"] == EXPECTED_PLAYBOOK_SEC4120_SHA256
    assert sc44["zero_lims_touch_implementation_compliance"]["playbook_sec4120_sha256"] == EXPECTED_PLAYBOOK_SEC4120_SHA256
    assert sc42["zero_lims_touch_implementation_compliance"]["stage0_execution_playbook_rendered_footer_sha256"] == historical_sha
    assert historical_sha[:8] in sc42["zero_lims_touch_implementation_compliance"]["stage0_execution_playbook_lock_scope_note"]
    assert sc44["zero_lims_touch_implementation_compliance"]["playbook_rendered_footer_sha256"] == historical_sha
    dec121_dt = dt["master_2pow20_portfolio_and_option1_trackb_contingency_iip_0042"]
    dec121_sc = sc42["stage0_decision_tree_v1_append_only_block"]["master_2pow20_portfolio_and_option1_trackb_contingency_iip_0042"]
    assert "c5351de7" not in json.dumps(dec121_dt)
    assert historical_sha[:8] in dec121_dt["implementation_scope"]
    assert dec121_dt == dec121_sc

    # 3, 4, 5. Shared SHIELD Blockers #1, #2, #3 across BOTH v37 & v39
    for mod in (v37, v39):
        ev = mod.evaluate_gate30_shield_spr
        base = mod.build_valid_shield_spr_observation(n_eff_per_donor=60)
        assert ev(base)["verdict"] == "PASS"

        # IIP-0044 Blocker #1: 1-batch & 2-batch Comp1 SPR hold even with 3 batches in register_qc_records
        for k_batches, b_list in ((1, ["BATCH_ECOLI_01"]), (2, ["BATCH_ECOLI_01", "BATCH_ECOLI_02"])):
            c_c1 = copy.deepcopy(base)
            for a_r in c_c1["on_target_analytes"]:
                if a_r["analyte_id"] in mod._SHIELD_COMP1_ON_TARGET_ANALYTES:
                    a_r["expression_batch_ids"] = list(b_list)
            for o_r in c_c1["off_target_controls"]:
                if o_r["analyte_id"] in mod._SHIELD_MANDATORY_COMP1_OFF_TARGET_CONTROLS:
                    o_r["expression_batch_ids"] = list(b_list)
            r_c1 = ev(c_c1)
            assert r_c1["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
            assert r_c1["derived_summary"]["distinct_linked_comp1_assay_batches_count"] == k_batches
            assert not any(rs.startswith("[FAIL]") for rs in r_c1["reasons"])
            if k_batches == 1:
                c_c1_fail = copy.deepcopy(c_c1)
                c_c1_fail["on_target_analytes"][0].update(ic50_l95_nm=650.0, ic50_u95_nm=800.0)
                r_c1_fail = ev(c_c1_fail)
                assert r_c1_fail["verdict"] == "FAIL"
                assert r_c1_fail["derived_summary"]["failure_domain"] == "INDEPENDENT_NON_DONOR_SPR"
                assert r_c1_fail["derived_summary"]["distinct_linked_comp1_assay_batches_count"] == 1
                assert r_c1_fail["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

        # IIP-0044 Blocker #2: Mandatory pairwise-distinct peptide lot IDs (HIP11 == WT15, HIP11 == 6DFX, 1JK8 == HIP11)
        for lot_target, ind_off_target in (
            (base["register_qc_records"]["native_wt_insb9_23_15aa"]["peptide_reagent_lot_id"], "HLA-DQ8 + DQ8-glia-gamma1a"),
            (base["register_qc_records"]["engineered_6dfx_p8e9e_12aa"]["peptide_reagent_lot_id"], "HLA-DQ2.5 + CLIP1"),
        ):
            c_dup_lot = copy.deepcopy(base)
            c_dup_lot["register_qc_records"]["hip11_peptide_reagent_lot_id"] = lot_target
            for a_r in c_dup_lot["on_target_analytes"]:
                if a_r["analyte_id"] in mod._SHIELD_COMP1_ON_TARGET_ANALYTES:
                    a_r["peptide_reagent_lot_id"] = lot_target
            r_dup_lot = ev(c_dup_lot)
            assert r_dup_lot["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
            assert r_dup_lot["derived_summary"]["mandatory_peptide_reagent_lots_pairwise_distinct"] is False
            assert r_dup_lot["analytes_verified_count"] == 0
            assert not any(rs.startswith("[FAIL]") for rs in r_dup_lot["reasons"])

            c_dup_dep = copy.deepcopy(c_dup_lot)
            c_dup_dep["on_target_analytes"][0].update(ic50_l95_nm=650.0, ic50_u95_nm=800.0)
            r_dup_dep = ev(c_dup_dep)
            assert r_dup_dep["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
            assert not any(rs.startswith("[FAIL]") for rs in r_dup_dep["reasons"])

            c_dup_ind = copy.deepcopy(c_dup_lot)
            for o_r in c_dup_ind["off_target_controls"]:
                if o_r["analyte_id"] == ind_off_target:
                    o_r["selectivity_l95_fold"] = 3.0
                    o_r["selectivity_u95_fold"] = 6.0
            r_dup_ind = ev(c_dup_ind)
            assert r_dup_ind["verdict"] == "FAIL"
            assert r_dup_ind["derived_summary"]["failure_domain"] == "INDEPENDENT_NON_DONOR_SPR"

        c_1jk8_hip = copy.deepcopy(base)
        c_1jk8_hip["register_qc_records"]["crystal_ref_1jk8_14aa"]["peptide_reagent_lot_id"] = (
            c_1jk8_hip["register_qc_records"]["hip11_peptide_reagent_lot_id"]
        )
        c_1jk8_hip["on_target_analytes"][0].update(ic50_l95_nm=650.0, ic50_u95_nm=800.0)
        r_1jk8_hip = ev(c_1jk8_hip)
        assert r_1jk8_hip["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert not any(rs.startswith("[FAIL]") for rs in r_1jk8_hip["reasons"])

        # IIP-0044 Blocker #3: Missing, malformed, and stratified sampling design preserve fixed-family Bonferroni cyto FAIL
        c_cyto = mod.build_valid_shield_spr_observation(n_eff_per_donor=60, donor_k_obs=(10,) + (0,) * 8)
        c_miss = copy.deepcopy(c_cyto)
        c_miss.pop("donor_sampling_and_independence_design", None)
        c_mal = copy.deepcopy(c_cyto)
        c_mal["donor_sampling_and_independence_design"]["sampling_design_class"] = "QUOTA_NONRANDOM_COHORT"
        c_strat = copy.deepcopy(c_cyto)
        c_strat["donor_sampling_and_independence_design"]["sampling_design_class"] = "STRATIFIED_INDEPENDENT_T1D_HLA_DQ_COHORT"
        c_strat["donor_sampling_and_independence_design"]["between_donor_independence_justification"] = (
            "STRATIFIED_DISJOINT_BATCH_AND_RUN_T1D_DONOR_COHORT"
        )
        for c_sd in (c_miss, c_mal, c_strat):
            r_sd = ev(c_sd)
            assert r_sd["verdict"] == "FAIL"
            assert r_sd["derived_summary"]["failure_domain"] == "ROSTERED_DONOR_COHORT"
            assert r_sd["derived_summary"]["authorization_grade_fwer_bound_valid"] is True
            assert r_sd["derived_summary"]["authorization_grade_suppression_inference_valid"] is False
            assert r_sd["derived_summary"]["trackb_shield_trigger_state"] == "INELIGIBLE_NON_FAIL_OR_HELD_OR_INCOMPLETE"

    # 6. Minors: Side-contract policy alignment + SHA pins + DEC-123 + FOUNDRY-V1-3 & GATE-30 protocol doc counts
    assert "whereas a within-donor fixed-family Bonferroni cytotoxicity FAIL" in sc42["executable_stage0_and_conditional_gates"]["Gate_30_SHIELD_SPR"]["typed_evidence_contract"]["mandatory_t1d_donor_eligibility_policy"]
    sc44_align4 = [
        u for u in sc44["iip0042_gate30_alignment_spec"]["required_updates"]
        if u.get("update_id") == "IIP0042_ALIGN_4_UNIFIED_OFFTARGET_CYTOTOXICITY_FAIL_FIRST_PRECEDENCE_AND_UNIT"
    ][0]
    assert "whereas a within-donor fixed-family Bonferroni cytotoxicity FAIL" in sc44_align4["mandatory_t1d_donor_eligibility_rule"]

    raw_sc44_sha = hashlib.sha256(sc44_path.read_bytes()).hexdigest()
    can_sc44_sha = v39._canonical_json_sha256(sc44)
    assert v39.EXPECTED_IIP0044_SIDE_CONTRACT_FILE_SHA256 == raw_sc44_sha
    assert v39.EXPECTED_IIP0044_SIDE_CONTRACT_CANONICAL_SHA256 == can_sc44_sha

    dec123 = dt["foundry_v1_3_cleanroom_biologics_registration_iip_0044"]
    dec123_blob = json.dumps(dec123)
    assert "c5351de7" not in dec123_blob
    assert dec123["side_contract_file_sha256"] == raw_sc44_sha
    assert dec123["side_contract_canonical_sha256"] == can_sc44_sha
    assert "(88 self-tests" not in dec123_blob and "92/92" not in dec123_blob
    assert "104 self-tests" in dec123["provenance_scope_note"]
    assert "104/104" in dec123["r13_coaligned_subtractive_closure"]
    assert "laboratory attestation when optional ratio fields are omitted" in dec123_blob

    doc44_txt = (ROOT / "docs" / "FOUNDRY-V1-3-CLEANROOM-BIOLOGICS-PROTOCOL.md").read_text(encoding="utf-8")
    assert "(`104` cases across `77/77` character-identical shared AST symbols" in doc44_txt
    assert "(`96` cases" not in doc44_txt
    doc42_txt = (ROOT / "docs" / "GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8")
    assert "`74` XREACT + `104` SHIELD-SPR self-tests" in doc42_txt
    assert "`73` XREACT" not in doc42_txt and "`101` SHIELD-SPR" not in doc42_txt

    # 7. Zero-assert subprocess parity under BOTH -B and -O -B
    r17_probe = (
        "import importlib.util, pathlib\n"
        "root = pathlib.Path(r'" + str(ROOT) + "')\n"
        "def load(rel, nm):\n"
        "    sp = importlib.util.spec_from_file_location(nm, root / rel)\n"
        "    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m\n"
        "v37 = load('scripts/verify_iip0042_master_multilayer_portfolio_crosswalk.py', 'v37')\n"
        "v39 = load('scripts/verify_iip0044_foundry_v1_3_biologics.py', 'v39')\n"
        "xr = v37.run_gate30_atg_xreact_decision_table_self_tests()\n"
        "if not (xr['all_passed'] is True and xr['total_cases'] == 74):\n"
        "    raise RuntimeError(f'XREACT self-tests failed: {xr}')\n"
        "for mod in (v37, v39):\n"
        "    st = mod.run_gate30_shield_spr_decision_table_self_tests()\n"
        "    if not (st['all_passed'] is True and st['total_cases'] == 104):\n"
        "        raise RuntimeError(f'SHIELD self-tests failed: {st}')\n"
        "print('R17_SUBPROC_OK')\n"
    )
    assert sum(1 for n in _ast.walk(_ast.parse(r17_probe)) if isinstance(n, _ast.Assert)) == 0
    for flags in (["-B"], ["-O", "-B"]):
        proc = subprocess.run(
            [sys.executable, *flags, "-c", r17_probe],
            cwd=str(ROOT),
            env=_clean_env(),
            capture_output=True,
            text=True,
            check=True,
        )
        assert "R17_SUBPROC_OK" in proc.stdout



