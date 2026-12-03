"""Deterministic pytest suite for IIP-0060 / DEC-141 / GATE-39 cuff humoral stratum coverage gate."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SIDE_CONTRACT_PATH = (
    ROOT / "data" / "protocols" / "iip0060_cuff_stratum_coverage_side_contract_v0.9.0.json"
)
RECEIPT_PATH = (
    ROOT / "data" / "extracted" / "iip0060_cuff_stratum_coverage_verification_v0.9.0.json"
)
PROTOCOL_PATH = ROOT / "docs" / "GATE-39-CUFF-HUMORAL-STRATUM-COVERAGE-AND-OMISSION-PROTOCOL.md"
VERIFIER_PATH = ROOT / "scripts" / "verify_iip0060_cuff_stratum_coverage_gate.py"
GRAVEYARD_PATH = ROOT / "data" / "graveyard" / "idea_graveyard_v0.5.json"
DECISIONS_PATH = ROOT / "docs" / "PROJECT-DECISIONS-LOG.md"
MANIFEST_PATH = ROOT / "manifest.json"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_iip0060_verifier_passes_all_12_self_tests_and_matches_receipt():
    proc = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH)],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=True,
    )
    assert "PASS: GATE-39 (IIP-0060 / DEC-141) self_tests=12/12" in proc.stdout

    receipt = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    assert receipt["overall_status"] == "PASSED"
    assert receipt["self_tests_passed"] == 12
    assert receipt["self_tests_total"] == 12
    assert receipt["live_odds_delta_pp"] == 0.0
    assert receipt["side_contract_sha256"] == _sha256(SIDE_CONTRACT_PATH)


def test_iip0060_live_wetlab_contract_audit_facts_reproduced():
    """Live regression proof of both verified defects and both disproved claims on scripts/wetlab_contract.py."""
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from scripts import wetlab_contract as wetlab

    base = {
        "cuff_bioconjugation_arm": "DPR_HYDROLYZED_CFH_THBD_H1A_ADIPOQ_HEXAFASL",
        "cuff_serum_challenge_stratum": "NORMAL_DONOR_SERA",
        "cuff_dpr_ring_hydrolysis_lcms_verified": True,
        "cuff_conjugate_disulfide_and_site_occupancy_lcms_verified": True,
        "cuff_hexafasl_inventory_within_provisional_cap_verified": True,
        "obs_cuff_surface_c3b_deposition_pct_pos_ctrl": 2.1, "obs_cuff_surface_c3b_deposition_se": 0.4,
        "obs_cuff_soluble_sc5b9_pct_pos_ctrl": 2.4, "obs_cuff_soluble_sc5b9_se": 0.4,
        "obs_cuff_macrophage_fcgammar_cytokine_fold": 1.15, "obs_cuff_macrophage_fcgammar_cytokine_se": 0.05,
        "obs_cuff_primed_serum_fasl_ec50_fold_shift": 1.25, "obs_cuff_primed_serum_fasl_ec50_fold_se": 0.10,
        "obs_cuff_primed_serum_fasl_emax_apoptosis_pct": 88.0, "obs_cuff_primed_serum_fasl_emax_apoptosis_se": 1.5,
        "obs_cuff_primed_serum_thbd_apc_retention_pct": 89.0, "obs_cuff_primed_serum_thbd_apc_retention_se": 1.5,
        "obs_cuff_primed_serum_cfh_c3b_cleavage_retention_pct": 90.0, "obs_cuff_primed_serum_cfh_c3b_cleavage_retention_se": 1.5,
        "obs_cuff_dpr_ring_hydrolysis_pct": 99.1, "obs_cuff_dpr_ring_hydrolysis_se": 0.2,
        "obs_cuff_14d_hsa_shed_bioactive_fasl_pct": 1.8, "obs_cuff_14d_hsa_shed_bioactive_fasl_se": 0.3,
        "obs_cuff_h1a_sec_mals_hexamer_purity_pct": 94.5, "obs_cuff_h1a_sec_mals_hexamer_purity_se": 0.8,
        "obs_cuff_unreacted_free_thiol_pct": 1.9, "obs_cuff_unreacted_free_thiol_se": 0.3,
        "obs_cuff_hepatocyte_72h_caspase37_fold": 1.04, "obs_cuff_hepatocyte_72h_caspase37_se": 0.03,
        "obs_cuff_hepatocyte_72h_alt_ldh_fold": 1.05, "obs_cuff_hepatocyte_72h_alt_ldh_se": 0.03,
        "obs_cuff_serum_donor_count": 12.0, "obs_cuff_serum_donor_count_se": 0.001,
        "obs_cuff_serum_failing_donor_count": 0.0, "obs_cuff_serum_failing_donor_count_se": 0.001,
    }
    # 1. Verified: single NORMAL_DONOR_SERA batch clears cuff gate in wetlab_contract.py (motivating Gate 39)
    res_norm = wetlab.evaluate_stage0_decision_tree(base)
    ra_norm = res_norm["resolved_architecture_assignments"]
    assert ra_norm["cuff_humoral_and_hepatocyte_gate_status"] == "CLEARED_CUFF_HUMORAL_HYDROLYSIS_AND_HEPATOCYTE_SAFETY_GATE"
    # 2. Disproved claim B: biomaterial_antigen_humoral_and_human_cuff_evaluation IS returned
    assert "biomaterial_antigen_humoral_and_human_cuff_evaluation" in ra_norm
    # 3. Disproved claim A: failing cuff payload WITHOUT opt-in boolean ALREADY blocks release
    res_fail = wetlab.evaluate_stage0_decision_tree({**base, "obs_cuff_dpr_ring_hydrolysis_pct": 95.0})
    assert res_fail["lot_release_readiness_tier"] == "HOLD_FAILED_OR_INCOMPLETE_GATE"
    assert res_fail["resolved_architecture_assignments"]["lot_maturation_status"] == "HOLD_CUFF_THIOSUCCINIMIDE_RING_HYDROLYSIS_LT_98PCT_RETRO_MICHAEL_HAZARD"


def test_iip0060_protocol_anchors_and_zero_lims_invariants():
    text = PROTOCOL_PATH.read_text(encoding="utf-8")
    for tok in [
        "GATE-39",
        "IIP-0060",
        "DEC-141",
        "outcome:changed-blueprint",
        "PMID:27804292",
        "PMID:35559682",
        "PMID:41842939",
        "HIGH_ANTI_PEG_IGG_GT_500NG_ML",
        "DAY28_SA_FASL_PRIMED_SERA",
        "HOLD_CUFF_OMISSION_BYPASS_BLOCKED",
        "NOT_APPLICABLE_NON_CUFF_LOT",
        "22.092%",
        "+0.00 percentage points",
    ]:
        assert tok in text, f"Missing anchor {tok!r} in GATE-39 protocol"

    gy = json.loads(GRAVEYARD_PATH.read_text(encoding="utf-8"))
    assert len(gy["graveyard_entries"]) + len(gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]) == 36

    if DECISIONS_PATH.exists():
        pdl = DECISIONS_PATH.read_text(encoding="utf-8")
        assert "## DEC-141 —" in pdl
        assert "IIP-0060" in pdl
        assert "GATE-39" in pdl


def test_iip0060_manifest_pins_all_five_artifacts():
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    arts = manifest.get("tracked_artifacts", manifest.get("artifacts", {}))
    for rel in [
        "data/protocols/iip0060_cuff_stratum_coverage_side_contract_v0.9.0.json",
        "data/extracted/iip0060_cuff_stratum_coverage_verification_v0.9.0.json",
        "docs/GATE-39-CUFF-HUMORAL-STRATUM-COVERAGE-AND-OMISSION-PROTOCOL.md",
        "scripts/verify_iip0060_cuff_stratum_coverage_gate.py",
        "tests/test_iip0060_cuff_stratum_coverage_gate.py",
    ]:
        assert rel in arts, f"Manifest missing {rel}"
