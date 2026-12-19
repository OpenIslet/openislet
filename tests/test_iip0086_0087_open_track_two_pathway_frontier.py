#!/usr/bin/env python3
"""Pytest verification suite for IIP-0086 (DEC-170) & IIP-0087 (DEC-171)."""
from __future__ import annotations

import json
import runpy
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
VERIFIER = REPO / "scripts/verify_iip0086_0087_open_track_two_pathway_frontier.py"
RECEIPT = REPO / "data/extracted/iip0086_0087_open_track_two_pathway_frontier_v0.9.1.json"


def test_iip0086_0087_verifier_normal_and_optimized_parity() -> None:
    for flags in (["-B"], ["-O", "-B"]):
        proc = subprocess.run(
            [sys.executable, *flags, str(VERIFIER), "--check"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 0, f"Verifier failed ({flags}): {proc.stdout}\n{proc.stderr}"


def test_iip0086_0087_receipt_invariants_and_governance_locks() -> None:
    data = json.loads(RECEIPT.read_text(encoding="utf-8"))
    assert data["contribution_id"] == "IIP-0087"
    assert data["companion_contribution_id"] == "IIP-0086"
    assert data["decision_id"] == "DEC-171"
    assert data["companion_decision_id"] == "DEC-170"
    assert data["date_utc"] == "2026-12-18"

    locks = data["governance_locks"]
    assert locks["live_wetlab_credit_pp"] == 0.0
    assert locks["fto_clearance_inferred"] is False
    assert locks["product_qualified"] is False
    assert locks["native_chr11p13_cd59_unedited"] is True
    assert locks["all_stage0_holds_open"] is True
    assert locks["islet_coat_unscored_appendix_only"] is True
    assert locks["design_c_excluded_from_zero_drug_open_comparison"] is True

    unchanged = data["unchanged_iip0085_projections"]
    assert unchanged["central_phi_0p25"]["six_arm_lead_modular_2dp"] == 82.91
    assert unchanged["central_phi_0p25"]["five_arm_no_gins_modular_2dp"] == 80.98
    assert unchanged["central_phi_0p25"]["four_arm_16_passive_edges_2dp"] == 78.52
    assert unchanged["central_phi_0p25"]["four_arm_9_non_r5_edges_2dp"] == 77.93

    staged = data["staged_two_pathway_computational_scenarios"]
    assert staged["primary_open_pathway_zero_lifelong_is_headline_2dp"] == 92.68
    assert staged["primary_open_pathway_zero_lifelong_is_zero_backup_pct"] == 92.6805
    assert staged["primary_open_pathway_zero_lifelong_is_floor_adjusted_pct"] == 92.6817
    assert staged["primary_open_pathway_ex_open_g_pct"] == 92.3706
    assert staged["primary_open_pathway_ex_open_g_2dp"] == 92.37
    assert staged["zero_drug_foundation_staged_conservative_16_edges_pct"] == 82.1991
    assert staged["zero_drug_foundation_staged_upside_16_edges_pct"] == 84.2172

    pw = data["architecture_decisions"]["open_designs_two_pathways"]["primary_open_pathway"]
    rule = pw["planned_withdrawal_operational_rule"]
    assert rule["intended_exposure_fixed_at_entry"] is True
    assert rule["missing_cessation_or_followup_classified_as"] == "UNASCERTAINED"
    assert rule["wisel_2023_fig3b_complication_stop_exception_pmid"] == "37359825"
    assert rule["duplicate_extraction_pilot_cases"] == 9


def test_primary_and_foundation_eligibility() -> None:
    pathways = json.loads(RECEIPT.read_text())["architecture_decisions"]["open_designs_two_pathways"]
    primary = pathways["primary_open_pathway"]
    foundation = pathways["zero_drug_foundation"]
    four = ["D-Open", "O-Null", "O-miR-Open", "Arm-Z-Open"]
    assert primary["eligible_arm_ids"] == four + ["Auto-GINS-Open"]
    assert primary["held_but_counted"] == ["Auto-GINS-Open"]
    assert primary["eligible_mask"] == 61
    assert primary["headline_staged_computational_pct"] == 92.68
    assert primary["headline_exact_zero_backup_pct"] == 92.6805
    assert primary["floor_adjusted_exact_pct"] == 92.6817
    assert "around the time of transplant" in primary["drug_scope"]
    assert "planned complete withdrawal" in primary["drug_scope"]
    without_g = primary["fixed_assumptions_without_open_g"]
    assert without_g["eligible_mask"] == foundation["eligible_mask"] == 29
    assert without_g["eligible_arm_ids"] == foundation["eligible_arm_ids"] == four
    assert without_g["reported_pct"] == 92.3706
    assert without_g["display_pct"] == 92.37
    assert without_g["open_g_contribution_pp"] == 0.31


def test_primary_rejects_bad_membership_and_changed_source_order() -> None:
    mod = runpy.run_path(str(VERIFIER))
    arms = json.loads((REPO / mod["IIP85_RECEIPT_REL"]).read_text())["six_arms"]
    for bad in ((0, 2, 3, 4), (0, 1, 2, 3, 4), (0, 2, 3, 4, 5, 5), (0, 2, 3, 4, 6)):
        with pytest.raises(RuntimeError):
            mod["_roster"](arms, bad, 61)
    arms[1], arms[5] = arms[5], arms[1]
    with pytest.raises(RuntimeError):
        mod["_roster"](arms, mod["PRIMARY_BITS"], 61)


def test_iip0089_gy043_source_pin_scoping_and_dynamic_drift(tmp_path: Path) -> None:
    """IIP-0089 (DEC-173): GY-043 lock is source-pinned, scoped at phi=0.50 with double H2=0.80 hold, never hardcoded."""
    data = json.loads(RECEIPT.read_text(encoding="utf-8"))
    assert data["amended_by_contribution_id"] == "IIP-0089"
    assert data["amended_by_decision_id"] == "DEC-173"
    assert data["amended_date_utc"] == "2026-12-19"

    mod = runpy.run_path(str(VERIFIER))
    r85 = json.loads((REPO / mod["IIP85_RECEIPT_REL"]).read_text(encoding="utf-8"))
    src = r85["round4_audit_refinements"]["gy043_live_80pct_onull_armz_h2_sensitivity"]["V4_Lead_A20_CLU"]

    marg = data["lead_receipt_h2_marginals_historical_conditional_pct"]
    sens = data["lead_receipt_gy043_held_portfolio_lock_sensitivity"]
    assert marg["coupling_phi"] == 0.25
    assert marg["quantity_scope"] == "single_arm_h2_marginal_pct"
    assert sens["coupling_phi"] == 0.5
    assert sens["quantity_scope"] == "six_arm_fixed_home_portfolio_lock_pct"
    assert sens["held_h2_marginals"] == {"open_n_o_null": 0.8, "provisional_null_z_bit4": 0.8}
    assert sens["clears_80_lock"] is False
    assert sens["six_home_lock_exact_pct"] == src["six_home_lock_pct"]
    assert sens["six_home_lock_pct"] == mod["round_pct_value"](src["six_home_lock_pct"], 4) == 79.9506
    assert sens["modular_exact_pct"] == src["modular_pct"]
    assert sens["modular_pct"] == mod["round_pct_value"](src["modular_pct"], 4) == 81.295
    assert marg["gy043_live_80_lock_pct"] == sens["six_home_lock_pct"]
    assert "Deprecated alias" in marg["gy043_live_80_lock_pct_deprecated_note"]

    # Guard tests on round_pct_value (must not multiply percentages by 100, must reject bool/out-of-range).
    assert mod["round_pct_value"](79.950635, 4) == 79.9506
    for bad in (True, False, -0.1, 100.1, float("nan"), float("inf")):
        with pytest.raises(RuntimeError):
            mod["round_pct_value"](bad, 4)

    # Dynamic drift test: perturbing source IIP-0085 receipt must move both sibling block and deprecated alias.
    tmp_r85_path = tmp_path / mod["IIP85_RECEIPT_REL"]
    tmp_r85_path.parent.mkdir(parents=True, exist_ok=True)
    perturbed = json.loads((REPO / mod["IIP85_RECEIPT_REL"]).read_text(encoding="utf-8"))
    perturbed["round4_audit_refinements"]["gy043_live_80pct_onull_armz_h2_sensitivity"]["V4_Lead_A20_CLU"]["six_home_lock_pct"] = 79.123456
    tmp_r85_path.write_text(json.dumps(perturbed), encoding="utf-8")
    tmp_v85_path = tmp_path / mod["IIP85_VERIFIER_REL"]
    tmp_v85_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_v85_path.symlink_to(REPO / mod["IIP85_VERIFIER_REL"])

    recomputed = mod["compute_exact_frontier"](tmp_path)
    assert recomputed["lead_receipt_gy043_held_portfolio_lock_sensitivity"]["six_home_lock_pct"] == 79.1235
    assert recomputed["lead_receipt_h2_marginals_historical_conditional_pct"]["gy043_live_80_lock_pct"] == 79.1235

