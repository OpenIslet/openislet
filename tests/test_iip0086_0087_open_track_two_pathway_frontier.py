#!/usr/bin/env python3
"""Pytest verification suite for IIP-0086 (DEC-170) & IIP-0087 (DEC-171)."""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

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
    assert staged["zero_drug_foundation_staged_conservative_16_edges_pct"] == 82.1991
    assert staged["zero_drug_foundation_staged_upside_16_edges_pct"] == 84.2172

    pw = data["architecture_decisions"]["open_designs_two_pathways"]["primary_open_pathway"]
    rule = pw["planned_withdrawal_operational_rule"]
    assert rule["intended_exposure_fixed_at_entry"] is True
    assert rule["missing_cessation_or_followup_classified_as"] == "UNASCERTAINED"
    assert rule["wisel_2023_fig3b_complication_stop_exception_pmid"] == "37359825"
    assert rule["duplicate_extraction_pilot_cases"] == 9
