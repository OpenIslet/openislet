#!/usr/bin/env python3
"""
Comprehensive pytest suite for IIP-0050 / DEC-130 / GATE-32 (`Gate 30-SHIELD-DEBRIS`) / GY-010:
  "Two-sided epitope/HLA coverage sensitivity and fail-closed debris recall gate
   for Islet-SHIELD (IIP-0042 / IIP-0044)"
  (Community submission by Hayley / @hsmosshs; GitHub Issue #50)
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import verify_iip0050_islet_shield_coverage_and_debris_gate as v50  # noqa: E402

SIDE_CONTRACT_PATH = ROOT / v50.SIDE_CONTRACT_REL
VERIFICATION_PATH = ROOT / v50.VERIFICATION_REL
PROTOCOL_DOC_PATH = ROOT / v50.PROTOCOL_DOC_REL
DECISION_TREE_PATH = ROOT / v50.DECISION_TREE_REL
GRAVEYARD_PATH = ROOT / v50.GRAVEYARD_REL
DECISIONS_LOG_PATH = ROOT / "docs/PROJECT-DECISIONS-LOG.md"
CITATION_CACHE_PATH = ROOT / "data/raw/doc_citation_metadata_cache.json"
MANIFEST_PATH = ROOT / "manifest.json"
RANKINGS_PATH = ROOT / "data/extracted/islet1_candidate_stack_rankings.json"


def test_iip0050_side_contract_and_protocol_anchors():
    sc = v50.load_strict_json_file(SIDE_CONTRACT_PATH)
    assert sc["proposal_id"] == "IIP-0050"
    assert sc["decision_id"] == "DEC-130"
    assert sc["gate_id"] == "GATE-32"
    assert sc["gate_alias"] == "Gate 30-SHIELD-DEBRIS"
    assert sc["graveyard_existing_card_amended"] == "GY-010"
    assert sc["graveyard_new_ids_allocated"] == 0
    assert sc["live_headline_delta_pp_today"] == 0.0
    assert sc["contributor_handle"] == "hsmosshs"
    assert sc["contributor_name"] == "Hayley"
    assert set(sc["verified_pmids"]) == {
        "33151102", "33841327", "27798614", "32291282",
        "20086230", "27920090", "26168013", "24550292",
    }

    doc = PROTOCOL_DOC_PATH.read_text(encoding="utf-8")
    for token in (
        "IIP-0050",
        "DEC-130",
        "Gate 30-SHIELD-DEBRIS",
        "63.2332%",
        "66.0079%",
        "63.8213%",
        "66.5731%",
        "HOLD_INSUFFICIENT_BASELINE_RECALL",
        "HOLD_PARTIAL_EPITOPE_COVERAGE_GRADED_CAP",
        "trackb_atg_triggered = false",
        "PMID:33151102",
        "PMID:33841327",
        "PMID:27798614",
        "PMID:32291282",
        "PMID:20086230",
        "PMID:27920090",
        "PMID:26168013",
        "PMID:24550292",
    ):
        assert token in doc, f"Missing {token!r} in GATE-32 protocol doc"


def test_iip0050_exact_2pow20_2d_grid_and_receipt_parity():
    report = v50.build_verification_report(ROOT)
    assert report["all_checks_passed"] is True
    grid = report["exact_2pow20_2d_coverage_pk_sensitivity"]
    assert grid["all_anchor_parity_checks_passed"] is True
    assert grid["max_parity_error_vs_iip0042_receipt"] <= 1e-12
    assert grid["anchor_parity_checks_count"] == 16

    fs25 = {
        (r["f_blockable_share"], r["pk_occupancy_mult"]): r
        for r in grid["regimes"]["phi_0p25_central"]["full_wave5_strict_zerodrug_stack_rows"]
    }
    assert fs25[(0.0, 1.0)]["locked_pct"] == pytest.approx(63.2332, abs=1e-4)
    assert fs25[(0.0, 1.0)]["modular_k100_pct"] == pytest.approx(63.8213, abs=1e-4)
    assert fs25[(0.1, 0.5)]["locked_pct"] == pytest.approx(63.3725, abs=1e-4)
    assert fs25[(0.5, 0.5)]["locked_pct"] == pytest.approx(63.9292, abs=1e-4)
    assert fs25[(0.5, 1.0)]["locked_pct"] == pytest.approx(64.6236, abs=1e-4)
    assert fs25[(1.0, 1.0)]["locked_pct"] == pytest.approx(66.0079, abs=1e-4)
    assert fs25[(1.0, 1.0)]["modular_k100_pct"] == pytest.approx(66.5731, abs=1e-4)

    co25 = {
        (r["f_blockable_share"], r["pk_occupancy_mult"]): r
        for r in grid["regimes"]["phi_0p25_central"]["zero_sort_guard_cocktail_only_over_l1_rows"]
    }
    assert co25[(0.0, 1.0)]["locked_pct"] == pytest.approx(60.6439, abs=1e-4)
    assert co25[(1.0, 0.5)]["locked_pct"] == pytest.approx(62.0414, abs=1e-4)
    assert co25[(1.0, 1.0)]["locked_pct"] == pytest.approx(63.4291, abs=1e-4)

    # On-disk receipt matches byte-exact
    cp = subprocess.run(
        [sys.executable, "-B", str(SCRIPTS_DIR / "verify_iip0050_islet_shield_coverage_and_debris_gate.py"), "--check"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert cp.returncode == 0, f"--check failed: {cp.stdout}\n{cp.stderr}"


def test_iip0050_gate32_cli_and_zero_atg_firewall(tmp_path: Path):
    st = v50.run_gate32_decision_table_self_tests()
    assert st["all_passed"] is True
    assert st["total_cases"] == 10
    assert st["universal_trackb_atg_triggered_false_invariant"] is True

    # CLI --evaluate-debris-assay for PASS (0), PARTIAL HOLD (2), LOW BASELINE HOLD (2), and NaN (2)
    pass_p = tmp_path / "pass.json"
    pass_p.write_text(json.dumps(v50._build_valid_gate32_observation(shield_ifng=80.0)), encoding="utf-8")
    r_pass = subprocess.run(
        [sys.executable, "-B", str(SCRIPTS_DIR / "verify_iip0050_islet_shield_coverage_and_debris_gate.py"), "--evaluate-debris-assay", str(pass_p)],
        capture_output=True, text=True, check=False,
    )
    assert r_pass.returncode == 0
    d_pass = json.loads(r_pass.stdout)
    assert d_pass["verdict"] == "PASS_DEBRIS_RECALL_FULL_CREDIT"
    assert d_pass["trackb_atg_triggered"] is False

    part_p = tmp_path / "partial.json"
    part_p.write_text(json.dumps(v50._build_valid_gate32_observation(shield_ifng=310.0)), encoding="utf-8")
    r_part = subprocess.run(
        [sys.executable, "-B", str(SCRIPTS_DIR / "verify_iip0050_islet_shield_coverage_and_debris_gate.py"), "--evaluate-debris-assay", str(part_p)],
        capture_output=True, text=True, check=False,
    )
    assert r_part.returncode == 2
    d_part = json.loads(r_part.stdout)
    assert d_part["verdict"] == "HOLD_PARTIAL_EPITOPE_COVERAGE_GRADED_CAP"
    assert 0.20 < d_part["channel_a_credit_cap_f"] < 0.60
    assert d_part["trackb_retirement_authorized"] is False
    assert d_part["trackb_atg_triggered"] is False

    bad_p = tmp_path / "nan.json"
    bad_p.write_text('{"x": NaN}', encoding="utf-8")
    r_bad = subprocess.run(
        [sys.executable, "-B", str(SCRIPTS_DIR / "verify_iip0050_islet_shield_coverage_and_debris_gate.py"), "--evaluate-debris-assay", str(bad_p)],
        capture_output=True, text=True, check=False,
    )
    assert r_bad.returncode == 2
    assert json.loads(r_bad.stdout)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"


def test_iip0050_gy010_decision_tree_zero_lims_and_manifest():
    gy = v50.load_strict_json_file(GRAVEYARD_PATH)
    assert len(gy["graveyard_entries"]) == 10
    assert len(gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]) == 22
    gy10 = next(e for e in gy["graveyard_entries"] if e["graveyard_id"] == "GRAVEYARD_010_MHC_NULL_INDIRECT_APC_BYSTANDER_BLINDSPOT")
    assert gy10["severity_level"] == "WARN"
    assert gy10["evaluator_logit_delta"] == -0.25
    assert "IIP-0050" in gy10["why_it_fails"]
    assert "GATE-32" in gy10["why_it_fails"]
    for pm in ("33151102", "33841327", "27798614", "32291282", "20086230", "27920090", "26168013", "24550292"):
        assert pm in gy10["supporting_pmids"]

    dt = v50.load_strict_json_file(DECISION_TREE_PATH)
    blk = dt[v50.DECISION_TREE_KEY]
    assert blk["gate_id"] == "GATE-32"
    assert blk["policy_firewall_never_triggers_trackb_atg"] is True

    # Manifest pins all 5 new public artifacts
    mf = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    arts = mf.get("artifacts") or {}
    for rel in (
        v50.SIDE_CONTRACT_REL,
        v50.VERIFICATION_REL,
        v50.PROTOCOL_DOC_REL,
        "scripts/verify_iip0050_islet_shield_coverage_and_debris_gate.py",
        "tests/test_iip0050_islet_shield_coverage_and_debris_gate.py",
    ):
        assert rel in arts, f"Missing {rel} in manifest.json"

    # Optional private-repo checks (guarded cleanly for public-bundle pytest mode!)
    if DECISIONS_LOG_PATH.exists():
        dl = DECISIONS_LOG_PATH.read_text(encoding="utf-8")
        assert "## DEC-130 —" in dl and "IIP-0050" in dl and "GATE-32" in dl
    if CITATION_CACHE_PATH.exists():
        cc = json.loads(CITATION_CACHE_PATH.read_text(encoding="utf-8"))["pmids"]
        for pm in ("33151102", "33841327", "27798614", "32291282", "27920090", "26168013", "24550292"):
            assert pm in cc and isinstance(cc[pm]["pubdate_year"], str)
    if RANKINGS_PATH.exists():
        rk = json.loads(RANKINGS_PATH.read_text(encoding="utf-8"))
        assert len(rk.get("all_evaluated_combinatorial_stacks", [])) == 2160
