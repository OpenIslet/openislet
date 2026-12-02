#!/usr/bin/env python3
"""
Comprehensive pytest suite for IIP-0051 / DEC-131 / GATE-33 (`Gate 33-HTMPK-AZT-PK`) / GY-002:
  "Bind Designs Y and D hTMPK-F105Y/AZT gates (Y-09 / D1-04) to clinical AZT exposure,
   Marin 2012 counter-evidence, and post-mitotic scope boundaries"
  (Community submission by Hayley / @hsmosshs; GitHub Issue #51)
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

import verify_iip0051_htmpk_azt_switch_gate as v51  # noqa: E402

SIDE_CONTRACT_PATH = ROOT / v51.SIDE_CONTRACT_REL
VERIFICATION_PATH = ROOT / v51.VERIFICATION_REL
PROTOCOL_DOC_PATH = ROOT / v51.PROTOCOL_DOC_REL
DECISION_TREE_PATH = ROOT / v51.DECISION_TREE_REL
GRAVEYARD_PATH = ROOT / v51.GRAVEYARD_REL
DECISIONS_LOG_PATH = ROOT / "docs/PROJECT-DECISIONS-LOG.md"
CITATION_CACHE_PATH = ROOT / "data/raw/doc_citation_metadata_cache.json"
MANIFEST_PATH = ROOT / "manifest.json"


def test_iip0051_side_contract_and_protocol_anchors():
    sc = v51.load_strict_json_file(SIDE_CONTRACT_PATH)
    assert sc["proposal_id"] == "IIP-0051"
    assert sc["decision_id"] == "DEC-131"
    assert sc["gate_id"] == "GATE-33"
    assert sc["gate_alias"] == "Gate 33-HTMPK-AZT-PK"
    assert sc["graveyard_existing_card_amended"] == "GY-002"
    assert sc["graveyard_new_ids_allocated"] == 0
    assert sc["live_headline_delta_pp_today"] == 0.0
    assert sc["contributor_handle"] == "hsmosshs"
    assert sc["contributor_name"] == "Hayley"
    assert sc["dck_bvdu_non_executable_reference_disposition"]["active_weight_pct"] == 0.0
    assert sc["dck_bvdu_non_executable_reference_disposition"]["fasta_staged"] is False
    assert set(sc["verified_pmids"]) == {
        "17375075", "23186165", "22273576", "10390227",
        "18838591", "15371631", "23633667", "24194950", "41690310",
    }

    doc = PROTOCOL_DOC_PATH.read_text(encoding="utf-8")
    for tok in (
        "IIP-0051",
        "DEC-131",
        "Gate 33-HTMPK-AZT-PK",
        "5.6129",
        "4.4903",
        "never a post-mitotic whole-graft erasability substitute",
        "HOLD_HTMPK_SWITCH_UNQUALIFIED",
        "FAIL_GY002_POSTMITOTIC_SCOPE_VIOLATION",
        "primary_aavs1_icasp9_gate_unaffected = true",
        "dihydropyrimidine dehydrogenase",
        "PMID:23186165",
        "PMID:10390227",
        "PMID:18838591",
        "PMID:15371631",
        "PMID:22273576",
        "PMID:23633667",
        "PMID:24194950",
        "PMID:17375075",
        "PMID:41690310",
    ):
        assert tok in doc, f"Missing {tok!r} in GATE-33 protocol doc"


def test_iip0051_pk_anchors_and_receipt_check():
    rep = v51.build_verification_report(ROOT)
    assert rep["all_checks_passed"] is True
    pk = rep["clinical_azt_pk_and_clonogenic_anchors"]
    assert pk["human_300mg_cmax_alone_uM"] == pytest.approx(5.6129, abs=1e-4)
    assert pk["human_300mg_cmax_with_abacavir_uM"] == pytest.approx(4.4903, abs=1e-4)
    assert pk["exact_zero_survivor_clonogenic_trials_for_u95_le_1e_4"] == 29956 or pk["exact_zero_survivor_clonogenic_trials_for_u95_le_1e_4"] == 29957

    cp = subprocess.run(
        [sys.executable, "-B", str(SCRIPTS_DIR / "verify_iip0051_htmpk_azt_switch_gate.py"), "--check"],
        capture_output=True, text=True, check=False,
    )
    assert cp.returncode == 0, f"--check failed: {cp.stdout}\n{cp.stderr}"


def test_iip0051_gate33_cli_and_invariants(tmp_path: Path):
    st = v51.run_gate33_decision_table_self_tests()
    assert st["all_passed"] is True
    assert st["total_cases"] == 10
    assert st["universal_never_postmitotic_substitute_invariant"] is True
    assert st["universal_primary_icasp9_unaffected_invariant"] is True

    # CLI PASS (0)
    p_ok = tmp_path / "ok.json"
    p_ok.write_text(json.dumps(v51._build_valid_obs("DESIGN_D_CLYBL_404BP_CDK1_300_HTMPK_F105Y")), encoding="utf-8")
    r_ok = subprocess.run(
        [sys.executable, "-B", str(SCRIPTS_DIR / "verify_iip0051_htmpk_azt_switch_gate.py"), "--evaluate-azt-switch", str(p_ok)],
        capture_output=True, text=True, check=False,
    )
    assert r_ok.returncode == 0
    d_ok = json.loads(r_ok.stdout)
    assert d_ok["verdict"] == "PASS_GATE33_HTMPK_DIVIDING_SWITCH_QUALIFIED"
    assert d_ok["postmitotic_whole_graft_substitute_authorized"] is False

    # CLI GY-002 FAIL (3)
    o_pm = v51._build_valid_obs()
    o_pm["claimed_as_postmitotic_whole_graft_substitute"] = True
    p_pm = tmp_path / "pm.json"
    p_pm.write_text(json.dumps(o_pm), encoding="utf-8")
    r_pm = subprocess.run(
        [sys.executable, "-B", str(SCRIPTS_DIR / "verify_iip0051_htmpk_azt_switch_gate.py"), "--evaluate-azt-switch", str(p_pm)],
        capture_output=True, text=True, check=False,
    )
    assert r_pm.returncode == 3
    assert json.loads(r_pm.stdout)["verdict"] == "FAIL_GY002_POSTMITOTIC_SCOPE_VIOLATION"

    # CLI Supraphysiologic HOLD (2)
    o_hi = v51._build_valid_obs()
    o_hi["clinical_azt_pk_arm"]["certifying_azt_peak_uM"] = 100.0
    p_hi = tmp_path / "hi.json"
    p_hi.write_text(json.dumps(o_hi), encoding="utf-8")
    r_hi = subprocess.run(
        [sys.executable, "-B", str(SCRIPTS_DIR / "verify_iip0051_htmpk_azt_switch_gate.py"), "--evaluate-azt-switch", str(p_hi)],
        capture_output=True, text=True, check=False,
    )
    assert r_hi.returncode == 2
    assert json.loads(r_hi.stdout)["verdict"] == "HOLD_SUPRAPHYSIOLOGIC_AZT_ONLY_NOT_CLINICAL_PK"


def test_iip0051_gy002_decision_tree_manifest_and_private_guards():
    gy = v51.load_strict_json_file(GRAVEYARD_PATH)
    assert len(gy["graveyard_entries"]) == 10
    assert len(gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]) == 26
    gy2 = next(e for e in gy["graveyard_entries"] if e["graveyard_id"] == "GRAVEYARD_002_LINEAGE_RESTRICTED_G6PC2_OR_INS_ICASP9_SUICIDE_SWITCH")
    assert gy2["severity_level"] == "BLOCK"
    assert gy2["evaluator_logit_delta"] is None
    assert "IIP-0051" in gy2["why_it_fails"]
    assert "GATE-33" in gy2["why_it_fails"]

    dt = v51.load_strict_json_file(DECISION_TREE_PATH)
    blk = dt[v51.DECISION_TREE_KEY]
    assert blk["gate_id"] == "GATE-33"
    assert blk["postmitotic_whole_graft_substitute_authorized"] is False
    assert blk["primary_aavs1_icasp9_gate_unaffected_on_chr13_hold"] is True

    mf = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    arts = mf.get("artifacts") or {}
    for rel in (
        v51.SIDE_CONTRACT_REL,
        v51.VERIFICATION_REL,
        v51.PROTOCOL_DOC_REL,
        "scripts/verify_iip0051_htmpk_azt_switch_gate.py",
        "tests/test_iip0051_htmpk_azt_switch_gate.py",
    ):
        assert rel in arts, f"Missing {rel} in manifest.json"

    if DECISIONS_LOG_PATH.exists():
        dl = DECISIONS_LOG_PATH.read_text(encoding="utf-8")
        assert "## DEC-131 —" in dl and "IIP-0051" in dl and "GATE-33" in dl
    if CITATION_CACHE_PATH.exists():
        cc = json.loads(CITATION_CACHE_PATH.read_text(encoding="utf-8"))["pmids"]
        for pm in ("23186165", "22273576", "10390227", "18838591", "15371631", "23633667", "24194950"):
            assert pm in cc and isinstance(cc[pm]["pubdate_year"], str)
