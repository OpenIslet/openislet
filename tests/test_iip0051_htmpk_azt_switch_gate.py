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
    assert st["total_cases"] == 14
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
    assert len(gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]) >= 26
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


def test_iip0051_red_team_exposure_span_per_day_auc_poisson_and_overflow() -> None:
    # 1-h spike + 5000-h tail at 0.05 uM rejected (span mismatch & per-day AUC)
    obs_tail = v51._build_valid_obs()
    obs_tail["clinical_azt_pk_arm"]["exposure_time_series_h_uM"] = [[0.0, 5.0], [1.0, 0.05], [5000.0, 0.05]]
    r_tail = v51.evaluate_gate33_htmpk_azt_switch(obs_tail)
    assert r_tail["verdict"] != "PASS_GATE33_HTMPK_DIVIDING_SWITCH_QUALIFIED"

    # Day-1 spike + 6-day washout (0 uM on days 2..7) rejected by per-day AUC floor
    obs_wash = v51._build_valid_obs()
    obs_wash["clinical_azt_pk_arm"]["exposure_time_series_h_uM"] = [[0.0, 5.0], [18.0, 5.0], [20.0, 0.0], [168.0, 0.0]]
    r_wash = v51.evaluate_gate33_htmpk_azt_switch(obs_wash)
    assert r_wash["verdict"] != "PASS_GATE33_HTMPK_DIVIDING_SWITCH_QUALIFIED"

    # O(1) Poisson upper 95% bound for huge k and 10**400 OverflowError guard
    u95 = v51._poisson_upper_95(1_000_000)
    assert 1_001_000.0 < u95 < 1_003_000.0
    assert v51._is_real_number(10 ** 400) is False

    # MEDIUM-05: 167.6-h blind sampling gap rejected even if linear interpolation would fake day AUC >= 5
    obs_gap = v51._build_valid_obs()
    obs_gap["clinical_azt_pk_arm"]["exposure_time_series_h_uM"] = [
        {"time_h": 0.0, "azt_uM": 5.0},
        {"time_h": 0.1, "azt_uM": 5.0},
        {"time_h": 0.2, "azt_uM": 5.0},
        {"time_h": 0.3, "azt_uM": 5.0},
        {"time_h": 0.4, "azt_uM": 5.0},
        {"time_h": 168.0, "azt_uM": 5.0},
    ]
    r_gap = v51.evaluate_gate33_htmpk_azt_switch(obs_gap)
    assert r_gap["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
    assert any("24.0 h" in msg for msg in r_gap["reasons"])

    # MEDIUM-08: Block target_arm_id in {A,B,X,Y,D,Z} and Design-A product_id (case-insensitive)
    for arm_tok in ("A", "B", "X", "Y", "D", "Z", "a", "y"):
        obs_arm = v51._build_valid_obs()
        obs_arm["target_arm_id"] = arm_tok
        r_arm = v51.evaluate_gate33_htmpk_azt_switch(obs_arm)
        assert r_arm["verdict"] == "FAIL_GATE33_RETIRED_ON_WAVE6_PLUS_ARMS", arm_tok
    obs_da = v51._build_valid_obs()
    obs_da["product_id"] = "islet1_design_a_v080_ref"
    assert v51.evaluate_gate33_htmpk_azt_switch(obs_da)["verdict"] == "FAIL_GATE33_RETIRED_ON_WAVE6_PLUS_ARMS"

    # MEDIUM-08: Non-bool optional confirmation flags (including explicit None) rejected
    for path_k, field_k in (
        ("clinical_azt_pk_arm", "intracellular_azt_mp_tp_lcms_verified"),
        ("clonogenic_kill_assay", "matched_10nM_ap1903_icasp9_comparator_included"),
        ("clonogenic_kill_assay", "zero_post_washout_colony_rebound"),
        ("mature_beta_bystander_and_mito_safety", "mitochondrial_dttp_safety_check_passed"),
    ):
        for bad_val in ("false", None):
            obs_nb = v51._build_valid_obs()
            obs_nb[path_k][field_k] = bad_val
            assert v51.evaluate_gate33_htmpk_azt_switch(obs_nb)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    # LOW-09: Tightened 1e-4 tolerance on max_resolvable_l95_log10 rejects +0.02 overclaim
    obs_l95 = v51._build_valid_obs()
    n_eff = 1_000_000 * 0.35
    max_res = __import__("math").log10(n_eff / v51._poisson_upper_95(0))
    obs_l95["clonogenic_kill_assay"]["l95_log10_dividing_kill"] = max_res + 0.02
    assert v51.evaluate_gate33_htmpk_azt_switch(obs_l95)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    # S2-LOW-02: Normalize/block Arm Y / DESIGN_Y / ARM_B / DESIGN_A and all Arm/Design A/B/X/Y/D/D1/D1B/Z variants
    for bad_alias in ("Arm Y", "DESIGN_Y", "ARM_B", "DESIGN_A", "Design-X", "arm d", "ARM-Z-ENSC", "DESIGN_D1B", "D1", "D1B", "D1-B", "ARM_D1", "DESIGN_D1", "Arm D1"):
        for key in ("product_id", "target_arm_id"):
            obs_al = v51._build_valid_obs()
            obs_al[key] = bad_alias
            r_al = v51.evaluate_gate33_htmpk_azt_switch(obs_al)
            assert r_al["verdict"] == "FAIL_GATE33_RETIRED_ON_WAVE6_PLUS_ARMS", (key, bad_alias, r_al)

    # R2-MATH-05: AP1903 comparator cannot exceed resolvable ceiling (6.0 on 1e6*0.35 rejected; explicit comparator denominator supported)
    obs_comp_over = v51._build_valid_obs()
    obs_comp_over["clonogenic_kill_assay"]["ap1903_comparator_l95_log10_kill"] = 6.0
    assert v51.evaluate_gate33_htmpk_azt_switch(obs_comp_over)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    obs_comp_den = v51._build_valid_obs()
    obs_comp_den["clonogenic_kill_assay"].update({
        "comparator_n_plated": 10_000_000,
        "comparator_eta": 0.35,
        "comparator_observed_surviving_colonies": 0,
        "ap1903_comparator_l95_log10_kill": 6.0,
    })
    assert v51.evaluate_gate33_htmpk_azt_switch(obs_comp_den)["verdict"] == "PASS_GATE33_HTMPK_DIVIDING_SWITCH_QUALIFIED"

    obs_comp_den_over = v51._build_valid_obs()
    obs_comp_den_over["clonogenic_kill_assay"].update({
        "comparator_n_plated": 1_000_000,
        "comparator_eta": 0.35,
        "comparator_observed_surviving_colonies": 5,
        "ap1903_comparator_l95_log10_kill": 4.85,  # max resolvable with k=5 is ~4.52
    })
    assert v51.evaluate_gate33_htmpk_azt_switch(obs_comp_den_over)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
