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


def test_iip0060_verifier_passes_all_22_self_tests_and_matches_receipt():
    for flags in (["-B"], ["-O", "-B"]):
        proc = subprocess.run(
            [sys.executable, *flags, str(VERIFIER_PATH), "--check"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=True,
        )
        assert "PASS: GATE-39 (IIP-0060 / DEC-141) self_tests=22/22" in proc.stdout

    receipt = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    assert receipt["overall_status"] == "PASSED"
    assert receipt["self_tests_passed"] == 22
    assert receipt["self_tests_total"] == 22
    assert receipt["live_odds_delta_pp"] == 0.0
    assert receipt["side_contract_sha256"] == _sha256(SIDE_CONTRACT_PATH)


def test_iip0060_zero_event_references_match_exact_binomial_bound():
    from decimal import Decimal
    from scripts import verify_iip0060_cuff_stratum_coverage_gate as verifier

    side = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    for n in (6, 12):
        exact = 1 - Decimal("0.05") ** (Decimal(1) / n)
        reference = side["stratum_requirements"][f"u95_at_n{n}_k0_eta1"]
        assert Decimal(str(reference)) == round(exact, 8)
        assert abs(verifier.clopper_pearson_u95_zero_failures(n) - float(exact)) < 1e-15


def test_iip0060_live_wetlab_contract_audit_facts_reproduced_and_bridged():
    """Live regression proof of both verified defects, disproved claims, and REM-02 DAY28 n=6 bridge."""
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from scripts import wetlab_contract as wetlab
    from scripts import verify_iip0060_cuff_stratum_coverage_gate as g39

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

    # 4. REM-02 end-to-end Zero-LIMS-Touch adapter bridge (CANONICAL_SA_BIOTIN_PEG4MAL_BASELINE + DAY28 n=6)
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    sa_base = {k: v for k, v in base.items() if k not in (
        "obs_cuff_h1a_sec_mals_hexamer_purity_pct", "obs_cuff_h1a_sec_mals_hexamer_purity_se",
        "obs_cuff_unreacted_free_thiol_pct", "obs_cuff_unreacted_free_thiol_se",
    )}
    sa_base["cuff_bioconjugation_arm"] = "CANONICAL_SA_BIOTIN_PEG4MAL_BASELINE"
    batches = []
    for st, n_val in [
        ("NORMAL_DONOR_SERA", 12.0),
        ("HIGH_ANTI_PEG_IGG_GT_500NG_ML", 12.0),
        ("ANTI_SA_POSITIVE_HUMAN_SERA", 12.0),
        ("DAY28_SA_FASL_PRIMED_SERA", 6.0),
    ]:
        obs = {**sa_base, "cuff_serum_challenge_stratum": st, "obs_cuff_serum_donor_count": n_val}
        res_st = wetlab.evaluate_stage0_decision_tree(obs)
        kw = {}
        if st == "HIGH_ANTI_PEG_IGG_GT_500NG_ML":
            kw["donor_anti_peg_igg_ng_ml"] = [520.0 + 30.0 * i for i in range(8)] + [1100.0, 1400.0, 1800.0, 2600.0]
        if st == "DAY28_SA_FASL_PRIMED_SERA":
            kw["paired_pre_vs_day28_anti_sa_fold_values"] = [3.1, 3.5, 4.0, 4.2, 5.1, 6.0]
            assert res_st["resolved_architecture_assignments"]["cuff_humoral_and_hepatocyte_gate_status"] == g39.WETLAB_DAY28_N_HOLD_STATUS
        batches.append(
            g39.adapt_wetlab_contract_cuff_batch(
                res_st,
                lot_id="LOT-SA-BRIDGE-01",
                assembled_device_lot_scope="DEV-SA-BRIDGE-01",
                raw_observations=obs,
                **kw,
            )
        )
    bridged_verdict = g39.evaluate_gate39_cuff_coverage(
        {
            "product_id": "ISLET1_DESIGN_X_V090",
            "lot_id": "LOT-SA-BRIDGE-01",
            "assembled_device_lot_scope": "DEV-SA-BRIDGE-01",
            "cuff_present": True,
            "cuff_bioconjugation_arm": "CANONICAL_SA_BIOTIN_PEG4MAL_BASELINE",
            "stratum_batch_receipts": batches,
        },
        sc,
    )
    assert bridged_verdict["pass"] is True
    assert bridged_verdict["diagnostics"]["day28_adjudication_mode"] == "DAY28_COMPANION_ADJUDICATED_N_6_TO_11"


def test_iip0060_cli_evaluate_lot_mode(tmp_path):
    lot_file = tmp_path / "da_cuff_block.json"
    lot_file.write_text(
        json.dumps(
            {
                "product_id": "ISLET1_DESIGN_A_V080_REF ",
                "cuff_present": True,
                "cuff_bioconjugation_arm": "CUFF_V2_ACELLULAR_SCR1_THBD_CD200",
            }
        ),
        encoding="utf-8",
    )
    proc = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--evaluate-lot", str(lot_file)],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 2
    out = json.loads(proc.stdout)
    assert out["pass"] is False
    assert out["verdict"] == "BLOCK_DESIGN_A_ZERO_ADDITIONAL_BIOLOGIC_BOUNDARY"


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
    # Historical DEC-141 baseline had 36 rules (10 grid + 26 off-grid); allow additive post-DEC-141 growth while asserting zero removals
    assert len(gy["graveyard_entries"]) == 10
    assert len(gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]) >= 26
    assert len(gy["graveyard_entries"]) + len(gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]) >= 36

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


def test_iip0060_red_team_zerosha_crossarm_cli_dup_and_overflow(tmp_path):
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from scripts import verify_iip0060_cuff_stratum_coverage_gate as v60

    assert v60._is_strict_finite_real(10 ** 400) is False
    assert v60._is_sha256_hex("0" * 64) is False

    # CLI rejects duplicate JSON keys strictly
    dup_p = tmp_path / "dup60.json"
    dup_p.write_text('{"product_id": "ISLET1_DESIGN_A_V080_REF", "product_id": "ISLET1_DESIGN_B_V090"}', encoding="utf-8")
    proc_dup = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--evaluate-lot", str(dup_p)],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    assert proc_dup.returncode != 0

    # Cross-arm wetlab receipt spoofing + zero-SHA SA-free receipt rejected
    side39 = json.loads((ROOT / "data/protocols/iip0060_cuff_stratum_coverage_side_contract_v0.9.0.json").read_text(encoding="utf-8"))
    titers = [540.0 + 30.0 * i for i in range(8)] + [1050.0, 1250.0, 1600.0, 2400.0]
    res_bad = v60.evaluate_gate39_cuff_coverage(
        {
            "product_id": "ISLET1_DESIGN_B_V090",
            "lot_id": "LOT-RT-60",
            "assembled_device_lot_scope": "DEV-RT-60",
            "cuff_present": True,
            "cuff_bioconjugation_arm": "CUFF_V2_ACELLULAR_SCR1_THBD_CD200",
            "streptavidin_free_cuff_verified": True,
            "streptavidin_free_verification_evidence": {"residual_sa_ng_per_cm2": 0.0, "assay_receipt_sha256": "0" * 64},
            "stratum_batch_receipts": [
                {
                    "cuff_serum_challenge_stratum": "NORMAL_DONOR_SERA",
                    "lot_id": "LOT-RT-60",
                    "assembled_device_lot_scope": "DEV-RT-60",
                    "single_stratum_status": v60.CLEARED_STATUS,
                    "obs_cuff_serum_donor_count": 12,
                    "obs_cuff_serum_failing_donor_count": 0,
                    "cuff_bioconjugation_arm_from_wetlab": "CUFF_V2_DPR_COVALENT_THBD",
                },
                {
                    "cuff_serum_challenge_stratum": "HIGH_ANTI_PEG_IGG_GT_500NG_ML",
                    "lot_id": "LOT-RT-60",
                    "assembled_device_lot_scope": "DEV-RT-60",
                    "single_stratum_status": v60.CLEARED_STATUS,
                    "obs_cuff_serum_donor_count": 12,
                    "obs_cuff_serum_failing_donor_count": 0,
                    "donor_anti_peg_igg_ng_ml": titers,
                    "anti_peg_donors_ge_1000ng_ml": 4,
                },
            ],
        },
        side39,
    )
    assert res_bad["pass"] is False
    assert any("FAIL_CUFF_CROSS_ARM_RECEIPT_MISMATCH" in r for r in res_bad["reasons"])
    assert any("HOLD_CUFF_SA_FREE_EVIDENCE_MISSING" in r for r in res_bad["reasons"])

    # MEDIUM-03: clopper_pearson_u95_zero_failures(10**400) does not raise OverflowError
    assert v60.clopper_pearson_u95_zero_failures(10 ** 400) == 0.0

    # LOW-03: Malformed non-list stratum_batch_receipts rejected even when cuff_present=False; whitespace lot_id/receipt_id rejected; huge float capped
    res_mal_b = v60.evaluate_gate39_cuff_coverage(
        {"product_id": "ISLET1_DESIGN_B_V090", "cuff_present": False, "stratum_batch_receipts": "not-a-list"},
        side39,
    )
    assert res_mal_b["pass"] is False and res_mal_b["verdict"] == "FAIL_CUFF_CONTRADICTORY_NON_CUFF_DECLARATION"

    res_ws_id = v60.evaluate_gate39_cuff_coverage(
        {
            "product_id": "ISLET1_DESIGN_B_V090",
            "lot_id": " LOT-WS ",
            "assembled_device_lot_scope": "DEV-WS",
            "cuff_present": True,
            "cuff_bioconjugation_arm": "CUFF_V2_ACELLULAR_SCR1_THBD_CD200",
            "streptavidin_free_cuff_verified": True,
            "streptavidin_free_verification_evidence": {"residual_sa_ng_per_cm2": 0.0, "assay_receipt_sha256": "a" * 64},
            "stratum_batch_receipts": [
                {
                    "receipt_id": " REC-WS ",
                    "cuff_serum_challenge_stratum": "NORMAL_DONOR_SERA",
                    "lot_id": " LOT-WS ",
                    "assembled_device_lot_scope": "DEV-WS",
                    "single_stratum_status": v60.CLEARED_STATUS,
                    "obs_cuff_serum_donor_count": 12,
                    "obs_cuff_serum_failing_donor_count": 0,
                }
            ],
        },
        side39,
    )
    assert res_ws_id["pass"] is False
    assert any("HOLD_MALFORMED_LOT_OR_DEVICE_SCOPE_WHITESPACE" in r for r in res_ws_id["reasons"])
    assert any("HOLD_MALFORMED_RECEIPT_ID" in r for r in res_ws_id["reasons"])

    adapted_big = v60.adapt_wetlab_contract_cuff_batch(
        {}, lot_id="L1", assembled_device_lot_scope="D1", raw_observations={"obs_cuff_serum_donor_count": 1e100}
    )
    assert isinstance(adapted_big["obs_cuff_serum_donor_count"], float)

    # Stage-2 regressions: 10**400 donor counts, 10**400 cohort_screened_n, whitespace-padded status & donor_ids rejected
    base_clean = {
        "product_id": "ISLET1_DESIGN_B_V090",
        "lot_id": "LOT-S2-60",
        "assembled_device_lot_scope": "DEV-S2-60",
        "cuff_present": True,
        "cuff_bioconjugation_arm": "DPR_HYDROLYZED_CFH_THBD_FASL_FREE",
        "streptavidin_free_cuff_verified": True,
        "streptavidin_free_verification_evidence": {"residual_sa_ng_per_cm2": 0.02, "assay_receipt_sha256": "a" * 64},
        "stratum_batch_receipts": [
            {
                "receipt_id": "R-NORM",
                "cuff_serum_challenge_stratum": "NORMAL_DONOR_SERA",
                "lot_id": "LOT-S2-60",
                "assembled_device_lot_scope": "DEV-S2-60",
                "single_stratum_status": v60.CLEARED_STATUS,
                "obs_cuff_serum_donor_count": 12,
                "obs_cuff_serum_failing_donor_count": 0,
            },
            {
                "receipt_id": "R-PEG",
                "cuff_serum_challenge_stratum": "HIGH_ANTI_PEG_IGG_GT_500NG_ML",
                "lot_id": "LOT-S2-60",
                "assembled_device_lot_scope": "DEV-S2-60",
                "single_stratum_status": v60.CLEARED_STATUS,
                "obs_cuff_serum_donor_count": 12,
                "obs_cuff_serum_failing_donor_count": 0,
                "donor_anti_peg_igg_ng_ml": [600.0] * 9 + [1200.0, 1500.0, 2000.0],
            },
        ],
    }
    import copy as _copy
    m_big = _copy.deepcopy(base_clean)
    m_big["stratum_batch_receipts"][0]["obs_cuff_serum_donor_count"] = 10 ** 400
    r_big = v60.evaluate_gate39_cuff_coverage(m_big, side39)
    assert r_big["pass"] is False and any("FAIL_CUFF_INVALID_DONOR_COUNTS" in x for x in r_big["reasons"])

    m_pad = _copy.deepcopy(base_clean)
    m_pad["stratum_batch_receipts"][0]["single_stratum_status"] = " " + v60.CLEARED_STATUS + " "
    m_pad["stratum_batch_receipts"][0]["donor_ids"] = [f" D{i} " for i in range(12)]
    r_pad = v60.evaluate_gate39_cuff_coverage(m_pad, side39)
    assert r_pad["pass"] is False
    assert any("FAIL_CUFF_MALFORMED_STATUS_FIELD" in x for x in r_pad["reasons"])
    assert any("FAIL_CUFF_INVALID_DONOR_REGISTRY" in x for x in r_pad["reasons"])

    m_ceil = _copy.deepcopy(base_clean)
    m_ceil["stratum_batch_receipts"][1]["donor_anti_peg_igg_ng_ml"] = [600.0] * 12
    m_ceil["stratum_batch_receipts"][1]["anti_peg_cohort_ceiling_documented"] = True
    m_ceil["stratum_batch_receipts"][1]["anti_peg_cohort_ceiling_evidence"] = {
        "cohort_screened_n": 10 ** 400,
        "max_observed_titer_ng_ml": 600.0,
        "screening_ledger_sha256": "b" * 64,
    }
    r_ceil = v60.evaluate_gate39_cuff_coverage(m_ceil, side39)
    assert r_ceil["pass"] is False and any("HOLD_CUFF_ANTI_PEG_UPPER_TAIL_UNCHARACTERIZED" in x for x in r_ceil["reasons"])

    # S2-MEDIUM-04: cohort_screened_n < n_donors rejected even when >= 50
    m_lt_n = _copy.deepcopy(base_clean)
    m_lt_n["stratum_batch_receipts"][1]["obs_cuff_serum_donor_count"] = 60
    m_lt_n["stratum_batch_receipts"][1]["donor_anti_peg_igg_ng_ml"] = [600.0] * 60
    m_lt_n["stratum_batch_receipts"][1]["anti_peg_cohort_ceiling_documented"] = True
    m_lt_n["stratum_batch_receipts"][1]["anti_peg_cohort_ceiling_evidence"] = {
        "cohort_screened_n": 50,
        "max_observed_titer_ng_ml": 600.0,
        "screening_ledger_sha256": "b" * 64,
    }
    r_lt_n = v60.evaluate_gate39_cuff_coverage(m_lt_n, side39)
    assert r_lt_n["pass"] is False and any("HOLD_CUFF_ANTI_PEG_UPPER_TAIL_UNCHARACTERIZED" in x for x in r_lt_n["reasons"])

    # S2-MEDIUM-04: Non-bool "true"/None on streptavidin_free_cuff_verified and peg_free_cuff_verified rejected on BOTH cuff_present=False and cuff_present=True
    for flag_k in ("streptavidin_free_cuff_verified", "peg_free_cuff_verified"):
        for bad_v in ("true", None, 1):
            r_nc = v60.evaluate_gate39_cuff_coverage(
                {"product_id": "ISLET1_DESIGN_B_V090", "cuff_present": False, flag_k: bad_v},
                side39,
            )
            assert r_nc["pass"] is False and r_nc["verdict"] == "FAIL_CUFF_INVALID_BOOLEAN_FLAG", (flag_k, bad_v, r_nc)
            m_c = _copy.deepcopy(base_clean)
            m_c[flag_k] = bad_v
            r_c = v60.evaluate_gate39_cuff_coverage(m_c, side39)
            assert r_c["pass"] is False and r_c["verdict"] == "FAIL_CUFF_INVALID_BOOLEAN_FLAG", (flag_k, bad_v, r_c)


def test_iip0060_r2_math_01_iipc_06_and_gates_02_regressions():
    """R2-MATH-01: reject forged (n<12, CLEARED_STATUS); R2-IIPC-06: strict > 500 ng/mL; R2-GATES-02: producer_gate_id."""
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from scripts import verify_iip0060_cuff_stratum_coverage_gate as v60

    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    titers_valid = [540.0 + 30.0 * i for i in range(8)] + [1050.0, 1250.0, 1600.0, 2400.0]

    def _b(st: str, n: int, status: str = v60.CLEARED_STATUS, **kw):
        rec = {
            "cuff_serum_challenge_stratum": st,
            "lot_id": "LOT-R2-39",
            "assembled_device_lot_scope": "DEV-R2-39",
            "single_stratum_status": status,
            "obs_cuff_serum_donor_count": n,
            "obs_cuff_serum_failing_donor_count": 0,
        }
        if st == "HIGH_ANTI_PEG_IGG_GT_500NG_ML":
            rec["donor_anti_peg_igg_ng_ml"] = list(titers_valid)
            rec["anti_peg_donors_ge_1000ng_ml"] = 4
        if st == "DAY28_SA_FASL_PRIMED_SERA":
            rec["paired_pre_vs_day28_anti_sa_fold_values"] = [3.2 + 0.4 * i for i in range(n)]
        rec.update(kw)
        return rec

    # Forged DAY28 n=6 CLEARED_STATUS with zero companion safety panel MUST fail
    forged_lot = {
        "product_id": "ISLET1_DESIGN_X_V090",
        "lot_id": "LOT-R2-39",
        "assembled_device_lot_scope": "DEV-R2-39",
        "cuff_present": True,
        "cuff_bioconjugation_arm": "SA_FASL_SA_THBD_PEG_MICROGEL_CUFF",
        "stratum_batch_receipts": [
            _b("NORMAL_DONOR_SERA", 12),
            _b("HIGH_ANTI_PEG_IGG_GT_500NG_ML", 12),
            _b("ANTI_SA_POSITIVE_HUMAN_SERA", 12),
            _b("DAY28_SA_FASL_PRIMED_SERA", 6, status=v60.CLEARED_STATUS),
        ],
    }
    res_forged = v60.evaluate_gate39_cuff_coverage(forged_lot, sc)
    assert res_forged["pass"] is False
    assert res_forged["verdict"] == "FAIL_CUFF_INCONSISTENT_DIRECT_CLEARED_BELOW_PRODUCER_FLOOR"
    assert res_forged["gate_id"] == "GATE-39" and res_forged["producer_gate_id"] == "GATE-39"
    assert res_forged["lot_id"] == "LOT-R2-39" and res_forged["product_id"] == "ISLET1_DESIGN_X_V090"

    # Strict > 500.0 ng/mL rejects 500.0 exactly
    lot_500 = {
        "product_id": "ISLET1_DESIGN_B_V090",
        "lot_id": "LOT-R2-39B",
        "assembled_device_lot_scope": "DEV-R2-39B",
        "cuff_present": True,
        "cuff_bioconjugation_arm": "CUFF_V2_ACELLULAR_SCR1_THBD_CD200",
        "streptavidin_free_cuff_verified": True,
        "streptavidin_free_verification_evidence": {"residual_sa_ng_per_cm2": 0.0, "assay_receipt_sha256": "a" * 64},
        "stratum_batch_receipts": [
            _b("NORMAL_DONOR_SERA", 12, lot_id="LOT-R2-39B", assembled_device_lot_scope="DEV-R2-39B"),
            _b(
                "HIGH_ANTI_PEG_IGG_GT_500NG_ML",
                12,
                lot_id="LOT-R2-39B",
                assembled_device_lot_scope="DEV-R2-39B",
                donor_anti_peg_igg_ng_ml=[500.0] + titers_valid[1:],
            ),
        ],
    }
    res_500 = v60.evaluate_gate39_cuff_coverage(lot_500, sc)
    assert res_500["pass"] is False
    assert res_500["verdict"] == "HOLD_CUFF_ANTI_PEG_TITER_VECTOR_MISSING_OR_INVALID"
