#!/usr/bin/env python3
"""
DEC-133 Combined Blueprint Audit Regression Suite (BPR-01 through BPR-19)
=========================================================================
Verifies every code, numerical, protocol, attribution, and frozen-file invariant
established under DEC-133 against both the counterexamples and passing controls
from the combined OpenIslet blueprint audit.

Zero SciPy dependency; runs cleanly under -B and -O -B with -p no:cacheprovider.
"""
from __future__ import annotations

import copy
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import rank_islet1_stacks as rmod  # noqa: E402
import run_layer4_tissue_and_metabolic_twin as l4  # noqa: E402
import run_layer5_personalized_patient_compiler as l5  # noqa: E402
import verify_iip0041_clinical_h1_cd64t_siglec as v41  # noqa: E402
import verify_iip0042_master_multilayer_portfolio_crosswalk as v42  # noqa: E402
import verify_iip0045_cao2_coupled_gate31 as v45  # noqa: E402


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_frozen_lims_side_contracts_pareto_and_line37_invariants() -> None:
    """Frozen Stage-0 LIMS, side contracts, Pareto pin, and ISLET-1-BLUEPRINT.md:37 must remain intact."""
    assert _sha256(ROOT / "scripts/wetlab_contract.py") == "6bb3955530f8f05d3b2e88f7a36c507804ddae2476dd1ebd685e39a945666de2"
    assert _sha256(ROOT / "scripts/ingest_wetlab_results.py") == "e050593675170515382257ce379449db596c87cc06ffc26d31d128e127630cb1"
    assert _sha256(ROOT / "data/protocols/wetlab_endpoint_contract_v0.8.0.json") == "757bc1d9c2722c129cc4fd5962e8995b9f5bc5f7035f8530f5716da9aa2ac26f"
    assert _sha256(ROOT / "data/protocols/iip0041_abx_cd64t_il1rn_side_contract_v0.8.0.json") == "f1f3c43dc0771ccc3459cd51403719762fe5037526b86840111ea3bbf2bf3870"
    assert _sha256(ROOT / "data/protocols/iip0042_portfolio_and_trackb_side_contract_v0.8.0.json") == "de64b1989dae4c8f23d9c5e11543ea2198232b1cd6ac217db03bb907cf1ebc46"
    assert _sha256(ROOT / "data/protocols/iip0044_foundry_v1_3_biologics_side_contract_v0.8.0.json") == "2003eab3e9e41e7752498029e781ea21f39b257a2d9cfcb809bfe6f7f794ad1c"
    assert _sha256(ROOT / "data/extracted/islet1_combinatorial_pareto_and_ladder_v0.8.0.json") == "75025051bfef79dc3b9930e359b2b76d66da730f2e6b0afab06ca951c2875bea"

    bp_lines = (ROOT / "ISLET-1-BLUEPRINT.md").read_text(encoding="utf-8").splitlines()
    assert "Illustrative 4-Hurdle Conditional Engineering Judgements" in bp_lines[36]
    assert "BPR-01" in bp_lines[36]
    assert "BPR-05" in bp_lines[36]


def test_bpr04_pre_retrieval_time_ordering_offsite_split_and_unestimated_population_bound() -> None:
    """BPR-04: pre-retrieval risk invariant across f_retrieval in [0,1]; already-offsite share invariant; u=None -> unestimated."""
    vals = [
        rmod.compute_dose_level_tumor_harm_scenarios_bpr04(
            p_esc_per_psc=1.0e-8,
            n_psc=8.0,
            p_20q=0.0,
            p_meta=1.0e-6,
            f_retrieval=f_ret,
            s_already_offsite=0.5,
            u_omitted_untreated_branch=None,
        )
        for f_ret in (0.0, 0.5, 0.99, 1.0)
    ]
    for v in vals:
        assert math.isclose(v["true_pre_retrieval_conditional_harm"], 1.0799999168e-6, rel_tol=0.0, abs_tol=1e-16)
        assert v["population_wide_pre_retrieval_upper_bound"] is None
        assert v["population_wide_post_retrieval_upper_bound"] is None

    # Already-offsite sensitivity on 1% 20q11.21 mosaic (q_esc = 0.01*1e-4 + 0.99*1e-8 = 1.0099e-6, p_meta=1e-6, f_retrieval=0.99)
    q_mosaic = 0.01 * 1.0e-4 + 0.99 * 1.0e-8
    s0 = rmod.compute_dose_level_tumor_harm_scenarios_bpr04(
        p_esc_per_psc=q_mosaic, n_psc=8.0, p_20q=0.0, p_meta=1.0e-6, f_retrieval=0.99, s_already_offsite=0.0
    )
    s50 = rmod.compute_dose_level_tumor_harm_scenarios_bpr04(
        p_esc_per_psc=q_mosaic, n_psc=8.0, p_20q=0.0, p_meta=1.0e-6, f_retrieval=0.99, s_already_offsite=0.5
    )
    s100 = rmod.compute_dose_level_tumor_harm_scenarios_bpr04(
        p_esc_per_psc=q_mosaic, n_psc=8.0, p_20q=0.0, p_meta=1.0e-6, f_retrieval=0.99, s_already_offsite=1.0
    )
    assert math.isclose(s0["post_retrieval_conditional_harm"], 9.0792e-8, rel_tol=1e-4)
    assert math.isclose(s50["post_retrieval_conditional_harm"], 5.8579e-7, rel_tol=1e-4)
    assert math.isclose(s100["post_retrieval_conditional_harm"], 1.0808e-6, rel_tol=1e-4)

    # At s_already_offsite=1.0, varying f_retrieval from 0.0 to 1.0 leaves already-offsite risk strictly unchanged
    s100_f0 = rmod.compute_dose_level_tumor_harm_scenarios_bpr04(
        p_esc_per_psc=q_mosaic, n_psc=8.0, p_20q=0.0, p_meta=1.0e-6, f_retrieval=0.0, s_already_offsite=1.0
    )
    s100_f1 = rmod.compute_dose_level_tumor_harm_scenarios_bpr04(
        p_esc_per_psc=q_mosaic, n_psc=8.0, p_20q=0.0, p_meta=1.0e-6, f_retrieval=1.0, s_already_offsite=1.0
    )
    assert math.isclose(
        s100_f0["p_meta_already_offsite_component"],
        s100_f1["p_meta_already_offsite_component"],
        abs_tol=1e-16,
    )

    # Regenerated hip_core JSON check
    hip = json.loads((ROOT / "data/protocols/hip_core_fractional_factorial_v0.6.2.json").read_text(encoding="utf-8"))
    m = hip["whole_product_clonogenic_safety_model"]["unconditional_patient_level_tumor_harm_and_two_stage_psc_purge_model_sonnet55_r5"]
    assert math.isclose(m["computed_dose_level_8psc_patient_harm_pre_retrieval"], 1.0799999168e-6, rel_tol=1e-6)
    assert m["computed_reference_patient_harm_upper_bound"] is None
    assert m["population_wide_patient_harm_upper_bound"] is None


def test_bpr18_gate31_explicit_vascular_horizon_and_fail_first_precedence() -> None:
    """BPR-18: missing/null/invalid vascular_midpoint_horizon_h -> HOLD exit 2; explicit 36 vs 60 distinct; hard stops win."""
    ref = v45._reference_passing_lot_fixture()
    lot = copy.deepcopy(ref)
    lot["obs_cao2_release_half_life_h"] = 80.0
    lot["obs_cao2_release_half_life_se_h"] = 1.0
    lot["obs_open_sink_cao2_half_life_h"] = 49.0
    lot["obs_open_sink_cao2_half_life_se_h"] = 1.0

    lot36 = copy.deepcopy(lot)
    lot36["vascular_midpoint_horizon_h"] = 36.0
    r36 = v45.evaluate_gate31_coupled_cao2_lot(lot36)
    # The sensitivity branch clears its window. Unratified geometry still blocks qualification.
    assert r36["verdict"] == "HOLD_GATE_31_INCOMPLETE_OR_TIER1_MARGIN" and r36["exit_code"] == 2
    assert r36["holds"] == ["HOLD_GATE31_MEASURED_GEOMETRY_SOP_UNRATIFIED"]
    assert r36["hard_stops"] == []
    assert r36["component_qualification_passed"] is False and r36["release_authorizing"] is False

    lot60 = copy.deepcopy(lot)
    lot60["vascular_midpoint_horizon_h"] = 60.0
    r60 = v45.evaluate_gate31_coupled_cao2_lot(lot60)
    assert r60["verdict"] == "FAIL_HARD_STOP_GATE_31_COUPLED_CAO2_LOT" and r60["exit_code"] == 3
    assert any("u95=81.9600>limit=68.0_at_t50=60h" in s for s in r60["hard_stops"])

    # Missing -> HOLD exit 2 (NOT silent PASS!)
    lot_miss = copy.deepcopy(lot)
    lot_miss.pop("vascular_midpoint_horizon_h", None)
    rm = v45.evaluate_gate31_coupled_cao2_lot(lot_miss)
    assert rm["verdict"] == "HOLD_GATE_31_INCOMPLETE_OR_TIER1_MARGIN" and rm["exit_code"] == 2
    assert rm["release_authorizing"] is False
    assert any("MISSING_VASCULAR_MIDPOINT_HORIZON_H" in s for s in rm["holds"])

    # Null & invalid -> structured HOLD exit 2 without TypeError
    for bad in (None, "36", 48.0, True):
        lot_bad = copy.deepcopy(lot)
        lot_bad["vascular_midpoint_horizon_h"] = bad
        rb = v45.evaluate_gate31_coupled_cao2_lot(lot_bad)
        assert rb["verdict"] == "HOLD_GATE_31_INCOMPLETE_OR_TIER1_MARGIN" and rb["exit_code"] == 2
        assert rb["release_authorizing"] is False

    # Independent hard failure (H2O2 > 5.0 uM) keeps FAIL precedence even when timing is missing
    lot_hard = copy.deepcopy(lot_miss)
    lot_hard["obs_islet_plane_h2o2_max_uM"] = 5.5
    rh = v45.evaluate_gate31_coupled_cao2_lot(lot_hard)
    assert rh["verdict"] == "FAIL_HARD_STOP_GATE_31_COUPLED_CAO2_LOT" and rh["exit_code"] == 3


def test_bpr16_interface_plane_h2o2_exact_linear_and_constant_controls() -> None:
    """BPR-16: exact z=70.0 um linear reconstruction matches constant/linear controls and distinguishes 70.0 vs 72.5 um."""
    zs_nom = np.linspace(2.5e-4, 192.5e-4, 39)
    const_field = np.full((4, 4, len(zs_nom)), 3.25)
    c_res = v45.reconstruct_interface_plane_h2o2_bpr16(const_field, zs_nom, 70.0e-4)
    assert math.isclose(c_res["interface_h2o2_max_uM"], 3.25, abs_tol=1e-12)
    assert math.isclose(c_res["first_tissue_cell_center_h2o2_max_uM"], 3.25, abs_tol=1e-12)

    lin_z = 10.0 - 0.1 * (zs_nom * 1e4)
    lin_field = np.broadcast_to(lin_z[None, None, :], (4, 4, len(zs_nom))).copy()
    l_res = v45.reconstruct_interface_plane_h2o2_bpr16(lin_field, zs_nom, 70.0e-4)
    assert math.isclose(l_res["interface_h2o2_max_uM"], 3.0, abs_tol=1e-12)
    assert math.isclose(l_res["first_tissue_cell_center_h2o2_max_uM"], 2.75, abs_tol=1e-12)

    g31 = json.loads((ROOT / "data/extracted/iip0045_cao2_coupled_gate31_verification_v0.8.0.json").read_text(encoding="utf-8"))
    cases = g31["live_3d_fvm_conserved_791p5mg_coupled_sweeps"]["bpr16_interface_vs_cell_center_h2o2_audit"]["comparison_cases"]
    c68 = next(c for c in cases if c["t_half_h"] == 68.0 and c["catalase_retention_frac"] == 0.5 and c["dz_um"] == 5.0)
    c34 = next(c for c in cases if c["t_half_h"] == 34.0 and c["catalase_retention_frac"] == 0.5 and c["dz_um"] == 5.0)
    assert math.isclose(c68["barrier_tissue_interface_z70um_h2o2_max_uM"], 2.7069, abs_tol=5e-3)
    assert c68["first_tissue_cell_center_h2o2_max_uM"] < 2.5 < c68["barrier_tissue_interface_z70um_h2o2_max_uM"]
    assert math.isclose(c34["barrier_tissue_interface_z70um_h2o2_max_uM"], 5.4152, abs_tol=5e-3)
    assert c34["first_tissue_cell_center_h2o2_max_uM"] < 5.0 < c34["barrier_tissue_interface_z70um_h2o2_max_uM"]


def test_bpr17_paired_ratio_contrast_correlation_sensitivity_and_controls() -> None:
    """BPR-17: identical marginal summaries (open 41+/-1, lim 76+/-4, n=16) diverge with pairing corr +0.8 vs -0.8."""
    pos = v45.evaluate_gate31c_paired_ratio_contrast_bpr17(
        {"obs_paired_blocks_n": 16, "obs_open_limited_paired_corr": 0.8},
        th_m=76.0, th_se=4.0, os_th_m=41.0, os_th_se=1.0,
    )
    neg = v45.evaluate_gate31c_paired_ratio_contrast_bpr17(
        {"obs_paired_blocks_n": 16, "obs_open_limited_paired_corr": -0.8},
        th_m=76.0, th_se=4.0, os_th_m=41.0, os_th_se=1.0,
    )
    assert math.isclose(pos["contrast_mean_h"], 3.0, abs_tol=1e-12)
    assert math.isclose(pos["contrast_l95_two_sided_h"], 0.1404, abs_tol=5e-4)
    assert math.isclose(pos["contrast_l95_one_sided_h"], 0.6480, abs_tol=5e-4)
    assert pos["clears_95pct_two_sided"] is True

    assert math.isclose(neg["contrast_l95_two_sided_h"], -3.1035, abs_tol=5e-4)
    assert math.isclose(neg["contrast_l95_one_sided_h"], -2.0200, abs_tol=5e-4)
    assert neg["clears_95pct_two_sided"] is False

    # Passing control: tight limited-exchange SE = 0.02 h clears under both rules
    tight = v45.evaluate_gate31c_paired_ratio_contrast_bpr17(
        {"obs_paired_blocks_n": 16, "obs_open_limited_paired_corr": -0.8},
        th_m=76.0, th_se=0.02, os_th_m=41.0, os_th_se=1.0,
    )
    assert tight["clears_95pct_two_sided"] is True

    # Zero-SE raw submission still held by adjudicator
    lot_z = v45._reference_passing_lot_fixture()
    lot_z["obs_cao2_release_half_life_se_h"] = 0.0
    rz = v45.evaluate_gate31_coupled_cao2_lot(lot_z)
    assert rz["verdict"] == "HOLD_GATE_31_INCOMPLETE_OR_TIER1_MARGIN" and rz["exit_code"] == 2


def test_bpr14_time_by_vascular_timing_by_delivery_matrix() -> None:
    """BPR-14: 36 h vs 60 h vascular timing diverges at 0.70 delivery; 64 h / 0.80 clears Gate 31 yet dips < 15 mmHg at h36."""
    g31 = json.loads((ROOT / "data/extracted/iip0045_cao2_coupled_gate31_verification_v0.8.0.json").read_text(encoding="utf-8"))
    m14 = g31["live_3d_fvm_conserved_791p5mg_coupled_sweeps"]["bpr14_time_by_vascular_timing_by_delivery_matrix"]
    b36_h18 = next(r for r in m14["branch_36h_delivery_0p70_t_half_68h"] if r["t_eval_h"] == 18.0)
    b60_h36 = next(r for r in m14["branch_60h_delivery_0p70_t_half_68h"] if r["t_eval_h"] == 36.0)
    b60_100 = next(r for r in m14["branch_60h_delivery_1p00_t_half_68h_passing_control"] if r["t_eval_h"] == 36.0)
    assert math.isclose(b36_h18["worst_face_po2_min_mmhg"], 15.2178, abs_tol=1e-2)
    assert math.isclose(b60_h36["worst_face_po2_min_mmhg"], 13.6761, abs_tol=1e-2)
    assert b60_100["worst_face_po2_min_mmhg"] > 15.0

    ic = m14["interior_gate31_passing_controls"]
    assert math.isclose(ic["t_half_64h_att_0p80_t36h_on_60h_branch"]["worst_face_po2_min_mmhg"], 14.7499, abs_tol=1e-2)
    assert math.isclose(ic["t_half_64h_att_0p80_t36h_on_36h_branch"]["worst_face_po2_min_mmhg"], 18.0900, abs_tol=1e-2)
    assert math.isclose(ic["t_half_58h_att_0p80_t36h_on_60h_branch_passing_control"]["worst_face_po2_min_mmhg"], 15.1593, abs_tol=1e-2)


def test_bpr11_adult_consensus_upper_range_check_and_level2_biochemical_label() -> None:
    """BPR-11: 14-day synthetic hyperglycemic trace fails full ADA consensus (TAR>13.9=8.67% > 5%); flat 6 mM passes."""
    g_day = np.full(1440, 6.0)
    for m in range(20):
        g_day[60 + m] = 6.0 + (15.0 - 6.0) * (m / 20.0)
    g_day[80:200] = 15.0
    for m in range(20):
        g_day[200 + m] = 15.0 - (15.0 - 6.0) * (m / 20.0)
    t_14 = np.arange(0, 14 * 1440 + 1, dtype=float)
    g_14 = np.concatenate([np.tile(g_day, 14), [6.0]])

    res = l4.compute_exact_elapsed_glycemic_metrics_iip_0024(t_14, g_14)
    assert math.isclose(res["tir_3p9_10p0_pct"], 90.123457, abs_tol=1e-3)
    assert math.isclose(res["tar_gt_13p9_pct"], 8.672840, abs_tol=1e-3)
    assert res["tbr_lt_3p9_pct"] == 0.0
    assert res["passes_adult_consensus_tir_and_low_time_only_partial"] is True
    assert res["passes_adult_consensus_context"] is False
    assert res["passes_adult_consensus_full_tir_tbr_tar"] is False
    assert "level2_biochemical_hypoglycemia_lt_3p0_pct" in res

    flat = l4.compute_exact_elapsed_glycemic_metrics_iip_0024(t_14, np.full_like(t_14, 6.0))
    assert flat["passes_adult_consensus_context"] is True
    assert flat["tar_gt_13p9_pct"] == 0.0


def test_bpr15_device_insulin_transit_shape_sensitivity_and_trace_completeness() -> None:
    """BPR-15: identical 4.338527 min half-time shapes diverge across 3.50 mM; mean+median controls pass; short trace unresolved."""
    sens = l4.evaluate_device_insulin_transit_shape_sensitivity_bpr15(dt_max=0.25)
    by_id = {c["curve_id"]: c for c in sens["curves"]}
    assert math.isclose(by_id["published_two_equal_serial_stages"]["simulated_exercise_glucose_nadir_mM"], 3.500480, abs_tol=2e-4)
    assert by_id["published_two_equal_serial_stages"]["passes_3p50_mM_screen"] is True
    assert math.isclose(by_id["one_exponential_passage_same_t50"]["simulated_exercise_glucose_nadir_mM"], 3.457694, abs_tol=2e-4)
    assert by_id["one_exponential_passage_same_t50"]["passes_3p50_mM_screen"] is False
    assert math.isclose(by_id["two_parallel_80pct_fast_20pct_slow_same_t50"]["simulated_exercise_glucose_nadir_mM"], 3.430707, abs_tol=2e-4)
    assert by_id["two_parallel_80pct_fast_20pct_slow_same_t50"]["passes_3p50_mM_screen"] is False
    assert by_id["mean_and_median_matched_50pct_erlang4_50pct_exp"]["passes_3p50_mM_screen"] is True
    assert by_id["mean_and_median_matched_85pct_erlang3_15pct_exp"]["passes_3p50_mM_screen"] is True

    short_trace = l4.evaluate_measured_washout_trace_completeness_bpr15(
        [0.0, 2.0, 4.34, 8.0], [1.0, 0.78, 0.50, 0.28]
    )
    assert short_trace["tail_bounded"] is False
    assert "UNRESOLVED" in short_trace["status"]
    full_trace = l4.evaluate_measured_washout_trace_completeness_bpr15(
        [0.0, 4.34, 10.0, 20.0, 30.0], [1.0, 0.50, 0.10, 0.01, 0.002], mass_recovery_fraction=0.98
    )
    assert full_trace["window_complete"] is True
    assert full_trace["tail_bounded"] is False


def test_bpr09_selected_physical_route_loading_and_forced_pouch_control() -> None:
    """BPR-09: modular 600k & 900k plans at equal 1,500 IEQ/cm2 match; forced 200 cm2 single-pouch stays ~0.41; equal-footprint matches."""
    def _mk(ieq: int, forced_single: bool = False) -> tuple[dict, dict]:
        pt = {
            "patient_id": f"SYN-BPR09-{ieq}-{'F' if forced_single else 'M'}",
            "ancestry": "EUR",
            "nkg2a_neg_kir_educated_nk_fraction": 0.10,
            "pre_existing_gad65_ia2_znt8_t_cell_zscore": 0.2,
            "ifn1_ish_genetic_risk_percentile": 40.0,
            "sirpa_genotype": "V1/V2",
            "recipient_hla_e_genotype": "HLA-E*01:03/*01:03",
            "prescribed_dose_ieq": ieq,
            "single_200cm2_pouch_forced_without_modular_scaling": forced_single,
        }
        return pt, l5.compile_personalized_patient_blueprint(pt)

    pt600, reg600 = _mk(600000, False)
    pt900, reg900 = _mk(900000, False)
    pt300, reg300 = _mk(300000, False)
    pt_forced, reg_forced = _mk(900000, True)

    s600 = l5.evaluate_regimen_survival_probability(pt600, reg600, loading_area_mode="selected_physical_route")
    s900 = l5.evaluate_regimen_survival_probability(pt900, reg900, loading_area_mode="selected_physical_route")
    s300_sel = l5.evaluate_regimen_survival_probability(pt300, reg300, loading_area_mode="selected_physical_route")
    s300_fix = l5.evaluate_regimen_survival_probability(pt300, reg300, loading_area_mode="legacy_fixed_200cm2")
    s_forced = l5.evaluate_regimen_survival_probability(pt_forced, reg_forced, loading_area_mode="selected_physical_route")

    assert math.isclose(s600, s900, abs_tol=1e-12)
    assert math.isclose(s300_sel, s300_fix, abs_tol=1e-12)
    assert math.isclose(s600, s300_sel, abs_tol=1e-12)
    assert s_forced < 0.50


def test_bpr05_and_bpr13_dependence_sensitivity_and_concurrent_activation_flags() -> None:
    """BPR-05 & BPR-13: reproduce 41.42-55.98%, 64.61-67.25%, 65.23-67.90%, positive paired gains, and concurrent Track-B flags."""
    rec = v42.run_all(ROOT, standalone=True)
    b05 = rec["bpr05_cross_stage_dependence_sensitivity"]

    l0 = b05["L0_CORE_3ARM"]
    assert math.isclose(l0["published_independent_cross_stage"]["locked_pct"], 50.7782, abs_tol=1e-3)
    assert math.isclose(l0["feasible_locked_range_pct"][0], 41.4194, abs_tol=5e-3)
    assert math.isclose(l0["feasible_locked_range_pct"][1], 55.9757, abs_tol=5e-3)
    assert l0["locked_crosses_50pct_under_permissible_cross_stage_coupling"] is True
    assert l0["constraints_preserved"]["max_abs_arm_marginal_err_across_all_extremes"] < 1e-10

    l3b = b05["L3B_STACK_STRICT_100PCT_ZERO_DRUG_phi_0p25"]
    assert math.isclose(l3b["published_independent_cross_stage"]["modular_k100_pct"], 66.5731, abs_tol=1e-3)
    assert math.isclose(l3b["feasible_modular_range_pct"][0], 64.6067, abs_tol=5e-3)
    assert math.isclose(l3b["feasible_modular_range_pct"][1], 67.2547, abs_tol=5e-3)
    assert math.isclose(l3b["paired_same_branch_modular_gain_range_pp"][0], 0.1207, abs_tol=5e-3)
    assert math.isclose(l3b["paired_same_branch_modular_gain_range_pp"][1], 3.2064, abs_tol=5e-3)
    assert l3b["paired_modular_strictly_positive_across_feasible_set"] is True

    l3a = b05["L3A_STRICT_ZERODRUG_PLUS_RESET_OMEGA_0P60_phi_0p25"]
    assert math.isclose(l3a["published_independent_cross_stage"]["modular_k100_pct"], 67.2078, abs_tol=1e-3)
    assert math.isclose(l3a["feasible_modular_range_pct"][0], 65.2278, abs_tol=5e-3)
    assert math.isclose(l3a["feasible_modular_range_pct"][1], 67.9014, abs_tol=5e-3)
    assert math.isclose(l3a["paired_same_branch_modular_gain_range_pp"][0], 0.1222, abs_tol=5e-3)
    assert math.isclose(l3a["paired_same_branch_modular_gain_range_pp"][1], 3.2465, abs_tol=5e-3)
    assert l3a["paired_modular_strictly_positive_across_feasible_set"] is True

    # BPR-13: optional-reset row simultaneously carries computed modular estimate, option1_eligible=False, live_activated_today=False
    rows_25 = {r["layer_id"]: r for r in rec["headline_live_eligible_scenarios_strict_no_r3b"]["phi_0p25_central"]}
    opt_reset = rows_25["L3A_STRICT_ZERODRUG_PLUS_RESET_OMEGA_0P60"]
    assert math.isclose(opt_reset["modular_k100_pct"], 67.2078, abs_tol=1e-3)
    assert opt_reset["option1_eligible"] is False
    assert opt_reset["live_activated_today"] is False
    assert "BPR-13 DATED SUPERSESSION" in rec["epistemic_notice"]


def test_bpr19_h1_glycemic_safety_companion_and_bpr06_baseline_attribution() -> None:
    """BPR-19 & BPR-06: same H1 efficacy label with divergent TBR<54 safety; SHE never erased by CGM; LADA unresolved."""
    out = v41.evaluate_h1_glycemic_safety_companion_bpr19([
        {
            "recipient_id": "A_SAFE",
            "cgm_readings_mg_dL_weights": [(130.0, 0.76), (190.0, 0.24)],
            "hba1c_pct": 6.8, "stimulated_c_peptide_positive": True,
            "stimulated_c_peptide_ng_ml": 1.0, "stimulated_c_peptide_cutoff_ng_ml": 0.1,
            "adjudicated_level3_she_count": 0, "cgm_coverage_pct": 100.0, "followup_days": 180,
        },
        {
            "recipient_id": "B_HYPO8PCT",
            "cgm_readings_mg_dL_weights": [(130.0, 0.76), (50.0, 0.08), (260.0, 0.16)],
            "hba1c_pct": 6.8, "stimulated_c_peptide_positive": True,
            "stimulated_c_peptide_ng_ml": 1.0, "stimulated_c_peptide_cutoff_ng_ml": 0.1,
            "adjudicated_level3_she_count": 0, "cgm_coverage_pct": 100.0, "followup_days": 180,
        },
        {
            "recipient_id": "A_WITH_SHE",
            "cgm_readings_mg_dL_weights": [(130.0, 0.76), (190.0, 0.24)],
            "hba1c_pct": 6.8, "stimulated_c_peptide_positive": True,
            "stimulated_c_peptide_ng_ml": 1.0, "stimulated_c_peptide_cutoff_ng_ml": 0.1,
            "adjudicated_level3_she_count": 1, "cgm_coverage_pct": 100.0, "followup_days": 180,
        },
        {
            "recipient_id": "A_LOW_COV",
            "cgm_readings_mg_dL_weights": [(130.0, 0.76), (190.0, 0.24)],
            "hba1c_pct": 6.8, "stimulated_c_peptide_positive": True,
            "stimulated_c_peptide_ng_ml": 1.0, "stimulated_c_peptide_cutoff_ng_ml": 0.1,
            "adjudicated_level3_she_count": 0, "cgm_coverage_pct": 55.0, "followup_days": 180,
        },
    ])
    by_r = {r["recipient_id"]: r for r in out["records"]}
    assert by_r["A_SAFE"]["mean_glucose_mg_dL"] == 144.4 and by_r["B_HYPO8PCT"]["mean_glucose_mg_dL"] == 144.4
    assert by_r["A_SAFE"]["meets_h1_efficacy_benchmark"] is True and by_r["B_HYPO8PCT"]["meets_h1_efficacy_benchmark"] is True
    assert by_r["A_SAFE"]["passes_net_glycemic_safety_companion"] is True
    assert by_r["B_HYPO8PCT"]["passes_net_glycemic_safety_companion"] is False
    assert by_r["B_HYPO8PCT"]["tbr_lt54_pct"] == 8.0 and by_r["B_HYPO8PCT"]["tar_gt250_pct"] == 16.0
    assert by_r["A_WITH_SHE"]["meets_h1_efficacy_benchmark"] is False
    assert by_r["A_WITH_SHE"]["net_glycemic_safety_status"] == "FAIL_LEVEL3_ASSISTED_SHE"
    assert by_r["A_LOW_COV"]["incomplete_sensor_followup"] is True
    assert by_r["A_LOW_COV"]["net_glycemic_safety_status"] == "INCOMPLETE_SENSOR_FOLLOWUP"

    lada = v41.evaluate_bpr06_baseline_attribution({
        "age_at_implantation_years": 42,
        "baseline_endogenous_c_peptide_measurable": True,
        "baseline_exogenous_insulin_u_per_day": 0.0,
        "baseline_severe_hypo_events_prior_12mo": 0,
        "background_care_regimen": "diet_and_cgm",
        "post_implant_c_peptide_positive": True,
    })
    assert lada["attribution_status"] == "ATTRIBUTION_UNRESOLVED"
    assert lada["attribution_label"] == "attribution unresolved"

    peds = v41.evaluate_bpr06_baseline_attribution({
        "age_at_implantation_years": 15,
        "baseline_endogenous_c_peptide_measurable": False,
        "baseline_exogenous_insulin_u_per_day": 42.0,
        "baseline_severe_hypo_events_prior_12mo": 2,
        "background_care_regimen": "hybrid_closed_loop",
        "post_implant_c_peptide_positive": True,
        "delta_tir_pct": 69.0,
        "post_implant_continued_exogenous_insulin": True,
    })
    assert peds["attribution_status"] == "PARTIAL_CLINICAL_BENEFIT_RECOGNIZED_WITH_CONTINUED_INSULIN"


def test_bpr01_02_03_07_08_10_12_13_documentation_remediations() -> None:
    """Verify required attribution, arithmetic, sensitization, ITT, and comparator-table edits in science docs."""
    bp = (ROOT / "ISLET-1-BLUEPRINT.md").read_text(encoding="utf-8")
    assert "dose-matched to the $n=1$" not in bp
    assert "low-dose human precedent" in bp
    assert "51,026 IEQ" in bp and "49.0–68.6%" in bp
    assert "297,000 IEQ" in bp and "`203,000 IEQ` shortfall" in bp and "333.33... cm^2" in bp
    assert "reference design load" in bp
    assert "cPRA" in bp and "post-explant" in bp
    assert "94.8773%" in bp
    assert "Unscored (Outside IS-Free Grid)" in bp
    assert "NCT06832410" in bp and "no posted results" in bp

    g28 = (ROOT / "docs/GATE-28-ABX-CD64T-IL1RN-AND-H1-PROTOCOL.md").read_text(encoding="utf-8")
    assert "H1_CMC_ATTEMPTED_LOT_READINESS" in g28
    assert "H1_full_ITT" not in g28
    assert "BPR-01" in g28 and "BPR-06" in g28 and "BPR-08" in g28 and "BPR-19" in g28

    g30 = (ROOT / "docs/GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md").read_text(encoding="utf-8")
    assert "Dated Supersession Note (`2026-12-02`, `BPR-13`)" in g30
    assert "option1_eligible: false" in g30 and "live_activated_today: false" in g30

    ms = (ROOT / "docs/ISLET-1-MASTER-SPEC-v0.1.md").read_text(encoding="utf-8")
    assert "BPR-12" in ms and "BPR-10" in ms and "BPR-15" in ms


def test_dec134_locked_stage0_bench_specs_gate31_and_washout() -> None:
    """DEC-134: verify all 5 locked Stage-0 bench specs (BPR-14..18) and side-contract metadata."""
    # 1. DEC-134 control pending geometry ratification (60 h branch, <=4 h sub-15, >=10 mmHg, z=70 um, n>=6 paired blocks)
    base = v45._reference_dec134_stage0_release_lot_fixture()
    ok = v45.evaluate_gate31_stage0_release_dec134(base)
    assert ok["verdict"] == "HOLD_GATE_31_INCOMPLETE_OR_TIER1_MARGIN" and ok["exit_code"] == 2
    assert ok["holds"] == ["HOLD_GATE31_MEASURED_GEOMETRY_SOP_UNRATIFIED"]
    assert ok["hard_stops"] == [] and ok["component_qualification_passed"] is False
    assert ok["release_authorizing"] is False and ok["authority_scope"] == "COMPONENT_QUALIFICATION_ONLY"
    assert ok["policy_decision_id"] == "DEC-134"
    assert ok["diagnostics"]["dec134_stage0_bench_policy"]["dec134_legacy_36h_default_physical_lots_count"] == 0

    # BPR-14: 36 h branch is sensitivity-only -> HOLD (never authorizes release)
    r36 = v45.evaluate_gate31_stage0_release_dec134({**base, "vascular_midpoint_horizon_h": 36.0})
    assert r36["exit_code"] == 2 and r36["release_authorizing"] is False
    assert set(r36["holds"]) == {
        "DEC134_36H_IS_SENSITIVITY_ONLY_60H_PRIMARY_REQUIRED", "HOLD_GATE31_MEASURED_GEOMETRY_SOP_UNRATIFIED"
    }

    # BPR-14: sub-15 mmHg excursion > 4.0 h or min pO2 < 10.0 mmHg -> FAIL_HARD_STOP (exit 3)
    r_exc = v45.evaluate_gate31_stage0_release_dec134({**base, "obs_po2_below_15mmhg_cumulative_h": 4.25})
    assert r_exc["exit_code"] == 3 and r_exc["release_authorizing"] is False
    assert any("DEC134_PO2_BELOW_15MMHG_EXCURSION_EXCEEDS_4H_CAP" in s for s in r_exc["hard_stops"])

    r_hyp = v45.evaluate_gate31_stage0_release_dec134({**base, "obs_po2_min_mmhg": 9.8})
    assert r_hyp["exit_code"] == 3 and r_hyp["release_authorizing"] is False
    assert any("DEC134_PO2_MIN_BREACHES_10MMHG_HARD_FLOOR" in s for s in r_hyp["hard_stops"])

    # BPR-16: z = 72.5 um cell-center measurement cannot release -> HOLD
    r_z72 = v45.evaluate_gate31_stage0_release_dec134({
        **base,
        "obs_h2o2_measurement_site": "FIRST_TISSUE_CELL_CENTER_Z_72P5_UM",
        "obs_h2o2_z_um": 72.5,
    })
    assert r_z72["exit_code"] == 2 and r_z72["release_authorizing"] is False
    assert any("DEC134_H2O2_NOT_AT_Z70P0_INTERFACE" in h for h in r_z72["holds"])

    # BPR-17: n < 6 paired blocks or unpaired summary -> HOLD; n >= 6 one-sided 95% LCB >= 0 passes
    r_n5 = v45.evaluate_gate31_stage0_release_dec134({**base, "obs_paired_blocks": base["obs_paired_blocks"][:5]})
    assert r_n5["exit_code"] == 2 and r_n5["release_authorizing"] is False
    assert any("DEC134_GATE31C_REQUIRES_PAIRED_BLOCKS_N_GE_6" in h for h in r_n5["holds"])

    r_unpaired = v45.evaluate_gate31_stage0_release_dec134({k: v for k, v in base.items() if k != "obs_paired_blocks"})
    assert r_unpaired["exit_code"] == 2 and r_unpaired["release_authorizing"] is False
    assert any("DEC134_GATE31C_REQUIRES_PAIRED_BLOCKS_N_GE_6" in h for h in r_unpaired["holds"])

    # A fully specified analytical law and a finite trace of that law carry different information.
    ts = [0.25 * i for i in range(121)]  # 0..30 min
    tau_pub = 5.17 / 2.0
    s_pub = [(1.0 + t / tau_pub) * math.exp(-t / tau_pub) for t in ts]
    finite = l4.evaluate_whole_device_washout_gate_dec134(ts, s_pub, mass_recovery_fraction=0.98)
    assert finite["verdict"] == "HOLD_DEC134_INDETERMINATE_TAIL"
    assert finite["mean_transit_min"] is None and finite["residual_fraction"] > 0
    # Compact support control with all three limits attained exactly (densified to satisfy R2-MODEL-02 cadence).
    from fractions import Fraction
    _knots = [(Fraction(0), Fraction(1)), (Fraction(9, 2), Fraction(1, 2)), (Fraction(11), Fraction(1, 10)), (Fraction(29, 2), Fraction(0)), (Fraction(15), Fraction(0))]
    def _pw(t_f: Fraction) -> Fraction:
        for (a, sa), (b, sb) in zip(_knots, _knots[1:]):
            if a <= t_f <= b:
                return sa + (sb - sa) * (t_f - a) / (b - a)
        raise AssertionError(t_f)
    _dense_t = sorted(set([Fraction(i, 2) for i in range(11)] + [Fraction(i) for i in range(6, 16)] + [k[0] for k in _knots]))
    w_pass = l4.evaluate_whole_device_washout_gate_dec134(
        _dense_t, [_pw(t_f) for t_f in _dense_t], mass_recovery_fraction=0.98
    )
    assert w_pass["mean_transit_min"] == 5.50 and w_pass["tail_area_upper_bound_min"] == 0
    assert w_pass["tail_basis"] == "ZERO_AT_REPORTED_RESOLUTION"
    assert w_pass["passes_gate"] is True and w_pass["verdict"] == "PASS_DEC134_WASHOUT_TAIL_GATE"
    assert w_pass["t50_min"] <= 4.50 and w_pass["mean_transit_min"] <= 5.50 and w_pass["t90_min"] <= 11.0

    # Single exponential sharing exact t50 = 4.338527 min -> heavy tail fails DEC-134 (t90 ~ 14.41 min, mean ~ 6.26 min)
    tau_1exp = 4.338527 / math.log(2.0)
    s_1exp = [math.exp(-t / tau_1exp) for t in ts]
    w_fail = l4.evaluate_whole_device_washout_gate_dec134(ts, s_1exp, mass_recovery_fraction=0.98)
    assert w_fail["passes_gate"] is False and w_fail["verdict"] == "FAIL_DEC134_WASHOUT_TAIL_EXCEEDED"

    # Truncated trace ending at 8 min (>10% remaining) -> HOLD
    w_hold = l4.evaluate_whole_device_washout_gate_dec134(ts[:33], s_pub[:33], mass_recovery_fraction=0.98)
    assert w_hold["passes_gate"] is False and w_hold["verdict"] == "HOLD_DEC134_INCOMPLETE_WASHOUT_TRACE"

    # Side contract & Layer-4 atlas DEC-134 metadata parity
    sc = json.loads((ROOT / "data/protocols/iip0045_cao2_coupled_gate31_side_contract_v0.8.0.json").read_text(encoding="utf-8"))
    pol = sc["dec134_locked_stage0_bench_policy"]
    assert pol["decision_id"] == "DEC-134" and pol["live_odds_delta_pp"] == 0.0
    assert pol["bpr14_vascular_midpoint_policy"]["authoritative_release_branch_h"] == 60.0
    assert pol["bpr16_authoritative_h2o2_coordinate"]["authoritative_z_um"] == 70.0
    assert pol["bpr17_gate31c_paired_design"]["required_paired_blocks_min_n"] == 6
    assert pol["bpr18_legacy_gate31_audit"]["physical_wetlab_lots_admitted_under_removed_36h_default"] == 0

    l4_atlas = json.loads((ROOT / "data/extracted/layer4_tissue_and_metabolic_twin_atlas.json").read_text(encoding="utf-8"))
    b15_gate = l4_atlas["part_b_24h_trihormonal_paracrine_and_whole_body_metabolic_ode"]["device_insulin_transit_shape_sensitivity_bpr15"]["dec134_locked_washout_tail_gate"]
    assert b15_gate["all_passing_controls_pass_dec134"] is True
    assert b15_gate["all_failing_counterexamples_rejected_by_dec134"] is True


def test_dec166_positive_washout_residual_has_no_identifiable_upper_area() -> None:
    """Known full means exceed the cap despite acceptable finite-window timings."""
    import verify_iip0070_stage0_harvest as harvest

    owner = harvest.load_live_dec134_evaluator(ROOT)
    curves = (
        (lambda t: .93 * math.exp(-t / .7) + .05 * math.exp(-t / 8) + .02 * math.exp(-t / 240),
         .93 * .7 + .05 * 8 + .02 * 240, 5.851),
        (lambda t: .95 * math.exp(-t / 3.3) + .05 * math.exp(-t / 55),
         .95 * 3.3 + .05 * 55, 5.885),
        (lambda t: round(.09 + .91 * math.exp(-t), 6), math.inf, math.inf),
        (lambda t: .96 * (1 + t / 2.55) * math.exp(-t / 2.55)
         + .02 * math.exp(-t / 8) + .02 * math.exp(-t / 150),
         .96 * 2 * 2.55 + .02 * 8 + .02 * 150, 8.056),
    )
    for survival, exact_mean, expected in curves:
        assert math.isclose(exact_mean, expected) and exact_mean > 5.5
        for stop in (15, 60):
            times = [i / 4 for i in range(4 * stop + 1)]
            remaining = [survival(t) for t in times]
            kwargs = {"mass_recovery_fraction": 1 - remaining[-1]}
            result = owner(times, remaining, **kwargs)
            ref = harvest._canonical_dec134_parity_reference(times, remaining, **kwargs)
            assert all(result[k] == v for k, v in ref.items())
            assert harvest._validate_dec134_delegate_result(result, ref)[0] is None
            assert result["passes_gate"] is False
            assert result["mean_transit_min"] is None
            assert result["tail_area_upper_bound_min"] is None
            assert result["residual_fraction"] == remaining[-1]
            # Independent composite trapezoid on the uniform quarter-minute grid.
            area = (math.fsum(remaining[1:-1]) + (1 + remaining[-1]) / 2) / 4
            assert math.isclose(result["observed_integral_min"], area)
            if stop == 15:
                if math.isinf(exact_mean):
                    assert remaining[-2:] == [.09, .09]
                    assert math.isclose(area, 2.2647335)
                assert result["t50_min"] <= 4.50 and result["t90_min"] <= 11.0
                assert area < 5.50
            expected_verdict = "FAIL_DEC134_WASHOUT_TAIL_EXCEEDED" if area > 5.50 else "HOLD_DEC134_INDETERMINATE_TAIL"
            assert result["verdict"] == expected_verdict


def test_dec166_no_residual_rounding_or_non_survival_closure() -> None:
    from decimal import Decimal

    gate = l4.evaluate_whole_device_washout_gate_dec134
    # Dense grid satisfying R2-MODEL-02 cadence (<=0.5 min for t<5, <=1.0 min for t>=5)
    times = [i * 0.5 for i in range(11)] + [float(i) for i in range(6, 16)]
    def _base_rem(end_val):
        pts = [(0.0, 1.0), (2.0, 0.5), (5.0, 0.1), (10.0, 0.01), (15.0, 0.0)]
        vals = []
        for t in times[:-1]:
            for (a, sa), (b, sb) in zip(pts, pts[1:]):
                if a <= t <= b:
                    vals.append(sa + (sb - sa) * (t - a) / (b - a))
                    break
        vals.append(end_val)
        return vals
    tiny = gate(times, _base_rem(1e-300), mass_recovery_fraction=1)
    assert tiny["verdict"] == "HOLD_DEC134_INDETERMINATE_TAIL"
    assert tiny["trace_completeness"]["remaining_fraction_at_end"] == 1e-300
    for end in (Decimal("1e-500"), math.nan, math.inf, -.01):
        assert gate(times, _base_rem(end), mass_recovery_fraction=1)["passes_gate"] is False
    reb_vals = _base_rem(0.0)
    reb_vals[-3] = 0.005
    reb_vals[-2] = 0.010
    rebound = gate(times, reb_vals, mass_recovery_fraction=1)
    assert rebound["verdict"] == "HOLD_DEC134_INCOMPLETE_WASHOUT_TRACE"
