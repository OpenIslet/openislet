"""
Comprehensive pytest suite for IIP-0045 / DEC-125 / GATE-31 / GY-031:
"Bead size and oxygen-release half-life are one coupled gate, not two"
(Community submission by giufra / @frafra013; GitHub Issue #45)
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import verify_iip0045_cao2_coupled_gate31 as v45  # noqa: E402


def _base_lot() -> Dict[str, Any]:
    return v45._reference_passing_lot_fixture()


def test_01_zero_lims_touch_and_playbook_invariance() -> None:
    audit = v45.run_zero_lims_touch_invariance_checks(ROOT)
    assert audit["all_invariants_passed"] is True
    assert audit["wetlab_contract_not_imported"] is True
    assert "wetlab_contract" not in sys.modules
    assert audit["frozen_pareto_sha256"] == v45.EXPECTED_PARETO_SHA256
    assert audit["playbook_sec4120_sha256"] == v45.EXPECTED_PLAYBOOK_SEC4120_SHA256


def test_02_side_contract_and_pinned_verification_artifact() -> None:
    sc_path = ROOT / v45.SIDE_CONTRACT_REL
    ver_path = ROOT / v45.VERIFICATION_REL
    assert sc_path.is_file() and ver_path.is_file()
    sc = json.loads(sc_path.read_text(encoding="utf-8"))
    ver = json.loads(ver_path.read_text(encoding="utf-8"))

    assert sc["proposal_id"] == "IIP-0045"
    assert sc["decision_id"] == "DEC-125"
    assert sc["gate_id"] == "GATE-31"
    assert sc["graveyard_card_id"] == "GY-031"
    assert sc["live_odds_credit_pp"] == 0.0
    assert sc["live_headline_delta_pp_today"] == 0.0
    assert sc["applicable_product_scope"]["applicable_designs"] == ["A", "X"]
    assert "B" in sc["applicable_product_scope"]["excluded_non_cao2_designs"]
    assert ver["side_contract_sha256"] == hashlib.sha256(sc_path.read_bytes()).hexdigest()
    assert ver["live_odds_delta_pp"] == 0.0


def test_03_per_bead_20um_conformal_shell_unbuildability_proof() -> None:
    ledger = v45.compute_per_bead_shell_unbuildability_ledger()
    assert ledger["all_conformal_per_bead_cases_physically_unbuildable"] is True
    cases = {(r["formulation_id"], r["bare_bead_diameter_um"]): r for r in ledger["cases"]}
    dx50 = cases[("Design_X_46p39wt_100um_Lamina", 50.0)]
    lb50 = cases[("Layout_B_31p25wt_119um_Lamina", 50.0)]
    assert dx50["conformal_20um_shell_outer_diameter_um"] == 90.0
    assert dx50["volume_expansion_multiplier"] == pytest.approx(5.832, abs=1e-3)
    assert dx50["coated_beads_lamina_volume_fraction"] > 3.3
    assert lb50["coated_beads_lamina_volume_fraction"] > 4.8
    assert ledger["planar_2x20um_barrier_film_volume_200cm2_cm3"] == pytest.approx(0.8, abs=1e-4)


def test_04_pinned_3d_fvm_burst_cliff_and_third_coupling_o2_lag() -> None:
    ver = json.loads((ROOT / v45.VERIFICATION_REL).read_text(encoding="utf-8"))
    fvm = ver["live_3d_fvm_conserved_791p5mg_coupled_sweeps"]
    assert fvm["max_relative_mass_balance_error"] < 1e-10

    t0_100 = {r["t_half_h"]: r for r in fvm["hour0_burst_h2o2_100pct_catalase_sweep"]}
    assert t0_100[68.0]["islet_plane_h2o2_max_uM"] < 1.2
    assert t0_100[68.0]["passes_h2o2_tier1_2p5uM"] is True
    assert t0_100[34.0]["passes_h2o2_tier1_2p5uM"] is True
    assert t0_100[24.0]["islet_plane_h2o2_max_uM"] > 2.5
    assert t0_100[24.0]["passes_h2o2_tier1_2p5uM"] is False
    assert t0_100[12.0]["islet_plane_h2o2_max_uM"] > 5.0
    assert t0_100[12.0]["passes_h2o2_tier2_5p0uM"] is False
    assert t0_100[4.0]["islet_plane_h2o2_max_uM"] > 15.0

    t0_50 = {r["t_half_h"]: r for r in fvm["hour0_burst_h2o2_50pct_catalase_washout_sweep"]}
    assert t0_50[24.0]["islet_plane_h2o2_max_uM"] > 5.0

    lag = {r["o2_attenuation_factor"]: r for r in fvm["third_coupling_barrier_o2_lag_attenuation_t18h_sweep"]}
    assert lag[1.0]["passes_po2_worst_face_15mmhg"] is True
    assert lag[0.7]["passes_po2_worst_face_15mmhg"] is True
    assert lag[0.5]["passes_po2_worst_face_15mmhg"] is False
    assert lag[0.5]["worst_face_po2_min_mmhg"] < 14.0
    assert lag[0.0]["worst_face_po2_min_mmhg"] < 10.0

    # R2-OXY-02 & R2-OXY-04: Lumped-source per-cell capacity check & joint source-attenuation balance provenance
    prov = fvm["lumped_source_capacity_and_mass_balance_provenance"]
    assert prov["source_spatial_model_class"] == "LUMPED_PERIODIC_UNIT_CELL_SOURCE_SENSITIVITY"
    assert prov["resolved_single_physical_bead_claim"] is False
    assert prov["source_attenuation_semantics"] == "IMPOSED_JOINT_PRECURSOR_H2O2_AND_O2_SOURCE_SCALING"
    assert prov["lumped_source_to_single_50um_sphere_capacity_ratio"] > 2.5
    assert prov["lumped_source_to_outer_shell_capacity_ratio"] > 1.7
    for att_val, row in lag.items():
        assert row["source_spatial_model_class"] == "LUMPED_PERIODIC_UNIT_CELL_SOURCE_SENSITIVITY"
        assert row["source_attenuation_semantics"] == "IMPOSED_JOINT_PRECURSOR_H2O2_AND_O2_SOURCE_SCALING"
        assert row["effective_injected_patient_cao2_equivalent_mg"] + row["unrepresented_or_retained_inventory_remainder_mg"] == pytest.approx(
            row["assumed_initial_patient_cao2_mg"], abs=1e-3
        )


def test_05_gate31_lot_evaluator_pass_hold_fail_matrix() -> None:
    res_pass = v45.evaluate_gate31_coupled_cao2_lot(_base_lot())
    assert res_pass["holds"] == [v45.GEOMETRY_HOLD]
    assert res_pass["exit_code"] == 2
    assert res_pass["component_qualification_passed"] is False
    assert res_pass["release_authorizing"] is False
    assert res_pass["authority_scope"] == "COMPONENT_QUALIFICATION_ONLY"

    # Design A shares the geometry hold
    res_a = v45.evaluate_gate31_coupled_cao2_lot({**_base_lot(), "design_family": "A"})
    assert res_a["exit_code"] == 2 and res_a["component_qualification_passed"] is False
    assert res_a["holds"] == [v45.GEOMETRY_HOLD]
    assert res_a["release_authorizing"] is False

    # Design B carries no CaO2 -> out-of-scope HOLD
    res_b = v45.evaluate_gate31_coupled_cao2_lot({**_base_lot(), "design_family": "B"})
    assert res_b["verdict"] == "HOLD_GATE31_OUT_OF_SCOPE_NON_CAO2_ROUTE"
    assert res_b["component_qualification_passed"] is False
    assert res_b["exit_code"] == 2 and res_b["release_authorizing"] is False

    # Decoupled lot ID between bead PSD and kinetics -> FAIL_HARD_STOP
    res_decoupled = v45.evaluate_gate31_coupled_cao2_lot({**_base_lot(), "kinetics_336h_lot_id": "LOT-OTHER"})
    assert res_decoupled["component_qualification_passed"] is False
    assert res_decoupled["exit_code"] == 3 and res_decoupled["release_authorizing"] is False
    assert any("DECOUPLED_LOT_MISMATCH" in x for x in res_decoupled["hard_stops"])

    # Per-bead conformal shell -> FAIL_HARD_STOP
    res_shell = v45.evaluate_gate31_coupled_cao2_lot({**_base_lot(), "barrier_geometry_mode": "PER_BEAD_CONFORMAL_SHELL"})
    assert res_shell["exit_code"] == 3
    assert any("FORBIDDEN_BARRIER_GEOMETRY_MODE" in x for x in res_shell["hard_stops"])

    # Hydrophobic PDMS shell -> FAIL_HARD_STOP
    res_pdms = v45.evaluate_gate31_coupled_cao2_lot({**_base_lot(), "barrier_geometry_mode": "HYDROPHOBIC_PDMS_RATE_LIMITING_SHELL"})
    assert res_pdms["exit_code"] == 3

    # Non-human catalase -> FAIL_HARD_STOP
    res_xeno = v45.evaluate_gate31_coupled_cao2_lot({**_base_lot(), "catalase_uniprot_accession": "P00432"})
    assert res_xeno["exit_code"] == 3

    # Crystal d99 >= bead d50 -> FAIL_HARD_STOP
    res_crys = v45.evaluate_gate31_coupled_cao2_lot({**_base_lot(), "obs_cao2_crystal_d99_um": 35.0})
    assert res_crys["exit_code"] == 3
    assert any("CAO2_CRYSTAL_D99_NOT_ENCAPSULATED" in x for x in res_crys["hard_stops"])

    # Short burst t_1/2 below 34 h floor -> FAIL_HARD_STOP
    res_burst = v45.evaluate_gate31_coupled_cao2_lot({**_base_lot(), "obs_cao2_release_half_life_h": 28.0})
    assert res_burst["exit_code"] == 3
    assert any("CAO2_HALFLIFE_BURST_BELOW_34H_FLOOR" in x for x in res_burst["hard_stops"])

    # Slow t_1/2 at 60-h vascular horizon (>68 h fails, while <=87 h passes at 36-h horizon)
    res_slow_36 = v45.evaluate_gate31_coupled_cao2_lot(
        {**_base_lot(), "vascular_midpoint_horizon_h": 36.0, "obs_cao2_release_half_life_h": 76.0, "obs_open_sink_cao2_half_life_h": 65.0}
    )
    assert res_slow_36["exit_code"] == 2 and res_slow_36["holds"] == [v45.GEOMETRY_HOLD]
    res_slow_60 = v45.evaluate_gate31_coupled_cao2_lot(
        {**_base_lot(), "vascular_midpoint_horizon_h": 60.0, "obs_cao2_release_half_life_h": 76.0, "obs_open_sink_cao2_half_life_h": 65.0}
    )
    assert res_slow_60["exit_code"] == 3

    # Ginstling-Brounshtein at t50=60 h -> FAIL_HARD_STOP
    res_gb60 = v45.evaluate_gate31_coupled_cao2_lot(
        {**_base_lot(), "vascular_midpoint_horizon_h": 60.0, "obs_cao2_kinetic_law_code": 2}
    )
    assert res_gb60["exit_code"] == 3

    # Third-coupling barrier-induced Hour 0-24 O2 lag (<0.70) -> FAIL_HARD_STOP
    res_lag = v45.evaluate_gate31_coupled_cao2_lot({**_base_lot(), "obs_hour0_to_24h_o2_delivery_ratio": 0.55})
    assert res_lag["exit_code"] == 3
    assert any("BARRIER_INDUCED_EARLY_O2_LAG" in x for x in res_lag["hard_stops"])

    # Tier-1 H2O2 (2.5-5.0 uM) -> HOLD; Tier-2 (>5.0 uM) -> FAIL_HARD_STOP
    res_t1 = v45.evaluate_gate31_coupled_cao2_lot({**_base_lot(), "obs_islet_plane_h2o2_max_uM": 3.0})
    assert res_t1["exit_code"] == 2 and res_t1["release_authorizing"] is False
    res_t2 = v45.evaluate_gate31_coupled_cao2_lot({**_base_lot(), "obs_islet_plane_h2o2_max_uM": 5.2})
    assert res_t2["exit_code"] == 3 and res_t2["release_authorizing"] is False

    # Sealed-chamber-only -> HOLD
    res_sealed = v45.evaluate_gate31_coupled_cao2_lot({**_base_lot(), "kinetics_assay_regime": "SEALED_CHAMBER_ONLY"})
    assert res_sealed["exit_code"] == 2
    assert any("HOLD_SEALED_CHAMBER_ONLY_OPEN_SINK_REQUIRED" in x for x in res_sealed["holds"])

    # Open-sink severe burst <34 h -> FAIL_HARD_STOP
    res_os_burst = v45.evaluate_gate31_coupled_cao2_lot({**_base_lot(), "obs_open_sink_cao2_half_life_h": 26.0})
    assert res_os_burst["exit_code"] == 3


def test_06_strict_json_and_cli_evaluate_lot(tmp_path: Path) -> None:
    good = tmp_path / "good.json"
    good.write_text(json.dumps(_base_lot()), encoding="utf-8")
    proc_ok = subprocess.run(
        [sys.executable, "-B", str(ROOT / "scripts/verify_iip0045_cao2_coupled_gate31.py"), "--evaluate-lot", str(good)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc_ok.returncode == 2
    assert json.loads(proc_ok.stdout)["holds"] == [v45.GEOMETRY_HOLD]
    assert json.loads(proc_ok.stdout)["component_qualification_passed"] is False
    assert json.loads(proc_ok.stdout)["release_authorizing"] is False

    # Duplicate keys rejected fail-closed with exit 2 (zero traceback)
    dup = tmp_path / "dup.json"
    dup.write_text('{"lot_id": "A", "lot_id": "B"}', encoding="utf-8")
    proc_dup = subprocess.run(
        [sys.executable, "-B", str(ROOT / "scripts/verify_iip0045_cao2_coupled_gate31.py"), "--evaluate-lot", str(dup)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc_dup.returncode == 2
    assert "Duplicate JSON object key" in proc_dup.stdout

    # NaN rejected fail-closed with exit 2
    nan_f = tmp_path / "nan.json"
    nan_f.write_text('{"obs_cao2_release_half_life_h": NaN}', encoding="utf-8")
    proc_nan = subprocess.run(
        [sys.executable, "-B", str(ROOT / "scripts/verify_iip0045_cao2_coupled_gate31.py"), "--evaluate-lot", str(nan_f)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc_nan.returncode == 2
    assert "Non-finite" in proc_nan.stdout

    # Failing lot returns exit 3
    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps({**_base_lot(), "barrier_geometry_mode": "PER_BEAD_CONFORMAL_SHELL"}), encoding="utf-8")
    proc_bad = subprocess.run(
        [sys.executable, "-B", str(ROOT / "scripts/verify_iip0045_cao2_coupled_gate31.py"), "--evaluate-lot", str(bad)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc_bad.returncode == 3


def test_07_graveyard_gy031_gy013_and_decision_tree_sync() -> None:
    gy = json.loads((ROOT / v45.GRAVEYARD_REL).read_text(encoding="utf-8"))
    og = gy["off_grid_molecular_dead_end_guardrails"]
    guards = og["guardrails"]
    assert len(gy["graveyard_entries"]) == 10
    assert len(guards) >= 22
    assert int(og["latest_update_decision_id"].split("-")[1]) >= 129

    gy13 = [g for g in guards if g.get("graveyard_card_id") == "GY-013"]
    assert len(gy13) == 1
    assert "planar" in gy13[0]["cheapest_falsification_assay"].lower()

    gy31 = [g for g in guards if g.get("graveyard_card_id") == "GY-031"]
    assert len(gy31) == 1
    assert gy31[0]["guardrail_id"] == v45.GRAVEYARD_GUARDRAIL_ID
    assert gy31[0]["severity_level"] == "BLOCK"
    assert gy31[0]["contribution_id"] == "IIP-0045"

    dt = json.loads((ROOT / v45.DECISION_TREE_REL).read_text(encoding="utf-8"))
    blk = dt.get(v45.DECISION_TREE_KEY)
    assert isinstance(blk, dict)
    assert blk["decision_id"] == "DEC-125"
    assert blk["contribution_id"] == "IIP-0045"
    assert blk["gate_id"] == "GATE-31"
    assert blk["graveyard_card_id"] == "GY-031"


def test_08_68h_pedraza_provenance_repair_in_blueprint_and_playbook() -> None:
    bp = (ROOT / "ISLET-1-BLUEPRINT.md").read_text(encoding="utf-8")
    pb = (ROOT / v45.PLAYBOOK_REL).read_text(encoding="utf-8")
    assert "NOT" in bp and "PMC3306668" in bp and "Gate 31" in bp
    assert "Gate 31" in pb and "PMC3306668" in pb
    assert "carries over from `Pedraza" not in pb
    assert "planar co-cast" in pb.lower()


def test_09_rem17_physical_bounds_uncoupled_blocks_and_mode2_gaming_blocked() -> None:
    base = _base_lot()
    # Inverted PSD (d50 > d99)
    assert v45.evaluate_gate31_coupled_cao2_lot({**base, "obs_microbead_volume_d50_um": 48.0, "obs_microbead_volume_d99_um": 42.0})["exit_code"] == 3
    # Negative H2O2
    assert v45.evaluate_gate31_coupled_cao2_lot({**base, "obs_islet_plane_h2o2_max_uM": -0.5})["exit_code"] == 3
    # day7_catalase > 100%
    assert v45.evaluate_gate31_coupled_cao2_lot({**base, "obs_day7_catalase_retention_pct": 999.0})["exit_code"] == 3
    # pre_cure < day14 retained
    assert v45.evaluate_gate31_coupled_cao2_lot({**base, "pre_cure_catalase_load_iu_333cm2": 50000.0})["exit_code"] == 3
    # Uncoupled obs_paired_blocks mismatch
    dec134 = v45._reference_dec134_stage0_release_lot_fixture()
    dec134_uncoupled = {
        **dec134,
        "obs_paired_blocks": [{"limited_h": 35.0, "open_sink_h": 34.0} for _ in range(6)],
    }
    r_unc = v45.evaluate_gate31_stage0_release_dec134(dec134_uncoupled)
    assert r_unc["release_authorizing"] is False
    assert any("UNCOUPLED_OBS_PAIRED_BLOCKS_SUMMARY_MISMATCH" in h for h in r_unc["holds"])
    # Mode 2 r=1.0, n=1000 gaming blocked
    r_m2 = v45.evaluate_gate31c_paired_ratio_contrast_bpr17(
        {"obs_open_limited_paired_corr": 1.0, "obs_paired_blocks_n": 1000},
        th_m=56.0, th_se=2.0, os_th_m=46.5, os_th_se=1.8,
    )
    assert r_m2["clears_95pct_two_sided"] is False
    assert r_m2["mode"] == "PAIRED_SUMMARY_GAMING_BLOCKED"

    # LOW-05: Upper physical ceilings on obs_hour0_to_24h_o2_delivery_ratio (>10) & obs_cumulative_0_to_72h_o2_demand_fraction (>20)
    r_o24 = v45.evaluate_gate31_coupled_cao2_lot({**base, "obs_hour0_to_24h_o2_delivery_ratio": 15.0})
    assert r_o24["exit_code"] == 3 and any("UNPHYSICAL_EARLY_O2_DELIVERY_RATIO_EXCEEDS_CEILING" in h for h in r_o24["hard_stops"])
    r_o72 = v45.evaluate_gate31_coupled_cao2_lot({**base, "obs_cumulative_0_to_72h_o2_demand_fraction": 25.0})
    assert r_o72["exit_code"] == 3 and any("UNPHYSICAL_CUMULATIVE_72H_O2_DEMAND_FRACTION_EXCEEDS_CEILING" in h for h in r_o72["hard_stops"])
    # Stage-2 regression: whitespace-padded p05_lot_id rejected strictly (parity with GATE-44 LOW-08)
    r_p05_ws = v45.evaluate_gate31_coupled_cao2_lot({**base, "p05_lot_id": f" {base['lot_id']} "})
    assert r_p05_ws["exit_code"] == 3 and any("DECOUPLED_P05_LOT_WHITESPACE_PADDED" in h for h in r_p05_ws["hard_stops"])


def test_10_stage2_redteam_s2_high04_burst_masking_se_fabrication_and_low05_none() -> None:
    """S2-HIGH-04: Reject burst-masking (5/6 blocks at 10.0h/23.5h + 1 outlier 286.0h/161.5h) & fabricated SE narrower than raw blocks; S2-LOW-05: reject explicit None on p05_lot_id / obs_p05_microbead_volume_d99_um & whitespace lot_id."""
    dec134 = v45._reference_dec134_stage0_release_lot_fixture()
    burst_blocks = [{"limited_h": 10.0, "open_sink_h": 23.5} for _ in range(5)] + [
        {"limited_h": 286.0, "open_sink_h": 161.5}
    ]
    burst_lot = {**dec134, "obs_paired_blocks": burst_blocks}

    r_base = v45.evaluate_gate31_coupled_cao2_lot(burst_lot)
    assert r_base["exit_code"] == 3 and r_base["release_authorizing"] is False
    assert any("PAIRED_BLOCKS_LIMITED_HALFLIFE_95CI_OUT_OF_WINDOW" in h for h in r_base["hard_stops"])
    assert any("PAIRED_BLOCKS_OPEN_SINK_HALFLIFE_95CI_OUT_OF_WINDOW" in h for h in r_base["hard_stops"])
    assert any("PAIRED_BLOCKS_REPORTED_LIMITED_SE_NARROWER_THAN_RAW_BLOCKS" in h for h in r_base["hard_stops"])
    assert any("PAIRED_BLOCKS_REPORTED_OPEN_SINK_SE_NARROWER_THAN_RAW_BLOCKS" in h for h in r_base["hard_stops"])

    r_dec = v45.evaluate_gate31_stage0_release_dec134(burst_lot)
    assert r_dec["exit_code"] == 3 and r_dec["release_authorizing"] is False
    assert any("PAIRED_BLOCKS_LIMITED_HALFLIFE_95CI_OUT_OF_WINDOW" in h for h in r_dec["hard_stops"])
    assert any("PAIRED_BLOCKS_REPORTED_LIMITED_SE_NARROWER_THAN_RAW_BLOCKS" in h for h in r_dec["hard_stops"])

    # Fabricated narrower SE even when raw block CI is inside [34, 68] must still fail
    r_fab_se = v45.evaluate_gate31_stage0_release_dec134({
        **dec134,
        "obs_cao2_release_half_life_se_h": 0.1,
        "obs_open_sink_cao2_half_life_se_h": 0.1,
    })
    assert r_fab_se["exit_code"] == 3 and r_fab_se["release_authorizing"] is False
    assert any("PAIRED_BLOCKS_REPORTED_LIMITED_SE_NARROWER_THAN_RAW_BLOCKS" in h for h in r_fab_se["hard_stops"])
    assert any("PAIRED_BLOCKS_REPORTED_OPEN_SINK_SE_NARROWER_THAN_RAW_BLOCKS" in h for h in r_fab_se["hard_stops"])

    # S2-LOW-05: explicit None on p05_lot_id / obs_p05_microbead_volume_d99_um & whitespace lot_id rejected
    base = _base_lot()
    r_none_lot = v45.evaluate_gate31_coupled_cao2_lot({**base, "p05_lot_id": None})
    assert r_none_lot["exit_code"] == 3 and any("DECOUPLED_P05_LOT_MISMATCH" in h for h in r_none_lot["hard_stops"])
    r_none_d99 = v45.evaluate_gate31_coupled_cao2_lot({**base, "obs_p05_microbead_volume_d99_um": None})
    assert r_none_d99["exit_code"] == 3 and any("INVALID_P05_MICROBEAD_D99" in h for h in r_none_d99["hard_stops"])
    r_ws_lot = v45.evaluate_gate31_coupled_cao2_lot({
        **base,
        "lot_id": f" {base['lot_id']} ",
        "bead_psd_lot_id": f" {base['lot_id']} ",
        "barrier_film_lot_id": f" {base['lot_id']} ",
        "kinetics_336h_lot_id": f" {base['lot_id']} ",
        "open_sink_lot_id": f" {base['lot_id']} ",
    })
    assert r_ws_lot["exit_code"] == 3 and any("WHITESPACE_PADDED_LOT_ID_REJECTED" in h for h in r_ws_lot["hard_stops"])

    # Mode 2 (PAIRED_SUMMARY_STUDENT_T) must also enforce Student-t (df=n-1) bounds on half-life windows, not just Z=1.96
    m2_lot = {k: v for k, v in dec134.items() if k != "obs_paired_blocks"}
    m2_lot.update({
        "obs_cao2_release_half_life_h": 42.0,
        "obs_cao2_release_half_life_se_h": 3.5,
        "obs_open_sink_cao2_half_life_h": 41.0,
        "obs_open_sink_cao2_half_life_se_h": 3.5,
        "obs_paired_blocks_n": 6,
        "obs_open_limited_paired_corr": 0.90,
    })
    r_m2_t = v45.evaluate_gate31_stage0_release_dec134(m2_lot)
    assert r_m2_t["exit_code"] == 3 and r_m2_t["release_authorizing"] is False
    assert any("PAIRED_SUMMARY_LIMITED_HALFLIFE_STUDENT_T_95CI_OUT_OF_WINDOW" in h for h in r_m2_t["hard_stops"])
    assert any("PAIRED_SUMMARY_OPEN_SINK_HALFLIFE_STUDENT_T_95CI_OUT_OF_WINDOW" in h for h in r_m2_t["hard_stops"])

    # S3-LOW-04: Extra keys containing NaN / +Inf / -Inf / oversized ints (>10**300) / non-string dict keys rejected fail-closed in BOTH evaluators
    for bad_val in (float("nan"), float("inf"), float("-inf"), {"nested": [float("nan")]}, 10**400, {1: "a"}):
        r_b_nf = v45.evaluate_gate31_coupled_cao2_lot({**base, "extra_unvalidated_metric": bad_val})
        assert r_b_nf["exit_code"] == 2 and r_b_nf["release_authorizing"] is False
        assert r_b_nf["verdict"] == "HOLD_GATE31_NONFINITE_OR_UNSERIALIZABLE_PAYLOAD"
        r_d_nf = v45.evaluate_gate31_stage0_release_dec134({**dec134, "extra_unvalidated_metric": bad_val})
        assert r_d_nf["exit_code"] == 2 and r_d_nf["release_authorizing"] is False
        assert r_d_nf["verdict"] == "HOLD_GATE31_NONFINITE_OR_UNSERIALIZABLE_PAYLOAD"
        assert r_d_nf.get("policy_decision_id") == "DEC-134"
