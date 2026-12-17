"""
CI regression & adversarial verification suite for IIP-0067 / DEC-148 / GATE-44:
Gate 31 (DEC-134 / BPR-14) Time-Resolved pO2 Excursion Cadence, Conservative L95
Integration, Trace Provenance, and Worst-Face Coordinate Companion Gate.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
VERIFIER_PATH = ROOT / "scripts" / "verify_iip0067_po2_excursion_cadence_gate.py"
SIDE_CONTRACT_PATH = (
    ROOT / "data" / "protocols" / "iip0067_po2_excursion_cadence_side_contract_v0.9.0.json"
)
RECEIPT_PATH = (
    ROOT / "data" / "extracted" / "iip0067_po2_excursion_cadence_verification_v0.9.0.json"
)
PROTOCOL_DOC_PATH = ROOT / "docs" / "GATE-44-PO2-EXCURSION-CADENCE-AND-TRACE-PROTOCOL.md"
GATE31_DOC_PATH = ROOT / "docs" / "GATE-31-CAO2-BEAD-HALFLIFE-BARRIER-COUPLED-PROTOCOL.md"
GRAVEYARD_PATH = ROOT / "data" / "graveyard" / "idea_graveyard_v0.5.json"
BLUEPRINT_PATH = ROOT / "ISLET-1-BLUEPRINT.md"
DECISIONS_PATH = ROOT / "docs" / "PROJECT-DECISIONS-LOG.md"
MANIFEST_PATH = ROOT / "manifest.json"


def _load_verifier():
    spec = importlib.util.spec_from_file_location("verify_iip0067_gate44_test", VERIFIER_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_01_verifier_self_tests_and_receipt_parity() -> None:
    mod = _load_verifier()
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    live_receipt = mod.build_receipt(sc)
    disk_receipt = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))

    assert live_receipt["overall_status"] == "PASSED"
    assert live_receipt["self_tests_total"] == 31
    assert live_receipt["self_tests_passed"] == 31
    assert live_receipt["live_odds_delta_pp"] == 0.0
    assert live_receipt["zero_lims_touch_wetlab_contract_not_imported"] is True
    assert live_receipt == disk_receipt


def test_02_determinism_under_minus_B_and_minus_O_B() -> None:
    p1 = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--check"],
        capture_output=True,
        text=True,
        check=True,
    )
    p2 = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--check"],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "PASS: GATE-44 (IIP-0067 / DEC-148) self_tests=31/31" in p1.stdout
    assert p1.stdout == p2.stdout


def test_03_cli_evaluate_lot_exit_codes_and_strict_json_rejection(tmp_path: Path) -> None:
    mod = _load_verifier()
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    passing_lot = mod.build_reference_passing_gate44_lot()

    # A valid trace does not clear the geometry hold
    p_pass = tmp_path / "pass.json"
    p_pass.write_text(json.dumps(passing_lot), encoding="utf-8")
    r_pass = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--evaluate-lot", str(p_pass)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_pass.returncode == 2
    out_pass = json.loads(r_pass.stdout)
    assert out_pass["holds"] == ["HOLD_GATE31_MEASURED_GEOMETRY_SOP_UNRATIFIED"]
    assert out_pass["release_authorizing"] is False

    # Exit 2 on coarse daily sampling (64 h / 0.80x decimation)
    coarse_lot = dict(passing_lot)
    coarse_lot["obs_cao2_release_half_life_h"] = 64.0
    coarse_lot["obs_hour0_to_24h_o2_delivery_ratio"] = 0.80
    coarse_lot["obs_paired_blocks"] = [
        {"limited_h": 62.0, "open_sink_h": 44.5},
        {"limited_h": 63.2, "open_sink_h": 45.8},
        {"limited_h": 64.0, "open_sink_h": 46.4},
        {"limited_h": 64.5, "open_sink_h": 47.0},
        {"limited_h": 65.1, "open_sink_h": 47.4},
        {"limited_h": 65.2, "open_sink_h": 47.9},
    ]
    coarse_lot["obs_po2_below_15mmhg_cumulative_h"] = 0.0
    coarse_lot["obs_po2_min_mmhg"] = 15.0156
    coarse_lot["po2_trace"] = {
        **passing_lot["po2_trace"],
        "sensor_po2_u95_mmhg": 0.05,
        "times_h": [0.0, 24.0, 48.0, 72.0],
        "po2_mmhg": [17.6768, 15.4066, 15.0656, 18.6705],
        "declared_n_samples": 4,
        "declared_max_intersample_gap_h": 24.0,
    }
    p_hold = tmp_path / "hold_coarse.json"
    p_hold.write_text(json.dumps(coarse_lot), encoding="utf-8")
    r_hold = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--evaluate-lot", str(p_hold)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_hold.returncode == 2
    out_hold = json.loads(r_hold.stdout)
    assert out_hold["release_authorizing"] is False
    assert any("HOLD_DEC134_EXCURSION_CADENCE_UNSPECIFIED_OR_TOO_COARSE" in h for h in out_hold["holds"])

    # Exit 3 on hard stop (> 4.0 h sub-15 excursion)
    breach_ps = list(passing_lot["po2_trace"]["po2_mmhg"])
    for h in range(25, 33):
        breach_ps[h] = 14.20
    breach_lot = dict(
        passing_lot,
        obs_po2_below_15mmhg_cumulative_h=9.0,
        obs_po2_min_mmhg=13.70,
        po2_trace={**passing_lot["po2_trace"], "po2_mmhg": breach_ps},
    )
    p_fail = tmp_path / "fail_breach.json"
    p_fail.write_text(json.dumps(breach_lot), encoding="utf-8")
    r_fail = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--evaluate-lot", str(p_fail)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_fail.returncode == 3
    out_fail = json.loads(r_fail.stdout)
    assert out_fail["release_authorizing"] is False
    assert any("FAIL_DEC134_PO2_BELOW_15MMHG_EXCURSION_EXCEEDS_4H_CAP" in x for x in out_fail["hard_stops"])

    # Duplicate JSON key & NaN rejected fail-closed (exit 2)
    p_dup = tmp_path / "dup.json"
    p_dup.write_text('{"design_family": "X", "design_family": "B"}', encoding="utf-8")
    r_dup = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--evaluate-lot", str(p_dup)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_dup.returncode == 2
    assert "Duplicate JSON object key" in r_dup.stdout

    p_nan = tmp_path / "nan.json"
    p_nan.write_text('{"design_family": "X", "obs_po2_min_mmhg": NaN}', encoding="utf-8")
    r_nan = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--evaluate-lot", str(p_nan)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_nan.returncode == 2
    assert "Non-finite JSON constant" in r_nan.stdout

    # Non-CaO2 Design B returns exit 0 NOT_APPLICABLE_NON_CAO2_ROUTE without requiring numpy/Gate 31
    p_b = tmp_path / "design_b.json"
    p_b.write_text(json.dumps({"design_family": "B", "product_route_id": "ROUTE2_ZERO_CAO2_DESIGN_B"}), encoding="utf-8")
    r_b = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--evaluate-lot", str(p_b), "--no-gate31-co-check"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_b.returncode == 0
    out_b = json.loads(r_b.stdout)
    assert out_b["verdict"] == "NOT_APPLICABLE_NON_CAO2_ROUTE"
    assert out_b["applicable"] is False
    assert sc["live_odds_delta_pp"] == 0.0

    # REM-05 / ASTRA-02 CLI check: --no-gate31-co-check on lethal lot MUST return release_authorizing=False & DIAGNOSTIC_TRACE_ONLY
    p_lethal = tmp_path / "lethal_lot.json"
    p_lethal.write_text(
        json.dumps({**passing_lot, "catalase_uniprot_accession": "BOVINE_P00432", "obs_islet_plane_h2o2_max_uM": 50.0}),
        encoding="utf-8",
    )
    r_diag = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--evaluate-lot", str(p_lethal), "--no-gate31-co-check"],
        capture_output=True,
        text=True,
        check=False,
    )
    out_diag = json.loads(r_diag.stdout)
    assert out_diag["release_authorizing"] is False
    assert out_diag["component_scope"] == "DIAGNOSTIC_TRACE_ONLY"
    assert out_diag["verdict"] == "PASS_GATE_44_DIAGNOSTIC_TRACE_ONLY"


def test_04_graveyard_37_rules_preserved_and_gy031_amended_in_place() -> None:
    gy = json.loads(GRAVEYARD_PATH.read_text(encoding="utf-8"))
    grid = gy["graveyard_entries"]
    offgrid = gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]
    assert len(grid) == 10
    assert len(offgrid) >= 27
    assert len(grid) + len(offgrid) >= 37

    gy31 = [g for g in offgrid if g.get("graveyard_card_id") == "GY-031"]
    assert len(gy31) == 1
    card = gy31[0]
    assert card["guardrail_id"] == "OFFGRID_GUARD_021_DECOUPLED_CAO2_BEAD_SIZE_AND_RELEASE_HALFLIFE_GATING"
    assert card["severity_level"] == "BLOCK"
    assert card["contribution_id"] == "IIP-0045"
    assay = card["cheapest_falsification_assay"]
    assert "verify_iip0067_po2_excursion_cadence_gate.py" in assay
    assert "GATE-44" in assay
    assert "<= 1.0 h" in assay
    assert "0-72 h" in assay


def test_05_docs_blueprint_decisions_and_manifest_pinning() -> None:
    proto = PROTOCOL_DOC_PATH.read_text(encoding="utf-8")
    g31_doc = GATE31_DOC_PATH.read_text(encoding="utf-8")
    bp = BLUEPRINT_PATH.read_text(encoding="utf-8")
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))

    assert "GATE-44" in proto and "IIP-0067" in proto and "DEC-148" in proto
    assert "FIXED_350UM_2X105UM_BANDS" in proto
    assert "17.10 h" in proto and "30.13 h" in proto
    assert "GATE-44" in g31_doc and "verify_iip0067_po2_excursion_cadence_gate.py" in g31_doc
    assert "Gate 44" in bp and "IIP-0067" in bp and "DEC-148" in bp
    if DECISIONS_PATH.exists():
        dec = DECISIONS_PATH.read_text(encoding="utf-8")
        assert "## DEC-148" in dec and "IIP-0067" in dec

    pinned_map = manifest.get("artifacts", {})
    required_paths = [
        "data/protocols/iip0067_po2_excursion_cadence_side_contract_v0.9.0.json",
        "scripts/verify_iip0067_po2_excursion_cadence_gate.py",
        "data/extracted/iip0067_po2_excursion_cadence_verification_v0.9.0.json",
        "docs/GATE-44-PO2-EXCURSION-CADENCE-AND-TRACE-PROTOCOL.md",
        "tests/test_iip0067_po2_excursion_cadence_gate.py",
    ]
    for rel in required_paths:
        assert rel in pinned_map, f"Missing manifest pin: {rel}"
        actual_sha = hashlib.sha256((ROOT / rel).read_bytes()).hexdigest()
        assert pinned_map[rel]["sha256"] == actual_sha, f"SHA mismatch in manifest for {rel}"


def test_06_red_team_p05_d99_hardstop_and_overflow_guard() -> None:
    mod = _load_verifier()
    assert mod._is_finite_real(10 ** 400) is False
    obs = mod.build_reference_passing_gate44_lot()
    obs.pop("obs_microbead_volume_d99_um", None)
    obs["obs_p05_microbead_volume_d99_um"] = 500.0
    res = mod.evaluate_gate44_po2_excursion_cadence(obs, run_gate31_co_check=False)
    assert res["exit_code"] != 0
    assert res["release_authorizing"] is False
    assert any("50" in h or "d99" in h.lower() for h in res["hard_stops"])

    # LOW-08: Reject leading/trailing whitespace on p05_lot_id rather than silently stripping
    obs_ws = mod.build_reference_passing_gate44_lot()
    obs_ws["p05_lot_id"] = f" {obs_ws['lot_id']} "
    res_ws = mod.evaluate_gate44_po2_excursion_cadence(obs_ws, run_gate31_co_check=True)
    assert res_ws["exit_code"] != 0
    assert res_ws["release_authorizing"] is False
    assert any("FAIL_DEC148_P05_LOT_ID_WHITESPACE_PADDED" in h for h in res_ws["hard_stops"])


def test_07_stage2_redteam_s2_high04_low03_and_low05() -> None:
    """S2-HIGH-04 burst-masking co-check failure, S2-LOW-05 whitespace/None guards, and S2-LOW-03 raw topology interop."""
    mod = _load_verifier()
    obs = mod.build_reference_passing_gate44_lot()

    # S2-HIGH-04: 5/6 blocks bursting at 10.0 h / 23.5 h + 1 outlier 286.0 h / 161.5 h fails GATE-44 co-check
    burst_obs = dict(obs)
    burst_obs["obs_paired_blocks"] = [{"limited_h": 10.0, "open_sink_h": 23.5} for _ in range(5)] + [
        {"limited_h": 286.0, "open_sink_h": 161.5}
    ]
    res_burst = mod.evaluate_gate44_po2_excursion_cadence(burst_obs, run_gate31_co_check=True)
    assert res_burst["exit_code"] == 3
    assert res_burst["release_authorizing"] is False
    assert any("PAIRED_BLOCKS_LIMITED_HALFLIFE_95CI_OUT_OF_WINDOW" in h for h in res_burst["hard_stops"])
    assert any("PAIRED_BLOCKS_REPORTED_LIMITED_SE_NARROWER_THAN_RAW_BLOCKS" in h for h in res_burst["hard_stops"])

    # S2-LOW-05: Reject whitespace-padded lot_id, po2_trace.lot_id, multi_site sensor_id, and explicit None on p05 fields
    obs_ws_lot = dict(obs, lot_id=f" {obs['lot_id']} ")
    r_ws_lot = mod.evaluate_gate44_po2_excursion_cadence(obs_ws_lot, run_gate31_co_check=False)
    assert r_ws_lot["exit_code"] == 3 and any("FAIL_DEC148_LOT_ID_WHITESPACE_PADDED" in h for h in r_ws_lot["hard_stops"])

    obs_ws_trace = dict(obs, po2_trace={**obs["po2_trace"], "lot_id": f" {obs['lot_id']} "})
    r_ws_trace = mod.evaluate_gate44_po2_excursion_cadence(obs_ws_trace, run_gate31_co_check=False)
    assert r_ws_trace["exit_code"] == 3 and any("FAIL_DEC148_TRACE_LOT_ID_WHITESPACE_PADDED" in h for h in r_ws_trace["hard_stops"])

    obs_none_p05 = dict(obs, p05_lot_id=None, obs_p05_microbead_volume_d99_um=None)
    r_none_p05 = mod.evaluate_gate44_po2_excursion_cadence(obs_none_p05, run_gate31_co_check=False)
    assert r_none_p05["exit_code"] == 3
    assert any("FAIL_DEC148_P05_LOT_ID_MISMATCH" in h for h in r_none_p05["hard_stops"])
    assert any("FAIL_DEC148_INVALID_OR_EXCEEDED_P05_MICROBEAD_D99" in h for h in r_none_p05["hard_stops"])

    ps = obs["po2_trace"]["po2_mmhg"]
    obs_ms_ws = dict(
        obs,
        po2_trace={
            **obs["po2_trace"],
            "measurement_site_class": "MULTI_SITE_TISSUE_BAND_WORST_FACE_MIN_TRACE",
            "multi_site_sensor_count": 3,
            "multi_site_aggregation": "POINTWISE_MIN_ACROSS_SENSORS",
            "multi_site_sensor_traces": [
                {"sensor_id": " S1 ", "z_um": -97.5, "po2_mmhg": list(ps)},
                {"sensor_id": "S2", "z_um": -95.0, "po2_mmhg": [p + 0.5 for p in ps]},
                {"sensor_id": "S3", "z_um": 96.0, "po2_mmhg": [p + 1.0 for p in ps]},
            ],
        },
    )
    r_ms_ws = mod.evaluate_gate44_po2_excursion_cadence(obs_ms_ws, run_gate31_co_check=False)
    assert r_ms_ws["exit_code"] == 2 and any("HOLD_DEC148_MULTISITE_RAW_SENSOR_TRACES_INVALID" in h for h in r_ms_ws["holds"])

    # S2-LOW-03: Raw GATE-44 output carries top-level lot_id, product_id, observation_sha256 for direct adapt_gate_envelope interop
    res_raw = mod.evaluate_gate44_po2_excursion_cadence(obs, run_gate31_co_check=True)
    assert res_raw["lot_id"] == obs["lot_id"]
    assert res_raw["product_id"] == "ISLET1_DESIGN_X_V090"
    assert isinstance(res_raw["observation_sha256"], str) and len(res_raw["observation_sha256"]) == 64

    # Cross-design product_id mismatch & non-finite extra payload rejected (never silently dropped)
    r_cross_pid = mod.evaluate_gate44_po2_excursion_cadence({**obs, "design_family": "A", "product_id": "ISLET1_DESIGN_X_V090"})
    assert r_cross_pid["exit_code"] == 3 and any("FAIL_DEC148_DESIGN_PRODUCT_MISMATCH" in h for h in r_cross_pid["hard_stops"])
    r_extra_nan = mod.evaluate_gate44_po2_excursion_cadence({**obs, "extra_unvalidated_metric": float("nan")})
    assert r_extra_nan["exit_code"] == 2 and any("HOLD_DEC148_NONFINITE_OR_UNSERIALIZABLE_PAYLOAD" in h for h in r_extra_nan["holds"])

    # S3-LOW-06: Leading/trailing whitespace on design_family and product_route_id rejected unconditionally (incl. run_gate31_co_check=False)
    for co_flag in (True, False):
        r_ws_des = mod.evaluate_gate44_po2_excursion_cadence({**obs, "design_family": " X "}, run_gate31_co_check=co_flag)
        assert r_ws_des["exit_code"] == 2 and r_ws_des["release_authorizing"] is False
        assert r_ws_des["verdict"] == "HOLD_DEC148_WHITESPACE_PADDED_DESIGN_FAMILY"
        r_ws_rt = mod.evaluate_gate44_po2_excursion_cadence(
            {**obs, "product_route_id": f" {obs['product_route_id']} "}, run_gate31_co_check=co_flag
        )
        assert r_ws_rt["exit_code"] == 2 and r_ws_rt["release_authorizing"] is False
        assert r_ws_rt["verdict"] == "HOLD_DEC148_WHITESPACE_PADDED_PRODUCT_ROUTE_ID"
    r_ws_b = mod.evaluate_gate44_po2_excursion_cadence(
        {"design_family": " B ", "product_route_id": "ROUTE2_ZERO_CAO2_DESIGN_B"}, run_gate31_co_check=False
    )
    assert r_ws_b["exit_code"] == 2 and r_ws_b["verdict"] == "HOLD_DEC148_WHITESPACE_PADDED_DESIGN_FAMILY"

    # Non-CaO2 route with NaN extra key AND applicable route with oversized int (10**400) or non-string dict keys rejected fail-closed
    r_noncao2_nan = mod.evaluate_gate44_po2_excursion_cadence(
        {"design_family": "B", "product_route_id": "ROUTE2_ZERO_CAO2_DESIGN_B", "extra": float("nan")},
        run_gate31_co_check=False,
    )
    assert r_noncao2_nan["exit_code"] == 2 and r_noncao2_nan["release_authorizing"] is False
    assert r_noncao2_nan["verdict"] == "HOLD_DEC148_NONFINITE_OR_UNSERIALIZABLE_PAYLOAD"
    for bad_extra in (10**400, {1: "a"}):
        r_bad_ex = mod.evaluate_gate44_po2_excursion_cadence({**obs, "extra": bad_extra}, run_gate31_co_check=True)
        assert r_bad_ex["exit_code"] == 2 and r_bad_ex["release_authorizing"] is False
        assert r_bad_ex["verdict"] == "HOLD_DEC148_NONFINITE_OR_UNSERIALIZABLE_PAYLOAD"


def test_interpolated_exposure_bound_depends_on_sampling_grid() -> None:
    """A smooth mathematical trace spends 36 h below 15, unseen at hourly maxima."""
    mod = _load_verifier()

    def sample(n: int) -> dict:
        times = [i / n for i in range(72 * n + 1)]
        values = [15 + 0.5 * math.cos(2 * math.pi * t) for t in times]
        return mod.compute_po2_trace_excursion_metrics(times, values, sensor_po2_u95_mmhg=0.1)

    hourly, fine = sample(1), sample(12)
    for row in (hourly, fine):
        assert row["valid"]
        assert row["conservative_upper_bound_h"] >= row["linear_crossing_l95_h"] >= row["linear_crossing_nominal_h"]
    assert hourly["conservative_upper_bound_h"] == 0
    assert math.isclose(fine["linear_crossing_nominal_h"], 36.0)
    assert math.isclose(fine["conservative_upper_bound_raw_h"], 48.0)
    assert fine["min_po2_l95_mmhg"] < hourly["min_po2_l95_mmhg"]


def test_08_r2_oxy_01_multisite_rounding_both_boundaries_and_directions() -> None:
    """R2-OXY-01: Multi-site exact recomputed min governs both 15.0 and 10.0 mmHg floors in both directions."""
    mod = _load_verifier()
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    base = mod.build_reference_passing_gate44_lot()
    n_pts = len(base["po2_trace"]["times_h"])

    def _mk_ms(raw_vec: list[float], sub_vec: list[float], sub_h: float, sub_min: float) -> dict:
        return {
            **base,
            "obs_po2_below_15mmhg_cumulative_h": sub_h,
            "obs_po2_min_mmhg": sub_min,
            "po2_trace": {
                **base["po2_trace"],
                "measurement_site_class": "MULTI_SITE_TISSUE_BAND_WORST_FACE_MIN_TRACE",
                "multi_site_sensor_count": 3,
                "multi_site_aggregation": "POINTWISE_MIN_ACROSS_SENSORS",
                "po2_mmhg": list(sub_vec),
                "multi_site_sensor_traces": [
                    {"sensor_id": "S1", "z_um": -97.5, "po2_mmhg": list(raw_vec)},
                    {"sensor_id": "S2", "z_um": -95.0, "po2_mmhg": [v + 0.5 for v in raw_vec]},
                    {"sensor_id": "S3", "z_um": 96.0, "po2_mmhg": [v + 1.0 for v in raw_vec]},
                ],
            },
        }

    # 15.0 mmHg upward rounding (15.49996 -> 15.5000) MUST still hard-stop
    r_15_up = mod.evaluate_gate44_po2_excursion_cadence(
        _mk_ms([15.49996] * n_pts, [15.5000] * n_pts, 0.0, 15.0), sc, run_gate31_co_check=True
    )
    assert r_15_up["exit_code"] == 3
    assert r_15_up["release_authorizing"] is False
    assert r_15_up["diagnostics"]["multisite_recomputed_min_used"] is True
    assert r_15_up["diagnostics"]["trace_metrics"]["conservative_upper_bound_h"] == 72.0

    # 10.0 mmHg upward rounding (10.49996 -> 10.5000 at t=36h) MUST still hard-stop
    raw_10_up = [17.0] * n_pts
    raw_10_up[36] = 10.49996
    sub_10_up = [17.0] * n_pts
    sub_10_up[36] = 10.5000
    r_10_up = mod.evaluate_gate44_po2_excursion_cadence(
        _mk_ms(raw_10_up, sub_10_up, 2.0, 10.0), sc, run_gate31_co_check=True
    )
    assert r_10_up["exit_code"] == 3
    assert r_10_up["release_authorizing"] is False
    assert any("FAIL_DEC134_PO2_MIN_BREACHES_10MMHG_HARD_FLOOR" in h for h in r_10_up["hard_stops"])

    # Reverse direction: raw above threshold (15.50004 / 10.50004) rounded down (15.49996 / 10.49996) MUST NOT false hard-stop
    r_15_dn = mod.evaluate_gate44_po2_excursion_cadence(
        _mk_ms([15.50004] * n_pts, [15.49996] * n_pts, 0.0, 15.0), sc, run_gate31_co_check=True
    )
    assert r_15_dn["exit_code"] == 2 and r_15_dn["release_authorizing"] is False
    assert r_15_dn["holds"] == ["HOLD_GATE31_MEASURED_GEOMETRY_SOP_UNRATIFIED"]

    raw_10_dn = [17.0] * n_pts
    raw_10_dn[36] = 10.50004
    sub_10_dn = [17.0] * n_pts
    sub_10_dn[36] = 10.49996
    r_10_dn = mod.evaluate_gate44_po2_excursion_cadence(
        _mk_ms(raw_10_dn, sub_10_dn, 2.0, 10.0), sc, run_gate31_co_check=True
    )
    assert r_10_dn["exit_code"] == 2 and r_10_dn["release_authorizing"] is False
    assert r_10_dn["holds"] == ["HOLD_GATE31_MEASURED_GEOMETRY_SOP_UNRATIFIED"]
