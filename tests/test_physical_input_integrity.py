"""Synthetic input and decision integrity. No release or physical qualification."""
import importlib.util
import json
import math
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def load(module):
    spec = importlib.util.spec_from_file_location(module, ROOT / "scripts" / (module + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


cadence = load("verify_iip0067_po2_excursion_cadence_gate")
native = cadence._load_gate31_module()
master = load("verify_stage0_master_gate_topology")
wave = load("verify_wave7_cellgemma_2p24_rebase")
early = native.EARLY_RATIO
late = native.LATE_FRACTION


def evaluations(mass=791.49, ratio=0.94, fraction=0.31, modify=None):
    lot = cadence.build_reference_passing_gate44_lot()
    lot.update({early: ratio, late: fraction, "conserved_patient_cao2_inventory_mg": mass})
    lot["o2_delivery_basis"]["cumulative_mmol"] = [
        0.0, ratio * native.NOMINAL_24H_MMOL, fraction * native.GROSS_72H_MMOL,
    ]
    sub = wave._mk_r8_gate31("ISLET1_DESIGN_X_V090", "BANK", lot["lot_id"])
    sub.update({
        early: ratio, late: fraction, "conserved_cao2_loading_mg": mass,
        "hour0_24_o2_ratio_l95": ratio - native.Z_95_TWO_SIDED * lot[early + "_se"],
        "hour0_72_o2_cum_frac_l95": fraction - native.Z_95_TWO_SIDED * lot[late + "_se"],
        "o2_delivery_basis": lot["o2_delivery_basis"],
    })
    if modify:
        modify(lot, sub)
    for adjudicate in (native.evaluate_gate31_stage0_release_dec134, cadence.evaluate_gate44_po2_excursion_cadence):
        result = adjudicate(lot)
        assert result["release_authorizing"] is False
        assert result["exit_code"] == (3 if result["hard_stops"] else 2)
        yield result["hard_stops"], result["holds"]
    fails, holds = [], []
    ok = wave._validate_gate31_quantitative(
        sub, require_coating_stability=False, fails=fails, holds=holds, prefix="TEST",
    )
    assert ok is False
    yield fails, holds


@pytest.mark.parametrize("mass", [751.9, 751.9155, 791.49, 791.5, 831.0645, 831.1])
@pytest.mark.parametrize("window", [24, 72])
def test_stock_bound_from_declared_mass_without_se_credit(mass, window):
    stock = mass / 72.078 / 2
    denominator = 791.49 / 72.078 / 2 * (1 - 2 ** (-24 / 68)) if window == 24 else 8.954764283865808
    cap = stock / denominator
    key = "ratio" if window == 24 else "fraction"
    for value in [math.nextafter(cap, 0), cap, math.nextafter(cap, math.inf)]:
        for failures, holds in evaluations(mass, **{key: value}):
            assert any("EXCEEDS_CEILING" in item for item in failures) == (value > cap)
            assert any("ROUNDING_CONVENTION" in item for item in holds) == (mass in (751.9, 831.1))
            assert native.GEOMETRY_HOLD in holds


@pytest.mark.parametrize("ratio,fraction,mass", [
    (0.94, 0.70, 791.49), (0.94, 1, 791.49), (0.94, 19.9, 791.49),
    (4.7, 0.31, 791.49), (5, 0.31, 831.1), (9.9, 0.31, 791.49), (10.01, 0.31, 791.49),
])
def test_no_lower_limit_can_hide_a_mean_above_inventory(ratio, fraction, mass):
    for failures, _ in evaluations(mass, ratio, fraction):
        assert any("EXCEEDS_CEILING" in f for f in failures)


def test_window_compatibility_distinct_from_stock_and_geometry():
    for failures, holds in evaluations():
        assert not failures and holds == [native.GEOMETRY_HOLD]
    for failures, holds in evaluations(ratio=3):
        assert not failures
        assert "HOLD_GATE31_O2_24H_LOWER_EXCEEDS_72H_UPPER" in holds
    failures, holds = list(evaluations(modify=lambda lot, sub: sub.update(hour0_24_o2_ratio_l95=0.95)))[-1]
    assert not failures and any("LOWER_LIMIT_MISMATCH" in h for h in holds)


@pytest.mark.parametrize("update", [
    {"target_version": "observed_56h"}, {"units": "mol"}, {"hours": [0, 24, 48]},
    {"gross_demand_72h_mmol": True}, {"lot_id": "other"}, {"cumulative_mmol": [0, 1, 1]},
])
def test_trace_and_target_must_match(update):
    for failures, holds in evaluations(modify=lambda lot, sub: lot["o2_delivery_basis"].update(update)):
        assert not failures and any("HOLD_GATE31_O2_" in h for h in holds)


@pytest.mark.parametrize("mode,route,z", [
    ("EXPANDED_390UM_2X125UM_BANDS", "ROUTE_1_CAO2_390UM_EXPANDED_PLANAR_BARRIER", -97.5),
    ("FIXED_350UM_2X105UM_BANDS", "ROUTE_1_CAO2_350UM_COMPRESSED_PLANAR_BARRIER", -85.0),
])
def test_unratified_geometry_never_authorises(mode, route, z):
    def configure(lot, sub):
        for obj in (lot, sub):
            obj.update(product_route_id=route, reconciled_slab_geometry_mode=mode)
            obj["po2_trace"].update(reconciled_slab_geometry_mode=mode, measurement_coordinate_z_um=z)

    for failures, holds in evaluations(modify=configure):
        assert not failures and holds == [native.GEOMETRY_HOLD]
    for other in [None, [], "SUPRAFASCIAL_350UM_CAO2_CATALASE_POUCH", next(
            candidate for candidate in native.ROUTE_BY_MODE.values() if candidate != route)]:
        def mismatch(lot, sub):
            configure(lot, sub)
            lot["product_route_id"] = sub["product_route_id"] = other
        for _, holds in evaluations(modify=mismatch):
            assert any("ROUTE" in item for item in holds)
    for key in ["obs_h2o2_z_um", "obs_open_sink_h2o2_z_um"]:
        def drift(lot, sub):
            configure(lot, sub)
            lot[key] = sub[key] = 72.4
        for _, holds in evaluations(modify=drift):
            assert any("Z70P0_INTERFACE" in h for h in holds)
    for thickness, uncertainty, code in [(20, 0, "INVALID_SE"), (20, 0.5, "THICKNESS_LT_20"), (200, 0.5, "FILMS_ALONE")]:
        def mutate(lot, sub):
            configure(lot, sub)
            sub.update(obs_planar_barrier_film_um_per_face=thickness, obs_planar_barrier_film_se_um=uncertainty)
        failures, holds = list(evaluations(modify=mutate))[-1]
        assert any(code in x for x in failures + holds)
    lot = cadence.build_reference_passing_gate44_lot()
    configure(lot, cadence.build_reference_passing_gate44_lot())
    lot["po2_trace"]["measurement_coordinate_z_um"] = 500.0
    assert any("NON_WORST_FACE" in h for h in cadence.evaluate_gate44_po2_excursion_cadence(lot)["holds"])
    for film, se, reason in [(20, 0, "INVALID_SE"), (20, 0.5, "FILM_LT_20"), (200, 0.5, "FILMS_ALONE")]:
        lot.update(obs_planar_barrier_film_um_per_face=film, obs_planar_barrier_film_se_um=se)
        for adjudicate in [native.evaluate_gate31_stage0_release_dec134, cadence.evaluate_gate44_po2_excursion_cadence]:
            result = adjudicate(lot)
            assert any(reason in x for x in result["holds"] + result["hard_stops"])


def test_binding_is_never_inferred_for_authority():
    lot = cadence.build_reference_passing_gate44_lot()
    evaluate = cadence.evaluate_gate44_po2_excursion_cadence
    assert evaluate(lot)["p05_lot_id_provenance"] == "EXPLICIT"
    for invalid in [None, "", " ", " " + lot["lot_id"], "other"]:
        result = evaluate({**lot, "p05_lot_id": invalid})
        assert result["exit_code"] == 3 and not result["release_authorizing"]
    lot.pop("p05_lot_id")
    result = evaluate(lot)
    assert result["verdict"] == "HOLD_MISSING_P05_LOT_ID"
    assert result["p05_lot_id"] is None and not result["release_authorizing"]
    diagnostic = evaluate(lot, run_gate31_co_check=False)
    assert diagnostic["p05_lot_id_provenance"] == "INFERRED_DIAGNOSTIC_ONLY"
    assert diagnostic["p05_lot_id"] == lot["lot_id"] and not diagnostic["release_authorizing"]


def test_trace_precision_and_modes():
    lot = cadence.build_reference_passing_gate44_lot()
    lot.update(obs_po2_min_mmhg=15.0)
    trace = lot["po2_trace"]
    trace.update(po2_mmhg=[15.5] * 73)
    first = cadence.evaluate_gate44_po2_excursion_cadence(lot)
    trace.update(sensor_po2_u95_mmhg=0.5000001)
    second = cadence.evaluate_gate44_po2_excursion_cadence(lot)
    assert [first["exit_code"], second["exit_code"]] == [2, 3]
    assert first["diagnostics"]["trace_metrics"]["trace_sha256"] != second["diagnostics"]["trace_metrics"]["trace_sha256"]
    assert first["diagnostics"]["trace_replay"]["po2_trace"]["sensor_po2_u95_mmhg"] == 0.5
    def digest(**kwargs):
        return cadence.compute_po2_trace_excursion_metrics([0, 1], [17, 17], **kwargs)["trace_sha256"]
    assert len({digest(sensor_po2_u95_mmhg=0.49), digest(po2_se_mmhg=[0.25, 0.25]),
                digest(po2_se_mmhg=[0.25, 0.25], sensor_po2_u95_mmhg=0.0)}) == 3


def test_master_rejects_tampering_even_when_lot_strings_match():
    topology = json.loads((ROOT/master.TOPOLOGY_REL).read_text())
    plan = master.compute_required_gates(topology, arm_code="A", route_id="R1")
    bank_id = f"BANK-{plan['product_id'][:12]}"
    records = [master._mk_gate_receipt(g, "LOT", plan["product_id"], route_id="R1")
               for g in plan["required_gates"]]
    assert all(row["bank_id"] == bank_id for row in records)
    receipt = next(r for r in records if r["gate_id"] == "GATE-44")
    def evaluate(bank=bank_id):
        return master.evaluate_release_bundle({"lot_id": "LOT", "bank_id": bank, "arm_code": "A", "route_id": "R1",
            "product_id": plan["product_id"], "gate_receipts": records}, topology)
    assert evaluate()["shadow_bundle_consistent"] and not evaluate()["release_authorizing"]
    wrong_bank = evaluate("OTHER-BANK")
    assert not wrong_bank["shadow_bundle_consistent"]
    assert any(reason.startswith("CROSS_BANK_MISMATCH_ON_GATE-44:") for reason in wrong_bank["hard_violations"])
    receipt["p05_lot_id_provenance"] = "INFERRED_DIAGNOSTIC_ONLY"
    assert "GATE44_P05_LOT_BINDING_NOT_EXPLICIT" in evaluate()["hard_violations"]
    receipt["p05_lot_id_provenance"] = "EXPLICIT"
    diag = receipt["diagnostics"]
    diag["trace_replay"]["po2_trace"]["sensor_po2_u95_mmhg"] += 1e-7
    assert "GATE44_TRACE_REPLAY_MISSING_OR_INCONSISTENT" in evaluate()["hard_violations"]
    diag["trace_metrics"]["trace_digest_version"] = "GATE44_TRACE_V1"
    assert not evaluate()["shadow_bundle_consistent"]
