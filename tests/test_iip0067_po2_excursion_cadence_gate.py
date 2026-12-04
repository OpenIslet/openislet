"""
CI regression & adversarial verification suite for IIP-0067 / DEC-148 / GATE-44:
Gate 31 (DEC-134 / BPR-14) Time-Resolved pO2 Excursion Cadence, Conservative L95
Integration, Trace Provenance, and Worst-Face Coordinate Companion Gate.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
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
    assert live_receipt["self_tests_total"] == 25
    assert live_receipt["self_tests_passed"] == 25
    assert live_receipt["live_odds_delta_pp"] == 0.0
    assert live_receipt["zero_lims_touch_wetlab_contract_not_imported"] is True
    assert live_receipt == disk_receipt


def test_02_determinism_under_minus_B_and_minus_O_B() -> None:
    p1 = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH)],
        capture_output=True,
        text=True,
        check=True,
    )
    p2 = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH)],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "PASS: GATE-44 (IIP-0067 / DEC-148) self_tests=25/25" in p1.stdout
    assert p1.stdout == p2.stdout


def test_03_cli_evaluate_lot_exit_codes_and_strict_json_rejection(tmp_path: Path) -> None:
    mod = _load_verifier()
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    passing_lot = mod.build_reference_passing_gate44_lot()

    # Exit 0 on passing Route 1 lot
    p_pass = tmp_path / "pass.json"
    p_pass.write_text(json.dumps(passing_lot), encoding="utf-8")
    r_pass = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--evaluate-lot", str(p_pass)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_pass.returncode == 0
    out_pass = json.loads(r_pass.stdout)
    assert out_pass["verdict"] == "PASS_GATE_44_PO2_EXCURSION_CADENCE"
    assert out_pass["release_authorizing"] is True

    # Exit 2 on coarse daily sampling (64 h / 0.80x decimation)
    coarse_lot = dict(passing_lot)
    coarse_lot["obs_cao2_release_half_life_h"] = 64.0
    coarse_lot["obs_hour0_to_24h_o2_delivery_ratio"] = 0.80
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
