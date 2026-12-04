"""
CI regression & adversarial verification suite for IIP-0068 / DEC-149 / GATE-45:
Gate 32 Part A Operational Unblocked Definition, Stratified On-Target Clopper-Pearson
Adjudication, Off-Target Specificity Control Validation, Unrelated-Recall Control,
and Live Gate 32 -> Gate 36 Producer-Consumer Round-Trip Bridge.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
VERIFIER_PATH = ROOT / "scripts" / "verify_iip0068_gate32_parta_stratified_and_gate36_bridge.py"
SIDE_CONTRACT_PATH = (
    ROOT / "data" / "protocols" / "iip0068_gate32_parta_stratified_and_gate36_bridge_side_contract_v0.9.0.json"
)
RECEIPT_PATH = (
    ROOT / "data" / "extracted" / "iip0068_gate32_parta_stratified_and_gate36_bridge_verification_v0.9.0.json"
)
PROTOCOL_DOC_PATH = ROOT / "docs" / "GATE-45-GATE32-PARTA-STRATIFIED-PANEL-AND-GATE36-BRIDGE-PROTOCOL.md"
GATE32_DOC_PATH = ROOT / "docs" / "GATE-32-ISLET-SHIELD-EPITOPE-COVERAGE-AND-DEBRIS-RECALL-PROTOCOL.md"
GATE32_SCRIPT_PATH = ROOT / "scripts" / "verify_iip0050_islet_shield_coverage_and_debris_gate.py"
GRAVEYARD_PATH = ROOT / "data" / "graveyard" / "idea_graveyard_v0.5.json"
BLUEPRINT_PATH = ROOT / "ISLET-1-BLUEPRINT.md"
DECISIONS_PATH = ROOT / "docs" / "PROJECT-DECISIONS-LOG.md"
MANIFEST_PATH = ROOT / "manifest.json"


def _load_verifier():
    spec = importlib.util.spec_from_file_location("verify_iip0068_gate45_test", VERIFIER_PATH)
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
    assert live_receipt["self_tests_total"] == 26
    assert live_receipt["self_tests_passed"] == 26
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
    assert "PASS: GATE-45 (IIP-0068 / DEC-149)" in p1.stdout
    assert p1.stdout == p2.stdout


def test_03_cli_evaluate_assay_and_gate36_bridge_emission(tmp_path: Path) -> None:
    mod = _load_verifier()
    obs_pass = mod.build_reference_passing_gate45_observation()
    p_pass = tmp_path / "pass.json"
    p_pass.write_text(json.dumps(obs_pass), encoding="utf-8")

    r_pass = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--evaluate-assay", str(p_pass), "--emit-gate36-record"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_pass.returncode == 0
    out_pass = json.loads(r_pass.stdout)
    assert out_pass["verdict"] == "PASS_GATE_45_STRATIFIED_DEBRIS_RECALL_AND_BRIDGE"
    assert out_pass["trackb_atg_triggered"] is False
    g36_rec = out_pass["gate36_live_gate32_debris_recall_record"]
    assert g36_rec["gate_source"] == "GATE-32"
    assert g36_rec["decision"] == "PASS_DEBRIS_RECALL_FULL_CREDIT"
    assert g36_rec["debris_recall_verdict"] == "PASS_DEBRIS_RECALL_FULL_CREDIT"
    assert g36_rec["unrelated_recall_preserved"] is True
    assert isinstance(g36_rec.get("archive_sha256"), str) and len(g36_rec["archive_sha256"]) == 64

    # Strict JSON duplicate key & NaN fail-closed (exit 2, trackb_atg_triggered=False)
    for fname, body in (("dup.json", '{"a": 1, "a": 2}'), ("nan.json", '{"x": NaN}')):
        fp = tmp_path / fname
        fp.write_text(body, encoding="utf-8")
        r = subprocess.run(
            [sys.executable, "-B", str(VERIFIER_PATH), "--evaluate-assay", str(fp)],
            capture_output=True,
            text=True,
            check=False,
        )
        assert r.returncode == 2
        d = json.loads(r.stdout)
        assert d["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert d["trackb_atg_triggered"] is False


def test_04_gy010_amended_in_place_37_rules_preserved_and_doc_bugs_repaired() -> None:
    gy = json.loads(GRAVEYARD_PATH.read_text(encoding="utf-8"))
    assert len(gy["graveyard_entries"]) == 10
    assert len(gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]) >= 27
    gy10 = next(
        e for e in gy["graveyard_entries"]
        if e["graveyard_id"] == "GRAVEYARD_010_MHC_NULL_INDIRECT_APC_BYSTANDER_BLINDSPOT"
    )
    assert gy10["severity_level"] == "WARN"
    assert gy10["evaluator_logit_delta"] == -0.25
    assert "Gate 45" in gy10["cheapest_falsification_assay"]
    assert "verify_iip0068_gate32_parta_stratified_and_gate36_bridge.py" in gy10["cheapest_falsification_assay"]

    # Confirm line-922 typo fixed in verify_iip0050 and 783-arms corruption fixed in GATE-32 & Blueprint
    g32_src = GATE32_SCRIPT_PATH.read_text(encoding="utf-8")
    assert "~0.7576" not in g32_src
    assert "0.7547" in g32_src

    g32_doc = GATE32_DOC_PATH.read_text(encoding="utf-8")
    assert "across `783` arms:" not in g32_doc
    assert "across `6` arms:" in g32_doc
    assert "GATE-45" in g32_doc

    bp = BLUEPRINT_PATH.read_text(encoding="utf-8")
    assert "1,259` studies / `783` arms" not in bp
    assert "1,259` studies / `7,975` arms" in bp
    assert "GATE-45" in bp

    claude_md = ROOT / "CLAUDE.md"
    if claude_md.exists():
        cm = claude_md.read_text(encoding="utf-8")
        assert "`29` non-empirical/duplicate, `783` arms" not in cm
        assert "`29` non-empirical/duplicate, `7,975` arms" in cm


def test_05_protocol_decisions_and_manifest_pinning() -> None:
    proto = PROTOCOL_DOC_PATH.read_text(encoding="utf-8")
    assert "GATE-45" in proto and "IIP-0068" in proto and "DEC-149" in proto
    assert "part_a_on_target_unblocked_u95 <= 0.30" in proto
    assert "part_a_off_target_unblocked_u95_non_adjudicating" in proto
    if DECISIONS_PATH.exists():
        dec = DECISIONS_PATH.read_text(encoding="utf-8")
        assert "## DEC-149" in dec and "IIP-0068" in dec

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    arts = manifest.get("artifacts", {})
    for rel in (
        "data/protocols/iip0068_gate32_parta_stratified_and_gate36_bridge_side_contract_v0.9.0.json",
        "data/extracted/iip0068_gate32_parta_stratified_and_gate36_bridge_verification_v0.9.0.json",
        "docs/GATE-45-GATE32-PARTA-STRATIFIED-PANEL-AND-GATE36-BRIDGE-PROTOCOL.md",
        "scripts/verify_iip0068_gate32_parta_stratified_and_gate36_bridge.py",
        "tests/test_iip0068_gate32_parta_stratified_and_gate36_bridge.py",
    ):
        assert rel in arts, f"Missing manifest pin: {rel}"
        actual_sha = hashlib.sha256((ROOT / rel).read_bytes()).hexdigest()
        assert arts[rel]["sha256"] == actual_sha, f"SHA mismatch in manifest for {rel}"
