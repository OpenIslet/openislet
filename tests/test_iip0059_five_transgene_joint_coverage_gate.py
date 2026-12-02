"""Deterministic pytest suite for IIP-0059 / DEC-140 / GATE-38 five-transgene joint coverage gate."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SIDE_CONTRACT_PATH = (
    ROOT / "data" / "protocols" / "iip0059_five_transgene_joint_coverage_side_contract_v0.9.0.json"
)
RECEIPT_PATH = (
    ROOT / "data" / "extracted" / "iip0059_five_transgene_joint_coverage_verification_v0.9.0.json"
)
PROTOCOL_PATH = ROOT / "docs" / "GATE-38-FIVE-TRANSGENE-JOINT-COVERAGE-AND-DEPENDENCE-PROTOCOL.md"
VERIFIER_PATH = ROOT / "scripts" / "verify_iip0059_five_transgene_joint_coverage_gate.py"
ARM_MANIFEST_PATH = ROOT / "data" / "protocols" / "wave6_canonical_arm_manifest.json"
GRAVEYARD_PATH = ROOT / "data" / "graveyard" / "idea_graveyard_v0.5.json"
DECISIONS_PATH = ROOT / "docs" / "PROJECT-DECISIONS-LOG.md"
MANIFEST_PATH = ROOT / "manifest.json"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_iip0059_verifier_passes_all_self_tests_and_matches_receipt():
    proc = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH)],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=True,
    )
    assert "PASS: GATE-38 (IIP-0059 / DEC-140) self_tests=11/11" in proc.stdout

    receipt = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    assert receipt["overall_status"] == "PASSED"
    assert receipt["self_tests_passed"] == 11
    assert receipt["self_tests_total"] == 11
    assert receipt["live_odds_delta_pp"] == 0.0
    assert receipt["side_contract_sha256"] == _sha256(SIDE_CONTRACT_PATH)


def test_iip0059_side_contract_matches_wave6_arm_manifest():
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    am = json.loads(ARM_MANIFEST_PATH.read_text(encoding="utf-8"))
    arm_ids = {arm_data["product_id"] for arm_data in am["arms"].values()}
    arm_ids.add(am["arms"]["A"]["v090_hygiene_candidate_id"])
    scoped_ids = set(sc["arm_scoping_table"].keys())
    assert arm_ids.issubset(scoped_ids), f"Missing Wave-6 arm IDs: {arm_ids - scoped_ids}"
    assert sc["arm_scoping_table"]["ISLET1_DESIGN_D1B_LEAN_K2"]["active_axes"] == ["PDL1", "SERPINB9", "iCasp8"]
    assert sc["arm_scoping_table"]["ISLET1_ARM_Z_ENSC_V090"]["scope"] == "FULL_5_TRANSGENE"
    assert sc["mathematical_reconciliation"]["blind_p02_cd47_escalation_prohibited"] is True


def test_iip0059_protocol_anchors_and_zero_lims_invariants():
    text = PROTOCOL_PATH.read_text(encoding="utf-8")
    for tok in [
        "GATE-38",
        "IIP-0059",
        "DEC-140",
        "outcome:changed-blueprint",
        "0.59049",
        "0.91645",
        "495,166",
        "43,437",
        "0.9369",
        "0.2967",
        "PMID:37156915",
        "PMID:26823435",
        "PMID:11106749",
        "PMID:16467844",
        "PMID:11509594",
        "PMID:31068696",
        "PMID:32768386",
        "+0.00 percentage points",
    ]:
        assert tok in text, f"Missing anchor {tok!r} in GATE-38 protocol"

    gy = json.loads(GRAVEYARD_PATH.read_text(encoding="utf-8"))
    assert len(gy["graveyard_entries"]) + len(gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]) == 36

    if DECISIONS_PATH.exists():
        pdl = DECISIONS_PATH.read_text(encoding="utf-8")
        assert "## DEC-140 —" in pdl
        assert "IIP-0059" in pdl
        assert "GATE-38" in pdl


def test_iip0059_manifest_pins_all_five_artifacts():
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    arts = manifest.get("tracked_artifacts", manifest.get("artifacts", {}))
    for rel in [
        "data/protocols/iip0059_five_transgene_joint_coverage_side_contract_v0.9.0.json",
        "data/extracted/iip0059_five_transgene_joint_coverage_verification_v0.9.0.json",
        "docs/GATE-38-FIVE-TRANSGENE-JOINT-COVERAGE-AND-DEPENDENCE-PROTOCOL.md",
        "scripts/verify_iip0059_five_transgene_joint_coverage_gate.py",
        "tests/test_iip0059_five_transgene_joint_coverage_gate.py",
    ]:
        assert rel in arts, f"Manifest missing {rel}"
