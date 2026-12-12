"""Deterministic verification tests for IIP-0049 / DEC-129 / GY-032 TNF-a + IFN-g intrinsic apoptosis guardrail."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
NOTE_PATH = ROOT / "docs" / "TNFA-IFNG-INTRINSIC-APOPTOSIS-QUALIFICATION-NOTE.md"
GRAVEYARD_PATH = ROOT / "data" / "graveyard" / "idea_graveyard_v0.5.json"
BLUEPRINT_PATH = ROOT / "ISLET-1-BLUEPRINT.md"
DECISIONS_PATH = ROOT / "docs" / "PROJECT-DECISIONS-LOG.md"
LIMS_CONTRACT_PATH = ROOT / "data" / "protocols" / "wetlab_endpoint_contract_v0.8.0.json"
PARETO_PATH = ROOT / "data" / "extracted" / "islet1_combinatorial_pareto_and_ladder_v0.8.0.json"
CITATION_CACHE_PATH = ROOT / "data" / "raw" / "doc_citation_metadata_cache.json"
MANIFEST_PATH = ROOT / "manifest.json"

REQUIRED_PMIDS = [
    "21937453",
    "22916047",
    "35122482",
    "31900242",
    "17479112",
    "17490628",
    "20980260",
    "23152055",
    "37854597",
    "33679137",
    "40404627",
]


def test_iip0049_companion_note_anchors_and_scope():
    assert NOTE_PATH.exists(), "IIP-0049 companion note missing"
    text = NOTE_PATH.read_text(encoding="utf-8")
    for anchor in [
        "IIP-0049",
        "DEC-129",
        "GY-032",
        "OFFGRID_GUARD_022_UNATTRIBUTED_TNFA_IFNG_STAT1_BIM_INTRINSIC_APOPTOSIS",
        "outcome:changed-blueprint",
        "BCL2L11",
        "HRK",
        "BBC3",
        "caspase-8",
        "caspase-9",
        "zero IL-1β",
        "zero TRAIL",
        "stage0_decision_tree_v1.json:521",
        "PLVAP+ iEC",
        "pericyte",
        "15 mmHg",
        "5 µg/mL",
        "+0.00 percentage points",
    ]:
        assert anchor in text, f"Missing anchor {anchor!r} in IIP-0049 note"
    for pmid in REQUIRED_PMIDS:
        assert f"PMID:{pmid}" in text, f"Missing PMID:{pmid} in IIP-0049 note"


def test_iip0049_gy032_offgrid_guardrail_and_exact_counts():
    gy = json.loads(GRAVEYARD_PATH.read_text(encoding="utf-8"))
    assert len(gy["graveyard_entries"]) == 10
    og = gy["off_grid_molecular_dead_end_guardrails"]
    guards = og["guardrails"]
    assert len(guards) >= 26
    assert int(og["latest_update_decision_id"].split("-")[1]) >= 129
    assert "IIP-0049" in og["contribution_id"]

    gy32 = [g for g in guards if g.get("graveyard_card_id") == "GY-032"]
    assert len(gy32) == 1
    rec = gy32[0]
    assert rec["guardrail_id"] == "OFFGRID_GUARD_022_UNATTRIBUTED_TNFA_IFNG_STAT1_BIM_INTRINSIC_APOPTOSIS"
    assert rec["severity_level"] == "WARN"
    assert rec["contribution_id"] == "IIP-0049"
    assert rec["pmids"] == REQUIRED_PMIDS
    blob = json.dumps(rec)
    for token in ["BCL2L11", "HRK", "BBC3", "caspase-8", "caspase-9", "zero IL-1beta, zero TRAIL", "PLVAP+ iEC", "15 mmHg"]:
        assert token in blob, f"Missing {token!r} in GY-032 guardrail"


def test_iip0049_zero_lims_touch_pareto_invariance_and_manifest_pins():
    assert (
        hashlib.sha256(PARETO_PATH.read_bytes()).hexdigest()
        == "75025051bfef79dc3b9930e359b2b76d66da730f2e6b0afab06ca951c2875bea"
    )
    assert (
        hashlib.sha256(LIMS_CONTRACT_PATH.read_bytes()).hexdigest()
        == "757bc1d9c2722c129cc4fd5962e8995b9f5bc5f7035f8530f5716da9aa2ac26f"
    )

    bp_txt = BLUEPRINT_PATH.read_text(encoding="utf-8")
    assert "IIP-0049" in bp_txt
    assert "GY-032" in bp_txt
    assert "TNFA-IFNG-INTRINSIC-APOPTOSIS-QUALIFICATION-NOTE.md" in bp_txt

    if DECISIONS_PATH.exists():
        dec_txt = DECISIONS_PATH.read_text(encoding="utf-8")
        assert "## DEC-129 —" in dec_txt
        assert "IIP-0049" in dec_txt
        assert "GY-032" in dec_txt

    if CITATION_CACHE_PATH.exists():
        pmids = json.loads(CITATION_CACHE_PATH.read_text(encoding="utf-8"))["pmids"]
        for pmid in REQUIRED_PMIDS:
            assert pmid in pmids, f"Missing PMID {pmid} in doc_citation_metadata_cache.json"
            assert isinstance(pmids[pmid]["pubdate_year"], str)

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    artifacts = manifest.get("tracked_artifacts", manifest.get("artifacts", {}))
    assert "docs/TNFA-IFNG-INTRINSIC-APOPTOSIS-QUALIFICATION-NOTE.md" in artifacts
    assert "tests/test_iip0049_tnfa_ifng_intrinsic_apoptosis.py" in artifacts
