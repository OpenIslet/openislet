"""Deterministic verification tests for IIP-0054 / DEC-135 pre-differentiation 5% O2 priming note."""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
NOTE_PATH = ROOT / "docs" / "PREDIFF-HYPOXIA-PRIMING-QUALIFICATION-NOTE.md"
DECISIONS_PATH = ROOT / "docs" / "PROJECT-DECISIONS-LOG.md"
GRAVEYARD_PATH = ROOT / "data" / "graveyard" / "idea_graveyard_v0.5.json"
LIMS_CONTRACT_PATH = ROOT / "data" / "protocols" / "wetlab_endpoint_contract_v0.8.0.json"
CITATION_CACHE_PATH = ROOT / "data" / "raw" / "doc_citation_metadata_cache.json"
MANIFEST_PATH = ROOT / "manifest.json"


def test_iip0054_companion_note_exists_and_contains_required_anchors():
    assert NOTE_PATH.exists(), "IIP-0054 companion note missing"
    text = NOTE_PATH.read_text(encoding="utf-8")
    for required in [
        "IIP-0054",
        "DEC-135",
        "outcome:evidence",
        "10.3389/fcell.2026.1999784",
        "27 November 2026",
        "GSE350355",
        "Forsyth et al. 2006 (PMID:16571074)",
        "Balboa et al. 2022 (PMID:35241836)",
        "Wang et al. 2025 (PMID:40404627)",
        "Sweet et al. 2008 (PMID:18021279)",
        "MacDonald et al. 2025 (PMID:39988068)",
        "spare respiratory capacity",
        "proton leak",
        "PCSK1",
        "COX II",
        "Week 1",
        "Gate Resp-1",
        "GSIS / basal OCR",
        ">= 15.0 mmHg",
        "138.3 IU",
        "GY-019",
        "GY-024",
        "+0.00 percentage points",
    ]:
        assert required in text, f"Missing anchor {required!r} in IIP-0054 companion note"


def test_iip0054_dec135_logged_and_citation_cached():
    if DECISIONS_PATH.exists():
        dec_text = DECISIONS_PATH.read_text(encoding="utf-8")
        assert "## DEC-135 —" in dec_text
        assert "IIP-0054" in dec_text
        assert "PREDIFF-HYPOXIA-PRIMING-QUALIFICATION-NOTE.md" in dec_text

    if CITATION_CACHE_PATH.exists():
        cache = json.loads(CITATION_CACHE_PATH.read_text(encoding="utf-8"))
        pmids = cache["pmids"]
        assert "16571074" in pmids
        assert isinstance(pmids["16571074"]["pubdate_year"], str)
        assert pmids["16571074"]["pubdate_year"] == "2006"
        assert pmids["16571074"]["first_author"] == "Forsyth NR"


def test_iip0054_zero_lims_touch_and_graveyard_invariants():
    gy = json.loads(GRAVEYARD_PATH.read_text(encoding="utf-8"))
    assert len(gy["graveyard_entries"]) == 10
    assert len(gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]) >= 26

    lims = json.loads(LIMS_CONTRACT_PATH.read_text(encoding="utf-8"))
    assert len(lims.get("stage0_decision_tree_endpoints", [])) > 0


def test_iip0054_manifest_pins_note_and_test():
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    artifacts = manifest.get("tracked_artifacts", manifest.get("artifacts", {}))
    assert "docs/PREDIFF-HYPOXIA-PRIMING-QUALIFICATION-NOTE.md" in artifacts
    assert "tests/test_iip0054_prediff_hypoxia_priming_note.py" in artifacts
