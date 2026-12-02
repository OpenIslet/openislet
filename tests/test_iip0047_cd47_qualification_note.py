"""Deterministic verification tests for IIP-0047 / DEC-127 CD47 qualification note."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
NOTE_PATH = ROOT / "docs" / "CD47-DENSITY-CEILING-AND-HYPOXIC-TSP1-QUALIFICATION-NOTE.md"
DECISIONS_PATH = ROOT / "docs" / "PROJECT-DECISIONS-LOG.md"
LAYER2_PATH = ROOT / "data" / "extracted" / "layer2_regulatory_and_perturbation_atlas.json"
LAYER3_PATH = ROOT / "data" / "extracted" / "layer3_structural_verification_atlas.json"
GRAVEYARD_PATH = ROOT / "data" / "graveyard" / "idea_graveyard_v0.5.json"
LIMS_CONTRACT_PATH = ROOT / "data" / "protocols" / "wetlab_endpoint_contract_v0.8.0.json"
CITATION_CACHE_PATH = ROOT / "data" / "raw" / "doc_citation_metadata_cache.json"
MANIFEST_PATH = ROOT / "manifest.json"


def test_iip0047_companion_note_exists_and_contains_required_anchors():
    assert NOTE_PATH.exists(), "IIP-0047 companion note missing"
    text = NOTE_PATH.read_text(encoding="utf-8")
    for required in [
        "IIP-0047",
        "DEC-127",
        "outcome:open-question",
        "PMID:37820008",
        "PMID:40133488",
        "PMC12069481",
        "PMID:38508139",
        "PMC10983038",
        "PMID:37156915",
        "PMC10940156",
        "PMID:37043559",
        "PMID:21343308",
        "PMID:30833751",
        "Ser64",
        "Ser79",
        "8da1592d946815faf4dd12f1845a9bc9cdbc1820d3df60c05d106e0f33670883",
        "obs_tsp1_gsis_si",
        "Stage A",
        "Stage B",
        "GY-018",
        "+0.00 percentage points",
    ]:
        assert required in text, f"Missing anchor {required!r} in IIP-0047 companion note"


def test_iip0047_layer2_cd47_igv_gpi_sequence_retains_ser64_and_ser79():
    l2 = json.loads(LAYER2_PATH.read_text(encoding="utf-8"))
    rec = l2["construct_sequence_and_grammar_verification"]["processed_polypeptide_ledger"][
        "CD47_IgV_GPI_mature_cell_surface"
    ]
    seq = rec["sequence"]
    assert len(seq) == 129
    assert rec["sha256"] == "8da1592d946815faf4dd12f1845a9bc9cdbc1820d3df60c05d106e0f33670883"
    assert hashlib.sha256(seq.encode("ascii")).hexdigest() == rec["sha256"]
    # Mature 1-based positions 64 (TDF[S]SAK) and 79 (KGDA[S]LK) per Kaur et al. 2011 PMID:21343308
    assert seq[63] == "S"
    assert seq[60:67] == "TDFSSAK"
    assert seq[78] == "S"
    assert seq[74:81] == "KGDASLK"


def test_iip0047_layer3_cys33_status_key_is_present():
    l3 = json.loads(LAYER3_PATH.read_text(encoding="utf-8"))
    blob = json.dumps(l3)
    assert "cd47_cys33_and_sirpa_pan_allelic_functional_status" in blob
    assert "UNRESOLVED_REQUIRES_V1_V2_V8_PRIMARY_HUMAN_MACROPHAGE_PHAGOCYTOSIS_ASSAY" in blob


def test_iip0047_dec127_logged_and_citation_cached():
    if DECISIONS_PATH.exists():
        dec_text = DECISIONS_PATH.read_text(encoding="utf-8")
        assert "## DEC-127 —" in dec_text
        assert "IIP-0047" in dec_text
        assert "CD47-DENSITY-CEILING-AND-HYPOXIC-TSP1-QUALIFICATION-NOTE.md" in dec_text

    if CITATION_CACHE_PATH.exists():
        cache = json.loads(CITATION_CACHE_PATH.read_text(encoding="utf-8"))
        pmids = cache["pmids"]
        assert "21343308" in pmids
        assert isinstance(pmids["21343308"]["pubdate_year"], str)
        assert pmids["21343308"]["pubdate_year"] == "2011"


def test_iip0047_zero_lims_touch_and_graveyard_invariants():
    gy = json.loads(GRAVEYARD_PATH.read_text(encoding="utf-8"))
    assert len(gy["graveyard_entries"]) == 10
    assert len(gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]) == 26

    lims = json.loads(LIMS_CONTRACT_PATH.read_text(encoding="utf-8"))
    ep_ids = {ep["endpoint_id"] for ep in lims.get("stage0_decision_tree_endpoints", [])}
    assert "locus1_cd47_hour0_surface_molecules_per_cell" in ep_ids
    assert "gate0a_hypoxic_72h_cd47_retention_molecules" in ep_ids
    assert "gate0a_apoptotic_effero_clearance_retention_pct_of_wt" in ep_ids


def test_iip0047_manifest_pins_note_and_test():
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    artifacts = manifest.get("tracked_artifacts", manifest.get("artifacts", {}))
    assert "docs/CD47-DENSITY-CEILING-AND-HYPOXIC-TSP1-QUALIFICATION-NOTE.md" in artifacts
    assert "tests/test_iip0047_cd47_qualification_note.py" in artifacts
