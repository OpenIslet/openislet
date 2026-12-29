# SPDX-License-Identifier: Apache-2.0
"""Regression tests for IIP-0092 / DEC-175: Kolic et al. 2024 (PMID:38959864 / PXD045422)
Bri2 (ITM2B) and amylin (IAPP) proteomics peptide-coverage caveat on the IIP-0028 evidence record.

Runs identically in both the private upstream checkout and the exported public bundle.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
L2_PATH = ROOT / "data/extracted/layer2_regulatory_and_perturbation_atlas.json"
REG_PATH = ROOT / "data/protocols/blueprint_spec_registry.json"
GY_PATH = ROOT / "data/graveyard/idea_graveyard_v0.5.json"
NM_FASTA = ROOT / "data/constructs/nm_021999_5_archival_mrna.fasta"
PARETO_PATH = ROOT / "data/extracted/islet1_combinatorial_pareto_and_ladder_v0.8.0.json"
WETLAB_PATH = ROOT / "scripts/wetlab_contract.py"
MANIFEST_PATH = ROOT / "manifest.json"
BLUEPRINT_PATH = ROOT / "ISLET-1-BLUEPRINT.md"
DECISIONS_PATH = ROOT / "docs/PROJECT-DECISIONS-LOG.md"
CITATION_CACHE_PATH = ROOT / "data/raw/doc_citation_metadata_cache.json"

FROZEN_WETLAB_SHA256 = "6bb3955530f8f05d3b2e88f7a36c507804ddae2476dd1ebd685e39a945666de2"
FROZEN_PARETO_SHA256 = "75025051bfef79dc3b9930e359b2b76d66da730f2e6b0afab06ca951c2875bea"
FROZEN_NM021999_FASTA_SHA256 = "4a4cb15d0544884a62d86ebf4137c5284edad8210b6e32e74c2eb0aff005d13e"
FROZEN_NM021999_CDS_SHA256 = "6fc8d3d7a9b4851a9b50c026d44f02e7d2539e122a0b727d2a5cc4ee93df8903"


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _load_layer2_module():
    spec = importlib.util.spec_from_file_location(
        "openislet_layer2_iip0092_check",
        ROOT / "scripts/run_layer2_perturbation_and_regulatory_plane.py",
    )
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _interval_overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    return max(0, min(a_end, b_end) - max(a_start, b_start) + 1)


def test_01_kolic_diann_precursors_map_strictly_outside_brichos_and_mature_amylin() -> None:
    l2 = json.loads(L2_PATH.read_text(encoding="utf-8"))
    itm2b_block = l2["stage0_p2_itm2b_nm021999_reserve_and_brichos_audit_iip_0028"]
    caveat = itm2b_block["kolic_2024_proteomics_measurement_caveat_iip_0092"]

    assert caveat["contribution_id"] == "IIP-0092"
    assert caveat["decision_id"] == "DEC-175"
    assert caveat["date_utc"] == "2026-12-22"
    assert caveat["design_or_gate_change"] is False
    assert caveat["live_odds_delta_pp"] == 0.0
    assert caveat["preserves_gy023_and_zero_weight"] is True

    # Independently reconstruct Q9Y287 from NM_021999.5 CDS and verify P10997 sequence
    mod = _load_layer2_module()
    nm_lines = NM_FASTA.read_text(encoding="utf-8").splitlines()
    nm_mrna = "".join(ln.strip().upper() for ln in nm_lines[1:] if ln.strip())
    assert len(nm_mrna) == 10089
    cds = nm_mrna[155:956]
    assert hashlib.sha256(cds.encode("ascii")).hexdigest() == FROZEN_NM021999_CDS_SHA256
    q9y287 = mod._translate_strict_cds_iip0026(cds, True)
    p10997 = mod.UNIPROT_P10997_IAPP_WT_89AA
    assert len(q9y287) == 266 and q9y287 == mod.UNIPROT_Q9Y287_ITM2B_WT_266AA
    assert len(p10997) == 89

    entries = caveat["diann_precursor_matrix_entries"]
    assert len(entries) == 6
    assert [e["matrix_row_1based_with_header"] for e in entries] == [
        11743, 81602, 93660, 120021, 120022, 124294
    ]

    itm2b_peps: set[str] = set()
    iapp_peps: set[str] = set()
    for e in entries:
        start, end = e["residues_1based_inclusive"]
        pep = e["stripped_peptide"]
        if e["gene"] == "ITM2B":
            assert e["uniprot_accession"] == "Q9Y287"
            assert q9y287[start - 1 : end] == pep
            assert q9y287.count(pep) == 1
            assert 1 <= start <= end <= 54  # strictly cytoplasmic tail
            assert _interval_overlap(start, end, 137, 231) == 0
            assert e["target_residues_covered"] == 0
            itm2b_peps.add(pep)
        elif e["gene"] == "IAPP":
            assert e["uniprot_accession"] == "P10997"
            assert p10997[start - 1 : end] == pep
            assert p10997.count(pep) == 1
            assert _interval_overlap(start, end, 34, 70) == 0
            assert e["target_residues_covered"] == 0
            iapp_peps.add(pep)
        else:
            raise AssertionError(f"Unexpected gene {e['gene']!r}")

    assert itm2b_peps == {"VKVTFNSALAQK", "VTFNSALAQK"}
    assert iapp_peps == {"ATPIESHQVEK", "NAVEVLKR", "REPLNYLPL"}

    cov = caveat["target_coverage_summary"]
    assert cov == {
        "total_precursor_rows_in_matrix": 6,
        "itm2b_precursor_rows": 3,
        "itm2b_unique_stripped_peptides": 2,
        "itm2b_brichos_residues_covered": 0,
        "iapp_precursor_rows": 3,
        "iapp_unique_stripped_peptides": 3,
        "iapp_mature_amylin_residues_covered": 0,
    }

    # Negative controls: verify our overlap detector catches genuine BRICHOS and mature-amylin peptides
    brichos_ctrl = "LTAYLDLNLDK"
    b_idx = q9y287.index(brichos_ctrl) + 1
    assert _interval_overlap(b_idx, b_idx + len(brichos_ctrl) - 1, 137, 231) == len(brichos_ctrl)
    amylin_ctrl = "CNTATCATQR"
    a_idx = p10997.index(amylin_ctrl) + 1
    assert _interval_overlap(a_idx, a_idx + len(amylin_ctrl) - 1, 34, 70) == len(amylin_ctrl)


def test_02_data_s1_ratios_consistency_and_unverified_pxd022177_exclusion() -> None:
    l2 = json.loads(L2_PATH.read_text(encoding="utf-8"))
    caveat = l2["stage0_p2_itm2b_nm021999_reserve_and_brichos_audit_iip_0028"][
        "kolic_2024_proteomics_measurement_caveat_iip_0092"
    ]
    src = caveat["source_dataset"]
    assert src["pmid"] == "38959864"
    assert src["pmcid"] == "PMC11250105"
    assert src["proteomexchange_accession"] == "PXD045422"
    assert src["massive_accession"] == "MSV000092871"
    assert src["diann_pr_matrix_data_rows"] == 130999
    assert src["dda_spectral_library_target_peptides_covered"] == 0
    assert src["authors_reported_brichos_deficiency"] is False

    ratios = caveat["secondary_data_s1_descriptive_ratios"]
    assert ratios["data_s1_proteomics_rows_1based"] == {"IAPP": 1398, "ITM2B": 7859}
    adult = ratios["adult_nd_age_ge_18"]
    all_nd = ratios["all_nd_sensitivity"]
    sorted_sc = ratios["sorted_reaggregated_sc"]
    unsorted_sc = ratios["unsorted_sc"]

    assert adult["complete_pairs"] == 114 and adult["eligible_columns"] == 114
    assert all_nd["complete_pairs"] == 118 and all_nd["eligible_columns"] == 118
    assert sorted_sc["complete_pairs"] == 11 and sorted_sc["eligible_columns"] == 11
    assert unsorted_sc["complete_pairs"] == 22 and unsorted_sc["eligible_columns"] == 24
    assert unsorted_sc["missing_iapp_columns"] == ["D607u_", "D628u_"]
    assert ratios["shared_sorted_unsorted_sample_stems"] == 10

    assert round(sorted_sc["geomean_itm2b_over_iapp"] / adult["geomean_itm2b_over_iapp"], 3) == 0.504
    assert round(unsorted_sc["geomean_itm2b_over_iapp"] / adult["geomean_itm2b_over_iapp"], 3) == 0.553
    assert round(sorted_sc["geomean_itm2b_over_iapp"] / all_nd["geomean_itm2b_over_iapp"], 3) == 0.501
    assert round(unsorted_sc["geomean_itm2b_over_iapp"] / all_nd["geomean_itm2b_over_iapp"], 3) == 0.550

    # PXD022177 secondary Sage counts must remain explicitly excluded as unverified
    pxd = caveat["unverified_secondary_dataset_excluded"]
    assert pxd["accession"] == "PXD022177"
    assert pxd["independently_reproduced"] is False
    assert "EXCLUDED_FROM_VERIFIED_BASIS" in pxd["disposition"]
    caveat_serialized = json.dumps(caveat)
    assert "six spectra" not in caveat_serialized.lower()
    assert "three brichos sequences" not in caveat_serialized.lower()


def test_03_iip0028_gy023_frozen_contracts_and_fastas_preserved() -> None:
    l2 = json.loads(L2_PATH.read_text(encoding="utf-8"))
    itm2b = l2["stage0_p2_itm2b_nm021999_reserve_and_brichos_audit_iip_0028"]
    assert itm2b["contribution_id"] == "IIP-0028"
    assert itm2b["decision_id"] == "DEC-106"
    assert itm2b["graveyard_card_id"] == "GY-023"
    assert itm2b["active_weight_pct"] == 0.0
    assert itm2b["archival_mrna_provenance"]["fasta_file_sha256"] == FROZEN_NM021999_FASTA_SHA256
    assert itm2b["archival_mrna_provenance"]["cds_ascii_sha256"] == FROZEN_NM021999_CDS_SHA256
    census = itm2b["peptide_window_census"]
    assert len(census) == 10
    assert census["Native_FullLength_ITM2B_Q9Y287_1_266"]["unmatched_positional_8_11mers"] == 0
    assert census["Oskarsson2018_PublishedBound_SFTPB1_23_Bri2_90_236"]["unmatched_positional_8_11mers"] == 34
    assert census["Cen2025_PublishedBound_SFTPB1_23_Bri2_90_263"]["unmatched_positional_8_11mers"] == 34

    # Frozen files unchanged
    assert _sha256_file(NM_FASTA) == FROZEN_NM021999_FASTA_SHA256
    assert _sha256_file(WETLAB_PATH) == FROZEN_WETLAB_SHA256
    assert _sha256_file(PARETO_PATH) == FROZEN_PARETO_SHA256

    # Idea Graveyard preserved at 44 rules (10 grid + 34 off-grid), GY-023 & GY-043 intact
    gy = json.loads(GY_PATH.read_text(encoding="utf-8"))
    grid = gy["graveyard_entries"]
    offgrid = gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]
    assert len(grid) == 10 and len(offgrid) == 34
    gy023 = [g for g in offgrid if g.get("graveyard_card_id") == "GY-023"]
    assert len(gy023) == 1
    assert gy023[0]["contribution_id"] == "IIP-0028"
    assert gy023[0]["decision_id"] == "DEC-106"
    gy043 = [g for g in offgrid if g.get("graveyard_card_id") == "GY-043"]
    assert len(gy043) == 1
    assert gy043[0]["contribution_id"] == "IIP-0081"
    assert int(gy043[0]["amended_by_contribution_id"].split("-")[1]) >= 91


def test_04_registry_versioning_docs_citation_cache_and_manifest_parity() -> None:
    reg = json.loads(REG_PATH.read_text(encoding="utf-8"))
    ver = reg["versioning"]
    assert ver["baseline_schema_version"] == "v0.8.0"
    assert ver["baseline_release_date"] == "2026-11-01"
    assert int(ver["latest_iip"].split("-")[1]) >= 92
    assert int(ver["latest_decision"].split("-")[1]) >= 175
    assert ver["draft_revision"] == "v0.8.0-" + ver["latest_iip"].replace("-", "").lower()
    assert ver["last_updated"] >= "2026-12-22"
    # Layer 2 must NEVER be added to registry source_sha256 (public export rebinds Ring-1 provenance)
    assert "data/extracted/layer2_regulatory_and_perturbation_atlas.json" not in reg["source_sha256"]
    assert len(reg["source_sha256"]) == 16

    bp_text = BLUEPRINT_PATH.read_text(encoding="utf-8")
    for token in ("IIP-0092", "DEC-175", "PMID:38959864", "PXD045422"):
        assert token in bp_text, f"Missing {token!r} in ISLET-1-BLUEPRINT.md"

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    rel_self = "tests/test_iip0092_kolic_itm2b_iapp_proteomics_caveat.py"
    assert rel_self in manifest["artifacts"]
    assert manifest["artifacts"][rel_self]["sha256"] == _sha256_file(ROOT / rel_self)

    if DECISIONS_PATH.is_file():
        dec_text = DECISIONS_PATH.read_text(encoding="utf-8")
        assert "## DEC-175 —" in dec_text and "IIP-0092" in dec_text

    if CITATION_CACHE_PATH.is_file():
        cache = json.loads(CITATION_CACHE_PATH.read_text(encoding="utf-8"))
        rec = cache["pmids"].get("38959864")
        assert rec is not None
        assert rec.get("pubdate_year") == "2024"
        assert "kolic" in (rec.get("first_author") or "").lower()
