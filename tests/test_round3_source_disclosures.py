"""Source identity and reporting checks. No design, efficacy or release credit."""
import copy
import json
from pathlib import Path
import re

import pytest

from scripts import product_contract, run_layer2_perturbation_and_regulatory_plane as layer2
from scripts import run_layer3_structural_binder_plane as layer3
from scripts.build_blueprint_spec_registry import compile_registry
from scripts.build_stage7_public_snapshot import _cellgemma_exclusion
from scripts.verify_iip0044_foundry_v1_3_biologics import (
    verify_stage0_tier1_audit_parity, verify_wt15_historical_scope,
)


ROOT = Path(__file__).resolve().parents[1]


def read(rel):
    return (ROOT / rel).read_text(encoding="utf8")


def records(value):
    if isinstance(value, dict):
        yield value
        for x in value.values():
            yield from records(x)
    elif isinstance(value, list):
        for x in value:
            yield from records(x)


def test_stage0_track_counts():
    tracks = {"track1_status": "FAILED", "track2_status": "FAILED"}
    text = _cellgemma_exclusion(tracks)
    assert "passing 0/2 (failing 2/2)" in text and "3 generations" in text and "15" in text
    for key in tracks:
        assert "passing 1/2 (failing 1/2)" in _cellgemma_exclusion({**tracks, key: "PASSED"})
        for bad in ({k: v for k, v in tracks.items() if k != key}, {**tracks, key: "unknown"}):
            with pytest.raises(ValueError):
                _cellgemma_exclusion(bad)


def test_scenario_b_contracts():
    products = product_contract.load_product_contracts(ROOT)["products"]
    by_id = {p["product_variant_id"]: p for p in products}
    b1 = by_id["ISLET1_B1_6LOCUS_TYK2_KO_INS"]
    assert b1["sequence_materialization_status"].startswith("NOT_MATERIALIZED_")
    assert b1["execution_supported"] is False
    for key in ("ISLET1_B2_5LOCUS_BASE", "ISLET1_B2_5LOCUS_TYK2_PE"):
        product = by_id[key]
        assert product["sequence_materialization_status"] == "STAGED_RESEARCH_COMPARATOR_DONORS_BOUND_PENDING_ALLELE_QC"
        assert product["execution_supported"] is False
        for field in ("fasta_sha256", "cxcl10_locus5_primary_donor_sha256",
                      "aavs1_locus6_primary_donor_sha256", "bound_c1_c5_pair_sha256"):
            for delete in (True, False):
                bad = copy.deepcopy(product)
                binding = bad["staged_design_b_donor_reference_binding"]
                if delete:
                    del binding[field]
                else:
                    binding[field] = "0" * 64
                with pytest.raises(ValueError, match="donor binding"):
                    product_contract.validate_product_definition(bad)
    assert "only B1 lacks" in read("ISLET-1-BLUEPRINT.md")


def test_arm1c_staged_reference():
    key = "locus1_arm1c_promoter_trapped_wpre3_3459bp_donor"
    atlas = json.loads(read("data/extracted/layer2_regulatory_and_perturbation_atlas.json"))
    record = next(x for x in records(atlas) if key + "_sequence" in x)
    layer2._check_arm1c_reference(record)
    for field in (key + "_sequence", key + "_sha256"):
        with pytest.raises(ValueError, match="Arm 1C"):
            layer2._check_arm1c_reference({k: v for k, v in record.items() if k != field})
        with pytest.raises(ValueError, match="Arm 1C"):
            layer2._check_arm1c_reference({**record, field: "0" * len(record[field])})


def test_geometry_reports_separate_results():
    atlas = json.loads(read("data/extracted/layer3_structural_verification_atlas.json"))
    line = next(x for x in read("ISLET-1-BLUEPRINT.md").splitlines() if "all_reference_coordinate_geometric_screens_passed" in x)
    for field, expected in [
        ("all_reference_coordinate_geometric_screens_passed", True),
        ("all_geometric_screens_including_surface_geodesic_passed", False),
        ("all_exact_product_functional_constraints_passed", False),
    ]:
        assert atlas["summary"][field] is expected and f"{field} = {expected}" in line
    assert "35.6/52.5 Å = 0.6781 > 0.65" in line and "copy 1" in line
    key = "live_3d_voxel_dijkstra_3cdg_copy1_all_radii_0p5A_grid_angstrom"
    values = next(x[key] for x in records(atlas) if key in x)
    assert list(values.values()) == [33.8, 35.1, 36.6, 39.0]
    assert all(str(v) in line for v in values.values())
    groups = [("3CDG", "2JJS", "4CMM", "4KJY", "4ZQK"), ("3BZE", "1MHE", "1IAU"),
              ("1EFX", "1IM9", "1BL4", "1JXQ", "1NW9", "2WII", "5O32")]
    inventory = atlas["summary"]["experimental_pdb_accession_inventory"]
    assert len(inventory) == len(set(inventory)) == 15
    assert sorted(sum(groups, ())) == sorted(inventory)
    assert atlas["summary"]["total_alphafold_v6_models_verified"] == 2


def test_deposit_vs_resolved_chains():
    refs = layer3._build_pvr_and_hlag1_structural_audit_iip_0022()["authenticated_rcsb_mmcif_records"]
    # Deposited count, first and last author indices, resolved count (gaps are possible).
    expected = {
        "6O3O": {"A": (243,19,241,218), "B": (243,22,238,196), "C": (317,27,327,286), "D": (317,28,329,293)},
        "6ARQ": {"A": (128,27,137,109), "D": (317,28,330,300)},
        "6AEE": {"A": (277,2,276,275), "B": (100,1,99,99), "C": (9,1,9,9),
                  "D": (277,2,276,275), "E": (100,1,99,99), "F": (9,1,9,9),
                  "G": (399,2,396,369), "H": (399,2,396,362)},
    }
    for name, chains in expected.items():
        ref = refs[name]
        lengths, spans = ref["deposited_polymer_chain_lengths"], ref["resolved_auth_first_last_count"]
        assert set(lengths) == set(spans) == set(chains)
        assert {k: (lengths[k], *spans[k]) for k in lengths} == chains
        assert "subset" in ref["interface_scope"]
    assert "CD226 D2" in refs["6O3O"]["interface_scope"]


def test_secondary_switch_scope():
    arms = compile_registry(ROOT)["design_catalog"]["open_track"]["core_public_families"]
    primary = {a["canonical_id"]: a for a in arms if a["canonical_id"] in {"Open-S", "Open-C", "Open-N"}}
    assert len(primary) == 3
    for name, arm in primary.items():
        label = arm["safety_switch"]
        assert "Primary OSH1_Switch1" in label and "secondary human-domain OpenSwitch-2 (OSH2_Switch2_C_Cterm)" in label
        assert ("Separate yeast FCY1-FUR1 DivGuard" in label) == (name == "Open-N")
    assert "no immune-cloaking fusion transgenes" in primary["Open-N"]["distinct_from_reference_design"]


def test_documented_scope():
    docs = [path.read_text() for n in range(73, 77) for path in (ROOT / "docs").glob(f"IIP_{n:04d}_*.md")]
    entries = [line for doc in docs for line in doc.splitlines() if "Release v1.3" in line and "miniprotein" in line.lower()]
    assert entries
    for line in entries:
        assert "GY-035" in line and "unvalidated" in line.lower()
        assert re.search(r"\bvalidated\b", line, re.I) is None
    doc = "\n".join(docs)
    assert "c3 == 0.942" in doc and "policy constraint independent" in doc
    assert "Both DONTEAT counts" in doc and "public W8 check covers billing arithmetic only" in doc
    for item in ("48 pocket observations", "24 homodimer samples", "unavailable for public replay",
                 "26.58/24.57", "26.55/24.81", "26.51/24.75", "remain unreproduced"):
        assert item in doc


def test_score_pass_clash_disclosure_and_control():
    summary = json.loads(read("data/extracted/iip0044_tier1_metrics_cleanroom_summary_v0.8.0.json"))
    args = [json.loads(read(f"data/protocols/{k}.json")) for k in (
        "iip0044_foundry_v1_3_biologics_side_contract_v0.8.0", "stage0_decision_tree_v1")]
    args.append(read("docs/FOUNDRY-V1-3-CLEANROOM-BIOLOGICS-PROTOCOL.md"))
    assert verify_stage0_tier1_audit_parity(summary, *args)["passed"] is True
    c2 = summary["programs"]["Islet_SHIELD_2Component_Cocktail"]["component_2"]
    gate = c2["registered_gates"][0]
    ptx = c2["protenix_4seed_WT15"]
    assert gate["result"] == "PASS" and [r["clashes_lt_2A"] for r in ptx["samples_with_clashes_lt2A"]] == [1,4,1]
    verify_wt15_historical_scope({**gate, "observed": gate["observed"].split(", 3/12 carry")[0].replace("9/12 clash-free", "12/12 clash-free")},
                                 {**ptx, "n_clash_free_of_12": 12, "samples_with_clashes_lt2A": []})
    for field in ("threshold", "observed"):
        original = gate[field]
        gate[field] = "12/12 b_pep >= 0.60"
        with pytest.raises(RuntimeError, match="WT15"):
            verify_stage0_tier1_audit_parity(summary, *args)
        gate[field] = original

