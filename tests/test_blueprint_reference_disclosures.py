"""Content and denominator checks against frozen source tables, without running the models."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BLUEPRINT = (ROOT / "ISLET-1-BLUEPRINT.md").read_text(encoding="utf-8")
ATLAS = json.loads((ROOT / "data/extracted/layer2_regulatory_and_perturbation_atlas.json").read_text())
RANK = (ROOT / "scripts/rank_islet1_stacks.py").read_text()


def find(pattern):
    path, = ROOT.glob(pattern)
    return path.read_text(encoding="utf-8")


def entry(document, term):
    line, = [ln for ln in document.splitlines() if term in ln]
    return line


def test_gene_partition_is_distinct_from_expert_judgement():
    src = ATLAS["stage0_locus3_multimir_and_cbe_needle_manifest_iip_0018"]
    receipt = src["opentargets_mondo_0005147_top200_timestamped_receipt"]
    rows = receipt["rows_200"]
    assert receipt["disease_efo_id"] == "MONDO_0005147"
    assert len(rows) == 200
    assert sum((r["genetic_association"] or 0) > .05 for r in rows) == 121
    retained = {r["symbol"] for r in rows if r["partition"] == "germline_associated_t1d_loci_gt_0p05"}
    rubric = src["bcrank_t1d_heuristic_stage0_rubric"]["cc_by_4_clean_ranked_34"]
    names = [r["gene_or_intervention"] for r in rubric]
    assert len(retained) == 112 and len(names) == 34 and len(retained.intersection(names)) == 11
    assert names[:2] == ["FAS", "IL1R1"] and not retained.intersection(names[:2])
    zeros = {r["gene_or_intervention"] for r in rubric if r["bcrank_t1d_score_0_to_100"] == 0}
    assert len(zeros) == 15 and names[16] == "TNFRSF1A"
    excluded = zeros.union({names[16]})
    assert len(excluded) == 16
    assert retained.intersection(excluded) == {"CLEC16A", "PTPN2", "TNFAIP3", "BACH2", "CTSH", "GLIS3", "INS"}


def test_arm1b_prior_units_time_and_history():
    profiles = ATLAS["stage0_to_stage7_perturbation_plane"]["perturbation_profiles"]
    a, = [r for r in profiles if r["genotype_id"] == "SCENARIO_A_ARM_1B_UNIVERSAL_LEAN_4LOCUS"]
    cd = a["hour0_basal_cd47_molecules_per_cell"]
    rest = a["hour0_resting_unstimulated_hlae_molecules_per_cell"]
    stimulated = a["ifng_24h_induced_hlae_molecules_per_cell"]
    assert (cd, rest, stimulated) == (251582, 11682, 74790)
    row = entry(BLUEPRINT, "| **`GRAVEYARD_009`**")
    assert f"`{cd:,}` molecules/cell Hour-0" in row
    assert f"`{rest:,}` molecules/cell resting Hour-0" in row
    assert f"`{stimulated:,}` molecules/cell after 24 h `IFN-γ`" in row
    assert "legacy `238,004`" in row and "legacy `10,890`" in row
    playbook = find("docs/STAGE-0-EXECUTION-PLAYBOOK.md")
    assert f"{cd/220000:.2f}–{cd/180000:.2f}x` at the current Hour-0 `{cd:,}` molecules/cell" in playbook
    comparator = entry(find("docs/IIP-0083-*.md"), "Model-prior framing & unmeasured comparator hypothesis")
    assert f"Hour-0 resting (`{rest:,}` molecules/cell)" in comparator
    assert f"24-h `IFN-γ` (`{stimulated:,}` molecules/cell)" in comparator


def test_distinct_products_and_evidence_limits():
    frozen = entry(BLUEPRINT, "Historical Layer-1 Scenario A illustrates")
    assert "`ISLET1_DESIGN_A_V080_REF` uses passive P04040 catalase hydrogel and does not require Gate 34" in frozen
    assert "`ISLET1_DESIGN_A_V090_TBP_CANDIDATE` would require Gate 34" in frozen
    assert "reserved, unregistered and non-executable" in frozen
    note = entry(find("docs/IIP_0069*.md"), "Kawamura 2016 PMID:26905198")
    for term in ("Mafa-matched", "GFP", "cynomolgus", "non-classical", "unresolved", "H2 = 0.45 policy cap"):
        assert term in note
    result = find("scripts/verify_iip0058_*.py")
    assert 'seed not in ("ADIPOSE_CIPSC", "CLINICAL_HESC")' in result
    scope = entry(result, '"autologous_is_withdrawal_loss":')
    assert "Secondary reporting" in scope and "full-text review" in scope and "Zero model credit" in scope
    assert "10655528" not in entry(result, '"fulminant_t1d_confounder":')


def test_citation_site_and_endpoint():
    arm = entry(BLUEPRINT, "mature `K310/K322`")
    for term in ("`Arm 1A`", "PMC12582296", "W325", "K331/K343", "W346", "Arm 1B separately", "retained selected class-I expression"):
        assert term in arm
    assert "K332" not in arm and "W336" not in arm
    balk = entry(BLUEPRINT, "PMID:7517575")
    assert "β2m-independent `CD1d` on human intestinal epithelium" in balk
    assert "unknown" in balk and "intended loss" in balk
    animals = entry(BLUEPRINT, "*Published Regimen Context:*")
    for term in ("mouse", "kidney capsule", "epididymal fat pad", "analogue", "non-human primate omental", "transient systemic rapamycin"):
        assert term in animals
    loweth = [line for line in BLUEPRINT.splitlines() if "PMID:9588443" in line]
    assert len(loweth) == 3 and all("anti-Fas antibody ligation" in line for line in loweth)
    ranked = [line for line in RANK.splitlines() if "PMID:9588443" in line]
    assert len(ranked) == 4 and all("anti-Fas antibody ligation" in line for line in ranked)
    toxicity = entry(BLUEPRINT, "PMC3064626")
    assert "PMID:19276268` (Results, Fig. 6)" in toxicity
    assert "both local and systemic" in toxicity and "as background" in toxicity


def test_cell_state_and_physical_denominator():
    for document in (BLUEPRINT, RANK):
        assert "hESCs" in document and "hepatic differentiation. CAGGS remained stable" in document
        assert "35-day Stage 0->7 differentiation can silence" not in document
    assert "heterogeneous resistance in a human iPSC model" in BLUEPRINT
    assert "animal models (`PMID:26052521`)" in BLUEPRINT
    from tests.test_schedule_and_claim_scope import TIMELINE, private_texts
    for doc in (BLUEPRINT, RANK, find("docs/STAGE-0-EXECUTION-PLAYBOOK.md"),
                *private_texts(TIMELINE), find("docs/GATE-34-*.md"),
                find("scripts/verify_iip0055_*.py")):
        row = entry(doc, "5.2e8 + 3.14e8 = 8.34e8")
        for term in ("Table 2", "zero observed survivors", "24 h exposure", "3-week follow-up",
                     "undifferentiated", "0.8 billion", "unadjusted", "72 h N_eff"):
            assert term in row
        assert "0.8e8..8e8" not in doc
    assert "3.7447e-9 benchmark fields use that rounded reference" in RANK

