"""Keep the clinical reference labels, time windows and model assumptions distinct."""
import json
from pathlib import Path
import sys

import jsonschema
import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from tests.test_schedule_and_claim_scope import TIMELINE, private_texts
from scripts import extract_ring1_corpus as extract
from scripts import rank_islet1_stacks as ranker
from scripts import render_documentation as renderer
from scripts import run_layer5_personalized_patient_compiler as compiler


def read(path):
    return (ROOT / path).read_text(encoding="utf-8")


def record(pmid):
    # The curated input can lack producer-generated fields. Public bundles
    # only ship extracted studies and must satisfy the same scope checks.
    curated = ROOT / "data/curated" / f"{pmid}.json"
    source = curated if curated.is_file() else ROOT / "data/extracted" / f"{pmid}.json"
    return json.loads(source.read_text(encoding="utf-8"))


def test_scored_proxy_does_not_stand_in_for_either_product():
    row, = [r for r in ranker.CANDIDATE_ARCHITECTURES if r["architecture_id"].startswith("BENCHMARK_2_")]
    assert row["genomic_locus_edit_count_K"] == 3
    assert "proxy" in row["name"] and "VCTX" not in row["name"]
    older, newer = ranker.UNSCORED_CLINICAL_REFERENCES
    assert (older["product"], older["trial"]) == ("VCTX210", "NCT05210530")
    assert (newer["product"], newer["trial"]) == ("VCTX211", "NCT05565248")
    assert older["edits"] == ["B2M KO", "TXNIP KO", "CD274/PD-L1 KI", "HLA-E KI"]
    assert newer["edits"] == older["edits"] + ["MANF KI", "TNFAIP3/A20 KI"]
    for product in (older, newer):
        assert set(product) == {"product", "trial", "edits", "source"}
        assert product["source"].startswith("https://www.sec.gov/")
    for path in ("ISLET-1-BLUEPRINT.md", "docs/ISLET-1-CANDIDATE-BLUEPRINTS-AND-OPTIMIZER-v0.2.md"):
        text = read(path)
        line, = [s for s in text.splitlines() if s.startswith("|") and row["architecture_id"] in s]
        assert "Synthetic proxy" in line and "K=3" in line
        assert "NCT05210530" not in line and "NCT05565248" not in line
        assert "Unscored clinical references" in text


def test_clinical_scope_and_interim_followup_stay_distinct():
    followup = record("42430558")
    meta = followup["study_metadata"]
    assert meta["subordinate_followup_to_pmid"] == "40757665"
    assert meta["source_text_type"] == "Citation_Only_No_Abstract_Indexed"
    assert "zero quantitative weight" in meta["evidence_scope_limits"]
    assert followup["atomic_effects"][0]["verbatim_evidence_quote"] is None
    assert all(x is None for x in followup["arms"][0]["quantitative_readouts"].values())
    initial = record("40757665")
    assert initial["study_metadata"]["source_text_type"] == "Abstract_Only"
    assert "Complete absence" not in initial["atomic_effects"][0]["outcome_variable_Y"]
    for text in [doc["study_metadata"]["evidence_scope_limits"] for doc in [initial, followup]] + [
        read("ISLET-1-BLUEPRINT.md"), *private_texts(TIMELINE)
    ]:
        for phrase in ("12 weeks", "four non-serious", "procedure-related", "Table S1", "await verification",
                       "WT targets", "DKO", "Fully HIP targets", "six events", "continued insulin",
                       "function through 14 months", "immune testing through one year"):
            assert phrase in text, phrase


@pytest.mark.parametrize("field,value", [
    ("specific_lysis_or_death_pct_mean", 0), ("pct_graft_surviving_at_end_of_followup", 100),
    ("cell_viability_pct_mean", 0.5), ("treatment_mean", 0), ("control_mean", 10),
])
def test_no_citation_only_assay_numbers(field, value):
    doc = record("42430558")
    validator = jsonschema.Draft202012Validator(json.loads(read("schemas/extraction_schema_v0.2.json")))
    validator.validate(doc)
    if field in {"treatment_mean", "control_mean"}:
        doc["atomic_effects"][0][field] = value
    else:
        doc["arms"][0]["quantitative_readouts"][field] = value
    with pytest.raises(jsonschema.ValidationError):
        validator.validate(doc)
    with pytest.raises(ValueError, match="citation-only"):
        extract.validate_study_semantics(doc)


def test_human_endpoints_are_not_assumed_clinical_or_model_proofs():
    for timeline in private_texts(TIMELINE):
        primary = "**Draft primary readout (clinical lead confirmation pending).**"
        assert timeline.count(primary) == 4
        assert len({s.split("immunosuppressants.")[0] for s in timeline.split(primary)[1:]}) == 1
        assert "`Day 28` stimulated `C-peptide > 0.2 nmol/L`" in timeline
        assert "not proof of permanent cure" in timeline
        assert "did not compare human transplant sites" in timeline
    assert "glucose nadirs here are simulated" in read("scripts/run_layer4_tissue_and_metabolic_twin.py")
    for source in ("ISLET-1-BLUEPRINT.md", "scripts/rank_islet1_stacks.py"):
        text = read(source)
        for phrase in ("28 March 2025", "9 October 2026", "No single cause was established",
                       "Days 90–365", "one or more visits (Days 180–365)", "12/12 full-dose", "Day 365, 10/12"):
            assert phrase in text
    gate = read("docs/GATE-37-ARMZ-ENSC-ISLETSORT-V2-AND-2P24-PORTFOLIO-PROTOCOL.md")
    assert "Secondary reporting on Shi 2026" in gate and "PMID:10655528" not in gate
    assert "assigns zero credit" in gate
    safety = read("docs/GATE-33-HTMPK-AZT-CLINICAL-PK-AND-CLONOGENIC-PROTOCOL.md")
    assert "enzyme-kinetic simulations" in safety and "TK1 expression is a separate observation" in safety
    history = read("docs/ISLET-1-MASTER-SPEC-v0.1.md")
    for phrase in ("Earlier-revision rationale", "Archival correction, 16 December 2026", "Joslin Medalist",
                   "transplant biopsies", "planned n=2", "4 December 2026", "actual n=1"):
        assert phrase in history


def test_area_and_frequency_assumptions_survive_documentation_refresh():
    facts = json.loads(read("data/extracted/documentation_facts_v0.8.0.json"))
    layer = renderer.narratives(facts)["layer5"]
    for phrase in ("legacy_fixed_200cm2", "92.5019%", "97.4963%", "post_gate0_and_crossmatch_clearance_modular_",
                   "selected_physical_route", "97.5433%", "no matched standard", "forced_200cm2", "56.9830%",
                   "frozen pending review", "0.0012", "Stage-0 WGS calibration remains pending"):
        assert phrase in layer, phrase
    atlas = json.loads(read("data/extracted/layer5_personalized_patient_and_crispr_atlas.json"))
    join = atlas["variant_aware_gnomad_hlac_pe4max_and_designy_audit_iip_0026"]["gnomad_v4_1_69key_normalized_join"]
    total = join["total_normalized_alleles_audited"]
    union = join["either_modality_denominators"]["resolved_in_either_wgs_or_exome_alleles"]
    exomes = total - join["exome_only_denominators"]["unresolved_exome_alleles"]
    genomes = total - join["wgs_only_denominators"]["unresolved_wgs_alleles"]
    assert (total, union, exomes+genomes-union, union-genomes, union-exomes, total-union) == (69, 49, 23, 22, 4, 20)
    assert "23 in both datasets, 22 exome-only, 4 genome-only" in layer
    older = "Layer 5 is an illustrative assigned-rule population simulator. Old data."
    text = f"{older}\n<!-- OPENISLET_CURRENT_LAYER_SCOPE -->\n{older}\n<!-- OPENISLET_CURRENT_LAYER_SCOPE_END -->"
    result = renderer._refresh_exempt_scope(text, facts)
    assert result.startswith(older) and layer in result and result.count(older) == 1
    assert result == renderer._refresh_exempt_scope(result, facts)


@pytest.mark.parametrize("value,synthetic,status", [
    ("C/T", False, "SUPPLIED_INPUT"), ("C/T", True, "SYNTHETIC_EXAMPLE_INPUT"),
    (None, False, "DEFAULT_IMPUTED_NOT_MEASURED"), ("UNMEASURED", False, "UNMEASURED_PROVENANCE_ONLY"),
])
def test_input_provenance_labels(value, synthetic, status):
    key = "donor_ifih1_rs1990760_genotype"
    example = dict(patient_id="SYNTHETIC-PROVENANCE", ancestry="EUR", nkg2a_neg_kir_educated_nk_fraction=.36,
                   pre_existing_gad65_ia2_znt8_t_cell_zscore=1., ifn1_ish_genetic_risk_percentile=45.,
                   sirpa_genotype="v1/v1")
    if value is not None:
        example[key] = value
    result = compiler.compile_personalized_patient_blueprint(example, is_synthetic_example=synthetic)
    assert result["host_modifier_genotypes_and_dosing"]["optional_field_input_provenance"][key] == status
    text = read("ISLET-1-BLUEPRINT.md")
    assert status in text and "MEASURED_PATIENT_INPUT" not in text
