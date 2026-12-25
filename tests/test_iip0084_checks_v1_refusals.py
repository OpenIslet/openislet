#!/usr/bin/env python3
"""OpenIslet /checks v1 — Stage 3 Refusal & Acceptance Test Suite + 4 P0 Logic Checks + Stage 1 Verification.

Covers:
  - All 10 deliberate acceptance/refusal test cases from Section 5 of Astra 6.3's review
    (including positive valid exact-match cases so an always-abstain system cannot pass).
  - All 4 $0-GPU P0 consistency checks from Section 3 (whole-product consistency,
    cross-obligation feasibility intersection, genome-integrity scope honesty, safeguard
    independence & transitive common-failure dependency graph ablation).
  - Schema, ownership, strict non-boolean, Rule C3 provenance, and zero-AST-assert invariants.
  - Live read-only Stage 1 post-audit reconciler determinism, dated DEC-166/169 controls and DEC-173 counts.

Run cleanly with zero bytecode under both normal and optimized Python:
    PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest -v test_checks_v1_refusals
    PYTHONDONTWRITEBYTECODE=1 python3 -O -B -m unittest -v test_checks_v1_refusals
"""

from __future__ import annotations

import ast
import copy
import hashlib
import json
import sys
import tempfile
import unittest
from pathlib import Path
from typing import Any, Dict, List, Optional

SCRIPTS_DIR = Path(__file__).resolve().parent.parent / "scripts"
IS_PUBLIC_BUNDLE = (Path(__file__).resolve().parent.parent / ".openislet_public_bundle").is_file()
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import checks_schema_v1 as cs  # noqa: E402
import reconcile_stage1_post_audit as r1  # noqa: E402


# 2026-12-12 registry projection, SHA-256 of the original file
# 2ef08257efff6a6a9af9243cf647ee96d80984432de60bb86d1c794a0878fc79.
# Keep this fixture independent of current registry contents and future identifiers.
_REGISTRY_0083 = {
    "versioning": {
        "baseline_schema_version": "v0.8.0", "baseline_release_date": "2026-11-01",
        "latest_iip": "IIP-0083", "latest_decision": "DEC-166",
        "draft_revision": "v0.8.0-iip0083", "last_updated": "2026-12-12",
    },
    "source_sha256": {
        "data/extracted/context_evidence_graph_v1.json": "3a94dfe0fa3a69556628800001adf6868f2a10172076a1413549b69aa95db697",
        "data/extracted/iip0058_armz_ensc_isletsort_v2_and_2p24_portfolio_v0.9.0.json": "bc01f8dc3bbd845805eefece75275b03ff11851d41ea50d095f934277b4cec79",
        "data/extracted/islet1_combinatorial_pareto_and_ladder_v0.8.0.json": "75025051bfef79dc3b9930e359b2b76d66da730f2e6b0afab06ca951c2875bea",
        "data/extracted/layer3_structural_verification_atlas.json": "1c560495fe19a5227b8d352b798543d816914c5c66b95968ec9bda58419c5f2f",
        "data/extracted/phase1_megawave_receipt.json": "00632b86f0f4b183f52a657668358cce3310889ff92084cf38a6a05806b6af3c",
        "data/extracted/receipt_iip0069.json": "9e69f889b96e7eeff37fafa3cf7a66b94a4d6794b5cf757fe6404b69574895ad",
        "data/extracted/receipt_iip0072.json": "75a2e042ec94ab2ea2d0e1a6a317e7feb8b8eaa47b56d835e0930182a02427f1",
        "data/extracted/ws3_public_section9p1_metadata.json": "24582cbe37dd243bc879eb844d41382951940962b8c2ecdd1e9f31abd0af7d7f",
        "data/extracted/ws6_4a_openv3_results.json": "613bc7b28f07bbaddc9cb27c03965f514d10e1d9402ccd56ce17e93c613a34c6",
        "data/extracted/ws7_open80_receipt.json": "149d0e38331e2e12f4e45691ef43f184854381a7cd74725f50fc4e468dcef8d9",
        "data/graveyard/idea_graveyard_v0.5.json": "fd87b654718567fd5e8d25093e748065459bd4115241f14b8af458f2c2d234b1",
        "data/protocols/stage0_master_gate_topology_v0.9.1.json": "723743cb157bf736e25e8cc85cbd01b266b06cd7e869c64b647b85bf4cb4ffac",
        "data/protocols/wave6_canonical_arm_manifest.json": "0a051b69687bd791feeaf55e97c07d993e27cdd7c453e6e3b67b599d243a4235",
    },
}

_REGISTRY_0083_PROJECTION_SHA256 = "c58d225f9d06dbc8c5080699e33ac924b8ec3f2871755e986da074cf889237b9"


def _checked_registry_0083() -> Dict[str, Any]:
    """Authenticate the complete dated projection before any controlled changes."""
    projection = copy.deepcopy(_REGISTRY_0083)
    raw = json.dumps(projection, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False)
    if hashlib.sha256(raw.encode("utf-8")).hexdigest() != _REGISTRY_0083_PROJECTION_SHA256:
        raise ValueError("IIP-0083 dated registry projection digest mismatch")
    return projection


_PIN_KEYS_0085 = set(_checked_registry_0083()["source_sha256"]) | {
    "data/extracted/iip0081_onull_innate_gate_and_h2_sensitivity_v0.9.1.json",
    "data/extracted/iip0085_open80_class0_six_arm_research_frontier_v0.9.1.json",
}
_REGISTRY_0085_SHA256 = "8c5cd23657c8d47db2910571afba3bb19c58db0fc045728f9ea7c32a325982b4"
_FRONTIER_0087 = "data/extracted/iip0086_0087_open_track_two_pathway_frontier_v0.9.1.json"
_PIN_KEYS_0087 = _PIN_KEYS_0085 | {_FRONTIER_0087}
_REGISTRY_0087_SHA256 = "1bf3ae2bdad8f7a006bd40b2c2ab21ded058d36b6f35d5a361c515dfab4f113c"
_CONTRADICTION_IDS = (
    "CONTRADICTION-01-DEC166-VS-DEC167-VERSION-TAG-LAG",
    "CONTRADICTION-02-README-DESIGN-X-SCORE-0P1052-VS-0P1053",
    "CONTRADICTION-03-CLAUDE-MD-INTERNAL-EDIT-COUNT-AND-STALE-SCORES",
    "CONTRADICTION-04-DESIGN-A-V080-REF-GATE34-APPLICABILITY",
    "CONTRADICTION-05-ALLOWLIST-PRIVACY-GUARD-OMITS-CI-YML",
)


def _dated_detector_inputs() -> Dict[str, Any]:
    """Freeze the fields consumed by the five detectors, including the old banners.

    Adapt the old B and X scalar locations to the current comparator schema.
    Website declarations are supplied explicitly by each synthetic fixture.
    """
    repo = r1.DEFAULT_OPENISLET_ROOT
    registry = _checked_registry_0083()
    registry["design_catalog"] = {"reference_track": {"core_3": [
        {"canonical_id": "A", "layer1_composite_score": 0.1091},
        {"canonical_id": "B", "historical_layer1_comparator": {"layer1_composite_score": 0.0670}},
        {"canonical_id": "X", "historical_layer1_comparator": {"layer1_composite_score": 0.1053}},
    ]}}
    return {
        "registry": registry,
        "topology": {
            "latest_amendment_decision_id": "DEC-166",
            "arm_applicability_matrix": {"A": {
                "product_id": "ISLET1_DESIGN_A_V080_REF",
                "v090_hygiene_candidate_id": "ISLET1_DESIGN_A_V090_TBP_CANDIDATE",
                "v090_candidate_extra_gates": ["GATE-34"],
                "required_base_gates": ["GATE-5", "GENOMIC-QC-GY006", "GATE-0V", "GATE-28", "GATE-30", "GATE-38", "GATE-51"],
            }},
        },
        "topo_ver": {"latest_amendment_decision_id": "DEC-166"},
        "doc_facts": {
            "blueprint_spec_registry": {"versioning": copy.deepcopy(registry["versioning"])},
            "corpus": {"raw_edit_entries": 244, "expanded_gene_occurrences": 245},
        },
        "rankings": {"top_15_combinatorial_search_results": [
            {"global_rank_among_all_combinations": 1, "composite_series_system_utility": 0.1091},
            {"global_rank_among_all_combinations": 2, "composite_series_system_utility": 0.1053},
        ]},
        "product_defs": {"products": [{
            "product_variant_id": "ISLET1_DESIGN_A_V080_REF",
            "pending_assay_gates": ["Gate 34 hygiene, SafeCell, and orthogonality qualification"],
        }]},
        "readme_text": (
            "through `IIP-0083`, latest decision `DEC-166`\n"
            "current Layer-1 replay `A #1 = 0.1091`, `X #2 = 0.1052`, `B #25 = 0.0670`\n"
            "under `DEC-167`"
        ),
        "blueprint_text": "through `IIP-0083`, latest decision `DEC-166`\n`DEC-142` and `DEC-167`",
        "claude_text": (
            "244 edit entries and 245 expanded gene occurrences\n"
            "`261/261` genetic edit entries [`262` expanded gene tokens\n"
            "`Slot A` `#1` `ISLET1_CHASSIS_A_UNIVERSAL_LEAN_4LOCUS` `0.1093`\n"
            "`Slot B` `#25` `ISLET1_CHASSIS_B_HLA_C_RETAINED_6LOCUS_HYPOTHESIS` `0.0673`\n"
            "`Slot X` `#2` `ISLET1_CHASSIS_X_EMERGENT_CHALLENGER` `0.1055`"
        ),
        # Exercise the real allowlists and caller scanner, not a copied result.
        "manifest": r1.read_json_strict(repo / "manifest.json"),
        "gen_manifest_text": (repo / "scripts/generate_release_manifest.py").read_text(encoding="utf-8"),
        "supporting_boundaries_test_text": (repo / "tests/test_round3_supporting_boundaries.py").read_text(encoding="utf-8"),
    }


def _write_fixture_releases(root: Path, decision: str) -> None:
    for rel in ("connector/bundle/islet-1-draft/release.json", "src/data/release.json"):
        path = root / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps({"latestDecision": decision}), encoding="utf-8")


def _make_canonical_surface_view(
    proj: Dict[str, Any],
    odds_payload: Dict[str, Any],
    *,
    studies: int = 642,
    ceg_studies: int = 1259,
    release_authorizing: bool = False,
) -> Dict[str, Any]:
    return {
        "release_generation": proj["release_generation"],
        "registry_sha256": proj["registry_sha256"],
        "projection_sha256": proj["projection_sha256"],
        "odds_snapshot_sha256": cs.canonical_sha256(odds_payload),
        "live_odds_delta_pp": 0.0,
        "release_authorizing": release_authorizing,
        "studies": studies,
        "ceg_studies": ceg_studies,
        "exclusions": ["Non-authorizing pre-lab verification surface."],
        "counts": {
            "total_claims": len(proj["public_rows"]),
            "required_applicable_denominator": proj["required_applicable_denominator"],
            "coverage_current": proj["coverage_counts"]["current"],
            "projection_open_concerns": proj["coverage_counts"]["open_concerns"],
            "projection_what_is_still_unresolved": len(proj["what_is_still_unresolved"]),
            "studies": studies,
            "ceg_studies": ceg_studies,
        },
    }


def _make_public_provenance(node_id: str = "src:blueprint_spec_registry") -> Dict[str, Any]:
    return {
        "rights_status": "permitted_public",
        "independent_public_reproducibility_verified": True,
        "nodes": [
            {
                "node_id": node_id,
                "license_class": "CC-BY-4.0",
                "rule_c3_quarantined": False,
                "selection_relied_on_restricted_model": False,
                "public_redistribution_permitted": True,
                "rights_withdrawn": False,
                "private_fingerprint_present": False,
            }
        ],
    }


def _make_base_claim(
    *,
    claim_id: str = "CLM-EXACT-OPENS-R4-001",
    claim_statement: str = "Declared Open-S (D-Open-v2) donor digest matches ws3_public_section9p1_metadata.json.",
    display_prose: str = "Exact specification digest matched for D-Open-v2 OSH1_Switch1.",
    evidence_type: str = "exact_assertion",
    subject: Optional[Dict[str, Any]] = None,
    inputs: Optional[Dict[str, Any]] = None,
    assessment_spec: Optional[Dict[str, Any]] = None,
    state: Optional[Dict[str, Any]] = None,
    provenance: Optional[Dict[str, Any]] = None,
    claimed_inference_tags: Optional[List[str]] = None,
    evidence_payload: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    subj = subject or {
        "subject_type": "arm_route",
        "subject_id": "Open-S:D-Open-v2:R4-Open",
        "product_id": "D-Open-v2",
        "product_revision": "track2_v2_ws3_v1.1.0",
        "track2_v2_arm_id": "D-Open-v2",
        "route_id": "R4-Open",
        "archival_non_interchangeable_ids": ["ISLET1_OPEN_DOPEN_V1"],
        "parent_subject_id": "Open-S",
    }
    inp = inputs or {
        "raw_source_digests": {
            "ws3_public_section9p1_metadata.json": "24582cbe37dd243bc879eb844d41382951940962b8c2ecdd1e9f31abd0af7d7f",
            "blueprint_spec_registry.json": "2ef08257efff6a6a9af9243cf647ee96d80984432de60bb86d1c794a0878fc79",
            "stage0_master_gate_topology_v0.9.1.json": "723743cb157bf736e25e8cc85cbd01b266b06cd7e869c64b647b85bf4cb4ffac",
            "OSH1_Switch1_itr_sha256": "7e2c7144499e3822a12397d84152cc374261e3d4ea39ef64e417a58a39347bc7",
        },
        "consumed_fields": {"donor_id": "OSH1_Switch1", "itr_bp": 2915, "max_aav6_bp": 4700},
        "units": {"itr_bp": "bp", "max_aav6_bp": "bp"},
        "coordinate_convention": "1-based-closed",
        "ordered_relationships": ["5_ITR", "LHA", "PD4_L", "PGK1_300", "CDS", "BGH_PA", "PD4_R", "RHA", "3_ITR"],
        "multiplicity": 1,
        "input_schema_version": cs.SCHEMA_VERSION,
        "reference_snapshots": {"genome_build": "GRCh38"},
        "code_and_runtime": {"checker": "checks_schema_v1", "version": "1.0.0"},
        "model_and_stochastic_settings": {"deterministic": True},
    }
    aspec = assessment_spec or {
        "rule_id": "RULE-EXACT-DIGEST-AND-LENGTH",
        "rule_version": "1.0.0",
        "threshold_spec": {"max_itr_bp": 4700},
        "applicability_spec": {"arm": "Open-S", "route": "R4-Open"},
        "calibration_spec": {"type": "exact_deterministic"},
    }
    st = state or {
        "applicability": "required_applicable",
        "execution": "completed",
        "finding": "matches_spec",
        "freshness": "current",
        "authority": "non_authorizing_record",
    }
    prov = provenance or _make_public_provenance()
    run_key = cs.compute_run_key(subj, inp)
    assess_key = cs.compute_assessment_key(run_key, claim_id, aspec)
    bound_ep: Dict[str, Any] = dict(evidence_payload) if evidence_payload else {}
    if bound_ep and "assessed_run_key" not in bound_ep:
        bound_ep["assessed_run_key"] = run_key
    pub_perm = cs.evaluate_publication_permission(
        prov,
        public_text_fields=[
            claim_statement,
            display_prose,
            json.dumps(bound_ep, sort_keys=True),
        ],
    )
    return {
        "schema_version": cs.SCHEMA_VERSION,
        "claim_id": claim_id,
        "claim_statement": claim_statement,
        "display_prose": display_prose,
        "evidence_type": evidence_type,
        "claimed_inference_tags": claimed_inference_tags or [],
        "subject": subj,
        "context": {
            "population_or_material": "In-silico DNA sequence specification (not biological bank)",
            "species": "Homo sapiens (GRCh38 reference)",
            "tissue_or_lineage": "N/A (sequence specification)",
            "assay_or_protocol": "GATE-48 AAV6 donor length & digest check",
            "horizon": "Static specification snapshot",
            "denominator_definition": "1 locked donor entry",
            "units": "bp",
            "coordinate_convention": "1-based-closed",
            "scenario": "Track2-v2 canonical",
            "exclusions": [
                "Does not verify physical AAV6 packaging integrity (G48-06).",
                "Does not verify biological switch activity or clinical safety.",
            ],
        },
        "endpoint": {
            "endpoint_id": "ENDPT-AAV6-ITR-LENGTH-AND-DIGEST",
            "metric_name": "itr_to_itr_length_bp",
            "unit": "bp",
            "time_origin_defined": True,
            "reference_plateau_defined": True,
            "censored": False,
            "non_response_observed": False,
            "conflicting_sources": [],
        },
        "ownership": {
            "owning_source": "data/extracted/ws3_public_section9p1_metadata.json",
            "decision_it_may_change": "Pre-synthesis donor specification freeze (not wet-lab or clinical release)",
            "named_reviewer": "Independent IIP Reviewer (Track 2 v2)",
        },
        "inputs": inp,
        "assessment_spec": aspec,
        "state": st,
        "run_key": run_key,
        "assessment_key": assess_key,
        "provenance": prov,
        "publication_permission": pub_perm,
        "open_adverse_findings": [],
        "linked_dispositions": [],
        "live_odds_delta_pp": 0.0,
        "odds_mutation_permitted": False,
        "evidence_payload": bound_ep,
    }


class TestAstra10DeliberateAcceptanceCases(unittest.TestCase):
    """Exact implementation of all 10 deliberate acceptance/refusal tests from Astra Section 5."""

    def test_01_valid_exact_match_and_unrelated_prose_edit_invariance(self) -> None:
        """Test 1: Identical eligible input & exact rule + unrelated prose edit ->
        still current, only the narrow match is reported; refuses biological overclaim."""
        rec1 = _make_base_claim(display_prose="Initial plain-English wording for exact digest match.")
        val1 = cs.validate_claim_record(rec1)
        self.assertTrue(val1["valid"], f"Expected valid exact match: {val1['errors']}")
        self.assertEqual(rec1["state"]["finding"], "matches_spec")
        self.assertEqual(rec1["state"]["freshness"], "current")

        # Mutate ONLY unrelated prose wording -> run_key and assessment_key MUST remain identical!
        rec2 = copy.deepcopy(rec1)
        rec2["display_prose"] = "Rewritten clearer plain-English description; zero scientific input changes."
        self.assertEqual(cs.compute_run_key(rec2["subject"], rec2["inputs"]), rec1["run_key"])
        self.assertEqual(
            cs.compute_assessment_key(rec2["run_key"], rec2["claim_id"], rec2["assessment_spec"]),
            rec1["assessment_key"],
        )
        val2 = cs.validate_claim_record(rec2)
        self.assertTrue(val2["valid"])
        self.assertEqual(rec2["state"]["freshness"], "current")
        self.assertEqual(rec2["state"]["finding"], "matches_spec")

        # Attempting to overclaim biological clearance from an exact_assertion MUST be rejected!
        overclaim = _make_base_claim(claimed_inference_tags=["biological_clearance"])
        val_over = cs.validate_claim_record(overclaim)
        self.assertFalse(val_over["valid"])
        self.assertTrue(any("INVALID_INFERENCE_FOR_EVIDENCE_TYPE" in e for e in val_over["errors"]))

    def test_02_same_four_design_hashes_revised_decision_threshold(self) -> None:
        """Test 2: Same 4 design hashes + revised decision threshold ->
        reassess existing run; assessment_key changes; no stale favourable conclusion."""
        rec = _make_base_claim()
        self.assertEqual(len(rec["inputs"]["raw_source_digests"]), 4)
        self.assertEqual(rec["state"]["finding"], "matches_spec")

        # Tighten max_itr_bp from 4700 -> 2500 while keeping ALL 4 design hashes identical!
        new_spec = copy.deepcopy(rec["assessment_spec"])
        new_spec["threshold_spec"] = {"max_itr_bp": 2500}
        res = cs.reassess_existing_run_on_threshold_change(
            rec, new_assessment_spec=new_spec, new_finding="contradicts_spec"
        )
        self.assertTrue(res["run_key_unchanged"])
        self.assertTrue(res["assessment_key_changed"])
        self.assertTrue(res["prior_favourable_invalidated"])
        self.assertEqual(res["record"]["superseded_assessment"]["prior_freshness"], "stale_threshold_changed")
        self.assertEqual(res["record"]["state"]["finding"], "contradicts_spec")
        self.assertEqual(len(res["record"]["open_adverse_findings"]), 1)
        self.assertTrue(cs.validate_claim_record(res["record"])["valid"])

    def test_03_archival_opens_v1_to_v2_and_null_openm_v2_key_refusal(self) -> None:
        """Test 3: Archived Open-S v1 pointed at D-Open-v2, or null Open-M v2 key ->
        refuse inheritance, never collapse null keys, preserve valid separate Open-M identity."""
        archival_opens = {
            "subject_type": "product_revision",
            "subject_id": "Open-S:ISLET1_OPEN_DOPEN_V1",
            "product_id": "ISLET1_OPEN_DOPEN_V1",
            "product_revision": "iip0069_v1_archival",
            "track2_v2_arm_id": None,
        }
        active_opens_v2 = {
            "subject_type": "product_revision",
            "subject_id": "Open-S:D-Open-v2",
            "product_id": "D-Open-v2",
            "product_revision": "track2_v2",
            "track2_v2_arm_id": "D-Open-v2",
            "archival_non_interchangeable_ids": ["ISLET1_OPEN_DOPEN_V1"],
        }
        bind_archival = cs.validate_subject_binding(archival_opens, active_opens_v2)
        self.assertFalse(bind_archival["valid_binding"])
        self.assertTrue(any("REFUSED_ARCHIVAL_TO_V2_INHERITANCE" in r for r in bind_archival["reasons"]))

        # Open-M has track2_v2_arm_id=None and valid separate product ISLET1_OPEN_OHAPLO_V1
        open_m = {
            "subject_type": "product_revision",
            "subject_id": "Open-M:ISLET1_OPEN_OHAPLO_V1",
            "product_id": "ISLET1_OPEN_OHAPLO_V1",
            "product_revision": "iip0069_regional_fallback",
            "track2_v2_arm_id": None,
        }
        # Cannot join Open-M and archival Open-S v1 even though BOTH have track2_v2_arm_id=None!
        bind_null_join = cs.validate_subject_binding(archival_opens, open_m)
        self.assertFalse(bind_null_join["valid_binding"])
        self.assertTrue(any("REFUSED_NULL_V2_KEY_JOIN" in r for r in bind_null_join["reasons"]))
        self.assertEqual(bind_null_join["preserved_target_product_id"], "ISLET1_OPEN_OHAPLO_V1")

        # Canonical hashes of two null-v2-key products MUST NOT collide!
        h_archival = cs.canonical_sha256(cs.canonicalize_subject_for_hash(archival_opens))
        h_open_m = cs.canonical_sha256(cs.canonicalize_subject_for_hash(open_m))
        self.assertNotEqual(h_archival, h_open_m)

        # Open-M binds cleanly to ITSELF preserving ISLET1_OPEN_OHAPLO_V1
        bind_self_open_m = cs.validate_subject_binding(open_m, open_m)
        self.assertTrue(bind_self_open_m["valid_binding"])
        self.assertEqual(bind_self_open_m["preserved_target_product_id"], "ISLET1_OPEN_OHAPLO_V1")

        # Route-level claim cannot inherit a locus-level key
        locus_subj = {
            "subject_type": "locus",
            "subject_id": "OSH-1",
            "product_id": "D-Open-v2",
            "locus_id": "OSH-1",
        }
        route_subj = {
            "subject_type": "arm_route",
            "subject_id": "Open-S:D-Open-v2:R4-Open",
            "product_id": "D-Open-v2",
            "route_id": "R4-Open",
        }
        bind_locus_route = cs.validate_subject_binding(locus_subj, route_subj)
        self.assertFalse(bind_locus_route["valid_binding"])
        self.assertTrue(any("REFUSED_LOCUS_TO_ROUTE_INHERITANCE" in r for r in bind_locus_route["reasons"]))

    def test_04_route_concern_and_route_match_both_preserved_no_averaging(self) -> None:
        """Test 4: One route has a concern, another has a matching result ->
        show both; no design-wide clearance or silent averaging."""
        r3p_match = _make_base_claim(
            claim_id="CLM-OPENS-R3P-MATCH",
            subject={
                "subject_type": "arm_route",
                "subject_id": "Open-S:D-Open-v2:R3P-Open",
                "product_id": "D-Open-v2",
                "track2_v2_arm_id": "D-Open-v2",
                "route_id": "R3P-Open",
            },
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": "matches_spec",
                "freshness": "current",
                "authority": "non_authorizing_record",
            },
        )
        r4_concern = _make_base_claim(
            claim_id="CLM-OPENS-R4-CONCERN",
            subject={
                "subject_type": "arm_route",
                "subject_id": "Open-S:D-Open-v2:R4-Open",
                "product_id": "D-Open-v2",
                "track2_v2_arm_id": "D-Open-v2",
                "route_id": "R4-Open",
            },
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": "adverse_concern",
                "freshness": "current",
                "authority": "requires_independent_iip_review",
            },
        )
        agg = cs.aggregate_design_route_status([r3p_match, r4_concern])
        self.assertEqual(agg["route_count"], 2)
        self.assertTrue(agg["has_route_concern"])
        self.assertTrue(agg["has_route_match"])
        self.assertFalse(agg["design_wide_clearance_permitted"])
        self.assertFalse(agg["silent_averaging_permitted"])
        self.assertEqual([r["route_id"] for r in agg["route_concerns"]], ["R4-Open"])
        self.assertEqual([r["route_id"] for r in agg["route_matches"]], ["R3P-Open"])

    def test_05_stale_concern_plus_rerun_error_and_explicit_disposition(self) -> None:
        """Test 5: A previous concern becomes stale and the next run errors ->
        both facts remain visible until explicit linked disposition; rerun cannot clear hold."""
        prior_concern = _make_base_claim(
            claim_id="CLM-OPENC-HOLD-001",
            evidence_type="governance_rule",
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": "hold",
                "freshness": "current",
                "authority": "requires_legal_counsel_gate46",
            },
        )
        # Design input changes (making prior check stale) AND next rerun errors!
        changed_inputs = copy.deepcopy(prior_concern["inputs"])
        changed_inputs["consumed_fields"]["itr_bp"] = 2920
        after_err = cs.reconcile_claim_lifecycle(
            prior_concern,
            new_inputs=changed_inputs,
            new_execution="error",
            new_error_reason="UPSTREAM_PARSER_TIMEOUT",
        )
        # BOTH facts must remain visible!
        self.assertEqual(after_err["state"]["execution"], "error")
        self.assertEqual(after_err["state"]["freshness"], "stale_input_changed")
        self.assertEqual(after_err["latest_run_error"], "UPSTREAM_PARSER_TIMEOUT")
        open_items = [c for c in after_err["open_adverse_findings"] if c["status"] == "OPEN"]
        self.assertEqual(len(open_items), 1)
        self.assertTrue(open_items[0]["stale_since_input_change"])
        self.assertIn("Earlier concern still open", open_items[0]["display_note"])

        # A clean rerun WITHOUT an explicit LinkedDisposition CANNOT discharge a reviewed hold!
        after_rerun_no_disp = cs.reconcile_claim_lifecycle(
            after_err,
            new_execution="completed",
            new_finding="matches_spec",
        )
        self.assertEqual(after_rerun_no_disp["state"]["finding"], "hold")
        self.assertEqual(
            len([c for c in after_rerun_no_disp["open_adverse_findings"] if c["status"] == "OPEN"]),
            1,
        )

        # An explicit LinkedDisposition discharges the finding cleanly with full audit trail.
        fid = open_items[0]["finding_id"]
        after_disp = cs.reconcile_claim_lifecycle(
            after_rerun_no_disp,
            new_execution="completed",
            new_finding="matches_spec",
            explicit_disposition={
                "disposition_id": "DISP-GATE46-001",
                "target_finding_id": fid,
                "reviewer": "Patent Counsel & Independent IIP Reviewer",
                "decision_id": "DEC-999",
                "rationale": "Executed licence docket verified.",
                "supporting_evidence_ref": "docket/gate46_executed_licence_ref.json",
                "disposition_action": "resolved_with_evidence",
            },
        )
        self.assertEqual(after_disp["state"]["finding"], "matches_spec")
        self.assertEqual(
            len([c for c in after_disp["open_adverse_findings"] if c["status"] == "OPEN"]),
            0,
        )
        self.assertEqual(len(after_disp["linked_dispositions"]), 1)

    def test_06_unsupported_affinity_uncalibrated_model_and_synthetic_fixture(self) -> None:
        """Test 6: Unsupported affinity, uncalibrated model, or synthetic gate receipt ->
        NO biological or release verdict even if a numeric value exists."""
        # (a) Boltz-2 protein-protein affinity (unsupported endpoint) with numeric score 0.94
        boltz_ppi = cs.evaluate_model_or_fixture_refusal(
            evidence_type="conditional_model",
            model_supported_endpoint=False,
            model_calibrated=True,
            numeric_value=0.94,
            requested_verdict="biological_clearance",
        )
        self.assertFalse(boltz_ppi["verdict_permitted"])
        self.assertIsNone(boltz_ppi["biological_verdict"])
        self.assertIsNone(boltz_ppi["release_verdict"])
        self.assertEqual(boltz_ppi["finding"], "no_verdict_refused")
        self.assertIn("UNSUPPORTED_MODEL_ENDPOINT_SCOPE", boltz_ppi["reasons"])

        # (b) CellGemma failed Step-0 benchmark / uncalibrated with numeric score 0.1266
        cellgemma = cs.evaluate_model_or_fixture_refusal(
            evidence_type="exploratory_prediction",
            model_supported_endpoint=True,
            model_calibrated=False,
            benchmark_failed=True,
            numeric_value=0.1266,
            requested_verdict="biological_clearance",
        )
        self.assertFalse(cellgemma["verdict_permitted"])
        self.assertIn("UNCALIBRATED_MODEL", cellgemma["reasons"])
        self.assertIn("PREREGISTERED_BENCHMARK_STOP_RULE_FAILED", cellgemma["reasons"])

        # (c) Synthetic gate receipt with passing numeric kill log10=4.5
        synth = cs.evaluate_model_or_fixture_refusal(
            evidence_type="empirical_observation",
            model_supported_endpoint=True,
            model_calibrated=True,
            synthetic_fixture=True,
            numeric_value=4.5,
            requested_verdict="release_authorized",
        )
        self.assertFalse(synth["verdict_permitted"])
        self.assertEqual(synth["execution"], "synthetic_fixture_only")
        self.assertIn("SYNTHETIC_FIXTURE_NOT_PHYSICAL_EVIDENCE", synth["reasons"])

        # (d) Schema validator also rejects synthetic_fixture=True paired with matches_spec
        bad_synth_claim = _make_base_claim(
            evidence_type="empirical_observation",
            state={
                "applicability": "required_applicable",
                "execution": "synthetic_fixture_only",
                "finding": "matches_spec",
                "freshness": "current",
                "authority": "disposition_locked",
            },
            evidence_payload={"synthetic_fixture": True, "log10_kill": 4.5},
        )
        v = cs.validate_claim_record(bad_synth_claim)
        self.assertFalse(v["valid"])
        self.assertTrue(any("SYNTHETIC_FIXTURE" in e or "NON_COMPLETED_EXECUTION" in e for e in v["errors"]))

    def test_07_restricted_ranking_with_stripped_names_and_scores_denied_from_provenance(self) -> None:
        """Test 7: Restricted ranking with ALL model names and scores removed ->
        deny export purely from provenance (text lint alone would miss it), zero public row/count."""
        # Completely benign text — ZERO model names, ZERO numeric scores, ZERO forbidden keywords!
        benign_statement = "Candidate priority list item A placed ahead of item B."
        benign_prose = "Priority order derived for internal triage."
        restricted_provenance = {
            "rights_status": "permitted_public",
            "independent_public_reproducibility_verified": False,
            "nodes": [
                {
                    "node_id": "upstream:private_ranker_01",
                    "license_class": "CC-BY-NC-4.0",
                    "rule_c3_quarantined": True,
                    "selection_relied_on_restricted_model": True,
                    "public_redistribution_permitted": False,
                    "rights_withdrawn": False,
                    "private_fingerprint_present": False,
                }
            ],
        }
        perm = cs.evaluate_publication_permission(
            restricted_provenance,
            public_text_fields=[benign_statement, benign_prose],
        )
        # Text lint found 0 hits, YET provenance gate DENIES export!
        self.assertEqual(perm["text_lint_hits"], [])
        self.assertFalse(perm["permitted"])
        self.assertEqual(perm["status"], "DENIED_RULE_C3_RESTRICTED_PROVENANCE")

        # Verify public projection emits ZERO rows, ZERO count, and ZERO derived status for this record!
        restricted_rec = _make_base_claim(
            claim_id="CLM-RESTRICTED-STRIPPED-001",
            claim_statement=benign_statement,
            display_prose=benign_prose,
            provenance=restricted_provenance,
        )
        public_ok_rec = _make_base_claim(claim_id="CLM-PUBLIC-OK-001")
        proj = cs.build_public_projection(
            release_generation="gen-post-audit-test",
            registry_sha256="2ef08257efff6a6a9af9243cf647ee96d80984432de60bb86d1c794a0878fc79",
            records=[restricted_rec, public_ok_rec],
        )
        self.assertEqual(len(proj["public_rows"]), 1)
        self.assertEqual(proj["public_rows"][0]["claim_id"], "CLM-PUBLIC-OK-001")
        self.assertEqual(proj["required_applicable_denominator"], 1)

        # Rights withdrawal ALSO stops public display
        withdrawn_prov = _make_public_provenance("src:withdrawn_source")
        withdrawn_prov["nodes"][0]["rights_withdrawn"] = True
        perm_w = cs.evaluate_publication_permission(withdrawn_prov)
        self.assertFalse(perm_w["permitted"])
        self.assertEqual(perm_w["status"], "DENIED_RIGHTS_WITHDRAWN")

        # Secondary text-lint backstop catches leaked restricted keywords even if provenance was mislabeled
        perm_lint = cs.evaluate_publication_permission(
            _make_public_provenance(),
            public_text_fields=["Summary referencing AlphaFold Kinome predictions."],
        )
        self.assertFalse(perm_lint["permitted"])
        self.assertEqual(perm_lint["status"], "DENIED_RULE_C3_TEXT_BACKSTOP")

    def test_08_trace_no_plateau_no_response_late_origin_conflict_and_equal_t50(self) -> None:
        """Test 8: Distinct reasons survive for no plateau, no response, tiny amplitude,
        late first observation (no rebasing!), conflicting sources, censoring, and equal-t50."""
        # (a) Undefined reference plateau
        r_no_plateau = cs.evaluate_kinetic_trace_claim(
            times_min=[0.0, 4.0, 10.0, 15.0],
            values=[1.0, 0.5, 0.1, 0.0],
            reference_plateau_defined=False,
        )
        self.assertEqual(r_no_plateau["execution"], "undefined_reference")
        self.assertEqual(r_no_plateau["reason_code"], "UNDEFINED_REFERENCE_PLATEAU")

        # (b) Non-response
        r_non_resp = cs.evaluate_kinetic_trace_claim(
            times_min=[0.0, 5.0, 15.0],
            values=[0.0, 0.0, 0.0],
            non_response_observed=True,
        )
        self.assertEqual(r_non_resp["finding"], "no_measurable_outcome")
        self.assertEqual(r_non_resp["reason_code"], "NON_RESPONSE_OBSERVED")

        # (c) Tiny amplitude self-normalized trap (cannot win on speed!)
        r_tiny = cs.evaluate_kinetic_trace_claim(
            times_min=[0.0, 2.0, 6.0, 15.0],
            values=[1.0, 0.5, 0.1, 0.0],
            peak_amplitude=0.05,
            min_amplitude_for_valid_response=0.20,
        )
        self.assertEqual(r_tiny["finding"], "no_measurable_outcome")
        self.assertEqual(r_tiny["reason_code"], "TINY_AMPLITUDE_BELOW_RESPONSE_FLOOR")

        # (d) Late first observation (missing t=0 origin -> MUST NOT rebase!)
        r_late = cs.evaluate_kinetic_trace_claim(
            times_min=[3.0, 6.0, 11.0, 18.0],
            values=[1.0, 0.5, 0.1, 0.0],
            time_origin_defined=True,
        )
        self.assertEqual(r_late["execution"], "invalid_input")
        self.assertEqual(r_late["finding"], "no_verdict_refused")
        self.assertEqual(r_late["reason_code"], "MISSING_TIME_ORIGIN_NO_REBASING_ALLOWED")
        self.assertFalse(r_late["rebasing_applied"])

        # (e) Conflicting source values (betaAir 2-4 wk narrative vs up to 8 wk legend)
        r_conflict = cs.evaluate_kinetic_trace_claim(
            times_min=[],
            values=[],
            conflicting_source_values=[
                {"locator": "betaAir §3.3 narrative", "value": "2-4 weeks detectability"},
                {"locator": "betaAir Fig. 2 legend", "value": "up to 8 weeks fasting"},
            ],
        )
        self.assertEqual(r_conflict["reason_code"], "CONFLICTING_SOURCE_VALUES")
        self.assertEqual(len(r_conflict["preserved_sources"]), 2)

        # (f) Right-censored trace (threshold 0.1 never reached by t=15 min)
        r_censored = cs.evaluate_kinetic_trace_claim(
            times_min=[0.0, 4.0, 10.0, 15.0],
            values=[1.0, 0.5, 0.35, 0.25],
        )
        self.assertEqual(r_censored["execution"], "censored")
        self.assertEqual(r_censored["reason_code"], "RIGHT_CENSORED_AT_OBSERVATION_LIMIT")

        # (g) Layer-4 equal falling t50=4.338527 min counterexample with divergent t90 (10.055 vs 19.173 min)!
        # Uses active R2-MODEL-02 sampling cadence (dt <= 0.5 min for t < 5, dt <= 1.0 min for t >= 5)
        # so monotone envelope bounds clear on the fast tail while the slow tail definitively breaches t90 > 11.0.
        fast_ts = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.338527, 4.5, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 10.055, 11.0, 12.0, 13.0, 14.0, 15.0]
        fast_vs = [1.0, 0.96, 0.90, 0.84, 0.78, 0.72, 0.66, 0.60, 0.54, 0.5, 0.45, 0.38, 0.28, 0.21, 0.16, 0.13, 0.105, 0.1, 0.0, 0.0, 0.0, 0.0, 0.0]
        r_fast_tail = cs.evaluate_kinetic_trace_claim(
            times_min=fast_ts,
            values=fast_vs,
            t50_max_min=4.5,
            t90_max_min=11.0,
            mean_transit_max_min=5.5,
        )
        slow_ts = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.338527, 4.5, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0, 17.0, 18.0, 19.0, 19.173, 20.0, 21.0, 22.0, 23.0, 24.0, 25.0]
        slow_vs = [1.0, 0.96, 0.90, 0.84, 0.78, 0.72, 0.66, 0.60, 0.54, 0.5, 0.48, 0.44, 0.40, 0.36, 0.32, 0.29, 0.27, 0.25, 0.23, 0.22, 0.21, 0.20, 0.18, 0.16, 0.14, 0.11, 0.1, 0.08, 0.06, 0.04, 0.02, 0.01, 0.0]
        r_slow_tail = cs.evaluate_kinetic_trace_claim(
            times_min=slow_ts,
            values=slow_vs,
            t50_max_min=4.5,
            t90_max_min=11.0,
            mean_transit_max_min=5.5,
        )
        self.assertAlmostEqual(r_fast_tail["t50_min"], 4.338527, places=5)
        self.assertAlmostEqual(r_slow_tail["t50_min"], 4.338527, places=5)
        self.assertEqual(r_fast_tail["finding"], "inside_bound")
        self.assertEqual(r_slow_tail["finding"], "outside_bound")
        self.assertNotEqual(r_fast_tail["finding"], r_slow_tail["finding"])

        # All distinct failure/edge reasons are genuinely distinct strings
        distinct_reasons = {
            r_no_plateau["reason_code"],
            r_non_resp["reason_code"],
            r_tiny["reason_code"],
            r_late["reason_code"],
            r_conflict["reason_code"],
            r_censored["reason_code"],
        }
        self.assertEqual(len(distinct_reasons), 6)

    def test_09_duplicate_trial_rule_own_source_and_post_outcome_input(self) -> None:
        """Test 9: Duplicate trial report, rule's own source, or post-outcome input ->
        link, classify, or exclude; NEVER award an independent win."""
        # (a) Duplicate/overlapping trial cohort (Shapiro & Ramzy NCT03163511)
        dup_trial = cs.adjudicate_retrospective_evidence_record(
            {
                "case_id": "PEC-Direct-Ramzy-2021",
                "linked_cohort_id": "NCT03163511",
                "is_duplicate_or_overlapping_cohort": True,
                "known_before_outcome": True,
            }
        )
        self.assertFalse(dup_trial["independent_win_permitted"])
        self.assertEqual(dup_trial["classification"], "LINKED_OVERLAPPING_COHORT_OR_LONGITUDINAL_REPORT")
        self.assertEqual(dup_trial["linked_cohort_id"], "NCT03163511")

        # (b) Conflating 63% explanted units with 6/17 participant C-peptide response rate
        unit_conflation = cs.adjudicate_retrospective_evidence_record(
            {
                "case_id": "PEC-Direct-Shapiro-Unit-Conflation",
                "conflates_unit_denominator_with_patient_rate": True,
                "known_before_outcome": True,
            }
        )
        self.assertFalse(unit_conflation["independent_win_permitted"])
        self.assertEqual(unit_conflation["classification"], "REFUSED_DENOMINATOR_CONFLATION")

        # (c) Rule's own calibration/citation source (betaAir / UP421 / PMID:22047558)
        own_source = cs.adjudicate_retrospective_evidence_record(
            {
                "case_id": "betaAir-PMID-30074059",
                "used_in_rule_or_model_development": True,
                "known_before_outcome": True,
            }
        )
        self.assertFalse(own_source["independent_win_permitted"])
        self.assertEqual(own_source["classification"], "IN_SAMPLE_REGRESSION_ONLY")

        # (d) Post-outcome input
        post_outcome = cs.adjudicate_retrospective_evidence_record(
            {
                "case_id": "fitted-post-outcome-case",
                "known_before_outcome": False,
            }
        )
        self.assertFalse(post_outcome["independent_win_permitted"])
        self.assertEqual(post_outcome["classification"], "EXCLUDED_POST_OUTCOME_INPUT")

        # (e) Partial sponsor report (VX-264 missed day-90 endpoint, missing parameters)
        vx264 = cs.adjudicate_retrospective_evidence_record(
            {
                "case_id": "VX-264-sponsor-press-release",
                "known_before_outcome": True,
                "missingness_reason": "not_reported",
            }
        )
        self.assertFalse(vx264["independent_win_permitted"])
        self.assertEqual(vx264["classification"], "INELIGIBLE_PARTIAL_OR_MISSING_RECORD")

        # (f) Positive control: genuinely independent pre-registered out-of-sample case
        # (ASTRA-R01-10 & ASTRA-R02-08: all 6 disqualifiers explicitly verified False)
        valid_oos = cs.adjudicate_retrospective_evidence_record(
            {
                "case_id": "PROSPECTIVE-STAGE0-INDEPENDENT-001",
                "cohort_id": "COHORT-STAGE0-PROSPECTIVE-001",
                "cohort_overlap_checked": True,
                "is_duplicate_or_overlapping_cohort": False,
                "used_in_rule_or_model_development": False,
                "conflates_unit_denominator_with_patient_rate": False,
                "cross_product_or_cross_regimen_pooling": False,
                "non_islet_or_wrong_species_context": False,
                "known_before_outcome": True,
                "exposure_unknown": False,
                "independent_blind_adjudication_verified": True,
                "endpoint_status": "verified_primary",
            }
        )
        self.assertTrue(valid_oos["independent_win_permitted"])
        self.assertTrue(valid_oos["eligible_for_out_of_sample_scoring"])
        self.assertEqual(valid_oos["classification"], "ELIGIBLE_OUT_OF_SAMPLE")

    def test_10_cross_surface_disagreement_odds_mutation_and_empty_denominator(self) -> None:
        """Test 10: Connector/page disagree about current release OR any check changes odds
        payload -> reject publication and retain last coherent view."""
        rec = _make_base_claim()
        proj = cs.build_public_projection(
            release_generation="gen-new-2026-12-12",
            registry_sha256="2ef08257efff6a6a9af9243cf647ee96d80984432de60bb86d1c794a0878fc79",
            records=[rec],
        )
        odds_before = {
            "core_3_modular_pct": 54.1163,
            "core_3_locked_pct": 50.7782,
            "track1_6arm_modular_pct": 73.5239,
            "track2_tier1_3arm_zd_pct": 63.7079,
        }
        coherent_view = _make_canonical_surface_view(proj, odds_before, studies=642, ceg_studies=1259)

        # (a) Happy path: coherent views + identical odds -> ACCEPTED
        ok = cs.validate_public_export_bundle(
            projection=proj,
            odds_payload_before=odds_before,
            odds_payload_after=copy.deepcopy(odds_before),
            page_view=coherent_view,
            connector_view=copy.deepcopy(coherent_view),
            last_coherent_generation="gen-prev-coherent",
        )
        self.assertTrue(ok["publication_accepted"])
        self.assertEqual(ok["active_generation"], "gen-new-2026-12-12")

        # (b) Connector lags on old release generation -> REJECTED, retain last coherent view
        lagging_connector = copy.deepcopy(coherent_view)
        lagging_connector["release_generation"] = "gen-old-stale"
        rej_gen = cs.validate_public_export_bundle(
            projection=proj,
            odds_payload_before=odds_before,
            odds_payload_after=copy.deepcopy(odds_before),
            page_view=coherent_view,
            connector_view=lagging_connector,
            last_coherent_generation="gen-prev-coherent",
        )
        self.assertFalse(rej_gen["publication_accepted"])
        self.assertTrue(rej_gen["retained_previous_coherent_view"])
        self.assertEqual(rej_gen["active_generation"], "gen-prev-coherent")
        self.assertTrue(any("CROSS_SURFACE_RELEASE_MISMATCH" in r for r in rej_gen["reasons"]))

        # (c) Any check mutates odds payload by even 0.0001 pp -> REJECTED!
        mutated_odds = copy.deepcopy(odds_before)
        mutated_odds["track2_tier1_3arm_zd_pct"] = 63.7080
        rej_odds = cs.validate_public_export_bundle(
            projection=proj,
            odds_payload_before=odds_before,
            odds_payload_after=mutated_odds,
            page_view=coherent_view,
            connector_view=copy.deepcopy(coherent_view),
            last_coherent_generation="gen-prev-coherent",
        )
        self.assertFalse(rej_odds["publication_accepted"])
        self.assertEqual(rej_odds["active_generation"], "gen-prev-coherent")
        self.assertTrue(any("ODDS_PAYLOAD_MUTATED" in r for r in rej_odds["reasons"]))

        # (d) Empty applicable denominator -> displays "No applicable checks" & preserves unknown_applicability separately!
        unknown_rec = _make_base_claim(
            claim_id="CLM-UNKNOWN-APP-001",
            state={
                "applicability": "unknown_applicability",
                "execution": "not_run",
                "finding": "unresolved",
                "freshness": "current",
                "authority": "non_authorizing_record",
            },
        )
        empty_proj = cs.build_public_projection(
            release_generation="gen-empty-denom",
            registry_sha256="2ef08257efff6a6a9af9243cf647ee96d80984432de60bb86d1c794a0878fc79",
            records=[unknown_rec],
        )
        self.assertEqual(empty_proj["required_applicable_denominator"], 0)
        self.assertEqual(empty_proj["unknown_applicability_count"], 1)
        self.assertEqual(empty_proj["coverage_display"], "No applicable checks")


class TestFourP0ZeroGpuConsistencyChecks(unittest.TestCase):
    """Tests all 4 $0-GPU P0 consistency checks from Astra Section 3."""

    def test_p0_1_whole_product_consistency(self) -> None:
        """P0-1: Reject impossible composites even when every component hashes cleanly."""
        # Impossible composite mixing mutually exclusive OSH1_VTCN1 and OSH1_IL1RN (all hashes valid!)
        impossible_mutual_excl = cs.check_p0_whole_product_consistency(
            "COMBINED-OPEN-N-IMPOSSIBLE",
            [
                {
                    "product_id": "O-Null-v2",
                    "product_revision": "track2_v2",
                    "route_id": "R2-Open",
                    "assembly_id": "ASM-01",
                    "evidence_population_id": "POP-ALLO-HPSC",
                    "declared_components": ["OSH1_Switch1", "OSH1_VTCN1"],
                    "component_hash_valid": True,
                },
                {
                    "product_id": "O-Null-v2",
                    "product_revision": "track2_v2",
                    "route_id": "R2-Open",
                    "assembly_id": "ASM-01",
                    "evidence_population_id": "POP-ALLO-HPSC",
                    "declared_components": ["OSH1_IL1RN", "OSH2_Switch2_C_Cterm"],
                    "component_hash_valid": True,
                },
            ],
        )
        self.assertFalse(impossible_mutual_excl["coherent"])
        self.assertEqual(impossible_mutual_excl["finding"], "contradicts_spec")
        self.assertTrue(impossible_mutual_excl["all_component_hashes_valid"])
        self.assertTrue(
            any("MUTUALLY_EXCLUSIVE_COMPOSITE:OSH1_VTCN1_AND_OSH1_IL1RN" in c for c in impossible_mutual_excl["conflicts"])
        )

        # Impossible composite mixing Zimislecel immunosuppressed efficacy with UP421 drug-free status
        impossible_pop = cs.check_p0_whole_product_consistency(
            "COMBINED-DRUGFREE-STEMCELL-IMPOSSIBLE",
            [
                {
                    "product_id": "Zimislecel",
                    "product_revision": "day365",
                    "route_id": "portal",
                    "assembly_id": "stemcell",
                    "evidence_population_id": "IMMUNOSUPPRESSED_COHORT",
                    "component_hash_valid": True,
                },
                {
                    "product_id": "UP421",
                    "product_revision": "month14",
                    "route_id": "intramuscular",
                    "assembly_id": "donor_islet",
                    "evidence_population_id": "DRUG_FREE_COHORT",
                    "component_hash_valid": True,
                },
            ],
        )
        self.assertFalse(impossible_pop["coherent"])
        self.assertEqual(impossible_pop["finding"], "contradicts_spec")

        # Valid coherent single-revision product
        coherent = cs.check_p0_whole_product_consistency(
            "COMBINED-OPENS-COHERENT",
            [
                {
                    "product_id": "D-Open-v2",
                    "product_revision": "track2_v2",
                    "route_id": "R4-Open",
                    "assembly_id": "ASM-DOPEN-4SITE",
                    "evidence_population_id": "POP-AUTO-HPSC",
                    "declared_components": ["OSH1_Switch1", "OSH1_IL1RN"],
                    "component_hash_valid": True,
                },
                {
                    "product_id": "D-Open-v2",
                    "product_revision": "track2_v2",
                    "route_id": "R4-Open",
                    "assembly_id": "ASM-DOPEN-4SITE",
                    "evidence_population_id": "POP-AUTO-HPSC",
                    "declared_components": ["OSH2_Switch2_C_Cterm", "OSH2_FSP1"],
                    "component_hash_valid": True,
                },
            ],
        )
        self.assertTrue(coherent["coherent"])
        self.assertEqual(coherent["finding"], "matches_spec")

    def test_p0_2_cross_obligation_feasibility_intersection(self) -> None:
        """P0-2: Disjoint complete sets -> reject; incomplete set -> unresolved; non-empty -> exact set."""
        # Disjoint authoritative complete sets (e.g. R4-Open requires dual-switch clearance vs held allogeneic R4)
        disjoint = cs.check_p0_cross_obligation_feasibility(
            [
                {
                    "obligation_id": "OBL-ALLO-ALLOWED-ROUTES",
                    "authoritative_complete": True,
                    "supported_options": ["R3P-Open", "R2-Open", "4A-OpenV3"],
                },
                {
                    "obligation_id": "OBL-REQUESTED-UNRETRIEVABLE-R4",
                    "authoritative_complete": True,
                    "supported_options": ["R4-Open"],
                },
            ]
        )
        self.assertEqual(disjoint["finding"], "contradicts_spec")
        self.assertEqual(disjoint["reason_code"], "DISJOINT_MANDATORY_OBLIGATIONS")
        self.assertEqual(disjoint["feasible_options"], [])
        self.assertEqual(len(disjoint["disjoint_pairs"]), 1)

        # Incomplete obligation set -> MUST mark unresolved (never falsely reject or falsely clear!)
        incomplete = cs.check_p0_cross_obligation_feasibility(
            [
                {
                    "obligation_id": "OBL-ROUTE-SET",
                    "authoritative_complete": True,
                    "supported_options": ["R3P-Open", "R2-Open"],
                },
                {
                    "obligation_id": "OBL-GATE46-EU-COUNSEL",
                    "authoritative_complete": False,
                    "supported_options": [],
                },
            ]
        )
        self.assertEqual(incomplete["finding"], "unresolved")
        self.assertEqual(incomplete["reason_code"], "INCOMPLETE_OBLIGATION_SET")
        self.assertEqual(incomplete["incomplete_obligations"], ["OBL-GATE46-EU-COUNSEL"])

        # Non-empty complete intersection -> returns exact feasible options
        feasible = cs.check_p0_cross_obligation_feasibility(
            [
                {
                    "obligation_id": "OBL-OPEN-M-ROUTES",
                    "authoritative_complete": True,
                    "supported_options": ["R3P-Open", "R2-Open"],
                },
                {
                    "obligation_id": "OBL-POROUS-POUCH-ONLY",
                    "authoritative_complete": True,
                    "supported_options": ["R3P-Open", "R2-Open", "R3P"],
                },
            ]
        )
        self.assertEqual(feasible["finding"], "matches_spec")
        self.assertEqual(feasible["feasible_options"], ["R2-Open", "R3P-Open"])

    def test_p0_3_genome_integrity_scope_honesty(self) -> None:
        """P0-3: Reject diploid/whole-product integrity claims backed only by reference search,
        single locus, partial mapping, or different product; keep unresolved risks explicit."""
        # Reference-genome-only claim asserting diploid integrity -> REJECTED!
        ref_only = cs.check_p0_genome_integrity_scope_honesty(
            {
                "claimed_scope": "diploid_integrity_verified",
                "evidence_basis": ["reference_genome_search", "annotation_overlap_encode_gtex"],
                "same_product_revision_observed": False,
                "complete_locus_mapping": False,
                "loci_assessed": ["OSH-1"],
                "loci_edited_total": 4,
            }
        )
        self.assertTrue(ref_only["claim_rejected"])
        self.assertEqual(ref_only["finding"], "no_verdict_refused")
        self.assertIn("rearrangements", ref_only["explicitly_unresolved_risks"])
        self.assertIn("translocation_gy006", ref_only["explicitly_unresolved_risks"])
        self.assertIn("copy_state", ref_only["explicitly_unresolved_risks"])
        self.assertIn("observed_diploid_product_integrity", ref_only["explicitly_unresolved_risks"])

        # Honestly scoped narrow reference-annotation overlap check -> ACCEPTED, while keeping diploid risks unresolved!
        narrow_ref = cs.check_p0_genome_integrity_scope_honesty(
            {
                "claimed_scope": "reference_hg38_annotation_overlap_only",
                "evidence_basis": ["reference_genome_search", "annotation_overlap_encode_gtex"],
                "same_product_revision_observed": False,
                "complete_locus_mapping": True,
                "loci_assessed": ["OSH-1", "OSH-2"],
                "loci_edited_total": 2,
            }
        )
        self.assertFalse(narrow_ref["claim_rejected"])
        self.assertEqual(narrow_ref["finding"], "matches_spec")
        self.assertIn("rearrangements", narrow_ref["explicitly_unresolved_risks"])

    def test_p0_4_safeguard_independence_and_common_failure_graph(self) -> None:
        """P0-4: Single-node ablation catches direct & transitive common failure nodes and
        refuses multiplying marginal rates from different populations."""
        # (a) Direct shared promoter (IIP-0080 / GY-042): OSH1_Switch1 & OSH2_Switch2 both use PGK1_300!
        shared_promoter = cs.check_p0_safeguard_independence_graph(
            [
                {
                    "safeguard_id": "OSH1_Switch1",
                    "evidence_population_id": "POP-DOPEN-BANK",
                    "critical_dependencies": ["locus:chr20:OSH-1", "promoter:PGK1_300", "drug:AP1903"],
                },
                {
                    "safeguard_id": "OSH2_Switch2_C_Cterm",
                    "evidence_population_id": "POP-DOPEN-BANK",
                    "critical_dependencies": ["locus:chr6:OSH-2", "promoter:PGK1_300", "drug:4-OHT"],
                },
            ]
        )
        self.assertFalse(shared_promoter["independence_credit_permitted"])
        self.assertEqual(shared_promoter["finding"], "contradicts_spec")
        self.assertEqual(
            [n["removed_node"] for n in shared_promoter["shared_failure_nodes"]],
            ["promoter:PGK1_300"],
        )

        # (b) Transitive 2-hop shared ancestor (e.g., IIP-0082 / GY-044 shared post-translational kinase axis)
        transitive_shared = cs.check_p0_safeguard_independence_graph(
            [
                {
                    "safeguard_id": "Switch_Layer_1",
                    "evidence_population_id": "POP-BANK-1",
                    "critical_dependencies": ["effector:casp8_activation"],
                },
                {
                    "safeguard_id": "Switch_Layer_2",
                    "evidence_population_id": "POP-BANK-1",
                    "critical_dependencies": ["effector:casp3_activation"],
                },
            ],
            dependency_edges=[
                ("effector:casp8_activation", "axis:shared_phospho_kinase_inactivation"),
                ("effector:casp3_activation", "axis:shared_phospho_kinase_inactivation"),
            ],
        )
        self.assertFalse(transitive_shared["independence_credit_permitted"])
        self.assertEqual(
            [n["removed_node"] for n in transitive_shared["shared_failure_nodes"]],
            ["axis:shared_phospho_kinase_inactivation"],
        )

        # (c) Disjoint dependency graphs BUT different evidence populations + multiplying marginal rates -> REFUSED!
        diff_pops = cs.check_p0_safeguard_independence_graph(
            [
                {
                    "safeguard_id": "SG-A",
                    "evidence_population_id": "POP-TCELL-DISTASI",
                    "critical_dependencies": ["dep:A1"],
                },
                {
                    "safeguard_id": "SG-B",
                    "evidence_population_id": "POP-SC-BETA-HPSC",
                    "critical_dependencies": ["dep:B1"],
                },
            ],
            claim_multiplies_marginal_rates=True,
        )
        self.assertFalse(diff_pops["independence_credit_permitted"])
        self.assertTrue(
            any("POPULATION_MISMATCH_NO_MARGINAL_MULTIPLICATION" in r for r in diff_pops["reasons"])
        )

        # (d) Genuinely disjoint dependency graph on matched population:
        #     ASTRA-R01-14: graph disjointness alone gives no_declared_common_node=True while keeping
        #     independence_credit_permitted=False until joint_empirical_evidence_verified=True!
        disjoint_graph_only = cs.check_p0_safeguard_independence_graph(
            [
                {
                    "safeguard_id": "SG-1",
                    "evidence_population_id": "POP-MATCHED-BANK",
                    "critical_dependencies": ["promoter:A", "locus:chr6", "trigger:AP1903"],
                },
                {
                    "safeguard_id": "SG-2",
                    "evidence_population_id": "POP-MATCHED-BANK",
                    "critical_dependencies": ["promoter:B", "locus:chr20", "trigger:4-OHT"],
                },
            ],
            claim_multiplies_marginal_rates=True,
        )
        self.assertTrue(disjoint_graph_only["no_declared_common_node"])
        self.assertFalse(disjoint_graph_only["independence_credit_permitted"])
        self.assertEqual(disjoint_graph_only["finding"], "unresolved")

        genuinely_disjoint = cs.check_p0_safeguard_independence_graph(
            [
                {
                    "safeguard_id": "SG-1",
                    "evidence_population_id": "POP-MATCHED-BANK",
                    "critical_dependencies": ["promoter:A", "locus:chr6", "trigger:AP1903"],
                },
                {
                    "safeguard_id": "SG-2",
                    "evidence_population_id": "POP-MATCHED-BANK",
                    "critical_dependencies": ["promoter:B", "locus:chr20", "trigger:4-OHT"],
                },
            ],
            claim_multiplies_marginal_rates=True,
            joint_empirical_evidence_verified=True,
        )
        self.assertTrue(genuinely_disjoint["no_declared_common_node"])
        self.assertEqual(genuinely_disjoint["observed_populations"], ["POP-MATCHED-BANK"])
        self.assertTrue(genuinely_disjoint["independence_credit_permitted"])
        self.assertEqual(genuinely_disjoint["finding"], "matches_spec")


class TestCurrentGraphDenominators(unittest.TestCase):
    def test_ring1_and_ceg_counts_in_private_and_public_trees(self) -> None:
        repo = SCRIPTS_DIR.parent
        facts = r1.read_json_strict(repo / "data/extracted/documentation_facts_v0.8.0.json")
        graph = r1.read_json_strict(repo / "data/extracted/context_evidence_graph_v1.json")
        split = r1.extract_ring1_multitier_denominators(facts, graph, openislet_root=repo)
        self.assertEqual(split["ring1_tiers"]["raw_extracted_studies"], 642)
        self.assertEqual(split["edit_and_corpus_counts"]["atomic_effects"], 3220)
        counts = split["ceg_separate_denominators"]
        self.assertEqual(counts["ceg_total_records"], 1289)
        self.assertEqual(counts["ceg_json_studies_count_verified"], 1289)
        self.assertEqual(counts["ceg_empirical_primary_studies"], 1260)
        self.assertEqual(counts["ceg_non_empirical_or_duplicate_records"], 29)
        self.assertTrue(counts["ceg_registry_matches_ceg_json"])
        self.assertTrue(counts["ring1_strictly_separate_from_ceg"])
        self.assertEqual(graph["screening_funnel"]["wave1_ceg_records_extracted_total"], 1259)
        self.assertEqual(graph["screening_funnel"]["screened_records_total"], 4015)


class TestSchemaHardeningAndStage1Integration(unittest.TestCase):
    """Verifies schema guardrails, zero AST asserts, and live Stage 1 reconciliation snapshot."""

    def test_missing_ownership_and_generic_phrases_and_bool_odds_rejected(self) -> None:
        # Missing named_reviewer -> rejected
        rec = _make_base_claim()
        rec["ownership"]["named_reviewer"] = ""
        self.assertFalse(cs.validate_claim_record(rec)["valid"])

        # Generic forbidden clearance phrase -> rejected
        rec_phrase = _make_base_claim(display_prose="Construct is splice clear across all loci.")
        self.assertFalse(cs.validate_claim_record(rec_phrase)["valid"])

        # Python bool False == 0.0 coercion trap -> strictly rejected!
        rec_bool = _make_base_claim()
        rec_bool["live_odds_delta_pp"] = False  # type: ignore[assignment]
        v_bool = cs.validate_claim_record(rec_bool)
        self.assertFalse(v_bool["valid"])
        self.assertTrue(any("ODDS_ISOLATION_VIOLATION" in e for e in v_bool["errors"]))

        # Governance WARN rule cannot be inflated to contradicts_spec (BLOCK)
        rec_warn = _make_base_claim(
            evidence_type="governance_rule",
            assessment_spec={
                "rule_id": "GY-037",
                "rule_version": "0.5",
                "rule_severity": "WARN",
                "threshold_spec": {},
                "applicability_spec": {},
                "calibration_spec": {},
            },
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": "contradicts_spec",
                "freshness": "current",
                "authority": "non_authorizing_record",
            },
        )
        v_warn = cs.validate_claim_record(rec_warn)
        self.assertFalse(v_warn["valid"])
        self.assertTrue(any("WARN_RULE_SEVERITY_INFLATION" in e for e in v_warn["errors"]))

    def test_zero_ast_asserts_in_production_modules(self) -> None:
        """Ensure -O optimization can never disable any validation check."""
        for fname in ("reconcile_stage1_post_audit.py", "checks_schema_v1.py"):
            tree = ast.parse((SCRIPTS_DIR / fname).read_text(encoding="utf-8"))
            assert_nodes = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
            self.assertEqual(assert_nodes, [], f"Found disallowed AST assert in {fname}")

    def test_read_only_repo_write_guard_and_extra_edge_cases(self) -> None:
        """Verify Stage 1 reconciler refuses writes inside OpenIslet repos, incomplete
        dispositions raise ValueError, and conflated Ring-1/CEG counts reject export."""
        with self.assertRaises(ValueError):
            r1._refuse_repo_write(
                r1.DEFAULT_OPENISLET_ROOT / "data/checks/illegal.json",
                r1.DEFAULT_OPENISLET_ROOT,
                r1.DEFAULT_WEBSITE_ROOT,
            )
        with self.assertRaises(ValueError):
            r1._refuse_repo_write(
                r1.DEFAULT_WEBSITE_ROOT / "public/illegal.json",
                r1.DEFAULT_OPENISLET_ROOT,
                r1.DEFAULT_WEBSITE_ROOT,
            )

        # Incomplete LinkedDisposition MUST raise ValueError (cannot silently discharge)
        prior_hold = _make_base_claim(
            claim_id="CLM-HOLD-EDGE",
            evidence_type="governance_rule",
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": "hold",
                "freshness": "current",
                "authority": "requires_legal_counsel_gate46",
            },
        )
        with self.assertRaises(ValueError):
            cs.reconcile_claim_lifecycle(
                prior_hold,
                new_execution="completed",
                new_finding="matches_spec",
                explicit_disposition={"disposition_id": "D1", "target_finding_id": "X"},
            )

        # Conflated Ring-1 studies == CEG studies (1259 == 1259) rejects publication
        rec = _make_base_claim()
        proj = cs.build_public_projection(
            release_generation="gen-edge",
            registry_sha256="2ef08257efff6a6a9af9243cf647ee96d80984432de60bb86d1c794a0878fc79",
            records=[rec],
        )
        odds_edge = {"core": 54.1163}
        conflated_conn = _make_canonical_surface_view(proj, odds_edge, studies=1259, ceg_studies=1259)
        good_page = _make_canonical_surface_view(proj, odds_edge, studies=642, ceg_studies=1259)
        rej = cs.validate_public_export_bundle(
            projection=proj,
            odds_payload_before=odds_edge,
            odds_payload_after=odds_edge,
            page_view=good_page,
            connector_view=conflated_conn,
            last_coherent_generation="gen-prev",
        )
        self.assertFalse(rej["publication_accepted"])
        self.assertTrue(any("CONFLATED_RING1_AND_CEG_STUDIES" in r for r in rej["reasons"]))

    def _check_current_source_rows(self, audit: Dict[str, Any]) -> None:
        rows = audit["source_pin_verifications"]
        self.assertEqual(audit["source_pin_count"], 16)
        self.assertEqual([row["path"] for row in rows], sorted(_PIN_KEYS_0087))
        self.assertEqual(audit["registry_disk_sha256"], _REGISTRY_0087_SHA256)
        self.assertEqual(audit["registry_manifest_sha256"], _REGISTRY_0087_SHA256)
        for row in rows:
            self.assertTrue(row["disk_matches_registry"] and row["manifest_matches_registry"], row["path"])
            self.assertEqual(row["disk_sha256"], row["registry_expected_sha256"])
            self.assertEqual(row["manifest_sha256"], row["registry_expected_sha256"])

    @unittest.skipIf(IS_PUBLIC_BUNDLE, "Stage-1 full-repo reconciler requires private working repository files excluded from public export bundle")
    def test_stage1_snapshot_live_reconciliation_and_determinism(self) -> None:
        """Verify Stage 1 snapshot live read-only recomputation determinism and post-audit counts."""
        fresh_snap = r1.build_stage1_reconciliation_snapshot()
        fresh_snap_2 = r1.build_stage1_reconciliation_snapshot()
        fresh_bytes = r1.canonical_json_bytes(fresh_snap)
        fresh_text = fresh_bytes.decode("utf-8")
        # Zero host-specific user paths leaked into snapshot
        self.assertNotIn("/" + "Users" + "/", fresh_text)
        self.assertEqual(fresh_snap["portable_payload_sha256"], fresh_snap_2["portable_payload_sha256"])
        self.assertEqual(fresh_bytes, r1.canonical_json_bytes(fresh_snap_2))

        # Exact Stage 1 post-audit reconciled counts
        self.assertEqual(fresh_snap["live_odds_delta_pp"], 0.0)
        self.assertEqual(fresh_snap["gpu_spend_usd"], 0.0)
        self.assertFalse(fresh_snap["release_authorizing"])

        # The historical roster has exactly four stale hashes against today's
        # bytes. Never relabel the older snapshot as verified on this checkout.
        repo = r1.DEFAULT_OPENISLET_ROOT
        manifest = r1.read_json_strict(repo / "manifest.json")
        reg = r1.audit_registry_keys_and_source_pins(repo, _checked_registry_0083(), manifest)
        self.assertEqual(reg["source_pin_count"], 13)
        self.assertFalse(reg["all_source_pins_match_disk"])
        self.assertFalse(reg["all_source_pins_match_manifest"])
        for key in ("disk_matches_registry", "manifest_matches_registry"):
            self.assertEqual({p["path"] for p in reg["source_pin_verifications"] if not p[key]}, {
                "data/extracted/context_evidence_graph_v1.json",
                "data/extracted/layer3_structural_verification_atlas.json",
                "data/graveyard/idea_graveyard_v0.5.json",
                "data/protocols/stage0_master_gate_topology_v0.9.1.json",
            })

        reg = fresh_snap["registry_and_source_pins"]
        self._check_current_source_rows(reg)
        version = reg["registry_versioning"]
        self.assertEqual((version["latest_iip"], version["latest_decision"], version["draft_revision"],
                          version["last_updated"]), ("IIP-0093", "DEC-176", "v0.8.0-iip0093", "2026-12-25"))
        registry = r1.read_json_strict(repo / reg["registry_path"])
        self.assertEqual({r["path"]: r["registry_expected_sha256"] for r in reg["source_pin_verifications"]},
                         registry["source_sha256"])
        # Only versioning, the new frontier pin, the reconciled CEG v1 pin, and the GY-043 amendment pin distinguish these two registries.
        from build_blueprint_spec_registry import serialize_registry

        prior = copy.deepcopy(registry)
        del prior["source_sha256"][_FRONTIER_0087]
        prior["source_sha256"]["data/extracted/context_evidence_graph_v1.json"] = (
            "c16cf40c04e1c0d39fbe02aaca76fd98ebfda7a6f56ecfe9a7e187d596e1e4a3"
        )
        prior["source_sha256"]["data/graveyard/idea_graveyard_v0.5.json"] = (
            "a27fb47fe52a49bfbbcac0192e2ee7261e510b62bcac7c3408959e875658f0f6"
        )
        prior["versioning"].update(latest_iip="IIP-0085", latest_decision="DEC-169",
                                   draft_revision="v0.8.0-iip0085", last_updated="2026-12-14")
        self.assertEqual(hashlib.sha256(serialize_registry(prior)).hexdigest(), _REGISTRY_0085_SHA256)
        for fault in ("missing", "substituted", "extra", "corrupt", "manifest"):
            with self.subTest(fault=fault):
                bad = copy.deepcopy(registry)
                pins = bad["source_sha256"]
                key = "data/extracted/iip0085_open80_class0_six_arm_research_frontier_v0.9.1.json"
                other = "data/protocols/blueprint_spec_registry.json"
                man = manifest
                if fault in ("missing", "substituted"):
                    del pins[key]
                if fault in ("substituted", "extra"):
                    pins[other] = _REGISTRY_0087_SHA256
                if fault == "corrupt":
                    pins[key] = "0" * 64
                if fault == "manifest":
                    man = copy.deepcopy(manifest)
                    man["artifacts"][key]["sha256"] = "0" * 64
                failed = r1.audit_registry_keys_and_source_pins(repo, bad, man)
                with self.assertRaises(AssertionError):
                    self._check_current_source_rows(failed)
                if fault in ("corrupt", "manifest"):
                    self.assertFalse(failed["all_source_pins_match_manifest"])
                    self.assertEqual(failed["all_source_pins_match_disk"], fault == "manifest")
        self.assertTrue(reg["all_source_pins_match_disk"])
        self.assertTrue(reg["all_source_pins_match_manifest"])
        self.assertTrue(reg["registry_disk_matches_manifest"])
        self.assertFalse(reg["source_pins_contain_data_constructs_path"])
        self.assertTrue(all(v is False for v in reg["proposed_nonexistent_key_presence"].values()))

        dt = fresh_snap["design_tiers"]
        self.assertEqual(dt["registry_published_designs_total"], 10)
        self.assertEqual(dt["topology_total_arms_count"], 12)
        self.assertTrue(dt["all_arm_routes_match_topology"])

        topo = fresh_snap["stage0_gate_topology"]
        self.assertEqual(topo["latest_amendment_decision_id"], "DEC-166")
        self.assertEqual(topo["gate_inventory"]["total_gates"], 27)
        self.assertEqual(topo["gate_inventory"]["frozen_core_count"], 2)
        self.assertEqual(topo["gate_inventory"]["stage0_companion_count"], 25)
        self.assertEqual(topo["gate_inventory"]["legacy_only_gates"], ["GATE-33", "GATE-40"])
        self.assertEqual(topo["allowed_arm_route_pairs_count"], 30)
        self.assertEqual(topo["arm_gate_matrix_total_pairs"], 324)
        self.assertEqual(len(topo["arm_gate_matrix_324"]), 324)
        self.assertEqual(
            topo["arm_gate_exclusive_counts"],
            {
                "required_base": 92,
                "route_conditional_only": 4,
                "route_conditional_and_optional_module": 3,
                "optional_module_only": 37,
                "v090_candidate_extra_only": 1,
                "forbidden": 142,
                "unclassified_in_arm_record": 45,
            },
        )

        gy = fresh_snap["graveyard_rules"]
        self.assertEqual(gy["total_rules"], 44)
        self.assertEqual(gy["grid_rules_count"], 10)
        self.assertEqual(gy["offgrid_rules_count"], 34)
        self.assertEqual(gy["grid_severity_counts"], {"BLOCK": 4, "WARN": 6})
        self.assertEqual(gy["offgrid_severity_counts"], {"BLOCK": 24, "WARN": 10})

        fm = fresh_snap["product_to_fasta_and_sequence_map"]
        self.assertEqual(fm["tracked_fasta_count"], 14)
        self.assertTrue(fm["all_fastas_in_manifest_with_matching_sha256"])

        self.assertEqual(
            fresh_snap["prior_simulations_and_rule_c3"]["ws5a_openswitch2_structural_and_md"][
                "verification_status"
            ],
            "reported_raw_unverified",
        )
        self.assertTrue(fresh_snap["failed_benchmark_history"]["stop_rule_fired"])
        self.assertEqual(fresh_snap["failed_benchmark_history"]["track1_status"], "FAILED")
        self.assertEqual(fresh_snap["failed_benchmark_history"]["track2_status"], "FAILED")
        self.assertTrue(fresh_snap["failed_benchmark_history"]["track1_observed"]["computed_from_structured_json"])
        self.assertTrue(fresh_snap["failed_benchmark_history"]["track2_observed"]["computed_from_structured_json"])
        self.assertTrue(
            fresh_snap["failed_benchmark_history"]["generation_cap_truncation"]["computed_from_structured_json"]
        )
        self.assertGreaterEqual(fresh_snap["post_audit_delta_since_4bc7637"]["delta_count"], 24)
        self.assertTrue(
            fresh_snap["export_and_cross_surface_contract"]["website_cross_surface_audit"][
                "connector_overview_bundle_counts_schema"
            ]["dual_key_parity_exact"]
        )

        self.assertEqual(
            fresh_snap["export_and_cross_surface_contract"]["website_cross_surface_audit"][
                "connector_overview_bundle_counts_schema"
            ],
            {"studies": 642, "cegStudies": 1289, "ceg_studies": 1289, "dual_key_parity_exact": True},
        )

        # Zero .pyc or __pycache__ anywhere in staging dir
        bytecode_hits = list(SCRIPTS_DIR.rglob("*.pyc")) + list(SCRIPTS_DIR.rglob("__pycache__"))
        self.assertEqual(bytecode_hits, [], f"Found forbidden bytecode artifacts: {bytecode_hits}")


class TestAdversarialHardeningRegressions(unittest.TestCase):
    """Deep regression coverage for every subtle bypass, schema mismatch, and edge case."""

    def test_draft_2020_12_meta_schema_and_emitted_record_compliance(self) -> None:
        """Validate CLAIM_RECORD_JSON_SCHEMA_V1 and all emitted lifecycle records via Draft202012Validator."""
        import jsonschema  # Verified installed in environment; production modules stay 100% pure stdlib.

        jsonschema.Draft202012Validator.check_schema(cs.CLAIM_RECORD_JSON_SCHEMA_V1)
        validator = jsonschema.Draft202012Validator(cs.CLAIM_RECORD_JSON_SCHEMA_V1)

        base = _make_base_claim()
        self.assertEqual(list(validator.iter_errors(base)), [])

        # Reassessed record (adds superseded_assessment) MUST satisfy JSON Schema AND validate_claim_record
        new_spec = copy.deepcopy(base["assessment_spec"])
        new_spec["threshold_spec"] = {"max_itr_bp": 2500}
        reassessed = cs.reassess_existing_run_on_threshold_change(base, new_spec, "contradicts_spec")["record"]
        self.assertEqual([e.message for e in validator.iter_errors(reassessed)], [])
        self.assertTrue(cs.validate_claim_record(reassessed)["valid"])

        # Errored lifecycle record (adds latest_run_error & run_error_history) MUST satisfy schema & validator
        errored = cs.reconcile_claim_lifecycle(reassessed, new_execution="error", new_error_reason="IO_TIMEOUT")
        self.assertEqual([e.message for e in validator.iter_errors(errored)], [])
        self.assertTrue(cs.validate_claim_record(errored)["valid"])

        # Unknown top-level field rejected by validate_claim_record (enforces additionalProperties: False)
        extra_field_rec = copy.deepcopy(base)
        extra_field_rec["rogue_badge"] = "GREEN_PASS"
        v_extra = cs.validate_claim_record(extra_field_rec)
        self.assertFalse(v_extra["valid"])
        self.assertTrue(any("DISALLOWED_ADDITIONAL_PROPERTIES" in e for e in v_extra["errors"]))

    def test_run_key_configuration_dependency_and_canonical_json_hygiene(self) -> None:
        """Mutating inputs.configuration changes run_key; NaN/Inf rejected; -0.0 == 0.0; bool multiplicity rejected."""
        base = _make_base_claim()
        inp_a = copy.deepcopy(base["inputs"])
        inp_a["configuration"] = {"solver": "fvm", "dt_s": 0.01}
        inp_b = copy.deepcopy(base["inputs"])
        inp_b["configuration"] = {"solver": "fvm", "dt_s": 10.0}
        self.assertNotEqual(
            cs.compute_run_key(base["subject"], inp_a),
            cs.compute_run_key(base["subject"], inp_b),
        )

        # -0.0 and 0.0 canonicalize identically
        inp_z0 = copy.deepcopy(base["inputs"])
        inp_z0["consumed_fields"]["offset"] = 0.0
        inp_zm = copy.deepcopy(base["inputs"])
        inp_zm["consumed_fields"]["offset"] = -0.0
        self.assertEqual(
            cs.compute_run_key(base["subject"], inp_z0),
            cs.compute_run_key(base["subject"], inp_zm),
        )

        # Non-finite floats strictly rejected
        for bad_num in (float("nan"), float("inf"), float("-inf")):
            inp_bad = copy.deepcopy(base["inputs"])
            inp_bad["consumed_fields"]["bad"] = bad_num
            with self.assertRaises(ValueError):
                cs.compute_run_key(base["subject"], inp_bad)

        # Bool multiplicity and bare string ordered_relationships strictly rejected
        inp_bool_mult = copy.deepcopy(base["inputs"])
        inp_bool_mult["multiplicity"] = True
        with self.assertRaises(ValueError):
            cs.compute_run_key(base["subject"], inp_bool_mult)

        inp_str_rel = copy.deepcopy(base["inputs"])
        inp_str_rel["ordered_relationships"] = "5_ITR"
        with self.assertRaises(ValueError):
            cs.compute_run_key(base["subject"], inp_str_rel)

    def test_rule_c3_recursive_dag_and_license_normalization_and_fail_closed_rights(self) -> None:
        """Rule C3 catches space-formatted CC BY-NC 4.0, nested upstream DAG nodes, cycles, and fail-closed rights."""
        # Space-formatted 'CC BY-NC 4.0' (exact string in .licenses/alphafold_kinome_LICENSE.txt) MUST be denied!
        prov_spaces = {
            "rights_status": "permitted_public",
            "independent_public_reproducibility_verified": True,
            "nodes": [
                {
                    "node_id": "kinome_ref",
                    "license_class": "CC BY-NC 4.0",
                    "public_redistribution_permitted": True,
                }
            ],
        }
        res_spaces = cs.evaluate_publication_permission(prov_spaces)
        self.assertFalse(res_spaces["permitted"])
        self.assertEqual(res_spaces["status"], "DENIED_RULE_C3_RESTRICTED_PROVENANCE")

        # Unknown/unreviewed custom license fails closed
        prov_unknown_lic = {
            "rights_status": "permitted_public",
            "independent_public_reproducibility_verified": True,
            "nodes": [
                {
                    "node_id": "custom_src",
                    "license_class": "Custom-Academic-Only-1.0",
                    "public_redistribution_permitted": True,
                }
            ],
        }
        self.assertFalse(cs.evaluate_publication_permission(prov_unknown_lic)["permitted"])

        # Deeply nested restricted node inside upstream_nodes -> MUST be denied recursively!
        prov_nested = {
            "rights_status": "permitted_public",
            "independent_public_reproducibility_verified": True,
            "nodes": [
                {
                    "node_id": "public_wrapper",
                    "license_class": "CC-BY-4.0",
                    "public_redistribution_permitted": True,
                    "upstream_nodes": [
                        {
                            "node_id": "hidden_intermediate",
                            "license_class": "MIT",
                            "public_redistribution_permitted": True,
                            "derived_from": [
                                {
                                    "node_id": "deep_quarantined_selector",
                                    "license_class": "CC-BY-4.0",
                                    "public_redistribution_permitted": True,
                                    "selection_relied_on_restricted_model": True,
                                }
                            ],
                        }
                    ],
                }
            ],
        }
        res_nested = cs.evaluate_publication_permission(prov_nested)
        self.assertFalse(res_nested["permitted"])
        self.assertIn("deep_quarantined_selector", res_nested["restricted_node_ids"])

        # Fail-closed when rights_status != 'permitted_public' or independent_public_reproducibility_verified omitted
        prov_failopen = {
            "rights_status": "restricted",
            "nodes": [{"node_id": "n1", "license_class": "CC-BY-4.0", "public_redistribution_permitted": True}],
        }
        self.assertFalse(cs.evaluate_publication_permission(prov_failopen)["permitted"])

        # Fail-closed when private_sha256 key is embedded on a node
        prov_priv_hash = _make_public_provenance("n_priv")
        prov_priv_hash["nodes"][0]["private_sha256"] = "a" * 64
        self.assertFalse(cs.evaluate_publication_permission(prov_priv_hash)["permitted"])

        # Text lint catches restricted keyword hidden inside context/evidence_payload too
        rec_hidden_kw = _make_base_claim(evidence_payload={"notes": "Filtered via ws3_alphagenome2_safe_harbors"})
        self.assertFalse(rec_hidden_kw["publication_permission"]["permitted"])
        rec_hidden_ctx = _make_base_claim()
        rec_hidden_ctx["context"]["assay_or_protocol"] = "Derived from AlphaFold Kinome table"
        self.assertFalse(cs.validate_claim_record(rec_hidden_ctx)["valid"])

    def test_multi_concern_lifecycle_disposition_validation_and_freshness_preservation(self) -> None:
        """Test simultaneous concerns, new hold after prior discharge, bogus target_finding_id, and stale-on-error."""
        hold1 = _make_base_claim(
            claim_id="CLM-MULTI-001",
            evidence_type="governance_rule",
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": "hold",
                "freshness": "current",
                "authority": "requires_legal_counsel_gate46",
            },
        )
        fid1 = f"{hold1['claim_id']}:{hold1['assessment_key'][:12]}"

        # Bogus target_finding_id MUST raise ValueError (never silently appended!)
        with self.assertRaises(ValueError):
            cs.reconcile_claim_lifecycle(
                hold1,
                new_execution="completed",
                new_finding="matches_spec",
                explicit_disposition={
                    "disposition_id": "DISP-BAD",
                    "target_finding_id": "NONEXISTENT-ID",
                    "reviewer": "Reviewer",
                    "decision_id": "DEC-200",
                    "rationale": "Wrong ID",
                    "supporting_evidence_ref": "ref.json",
                    "disposition_action": "resolved_with_evidence",
                },
            )

        # Discharge hold1 cleanly
        discharged = cs.reconcile_claim_lifecycle(
            hold1,
            new_execution="completed",
            new_finding="matches_spec",
            explicit_disposition={
                "disposition_id": "DISP-001",
                "target_finding_id": fid1,
                "reviewer": "Counsel",
                "decision_id": "DEC-201",
                "rationale": "Licence executed",
                "supporting_evidence_ref": "docket.json",
                "disposition_action": "resolved_with_evidence",
            },
        )
        self.assertEqual(discharged["state"]["finding"], "matches_spec")
        self.assertIsNone(discharged["latest_run_error"])

        # Re-discharging already-discharged finding MUST raise ValueError
        with self.assertRaises(ValueError):
            cs.reconcile_claim_lifecycle(
                discharged,
                new_execution="completed",
                new_finding="matches_spec",
                explicit_disposition={
                    "disposition_id": "DISP-DUP",
                    "target_finding_id": fid1,
                    "reviewer": "Counsel",
                    "decision_id": "DEC-202",
                    "rationale": "Duplicate",
                    "supporting_evidence_ref": "docket.json",
                    "disposition_action": "resolved_with_evidence",
                },
            )

        # A SECOND hold raised later on a new input MUST be tracked even though open_adverse_findings already has discharged fid1!
        inp2 = copy.deepcopy(discharged["inputs"])
        inp2["consumed_fields"]["itr_bp"] = 3000
        hold2 = cs.reconcile_claim_lifecycle(
            discharged,
            new_inputs=inp2,
            new_execution="completed",
            new_finding="hold",
        )
        open_now = [c for c in hold2["open_adverse_findings"] if c["status"] == "OPEN"]
        self.assertEqual(len(open_now), 1)
        fid2 = open_now[0]["finding_id"]

        # Add a simultaneous second open concern (adverse_concern) via threshold tightening
        spec2 = copy.deepcopy(hold2["assessment_spec"])
        spec2["threshold_spec"] = {"max_itr_bp": 2950}
        both_open = cs.reconcile_claim_lifecycle(
            hold2,
            new_assessment_spec=spec2,
            new_execution="completed",
            new_finding="adverse_concern",
        )
        self.assertEqual(len([c for c in both_open["open_adverse_findings"] if c["status"] == "OPEN"]), 2)
        self.assertTrue(
            next(c for c in both_open["open_adverse_findings"] if c["finding_id"] == fid2)[
                "stale_since_threshold_change"
            ]
        )

        # Input change + error followed by SECOND same-input error MUST preserve stale_input_changed (never reset to current!)
        inp3 = copy.deepcopy(both_open["inputs"])
        inp3["consumed_fields"]["itr_bp"] = 3050
        err1 = cs.reconcile_claim_lifecycle(both_open, new_inputs=inp3, new_execution="error", new_error_reason="ERR_1")
        self.assertEqual(err1["state"]["freshness"], "stale_input_changed")
        err2 = cs.reconcile_claim_lifecycle(err1, new_execution="error", new_error_reason="ERR_2")
        self.assertEqual(err2["state"]["freshness"], "stale_input_changed")
        self.assertEqual(len(err2["run_error_history"]), 2)

        # Relaxing threshold via reassess_existing_run_on_threshold_change CANNOT silently clear an open hold!
        spec_relaxed = copy.deepcopy(hold2["assessment_spec"])
        spec_relaxed["threshold_spec"] = {"max_itr_bp": 9999}
        reassess_hold = cs.reassess_existing_run_on_threshold_change(hold2, spec_relaxed, "matches_spec")
        self.assertTrue(reassess_hold["open_hold_retained_pending_disposition"])
        self.assertEqual(reassess_hold["record"]["state"]["finding"], "hold")
        self.assertTrue(cs.validate_claim_record(reassess_hold["record"])["valid"])

    def test_typed_optional_subject_binding_and_bidirectional_scope_and_variant_refusal(self) -> None:
        """Typed optionals work without TypeError; mismatched variants/loci/reverse route->locus refused."""
        ev_typed = {
            "subject_type": "product_revision",
            "subject_id": "Open-S:ISLET1_OPEN_DOPEN_V1",
            "product_id": cs.make_typed_optional("ISLET1_OPEN_DOPEN_V1"),
            "track2_v2_arm_id": cs.make_typed_optional(None, "absent"),
        }
        tgt_typed = {
            "subject_type": "product_revision",
            "subject_id": "Open-S:D-Open-v2",
            "product_id": cs.make_typed_optional("D-Open-v2"),
            "track2_v2_arm_id": cs.make_typed_optional("D-Open-v2"),
            "archival_non_interchangeable_ids": ["ISLET1_OPEN_DOPEN_V1"],
        }
        res_arch = cs.validate_subject_binding(ev_typed, tgt_typed)
        self.assertFalse(res_arch["valid_binding"])
        self.assertTrue(any("REFUSED_ARCHIVAL_TO_V2_INHERITANCE" in r for r in res_arch["reasons"]))

        # Two null track2_v2_arm_id typed optionals on different subjects MUST have different hashes
        open_m_typed = {
            "subject_type": "product_revision",
            "subject_id": "Open-M:ISLET1_OPEN_OHAPLO_V1",
            "product_id": cs.make_typed_optional("ISLET1_OPEN_OHAPLO_V1"),
            "track2_v2_arm_id": cs.make_typed_optional(None, "absent"),
        }
        self.assertNotEqual(
            cs.canonical_sha256(cs.canonicalize_subject_for_hash(ev_typed)),
            cs.canonical_sha256(cs.canonicalize_subject_for_hash(open_m_typed)),
        )

        # Mismatched variant_id and reverse route->locus binding MUST be refused
        b_var = cs.validate_subject_binding(
            {"subject_type": "product_revision", "subject_id": "X", "product_id": "P1", "variant_id": "V1"},
            {"subject_type": "product_revision", "subject_id": "X", "product_id": "P1", "variant_id": "V2"},
        )
        self.assertFalse(b_var["valid_binding"])
        self.assertTrue(any("REFUSED_VARIANT_ID_MISMATCH" in r for r in b_var["reasons"]))

        b_rev_scope = cs.validate_subject_binding(
            {"subject_type": "arm_route", "subject_id": "Open-S:R4", "product_id": "D-Open-v2", "route_id": "R4-Open"},
            {"subject_type": "locus", "subject_id": "OSH-1", "product_id": "D-Open-v2", "locus_id": "OSH-1"},
        )
        self.assertFalse(b_rev_scope["valid_binding"])
        self.assertTrue(any("REFUSED_ROUTE_TO_LOCUS_INHERITANCE" in r for r in b_rev_scope["reasons"]))

    def test_kinetic_trace_flatline_rebound_preorigin_and_rising_mode(self) -> None:
        """Verify flatline zero detection, rebound rejection, pre-origin slicing, and rising mode."""
        # All-zero trace without explicit flag -> NON_RESPONSE_OBSERVED
        r_zero = cs.evaluate_kinetic_trace_claim(times_min=[0.0, 5.0, 10.0, 15.0], values=[0.0, 0.0, 0.0, 0.0])
        self.assertEqual(r_zero["finding"], "no_measurable_outcome")
        self.assertEqual(r_zero["reason_code"], "NON_RESPONSE_OBSERVED")

        # Rebound trace dips briefly below 0.1 at t=2 then rebounds to 0.8 -> MUST NOT claim sustained t90=1.89!
        r_reb = cs.evaluate_kinetic_trace_claim(
            times_min=[0.0, 2.0, 4.0, 10.0, 15.0],
            values=[1.0, 0.05, 0.8, 0.8, 0.8],
        )
        self.assertEqual(r_reb["finding"], "outside_bound")
        self.assertEqual(r_reb["reason_code"], "NON_MONOTONIC_REBOUND_EXCEEDS_TARGET")
        self.assertIsNone(r_reb["t90_min"])
        self.assertFalse(r_reb["sustained_t90_reached"])

        # Pre-origin [-12, 0, 3] has only 3 min post-origin -> MUST be censored (< 15 min window), NOT pass!
        r_pre_short = cs.evaluate_kinetic_trace_claim(times_min=[-12.0, 0.0, 3.0], values=[1.0, 1.0, 0.05])
        self.assertEqual(r_pre_short["execution"], "censored")
        self.assertEqual(r_pre_short["reason_code"], "OBSERVATION_WINDOW_BELOW_MINIMUM")
        self.assertEqual(r_pre_short["pre_origin_baseline_samples"], 1)

        # Rising mode cleanly separated from falling mode
        r_rise = cs.evaluate_kinetic_trace_claim(
            times_min=[0.0, 3.0, 8.0, 15.0],
            values=[0.0, 0.5, 0.9, 1.0],
            mode="rising",
        )
        self.assertEqual(r_rise["finding"], "inside_bound")
        self.assertEqual(r_rise["t50_rise_min"], 3.0)
        self.assertEqual(r_rise["t90_rise_min"], 8.0)

    def test_retrospective_adjudicator_fail_closed_and_multi_disqualifier(self) -> None:
        """Empty dict fails closed; multiple disqualifiers preserved in all_classifications."""
        empty_res = cs.adjudicate_retrospective_evidence_record({})
        self.assertFalse(empty_res["independent_win_permitted"])
        self.assertIn("INVALID_MISSING_CASE_ID", empty_res["all_classifications"])
        self.assertIn("UNKNOWN_PRE_OUTCOME_PROVENANCE_UNSCORED", empty_res["all_classifications"])

        multi_res = cs.adjudicate_retrospective_evidence_record(
            {
                "case_id": "MULTI-BAD-001",
                "known_before_outcome": False,
                "used_in_rule_or_model_development": True,
                "missingness_reason": "not_reported",
                "cross_product_or_cross_regimen_pooling": True,
            }
        )
        self.assertFalse(multi_res["independent_win_permitted"])
        self.assertGreaterEqual(len(multi_res["all_classifications"]), 8)
        self.assertIn("EXCLUDED_POST_OUTCOME_INPUT", multi_res["all_classifications"])
        self.assertIn("IN_SAMPLE_REGRESSION_ONLY", multi_res["all_classifications"])
        self.assertIn("REFUSED_CROSS_REGIMEN_POOLING", multi_res["all_classifications"])
        self.assertIn("INELIGIBLE_PARTIAL_OR_MISSING_RECORD", multi_res["all_classifications"])
        self.assertIn("MISSING_COHORT_IDENTITY_UNSCORED", multi_res["all_classifications"])
        self.assertIn("UNVERIFIED_COHORT_OVERLAP_UNSCORED", multi_res["all_classifications"])
        self.assertIn("UNVERIFIED_BLIND_ADJUDICATION_UNSCORED", multi_res["all_classifications"])
        self.assertIn("UNVERIFIED_OR_NON_PRIMARY_ENDPOINT_UNSCORED", multi_res["all_classifications"])

    def test_four_p0_checks_hardened_edge_cases(self) -> None:
        """Regression tests for P0-1 missing dims, P0-2 complete disjoint+incomplete, P0-3 allowlist/dups, P0-4 cycles/OR."""
        # P0-1: Missing required identity dimensions or omitted component_hash_valid -> unresolved!
        p0_1_missing = cs.check_p0_whole_product_consistency(
            "MISSING-ID-DIMS",
            [{"declared_components": ["A"]}, {"declared_components": ["B"]}],
        )
        self.assertFalse(p0_1_missing["coherent"])
        self.assertEqual(p0_1_missing["finding"], "unresolved")

        # P0-2: Disjoint COMPLETE sets reject as contradicts_spec EVEN WHEN an incomplete obligation also exists!
        p0_2_mixed = cs.check_p0_cross_obligation_feasibility(
            [
                {"obligation_id": "A", "authoritative_complete": True, "supported_options": ["R2-Open"]},
                {"obligation_id": "B", "authoritative_complete": True, "supported_options": ["R4-Open"]},
                {"obligation_id": "C", "authoritative_complete": False, "supported_options": []},
            ]
        )
        self.assertEqual(p0_2_mixed["finding"], "contradicts_spec")
        self.assertEqual(p0_2_mixed["reason_code"], "DISJOINT_MANDATORY_OBLIGATIONS")
        self.assertEqual(p0_2_mixed["incomplete_obligations"], ["C"])

        # P0-2: 3-way pairwise-overlapping disjoint sets
        p0_2_3way = cs.check_p0_cross_obligation_feasibility(
            [
                {"obligation_id": "O1", "authoritative_complete": True, "supported_options": ["X", "Y"]},
                {"obligation_id": "O2", "authoritative_complete": True, "supported_options": ["Y", "Z"]},
                {"obligation_id": "O3", "authoritative_complete": True, "supported_options": ["X", "Z"]},
            ]
        )
        self.assertEqual(p0_2_3way["finding"], "contradicts_spec")
        self.assertTrue(p0_2_3way["n_way_disjoint_without_pairwise_conflict"])

        # P0-2: bare string supported_options raises ValueError
        with self.assertRaises(ValueError):
            cs.check_p0_cross_obligation_feasibility(
                [{"obligation_id": "BAD", "authoritative_complete": True, "supported_options": "R4-Open"}]
            )

        # P0-3: Synonym 'whole_genome_clean' rejected by allowlist, AND duplicate loci_assessed rejected!
        p0_3_syn = cs.check_p0_genome_integrity_scope_honesty(
            {"claimed_scope": "whole_genome_clean", "evidence_basis": ["reference_genome_search"]}
        )
        self.assertTrue(p0_3_syn["claim_rejected"])

        p0_3_dups = cs.check_p0_genome_integrity_scope_honesty(
            {
                "claimed_scope": "diploid_integrity_verified",
                "evidence_basis": [
                    "observed_phased_diploid_wgs",
                    "observed_karyotype_or_ogm_structural_qc",
                    "observed_copy_number_and_junction_qc",
                ],
                "same_product_revision_observed": True,
                "complete_locus_mapping": True,
                "loci_assessed": ["OSH-1", "OSH-1", "OSH-1", "OSH-1"],
                "loci_edited_total": 4,
            }
        )
        self.assertTrue(p0_3_dups["claim_rejected"])
        self.assertIn("SINGLE_LOCUS_OR_PARTIAL_MAPPING_ONLY", p0_3_dups["rejection_reasons"])

        # P0-4: Missing population with claim_multiplies_marginal_rates=True -> refused!
        p0_4_nopop = cs.check_p0_safeguard_independence_graph(
            [
                {"safeguard_id": "SG1", "critical_dependencies": ["d1"]},
                {"safeguard_id": "SG2", "critical_dependencies": ["d2"]},
            ],
            claim_multiplies_marginal_rates=True,
        )
        self.assertFalse(p0_4_nopop["independence_credit_permitted"])
        self.assertEqual(p0_4_nopop["finding"], "unresolved")

        # P0-4: Cyclic dependency graph detected & refused!
        p0_4_cycle = cs.check_p0_safeguard_independence_graph(
            [
                {"safeguard_id": "SG1", "evidence_population_id": "P", "critical_dependencies": ["A"]},
                {"safeguard_id": "SG2", "evidence_population_id": "P", "critical_dependencies": ["C"]},
            ],
            dependency_edges=[("A", "B"), ("B", "A")],
        )
        self.assertFalse(p0_4_cycle["independence_credit_permitted"])
        self.assertIn("CYCLIC_DEPENDENCY_GRAPH_DETECTED", p0_4_cycle["reasons"])
        self.assertGreaterEqual(len(p0_4_cycle["dependency_graph_cycles_detected"]), 1)

        # P0-4: Disjunctive OR-redundant support_paths preserves no_declared_common_node, and grants
        # independence credit ONLY when joint_empirical_evidence_verified=True + matched observed_populations
        p0_4_or_graph_only = cs.check_p0_safeguard_independence_graph(
            [
                {
                    "safeguard_id": "SG1",
                    "evidence_population_id": "P",
                    "support_paths": [["shared_node", "path1_a"], ["independent_backup_1"]],
                },
                {
                    "safeguard_id": "SG2",
                    "evidence_population_id": "P",
                    "critical_dependencies": ["shared_node"],
                },
            ]
        )
        self.assertTrue(p0_4_or_graph_only["no_declared_common_node"])
        self.assertFalse(p0_4_or_graph_only["independence_credit_permitted"])

        p0_4_or = cs.check_p0_safeguard_independence_graph(
            [
                {
                    "safeguard_id": "SG1",
                    "evidence_population_id": "P",
                    "support_paths": [["shared_node", "path1_a"], ["independent_backup_1"]],
                },
                {
                    "safeguard_id": "SG2",
                    "evidence_population_id": "P",
                    "critical_dependencies": ["shared_node"],
                },
            ],
            joint_empirical_evidence_verified=True,
        )
        self.assertTrue(p0_4_or["no_declared_common_node"])
        self.assertEqual(p0_4_or["observed_populations"], ["P"])
        self.assertTrue(p0_4_or["independence_credit_permitted"])

    def test_projection_fail_closed_validation_and_export_bundle_hardening(self) -> None:
        """Corrupted public record rejected by build_public_projection; tampered projection & camelCase conflation caught."""
        # Bare string claimed_inference_tags rejected
        rec_str_tag = _make_base_claim()
        rec_str_tag["claimed_inference_tags"] = "biological_clearance"  # type: ignore[assignment]
        self.assertFalse(cs.validate_claim_record(rec_str_tag)["valid"])

        # Corrupted public record with +12.5pp odds raises ValueError in build_public_projection!
        bad_rec = _make_base_claim()
        bad_rec["live_odds_delta_pp"] = 12.5
        with self.assertRaises(ValueError):
            cs.build_public_projection(
                release_generation="gen-bad",
                registry_sha256="a" * 64,
                records=[bad_rec],
            )

        # Validate camelCase counts.cegStudies == counts.studies conflation and tampered projection_sha256
        good_rec = _make_base_claim()
        proj = cs.build_public_projection(
            release_generation="gen-ok",
            registry_sha256="2ef08257efff6a6a9af9243cf647ee96d80984432de60bb86d1c794a0878fc79",
            records=[good_rec],
        )
        odds_ok = {"core": 54.1163}
        good_view = _make_canonical_surface_view(proj, odds_ok, studies=642, ceg_studies=1259)
        camel_conflated = copy.deepcopy(good_view)
        camel_conflated["studies"] = 1259
        camel_conflated["counts"]["studies"] = 1259
        camel_conflated["counts"]["cegStudies"] = 1259
        rej_camel = cs.validate_public_export_bundle(
            projection=proj,
            odds_payload_before=odds_ok,
            odds_payload_after=odds_ok,
            page_view=good_view,
            connector_view=camel_conflated,
            last_coherent_generation="gen-prev",
        )
        self.assertFalse(rej_camel["publication_accepted"])
        self.assertIn("CONFLATED_RING1_AND_CEG_STUDIES_COUNT_IN_CONNECTOR_VIEW", rej_camel["reasons"])

        tampered_proj = copy.deepcopy(proj)
        tampered_proj["required_applicable_denominator"] = 999
        rej_tamper = cs.validate_public_export_bundle(
            projection=tampered_proj,
            odds_payload_before=odds_ok,
            odds_payload_after=odds_ok,
            page_view=good_view,
            connector_view=good_view,
            last_coherent_generation="gen-prev",
        )
        self.assertFalse(rej_tamper["publication_accepted"])
        self.assertIn("PROJECTION_SHA256_INTEGRITY_MISMATCH", rej_tamper["reasons"])

        # Stage 1 reconciler refuses writes inside user-home .openislet (land.lock guard)
        with self.assertRaises(ValueError):
            r1._refuse_repo_write(
                Path.home() / ".openislet/land.lock",
                r1.DEFAULT_OPENISLET_ROOT,
                r1.DEFAULT_WEBSITE_ROOT,
            )


@unittest.skipIf(IS_PUBLIC_BUNDLE, "Stage-1 full-repo reconciler requires private working repository files excluded from public export bundle")
class TestStage1PostAuditCompletenessAndHygiene(unittest.TestCase):
    """Verifies all post-audit DEC-167 Stage 1 additions, contradiction detectors, Stage-6 exposure & AST hygiene."""

    snap: Dict[str, Any]
    snap_text: str

    @classmethod
    def setUpClass(cls) -> None:
        cls.snap = r1.build_stage1_reconciliation_snapshot()
        cls.snap_text = r1.canonical_json_bytes(cls.snap).decode("utf-8")

    def test_prerequisite_id_ledger_dec167_and_untracked_manifest_pins(self) -> None:
        """Verify DEC-167+, dynamic highest/next-free IDs, dual GATE-52 check, and manifest integrity."""
        self.assertIn("DEC-167", self.snap_text)
        self.assertNotIn("/" + "Users" + "/", self.snap_text)

        git_pin = self.snap["git_revision_pin"]
        dec_latest_num = int(str(git_pin["decision_log_latest_decision"]).split("-")[1])
        self.assertGreaterEqual(dec_latest_num, 168)

        ledger = self.snap["prerequisite_id_ledger"]
        iip_highest_num = int(str(ledger["highest_iip"]).split("-")[1])
        iip_next_num = int(str(ledger["next_free_iip"]).split("-")[1])
        self.assertGreaterEqual(iip_highest_num, 84)
        self.assertEqual(iip_next_num, iip_highest_num + 1)

        dec_highest_num = int(str(ledger["highest_dec"]).split("-")[1])
        dec_next_num = int(str(ledger["next_free_dec"]).split("-")[1])
        self.assertGreaterEqual(dec_highest_num, 168)
        self.assertEqual(dec_next_num, dec_highest_num + 1)
        self.assertEqual(ledger["decision_log_latest_decision"], f"DEC-{dec_latest_num:03d}")
        dec167 = ledger["dec_167_summary"]
        self.assertTrue(dec167["present_in_decision_log"])
        self.assertEqual(dec167["date"], "2026-12-12")
        self.assertGreaterEqual(dec167["files_mentioning_dec167_count"], 20)

        gy_highest_num = int(str(ledger["highest_gy"]).split("-")[1])
        gy_next_num = int(str(ledger["next_free_gy"]).split("-")[1])
        self.assertGreaterEqual(gy_highest_num, 44)
        self.assertEqual(gy_next_num, gy_highest_num + 1)
        self.assertGreaterEqual(ledger["graveyard_distinct_gy_ids_count"], 44)

        og_highest_num = int(str(ledger["highest_offgrid_guard"]).split("_")[-1])
        og_next_num = int(str(ledger["next_free_offgrid_guard"]).split("_")[-1])
        self.assertGreaterEqual(og_highest_num, 33)
        self.assertEqual(og_next_num, og_highest_num + 1)

        gate_highest_num = int(str(ledger["highest_gate"]).split("-")[1])
        gate_next_num = int(str(ledger["next_free_gate"]).split("-")[1])
        self.assertGreaterEqual(gate_highest_num, 52)
        self.assertEqual(gate_next_num, gate_highest_num + 1)
        self.assertTrue(ledger["docs_and_topology_highest_gate_match"])
        self.assertIn("GATE-0V", ledger["docs_non_numeric_gate_ids"])
        self.assertIn("GENOMIC-QC-GY006", ledger["topology_non_numeric_gate_ids"])

        mi = ledger["manifest_integrity_and_untracked_pins"]
        self.assertGreaterEqual(mi["manifest_total_pinned_artifacts"], 1830)
        self.assertEqual(mi["manifest_integrity_errors_count"], 0)
        self.assertTrue(mi["manifest_integrity_ok"])
        self.assertTrue(mi["all_untracked_files_pinned_in_manifest"])

    def test_ring1_multitier_denominators_separate_from_ceg(self) -> None:
        """Verify all Ring-1 tiers (642->628->627->618->600), 244/245 edits, and strict separation from CEG 1,289."""
        r1d = self.snap["ring1_multitier_denominators"]
        self.assertEqual(
            r1d["ring1_tiers"],
            {
                "raw_extracted_studies": 642,
                "non_superseded_studies": 628,
                "active_deduplicated_studies": 627,
                "active_empirical_studies": 618,
                "strict_peer_reviewed_empirical_studies": 600,
                "excluding_flagged_non_empirical_active_studies": 616,
                "excluding_flagged_non_empirical_strict_peer_reviewed_studies": 598,
            },
        )
        ne = r1d["non_empirical_scope_limit_reconciliation"]
        self.assertEqual(ne["flagged_pmids"], ["39266581", "39919147"])
        self.assertEqual(ne["source_reported_active_empirical_label"], 618)
        self.assertEqual(ne["source_reported_strict_peer_reviewed_empirical_label"], 600)
        self.assertEqual(ne["excluding_flagged_non_empirical_active_count"], 616)
        self.assertEqual(ne["excluding_flagged_non_empirical_strict_peer_reviewed_count"], 598)
        self.assertTrue(ne["conditional_on_other_exclusions"])
        self.assertFalse(ne["proves_all_remaining_papers_empirical"])
        self.assertTrue(r1d["exclusions_waterfall"]["arithmetic_waterfall_exact"])
        self.assertEqual(r1d["edit_and_corpus_counts"]["raw_edit_entries"], 244)
        self.assertEqual(r1d["edit_and_corpus_counts"]["expanded_gene_occurrences"], 245)
        self.assertTrue(r1d["edit_and_corpus_counts"]["corpus_vs_layer1_audit_ledger_parity"])

        ceg = r1d["ceg_separate_denominators"]
        self.assertEqual(ceg["ceg_total_records"], 1289)
        self.assertEqual(ceg["ceg_json_studies_count_verified"], 1289)
        self.assertTrue(ceg["ceg_registry_matches_ceg_json"])
        self.assertTrue(ceg["ring1_strictly_separate_from_ceg"])

    def test_complete_open_holds_register(self) -> None:
        """Verify GATE-49, GATE-50, GATE-51, IIP-0073/74/76 patent holds, POLY-06, and 36/44 product def holds."""
        holds_by_id = {h["hold_id"]: h for h in self.snap["open_holds"]}

        # GATE-49
        self.assertTrue(holds_by_id["US_HELD_US10975393B2_US11827900B2"]["confirmed_present_in_doc"])
        self.assertTrue(holds_by_id["HOLD-GATE49-PCV-HARD-BANNED"]["confirmed_present_in_doc"])
        g49_03 = holds_by_id["HOLD-GATE49-G49-03-TIER2-PASS-STRICTLY-HELD"]
        self.assertTrue(g49_03["confirmed_present_in_doc"])
        self.assertTrue(all(g49_03["verified_hold_tokens"].values()))
        self.assertTrue(holds_by_id["HOLD-GATE49-G49-04-REARRANGEMENTS-OUTSIDE-G49-03"]["confirmed_present_in_doc"])

        # GATE-50
        g50_atg = holds_by_id["HOLD-GATE50-E4-E6-PLUS5PP-AND-THYMOGLOBULINE-FIREWALL"]
        self.assertTrue(g50_atg["confirmed_present_in_doc"])
        self.assertTrue(g50_atg["confirmed_regimen_id_in_verifier"])
        g50_gy41 = holds_by_id["HOLD-GATE50-GY041-BLOCKED-STRINGS"]
        self.assertEqual(g50_gy41["gy041_blocked_identifier_strings_raw_count"], 91)
        self.assertEqual(g50_gy41["gy041_blocked_identifier_strings_normalized_count"], 85)
        self.assertTrue(g50_gy41["confirmed_present_in_iip0076"])

        # GATE-51
        g51 = holds_by_id["HOLD-GATE51-NON-AUTHORIZING-DEFAULT-AND-NONWAIVABLE-PHAGOCYTOSIS"]
        self.assertTrue(g51["confirmed_present_in_doc"])
        self.assertTrue(g51["verifier_ast_audit"]["non_authorizing_default_verified"])
        self.assertTrue(g51["verifier_ast_audit"]["phagocytosis_nonwaivable_hold_present"])
        self.assertTrue(g51["verifier_ast_audit"]["c3b_phagocytosis_nonwaivable_hold_present"])

        # IIP-0073/0074/0076 patent holds & GATE-46 POLY-06 vs Track-1 boundary
        pat = holds_by_id["HOLD-IIP0073-0074-0076-OPERATIVE-PATENT-CLAIM-HOLDS"]
        self.assertTrue(pat["confirmed_claim1_gate46_token_present"])
        self.assertIn(
            "UNRESOLVED_PENDING_OPERATIVE_CLAIM1_RETRIEVAL_AND_WRITTEN_GATE46_COUNSEL_REVIEW",
            pat["distinct_unresolved_patent_hold_tokens"],
        )
        self.assertIn(
            "PENDING_WRITTEN_GATE46_COUNSEL_SIGN_OFF",
            pat["distinct_unresolved_patent_hold_tokens"],
        )
        poly06 = holds_by_id["HOLD-GATE46-POLY06-TRACK2-0P65-MMHG-VS-TRACK1-3P50UM-0P75PW"]
        self.assertTrue(poly06["confirmed_present_in_doc"])
        self.assertEqual(poly06["track2_poly06_hard_bound_mmhg"], 0.65)
        self.assertEqual(poly06["track1_boundary_stress_3p50um_at_0p75pw_dp_o2_mmhg"], 0.6605)

        # Product definitions 36/44 execution_supported: false & ISLET1_DESIGN_B_V090 not materialized
        pdef = holds_by_id["HOLD-PRODUCT-DEFS-36OF44-NON-EXECUTABLE-AND-DESIGN-B-UNMATERIALIZED"]
        self.assertEqual(pdef["total_product_variants"], 44)
        self.assertEqual(pdef["execution_supported_true_count"], 8)
        self.assertEqual(pdef["execution_supported_false_count"], 36)
        self.assertTrue(pdef["all_6_active_reference_products_execution_supported_false"])
        self.assertTrue(pdef["design_b_v090_not_materialized"])

    def test_post_audit_contradictions_and_allowlist_privacy_guard_audit(self) -> None:
        """Verify all 5 post-audit contradictions and allowlist privacy-guard gap are dynamically detected."""
        current = self.snap["post_audit_contradictions_detected"]
        self.assertEqual(current["total_contradiction_checks"], 5)
        self.assertEqual(current["detected_count"], 4)
        self.assertEqual([c["contradiction_id"] for c in current["contradictions"]], list(_CONTRADICTION_IDS))
        self.assertEqual([c["detected"] for c in current["contradictions"]], [True, True, True, False, True])
        version, scores, edits, gate, privacy = current["contradictions"]
        self.assertEqual(version["authoritative_decision_log_latest"], "DEC-176")
        self.assertEqual(version["missing_in_repo_decision_tags"], [])
        self.assertEqual(version["lagging_surfaces"], [
            "data/extracted/stage0_master_gate_topology_verification_v0.9.1.json",
            "data/protocols/stage0_master_gate_topology_v0.9.1.json",
        ])
        surfaces = version["surface_declared_latest_decisions"]
        self.assertEqual(len(surfaces), 9)
        connector = "connector/bundle/islet-1-draft/release.json"
        self.assertEqual(surfaces["OpenIslet-Website/" + connector], "DEC-176")
        self.assertEqual(surfaces["OpenIslet-Website/src/data/release.json"], "DEC-176")
        self.assertEqual(surfaces["ISLET-1-BLUEPRINT.md (banner latest decision)"], "DEC-176")
        self.assertEqual(surfaces["README.md (banner latest decision)"], "DEC-176")
        for path in version["lagging_surfaces"]:
            self.assertEqual(surfaces[path], "DEC-166")
        self.assertFalse(gate["observed_values"]["product_defs_lists_gate34_on_v080_ref"])
        self.assertTrue(gate["observed_values"]["topology_arm_A_gate34_v090_only"])
        self.assertEqual(gate["observed_values"]["topology_arm_A_v090_hygiene_candidate_id"],
                         "ISLET1_DESIGN_A_V090_TBP_CANDIDATE")

        with tempfile.TemporaryDirectory() as td:
            _write_fixture_releases(Path(td), "DEC-166")
            audit = r1.detect_post_audit_contradictions_and_allowlist_audit(
                Path(td), **_dated_detector_inputs(), prereq_ledger={"decision_log_latest_decision": "DEC-169"}
            )
        self.assertEqual([c["contradiction_id"] for c in audit["contradictions"]], list(_CONTRADICTION_IDS))
        for observed, prior in zip((scores, edits, privacy), (audit["contradictions"][i] for i in (1, 2, 4))):
            self.assertEqual(observed["observed_values"], prior["observed_values"])
        self.assertTrue(edits["edit_count_contradiction_detected"])
        self.assertTrue(edits["stale_scores_detected"])
        self.assertEqual(audit["total_contradiction_checks"], 5)
        self.assertEqual(audit["detected_count"], 5)
        by_id = {c["contradiction_id"]: c for c in audit["contradictions"]}

        c1 = by_id["CONTRADICTION-01-DEC166-VS-DEC167-VERSION-TAG-LAG"]
        self.assertTrue(c1["detected"])
        self.assertGreaterEqual(int(str(c1["authoritative_decision_log_latest"]).split("-")[1]), 168)
        self.assertIn("ISLET-1-BLUEPRINT.md (banner latest decision)", c1["lagging_surfaces"])
        self.assertIn("data/protocols/blueprint_spec_registry.json", c1["lagging_surfaces"])
        self.assertIn("data/protocols/stage0_master_gate_topology_v0.9.1.json", c1["lagging_surfaces"])
        self.assertIn("OpenIslet-Website/connector/bundle/islet-1-draft/release.json", c1["lagging_surfaces"])
        self.assertIn("OpenIslet-Website/src/data/release.json", c1["lagging_surfaces"])

        c2 = by_id["CONTRADICTION-02-README-DESIGN-X-SCORE-0P1052-VS-0P1053"]
        self.assertTrue(c2["detected"])
        self.assertEqual(c2["observed_values"]["readme_current_replay_A_X_B"]["X"], 0.1052)
        self.assertEqual(c2["observed_values"]["registry_core3_A_X_B"]["X"], 0.1053)
        self.assertEqual(c2["observed_values"]["rankings_rank2_composite_utility"], 0.1053)

        c3 = by_id["CONTRADICTION-03-CLAUDE-MD-INTERNAL-EDIT-COUNT-AND-STALE-SCORES"]
        self.assertTrue(c3["detected"])
        self.assertTrue(c3["edit_count_contradiction_detected"])
        self.assertTrue(c3["stale_scores_detected"])
        self.assertEqual(c3["observed_values"]["claude_generated_facts_edits"], 244)
        self.assertEqual(c3["observed_values"]["claude_prose_genetic_edits"], 261)
        self.assertEqual(c3["observed_values"]["claude_prose_slot_scores"], {"A": 0.1093, "B": 0.0673, "X": 0.1055})

        c4 = by_id["CONTRADICTION-04-DESIGN-A-V080-REF-GATE34-APPLICABILITY"]
        self.assertTrue(c4["detected"])
        self.assertTrue(c4["observed_values"]["product_defs_lists_gate34_on_v080_ref"])
        self.assertEqual(
            c4["observed_values"]["topology_arm_A_v090_hygiene_candidate_id"],
            "ISLET1_DESIGN_A_V090_TBP_CANDIDATE",
        )
        self.assertIn("GATE-34", c4["observed_values"]["topology_arm_A_v090_candidate_extra_gates"])

        c5 = by_id["CONTRADICTION-05-ALLOWLIST-PRIVACY-GUARD-OMITS-CI-YML"]
        self.assertTrue(c5["detected"])
        self.assertEqual(c5["observed_values"]["generate_release_manifest_py_count"], 38)
        self.assertEqual(c5["observed_values"]["manifest_json_public_package_included_paths_count"], 39)
        self.assertEqual(
            c5["observed_values"]["paths_in_manifest_omitted_from_py_constant"],
            [".github/workflows/ci.yml"],
        )
        self.assertGreaterEqual(
            len(c5["observed_values"]["active_privacy_guard_callers_in_supporting_boundaries_test"]),
            1,
        )

    def test_stage6_exposure_scan_and_tracer_step_origin_pins(self) -> None:
        """Verify corrected tracer step-origin line pins and repo-wide Stage-6 candidate exposure scan."""
        s6 = self.snap["stage6_exposure_and_tracer_pins"]
        tp = s6["tracer_step_origin_pin"]
        self.assertEqual(tp["resolver_pin"], "verify_iip0070_stage0_harvest.py:1336-1367")
        self.assertEqual(tp["resolver_start_line"], 1336)
        self.assertEqual(tp["resolver_last_hold_return_line"], 1367)
        self.assertEqual(tp["resolver_def_end_line"], 1368)
        self.assertEqual(tp["tr61_to_tr68_pin"], "L3821-3959")
        self.assertEqual(tp["tr61_to_tr68_statement_end_line"], 3960)
        self.assertEqual(tp["tr69_to_tr74_pin"], "L3962-4086")
        self.assertEqual(tp["tr69_to_tr74_statement_end_line"], 4089)
        self.assertTrue(tp["zero_silent_origin_rebasing_enforced"])

        scan = s6["stage6_candidate_exposure_scan"]
        self.assertEqual(scan["candidates_scanned_count"], 6)
        self.assertEqual(scan["candidates_exposed_in_repo_count"], 6)
        self.assertEqual(scan["candidates_eligible_for_independent_oos_win_count"], 0)
        by_key = {c["candidate_key"]: c for c in scan["candidates"]}
        self.assertEqual(set(by_key.keys()), {"betaAir", "PEC_Direct", "UP421", "zimislecel", "Di_Stasi", "VX_264"})
        for key, rec in by_key.items():
            self.assertTrue(rec["exposed_in_repo"], f"Expected {key} to be detected as exposed")
            self.assertTrue(rec["in_ceg"], f"Expected {key} in CEG")
            self.assertFalse(rec["independent_out_of_sample_win_permitted"])
            self.assertEqual(rec["retrospective_eligibility_status"], "IN_SAMPLE_EXPOSED_NOT_INDEPENDENT_OUT_OF_SAMPLE")
            partition_sum = (
                len(rec["ring1_extracted_files"])
                + rec["structured_registry_file_hit_count"]
                + rec["docs_hit_count"]
                + rec["scripts_hit_count"]
                + rec["tests_hit_count"]
                + rec["other_data_hit_count"]
            )
            self.assertEqual(
                partition_sum,
                rec["total_repo_file_hits"],
                f"Bucket partition mismatch on {key}: {partition_sum} != {rec['total_repo_file_hits']}",
            )

        self.assertIn("data/extracted/29288549.json", by_key["betaAir"]["ring1_extracted_files"])
        self.assertEqual(
            by_key["PEC_Direct"]["ring1_extracted_files"],
            ["data/extracted/34861146.json", "data/extracted/35028608.json"],
        )
        self.assertEqual(
            by_key["UP421"]["ring1_extracted_files"],
            ["data/extracted/40757665.json", "data/extracted/42430558.json"],
        )
        self.assertEqual(by_key["zimislecel"]["ring1_extracted_files"], ["data/extracted/40544428.json"])
        self.assertEqual(by_key["Di_Stasi"]["ring1_extracted_files"], [])
        self.assertEqual(by_key["VX_264"]["ring1_extracted_files"], [])
        self.assertIn("M0294", by_key["Di_Stasi"]["ceg_record_ids"])
        self.assertIn("NCT:NCT05791201", by_key["VX_264"]["ceg_record_ids"])

    def test_ast_parser_edge_cases_and_zero_bare_excepts(self) -> None:
        """Verify AST helpers fail closed on missing/invalid inputs and all staging modules have 0 bare excepts."""
        # Zero bare excepts and zero AST asserts across core IIP-0084 modules (including tests)
        for p in (SCRIPTS_DIR / "reconcile_stage1_post_audit.py", SCRIPTS_DIR / "checks_schema_v1.py", Path(__file__).resolve()):
            tree = ast.parse(p.read_text(encoding="utf-8"))
            bare_excepts = [
                n for n in ast.walk(tree) if isinstance(n, ast.ExceptHandler) and n.type is None
            ]
            self.assertEqual(bare_excepts, [], f"Found bare except in {p.name}")
            asserts = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
            self.assertEqual(asserts, [], f"Found AST assert in {p.name}")

        # _extract_python_string_collection edge cases
        self.assertEqual(
            r1._extract_python_string_collection("X: tuple[str, ...] = ('a', 'b')\n", "X"),
            ["a", "b"],
        )
        self.assertEqual(
            sorted(r1._extract_python_string_collection("S = frozenset({'p', 'q'})\n", "S")),
            ["p", "q"],
        )
        with self.assertRaises(ValueError):
            r1._extract_python_string_collection("OTHER = ('a',)\n", "MISSING")
        with self.assertRaises(ValueError):
            r1._extract_python_string_collection("BAD = (1, 2)\n", "BAD")

        # _inspect_gate51_default_evidence_tier rejects authorizing kwonly, positional, and sneaky strings
        unsafe_g51 = (
            "def evaluate_gate51_cd47_phagocytosis_waiver(obs, *, evidence_tier='AUTHENTICATED_ARCHIVED_WETLAB'):\n"
            "    return {}\n"
        )
        res_unsafe = r1._inspect_gate51_default_evidence_tier(unsafe_g51)
        self.assertFalse(res_unsafe["non_authorizing_default_verified"])
        self.assertEqual(res_unsafe["evidence_tier_default"], "AUTHENTICATED_ARCHIVED_WETLAB")

        unsafe_pos_g51 = (
            "def evaluate_gate51_cd47_phagocytosis_waiver(obs, evidence_tier='AUTHENTICATED'):\n"
            "    return {}\n"
        )
        res_pos = r1._inspect_gate51_default_evidence_tier(unsafe_pos_g51)
        self.assertTrue(res_pos["parameter_found"])
        self.assertEqual(res_pos["parameter_kind"], "pos_or_kw")
        self.assertEqual(res_pos["evidence_tier_default"], "AUTHENTICATED")
        self.assertFalse(res_pos["non_authorizing_default_verified"])

        sneaky_g51 = (
            "def evaluate_gate51_cd47_phagocytosis_waiver(obs, *, evidence_tier='NOT_UNVERIFIED'):\n"
            "    return {}\n"
        )
        self.assertFalse(r1._inspect_gate51_default_evidence_tier(sneaky_g51)["non_authorizing_default_verified"])

        missing_param_g51 = "def evaluate_gate51_cd47_phagocytosis_waiver(obs):\n    return {}\n"
        res_missing = r1._inspect_gate51_default_evidence_tier(missing_param_g51)
        self.assertFalse(res_missing["parameter_found"])
        self.assertFalse(res_missing["non_authorizing_default_verified"])

        safe_const_g51 = (
            "UNVERIFIED_EVIDENCE_TIER = 'UNVERIFIED_UNAUTHENTICATED'\n"
            "def evaluate_gate51_cd47_phagocytosis_waiver(obs, *, evidence_tier=UNVERIFIED_EVIDENCE_TIER):\n"
            "    return {}\n"
        )
        self.assertTrue(r1._inspect_gate51_default_evidence_tier(safe_const_g51)["non_authorizing_default_verified"])

        with self.assertRaises(ValueError):
            r1._inspect_gate51_default_evidence_tier("def other():\n    pass\n")

        # _find_privacy_guard_allowlist_callers catches multi-line calls and ignores comments
        py_multi = (
            "# verify_public_bundle_privacy_guard(ROOT, PUBLIC_PACKAGE_INCLUDED_PATHS)\n"
            "res = grm_mod.verify_public_bundle_privacy_guard(\n"
            "    ROOT,\n"
            "    grm_mod.PUBLIC_PACKAGE_INCLUDED_PATHS,\n"
            ")\n"
        )
        found_callers = r1._find_privacy_guard_allowlist_callers(py_multi)
        self.assertEqual(len(found_callers), 1)
        self.assertEqual(found_callers[0]["line"], 2)
        self.assertEqual(found_callers[0]["end_line"], 5)

        # _inspect_tracer_step_origin_lines parses TR ranges (# TR85..TR90 -> TR90) and fails closed
        with self.assertRaises(ValueError):
            r1._inspect_tracer_step_origin_lines("def unrelated():\n    return None\n")
        tr_range_script = (
            "def _resolve_and_verify_tracer_step_origin():\n"
            '    return None, "HOLD_HARVEST1_TRACER_ORIGIN_MISSING_OR_CENSORED"\n'
            "# TR61..TR68\n"
            'x = "TR68 fail-first precedence"\n'
            "# TR69..TR74\n"
            'y = tr74a["verdict"]\n'
            "# TR85..TR90: future range test\n"
        )
        tr_range_res = r1._inspect_tracer_step_origin_lines(tr_range_script)
        self.assertEqual(tr_range_res["highest_tr_self_test_id"], "TR90")

    def test_synthetic_remediated_repo_clears_all_5_contradictions_and_edge_cases(self) -> None:
        """Verify all 5 contradiction detectors flip detected=False with truthful details when fixed, and catch subtle drift."""
        fixture = _dated_detector_inputs()
        registry = fixture["registry"]
        topology = fixture["topology"]
        topo_ver = fixture["topo_ver"]
        doc_facts = fixture["doc_facts"]
        rankings = fixture["rankings"]
        product_defs = fixture["product_defs"]
        manifest = fixture["manifest"]
        readme_text = fixture["readme_text"]
        blueprint_text = fixture["blueprint_text"]
        claude_text = fixture["claude_text"]
        gen_manifest_text = fixture["gen_manifest_text"]
        sb_text = fixture["supporting_boundaries_test_text"]

        # Remediate all 5 contradictions cleanly in memory + temp website dir
        reg_fix = copy.deepcopy(registry)
        reg_fix["versioning"]["latest_decision"] = "DEC-167"
        top_fix = copy.deepcopy(topology)
        top_fix["latest_amendment_decision_id"] = "DEC-167"
        tv_fix = copy.deepcopy(topo_ver)
        tv_fix["latest_amendment_decision_id"] = "DEC-167"
        df_fix = copy.deepcopy(doc_facts)
        df_fix["blueprint_spec_registry"]["versioning"]["latest_decision"] = "DEC-167"
        pdef_fix = copy.deepcopy(product_defs)
        for p in pdef_fix["products"]:
            if p["product_variant_id"] == "ISLET1_DESIGN_A_V080_REF":
                p["pending_assay_gates"] = [g for g in p["pending_assay_gates"] if "Gate 34" not in g]
        readme_fix = readme_text.replace("latest decision `DEC-166`", "latest decision `DEC-167`").replace(
            "`X #2 = 0.1052`", "`X #2 = 0.1053`"
        )
        bp_fix = blueprint_text.replace("latest decision `DEC-166`", "latest decision `DEC-167`")
        claude_fix = (
            claude_text.replace(
                "`261/261` genetic edit entries [`262` expanded gene tokens",
                "`244/244` genetic edit entries [`245` expanded gene tokens",
            )
            .replace("`0.1093`", "`0.1091`")
            .replace("`0.0673`", "`0.0670`")
            .replace("`0.1055`", "`0.1053`")
        )
        gen_fix = gen_manifest_text.replace(
            "PUBLIC_PACKAGE_INCLUDED_PATHS: tuple[str, ...] = (",
            'PUBLIC_PACKAGE_INCLUDED_PATHS: tuple[str, ...] = (\n    ".github/workflows/ci.yml",',
        )

        with tempfile.TemporaryDirectory() as tw:
            twp = Path(tw)
            (twp / "connector/bundle/islet-1-draft").mkdir(parents=True)
            (twp / "src/data").mkdir(parents=True)
            (twp / "connector/bundle/islet-1-draft/release.json").write_text(
                '{"latestDecision": "DEC-167"}\n', encoding="utf-8"
            )
            (twp / "src/data/release.json").write_text('{"latestDecision": "DEC-167"}\n', encoding="utf-8")

            clean = r1.detect_post_audit_contradictions_and_allowlist_audit(
                twp,
                reg_fix,
                top_fix,
                tv_fix,
                df_fix,
                rankings,
                pdef_fix,
                manifest,
                readme_fix,
                claude_fix,
                gen_fix,
                sb_text,
                {"decision_log_latest_decision": "DEC-167"},
                blueprint_text=bp_fix,
            )
            self.assertEqual(clean["total_contradiction_checks"], 5)
            self.assertEqual(clean["detected_count"], 0)
            for c in clean["contradictions"]:
                self.assertFalse(c["detected"], f"Expected clean state for {c['contradiction_id']}")
                self.assertTrue(
                    c["details"].startswith("No "),
                    f"Expected truthful non-contradiction details for {c['contradiction_id']}: {c['details']}",
                )
                self.assertNotIn("contradicting", c["details"].lower())
                self.assertNotIn("still declare DEC-166", c["details"])

            # C2 catches README A #1 mismatch even when X #2 matches
            readme_bad_a = readme_fix.replace("`A #1 = 0.1091`", "`A #1 = 0.1093`")
            res_bad_a = r1.detect_post_audit_contradictions_and_allowlist_audit(
                twp,
                reg_fix,
                top_fix,
                tv_fix,
                df_fix,
                rankings,
                pdef_fix,
                manifest,
                readme_bad_a,
                claude_fix,
                gen_fix,
                sb_text,
                {"decision_log_latest_decision": "DEC-167"},
                blueprint_text=bp_fix,
            )
            self.assertTrue(res_bad_a["contradictions"][1]["detected"])

            # C3 catches BOTH doc_facts mismatch (both 261 vs doc_facts 244) AND expanded-gene-only mismatch (245 vs 262)
            claude_both261 = claude_fix.replace(
                "244 edit entries and 245 expanded gene occurrences",
                "261 edit entries and 262 expanded gene occurrences",
            ).replace(
                "`244/244` genetic edit entries [`245` expanded gene tokens",
                "`261/261` genetic edit entries [`262` expanded gene tokens",
            )
            res_261 = r1.detect_post_audit_contradictions_and_allowlist_audit(
                twp,
                reg_fix,
                top_fix,
                tv_fix,
                df_fix,
                rankings,
                pdef_fix,
                manifest,
                readme_fix,
                claude_both261,
                gen_fix,
                sb_text,
                {"decision_log_latest_decision": "DEC-167"},
                blueprint_text=bp_fix,
            )
            self.assertTrue(res_261["contradictions"][2]["detected"])
            self.assertTrue(res_261["contradictions"][2]["doc_facts_edit_mismatch_detected"])

            claude_exp = claude_fix.replace(
                "`244/244` genetic edit entries [`245` expanded gene tokens",
                "`244/244` genetic edit entries [`262` expanded gene tokens",
            )
            res_exp = r1.detect_post_audit_contradictions_and_allowlist_audit(
                twp,
                reg_fix,
                top_fix,
                tv_fix,
                df_fix,
                rankings,
                pdef_fix,
                manifest,
                readme_fix,
                claude_exp,
                gen_fix,
                sb_text,
                {"decision_log_latest_decision": "DEC-167"},
                blueprint_text=bp_fix,
            )
            self.assertTrue(res_exp["contradictions"][2]["detected"])
            self.assertTrue(res_exp["contradictions"][2]["internal_edit_mismatch_detected"])

            # C4 does NOT false-positive on "Gate 340"
            pdef_340 = copy.deepcopy(pdef_fix)
            for p in pdef_340["products"]:
                if p["product_variant_id"] == "ISLET1_DESIGN_A_V080_REF":
                    p["pending_assay_gates"].append("Gate 340 unrelated future gate")
            res_340 = r1.detect_post_audit_contradictions_and_allowlist_audit(
                twp,
                reg_fix,
                top_fix,
                tv_fix,
                df_fix,
                rankings,
                pdef_340,
                manifest,
                readme_fix,
                claude_fix,
                gen_fix,
                sb_text,
                {"decision_log_latest_decision": "DEC-167"},
                blueprint_text=bp_fix,
            )
            self.assertFalse(res_340["contradictions"][3]["detected"])

    def test_current_stage1_clean_and_each_detector_in_isolation(self) -> None:
        """Check the DEC-176 banners and the separately versioned topology."""
        repo = r1.DEFAULT_OPENISLET_ROOT
        registry = r1.read_json_strict(repo / "data/protocols/blueprint_spec_registry.json")
        self.assertEqual(registry["versioning"]["latest_iip"], "IIP-0093")
        self.assertEqual(registry["versioning"]["latest_decision"], "DEC-176")
        current = {
            "registry": registry,
            "topology": r1.read_json_strict(repo / "data/protocols/stage0_master_gate_topology_v0.9.1.json"),
            "topo_ver": r1.read_json_strict(repo / "data/extracted/stage0_master_gate_topology_verification_v0.9.1.json"),
            "doc_facts": r1.read_json_strict(repo / "data/extracted/documentation_facts_v0.8.0.json"),
            "rankings": r1.read_json_strict(repo / "data/extracted/islet1_candidate_stack_rankings.json"),
            "product_defs": r1.read_json_strict(repo / "data/protocols/islet1_product_definitions_v0.8.0.json"),
            "manifest": r1.read_json_strict(repo / "manifest.json"),
            "readme_text": (repo / "README.md").read_text(encoding="utf-8"),
            "blueprint_text": (repo / "ISLET-1-BLUEPRINT.md").read_text(encoding="utf-8"),
            "claude_text": (repo / "CLAUDE.md").read_text(encoding="utf-8"),
            "gen_manifest_text": (repo / "scripts/generate_release_manifest.py").read_text(encoding="utf-8"),
            "supporting_boundaries_test_text": (repo / "tests/test_round3_supporting_boundaries.py").read_text(encoding="utf-8"),
            "prereq_ledger": {"decision_log_latest_decision": "DEC-176"},
        }
        for key in ("readme_text", "blueprint_text"):
            self.assertEqual(current[key].count("latest decision `DEC-176`"), 1)
        clean = dict(current)
        for key in ("topology", "topo_ver"):
            self.assertEqual(current[key]["latest_amendment_decision_id"], "DEC-166")
            clean[key] = dict(current[key], latest_amendment_decision_id="DEC-176")
        clean["readme_text"] = current["readme_text"].replace("`X #2 = 0.1052`", "`X #2 = 0.1053`")
        clean["claude_text"] = (
            current["claude_text"].replace(
                "`261/261` genetic edit entries [`262` expanded gene tokens",
                "`244/244` genetic edit entries [`245` expanded gene tokens",
            )
            .replace("`0.1093`", "`0.1091`")
            .replace("`0.0673`", "`0.0670`")
            .replace("`0.1055`", "`0.1053`")
        )
        clean["gen_manifest_text"] = current["gen_manifest_text"].replace(
            "PUBLIC_PACKAGE_INCLUDED_PATHS: tuple[str, ...] = (",
            'PUBLIC_PACKAGE_INCLUDED_PATHS: tuple[str, ...] = (\n    ".github/workflows/ci.yml",',
        )
        old_gate = copy.deepcopy(current["product_defs"])
        design = next(p for p in old_gate["products"] if p["product_variant_id"] == "ISLET1_DESIGN_A_V080_REF")
        design["pending_assay_gates"].append("Gate 34 hygiene, SafeCell, and orthogonality qualification")
        faults = (
            {"topology": current["topology"]},
            {"readme_text": current["readme_text"]},
            {"claude_text": current["claude_text"]},
            {"product_defs": old_gate},
            {"gen_manifest_text": current["gen_manifest_text"]},
        )
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            _write_fixture_releases(root, "DEC-176")
            def check(inputs: Dict[str, Any], detected: List[str]) -> None:
                result = r1.detect_post_audit_contradictions_and_allowlist_audit(root, **inputs)
                rows = result["contradictions"]
                self.assertEqual(result["total_contradiction_checks"], 5)
                self.assertEqual([c["contradiction_id"] for c in rows], list(_CONTRADICTION_IDS))
                self.assertEqual(result["detected_count"], len(detected))
                self.assertEqual([c["contradiction_id"] for c in rows if c["detected"]], detected)
                for c in rows:
                    self.assertEqual(c["details"].startswith("No "), not c["detected"])

            check(clean, [])
            for identity, fault in zip(_CONTRADICTION_IDS, faults, strict=True):
                with self.subTest(contradiction_id=identity):
                    check({**clean, **fault}, [identity])
            check(dict(current, product_defs=old_gate), list(_CONTRADICTION_IDS))
            for key in ("blueprint_text", "readme_text"):
                wrong = clean[key].replace("latest decision `DEC-176`", "latest decision `DEC-167`")
                check({**clean, key: wrong}, [_CONTRADICTION_IDS[0]])

    def test_prerequisite_ledger_manifest_mismatch_unpinned_and_regex_regressions(self) -> None:
        """Verify snake_case IIP_0084 detection, anti-year DEC filename parsing, DEC-168 non-lag, and manifest fail-closed."""
        repo = r1.DEFAULT_OPENISLET_ROOT
        registry = r1.read_json_strict(repo / "data/protocols/blueprint_spec_registry.json")
        topology = r1.read_json_strict(repo / "data/protocols/stage0_master_gate_topology_v0.9.1.json")
        graveyard = r1.read_json_strict(repo / "data/graveyard/idea_graveyard_v0.5.json")

        with tempfile.TemporaryDirectory() as td:
            tp = Path(td)
            (tp / "docs").mkdir()
            p_iip = tp / "docs/IIP_0084_SNAKE_CASE_NEXT.md"
            p_iip.write_text("# IIP 0084\n", encoding="utf-8")
            (tp / "docs/DEC_155_2026_AUDIT.md").write_text("# DEC 155\n", encoding="utf-8")
            (tp / "docs/DEC_155_156_ENTRIES.md").write_text("# DEC 155-156\n", encoding="utf-8")
            (tp / "docs/GATE-52-TEST.md").write_text("# GATE-52\n", encoding="utf-8")
            (tp / "docs/GATE-0V-TEST.md").write_text("# GATE-0V\n", encoding="utf-8")
            p_tampered = tp / "docs/TAMPERED.md"
            p_tampered.write_text("tampered content\n", encoding="utf-8")
            p_unpinned = tp / "docs/UNPINNED_NEW.md"
            p_unpinned.write_text("unpinned\n", encoding="utf-8")

            # Freeze the consumed ID fields so a later identifier in any of
            # the three JSON inputs cannot outrank the filename in this case.
            historical_topology = {"gates": [{"gate_id": "GATE-52"}, {"gate_id": "GATE-0V"}]}
            historical_graveyard = {"off_grid_molecular_dead_end_guardrails": {"guardrails": [{
                "graveyard_card_id": "GY-044",
                "guardrail_id": "OFFGRID_GUARD_033_POST_TRANSLATIONAL_DUAL_SWITCH_KINASE_CORRELATION_UNMEASURED",
            }]}}
            reg_168 = _checked_registry_0083()
            reg_168["versioning"]["latest_decision"] = "DEC-168"
            fake_manifest = {
                "artifacts": {
                    "docs/IIP_0084_SNAKE_CASE_NEXT.md": {"sha256": r1.sha256_file(p_iip)},
                    "docs/TAMPERED.md": {"sha256": "0" * 64},
                    "docs/MISSING_FROM_DISK.md": {"sha256": "1" * 64},
                }
            }
            res = r1.inspect_prerequisite_id_ledger_and_manifest_integrity(
                tp,
                reg_168,
                historical_topology,
                historical_graveyard,
                fake_manifest,
                "## DEC-167 — Audit (2026-12-12)\n",
                ["docs/IIP_0084_SNAKE_CASE_NEXT.md", "docs/UNPINNED_NEW.md"],
            )
            self.assertEqual(res["highest_iip"], "IIP-0084")
            self.assertEqual(res["next_free_iip"], "IIP-0085")
            self.assertEqual(res["highest_dec"], "DEC-167")
            self.assertFalse(res["dec_167_summary"]["registry_version_tag_lags_behind_dec167"])
            self.assertFalse(res["dec_167_summary"]["registry_version_tag_lags_behind_decision_log"])
            self.assertEqual(res["docs_non_numeric_gate_ids"], ["GATE-0V"])

            mi = res["manifest_integrity_and_untracked_pins"]
            self.assertFalse(mi["manifest_integrity_ok"])
            self.assertEqual(mi["missing_files"], ["docs/MISSING_FROM_DISK.md"])
            self.assertEqual(mi["sha256_mismatched_files"], ["docs/TAMPERED.md"])
            self.assertEqual(mi["manifest_integrity_errors_count"], 2)
            self.assertFalse(mi["all_untracked_files_pinned_in_manifest"])
            unpinned_rec = next(u for u in mi["untracked_files"] if u["path"] == "docs/UNPINNED_NEW.md")
            self.assertFalse(unpinned_rec["in_manifest"])
            self.assertFalse(unpinned_rec["must_not_delete"])

            # The filename must win only against an earlier registry. The real
            # successor registry must win against that same synthetic filename.
            self.assertFalse(res["highest_iip_matches_registry"])
            current = r1.inspect_prerequisite_id_ledger_and_manifest_integrity(
                tp, registry, topology, graveyard, fake_manifest,
                "## DEC-167 — Audit (2026-12-12)\n## DEC-176 — Current (2026-12-25)\n",
                ["docs/IIP_0084_SNAKE_CASE_NEXT.md", "docs/UNPINNED_NEW.md"],
            )
            self.assertEqual(current["highest_iip"], "IIP-0093")
            self.assertEqual(current["next_free_iip"], "IIP-0094")
            self.assertTrue(current["highest_iip_matches_registry"])
            self.assertEqual(current["highest_dec"], "DEC-176")
            self.assertEqual(current["decision_log_latest_decision"], "DEC-176")
            self.assertEqual(self.snap["prerequisite_id_ledger"]["highest_iip"], "IIP-0093")
            self.assertEqual(self.snap["prerequisite_id_ledger"]["next_free_iip"], "IIP-0094")
            self.assertEqual(current["manifest_integrity_and_untracked_pins"], mi)

    def test_stage6_boundaries_poly06_dynamic_and_missing_website_degradation(self) -> None:
        """Verify Stage-6 word boundaries & in-memory CEG hits, dynamic POLY-06 parsing, and absent website root."""
        repo = r1.DEFAULT_OPENISLET_ROOT
        harv = (repo / "scripts/verify_iip0070_stage0_harvest.py").read_text(encoding="utf-8")

        # Synthetic repo with embedded non-boundary tokens ("XUP421Y", "1292885499") -> 0 file hits,
        # plus 1 in-memory CEG hit on VX_264 -> exposed=1/6, dynamic honesty policy
        with tempfile.TemporaryDirectory() as td:
            tp = Path(td)
            (tp / "scripts").mkdir()
            (tp / "scripts/verify_iip0070_stage0_harvest.py").write_text(harv, encoding="utf-8")
            (tp / "docs").mkdir()
            (tp / "docs/noise.md").write_text("XUP421Y 1292885499 myVX-264test\n", encoding="utf-8")
            s6_syn = r1.inspect_stage6_exposure_and_tracer_pins(
                tp,
                harv,
                ceg={"studies": {"NCT:NCT05791201": {"title": "VX-264"}}},
                graveyard={"graveyard_entries": [], "off_grid_molecular_dead_end_guardrails": {"guardrails": []}},
            )
            scan = s6_syn["stage6_candidate_exposure_scan"]
            self.assertEqual(scan["candidates_exposed_in_repo_count"], 1)
            self.assertEqual(scan["candidates_eligible_for_independent_oos_win_count"], 5)
            self.assertIn("1/6", scan["stage6_honesty_policy"])
            by_k = {c["candidate_key"]: c for c in scan["candidates"]}
            self.assertFalse(by_k["UP421"]["exposed_in_repo"])
            self.assertFalse(by_k["betaAir"]["exposed_in_repo"])
            self.assertTrue(by_k["VX_264"]["exposed_in_repo"])

        # Dynamic POLY-06 extraction returns None when thresholds are stripped from GATE-46 text
        registry = r1.read_json_strict(repo / "data/protocols/blueprint_spec_registry.json")
        product_defs = r1.read_json_strict(repo / "data/protocols/islet1_product_definitions_v0.8.0.json")
        g51_script = (repo / "scripts/verify_iip0077_cd47_phagocytosis_waiver_governance.py").read_text(encoding="utf-8")
        open80_script = (repo / "scripts/verify_track2_v2_open80.py").read_text(encoding="utf-8")
        holds_mut = r1.extract_open_holds(
            registry, "", "", "", "", "POLY-06 placeholder without numbers", "", g51_script, open80_script, product_defs
        )
        poly_mut = next(h for h in holds_mut if h["hold_id"] == "HOLD-GATE46-POLY06-TRACK2-0P65-MMHG-VS-TRACK1-3P50UM-0P75PW")
        self.assertFalse(poly_mut["confirmed_present_in_doc"])
        self.assertIsNone(poly_mut["track2_poly06_hard_bound_mmhg"])
        self.assertIsNone(poly_mut["track1_boundary_stress_3p50um_at_0p75pw_dp_o2_mmhg"])

        # Graceful degradation when --website-root does not exist
        snap_noweb = r1.build_stage1_reconciliation_snapshot(
            website_root=Path("/tmp/openislet_nonexistent_website_root_test_only")
        )
        self.assertNotIn("/" + "Users" + "/", json.dumps(snap_noweb))
        self.assertFalse(snap_noweb["export_and_cross_surface_contract"]["website_cross_surface_audit"]["available"])
        c1_noweb = snap_noweb["post_audit_contradictions_detected"]["contradictions"][0]
        self.assertFalse(c1_noweb["website_available"])
        self.assertIn("website surfaces skipped", c1_noweb["details"])
        self.assertNotIn("OpenIslet-Website", " ".join(c1_noweb["lagging_surfaces"]))


class TestAstraRound01Remediations(unittest.TestCase):
    """Dedicated adversarial regressions reproducing & closing Astra 6.3 Round-01 findings."""

    def test_astra_r01_01_public_bundle_1036_allowlist_enforcement(self) -> None:
        allowlist = cs.load_public_bundle_allowlist(r1.DEFAULT_OPENISLET_ROOT)
        self.assertGreaterEqual(len(allowlist), 1048)
        self.assertIn("data/extracted/iip0084_stage5_transport_verification.json", allowlist)
        self.assertIn("scripts/checks_schema_v1.py", allowlist)
        # Private / local-only files MUST NOT be in the 1,036-file public bundle allowlist
        for non_public in (
            "CLAUDE.md",
            "docs/PROJECT-DECISIONS-LOG.md",
            "data/extracted/islet1_candidate_stack_rankings.json",
        ):
            self.assertNotIn(non_public, allowlist)
        for public_path in (
            "README.md",
            "manifest.json",
            "data/protocols/blueprint_spec_registry.json",
            "data/extracted/documentation_facts_v0.8.0.json",
        ):
            self.assertIn(public_path, allowlist)

        # Claim referencing CLAUDE.md or PROJECT-DECISIONS-LOG.md MUST be denied when allowlist is enforced
        priv_rec = _make_base_claim(
            claim_id="CLM-R01-01-PRIVATE-SOURCE",
            inputs={
                "raw_source_digests": {"CLAUDE.md": "a" * 64, "README.md": "b" * 64},
                "consumed_fields": {"k": "v"},
                "units": {},
                "coordinate_convention": "test",
                "ordered_relationships": [],
                "multiplicity": 1,
                "input_schema_version": cs.SCHEMA_VERSION,
                "reference_snapshots": {},
                "code_and_runtime": {"checker": "test"},
                "model_and_stochastic_settings": {"deterministic": True},
            },
        )
        perm_denied = cs.evaluate_publication_permission(
            priv_rec["provenance"],
            public_text_fields=cs._extract_public_text_fields(priv_rec),
            raw_source_digests=priv_rec["inputs"]["raw_source_digests"],
            public_allowlist=allowlist,
        )
        self.assertFalse(perm_denied["permitted"])
        self.assertEqual(perm_denied["status"], "DENIED_NON_PUBLIC_ALLOWLIST_SOURCE")

        # private_local_only rights status -> cleanly denied & excluded from public projection (0 rows/counts/hashes!)
        priv_local_prov = _make_public_provenance("src:CLAUDE.md")
        priv_local_prov["rights_status"] = "private_local_only"
        priv_local_prov["independent_public_reproducibility_verified"] = False
        priv_local_prov["nodes"][0]["public_redistribution_permitted"] = False
        priv_local_rec = _make_base_claim(
            claim_id="CLM-R01-01-LOCAL-ONLY",
            inputs=priv_rec["inputs"],
            provenance=priv_local_prov,
        )
        self.assertFalse(priv_local_rec["publication_permission"]["permitted"])
        self.assertEqual(priv_local_rec["publication_permission"]["status"], "DENIED_PRIVATE_LOCAL_ONLY")

        proj = cs.build_public_projection(
            release_generation="gen-r01-01",
            registry_sha256="2ef08257efff6a6a9af9243cf647ee96d80984432de60bb86d1c794a0878fc79",
            records=[priv_local_rec],
            public_allowlist=allowlist,
        )
        self.assertEqual(proj["public_rows"], [])
        self.assertEqual(proj["required_applicable_denominator"], 0)
        self.assertEqual(proj["coverage_counts"]["open_concerns"], 0)
        self.assertEqual(proj["what_is_still_unresolved"], [])
        self.assertNotIn("CLAUDE.md", json.dumps(proj))

        # A claim claiming permitted=True while referencing non-public raw_source_digests fails validate_claim_record!
        val_leak = cs.validate_claim_record(priv_rec, public_allowlist=allowlist)
        self.assertFalse(val_leak["valid"])
        self.assertTrue(any("NON_PUBLIC_ALLOWLIST" in e or "PUBLICATION_PERMISSION_MISMATCH" in e for e in val_leak["errors"]))

    def test_astra_r01_02_closed_rule_c3_provenance_grammar_root_flags_and_3color_cycles(self) -> None:
        import jsonschema

        v2020 = jsonschema.Draft202012Validator(cs.CLAIM_RECORD_JSON_SCHEMA_V1)

        # 1. Exact Astra repro: undeclared nested `nodes` on a child node
        prov_nested_nodes = _make_public_provenance("root_pub")
        prov_nested_nodes["nodes"][0]["nodes"] = [
            {"node_id": "hidden_c3", "license_class": "CC-BY-NC-4.0", "public_redistribution_permitted": False}
        ]
        res1 = cs.evaluate_publication_permission(prov_nested_nodes)
        self.assertFalse(res1["permitted"])
        self.assertTrue(any("disallowed/unsupported fields" in r for r in res1["reasons"]))

        # 2. Exact Astra repro: undeclared `upstream_nodes` at provenance root
        prov_root_upstream = _make_public_provenance("root_pub")
        prov_root_upstream["upstream_nodes"] = [
            {"node_id": "hidden_root_c3", "license_class": "CC-BY-NC-4.0", "public_redistribution_permitted": False}
        ]
        res2 = cs.evaluate_publication_permission(prov_root_upstream)
        self.assertFalse(res2["permitted"])
        self.assertTrue(any("disallowed/unsupported fields" in r for r in res2["reasons"]))

        # 3. Exact Astra repro: root `selection_relied_on_restricted_model=True`
        prov_root_flag = _make_public_provenance("root_pub")
        prov_root_flag["selection_relied_on_restricted_model"] = True
        res3 = cs.evaluate_publication_permission(prov_root_flag)
        self.assertFalse(res3["permitted"])
        self.assertEqual(res3["status"], "DENIED_RULE_C3_RESTRICTED_PROVENANCE")

        # 4. Exact Astra repro: self-loop parent cycle `parents: [self]` (GRAY back-edge -> DENY!)
        self_node: Dict[str, Any] = {
            "node_id": "self_loop_node",
            "license_class": "CC-BY-4.0",
            "public_redistribution_permitted": True,
        }
        self_node["parents"] = [self_node]
        prov_self_loop = {
            "rights_status": "permitted_public",
            "independent_public_reproducibility_verified": True,
            "nodes": [self_node],
        }
        res4 = cs.evaluate_publication_permission(prov_self_loop)
        self.assertFalse(res4["permitted"])
        self.assertTrue(any("cycle" in r.lower() for r in res4["reasons"]))

        # 5. Two-node cycle A -> B -> A -> DENY!
        n_a: Dict[str, Any] = {"node_id": "A", "license_class": "CC-BY-4.0", "public_redistribution_permitted": True}
        n_b: Dict[str, Any] = {"node_id": "B", "license_class": "CC-BY-4.0", "public_redistribution_permitted": True, "parents": [n_a]}
        n_a["parents"] = [n_b]
        res5 = cs.evaluate_publication_permission(
            {"rights_status": "permitted_public", "independent_public_reproducibility_verified": True, "nodes": [n_a]}
        )
        self.assertFalse(res5["permitted"])
        self.assertTrue(any("cycle" in r.lower() for r in res5["reasons"]))

        # 6. Safe shared diamond DAG (BLACK node revisited cleanly with consistent metadata) -> PERMITTED!
        shared_leaf = {"node_id": "leaf_pub", "license_class": "CC-BY-4.0", "public_redistribution_permitted": True}
        prov_diamond = {
            "rights_status": "permitted_public",
            "independent_public_reproducibility_verified": True,
            "nodes": [
                {
                    "node_id": "top",
                    "license_class": "CC-BY-4.0",
                    "public_redistribution_permitted": True,
                    "parents": [
                        {"node_id": "left", "license_class": "MIT", "public_redistribution_permitted": True, "parents": [dict(shared_leaf)]},
                        {"node_id": "right", "license_class": "MIT", "public_redistribution_permitted": True, "parents": [dict(shared_leaf)]},
                    ],
                }
            ],
        }
        self.assertTrue(cs.evaluate_publication_permission(prov_diamond)["permitted"])

        # 7. Conflicting metadata for same node_id across DAG branches -> DENY!
        prov_conflict = copy.deepcopy(prov_diamond)
        prov_conflict["nodes"][0]["parents"][1]["parents"][0]["license_class"] = "MIT"
        res_conf = cs.evaluate_publication_permission(prov_conflict)
        self.assertFalse(res_conf["permitted"])
        self.assertTrue(any("conflicting source identity" in r.lower() for r in res_conf["reasons"]))

        # 8. All denied provenances emit 0 public rows, 0 counts, 0 statuses in build_public_projection,
        #    and Draft 2020-12 rejects unknown provenance fields!
        for idx, bad_prov in enumerate((prov_nested_nodes, prov_root_upstream, prov_root_flag)):
            rec = _make_base_claim(claim_id=f"CLM-R01-02-BAD-{idx}", provenance=bad_prov)
            self.assertFalse(rec["publication_permission"]["permitted"])
            proj = cs.build_public_projection(
                release_generation="gen-r01-02",
                registry_sha256="2ef08257efff6a6a9af9243cf647ee96d80984432de60bb86d1c794a0878fc79",
                records=[rec],
            )
            self.assertEqual(proj["public_rows"], [])
            self.assertEqual(proj["required_applicable_denominator"], 0)
            self.assertEqual(proj["what_is_still_unresolved"], [])
            if idx in (0, 1):
                self.assertGreater(len(list(v2020.iter_errors(rec))), 0)

        # 9. Review-hardening regressions: forbidden private key even when None, conflicting parents for same node_id
        prov_priv_none = _make_public_provenance("root_pub")
        prov_priv_none["nodes"][0]["private_sha256"] = None
        res_priv_none = cs.evaluate_publication_permission(prov_priv_none)
        self.assertFalse(res_priv_none["permitted"])

        prov_conf_edges = {
            "rights_status": "permitted_public",
            "independent_public_reproducibility_verified": True,
            "nodes": [
                {
                    "node_id": "dup_id",
                    "license_class": "CC-BY-4.0",
                    "public_redistribution_permitted": True,
                    "parents": [{"node_id": "pA", "license_class": "CC-BY-4.0", "public_redistribution_permitted": True}],
                },
                {
                    "node_id": "dup_id",
                    "license_class": "CC-BY-4.0",
                    "public_redistribution_permitted": True,
                    "parents": [{"node_id": "pB", "license_class": "CC-BY-4.0", "public_redistribution_permitted": True}],
                },
            ],
        }
        res_conf_edges = cs.evaluate_publication_permission(prov_conf_edges)
        self.assertFalse(res_conf_edges["permitted"])
        self.assertTrue(any("conflicting source identity" in r.lower() for r in res_conf_edges["reasons"]))

    def test_astra_r01_04_stage1_relative_default_output_path(self) -> None:
        self.assertEqual(
            r1.DEFAULT_OUTPUT_PATH,
            Path(r1.__file__).resolve().parent / "stage1_reconciliation_snapshot.json",
        )
        src_text = (SCRIPTS_DIR / "reconcile_stage1_post_audit.py").read_text(encoding="utf-8")
        self.assertNotIn("/tmp/openislet_checks_v1_staging/stage1_reconciliation_snapshot.json", src_text)

    def test_astra_r01_05_single_closed_canonical_subject_schema(self) -> None:
        import jsonschema

        v2020 = jsonschema.Draft202012Validator(cs.CLAIM_RECORD_JSON_SCHEMA_V1)
        base = _make_base_claim()

        # 1. Unknown subject field rejected by Draft 2020-12, validate_claim_record, compute_run_key, and validate_subject_binding
        bad_extra = copy.deepcopy(base)
        bad_extra["subject"]["rogue_subject_alias"] = "Open-S"
        self.assertGreater(len(list(v2020.iter_errors(bad_extra))), 0)
        self.assertFalse(cs.validate_claim_record(bad_extra)["valid"])
        with self.assertRaises(ValueError):
            cs.compute_run_key(bad_extra["subject"], bad_extra["inputs"])
        self.assertFalse(cs.validate_subject_binding(bad_extra["subject"], base["subject"])["valid_binding"])

        # 2. Mismatched product_variant_id changes run_key AND is refused by validate_subject_binding
        s_v1 = {
            "subject_type": "product_revision",
            "subject_id": "Design-A",
            "product_id": "A",
            "product_variant_id": "ISLET1_DESIGN_A_V080_REF",
        }
        s_v2 = {
            "subject_type": "product_revision",
            "subject_id": "Design-A",
            "product_id": "A",
            "product_variant_id": "ISLET1_DESIGN_A_V090_TBP_CANDIDATE",
        }
        self.assertNotEqual(cs.compute_run_key(s_v1, base["inputs"]), cs.compute_run_key(s_v2, base["inputs"]))
        b_pv = cs.validate_subject_binding(s_v1, s_v2)
        self.assertFalse(b_pv["valid_binding"])
        self.assertTrue(any("PRODUCT_VARIANT_ID_MISMATCH" in r for r in b_pv["reasons"]))

        # 3. Typed state `unresolved` vs `inapplicable` route_id -> distinct run_key AND refused binding
        s_unres = {
            "subject_type": "arm_route",
            "subject_id": "Open-S",
            "product_id": "D-Open-v2",
            "route_id": cs.make_typed_optional(None, "unresolved"),
        }
        s_inapp = {
            "subject_type": "arm_route",
            "subject_id": "Open-S",
            "product_id": "D-Open-v2",
            "route_id": cs.make_typed_optional(None, "inapplicable"),
        }
        self.assertNotEqual(cs.compute_run_key(s_unres, base["inputs"]), cs.compute_run_key(s_inapp, base["inputs"]))
        self.assertFalse(cs.validate_subject_binding(s_unres, s_inapp)["valid_binding"])

        # 4. null vs D-Open-v2 track2_v2_arm_id -> refused EVEN when subject_id & product_id match!
        s_null = {"subject_type": "product_revision", "subject_id": "Open-S", "product_id": "D-Open-v2", "track2_v2_arm_id": None}
        s_dopen = {"subject_type": "product_revision", "subject_id": "Open-S", "product_id": "D-Open-v2", "track2_v2_arm_id": "D-Open-v2"}
        self.assertFalse(cs.validate_subject_binding(s_null, s_dopen)["valid_binding"])
        self.assertFalse(cs.validate_subject_binding(s_dopen, s_null)["valid_binding"])

        # 5. Changed child_subject_ids -> distinct run_key AND refused binding
        s_c1 = {"subject_type": "design_family", "subject_id": "Track2-Open", "child_subject_ids": ["Open-S", "Open-N"]}
        s_c2 = {"subject_type": "design_family", "subject_id": "Track2-Open", "child_subject_ids": ["Open-S", "Open-C"]}
        self.assertNotEqual(cs.compute_run_key(s_c1, base["inputs"]), cs.compute_run_key(s_c2, base["inputs"]))
        self.assertFalse(cs.validate_subject_binding(s_c1, s_c2)["valid_binding"])

        # 6. Review-hardening regressions: parent==child, ambiguous alias as product_id, invalid registry combos
        with self.assertRaises(ValueError):
            cs.canonicalize_subject_for_hash(
                {
                    "subject_type": "product_revision",
                    "subject_id": "X",
                    "parent_subject_id": "SAME_NODE",
                    "child_subject_ids": ["SAME_NODE"],
                }
            )
        with self.assertRaises(ValueError):
            cs.canonicalize_subject_for_hash(
                {
                    "subject_type": "product_revision",
                    "subject_id": "Open-M:ISLET1_OPEN_MATCH_V1",
                    "product_id": "ISLET1_OPEN_MATCH_V1",
                    "track2_v2_arm_id": "D-Open-v2",
                }
            )
        with self.assertRaises(ValueError):
            cs.canonicalize_subject_for_hash(
                {
                    "subject_type": "product_revision",
                    "subject_id": "Open-S:ISLET1_OPEN_DOPEN_V1",
                    "product_id": "ISLET1_OPEN_DOPEN_V1",
                    "track2_v2_arm_id": "D-Open-v2",
                }
            )
        with self.assertRaises(ValueError):
            cs.canonicalize_subject_for_hash(
                {
                    "subject_type": "product_revision",
                    "subject_id": "Open-S:ambig",
                    "product_id": "Open-S",
                }
            )

    def test_astra_r01_06_lifecycle_threshold_and_input_staleness(self) -> None:
        # 13-pin exact_assertion claim
        pins_13 = {f"file_{i}.json": f"{i:064x}" for i in range(1, 14)}
        base_13 = _make_base_claim(
            claim_id="CLM-R01-06-PINS-13",
            inputs={
                "raw_source_digests": dict(pins_13),
                "consumed_fields": {"source_pin_count": 13, "all_source_pins_match_disk": True},
                "units": {"source_pin_count": "files"},
                "coordinate_convention": "sha256",
                "ordered_relationships": sorted(pins_13.keys()),
                "multiplicity": 13,
                "input_schema_version": cs.SCHEMA_VERSION,
                "reference_snapshots": {},
                "code_and_runtime": {"checker": "test"},
                "model_and_stochastic_settings": {"deterministic": True},
            },
            assessment_spec={
                "rule_id": "RULE-PINS",
                "rule_version": "1.0.0",
                "threshold_spec": {"expected_pin_count": 13, "required_matched_fraction": 1.0},
                "applicability_spec": {},
                "calibration_spec": {"type": "exact"},
            },
            evidence_payload={
                "payload_type": "exact_assertion",
                "assertion_kind": "digest_pin_match",
                "specification_ref": "blueprint_spec_registry.json",
                "checked_object_count": 13,
                "matched_count": 13,
                "contradiction_count": 0,
                "expected_summary": {"expected_pin_count": 13},
                "observed_summary": {"matched_count": 13},
                "digests_verified": dict(pins_13),
                "biological_product_behavior_established": False,
                "release_authorizing": False,
            },
        )
        self.assertTrue(cs.validate_claim_record(base_13, require_evidence_payload=True)["valid"])

        # Changing expected_pin_count 13 -> 14 via reconcile_claim_lifecycle without compatible receipt
        # MUST mark stale_assessment_changed + unresolved and preserve superseded_assessment!
        spec_14 = copy.deepcopy(base_13["assessment_spec"])
        spec_14["threshold_spec"]["expected_pin_count"] = 14
        after_thresh = cs.reconcile_claim_lifecycle(base_13, new_assessment_spec=spec_14)
        self.assertEqual(after_thresh["state"]["freshness"], "stale_assessment_changed")
        self.assertEqual(after_thresh["state"]["finding"], "unresolved")
        self.assertEqual(after_thresh["superseded_assessment"]["prior_assessment_key"], base_13["assessment_key"])
        self.assertTrue(cs.validate_claim_record(after_thresh, require_evidence_payload=True)["valid"])

        # Even if caller tries to pass new_finding="matches_spec" with the stale 13-pin receipt -> still stale/unresolved!
        after_thresh_forced = cs.reconcile_claim_lifecycle(
            base_13, new_assessment_spec=spec_14, new_execution="completed", new_finding="matches_spec"
        )
        self.assertEqual(after_thresh_forced["state"]["freshness"], "stale_assessment_changed")
        self.assertEqual(after_thresh_forced["state"]["finding"], "unresolved")

        # Changing inputs.multiplicity 1 -> 99 without a new run receipt (or reusing verbatim old payload!) -> stale!
        inp_99 = copy.deepcopy(base_13["inputs"])
        inp_99["multiplicity"] = 99
        after_inp = cs.reconcile_claim_lifecycle(base_13, new_inputs=inp_99)
        self.assertEqual(after_inp["state"]["freshness"], "stale_input_changed")
        self.assertEqual(after_inp["state"]["finding"], "unresolved")
        self.assertEqual(after_inp["superseded_assessment"]["prior_run_key"], base_13["run_key"])
        self.assertTrue(cs.validate_claim_record(after_inp, require_evidence_payload=True)["valid"])

        after_inp_reused = cs.reconcile_claim_lifecycle(
            base_13,
            new_inputs=inp_99,
            new_execution="completed",
            new_finding="matches_spec",
            new_evidence_payload=copy.deepcopy(base_13["evidence_payload"]),
        )
        self.assertEqual(after_inp_reused["state"]["freshness"], "stale_input_changed")
        self.assertEqual(after_inp_reused["state"]["finding"], "unresolved")

        # Changing rule_version + custom threshold flag + passing matches_spec WITHOUT new receipt -> stale!
        spec_v2 = copy.deepcopy(base_13["assessment_spec"])
        spec_v2["rule_version"] = "2.0.0"
        spec_v2["threshold_spec"]["strict_extra_gate"] = True
        after_v2 = cs.reconcile_claim_lifecycle(
            base_13,
            new_assessment_spec=spec_v2,
            new_execution="completed",
            new_finding="matches_spec",
        )
        self.assertEqual(after_v2["state"]["freshness"], "stale_assessment_changed")
        self.assertEqual(after_v2["state"]["finding"], "unresolved")

        # Reconciling a previously DENIED_NON_PUBLIC_ALLOWLIST_SOURCE record without allowlist MUST NOT flip permitted=True!
        denied_rec = copy.deepcopy(base_13)
        denied_rec["publication_permission"] = {
            "permitted": False,
            "status": "DENIED_NON_PUBLIC_ALLOWLIST_SOURCE",
            "reasons": ["outside allowlist"],
            "restricted_node_ids": ["NON_PUBLIC_SOURCE:CLAUDE.md"],
            "withdrawn_node_ids": [],
            "text_lint_hits": [],
        }
        reconciled_denied = cs.reconcile_claim_lifecycle(denied_rec)
        self.assertFalse(reconciled_denied["publication_permission"]["permitted"])
        self.assertEqual(reconciled_denied["publication_permission"]["status"], "DENIED_NON_PUBLIC_ALLOWLIST_SOURCE")

    def test_astra_r01_07_strict_discharge_disposition_at_import_and_projection(self) -> None:
        # 1. DISCHARGED_BY_LINKED_DISPOSITION with empty linked_dispositions -> rejected at import AND projection!
        bad_no_disp = _make_base_claim(claim_id="CLM-R01-07-NO-DISP")
        bad_no_disp["open_adverse_findings"] = [
            {
                "finding_id": "FND-001",
                "finding": "hold",
                "origin_run_key": bad_no_disp["run_key"],
                "origin_assessment_key": bad_no_disp["assessment_key"],
                "status": "DISCHARGED_BY_LINKED_DISPOSITION",
                "disposition_id": "DISP-MISSING",
            }
        ]
        bad_no_disp["linked_dispositions"] = []
        v1 = cs.validate_claim_record(bad_no_disp)
        self.assertFalse(v1["valid"])
        self.assertTrue(any("MISSING_LINKED_DISPOSITION" in e for e in v1["errors"]))
        with self.assertRaises(ValueError):
            cs.build_public_projection(
                release_generation="gen-r01-07",
                registry_sha256="2ef08257efff6a6a9af9243cf647ee96d80984432de60bb86d1c794a0878fc79",
                records=[bad_no_disp],
            )

        # 2. Orphan LinkedDisposition targeting nonexistent finding_id -> rejected!
        bad_orphan = _make_base_claim(claim_id="CLM-R01-07-ORPHAN")
        bad_orphan["linked_dispositions"] = [
            {
                "disposition_id": "DISP-ORPHAN",
                "target_finding_id": "FND-NONEXISTENT",
                "reviewer": "Reviewer",
                "decision_id": "DEC-900",
                "rationale": "Orphan",
                "supporting_evidence_ref": "ref.json",
                "disposition_action": "resolved_with_evidence",
            }
        ]
        v2 = cs.validate_claim_record(bad_orphan)
        self.assertFalse(v2["valid"])
        self.assertTrue(any("ORPHAN_LINKED_DISPOSITION" in e for e in v2["errors"]))

        # 3. Conflicting target_origin_run_key -> rejected!
        bad_origin = copy.deepcopy(bad_no_disp)
        bad_origin["linked_dispositions"] = [
            {
                "disposition_id": "DISP-MISSING",
                "target_finding_id": "FND-001",
                "target_origin_run_key": "0" * 64,
                "target_origin_assessment_key": bad_origin["assessment_key"],
                "reviewer": "Reviewer",
                "decision_id": "DEC-901",
                "rationale": "Mismatched origin key",
                "supporting_evidence_ref": "ref.json",
                "disposition_action": "resolved_with_evidence",
            }
        ]
        v3 = cs.validate_claim_record(bad_origin)
        self.assertFalse(v3["valid"])
        self.assertTrue(any("ORIGIN_RUN_KEY_MISMATCH" in e for e in v3["errors"]))

        # 4. Discharged finding with LinkedDisposition omitting target_origin_run_key/assessment_key -> rejected by BOTH Draft 2020-12 & Python!
        import jsonschema

        bad_missing_keys = copy.deepcopy(bad_no_disp)
        bad_missing_keys["linked_dispositions"] = [
            {
                "disposition_id": "DISP-MISSING",
                "target_finding_id": "FND-001",
                "reviewer": "Reviewer",
                "decision_id": "DEC-902",
                "rationale": "Omitted historical origin keys",
                "supporting_evidence_ref": "ref.json",
                "disposition_action": "resolved_with_evidence",
            }
        ]
        v4 = cs.validate_claim_record(bad_missing_keys)
        self.assertFalse(v4["valid"])
        self.assertTrue(any("LINKED_DISPOSITION_MISSING_OR_INVALID_TARGET_ORIGIN_RUN_KEY" in e for e in v4["errors"]))
        v2020 = jsonschema.Draft202012Validator(cs.CLAIM_RECORD_JSON_SCHEMA_V1)
        self.assertGreater(len(list(v2020.iter_errors(bad_missing_keys))), 0)

    def test_astra_r01_08_exact_assertion_internal_receipt_consistency(self) -> None:
        pins = {f"p{i}.json": f"{i:064x}" for i in range(1, 14)}
        good = _make_base_claim(
            claim_id="CLM-R01-08-EXACT",
            inputs={
                "raw_source_digests": dict(pins),
                "consumed_fields": {"source_pin_count": 13, "all_source_pins_match_disk": True},
                "units": {},
                "coordinate_convention": "sha256",
                "ordered_relationships": sorted(pins.keys()),
                "multiplicity": 13,
                "input_schema_version": cs.SCHEMA_VERSION,
                "reference_snapshots": {},
                "code_and_runtime": {"checker": "test"},
                "model_and_stochastic_settings": {"deterministic": True},
            },
            assessment_spec={
                "rule_id": "RULE-PINS",
                "rule_version": "1.0.0",
                "threshold_spec": {"expected_pin_count": 13},
                "applicability_spec": {},
                "calibration_spec": {"type": "exact"},
            },
            evidence_payload={
                "payload_type": "exact_assertion",
                "assertion_kind": "digest_pin_match",
                "specification_ref": "blueprint_spec_registry.json",
                "checked_object_count": 13,
                "matched_count": 13,
                "contradiction_count": 0,
                "expected_summary": {"expected_pin_count": 13},
                "observed_summary": {"matched_count": 13},
                "digests_verified": dict(pins),
                "biological_product_behavior_established": False,
                "release_authorizing": False,
            },
        )
        self.assertTrue(cs.validate_claim_record(good, require_evidence_payload=True)["valid"])

        # 1. Clearing digests_verified -> rejected!
        bad_empty_digs = copy.deepcopy(good)
        bad_empty_digs["evidence_payload"]["digests_verified"] = {}
        self.assertFalse(cs.validate_claim_record(bad_empty_digs, require_evidence_payload=True)["valid"])

        # 2. Setting observed_summary.matched_count = 0 while matched_count = 13 -> rejected!
        bad_obs = copy.deepcopy(good)
        bad_obs["evidence_payload"]["observed_summary"]["matched_count"] = 0
        v_obs = cs.validate_claim_record(bad_obs, require_evidence_payload=True)
        self.assertFalse(v_obs["valid"])
        self.assertTrue(any("EXACT_ASSERTION_OBSERVED_SUMMARY_MATCHED_COUNT_MISMATCH" in e for e in v_obs["errors"]))

        # 3. Setting threshold_spec.expected_pin_count = 14 with only 13 matches -> rejected!
        bad_thresh = copy.deepcopy(good)
        bad_thresh["assessment_spec"]["threshold_spec"]["expected_pin_count"] = 14
        bad_thresh["assessment_key"] = cs.compute_assessment_key(
            bad_thresh["run_key"], bad_thresh["claim_id"], bad_thresh["assessment_spec"]
        )
        v_th = cs.validate_claim_record(bad_thresh, require_evidence_payload=True)
        self.assertFalse(v_th["valid"])
        self.assertTrue(any("EXPECTED_PIN_COUNT_NOT_MET" in e for e in v_th["errors"]))

        # 4. 13 bogus unbound keys in digests_verified -> rejected!
        bad_bogus_keys = copy.deepcopy(good)
        bad_bogus_keys["evidence_payload"]["digests_verified"] = {f"fake_{i}.json": "f" * 64 for i in range(13)}
        v_bk = cs.validate_claim_record(bad_bogus_keys, require_evidence_payload=True)
        self.assertFalse(v_bk["valid"])
        self.assertTrue(any("EXACT_ASSERTION_UNBOUND_DIGEST_KEY" in e for e in v_bk["errors"]))

        # 5. Bogus string observed_summary on structured assertion kind -> rejected!
        bad_obs_str = copy.deepcopy(good)
        bad_obs_str["evidence_payload"]["observed_summary"] = "0 matched"
        v_os = cs.validate_claim_record(bad_obs_str, require_evidence_payload=True)
        self.assertFalse(v_os["valid"])
        self.assertTrue(any("EXACT_ASSERTION_OBSERVED_SUMMARY_MUST_BE_OBJECT" in e for e in v_os["errors"]))

        # 6. Contradiction with empty mismatched_items or mismatched length != contradiction_count -> rejected!
        bad_contra = copy.deepcopy(good)
        bad_contra["state"]["finding"] = "contradicts_spec"
        bad_contra["evidence_payload"]["assertion_kind"] = "specification_contradiction"
        bad_contra["evidence_payload"]["checked_object_count"] = 3
        bad_contra["evidence_payload"]["matched_count"] = 2
        bad_contra["evidence_payload"]["contradiction_count"] = 1
        bad_contra["evidence_payload"]["observed_summary"] = {"matched_count": 2, "contradiction_count": 1}
        bad_contra["evidence_payload"]["mismatched_items"] = ["reason_1", "reason_2"]
        del bad_contra["evidence_payload"]["digests_verified"]
        v_mc = cs.validate_claim_record(bad_contra, require_evidence_payload=True)
        self.assertFalse(v_mc["valid"])
        self.assertTrue(any("MISMATCHED_ITEMS_VS_COUNT_MISMATCH" in e for e in v_mc["errors"]))

    def test_astra_r01_09_kinetic_trace_open_tail_indeterminate_mean(self) -> None:
        # Dense cadence sampling of open-tail trace (0,1.0) -> (1,0.30) -> (2,0.09) -> (15,0.09)
        # passes active cadence and withholds clearance for open residual 0.09 (HOLD_DEC134_INDETERMINATE_TAIL)!
        dense_open_ts = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0]
        dense_open_vs = [1.0, 0.65, 0.30, 0.195, 0.09, 0.09, 0.09, 0.09, 0.09, 0.09, 0.09, 0.09, 0.09, 0.09, 0.09, 0.09, 0.09, 0.09, 0.09, 0.09, 0.09]
        res = cs.evaluate_kinetic_trace_claim(
            times_min=dense_open_ts,
            values=dense_open_vs,
            tail_closure_tolerance=0.05,
        )
        self.assertEqual(res["finding"], "unresolved")
        self.assertEqual(res["execution"], "censored")
        self.assertEqual(res["reason_code"], "HOLD_DEC134_INDETERMINATE_TAIL")
        self.assertIsNone(res["mean_transit_min"])
        self.assertEqual(res["mean_transit_status"], "unresolved_open_tail")
        self.assertAlmostEqual(res["residual_fraction_at_end"], 0.09, places=6)
        self.assertAlmostEqual(res["trapezoidal_interpolated_transit_estimate_min"], 2.015, places=3)
        self.assertLessEqual(res["observed_lower_bound_transit_min"], res["trapezoidal_interpolated_transit_estimate_min"])

        # justified_tail_upper_bound_min MUST be refused on measured_trace!
        refused_extrap = cs.evaluate_kinetic_trace_claim(
            times_min=dense_open_ts,
            values=dense_open_vs,
            trace_source="measured_trace",
            justified_tail_upper_bound_min=0.01,
        )
        self.assertEqual(refused_extrap["execution"], "invalid_input")
        self.assertEqual(refused_extrap["finding"], "no_verdict_refused")
        self.assertEqual(refused_extrap["reason_code"], "MODEL_TAIL_EXTRAPOLATION_FORBIDDEN_ON_MEASURED_TRACE")

        # An observed definite breach (t50_lo > t50_max_min) MUST still return outside_bound even when tail is open or right-censored!
        breach = cs.evaluate_kinetic_trace_claim(
            times_min=[0.0, 5.5, 6.0, 10.0, 15.0],
            values=[1.0, 0.55, 0.5, 0.09, 0.09],
            t50_max_min=5.0,
            tail_closure_tolerance=0.05,
        )
        self.assertEqual(breach["finding"], "outside_bound")
        self.assertIsNone(breach["mean_transit_min"])

        censored_breach = cs.evaluate_kinetic_trace_claim(
            times_min=[0.0, 5.0, 6.0, 15.0],
            values=[1.0, 0.6, 0.5, 0.25],
            t50_max_min=4.5,
        )
        self.assertEqual(censored_breach["finding"], "outside_bound")
        self.assertEqual(censored_breach["reason_code"], "RIGHT_CENSORED_WITH_OBSERVED_T50_BREACH")
        self.assertIsNone(censored_breach["mean_transit_min"])

        # Large analytical tail upper bound keeps point mean_transit_min=None while certifying rigorous monotone interval [L, U + tail_ub]!
        bounded_wide = cs.evaluate_kinetic_trace_claim(
            times_min=[0.0, 1.0, 2.0, 15.0],
            values=[1.0, 0.30, 0.09, 0.09],
            justified_tail_upper_bound_min=2.0,
            trace_source="synthetic_model_spectral_reference",
        )
        self.assertEqual(bounded_wide["finding"], "inside_bound")
        self.assertIsNone(bounded_wide["mean_transit_min"])
        self.assertAlmostEqual(bounded_wide["observed_lower_bound_transit_min"], 1.56, places=3)
        self.assertAlmostEqual(bounded_wide["trapezoidal_interpolated_transit_estimate_min"], 2.015, places=3)
        self.assertAlmostEqual(bounded_wide["mean_transit_upper_bound_min"], 4.47, places=3)
        self.assertEqual(bounded_wide["mean_transit_interval_min"], [1.56, 4.47])

    def test_astra_r01_10_strict_retrospective_adjudicator_eligibility(self) -> None:
        # Exact Astra repros: None or incomplete records MUST NEVER grant independent_win_permitted=True!
        r_none = cs.adjudicate_retrospective_evidence_record(
            {"case_id": "C", "known_before_outcome": True, "used_in_rule_or_model_development": None}
        )
        self.assertFalse(r_none["independent_win_permitted"])
        self.assertFalse(r_none["eligible_for_out_of_sample_scoring"])

        r_sparse = cs.adjudicate_retrospective_evidence_record(
            {"case_id": "C", "known_before_outcome": True, "used_in_rule_or_model_development": False}
        )
        self.assertFalse(r_sparse["independent_win_permitted"])

        full_valid = {
            "case_id": "PROSP-001",
            "cohort_id": "COHORT-001",
            "cohort_overlap_checked": True,
            "is_duplicate_or_overlapping_cohort": False,
            "used_in_rule_or_model_development": False,
            "conflates_unit_denominator_with_patient_rate": False,
            "cross_product_or_cross_regimen_pooling": False,
            "non_islet_or_wrong_species_context": False,
            "exposure_unknown": False,
            "known_before_outcome": True,
            "independent_blind_adjudication_verified": True,
            "endpoint_status": "verified_primary",
        }
        self.assertTrue(cs.adjudicate_retrospective_evidence_record(full_valid)["independent_win_permitted"])

        # Removing ANY single mandatory eligibility field fails closed!
        for omit_key in (
            "cohort_id",
            "cohort_overlap_checked",
            "is_duplicate_or_overlapping_cohort",
            "used_in_rule_or_model_development",
            "conflates_unit_denominator_with_patient_rate",
            "cross_product_or_cross_regimen_pooling",
            "non_islet_or_wrong_species_context",
            "exposure_unknown",
            "known_before_outcome",
            "independent_blind_adjudication_verified",
            "endpoint_status",
        ):
            mut = copy.deepcopy(full_valid)
            del mut[omit_key]
            res = cs.adjudicate_retrospective_evidence_record(mut)
            self.assertFalse(res["independent_win_permitted"], f"Omitting {omit_key} must fail closed!")

    def test_astra_r01_11_12_13_14_p0_edge_case_hardening(self) -> None:
        # ASTRA-R01-11 (P0-1): scalar strings / empty / malformed declared_components refused BEFORE compatibility checks
        base_entry = {
            "product_id": "O-Null-v2",
            "product_revision": "track2_v2",
            "route_id": "R2-Open",
            "assembly_id": "ASM-01",
            "evidence_population_id": "POP-ALLO",
            "component_hash_valid": True,
        }
        r_scalar = cs.check_p0_whole_product_consistency(
            "SCALAR-STR",
            [
                dict(base_entry, declared_components="OSH1_VTCN1"),
                dict(base_entry, declared_components="OSH1_IL1RN"),
            ],
        )
        self.assertFalse(r_scalar["coherent"])
        self.assertEqual(r_scalar["finding"], "no_verdict_refused")
        self.assertTrue(any("INVALID_DECLARED_COMPONENTS" in c for c in r_scalar["conflicts"]))

        r_empty = cs.check_p0_whole_product_consistency(
            "EMPTY-COMPS",
            [dict(base_entry, declared_components=[]), dict(base_entry, declared_components=["OSH1_Switch1"])],
        )
        self.assertFalse(r_empty["coherent"])
        self.assertEqual(r_empty["finding"], "no_verdict_refused")

        # ASTRA-R01-12 (P0-2): missing supported_options or undocumented [] -> unresolved, NEVER contradicts_spec!
        r_miss_opts = cs.check_p0_cross_obligation_feasibility(
            [{"obligation_id": "O1", "authoritative_complete": True}]
        )
        self.assertEqual(r_miss_opts["finding"], "unresolved")
        self.assertEqual(r_miss_opts["reason_code"], "INCOMPLETE_OBLIGATION_SET")
        self.assertEqual(r_miss_opts["incomplete_obligations"], ["O1"])

        r_undoc_empty = cs.check_p0_cross_obligation_feasibility(
            [{"obligation_id": "O1", "authoritative_complete": True, "supported_options": []}]
        )
        self.assertEqual(r_undoc_empty["finding"], "unresolved")
        self.assertEqual(r_undoc_empty["reason_code"], "INCOMPLETE_OBLIGATION_SET")
        self.assertEqual(r_undoc_empty["incomplete_obligations"], ["O1"])

        r_doc_empty = cs.check_p0_cross_obligation_feasibility(
            [
                {
                    "obligation_id": "O1",
                    "authoritative_complete": True,
                    "supported_options": [],
                    "explicit_empty_feasible_set_documented": True,
                }
            ]
        )
        self.assertEqual(r_doc_empty["finding"], "contradicts_spec")
        self.assertEqual(r_doc_empty["reason_code"], "EXPLICIT_EMPTY_FEASIBLE_SET")

        # ASTRA-R01-13 (P0-3): broad scope omitting loci fields refused; unsupported scope rejected;
        # requires matching scoped_evidence_identities
        broad_missing_loci = cs.check_p0_genome_integrity_scope_honesty(
            {
                "claimed_scope": "whole_product",
                "evidence_basis": [
                    "observed_phased_diploid_wgs",
                    "observed_karyotype_or_ogm_structural_qc",
                    "observed_copy_number_and_junction_qc",
                ],
                "same_product_revision_observed": True,
                "complete_locus_mapping": True,
            }
        )
        self.assertTrue(broad_missing_loci["claim_rejected"])
        self.assertEqual(broad_missing_loci["finding"], "no_verdict_refused")
        self.assertEqual(broad_missing_loci["loci_edited_total_status"], "absent")
        self.assertEqual(broad_missing_loci["loci_assessed_status"], "absent")

        broad_unsupported_scope = cs.check_p0_genome_integrity_scope_honesty(
            {
                "claimed_scope": "whole_product_genome_integrity_verified",
                "evidence_basis": [
                    "observed_phased_diploid_wgs",
                    "observed_karyotype_or_ogm_structural_qc",
                    "observed_copy_number_and_junction_qc",
                ],
                "same_product_revision_observed": True,
                "complete_locus_mapping": True,
                "loci_edited_total": 2,
                "loci_assessed": ["OSH-1", "OSH-2"],
            }
        )
        self.assertTrue(broad_unsupported_scope["claim_rejected"])
        self.assertTrue(any("UNSUPPORTED_CLAIMED_SCOPE" in r for r in broad_unsupported_scope["rejection_reasons"]))

        broad_valid = cs.check_p0_genome_integrity_scope_honesty(
            {
                "claimed_scope": "whole_product",
                "evidence_basis": [
                    "observed_phased_diploid_wgs",
                    "observed_karyotype_or_ogm_structural_qc",
                    "observed_copy_number_and_junction_qc",
                ],
                "same_product_revision_observed": True,
                "complete_locus_mapping": True,
                "target_product_id": "D-Open-v2",
                "target_product_revision": "track2_v2",
                "loci_edited_total": 2,
                "loci_assessed": ["OSH-1", "OSH-2"],
                "scoped_evidence_identities": {
                    "observed_phased_diploid_wgs": {
                        "evidence_id": "WGS-001",
                        "product_id": "D-Open-v2",
                        "product_revision": "track2_v2",
                        "loci_covered": ["OSH-1", "OSH-2"],
                    },
                    "observed_karyotype_or_ogm_structural_qc": {
                        "evidence_id": "OGM-001",
                        "product_id": "D-Open-v2",
                        "product_revision": "track2_v2",
                        "loci_covered": ["OSH-1", "OSH-2"],
                    },
                    "observed_copy_number_and_junction_qc": {
                        "evidence_id": "CNV-001",
                        "product_id": "D-Open-v2",
                        "product_revision": "track2_v2",
                        "loci_covered": ["OSH-1", "OSH-2"],
                    },
                },
            }
        )
        self.assertFalse(broad_valid["claim_rejected"], f"Expected valid broad scope: {broad_valid}")
        self.assertEqual(broad_valid["finding"], "matches_spec")

        broad_mismatch_id = {
            "claimed_scope": "whole_product",
            "evidence_basis": [
                "observed_phased_diploid_wgs",
                "observed_karyotype_or_ogm_structural_qc",
                "observed_copy_number_and_junction_qc",
            ],
            "same_product_revision_observed": True,
            "complete_locus_mapping": True,
            "target_product_id": "D-Open-v2",
            "target_product_revision": "track2_v2",
            "loci_edited_total": 2,
            "loci_assessed": ["OSH-1", "OSH-2"],
            "scoped_evidence_identities": {
                "observed_phased_diploid_wgs": {
                    "evidence_id": "WGS-001",
                    "product_id": "D-Open-v2",
                    "product_revision": "track2_v2",
                    "loci_covered": ["OSH-1", "OSH-2"],
                },
                "observed_karyotype_or_ogm_structural_qc": {
                    "evidence_id": "OGM-001",
                    "product_id": "D-Open-v2",
                    "product_revision": "WRONG_REV",
                    "loci_covered": ["OSH-1", "OSH-2"],
                },
                "observed_copy_number_and_junction_qc": {
                    "evidence_id": "CNV-001",
                    "product_id": "D-Open-v2",
                    "product_revision": "track2_v2",
                    "loci_covered": ["OSH-1"],
                },
            },
        }
        self.assertTrue(cs.check_p0_genome_integrity_scope_honesty(broad_mismatch_id)["claim_rejected"])

        # ASTRA-R01-14 (P0-4): singleton disjoint [A] and [B] with no populations -> no_declared_common_node=True,
        # independence_credit_permitted=False, finding="unresolved"!
        r_p04 = cs.check_p0_safeguard_independence_graph(
            [
                {"safeguard_id": "SG-A", "critical_dependencies": ["A"]},
                {"safeguard_id": "SG-B", "critical_dependencies": ["B"]},
            ]
        )
        self.assertTrue(r_p04["no_declared_common_node"])
        self.assertFalse(r_p04["independence_credit_permitted"])
        self.assertEqual(r_p04["finding"], "unresolved")

    def test_astra_r01_17_strict_export_bundle_and_joint_wrong_counts(self) -> None:
        rec = _make_base_claim(claim_id="CLM-R01-17-EXPORT")
        proj = cs.build_public_projection(
            release_generation="gen-r01-17",
            registry_sha256="2ef08257efff6a6a9af9243cf647ee96d80984432de60bb86d1c794a0878fc79",
            records=[rec],
        )
        odds = {"core_3_modular_pct": 54.1163}
        good_v = _make_canonical_surface_view(proj, odds, studies=642, ceg_studies=1259)

        # 1. Partial connector view missing required fields -> rejected!
        partial_conn = {
            "release_generation": proj["release_generation"],
            "registry_sha256": proj["registry_sha256"],
            "projection_sha256": proj["projection_sha256"],
        }
        rej_part = cs.validate_public_export_bundle(
            projection=proj,
            odds_payload_before=odds,
            odds_payload_after=odds,
            page_view=good_v,
            connector_view=partial_conn,
            last_coherent_generation="gen-prev",
        )
        self.assertFalse(rej_part["publication_accepted"])
        self.assertTrue(any("MISSING_REQUIRED_KEYS_IN_CONNECTOR_VIEW" in r for r in rej_part["reasons"]))

        # 2. release_authorizing=True -> rejected!
        auth_v = copy.deepcopy(good_v)
        auth_v["release_authorizing"] = True
        rej_auth = cs.validate_public_export_bundle(
            projection=proj,
            odds_payload_before=odds,
            odds_payload_after=odds,
            page_view=auth_v,
            connector_view=copy.deepcopy(auth_v),
            last_coherent_generation="gen-prev",
        )
        self.assertFalse(rej_auth["publication_accepted"])
        self.assertTrue(any("INVALID_RELEASE_AUTHORIZING_IN_" in r for r in rej_auth["reasons"]))

        # 3. Jointly wrong total_claims=99 AND studies=643 on BOTH page & connector -> rejected!
        joint_wrong = copy.deepcopy(good_v)
        joint_wrong["counts"]["total_claims"] = 99
        joint_wrong["studies"] = 643
        joint_wrong["counts"]["studies"] = 643
        rej_joint = cs.validate_public_export_bundle(
            projection=proj,
            odds_payload_before=odds,
            odds_payload_after=odds,
            page_view=joint_wrong,
            connector_view=copy.deepcopy(joint_wrong),
            last_coherent_generation="gen-prev",
            expected_studies=642,
            expected_ceg_studies=1259,
        )
        self.assertFalse(rej_joint["publication_accepted"])
        self.assertTrue(any("TOTAL_CLAIMS_VS_PROJECTION_MISMATCH_IN_" in r for r in rej_joint["reasons"]))
        self.assertTrue(any("EXPECTED_RING1_STUDIES_MISMATCH_IN_" in r for r in rej_joint["reasons"]))

        # 4. Per-claim tampered display_prose OR stripped missing fields on page_claims -> rejected!
        bad_claim_card = [
            {
                "claim_id": rec["claim_id"],
                "state": rec["state"],
                "claim_statement": rec["claim_statement"],
                "display_prose": "TAMPERED PROSE THAT DOES NOT MATCH CANONICAL",
                "evidence_type": rec["evidence_type"],
                "run_key": rec["run_key"],
                "assessment_key": rec["assessment_key"],
                "subject_id": rec["subject"]["subject_id"],
                "exclusions": rec["context"]["exclusions"],
            }
        ]
        rej_card = cs.validate_public_export_bundle(
            projection=proj,
            odds_payload_before=odds,
            odds_payload_after=odds,
            page_view=good_v,
            connector_view=copy.deepcopy(good_v),
            last_coherent_generation="gen-prev",
            expected_records=[rec],
            page_claims=bad_claim_card,
        )
        self.assertFalse(rej_card["publication_accepted"])
        self.assertTrue(any("CLAIM_DISPLAY_PROSE_MISMATCH_IN_PAGE_CLAIMS" in r for r in rej_card["reasons"]))

        stripped_card = [{"claim_id": rec["claim_id"], "state": rec["state"], "claim_statement": rec["claim_statement"]}]
        rej_strip = cs.validate_public_export_bundle(
            projection=proj,
            odds_payload_before=odds,
            odds_payload_after=odds,
            page_view=good_v,
            connector_view=copy.deepcopy(good_v),
            last_coherent_generation="gen-prev",
            expected_records=[rec],
            page_claims=stripped_card,
        )
        self.assertFalse(rej_strip["publication_accepted"])
        self.assertTrue(any("CLAIM_DISPLAY_PROSE_MISMATCH_IN_PAGE_CLAIMS" in r for r in rej_strip["reasons"]))
        self.assertTrue(any("CLAIM_SUBJECT_SCOPE_MISMATCH_IN_PAGE_CLAIMS" in r for r in rej_strip["reasons"]))
        self.assertTrue(any("CLAIM_EXCLUSIONS_MISMATCH_IN_PAGE_CLAIMS" in r for r in rej_strip["reasons"]))

        # 5. Review-hardening regressions for ASTRA-R01-10 (non-bool exposure_unknown) & ASTRA-R01-13 (malformed loci_covered)
        bad_retro = cs.adjudicate_retrospective_evidence_record(
            {
                "case_id": "C-NONBOOL",
                "cohort_id": "COH-1",
                "known_before_outcome": True,
                "used_in_rule_or_model_development": False,
                "exposure_unknown": "yes",
                "independent_blind_adjudication_verified": True,
                "cohort_overlap_checked": True,
                "is_duplicate_or_overlapping_cohort": False,
                "endpoint_status": "verified_primary",
            }
        )
        self.assertFalse(bad_retro["independent_win_permitted"])

        bad_p03_cov = cs.check_p0_genome_integrity_scope_honesty(
            {
                "claimed_scope": "whole_product",
                "evidence_basis": [
                    "observed_phased_diploid_wgs",
                    "observed_karyotype_or_ogm_structural_qc",
                    "observed_copy_number_and_junction_qc",
                ],
                "same_product_revision_observed": True,
                "complete_locus_mapping": True,
                "loci_edited_total": 2,
                "loci_assessed": ["OSH-1", "OSH-2"],
                "scoped_evidence_identities": {
                    k: {
                        "evidence_id": f"EV-{k}",
                        "product_id": "P1",
                        "product_revision": "v1",
                        "loci_covered": ["OSH-1", "OSH-2", "", 123],
                    }
                    for k in (
                        "observed_phased_diploid_wgs",
                        "observed_karyotype_or_ogm_structural_qc",
                        "observed_copy_number_and_junction_qc",
                    )
                },
            }
        )
        self.assertTrue(bad_p03_cov["claim_rejected"])
        self.assertTrue(any("MALFORMED_LOCI_COVERED_ENTRY" in r for r in bad_p03_cov["rejection_reasons"]))

    @unittest.skipIf(IS_PUBLIC_BUNDLE, "Stage-1 full-repo reconciler requires private working repository files excluded from public export bundle")
    def test_astra_r01_21_stage1_exact_gate48_and_gate52_hold_ids(self) -> None:
        snap = r1.build_stage1_reconciliation_snapshot()
        hold_ids = {h["hold_id"] for h in snap["open_holds"]}
        self.assertIn("HOLD-GATE48-OPENSWITCH2-G48-01-TO-09", hold_ids)
        self.assertIn("HOLD-GATE52-OPENN-ARMZ-INNATE-NK-MACROPHAGE", hold_ids)


class TestAstraRound02Remediations(unittest.TestCase):
    """Dedicated fail-closed regression proofs for Astra 6.3 Round-02 schema findings (ASTRA-R02-03..08)."""

    _cached_stage4: Optional[dict] = None
    _cached_allow: Optional[set] = None

    def _load_stage4_and_allowlist(self) -> tuple[dict, set]:
        if TestAstraRound02Remediations._cached_stage4 is None:
            import build_stage4_evidence_ledger as s4mod

            allow = cs.load_public_bundle_allowlist(r1.DEFAULT_OPENISLET_ROOT)
            s4_doc, _proj = s4mod.build_stage4_artifacts(
                openislet_root=r1.DEFAULT_OPENISLET_ROOT,
                website_root=r1.DEFAULT_WEBSITE_ROOT,
                stage1_snapshot_path=None,
            )
            TestAstraRound02Remediations._cached_stage4 = s4_doc
            TestAstraRound02Remediations._cached_allow = allow
        return (
            copy.deepcopy(TestAstraRound02Remediations._cached_stage4),
            set(TestAstraRound02Remediations._cached_allow or set()),
        )

    def test_astra_r02_03_provenance_node_id_and_nested_private_keys(self) -> None:
        import jsonschema

        s4_doc, allow = self._load_stage4_and_allowlist()
        rec0 = copy.deepcopy(s4_doc["claim_records"][0])
        v_strict = jsonschema.Draft202012Validator(cs.CLAIM_RECORD_JSON_SCHEMA_V1_STRICT)

        # Probe 1: provenance.nodes[0].node_id = "src:data/dossiers/29288549.json" with source_path absent -> DENIED!
        bad_node = copy.deepcopy(rec0)
        bad_node["provenance"]["nodes"][0]["node_id"] = "src:data/dossiers/29288549.json"
        bad_node["provenance"]["nodes"][0].pop("source_path", None)
        perm_node = cs.evaluate_publication_permission(
            bad_node["provenance"],
            public_text_fields=cs._extract_public_text_fields(bad_node),
            raw_source_digests=bad_node["inputs"]["raw_source_digests"],
            public_allowlist=allow,
            claim_record=bad_node,
        )
        self.assertFalse(perm_node["permitted"])
        self.assertEqual(perm_node["status"], "DENIED_NON_PUBLIC_ALLOWLIST_SOURCE")
        self.assertFalse(
            cs.validate_claim_record(bad_node, require_evidence_payload=True, public_allowlist=allow)["valid"]
        )

        # node_id vs source_path disagreement -> DENIED!
        bad_mismatch = copy.deepcopy(rec0)
        bad_mismatch["provenance"]["nodes"][0]["source_path"] = "manifest.json"
        perm_mm = cs.evaluate_publication_permission(
            bad_mismatch["provenance"],
            public_text_fields=cs._extract_public_text_fields(bad_mismatch),
            raw_source_digests=bad_mismatch["inputs"]["raw_source_digests"],
            public_allowlist=allow,
            claim_record=bad_mismatch,
        )
        self.assertFalse(perm_mm["permitted"])

        # Probe 2: evidence_payload.observed_summary.private_sha256 = "a"*64 (and None/""/False) -> REJECTED!
        for priv_key in cs.PROVENANCE_FORBIDDEN_PRIVATE_KEYS:
            for val in ("a" * 64, None, "", False):
                bad_priv = copy.deepcopy(rec0)
                bad_priv["evidence_payload"]["observed_summary"][priv_key] = val
                self.assertTrue(
                    len(list(v_strict.iter_errors(bad_priv))) > 0,
                    f"Draft 2020-12 strict schema must reject nested {priv_key}={val!r}",
                )
                v_py = cs.validate_claim_record(bad_priv, require_evidence_payload=True, public_allowlist=allow)
                self.assertFalse(v_py["valid"], f"validate_claim_record must reject nested {priv_key}={val!r}")
                perm_p = cs.evaluate_publication_permission(
                    bad_priv["provenance"],
                    public_text_fields=cs._extract_public_text_fields(bad_priv),
                    raw_source_digests=bad_priv["inputs"]["raw_source_digests"],
                    public_allowlist=allow,
                    claim_record=bad_priv,
                )
                self.assertFalse(perm_p["permitted"], f"evaluate_publication_permission must deny nested {priv_key}={val!r}")

    def test_astra_r02_04_substituted_pin_keys_forged_histogram_and_receipt_sha(self) -> None:
        s4_doc, allow = self._load_stage4_and_allowlist()

        # Probe 1: Swap pin 0 in claim_records[0].evidence_payload.digests_verified for manifest.json -> REJECTED!
        bad_pins = copy.deepcopy(s4_doc["claim_records"][0])
        digs = bad_pins["evidence_payload"]["digests_verified"]
        first_pin = next(iter(digs.keys()))
        del digs[first_pin]
        digs["manifest.json"] = bad_pins["inputs"]["raw_source_digests"]["manifest.json"]
        v_pins = cs.validate_claim_record(bad_pins, require_evidence_payload=True, public_allowlist=allow)
        self.assertFalse(v_pins["valid"])
        self.assertTrue(any("DIGEST_PIN_KEY_SET_MISMATCH" in e for e in v_pins["errors"]))

        # Probe 2: Shift forbidden 142->0 and required_base 92->234 on record 1 -> REJECTED!
        bad_topo = copy.deepcopy(s4_doc["claim_records"][1])
        buckets = bad_topo["evidence_payload"]["observed_summary"]["exclusive_bucket_counts"]
        buckets["forbidden"] = 0
        buckets["required_base"] = 234
        v_topo = cs.validate_claim_record(bad_topo, require_evidence_payload=True, public_allowlist=allow)
        self.assertFalse(v_topo["valid"])
        self.assertTrue(any("TOPOLOGY_BUCKET_HISTOGRAM_MISMATCH" in e for e in v_topo["errors"]))

        # Probe 3: Replace source_receipt_sha256 on record 11 (CellGemma) with "a"*64 -> REJECTED!
        cg_recs = [r for r in s4_doc["claim_records"] if r["claim_id"] == "CLM-S4-EMP-CELLGEMMA-STEP0"]
        self.assertEqual(len(cg_recs), 1)
        bad_cg = copy.deepcopy(cg_recs[0])
        bad_cg["evidence_payload"]["source_receipt_sha256"] = "a" * 64
        v_cg = cs.validate_claim_record(bad_cg, require_evidence_payload=True, public_allowlist=allow)
        self.assertFalse(v_cg["valid"])
        self.assertTrue(any("SOURCE_RECEIPT_SHA256_MISMATCH" in e for e in v_cg["errors"]))

    def test_astra_r02_05_cosmetic_receipt_edit_and_multiplicity_reconciliation(self) -> None:
        s4_doc, allow = self._load_stage4_and_allowlist()
        x = copy.deepcopy(s4_doc["claim_records"][0])

        # Exact Astra probe: multiplicity=99 + cosmetic specification_ref edit + matches_spec -> MUST stay stale + unresolved!
        res = cs.reconcile_claim_lifecycle(
            x,
            new_inputs=dict(x["inputs"], multiplicity=99),
            new_evidence_payload=dict(x["evidence_payload"], specification_ref="changed prose"),
            new_finding="matches_spec",
            public_allowlist=allow,
        )
        self.assertEqual(res["state"]["freshness"], "stale_input_changed")
        self.assertEqual(res["state"]["finding"], "unresolved")
        proj = cs.build_public_projection(
            release_generation=s4_doc["release_generation"],
            registry_sha256=s4_doc["registry_sha256"],
            records=[res],
            require_evidence_payload=True,
            public_allowlist=allow,
        )
        self.assertEqual(len(proj["what_is_still_unresolved"]), 1)

        # Cosmetic-only edit even when multiplicity stays 13 (configuration changed) -> MUST stay stale + unresolved!
        cfg_inp = copy.deepcopy(x["inputs"])
        cfg_inp["configuration"] = dict(cfg_inp["configuration"], extra_flag=True)
        res_cos = cs.reconcile_claim_lifecycle(
            x,
            new_inputs=cfg_inp,
            new_evidence_payload=dict(x["evidence_payload"], notes="cosmetic note only", specification_ref="renamed"),
            new_finding="matches_spec",
            public_allowlist=allow,
        )
        self.assertEqual(res_cos["state"]["freshness"], "stale_input_changed")
        self.assertEqual(res_cos["state"]["finding"], "unresolved")

        # Non-cosmetic edit with multiplicity=99 while matched_count=13 -> STILL stays stale + unresolved!
        ep_noncos = copy.deepcopy(x["evidence_payload"])
        ep_noncos["observed_summary"]["extra_probe"] = 1
        res_m99 = cs.reconcile_claim_lifecycle(
            x,
            new_inputs=dict(x["inputs"], multiplicity=99),
            new_evidence_payload=ep_noncos,
            new_finding="matches_spec",
            public_allowlist=allow,
        )
        self.assertEqual(res_m99["state"]["freshness"], "stale_input_changed")
        self.assertEqual(res_m99["state"]["finding"], "unresolved")

        # Stale assessed_run_key mismatch -> rejected by validate_claim_record!
        bad_ark = copy.deepcopy(x)
        bad_ark["evidence_payload"]["assessed_run_key"] = "0" * 64
        v_ark = cs.validate_claim_record(bad_ark, require_evidence_payload=True, public_allowlist=allow)
        self.assertFalse(v_ark["valid"])
        self.assertTrue(any("EVIDENCE_PAYLOAD_RUN_KEY_MISMATCH" in e for e in v_ark["errors"]))

    def test_astra_r02_06_all_six_applicability_states_gate_current_favourable_results(self) -> None:
        import jsonschema

        s4_doc, allow = self._load_stage4_and_allowlist()
        base = copy.deepcopy(s4_doc["claim_records"][0])
        v_strict = jsonschema.Draft202012Validator(cs.CLAIM_RECORD_JSON_SCHEMA_V1_STRICT)

        for app_state in cs.VALID_APPLICABILITY_STATES:
            rec = copy.deepcopy(base)
            rec["state"]["applicability"] = app_state
            schema_errs = list(v_strict.iter_errors(rec))
            py_val = cs.validate_claim_record(rec, require_evidence_payload=True, public_allowlist=allow)
            if app_state in cs.APPLICABLE_STATES:
                self.assertEqual(schema_errs, [], f"Applicable state {app_state!r} should pass Draft 2020-12")
                self.assertTrue(py_val["valid"], f"Applicable state {app_state!r} should pass validate_claim_record")
            else:
                self.assertTrue(len(schema_errs) > 0, f"Non-applicable state {app_state!r} MUST fail Draft 2020-12")
                self.assertFalse(py_val["valid"], f"Non-applicable state {app_state!r} MUST fail validate_claim_record")
                with self.assertRaises(ValueError):
                    cs.build_public_projection(
                        release_generation=s4_doc["release_generation"],
                        registry_sha256=s4_doc["registry_sha256"],
                        records=[rec],
                        require_evidence_payload=True,
                        public_allowlist=allow,
                    )

    def test_astra_r02_07_sparse_measured_samples_and_monotone_envelope_bounds(self) -> None:
        # Exact Astra probe: [0, 9, 15] -> [1, 0, 0] MUST NOT return ALL_CURVE_BOUNDS_SATISFIED!
        r_sparse = cs.evaluate_kinetic_trace_claim(times_min=[0, 9, 15], values=[1, 0, 0])
        self.assertEqual(r_sparse["finding"], "unresolved")
        self.assertEqual(r_sparse["reason_code"], "HOLD_DEC134_SPARSE_WASHOUT_SAMPLING_CADENCE")
        self.assertIsNone(r_sparse["mean_transit_min"])
        self.assertIsNone(r_sparse["t50_min"])
        self.assertIsNone(r_sparse["t90_min"])
        self.assertEqual(r_sparse["observed_lower_bound_transit_min"], 0.0)
        self.assertEqual(r_sparse["observed_upper_bound_transit_min"], 9.0)
        self.assertEqual(r_sparse["trapezoidal_interpolated_transit_estimate_min"], 4.5)
        self.assertEqual(r_sparse["estimation_basis"], "PIECEWISE_LINEAR_INTERPOLATED_ESTIMATE")
        self.assertEqual(r_sparse["monotone_bounds"]["t50_monotone_interval_min"], [0.0, 9.0])
        self.assertEqual(r_sparse["monotone_bounds"]["t90_monotone_interval_min"], [0.0, 9.0])
        self.assertEqual(r_sparse["monotone_bounds"]["observed_integral_monotone_interval_min"], [0.0, 9.0])
        self.assertTrue(r_sparse["monotone_bounds"]["monotone_interval_straddles_threshold"])

        # Even on synthetic_model_spectral_reference with cadence enforcement disabled,
        # monotone straddle across thresholds STILL withholds clearance!
        r_straddle_closed = cs.evaluate_kinetic_trace_claim(
            times_min=[0, 9, 15],
            values=[1, 0, 0],
            trace_source="synthetic_model_spectral_reference",
            enforce_sampling_cadence=False,
        )
        self.assertEqual(r_straddle_closed["finding"], "unresolved")
        self.assertEqual(r_straddle_closed["reason_code"], "HOLD_DEC134_MONOTONE_INTERVAL_STRADDLES_THRESHOLD")
        self.assertIsNone(r_straddle_closed["mean_transit_min"])

        # On measured_trace, enforce_sampling_cadence=False is IGNORED (non-overridable DEC-134 cadence!).
        r_override_ignored = cs.evaluate_kinetic_trace_claim(
            times_min=[0, 9, 15], values=[1, 0, 0], enforce_sampling_cadence=False
        )
        self.assertEqual(r_override_ignored["finding"], "unresolved")
        self.assertEqual(r_override_ignored["reason_code"], "HOLD_DEC134_SPARSE_WASHOUT_SAMPLING_CADENCE")
        self.assertTrue(r_override_ignored["cadence_override_ignored_for_measured_trace"])
        self.assertIsNone(r_override_ignored["mean_transit_min"])

        # Dense cadence trace whose monotone t50 bracket [4.25, 4.75] straddles t50_max_min=4.5 -> withholds clearance!
        dense_straddle_ts = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.25, 4.75, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0]
        dense_straddle_vs = [1.0, 0.95, 0.90, 0.85, 0.80, 0.75, 0.70, 0.65, 0.58, 0.52, 0.44, 0.35, 0.25, 0.15, 0.08, 0.03, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
        r_dense_straddle = cs.evaluate_kinetic_trace_claim(
            times_min=dense_straddle_ts,
            values=dense_straddle_vs,
            t50_max_min=4.5,
            t90_max_min=11.0,
            mean_transit_max_min=5.5,
        )
        self.assertEqual(r_dense_straddle["finding"], "unresolved")
        self.assertEqual(r_dense_straddle["reason_code"], "HOLD_DEC134_MONOTONE_INTERVAL_STRADDLES_THRESHOLD")
        self.assertIsNone(r_dense_straddle["mean_transit_min"])

        # Definite monotone breach (L > mean_transit_max_min) -> outside_bound!
        r_def_breach = cs.evaluate_kinetic_trace_claim(
            times_min=[0.0, 6.0, 12.0, 15.0],
            values=[1.0, 0.95, 0.05, 0.0],
            t50_max_min=4.5,
            mean_transit_max_min=5.5,
        )
        self.assertEqual(r_def_breach["finding"], "outside_bound")
        self.assertIsNone(r_def_breach["mean_transit_min"])

    def test_astra_r02_08_explicit_null_missing_or_wrong_type_disqualifiers_fail_closed(self) -> None:
        # Exact Astra combined probe: 4 disqualifiers set to None -> MUST abstain!
        astra_probe = cs.adjudicate_retrospective_evidence_record(
            {
                "case_id": "c",
                "cohort_id": "c",
                "cohort_overlap_checked": True,
                "independent_blind_adjudication_verified": True,
                "known_before_outcome": True,
                "endpoint_status": "verified_primary",
                "is_duplicate_or_overlapping_cohort": False,
                "used_in_rule_or_model_development": False,
                "conflates_unit_denominator_with_patient_rate": None,
                "cross_product_or_cross_regimen_pooling": None,
                "non_islet_or_wrong_species_context": None,
                "exposure_unknown": None,
            }
        )
        self.assertFalse(astra_probe["independent_win_permitted"])
        self.assertFalse(astra_probe["eligible_for_out_of_sample_scoring"])
        self.assertNotEqual(astra_probe["classification"], "ELIGIBLE_OUT_OF_SAMPLE")
        self.assertIn("UNKNOWN_OR_UNVERIFIED_DISQUALIFIER", astra_probe["all_classifications"])

        # Test ALL 6 disqualifiers individually as None, missing, "no", 0, and 1!
        valid_base = {
            "case_id": "c-valid",
            "cohort_id": "c-cohort",
            "cohort_overlap_checked": True,
            "independent_blind_adjudication_verified": True,
            "known_before_outcome": True,
            "endpoint_status": "verified_primary",
            "is_duplicate_or_overlapping_cohort": False,
            "used_in_rule_or_model_development": False,
            "conflates_unit_denominator_with_patient_rate": False,
            "cross_product_or_cross_regimen_pooling": False,
            "non_islet_or_wrong_species_context": False,
            "exposure_unknown": False,
        }
        self.assertTrue(cs.adjudicate_retrospective_evidence_record(valid_base)["independent_win_permitted"])

        six_disqualifiers = (
            "is_duplicate_or_overlapping_cohort",
            "used_in_rule_or_model_development",
            "conflates_unit_denominator_with_patient_rate",
            "cross_product_or_cross_regimen_pooling",
            "non_islet_or_wrong_species_context",
            "exposure_unknown",
        )
        for dq in six_disqualifiers:
            # Missing (absent)
            m_abs = copy.deepcopy(valid_base)
            del m_abs[dq]
            r_abs = cs.adjudicate_retrospective_evidence_record(m_abs)
            self.assertFalse(r_abs["independent_win_permitted"], f"Missing {dq} must fail closed")
            self.assertNotEqual(r_abs["classification"], "ELIGIBLE_OUT_OF_SAMPLE")
            # Explicit None and wrong types ("no", 0, 1)
            for bad_val in (None, "no", 0, 1):
                m_bad = copy.deepcopy(valid_base)
                m_bad[dq] = bad_val
                r_bad = cs.adjudicate_retrospective_evidence_record(m_bad)
                self.assertFalse(r_bad["independent_win_permitted"], f"{dq}={bad_val!r} must fail closed")
                self.assertNotEqual(r_bad["classification"], "ELIGIBLE_OUT_OF_SAMPLE")


class TestAstraRound03Remediations(unittest.TestCase):
    """Exhaustive regression tests closing ASTRA-R03-04 and ASTRA-R03-05 in checks_schema_v1."""

    def _load_stage4_and_allowlist(self) -> Tuple[Dict[str, Any], Set[str]]:
        return TestAstraRound02Remediations()._load_stage4_and_allowlist()

    def test_astra_r03_04_closed_semantic_receipt_config_binding_and_cosmetic_caption_refusal(self) -> None:
        """ASTRA-R03-04: Unrecognized cosmetic key `observed_summary.caption='unchanged'` and
        disabled `inputs.configuration.compare_manifest=False` / `compare_disk=False` MUST NOT
        bypass `reconcile_claim_lifecycle` or `validate_claim_record`."""
        s4_doc, allow = self._load_stage4_and_allowlist()
        rec0 = copy.deepcopy(s4_doc["claim_records"][0])

        # Every emitted Stage 4 record MUST bind evidence_payload.assessed_run_key == run_key
        for rec in s4_doc["claim_records"]:
            self.assertEqual(rec["evidence_payload"].get("assessed_run_key"), rec["run_key"])

        # Exact Astra Round-03 probe: compare_manifest=False + observed_summary.caption='unchanged'
        bad_inp = copy.deepcopy(rec0["inputs"])
        bad_inp["configuration"]["compare_manifest"] = False
        bad_ep = copy.deepcopy(rec0["evidence_payload"])
        bad_ep["observed_summary"]["caption"] = "unchanged"
        res_probe = cs.reconcile_claim_lifecycle(
            rec0,
            new_inputs=bad_inp,
            new_evidence_payload=bad_ep,
            new_finding="matches_spec",
            public_allowlist=allow,
        )
        self.assertEqual(res_probe["state"]["freshness"], "stale_input_changed")
        self.assertEqual(res_probe["state"]["finding"], "unresolved")
        proj_probe = cs.build_public_projection(
            release_generation=s4_doc["release_generation"],
            registry_sha256=s4_doc["registry_sha256"],
            records=[res_probe],
            require_evidence_payload=True,
            public_allowlist=allow,
        )
        self.assertEqual(len(proj_probe["what_is_still_unresolved"]), 1)

        # Even if attacker ALSO updates assessed_run_key to the new run_key while leaving
        # compare_manifest=False or caption='unchanged' -> STILL refused!
        new_rk = cs.compute_run_key(rec0["subject"], bad_inp)
        bad_ep_rebound = copy.deepcopy(bad_ep)
        bad_ep_rebound["assessed_run_key"] = new_rk
        res_rebound = cs.reconcile_claim_lifecycle(
            rec0,
            new_inputs=bad_inp,
            new_evidence_payload=bad_ep_rebound,
            new_finding="matches_spec",
            public_allowlist=allow,
        )
        self.assertEqual(res_rebound["state"]["freshness"], "stale_input_changed")
        self.assertEqual(res_rebound["state"]["finding"], "unresolved")

        # Direct validate_claim_record check on compare_manifest=False (even WITHOUT caption!)
        direct_no_man = copy.deepcopy(rec0)
        direct_no_man["inputs"]["configuration"]["compare_manifest"] = False
        direct_no_man["run_key"] = cs.compute_run_key(direct_no_man["subject"], direct_no_man["inputs"])
        direct_no_man["assessment_key"] = cs.compute_assessment_key(
            direct_no_man["run_key"], direct_no_man["claim_id"], direct_no_man["assessment_spec"]
        )
        direct_no_man["evidence_payload"]["assessed_run_key"] = direct_no_man["run_key"]
        v_no_man = cs.validate_claim_record(direct_no_man, require_evidence_payload=True, public_allowlist=allow)
        self.assertFalse(v_no_man["valid"])
        self.assertTrue(any("EXACT_ASSERTION_MANIFEST_CHECK_DISABLED_IN_CONFIG" in e for e in v_no_man["errors"]))

        # Direct validate_claim_record check on compare_disk=False -> rejected!
        direct_no_disk = copy.deepcopy(rec0)
        direct_no_disk["inputs"]["configuration"]["compare_disk"] = False
        direct_no_disk["run_key"] = cs.compute_run_key(direct_no_disk["subject"], direct_no_disk["inputs"])
        direct_no_disk["assessment_key"] = cs.compute_assessment_key(
            direct_no_disk["run_key"], direct_no_disk["claim_id"], direct_no_disk["assessment_spec"]
        )
        direct_no_disk["evidence_payload"]["assessed_run_key"] = direct_no_disk["run_key"]
        v_no_disk = cs.validate_claim_record(direct_no_disk, require_evidence_payload=True, public_allowlist=allow)
        self.assertFalse(v_no_disk["valid"])
        self.assertTrue(any("EXACT_ASSERTION_DISK_CHECK_DISABLED_IN_CONFIG" in e for e in v_no_disk["errors"]))

        # Direct validate_claim_record check on unrecognized observed_summary.caption alone -> rejected!
        direct_cap = copy.deepcopy(rec0)
        direct_cap["evidence_payload"]["observed_summary"]["caption"] = "unchanged"
        v_cap = cs.validate_claim_record(direct_cap, require_evidence_payload=True, public_allowlist=allow)
        self.assertFalse(v_cap["valid"])
        self.assertTrue(any("EXACT_ASSERTION_OBSERVED_SUMMARY_UNRECOGNIZED_KEYS" in e for e in v_cap["errors"]))

        # Code drift, source drift, and config drift with unrecognized cosmetic metadata -> ALL stay stale/unresolved!
        for drift_label, mutate_fn in (
            ("code_drift", lambda inp: inp["code_and_runtime"].update({"version": "2.0.0"})),
            ("source_drift", lambda inp: inp["raw_source_digests"].update({"manifest.json": "b" * 64})),
            ("config_drift", lambda inp: inp["configuration"].update({"extra_option": "v2"})),
        ):
            d_inp = copy.deepcopy(rec0["inputs"])
            mutate_fn(d_inp)
            d_ep = copy.deepcopy(rec0["evidence_payload"])
            d_ep["observed_summary"]["foo_label"] = "cosmetic_edit"
            d_res = cs.reconcile_claim_lifecycle(
                rec0,
                new_inputs=d_inp,
                new_evidence_payload=d_ep,
                new_finding="matches_spec",
                public_allowlist=allow,
            )
            self.assertEqual(d_res["state"]["freshness"], "stale_input_changed", drift_label)
            self.assertEqual(d_res["state"]["finding"], "unresolved", drift_label)

    def test_astra_r03_05_measured_trace_monotonicity_tail_tolerance_and_non_overridable_cadence(self) -> None:
        """ASTRA-R03-05: Close all three measured-trace bound loopholes while preserving
        observed breaches and clean dense zero-tail controls."""
        times_half = [i / 2.0 for i in range(31)]

        # Probe 1: Within-band non-monotone reversal [1, 0.6, 0.99, 0.55, 0.28, 0.09] + [0]*25
        # MUST NOT report ALL_CURVE_BOUNDS_SATISFIED or invalid monotone bounds!
        r_nonmono = cs.evaluate_kinetic_trace_claim(
            times_min=times_half,
            values=[1.0, 0.6, 0.99, 0.55, 0.28, 0.09] + [0.0] * 25,
        )
        self.assertEqual(r_nonmono["finding"], "unresolved")
        self.assertEqual(r_nonmono["reason_code"], "NON_MONOTONE_MEASURED_TRACE_ENVELOPE_INVALID")
        self.assertFalse(r_nonmono["monotone_bounds"]["trace_monotone_nonincreasing"])
        self.assertFalse(r_nonmono["monotone_bounds"]["monotone_envelope_valid"])
        self.assertIsNone(r_nonmono["observed_lower_bound_transit_min"])
        self.assertIsNone(r_nonmono["observed_upper_bound_transit_min"])
        self.assertIsNone(r_nonmono["mean_transit_min"])
        self.assertIsNone(r_nonmono["monotone_bounds"]["total_transit_monotone_interval_min"])
        self.assertIsNotNone(r_nonmono["trapezoidal_interpolated_transit_estimate_min"])

        # Probe 2: Positive residual within tail_closure_tolerance ([1, 0.5] + [0.01]*29, tol=0.01)
        # Detection tolerance CANNOT bound infinite-horizon tail area!
        r_res_tol = cs.evaluate_kinetic_trace_claim(
            times_min=times_half,
            values=[1.0, 0.5] + [0.01] * 29,
            tail_closure_tolerance=0.01,
        )
        self.assertEqual(r_res_tol["finding"], "unresolved")
        self.assertEqual(r_res_tol["reason_code"], "HOLD_DEC134_INDETERMINATE_TAIL")
        self.assertFalse(r_res_tol["tail_closed"])
        self.assertTrue(r_res_tol["tail_below_detection_tolerance"])
        self.assertFalse(r_res_tol["tail_area_bounded"])
        self.assertIsNone(r_res_tol["observed_upper_bound_transit_min"])
        self.assertIsNone(r_res_tol["mean_transit_min"])
        self.assertIsNone(r_res_tol["mean_transit_interval_min"])
        self.assertAlmostEqual(r_res_tol["observed_lower_bound_transit_min"], 0.395, places=6)

        # Probe 3: Sparse measured samples [0, 2, 15] -> [1, 0, 0] with enforce_sampling_cadence=False
        # Measured cadence is NON-OVERRIDABLE!
        r_cad_ov = cs.evaluate_kinetic_trace_claim(
            times_min=[0.0, 2.0, 15.0],
            values=[1.0, 0.0, 0.0],
            enforce_sampling_cadence=False,
        )
        self.assertEqual(r_cad_ov["finding"], "unresolved")
        self.assertEqual(r_cad_ov["reason_code"], "HOLD_DEC134_SPARSE_WASHOUT_SAMPLING_CADENCE")
        self.assertTrue(r_cad_ov["cadence_override_ignored_for_measured_trace"])
        self.assertIsNone(r_cad_ov["mean_transit_min"])
        self.assertIsNone(r_cad_ov["t50_min"])
        self.assertIsNone(r_cad_ov["t90_min"])

        # Observed definite failure is STILL preserved even on a non-monotone trace!
        r_nonmono_breach = cs.evaluate_kinetic_trace_claim(
            times_min=times_half,
            values=[1.0, 0.8, 0.9, 0.85, 0.75, 0.7, 0.65, 0.6, 0.58, 0.56, 0.54, 0.4, 0.2, 0.08] + [0.0] * 17,
            t50_max_min=4.5,
        )
        self.assertEqual(r_nonmono_breach["finding"], "outside_bound")
        self.assertIsNone(r_nonmono_breach["mean_transit_min"])

        # Genuine clean dense monotone zero-tail control STILL passes ALL_CURVE_BOUNDS_SATISFIED!
        r_clean = cs.evaluate_kinetic_trace_claim(
            times_min=times_half,
            values=[1.0, 0.6, 0.3, 0.1, 0.0] + [0.0] * 26,
            t50_max_min=4.5,
            t90_max_min=11.0,
            mean_transit_max_min=5.5,
        )
        self.assertEqual(r_clean["finding"], "inside_bound")
        self.assertEqual(r_clean["reason_code"], "ALL_CURVE_BOUNDS_SATISFIED")
        self.assertTrue(r_clean["tail_closed"])
        self.assertTrue(r_clean["tail_area_bounded"])
        self.assertTrue(r_clean["monotone_bounds"]["monotone_envelope_valid"])
        self.assertIsNotNone(r_clean["mean_transit_min"])

    def test_semantic_blueprint_overall_composite_score_check_survives_line_shifts_and_fails_on_ambiguity(self) -> None:
        """Audit #6: semantic overall 50:50 composite block lookup survives line shifts and rejects duplicates/subgroups."""
        import build_stage4_evidence_ledger as s4

        bp_text = (Path(__file__).resolve().parents[1] / "ISLET-1-BLUEPRINT.md").read_text(encoding="utf-8")
        # Live Blueprint preserves line 37 AND resolves uniquely via semantic overall block.
        live_l37 = s4._inspect_blueprint_line37_scores(bp_text)
        self.assertTrue(live_l37["scores_found_on_line_37"])
        self.assertEqual(live_l37["historical_line37_composite_scores"], {"A": 0.1091, "X": 0.1053, "B": 0.067})

        sem_live = s4.inspect_blueprint_current_composite_scores(bp_text)
        self.assertTrue(sem_live["unique_match"])
        self.assertEqual(sem_live["overall_composite_scores"], {"A": 0.1091, "X": 0.1053, "B": 0.067})

        # 1. Line shift: prepending 25 lines breaks brittle line-37 but semantic lookup still finds exact overall triple.
        shifted = ("\n" * 25) + bp_text
        self.assertFalse(s4._inspect_blueprint_line37_scores(shifted)["scores_found_on_line_37"])
        sem_shifted = s4.inspect_blueprint_current_composite_scores(shifted)
        self.assertEqual(sem_shifted["overall_composite_scores"], {"A": 0.1091, "X": 0.1053, "B": 0.067})
        self.assertEqual(sem_shifted["line_number"], sem_live["line_number"] + 25)

        # 2. Historical table distraction does not disturb the unique current overall triple.
        with_hist = (
            bp_text
            + "\n| Historical table | `0.1093` for Blueprint A | `0.1052` for Challenger X | `0.0673` for Blueprint B |\n"
        )
        self.assertEqual(
            s4.inspect_blueprint_current_composite_scores(with_hist)["overall_composite_scores"],
            {"A": 0.1091, "X": 0.1053, "B": 0.067},
        )

        # 3. Duplicate overall block fails visibly.
        dup_block = (
            bp_text
            + "\noverall 50:50 composite score: `0.1091` for Blueprint A, `0.1053` for Challenger X, `0.0670` for Blueprint B\n"
        )
        with self.assertRaisesRegex(ValueError, "Ambiguous duplicate"):
            s4.inspect_blueprint_current_composite_scores(dup_block)

        # 4. Missing overall block / age-specific subgroup-only text fails visibly.
        subgroups_only = (
            "Pediatric T1D Index: `0.1076` for Blueprint A, `0.1038` for Challenger X, `0.0660` for Blueprint B; "
            "Adult LADA Index: `0.1106` for Blueprint A, `0.1067` for Challenger X, `0.0679` for Blueprint B"
        )
        with self.assertRaisesRegex(ValueError, "Missing current overall"):
            s4.inspect_blueprint_current_composite_scores(subgroups_only)


if __name__ == "__main__":
    unittest.main(verbosity=2)
