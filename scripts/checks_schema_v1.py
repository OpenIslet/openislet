#!/usr/bin/env python3
"""OpenIslet /checks v1 — Stage 2 Claim Schema, Validator, Public Export Contract & 4 P0 Logic Checks.

Pure Python standard library, deterministic, zero AST `assert` statements (100% active
under `python3 -O -B`), zero GPU spend, strict `+0.00 pp` computational odds isolation.

Implements Astra 6.3's adversarial v1 contract:
  - Typed Subject, Context, Endpoint, Ownership (owning_source, decision_it_may_change,
    named_reviewer), and 5 Evidence Types with permissible-statement / invalid-inference rules.
  - 5 orthogonal state dimensions (applicability, execution, finding, freshness, authority) —
    never collapsed into a single traffic-light badge.
  - 3 strictly separated keys/gates:
      1. Run key (scientific inputs incl. configuration; prose edits invariant; strict RFC 8259
         canonical JSON with -0.0 normalization and NaN/Inf rejection)
      2. Assessment key (run_key + claim + rule + threshold + applicability + calibration)
      3. Publication permission / Rule C3 provenance gate (true recursive upstream DAG walk +
         fail-closed license/rights/reproducibility checks + text-lint backstop; denies export
         even when model names and numeric scores are stripped)
  - Sticky open adverse findings: staleness or rerun errors NEVER clear an open adverse
    finding or reviewed hold without an explicit LinkedDisposition targeting an actual open
    finding.
  - Route-level non-averaging & strict bidirectional subject non-inheritance (blocks archival
    Open-S v1 -> v2, blocks null Open-M v2 key joins, blocks locus <-> route inheritance, and
    handles typed optionals cleanly).
  - Trace/kinetic edge-case adjudicator (no plateau, flatline/non-response, tiny amplitude,
    missing origin/no rebasing, pre-origin baseline separation, right-censored, non-monotonic
    rebound detection, conflicting sources, rising vs falling modes, equal-t50 counterexample).
  - Fail-closed retrospective evidence / Reality-Check eligibility adjudicator (overlapping
    cohorts, in-sample rule sources, post-outcome/unknown-timing inputs, partial records,
    unit vs patient denominator, cross-regimen pooling, non-islet context, unblinded review).
  - Public export projection (fail-closed validation on public records, complete C3 exclusion
    with zero rows/counts/derived status, reason-bearing coverage accounting, unresolved-first
    ordering) & cross-surface coherence gate (projection SHA integrity, odds SHA-256 invariance,
    page vs connector parity on generation/registry/counts/exclusions/odds, Ring-1 vs CEG
    conflation detection for both snake_case and camelCase).
  - The 4 $0-GPU P0 consistency checks from Section 3:
      P0-1: Whole-product consistency (fail-closed on missing identity dimensions & hashes)
      P0-2: Cross-obligation feasibility intersection (disjoint complete sets reject even when
            unrelated incomplete obligations exist)
      P0-3: Genome-integrity scope honesty (narrow-scope allowlist, deduplicated loci, product-
            revision enforcement)
      P0-4: Safeguard independence & common-failure dependency graph ablation (unique IDs,
            cycle detection, optional AND/OR support paths, fail-closed population check when
            multiplying marginal rates)
"""

from __future__ import annotations

import fnmatch
import hashlib
import json
import math
import re
import struct
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

SCHEMA_VERSION = "openislet_checks_claim_v1.0.0"
PUBLIC_EXPORT_SCHEMA_VERSION = "openislet_checks_public_export_v1.0.0"

VALID_SUBJECT_TYPES: Tuple[str, ...] = (
    "product_revision",
    "component",
    "assembly",
    "route",
    "arm_route",
    "study_cohort",
    "gate",
    "design_family",
    "locus",
)

VALID_OPTIONAL_VALUE_STATES: Tuple[str, ...] = (
    "present",
    "absent",
    "unresolved",
    "inapplicable",
)

VALID_EVIDENCE_TYPES: Tuple[str, ...] = (
    "exact_assertion",
    "governance_rule",
    "conditional_model",
    "empirical_observation",
    "exploratory_prediction",
)

VALID_APPLICABILITY_STATES: Tuple[str, ...] = (
    "required_applicable",
    "conditional_applicable",
    "optional_applicable",
    "forbidden_out_of_scope",
    "inapplicable",
    "unknown_applicability",
)

APPLICABLE_STATES: Set[str] = {
    "required_applicable",
    "conditional_applicable",
    "optional_applicable",
}

NON_APPLICABLE_STATES: Set[str] = {
    "forbidden_out_of_scope",
    "inapplicable",
    "unknown_applicability",
}

VALID_EXECUTION_STATES: Tuple[str, ...] = (
    "completed",
    "not_run",
    "error",
    "invalid_input",
    "unassessable",
    "censored",
    "undefined_reference",
    "reported_raw_unverified",
    "synthetic_fixture_only",
)

VALID_FINDING_STATES: Tuple[str, ...] = (
    "matches_spec",
    "contradicts_spec",
    "warning",
    "hold",
    "adverse_concern",
    "inside_bound",
    "outside_bound",
    "unresolved",
    "failed_benchmark",
    "no_measurable_outcome",
    "no_verdict_refused",
)

VALID_FRESHNESS_STATES: Tuple[str, ...] = (
    "current",
    "stale_input_changed",
    "stale_threshold_changed",
    "stale_assessment_changed",
    "stale_reference_changed",
    "stale_rights_changed",
    "superseded",
)

VALID_AUTHORITY_STATES: Tuple[str, ...] = (
    "non_authorizing_record",
    "shadow_diagnostic_only",
    "requires_independent_iip_review",
    "requires_legal_counsel_gate46",
    "requires_stage0_wetlab",
    "disposition_locked",
)

VALID_MISSINGNESS_REASONS: Tuple[str, ...] = (
    "not_reported",
    "confirmed_proprietary",
    "conflicting",
    "wrong_scope",
    "pending",
    "no_measurable_outcome",
    "solver_error",
)

VALID_DISPOSITION_ACTIONS: Tuple[str, ...] = (
    "resolved_with_evidence",
    "narrowed_with_evidence",
    "accepted_risk_governed",
    "superseded_by_design_retirement",
)

ADVERSE_OR_OPEN_FINDINGS: Set[str] = {
    "contradicts_spec",
    "warning",
    "hold",
    "adverse_concern",
    "outside_bound",
    "failed_benchmark",
}

NON_FAVOURABLE_EXECUTIONS: Set[str] = {
    "not_run",
    "error",
    "invalid_input",
    "unassessable",
    "censored",
    "undefined_reference",
    "reported_raw_unverified",
    "synthetic_fixture_only",
}

FAVOURABLE_FINDINGS: Set[str] = {
    "matches_spec",
    "inside_bound",
}

FORBIDDEN_OVERCLAIM_BY_EVIDENCE_TYPE: Dict[str, Set[str]] = {
    "exact_assertion": {
        "biological_clearance",
        "clinical_efficacy",
        "product_will_behave_as_intended",
        "release_authorized",
    },
    "governance_rule": {
        "mechanism_experimentally_demonstrated",
        "biological_clearance",
        "release_authorized",
    },
    "conditional_model": {
        "design_is_safe",
        "design_is_viable",
        "clinical_efficacy",
        "biological_clearance",
        "release_authorized",
    },
    "empirical_observation": {
        "unverified_cross_product_transfer",
        "unproven_causal_mechanism",
        "release_authorized",
    },
    "exploratory_prediction": {
        "silence_reduces_risk",
        "no_flag_clearance",
        "biological_clearance",
        "release_authorized",
    },
}

FORBIDDEN_GENERIC_CLEARANCE_PHRASES: Tuple[str, ...] = (
    "splice clear",
    "safe harbour verified",
    "safe harbor verified",
    "no off-target risk",
    "diploid integrity verified from reference",
)

# Explicit normalized allowlist of public redistribution license classes.
# Anything outside this set (including CC-BY-NC-*, non-commercial APIs, research-only,
# proprietary, or unknown/unreviewed strings) fails closed under Rule C3.
PERMITTED_PUBLIC_LICENSE_CLASSES: Set[str] = {
    "CC-BY-4.0",
    "CC0-1.0",
    "MIT",
    "APACHE-2.0",
    "BSD-2-CLAUSE",
    "BSD-3-CLAUSE",
    "ISC",
    "PUBLIC-DOMAIN",
    "OPENISLET-CC-BY-4.0",
}

RESTRICTED_LICENSE_CLASSES: Set[str] = {
    "CC-BY-NC-4.0",
    "CC-BY-NC-ND-4.0",
    "CC-BY-NC-SA-4.0",
    "CC-BY-NC-3.0",
    "NON-COMMERCIAL-API-RESTRICTED",
    "PROPRIETARY-CONFIDENTIAL",
    "RESTRICTED-QUARANTINED-C3",
    "RESEARCH-USE-ONLY",
}

RESTRICTED_LICENSE_TOKENS: Tuple[str, ...] = (
    "-NC-",
    "-NC",
    "NON-COMMERCIAL",
    "NONCOMMERCIAL",
    "PROPRIETARY",
    "CONFIDENTIAL",
    "RESTRICTED",
    "QUARANTINED",
    "RESEARCH-ONLY",
    "RESEARCH-USE-ONLY",
    "ACADEMIC-ONLY",
)

PROVENANCE_NESTED_KEYS: Tuple[str, ...] = (
    "upstream_nodes",
    "parents",
    "upstream",
    "derived_from",
    "source_nodes",
    "inputs",
)

PROVENANCE_ROOT_BOOL_FLAGS: Tuple[str, ...] = (
    "independent_public_reproducibility_verified",
    "rule_c3_quarantined",
    "selection_relied_on_restricted_model",
    "public_redistribution_permitted",
    "rights_withdrawn",
    "private_fingerprint_present",
)

PROVENANCE_ROOT_ALLOWED_KEYS: Set[str] = {
    "rights_status",
    "nodes",
    *PROVENANCE_ROOT_BOOL_FLAGS,
}

PROVENANCE_NODE_BOOL_FLAGS: Tuple[str, ...] = (
    "rule_c3_quarantined",
    "selection_relied_on_restricted_model",
    "public_redistribution_permitted",
    "rights_withdrawn",
    "private_fingerprint_present",
)

PROVENANCE_NODE_ALLOWED_KEYS: Set[str] = {
    "node_id",
    "license_class",
    "source_path",
    "source_sha256",
    *PROVENANCE_NODE_BOOL_FLAGS,
    *PROVENANCE_NESTED_KEYS,
}

CANONICAL_SUBJECT_OPTIONAL_STR_FIELDS: Tuple[str, ...] = (
    "product_id",
    "product_revision",
    "product_variant_id",
    "track2_v2_arm_id",
    "route_id",
    "variant_id",
    "locus_id",
    "cohort_id",
    "gate_id",
    "parent_subject_id",
)

CANONICAL_SUBJECT_ALLOWED_KEYS: Set[str] = {
    "subject_type",
    "subject_id",
    *CANONICAL_SUBJECT_OPTIONAL_STR_FIELDS,
    "child_subject_ids",
    "archival_non_interchangeable_ids",
}

ALLOWED_BROAD_GENOME_INTEGRITY_SCOPES: Set[str] = {
    "diploid_whole_product_genome_integrity",
    "diploid_integrity_verified",
    "whole_product",
}

REQUIRED_SURFACE_VIEW_KEYS: Tuple[str, ...] = (
    "release_generation",
    "registry_sha256",
    "projection_sha256",
    "odds_snapshot_sha256",
    "live_odds_delta_pp",
    "release_authorizing",
    "studies",
    "ceg_studies",
    "counts",
    "exclusions",
)

REQUIRED_SURFACE_COUNTS_KEYS: Tuple[str, ...] = (
    "total_claims",
    "required_applicable_denominator",
    "coverage_current",
    "projection_open_concerns",
    "projection_what_is_still_unresolved",
    "studies",
    "ceg_studies",
)

PROVENANCE_FORBIDDEN_PRIVATE_KEYS: Tuple[str, ...] = (
    "private_sha256",
    "quarantined_sha256",
    "private_fingerprint",
    "private_archive_sha256",
)

PROVENANCE_FORBIDDEN_PRIVATE_KEY_SET: Set[str] = set(PROVENANCE_FORBIDDEN_PRIVATE_KEYS)

EXCLUDED_PRIVATE_PATH_PATTERNS: Tuple[re.Pattern[str], ...] = (
    re.compile(r"(?:^|[:/\\])data/dossiers/", re.IGNORECASE),
    re.compile(r"(?:^|[:/\\])CLAUDE\.md(?:\b|$)"),
    re.compile(r"(?:^|[:/\\])docs/PROJECT-DECISIONS-LOG\.md(?:\b|$)"),
    re.compile(r"(?:^|[:/\\])PROJECT-DECISIONS-LOG\.md(?:\b|$)"),
    re.compile(r"clinical_trials_sc_islets_specific\.json", re.IGNORECASE),
    re.compile(r"islet1_candidate_stack_rankings\.json", re.IGNORECASE),
)

_HOST_USER_PATH_MARKER = "/" + "Users" + "/"

_FILE_PATH_EXTENSION_RE = re.compile(
    r"\.(?:json|md|py|ts|tsx|js|mjs|cjs|astro|fasta|fa|txt|yml|yaml|csv|tsv|toml|cfg|ini|lock|sh|html|pdf|xml)$",
    re.IGNORECASE,
)

COSMETIC_EVIDENCE_PAYLOAD_KEYS: Set[str] = {
    "specification_ref",
    "notes",
    "note",
    "summary",
    "description",
    "label",
    "display_prose",
    "comment",
    "comments",
}

# Closed allowed key sets for `exact_assertion.evidence_payload.observed_summary` per structured
# `assertion_kind` (ASTRA-R03-04: rejects unrecognized cosmetic keys such as `caption`).
EXACT_OBSERVED_SUMMARY_ALLOWED_KEYS_BY_KIND: Dict[str, Set[str]] = {
    "digest_pin_match": {
        "source_pin_count",
        "matched_count",
        "contradiction_count",
        "checked_object_count",
        "registry_disk_matches_manifest",
        "source_pins_contain_data_constructs_path",
        "disk_compared",
        "manifest_compared",
    },
    "topology_invariant_check": {
        "total_pairs",
        "checked_object_count",
        "matched_count",
        "contradiction_count",
        "exclusive_bucket_counts",
        "overlap_count",
        "allowed_arm_route_pairs_count",
        "exclusive_partition_verified",
    },
    "p0_whole_product_consistency": {
        "coherent",
        "all_component_hashes_valid",
        "coherent_identity",
        "conflicts",
        "subject_binding_reasons",
        "subject_binding_valid",
        "checked_object_count",
        "matched_count",
        "contradiction_count",
    },
    "p0_cross_obligation_feasibility": {
        "feasible_options",
        "feasible_count",
        "obligation_status",
        "complete_routes_only_intersection",
        "incomplete_obligations",
        "with_conditional_gates_finding",
        "with_conditional_gates_reason",
        "disjoint_pairs",
        "finding",
        "reason_code",
        "reasons",
        "checked_object_count",
        "matched_count",
        "contradiction_count",
    },
    "p0_genome_integrity_scope": {
        "claim_rejected",
        "requested_label",
        "verified_assays",
        "missing_assays",
        "broad_claim_rejected",
        "broad_explicitly_unresolved_risks",
        "broad_rejection_reasons",
        "g49_04_explicitly_outside_g49_03_confirmed",
        "narrow_explicitly_unresolved_risks",
        "narrow_scope_claim_rejected",
        "reasons",
        "checked_object_count",
        "matched_count",
        "contradiction_count",
    },
    "p0_safeguard_independence_graph": {
        "independence_credit_permitted",
        "shared_failure_node_names",
        "total_unique_dependency_nodes_ablated",
        "reasons",
        "checked_object_count",
        "matched_count",
        "contradiction_count",
    },
    "allowlist_contract_check": {
        "active_privacy_guard_callers_in_supporting_boundaries_test",
        "generate_release_manifest_py_constant_name",
        "generate_release_manifest_py_count",
        "manifest_json_public_package_included_paths_count",
        "paths_in_manifest_omitted_from_py_constant",
        "paths_in_py_constant_omitted_from_manifest",
        "checked_object_count",
        "matched_count",
        "contradiction_count",
    },
}

# Closed semantic receipt key allowlists per evidence type (used for semantic-receipt comparison
# so unrecognized cosmetic fields NEVER register as a newly computed scientific receipt).
SEMANTIC_EVIDENCE_RECEIPT_KEYS_BY_TYPE: Dict[str, Set[str]] = {
    "exact_assertion": {
        "payload_type",
        "assertion_kind",
        "checked_object_count",
        "matched_count",
        "contradiction_count",
        "expected_summary",
        "observed_summary",
        "mismatched_items",
        "surfaces_compared",
        "digests_verified",
        "p0_check_result",
        "assessed_run_key",
        "biological_product_behavior_established",
        "release_authorizing",
    },
    "governance_rule": {
        "payload_type",
        "rule_id",
        "rule_version",
        "rule_family",
        "rule_severity",
        "decision_id",
        "gate_id",
        "rule_triggered",
        "revocable",
        "guardrail_id",
        "hold_id",
        "source_iip",
        "recorded_condition",
        "revocation_criteria_ref",
        "affected_subjects",
        "sub_gates",
        "assessed_run_key",
        "clearable_by_public_label",
        "mechanism_experimentally_demonstrated",
        "release_authorizing",
    },
    "conditional_model": {
        "payload_type",
        "model_id",
        "model_version",
        "synthetic_model_evidence",
        "assumptions",
        "valid_domain",
        "bound_spec",
        "computed_quantities",
        "verification_checks",
        "uncertainty_crosses_decision_boundary",
        "model_out_of_scope",
        "model_uncalibrated_or_failed_benchmark",
        "new_solver_deferred",
        "counterexample_summary",
        "assessed_run_key",
        "clinical_or_biological_safety_established",
        "release_authorizing",
    },
    "empirical_observation": {
        "payload_type",
        "observation_kind",
        "population_or_material",
        "unit",
        "time_window",
        "denominator_definition",
        "observed_metrics",
        "synthetic_fixture",
        "protocol_deviations",
        "censoring_or_truncation_notes",
        "preregistered_thresholds",
        "stop_rule_fired",
        "column_withheld_from_v1",
        "model_uncalibrated_or_failed_benchmark",
        "source_receipt_path",
        "source_receipt_sha256",
        "assessed_run_key",
        "cross_product_transfer_established",
        "causal_mechanism_proven",
        "release_authorizing",
    },
    "exploratory_prediction": {
        "payload_type",
        "prediction_engine_ids",
        "reported_scope",
        "raw_run_verified_here",
        "verification_status",
        "public_verifier_path",
        "public_verifier_passes_raw_results_none",
        "reported_constructs",
        "reported_construct_locks",
        "reported_md_scope",
        "source_doc",
        "assessed_run_key",
        "biological_clearance_granted",
        "silence_reduces_risk",
        "model_out_of_scope",
        "model_uncalibrated_or_failed_benchmark",
        "release_authorizing",
    },
}

C3_TEXT_LINT_PATTERNS: Tuple[re.Pattern[str], ...] = (
    re.compile(r"alphafold[_\s-]*kinome", re.IGNORECASE),
    re.compile(r"ws3_alphagenome2_safe_harbors", re.IGNORECASE),
    re.compile(r"ws3_pd4_final_lock_results", re.IGNORECASE),
    re.compile(r"alphagenome\s*2?\s*(raw\s*)?(score|prediction|quantile|output|safe[_\s-]*harbor)", re.IGNORECASE),
    re.compile(r"kinome[_\s-]*(score|probability|prediction|tier)", re.IGNORECASE),
)

NARROW_REFERENCE_ONLY_SCOPES: Set[str] = {
    "reference_hg38_annotation_overlap_only",
    "reference_sequence_pattern_screen_only",
    "declared_locus_specification_check_only",
}

VALID_EXACT_ASSERTION_KINDS: Tuple[str, ...] = (
    "digest_pin_match",
    "topology_invariant_check",
    "specification_contradiction",
    "p0_whole_product_consistency",
    "p0_cross_obligation_feasibility",
    "p0_genome_integrity_scope",
    "p0_safeguard_independence_graph",
    "allowlist_contract_check",
    "exact_relationship_check",
)

VALID_GOVERNANCE_RULE_FAMILIES: Tuple[str, ...] = (
    "graveyard_grid",
    "graveyard_offgrid",
    "stage0_gate_hold",
    "legal_fto_hold",
    "release_contract_hold",
)

VALID_GOVERNANCE_RULE_SEVERITIES: Tuple[str, ...] = (
    "WARN",
    "HOLD",
    "BLOCK",
)

VALID_EMPIRICAL_OBSERVATION_KINDS: Tuple[str, ...] = (
    "benchmark_receipt",
    "wetlab_assay",
    "clinical_cohort_report",
    "preclinical_study",
    "synthetic_fixture_test",
)

VALID_EXPLORATORY_VERIFICATION_STATUSES: Tuple[str, ...] = (
    "reported_raw_unverified_here",
    "unvalidated_hypothesis",
    "quarantined_excluded_from_public",
)

# Concrete Draft 2020-12 per-evidence-type `evidence_payload` sub-schemas (Stage 4 lock).
EVIDENCE_PAYLOAD_SUBSCHEMAS_V1: Dict[str, Dict[str, Any]] = {
    "exact_assertion": {
        "title": "Exact Assertion Evidence Payload v1",
        "type": "object",
        "additionalProperties": False,
        "required": [
            "payload_type",
            "assertion_kind",
            "specification_ref",
            "checked_object_count",
            "matched_count",
            "contradiction_count",
            "expected_summary",
            "observed_summary",
            "assessed_run_key",
            "biological_product_behavior_established",
            "release_authorizing",
        ],
        "properties": {
            "payload_type": {"const": "exact_assertion"},
            "assertion_kind": {"enum": list(VALID_EXACT_ASSERTION_KINDS)},
            "specification_ref": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "checked_object_count": {"type": "integer", "minimum": 0},
            "matched_count": {"type": "integer", "minimum": 0},
            "contradiction_count": {"type": "integer", "minimum": 0},
            "expected_summary": {"type": ["object", "string"]},
            "observed_summary": {"type": ["object", "string"]},
            "biological_product_behavior_established": {"const": False},
            "release_authorizing": {"const": False},
            "mismatched_items": {"type": "array"},
            "surfaces_compared": {"type": "array", "items": {"type": "string", "minLength": 1, "pattern": r"\S"}},
            "digests_verified": {"type": "object"},
            "p0_check_result": {"type": "object"},
            "assessed_run_key": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
            "notes": {"type": "string"},
        },
    },
    "governance_rule": {
        "title": "Governance Rule Evidence Payload v1",
        "type": "object",
        "additionalProperties": False,
        "required": [
            "payload_type",
            "rule_id",
            "rule_version",
            "rule_family",
            "rule_severity",
            "decision_id",
            "gate_id",
            "rule_triggered",
            "revocable",
            "assessed_run_key",
            "clearable_by_public_label",
            "mechanism_experimentally_demonstrated",
            "release_authorizing",
        ],
        "properties": {
            "payload_type": {"const": "governance_rule"},
            "rule_id": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "rule_version": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "rule_family": {"enum": list(VALID_GOVERNANCE_RULE_FAMILIES)},
            "rule_severity": {"enum": list(VALID_GOVERNANCE_RULE_SEVERITIES)},
            "decision_id": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "gate_id": {"type": ["string", "null"], "minLength": 1, "pattern": r"\S"},
            "rule_triggered": {"type": "boolean"},
            "revocable": {"type": "boolean"},
            "clearable_by_public_label": {"const": False},
            "mechanism_experimentally_demonstrated": {"const": False},
            "release_authorizing": {"const": False},
            "guardrail_id": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "hold_id": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "source_iip": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "recorded_condition": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "revocation_criteria_ref": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "affected_subjects": {"type": "array", "items": {"type": "string", "minLength": 1, "pattern": r"\S"}},
            "sub_gates": {"type": "array", "items": {"type": "string", "minLength": 1, "pattern": r"\S"}},
            "assessed_run_key": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
            "notes": {"type": "string"},
        },
    },
    "conditional_model": {
        "title": "Conditional Model Evidence Payload v1",
        "type": "object",
        "additionalProperties": False,
        "required": [
            "payload_type",
            "model_id",
            "model_version",
            "synthetic_model_evidence",
            "assumptions",
            "valid_domain",
            "bound_spec",
            "computed_quantities",
            "verification_checks",
            "uncertainty_crosses_decision_boundary",
            "model_out_of_scope",
            "model_uncalibrated_or_failed_benchmark",
            "assessed_run_key",
            "clinical_or_biological_safety_established",
            "release_authorizing",
        ],
        "properties": {
            "payload_type": {"const": "conditional_model"},
            "model_id": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "model_version": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "synthetic_model_evidence": {"const": True},
            "assumptions": {
                "type": "array",
                "minItems": 1,
                "items": {"type": "string", "minLength": 1, "pattern": r"\S"},
            },
            "valid_domain": {"type": "object", "minProperties": 1},
            "bound_spec": {"type": "object", "minProperties": 1},
            "computed_quantities": {"type": "object", "minProperties": 1},
            "verification_checks": {"type": "object", "minProperties": 1},
            "uncertainty_crosses_decision_boundary": {"type": "boolean"},
            "model_out_of_scope": {"type": "boolean"},
            "model_uncalibrated_or_failed_benchmark": {"type": "boolean"},
            "clinical_or_biological_safety_established": {"const": False},
            "release_authorizing": {"const": False},
            "new_solver_deferred": {"type": "boolean"},
            "new_solver_deferral_reason": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "counterexample_summary": {"type": "object"},
            "assessed_run_key": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
            "notes": {"type": "string"},
        },
    },
    "empirical_observation": {
        "title": "Empirical Observation Evidence Payload v1",
        "type": "object",
        "additionalProperties": False,
        "required": [
            "payload_type",
            "observation_kind",
            "population_or_material",
            "unit",
            "time_window",
            "denominator_definition",
            "observed_metrics",
            "synthetic_fixture",
            "protocol_deviations",
            "censoring_or_truncation_notes",
            "assessed_run_key",
            "cross_product_transfer_established",
            "causal_mechanism_proven",
            "release_authorizing",
        ],
        "properties": {
            "payload_type": {"const": "empirical_observation"},
            "observation_kind": {"enum": list(VALID_EMPIRICAL_OBSERVATION_KINDS)},
            "population_or_material": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "unit": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "time_window": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "denominator_definition": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "observed_metrics": {"type": "object", "minProperties": 1},
            "synthetic_fixture": {"type": "boolean"},
            "protocol_deviations": {"type": "array", "items": {"type": "string"}},
            "censoring_or_truncation_notes": {"type": "array", "items": {"type": "string"}},
            "cross_product_transfer_established": {"const": False},
            "causal_mechanism_proven": {"const": False},
            "release_authorizing": {"const": False},
            "preregistered_thresholds": {"type": "object"},
            "stop_rule_fired": {"type": "boolean"},
            "column_withheld_from_v1": {"type": "boolean"},
            "model_uncalibrated_or_failed_benchmark": {"type": "boolean"},
            "source_receipt_path": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "source_receipt_sha256": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
            "assessed_run_key": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
            "notes": {"type": "string"},
        },
    },
    "exploratory_prediction": {
        "title": "Exploratory Prediction Evidence Payload v1",
        "type": "object",
        "additionalProperties": False,
        "required": [
            "payload_type",
            "prediction_engine_ids",
            "reported_scope",
            "raw_run_verified_here",
            "verification_status",
            "assessed_run_key",
            "biological_clearance_granted",
            "silence_reduces_risk",
            "model_out_of_scope",
            "model_uncalibrated_or_failed_benchmark",
            "release_authorizing",
        ],
        "properties": {
            "payload_type": {"const": "exploratory_prediction"},
            "prediction_engine_ids": {
                "type": "array",
                "minItems": 1,
                "items": {"type": "string", "minLength": 1, "pattern": r"\S"},
            },
            "reported_scope": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "raw_run_verified_here": {"type": "boolean"},
            "verification_status": {"enum": list(VALID_EXPLORATORY_VERIFICATION_STATUSES)},
            "biological_clearance_granted": {"const": False},
            "silence_reduces_risk": {"const": False},
            "model_out_of_scope": {"type": "boolean"},
            "model_uncalibrated_or_failed_benchmark": {"type": "boolean"},
            "release_authorizing": {"const": False},
            "public_verifier_path": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "public_verifier_passes_raw_results_none": {"type": "boolean"},
            "reported_constructs": {"type": "array", "items": {"type": "string", "minLength": 1, "pattern": r"\S"}},
            "reported_construct_locks": {"type": "object"},
            "reported_md_scope": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "source_doc": {"type": "string", "minLength": 1, "pattern": r"\S"},
            "assessed_run_key": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
            "notes": {"type": "string"},
        },
    },
}

# Machine-readable JSON Schema (Draft 2020-12) for Stage 2 + Stage 4 claim records.
_TYPED_OPTIONAL_STR_SCHEMA_V1: Dict[str, Any] = {
    "oneOf": [
        {"type": "string", "minLength": 1, "pattern": r"\S"},
        {"type": "null"},
        {
            "type": "object",
            "additionalProperties": False,
            "required": ["state", "value"],
            "properties": {
                "state": {"enum": list(VALID_OPTIONAL_VALUE_STATES)},
                "value": {"type": ["string", "null"]},
            },
            "allOf": [
                {
                    "if": {"properties": {"state": {"const": "present"}}},
                    "then": {"properties": {"value": {"type": "string", "minLength": 1, "pattern": r"\S"}}},
                    "else": {"properties": {"value": {"type": "null"}}},
                }
            ],
        },
    ]
}

_PROVENANCE_NODE_SCHEMA_V1: Dict[str, Any] = {
    "title": "OpenIslet /checks v1 Closed Provenance Node",
    "type": "object",
    "additionalProperties": False,
    "required": ["node_id", "license_class"],
    "properties": {
        "node_id": {"type": "string", "minLength": 1, "pattern": r"\S"},
        "license_class": {"type": "string", "minLength": 1, "pattern": r"\S"},
        "source_path": {"type": "string", "minLength": 1, "pattern": r"\S"},
        "source_sha256": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
        "rule_c3_quarantined": {"type": "boolean"},
        "selection_relied_on_restricted_model": {"type": "boolean"},
        "public_redistribution_permitted": {"type": "boolean"},
        "rights_withdrawn": {"type": "boolean"},
        "private_fingerprint_present": {"type": "boolean"},
        **{
            edge_key: {
                "oneOf": [
                    {"type": "array", "items": {"$ref": "#/$defs/provenance_node_v1"}},
                    {"$ref": "#/$defs/provenance_node_v1"},
                ]
            }
            for edge_key in PROVENANCE_NESTED_KEYS
        },
    },
}

_NO_FORBIDDEN_PRIVATE_KEYS_SCHEMA_V1: Dict[str, Any] = {
    "not": {
        "type": "object",
        "anyOf": [{"required": [priv_k]} for priv_k in PROVENANCE_FORBIDDEN_PRIVATE_KEYS],
    },
    "additionalProperties": {"$ref": "#/$defs/no_forbidden_private_keys_v1"},
    "items": {"$ref": "#/$defs/no_forbidden_private_keys_v1"},
}

CLAIM_RECORD_JSON_SCHEMA_V1: Dict[str, Any] = {
    "$schema": "https://json-schema.org/draft/2020-12/schema",
    "$id": "https://openislet.org/schemas/checks_claim_v1.0.0.json",
    "title": "OpenIslet /checks v1 Claim Record",
    "type": "object",
    "additionalProperties": False,
    "$defs": {
        **{
            f"{ev_type}_payload_v1": subschema
            for ev_type, subschema in EVIDENCE_PAYLOAD_SUBSCHEMAS_V1.items()
        },
        "typed_optional_str_v1": _TYPED_OPTIONAL_STR_SCHEMA_V1,
        "provenance_node_v1": _PROVENANCE_NODE_SCHEMA_V1,
        "no_forbidden_private_keys_v1": _NO_FORBIDDEN_PRIVATE_KEYS_SCHEMA_V1,
    },
    "required": [
        "schema_version",
        "claim_id",
        "claim_statement",
        "evidence_type",
        "subject",
        "context",
        "endpoint",
        "ownership",
        "inputs",
        "assessment_spec",
        "state",
        "run_key",
        "assessment_key",
        "provenance",
        "publication_permission",
        "open_adverse_findings",
        "linked_dispositions",
        "live_odds_delta_pp",
        "odds_mutation_permitted",
    ],
    "properties": {
        "schema_version": {"const": SCHEMA_VERSION},
        "claim_id": {"type": "string", "minLength": 1},
        "claim_statement": {"type": "string", "minLength": 1},
        "display_prose": {"type": "string"},
        "evidence_type": {"enum": list(VALID_EVIDENCE_TYPES)},
        "claimed_inference_tags": {"type": "array", "items": {"type": "string"}},
        "subject": {
            "type": "object",
            "additionalProperties": False,
            "required": ["subject_type", "subject_id"],
            "properties": {
                "subject_type": {"enum": list(VALID_SUBJECT_TYPES)},
                "subject_id": {"type": "string", "minLength": 1, "pattern": r"\S"},
                **{
                    opt_key: {"$ref": "#/$defs/typed_optional_str_v1"}
                    for opt_key in CANONICAL_SUBJECT_OPTIONAL_STR_FIELDS
                },
                "child_subject_ids": {
                    "type": "array",
                    "items": {"type": "string", "minLength": 1, "pattern": r"\S"},
                },
                "archival_non_interchangeable_ids": {
                    "type": "array",
                    "items": {"type": "string", "minLength": 1, "pattern": r"\S"},
                },
            },
        },
        "context": {
            "type": "object",
            "required": ["exclusions"],
            "properties": {
                "exclusions": {"type": "array", "items": {"type": "string"}},
            },
        },
        "endpoint": {
            "type": "object",
            "required": ["endpoint_id"],
            "properties": {
                "endpoint_id": {"type": "string", "minLength": 1},
            },
        },
        "ownership": {
            "type": "object",
            "additionalProperties": False,
            "required": ["owning_source", "decision_it_may_change", "named_reviewer"],
            "properties": {
                "owning_source": {"type": "string", "minLength": 1},
                "decision_it_may_change": {"type": "string", "minLength": 1},
                "named_reviewer": {"type": "string", "minLength": 1},
            },
        },
        "inputs": {"type": "object"},
        "assessment_spec": {"type": "object"},
        "state": {
            "type": "object",
            "additionalProperties": False,
            "required": ["applicability", "execution", "finding", "freshness", "authority"],
            "properties": {
                "applicability": {"enum": list(VALID_APPLICABILITY_STATES)},
                "execution": {"enum": list(VALID_EXECUTION_STATES)},
                "finding": {"enum": list(VALID_FINDING_STATES)},
                "freshness": {"enum": list(VALID_FRESHNESS_STATES)},
                "authority": {"enum": list(VALID_AUTHORITY_STATES)},
            },
        },
        "run_key": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
        "assessment_key": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
        "provenance": {
            "type": "object",
            "additionalProperties": False,
            "required": ["rights_status", "nodes"],
            "properties": {
                "rights_status": {"type": "string", "minLength": 1, "pattern": r"\S"},
                "independent_public_reproducibility_verified": {"type": "boolean"},
                "rule_c3_quarantined": {"type": "boolean"},
                "selection_relied_on_restricted_model": {"type": "boolean"},
                "public_redistribution_permitted": {"type": "boolean"},
                "rights_withdrawn": {"type": "boolean"},
                "private_fingerprint_present": {"type": "boolean"},
                "nodes": {
                    "type": "array",
                    "minItems": 1,
                    "items": {"$ref": "#/$defs/provenance_node_v1"},
                },
            },
        },
        "publication_permission": {
            "type": "object",
            "required": ["permitted", "status", "reasons"],
            "properties": {
                "permitted": {"type": "boolean"},
                "status": {"type": "string", "minLength": 1},
                "reasons": {"type": "array", "items": {"type": "string"}},
                "restricted_node_ids": {"type": "array", "items": {"type": "string"}},
                "withdrawn_node_ids": {"type": "array", "items": {"type": "string"}},
                "text_lint_hits": {"type": "array", "items": {"type": "string"}},
            },
        },
        "open_adverse_findings": {
            "type": "array",
            "items": {
                "type": "object",
                "additionalProperties": False,
                "required": ["finding_id", "finding", "origin_run_key", "origin_assessment_key", "status"],
                "properties": {
                    "finding_id": {"type": "string", "minLength": 1, "pattern": r"\S"},
                    "finding": {"enum": sorted(ADVERSE_OR_OPEN_FINDINGS)},
                    "origin_run_key": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
                    "origin_assessment_key": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
                    "status": {"enum": ["OPEN", "DISCHARGED_BY_LINKED_DISPOSITION"]},
                    "stale_since_input_change": {"type": "boolean"},
                    "stale_since_threshold_change": {"type": "boolean"},
                    "carried_over_assessment_key": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
                    "display_note": {"type": "string"},
                    "disposition_id": {"type": "string", "minLength": 1, "pattern": r"\S"},
                },
                "allOf": [
                    {
                        "if": {"properties": {"status": {"const": "DISCHARGED_BY_LINKED_DISPOSITION"}}},
                        "then": {"required": ["disposition_id"]},
                    },
                    {
                        "if": {"properties": {"status": {"const": "OPEN"}}},
                        "then": {"not": {"required": ["disposition_id"]}},
                    },
                ],
            },
        },
        "linked_dispositions": {
            "type": "array",
            "items": {
                "type": "object",
                "additionalProperties": False,
                "required": [
                    "disposition_id",
                    "target_finding_id",
                    "target_origin_run_key",
                    "target_origin_assessment_key",
                    "reviewer",
                    "decision_id",
                    "rationale",
                    "supporting_evidence_ref",
                    "disposition_action",
                ],
                "properties": {
                    "disposition_id": {"type": "string", "minLength": 1, "pattern": r"\S"},
                    "target_finding_id": {"type": "string", "minLength": 1, "pattern": r"\S"},
                    "target_origin_run_key": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
                    "target_origin_assessment_key": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
                    "reviewer": {"type": "string", "minLength": 1, "pattern": r"\S"},
                    "decision_id": {"type": "string", "minLength": 1, "pattern": r"\S"},
                    "rationale": {"type": "string", "minLength": 1, "pattern": r"\S"},
                    "supporting_evidence_ref": {"type": "string", "minLength": 1, "pattern": r"\S"},
                    "disposition_action": {"enum": list(VALID_DISPOSITION_ACTIONS)},
                },
            },
        },
        "superseded_assessment": {
            "type": "object",
            "additionalProperties": False,
            "required": ["prior_assessment_key", "prior_finding", "prior_freshness", "reassessment_required"],
            "properties": {
                "prior_run_key": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
                "prior_assessment_key": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
                "prior_finding": {"enum": list(VALID_FINDING_STATES)},
                "prior_freshness": {"enum": list(VALID_FRESHNESS_STATES)},
                "reassessment_required": {"type": "boolean"},
            },
        },
        "latest_run_error": {"type": ["string", "null"]},
        "run_error_history": {
            "type": "array",
            "items": {
                "type": "object",
                "required": ["run_key", "error_reason"],
                "properties": {
                    "run_key": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
                    "error_reason": {"type": "string", "minLength": 1},
                },
            },
        },
        "live_odds_delta_pp": {"const": 0.0},
        "odds_mutation_permitted": {"const": False},
        "evidence_payload": {"type": "object"},
    },
    "allOf": [
        {"$ref": "#/$defs/no_forbidden_private_keys_v1"},
        {
            "if": {
                "properties": {
                    "state": {
                        "properties": {
                            "finding": {"enum": sorted(FAVOURABLE_FINDINGS)},
                            "freshness": {"const": "current"},
                        },
                        "required": ["finding", "freshness"],
                    }
                },
                "required": ["state"],
            },
            "then": {
                "properties": {
                    "state": {
                        "properties": {
                            "applicability": {"enum": sorted(APPLICABLE_STATES)},
                            "execution": {"const": "completed"},
                        }
                    }
                }
            },
        },
        {
            "if": {
                "properties": {
                    "state": {
                        "properties": {
                            "finding": {"enum": sorted(FAVOURABLE_FINDINGS)},
                        },
                        "required": ["finding"],
                    }
                },
                "required": ["state"],
            },
            "then": {
                "properties": {
                    "state": {
                        "properties": {
                            "applicability": {
                                "not": {"enum": ["forbidden_out_of_scope", "unknown_applicability"]}
                            }
                        }
                    }
                }
            },
        },
        *[
            {
                "if": {
                    "properties": {
                        "evidence_type": {"const": ev_type},
                        "evidence_payload": {"type": "object", "minProperties": 1},
                    },
                    "required": ["evidence_type", "evidence_payload"],
                },
                "then": {
                    "properties": {
                        "evidence_payload": {"$ref": f"#/$defs/{ev_type}_payload_v1"},
                    },
                },
            }
            for ev_type in VALID_EVIDENCE_TYPES
        ],
    ],
}

# Strict Stage-4+ JSON Schema variant requiring a non-empty per-evidence-type `evidence_payload`.
CLAIM_RECORD_JSON_SCHEMA_V1_STRICT: Dict[str, Any] = {
    **CLAIM_RECORD_JSON_SCHEMA_V1,
    "$id": "https://openislet.org/schemas/checks_claim_v1.0.0_strict.json",
    "title": "OpenIslet /checks v1 Claim Record (Strict Typed Payload Required)",
    "required": list(CLAIM_RECORD_JSON_SCHEMA_V1["required"]) + ["evidence_payload"],
    "properties": {
        **CLAIM_RECORD_JSON_SCHEMA_V1["properties"],
        "evidence_payload": {"type": "object", "minProperties": 1},
    },
}


def _is_nonempty_str(val: Any) -> bool:
    return isinstance(val, str) and len(val.strip()) > 0


def _is_strict_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def _is_strict_number(val: Any) -> bool:
    return (
        isinstance(val, (int, float))
        and not isinstance(val, bool)
        and math.isfinite(float(val))
    )


def _canonicalize_json_value(obj: Any) -> Any:
    """Recursively validate strict RFC 8259 JSON compatibility and normalize -0.0 -> 0.0."""
    if obj is None or isinstance(obj, bool) or isinstance(obj, str):
        return obj
    if isinstance(obj, int):
        return obj
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float {obj!r} is disallowed in canonical JSON hashing")
        return 0.0 if obj == 0.0 else obj
    if isinstance(obj, Mapping):
        out: Dict[str, Any] = {}
        for k, v in sorted(obj.items(), key=lambda kv: str(kv[0])):
            if not isinstance(k, str):
                raise ValueError(f"Canonical JSON mapping keys must be str, got {type(k).__name__}")
            out[k] = _canonicalize_json_value(v)
        return out
    if isinstance(obj, (list, tuple)):
        return [_canonicalize_json_value(x) for x in obj]
    raise ValueError(f"Unsupported type in canonical JSON payload: {type(obj).__name__}")


def canonical_sha256(obj: Any) -> str:
    normalized = _canonicalize_json_value(obj)
    payload = json.dumps(
        normalized,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=False,
        allow_nan=False,
    ).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def _cross_runtime_canonical_number(val: Any) -> str:
    """Serialize any finite JSON number using exact IEEE-754 float64 big-endian hex so
    Python (`int`/`float`) and JavaScript (`number`, `DataView.setFloat64`) produce 100%
    bit-identical digests with zero rounding or `0.0` vs `0` divergence."""
    if isinstance(val, bool):
        raise ValueError("Boolean is not a number")
    if isinstance(val, int):
        if abs(val) > 9007199254740991:
            return f"I:{val}"
        norm = 0.0 if val == 0 else float(val)
        return "F:" + struct.pack(">d", norm).hex()
    if isinstance(val, float):
        if not math.isfinite(val):
            raise ValueError(f"Non-finite float {val!r} disallowed in cross-runtime canonical JSON")
        norm = 0.0 if val == 0.0 else val
        return "F:" + struct.pack(">d", norm).hex()
    raise ValueError(f"Unsupported numeric type: {type(val).__name__}")


def cross_runtime_canonical_json(obj: Any) -> str:
    """Produce a byte-identical canonical JSON string across Python and pure TypeScript/JS."""
    if obj is None:
        return "null"
    if isinstance(obj, bool):
        return "true" if obj else "false"
    if isinstance(obj, str):
        return json.dumps(obj, ensure_ascii=False)
    if isinstance(obj, (int, float)):
        return _cross_runtime_canonical_number(obj)
    if isinstance(obj, Mapping):
        parts: List[str] = []
        for k in sorted(obj.keys()):
            if not isinstance(k, str):
                raise ValueError(f"Mapping key must be str, got {type(k).__name__}")
            parts.append(f"{json.dumps(k, ensure_ascii=False)}:{cross_runtime_canonical_json(obj[k])}")
        return "{" + ",".join(parts) + "}"
    if isinstance(obj, (list, tuple)):
        return "[" + ",".join(cross_runtime_canonical_json(x) for x in obj) + "]"
    raise ValueError(f"Unsupported type in cross-runtime canonical JSON: {type(obj).__name__}")


def cross_runtime_canonical_sha256(obj: Any) -> str:
    return hashlib.sha256(cross_runtime_canonical_json(obj).encode("utf-8")).hexdigest()


def compute_public_bundle_allowlist(manifest: Mapping[str, Any]) -> Set[str]:
    """Dynamically compute the exact public-bundle file allowlist per generate_release_manifest.py:1732-1741.

    Intersects `manifest['artifacts'].keys() | {'manifest.json'}` (and `public_export_file_inventory`
    if present) with `public_package_included_paths` minus `local_research_cache_excluded_from_public_bundle`.
    """
    if not isinstance(manifest, Mapping):
        raise ValueError("manifest must be a mapping")
    artifacts = manifest.get("artifacts")
    if not isinstance(artifacts, Mapping) or len(artifacts) == 0:
        raise ValueError("manifest.artifacts must be a non-empty mapping")
    allow = manifest.get("public_redistribution_allowlist_spec")
    if not isinstance(allow, Mapping):
        raise ValueError("manifest missing public_redistribution_allowlist_spec")
    patterns = allow.get("public_package_included_paths")
    excluded = allow.get("local_research_cache_excluded_from_public_bundle")
    if not isinstance(patterns, list) or not all(isinstance(p, str) for p in patterns):
        raise ValueError("manifest public_package_included_paths must be a list of strings")
    if not isinstance(excluded, list) or not all(isinstance(p, str) for p in excluded):
        raise ValueError("manifest local_research_cache_excluded_from_public_bundle must be a list of strings")

    pinned: Set[str] = {str(k) for k in artifacts.keys()} | {"manifest.json"}
    required = {
        rel
        for rel in pinned
        if any(fnmatch.fnmatchcase(rel, pat) for pat in patterns)
        and not any(fnmatch.fnmatchcase(rel, pat) for pat in excluded)
    }
    pub_inv = manifest.get("public_export_file_inventory")
    if isinstance(pub_inv, list) and all(isinstance(x, str) for x in pub_inv):
        required &= set(pub_inv) | {"manifest.json"}
    elif isinstance(pub_inv, Mapping):
        required &= {str(k) for k in pub_inv.keys()} | {"manifest.json"}
    return required


def load_public_bundle_allowlist(openislet_root: Path) -> Set[str]:
    manifest_path = Path(openislet_root) / "manifest.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"manifest.json not found at {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    return compute_public_bundle_allowlist(manifest)


def make_typed_optional(value: Optional[str], state: Optional[str] = None) -> Dict[str, Any]:
    """Explicitly represent present vs absent vs unresolved vs inapplicable values.

    Guarantees missing/null/unresolved/inapplicable fields are NEVER collapsed into
    identical strings or silently hashed into a shared 'known' subject.
    """
    if value is not None:
        if not _is_nonempty_str(value):
            raise ValueError("Present typed optional value must be a non-empty string")
        resolved_state = state or "present"
        if resolved_state != "present":
            raise ValueError(f"Non-null value cannot carry state={resolved_state!r}")
        return {"state": "present", "value": value.strip()}
    resolved_state = state or "absent"
    if resolved_state not in ("absent", "unresolved", "inapplicable"):
        raise ValueError(f"Null value state must be absent/unresolved/inapplicable, got {resolved_state!r}")
    return {"state": resolved_state, "value": None}


def _normalize_optional_field(key: str, raw: Any) -> Dict[str, Any]:
    """Normalize a raw string/None or typed-optional dict strictly."""
    if isinstance(raw, Mapping):
        extra_opt = sorted(set(raw.keys()) - {"state", "value"})
        if extra_opt:
            raise ValueError(f"Typed optional {key!r} has disallowed extra keys: {extra_opt}")
        if "state" not in raw:
            raise ValueError(f"Mapping for optional field {key!r} must include 'state'")
        st = raw.get("state")
        if st not in VALID_OPTIONAL_VALUE_STATES:
            raise ValueError(f"Invalid optional state for {key}: {st!r}")
        val = raw.get("value")
        if st == "present":
            if not _is_nonempty_str(val):
                raise ValueError(f"Typed optional {key!r} with state='present' must have non-empty str value")
            return {"state": "present", "value": val.strip()}
        if val is not None:
            raise ValueError(f"Typed optional {key!r} with state={st!r} must have value=None, got {val!r}")
        return {"state": st, "value": None}
    if raw is None:
        return {"state": "absent", "value": None}
    if not isinstance(raw, str):
        raise ValueError(f"Optional subject field {key!r} must be str, None, or typed-optional mapping")
    return make_typed_optional(raw, "present")


def _extract_optional_str(subject: Mapping[str, Any], key: str) -> Tuple[str, Optional[str]]:
    """Safely extract (state, stripped_value_or_None) from raw or typed-optional subject field."""
    norm = _normalize_optional_field(key, subject.get(key))
    return norm["state"], norm["value"]


def canonicalize_subject_for_hash(subject: Mapping[str, Any]) -> Dict[str, Any]:
    """Canonicalize typed subject under one closed schema without collapsing missing/null fields."""
    if not isinstance(subject, Mapping):
        raise ValueError("subject must be a mapping")
    unknown_keys = sorted(set(subject.keys()) - CANONICAL_SUBJECT_ALLOWED_KEYS)
    if unknown_keys:
        raise ValueError(f"subject has disallowed additionalProperties: {unknown_keys}")
    stype = subject.get("subject_type")
    sid = subject.get("subject_id")
    if stype not in VALID_SUBJECT_TYPES:
        raise ValueError(f"Invalid subject_type: {stype!r}")
    if not _is_nonempty_str(sid):
        raise ValueError("subject_id must be a non-empty string (cannot hash missing/null subject)")

    sid_clean = sid.strip()

    opt_normalized: Dict[str, Dict[str, Any]] = {
        field_key: _normalize_optional_field(field_key, subject.get(field_key))
        for field_key in CANONICAL_SUBJECT_OPTIONAL_STR_FIELDS
    }

    # Preserve track2_v2_arm_id explicitly: ANY null state (absent/unresolved/inapplicable,
    # whether passed raw as None or via make_typed_optional) is bound to subject_id so two
    # distinct products with null track2_v2_arm_id can NEVER collide on a null join key.
    t2_canonical = dict(opt_normalized["track2_v2_arm_id"])
    if t2_canonical["value"] is None:
        t2_canonical["bound_subject_id"] = sid_clean
    opt_normalized["track2_v2_arm_id"] = t2_canonical

    child_ids = subject.get("child_subject_ids")
    if child_ids is None:
        child_list: List[str] = []
    elif isinstance(child_ids, (list, tuple)):
        if not all(_is_nonempty_str(c) for c in child_ids):
            raise ValueError("child_subject_ids must contain only non-empty strings")
        stripped_children = [c.strip() for c in child_ids]
        if len(set(stripped_children)) != len(stripped_children):
            raise ValueError("child_subject_ids must not contain duplicate IDs")
        if sid_clean in stripped_children:
            raise ValueError(f"subject_id {sid_clean!r} cannot appear in its own child_subject_ids")
        child_list = sorted(stripped_children)
    else:
        raise ValueError("child_subject_ids must be a list of strings")

    parent_val = opt_normalized["parent_subject_id"]["value"]
    if parent_val is not None and parent_val == sid_clean:
        raise ValueError(f"subject_id {sid_clean!r} cannot be its own parent_subject_id")
    if parent_val is not None and parent_val in child_list:
        raise ValueError(
            f"parent_subject_id {parent_val!r} cannot simultaneously appear in child_subject_ids"
        )

    archival_ids = subject.get("archival_non_interchangeable_ids")
    if archival_ids is None:
        archival_list: List[str] = []
    elif isinstance(archival_ids, (list, tuple)):
        if not all(_is_nonempty_str(a) for a in archival_ids):
            raise ValueError("archival_non_interchangeable_ids must contain only non-empty strings")
        stripped_arch = [a.strip() for a in archival_ids]
        if len(set(stripped_arch)) != len(stripped_arch):
            raise ValueError("archival_non_interchangeable_ids must not contain duplicate IDs")
        archival_list = sorted(stripped_arch)
    else:
        raise ValueError("archival_non_interchangeable_ids must be a list of strings")

    # Refuse contradictory self-listing or hierarchy collision inside archival_non_interchangeable_ids
    self_ids = {sid_clean}
    for k in ("product_id", "product_variant_id", "track2_v2_arm_id", "parent_subject_id"):
        v = opt_normalized[k]["value"]
        if v is not None:
            self_ids.add(v)
    self_ids.update(child_list)
    if set(archival_list) & self_ids:
        raise ValueError(
            f"archival_non_interchangeable_ids conflicts with subject's own identity {sorted(set(archival_list) & self_ids)}"
        )

    # Reject ambiguous aliases and invalid OpenIslet registry identity combinations (ASTRA-R01-05)
    prod_val = opt_normalized["product_id"]["value"]
    pvar_val = opt_normalized["product_variant_id"]["value"]
    t2_val = opt_normalized["track2_v2_arm_id"]["value"]

    for amb_field, amb_val in (("product_id", prod_val), ("product_variant_id", pvar_val)):
        if amb_val in ("Open-S", "Open-M", "Open-C", "Open-N"):
            raise ValueError(
                f"Ambiguous arm alias {amb_val!r} cannot be used as {amb_field}; specify explicit product/revision ID"
            )

    if prod_val in ("ISLET1_OPEN_MATCH_V1", "ISLET1_OPEN_OHAPLO_V1") or pvar_val in (
        "ISLET1_OPEN_MATCH_V1",
        "ISLET1_OPEN_OHAPLO_V1",
    ):
        if t2_val is not None:
            raise ValueError(
                f"Invalid registry combination: Open-M ({prod_val or pvar_val!r}) has null track2_v2_arm_id, got {t2_val!r}"
            )
    if (prod_val == "ISLET1_OPEN_DOPEN_V1" or pvar_val == "ISLET1_OPEN_DOPEN_V1") and t2_val == "D-Open-v2":
        raise ValueError(
            "Invalid registry combination: archival ISLET1_OPEN_DOPEN_V1 cannot pair with track2_v2_arm_id='D-Open-v2'"
        )
    if {prod_val, pvar_val} == {"ISLET1_DESIGN_A_V080_REF", "ISLET1_DESIGN_A_V090_TBP_CANDIDATE"}:
        raise ValueError(
            "Invalid registry combination: frozen ISLET1_DESIGN_A_V080_REF cannot pair with ISLET1_DESIGN_A_V090_TBP_CANDIDATE"
        )
    if prod_val == "D-Open-v2" and t2_val is not None and t2_val != "D-Open-v2":
        raise ValueError(
            f"Invalid registry combination: product_id='D-Open-v2' conflicts with track2_v2_arm_id={t2_val!r}"
        )
    if prod_val == "X-Open-v2" and t2_val is not None and t2_val != "X-Open-v2":
        raise ValueError(
            f"Invalid registry combination: product_id='X-Open-v2' conflicts with track2_v2_arm_id={t2_val!r}"
        )
    if prod_val == "O-Null-v2" and t2_val is not None and t2_val != "O-Null-v2":
        raise ValueError(
            f"Invalid registry combination: product_id='O-Null-v2' conflicts with track2_v2_arm_id={t2_val!r}"
        )

    return {
        "subject_type": stype,
        "subject_id": sid_clean,
        **opt_normalized,
        "child_subject_ids": child_list,
        "archival_non_interchangeable_ids": archival_list,
    }


def _require_mapping_or_empty(container: Mapping[str, Any], key: str) -> Dict[str, Any]:
    val = container.get(key)
    if val is None:
        return {}
    if not isinstance(val, Mapping):
        raise ValueError(f"inputs.{key} must be a mapping when provided, got {type(val).__name__}")
    return dict(sorted(val.items()))


def compute_run_key(
    subject: Mapping[str, Any],
    inputs: Mapping[str, Any],
) -> str:
    """Compute the scientific RUN KEY.

    Covers actual inputs, raw source digests, canonicalized consumed fields (with units,
    ordered relationships, coordinate conventions, multiplicity, schema version), reference
    snapshots, code/runtime, configuration, model and stochastic settings.

    PROSE-ONLY / DISPLAY WORDING FIELDS ARE EXPLICITLY EXCLUDED.
    """
    if not isinstance(inputs, Mapping):
        raise ValueError("inputs must be a mapping")
    canonical_subject = canonicalize_subject_for_hash(subject)

    ordered_rel = inputs.get("ordered_relationships")
    if ordered_rel is None:
        ordered_list: List[Any] = []
    elif isinstance(ordered_rel, (list, tuple)):
        ordered_list = list(ordered_rel)
    else:
        raise ValueError("inputs.ordered_relationships must be a list/tuple, not a bare string or scalar")

    multiplicity = inputs.get("multiplicity", 1)
    if not _is_strict_int(multiplicity) or multiplicity < 1:
        raise ValueError(f"inputs.multiplicity must be a strict positive int, got {multiplicity!r}")

    coord_conv = inputs.get("coordinate_convention")
    if coord_conv is None:
        coord_conv = "unspecified"
    elif not _is_nonempty_str(coord_conv):
        raise ValueError("inputs.coordinate_convention must be a non-empty string when provided")

    input_sv = inputs.get("input_schema_version")
    if input_sv is None:
        input_sv = SCHEMA_VERSION
    elif not _is_nonempty_str(input_sv):
        raise ValueError("inputs.input_schema_version must be a non-empty string when provided")

    scientific_payload = {
        "key_domain": "OPENISLET_CHECKS_RUN_KEY_V1",
        "subject": canonical_subject,
        "raw_source_digests": _require_mapping_or_empty(inputs, "raw_source_digests"),
        "consumed_fields": _require_mapping_or_empty(inputs, "consumed_fields"),
        "units": _require_mapping_or_empty(inputs, "units"),
        "coordinate_convention": coord_conv,
        "ordered_relationships": ordered_list,
        "multiplicity": multiplicity,
        "input_schema_version": input_sv,
        "reference_snapshots": _require_mapping_or_empty(inputs, "reference_snapshots"),
        "code_and_runtime": _require_mapping_or_empty(inputs, "code_and_runtime"),
        "configuration": _require_mapping_or_empty(inputs, "configuration"),
        "model_and_stochastic_settings": _require_mapping_or_empty(inputs, "model_and_stochastic_settings"),
    }
    return canonical_sha256(scientific_payload)


def compute_assessment_key(
    run_key: str,
    claim_id: str,
    assessment_spec: Mapping[str, Any],
) -> str:
    """Compute the ASSESSMENT KEY separately from RUN KEY.

    Covers run_key, claim_id, rule_id/rule_version, threshold_spec, applicability_spec,
    and calibration_spec. Changing a threshold or rule reinterprets the same run_key
    without falsely presenting a stale favourable assessment as current.
    """
    if not isinstance(run_key, str) or not re.fullmatch(r"[0-9a-f]{64}", run_key):
        raise ValueError("run_key must be a 64-hex SHA-256 string")
    if not _is_nonempty_str(claim_id):
        raise ValueError("claim_id must be a non-empty string")
    if not isinstance(assessment_spec, Mapping):
        raise ValueError("assessment_spec must be a mapping")

    payload = {
        "key_domain": "OPENISLET_CHECKS_ASSESSMENT_KEY_V1",
        "run_key": run_key,
        "claim_id": claim_id.strip(),
        "rule_id": assessment_spec.get("rule_id"),
        "rule_version": assessment_spec.get("rule_version"),
        "threshold_spec": _require_mapping_or_empty(assessment_spec, "threshold_spec"),
        "applicability_spec": _require_mapping_or_empty(assessment_spec, "applicability_spec"),
        "calibration_spec": _require_mapping_or_empty(assessment_spec, "calibration_spec"),
    }
    return canonical_sha256(payload)


def _normalize_license_class(raw_license: Any) -> str:
    if not isinstance(raw_license, str):
        return ""
    cleaned = re.sub(r"[\s_]+", "-", raw_license.strip().upper())
    cleaned = re.sub(r"-+", "-", cleaned)
    return cleaned


def _is_restricted_license(normalized_lic: str) -> bool:
    if not normalized_lic:
        return True
    if normalized_lic in RESTRICTED_LICENSE_CLASSES:
        return True
    for tok in RESTRICTED_LICENSE_TOKENS:
        if tok in normalized_lic:
            return True
    return normalized_lic not in PERMITTED_PUBLIC_LICENSE_CLASSES


def _collect_strings_recursive(obj: Any, acc: List[str]) -> None:
    if isinstance(obj, str):
        if obj:
            acc.append(obj)
    elif isinstance(obj, Mapping):
        for k, v in obj.items():
            if isinstance(k, str):
                acc.append(k)
            _collect_strings_recursive(v, acc)
    elif isinstance(obj, (list, tuple)):
        for item in obj:
            _collect_strings_recursive(item, acc)


def _extract_public_text_fields(record: Mapping[str, Any]) -> List[str]:
    """Extract all public-facing text surfaces from a claim record for secondary C3 lint."""
    fields: List[str] = []
    for key in (
        "claim_statement",
        "display_prose",
        "subject",
        "context",
        "endpoint",
        "ownership",
        "evidence_payload",
        "open_adverse_findings",
        "linked_dispositions",
    ):
        if key in record and record[key] is not None:
            _collect_strings_recursive(record[key], fields)
    return fields


def _extract_source_path_from_node_id(node_id: str) -> Optional[str]:
    """Extract a repository/file path from a source-bearing provenance node_id.

    Handles both `src:<path>` (e.g. `src:data/dossiers/29288549.json`, `src:CLAUDE.md`)
    and bare path-like node IDs containing `/` or `\\` or recognized file extensions,
    while leaving logical non-path identifiers (e.g. `src:openislet_ceg_R1_0112_M0276_M0124`,
    `n1`, `leaf_pub`) as None.
    """
    if not _is_nonempty_str(node_id):
        return None
    raw = node_id.strip()
    candidate = raw[4:].strip() if raw.startswith("src:") else raw
    if not candidate:
        return None
    if "/" in candidate or "\\" in candidate:
        return candidate
    if _FILE_PATH_EXTENSION_RE.search(candidate):
        return candidate
    return None


def scan_record_for_forbidden_private_exports(
    obj: Any,
    *,
    allow_private_local: bool = False,
    check_excluded_paths: bool = False,
) -> Tuple[List[str], List[str]]:
    """Recursively scan an entire claim record (or export object) for:
      1. Forbidden private keys at ANY nesting depth (`private_sha256`, `quarantined_sha256`,
         `private_fingerprint`, `private_archive_sha256`), even when value is None/""/False.
      2. Excluded private path references (e.g. `data/dossiers/`, `CLAUDE.md`,
         `PROJECT-DECISIONS-LOG.md`, `clinical_trials_sc_islets_specific.json`,
         `islet1_candidate_stack_rankings.json`, or host user path markers) when
         `check_excluded_paths=True` and `not allow_private_local`.

    Returns `(forbidden_key_hits, excluded_path_hits)`.
    """
    forbidden_key_hits: List[str] = []
    excluded_path_hits: List[str] = []
    visited: Set[int] = set()

    def _walk(node: Any, loc: str) -> None:
        if isinstance(node, Mapping):
            oid = id(node)
            if oid in visited:
                return
            visited.add(oid)
            for k, v in node.items():
                ks = str(k)
                child_loc = f"{loc}.{ks}" if loc else ks
                if ks in PROVENANCE_FORBIDDEN_PRIVATE_KEY_SET:
                    forbidden_key_hits.append(f"{child_loc} (forbidden key {ks!r})")
                if check_excluded_paths and not allow_private_local:
                    if _HOST_USER_PATH_MARKER in ks:
                        excluded_path_hits.append(f"{child_loc} (host user path in key)")
                    for pat in EXCLUDED_PRIVATE_PATH_PATTERNS:
                        if pat.search(ks):
                            excluded_path_hits.append(f"{child_loc} (excluded private path in key {ks!r})")
                            break
                _walk(v, child_loc)
        elif isinstance(node, (list, tuple)):
            oid = id(node)
            if oid in visited:
                return
            visited.add(oid)
            for idx, item in enumerate(node):
                _walk(item, f"{loc}[{idx}]")
        elif isinstance(node, str) and check_excluded_paths and not allow_private_local:
            if _HOST_USER_PATH_MARKER in node:
                excluded_path_hits.append(f"{loc} (host user path marker)")
            for pat in EXCLUDED_PRIVATE_PATH_PATTERNS:
                if pat.search(node):
                    excluded_path_hits.append(f"{loc} (excluded private path pattern {pat.pattern!r})")
                    break

    _walk(obj, "")
    return forbidden_key_hits, excluded_path_hits


def _strip_cosmetic_evidence_keys(obj: Any) -> Any:
    """Recursively remove cosmetic prose/label keys so cosmetic edits alone cannot masquerade
    as a newly computed scientific run receipt."""
    if isinstance(obj, Mapping):
        return {
            str(k): _strip_cosmetic_evidence_keys(v)
            for k, v in obj.items()
            if str(k) not in COSMETIC_EVIDENCE_PAYLOAD_KEYS
        }
    if isinstance(obj, (list, tuple)):
        return [_strip_cosmetic_evidence_keys(item) for item in obj]
    return obj


def _extract_semantic_evidence_receipt(
    evidence_type: str,
    payload: Mapping[str, Any],
) -> Dict[str, Any]:
    """Project an evidence_payload strictly onto its CLOSED per-type semantic receipt keys
    (ASTRA-R03-04). Any unrecognized cosmetic field (e.g. observed_summary.caption) is ignored."""
    allowed_top = SEMANTIC_EVIDENCE_RECEIPT_KEYS_BY_TYPE.get(evidence_type)
    if not allowed_top:
        return {}
    projected: Dict[str, Any] = {}
    for k in sorted(allowed_top):
        if k not in payload:
            continue
        val = payload[k]
        if (
            evidence_type == "exact_assertion"
            and k == "observed_summary"
            and isinstance(val, Mapping)
        ):
            ak = str(payload.get("assertion_kind") or "")
            allowed_obs = EXACT_OBSERVED_SUMMARY_ALLOWED_KEYS_BY_KIND.get(ak)
            if allowed_obs is not None:
                projected[k] = {
                    str(ok): ov for ok, ov in val.items() if str(ok) in allowed_obs
                }
            else:
                projected[k] = _strip_cosmetic_evidence_keys(val)
        else:
            projected[k] = val
    return projected


def evaluate_publication_permission(
    provenance: Mapping[str, Any],
    public_text_fields: Sequence[str] = (),
    *,
    raw_source_digests: Optional[Mapping[str, Any]] = None,
    public_allowlist: Optional[Iterable[str]] = None,
    claim_record: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    """Evaluate PUBLICATION PERMISSION & Rule C3 provenance gate independently at export.

    Enforces a strictly CLOSED recursive provenance grammar (`additionalProperties: False`),
    root-level flag & root-vs-node consistency checks, 3-color DFS cycle detection
    (distinguishing active GRAY cycles including self-loops -> DENY from shared BLACK DAG
    nodes with consistent source identities), source-bearing `node_id` & `source_path`
    allowlist/dependency verification, recursive deep forbidden-private-key & excluded-path
    scanning across the entire claim record, and secondary text-lint backstop.
    """
    reasons: List[str] = []
    if not isinstance(provenance, Mapping):
        return {
            "permitted": False,
            "status": "DENIED_MISSING_PROVENANCE",
            "reasons": ["Missing provenance object (fail-closed)."],
            "restricted_node_ids": [],
            "withdrawn_node_ids": [],
            "text_lint_hits": [],
        }

    restricted_nodes: List[str] = []
    withdrawn_nodes: List[str] = []
    private_local_denied = False
    c3_or_restricted_hit = False

    # 1. Closed root provenance grammar: reject ANY unknown/unsupported root keys (e.g. root upstream_nodes!)
    unknown_root_keys = sorted(set(provenance.keys()) - PROVENANCE_ROOT_ALLOWED_KEYS)
    if unknown_root_keys:
        reasons.append(
            f"Provenance root contains disallowed/unsupported fields {unknown_root_keys} (closed grammar fail-closed)."
        )
        restricted_nodes.append("PROVENANCE_ROOT_SCHEMA")
        c3_or_restricted_hit = True

    # 2. Enforce root-level boolean flags & types (selection_relied_on_restricted_model=True at root -> DENY!)
    for bflag in PROVENANCE_ROOT_BOOL_FLAGS:
        if bflag in provenance and not isinstance(provenance.get(bflag), bool):
            reasons.append(f"Provenance root flag {bflag!r} must be a strict boolean (fail-closed).")
            restricted_nodes.append("PROVENANCE_ROOT_SCHEMA")
            c3_or_restricted_hit = True

    if provenance.get("rule_c3_quarantined") is True:
        reasons.append("Provenance root declares rule_c3_quarantined=True (Rule C3).")
        restricted_nodes.append("PROVENANCE_ROOT")
        c3_or_restricted_hit = True
    if provenance.get("selection_relied_on_restricted_model") is True:
        reasons.append("Provenance root declares selection_relied_on_restricted_model=True (Rule C3).")
        restricted_nodes.append("PROVENANCE_ROOT")
        c3_or_restricted_hit = True
    if provenance.get("private_fingerprint_present") is True:
        reasons.append("Provenance root declares private_fingerprint_present=True (Rule C3).")
        restricted_nodes.append("PROVENANCE_ROOT")
        c3_or_restricted_hit = True
    if provenance.get("public_redistribution_permitted") is False:
        reasons.append("Provenance root declares public_redistribution_permitted=False (fail-closed).")
        restricted_nodes.append("PROVENANCE_ROOT")
    if provenance.get("rights_withdrawn") is True:
        reasons.append("Provenance root declares rights_withdrawn=True.")
        withdrawn_nodes.append("PROVENANCE_ROOT")

    nodes = provenance.get("nodes")
    if not isinstance(nodes, list) or len(nodes) == 0:
        return {
            "permitted": False,
            "status": "DENIED_MISSING_PROVENANCE",
            "reasons": reasons + ["Provenance must declare at least one upstream source node (fail-closed)."],
            "restricted_node_ids": sorted(set(restricted_nodes)),
            "withdrawn_node_ids": sorted(set(withdrawn_nodes)),
            "text_lint_hits": [],
        }

    allow_set: Optional[Set[str]] = set(public_allowlist) if public_allowlist is not None else None
    disallowed_sources: List[str] = []
    prov_rights_status = provenance.get("rights_status")
    is_private_local_record = prov_rights_status == "private_local_only"
    raw_digests_map: Optional[Mapping[str, Any]] = (
        raw_source_digests if isinstance(raw_source_digests, Mapping) and len(raw_source_digests) > 0 else None
    )

    # 3-color DFS state: 0=WHITE (unvisited), 1=GRAY (active stack -> cycle!), 2=BLACK (completed DAG node)
    obj_color: Dict[int, int] = {}
    active_node_ids: Set[str] = set()
    node_identity_map: Dict[str, Tuple[Any, ...]] = {}
    any_node_restricted_model = False
    any_node_c3_quarantined = False
    any_node_not_redistributable = False
    any_node_withdrawn = False
    any_node_private_fingerprint = False

    def _edge_signature(node_map: Mapping[str, Any]) -> Tuple[Tuple[str, Tuple[str, ...]], ...]:
        sig_parts: List[Tuple[str, Tuple[str, ...]]] = []
        for nk in PROVENANCE_NESTED_KEYS:
            if nk not in node_map:
                continue
            val = node_map.get(nk)
            if isinstance(val, Mapping):
                cid = val.get("node_id")
                sig_parts.append((nk, (cid.strip() if _is_nonempty_str(cid) else "<invalid>",)))
            elif isinstance(val, list):
                cids = tuple(
                    c.get("node_id").strip() if isinstance(c, Mapping) and _is_nonempty_str(c.get("node_id")) else "<invalid>"
                    for c in val
                )
                sig_parts.append((nk, cids))
            else:
                sig_parts.append((nk, ("<invalid_container>",)))
        return tuple(sig_parts)

    def _walk_node(node: Any, path_label: str) -> None:
        nonlocal c3_or_restricted_hit, private_local_denied, any_node_restricted_model, any_node_c3_quarantined
        nonlocal any_node_not_redistributable, any_node_withdrawn, any_node_private_fingerprint
        if not isinstance(node, Mapping):
            reasons.append(f"Provenance node {path_label} is not a mapping (fail-closed).")
            restricted_nodes.append(path_label)
            c3_or_restricted_hit = True
            return

        oid = id(node)
        state = obj_color.get(oid, 0)
        raw_nid = node.get("node_id")
        nid = raw_nid.strip() if _is_nonempty_str(raw_nid) else path_label

        if state == 1:
            reasons.append(f"Provenance graph contains an active cycle involving node {nid!r} (fail-closed).")
            restricted_nodes.append(f"CYCLE:{nid}")
            c3_or_restricted_hit = True
            return
        if state == 2:
            # Shared BLACK DAG node already validated; safe DAG reuse.
            return

        if not _is_nonempty_str(raw_nid):
            reasons.append(f"Provenance node {path_label} missing non-empty node_id (fail-closed).")
            restricted_nodes.append(path_label)
            c3_or_restricted_hit = True
        elif nid in active_node_ids:
            reasons.append(f"Provenance graph contains an active node_id cycle on {nid!r} (fail-closed).")
            restricted_nodes.append(f"CYCLE:{nid}")
            c3_or_restricted_hit = True
            return

        obj_color[oid] = 1
        if _is_nonempty_str(raw_nid):
            active_node_ids.add(nid)
        try:
            # Closed node grammar: reject ANY presence of forbidden private keys (even None/""/False)
            # AND any unknown/unsupported keys (e.g. child `nodes` key), matching Draft 2020-12!
            for priv_key in PROVENANCE_FORBIDDEN_PRIVATE_KEYS:
                if priv_key in node:
                    reasons.append(f"Provenance node {nid} carries forbidden private key {priv_key!r} (Rule C3).")
                    restricted_nodes.append(nid)
                    c3_or_restricted_hit = True

            unknown_node_keys = sorted(
                set(node.keys()) - PROVENANCE_NODE_ALLOWED_KEYS - set(PROVENANCE_FORBIDDEN_PRIVATE_KEYS)
            )
            if unknown_node_keys:
                reasons.append(
                    f"Provenance node {nid} contains disallowed/unsupported fields {unknown_node_keys} "
                    "(closed grammar fail-closed)."
                )
                restricted_nodes.append(nid)
                c3_or_restricted_hit = True

            for bflag in PROVENANCE_NODE_BOOL_FLAGS:
                if bflag in node and not isinstance(node.get(bflag), bool):
                    reasons.append(f"Provenance node {nid} flag {bflag!r} must be strict bool (fail-closed).")
                    restricted_nodes.append(nid)
                    c3_or_restricted_hit = True

            raw_lic = node.get("license_class")
            norm_lic = _normalize_license_class(raw_lic)
            if not norm_lic:
                reasons.append(f"Provenance node {nid} missing license_class (fail-closed).")
                restricted_nodes.append(nid)
                c3_or_restricted_hit = True
            elif norm_lic == "PRIVATE-LOCAL-WORKSPACE" and provenance.get("rights_status") == "private_local_only":
                reasons.append(
                    f"Provenance node {nid} is marked PRIVATE-LOCAL-WORKSPACE (excluded from all public projections)."
                )
                restricted_nodes.append(nid)
                private_local_denied = True
            elif _is_restricted_license(norm_lic):
                reasons.append(
                    f"Provenance node {nid} carries non-permitted/restricted license_class={raw_lic!r} "
                    f"(normalized={norm_lic!r})."
                )
                restricted_nodes.append(nid)
                c3_or_restricted_hit = True

            src_path = node.get("source_path")
            inferred_path = _extract_source_path_from_node_id(nid) if _is_nonempty_str(raw_nid) else None
            effective_src_path: Optional[str] = None
            if src_path is not None:
                if not _is_nonempty_str(src_path):
                    reasons.append(f"Provenance node {nid} has invalid source_path (fail-closed).")
                    restricted_nodes.append(nid)
                    c3_or_restricted_hit = True
                else:
                    clean_sp = src_path.strip()
                    effective_src_path = clean_sp
                    if inferred_path is not None and inferred_path != clean_sp:
                        reasons.append(
                            f"Provenance node {nid} source_path={clean_sp!r} disagrees with path inferred from node_id ({inferred_path!r})."
                        )
                        restricted_nodes.append(nid)
                        c3_or_restricted_hit = True
            elif inferred_path is not None:
                effective_src_path = inferred_path

            if effective_src_path is not None:
                if allow_set is not None and effective_src_path not in allow_set:
                    reasons.append(
                        f"Provenance node {nid} references non-public source path {effective_src_path!r} outside the public bundle allowlist."
                    )
                    disallowed_sources.append(effective_src_path)
                    restricted_nodes.append(f"NON_PUBLIC_SOURCE:{effective_src_path}")
                elif not is_private_local_record:
                    for priv_pat in EXCLUDED_PRIVATE_PATH_PATTERNS:
                        if priv_pat.search(effective_src_path) or _HOST_USER_PATH_MARKER in effective_src_path:
                            reasons.append(
                                f"Provenance node {nid} references excluded private path {effective_src_path!r}."
                            )
                            disallowed_sources.append(effective_src_path)
                            restricted_nodes.append(f"NON_PUBLIC_SOURCE:{effective_src_path}")
                            break
                if (
                    raw_digests_map is not None
                    and not is_private_local_record
                    and effective_src_path not in raw_digests_map
                ):
                    reasons.append(
                        f"Provenance node {nid} references source path {effective_src_path!r} absent from inputs.raw_source_digests."
                    )
                    disallowed_sources.append(effective_src_path)
                    restricted_nodes.append(f"UNDECLARED_PROVENANCE_SOURCE:{effective_src_path}")
            elif _is_nonempty_str(raw_nid) and not is_private_local_record:
                for priv_pat in EXCLUDED_PRIVATE_PATH_PATTERNS:
                    if priv_pat.search(nid) or _HOST_USER_PATH_MARKER in nid:
                        reasons.append(
                            f"Provenance node {nid} carries excluded private source identifier."
                        )
                        disallowed_sources.append(nid)
                        restricted_nodes.append(f"NON_PUBLIC_SOURCE:{nid}")
                        break

            src_sha = node.get("source_sha256")
            if src_sha is not None and (not isinstance(src_sha, str) or not re.fullmatch(r"[0-9a-f]{64}", src_sha)):
                reasons.append(f"Provenance node {nid} has invalid source_sha256 (fail-closed).")
                restricted_nodes.append(nid)
                c3_or_restricted_hit = True
            elif (
                src_sha is not None
                and effective_src_path is not None
                and raw_digests_map is not None
                and effective_src_path in raw_digests_map
                and raw_digests_map[effective_src_path] != src_sha
            ):
                reasons.append(
                    f"Provenance node {nid} source_sha256 mismatches inputs.raw_source_digests[{effective_src_path!r}]."
                )
                restricted_nodes.append(nid)
                c3_or_restricted_hit = True

            # Require unique consistent source identities AND upstream edge declarations per node_id!
            if _is_nonempty_str(raw_nid):
                ident_sig = (
                    norm_lic,
                    src_path.strip() if isinstance(src_path, str) else None,
                    src_sha,
                    node.get("rule_c3_quarantined"),
                    node.get("selection_relied_on_restricted_model"),
                    node.get("public_redistribution_permitted"),
                    node.get("rights_withdrawn"),
                    node.get("private_fingerprint_present"),
                    _edge_signature(node),
                )
                prev_sig = node_identity_map.get(nid)
                if prev_sig is not None and prev_sig != ident_sig:
                    reasons.append(
                        f"Provenance node {nid!r} has conflicting source identity declarations across DAG branches."
                    )
                    restricted_nodes.append(nid)
                    c3_or_restricted_hit = True
                else:
                    node_identity_map[nid] = ident_sig

            if node.get("rule_c3_quarantined") is True:
                reasons.append(f"Provenance node {nid} is quarantined under Rule C3.")
                restricted_nodes.append(nid)
                c3_or_restricted_hit = True
                any_node_c3_quarantined = True
            if node.get("selection_relied_on_restricted_model") is True:
                reasons.append(
                    f"Provenance node {nid} selection/ranking depended on a restricted model (Rule C3)."
                )
                restricted_nodes.append(nid)
                c3_or_restricted_hit = True
                any_node_restricted_model = True
            if node.get("public_redistribution_permitted") is not True:
                reasons.append(
                    f"Provenance node {nid} lacks explicit public_redistribution_permitted=True (fail-closed)."
                )
                restricted_nodes.append(nid)
                any_node_not_redistributable = True
            if node.get("rights_withdrawn") is True:
                reasons.append(f"Provenance node {nid} has withdrawn publication rights.")
                withdrawn_nodes.append(nid)
                any_node_withdrawn = True
            if node.get("private_fingerprint_present") is True:
                reasons.append(f"Provenance node {nid} embeds a private quarantined fingerprint (Rule C3).")
                restricted_nodes.append(nid)
                c3_or_restricted_hit = True
                any_node_private_fingerprint = True

            # Recurse into EVERY allowed upstream provenance edge
            for nested_key in PROVENANCE_NESTED_KEYS:
                if nested_key not in node:
                    continue
                nested = node.get(nested_key)
                if nested is None:
                    reasons.append(f"Provenance node {nid}.{nested_key} must not be null (fail-closed).")
                    restricted_nodes.append(nid)
                    c3_or_restricted_hit = True
                    continue
                if isinstance(nested, Mapping):
                    _walk_node(nested, f"{nid}.{nested_key}")
                elif isinstance(nested, list):
                    for cidx, child in enumerate(nested):
                        _walk_node(child, f"{nid}.{nested_key}[{cidx}]")
                else:
                    reasons.append(f"Provenance node {nid}.{nested_key} has invalid container type (fail-closed).")
                    restricted_nodes.append(nid)
                    c3_or_restricted_hit = True
        finally:
            if _is_nonempty_str(raw_nid):
                active_node_ids.discard(nid)
            obj_color[oid] = 2

    for idx, top_node in enumerate(nodes):
        _walk_node(top_node, f"node[{idx}]")

    # 3. Root-vs-node conflicting flag checks
    if provenance.get("selection_relied_on_restricted_model") is False and any_node_restricted_model:
        reasons.append("Conflicting provenance flags: root selection_relied_on_restricted_model=False vs restricted node.")
        restricted_nodes.append("PROVENANCE_ROOT_CONFLICT")
        c3_or_restricted_hit = True
    if provenance.get("rule_c3_quarantined") is False and any_node_c3_quarantined:
        reasons.append("Conflicting provenance flags: root rule_c3_quarantined=False vs quarantined node.")
        restricted_nodes.append("PROVENANCE_ROOT_CONFLICT")
        c3_or_restricted_hit = True
    if provenance.get("public_redistribution_permitted") is True and any_node_not_redistributable:
        reasons.append("Conflicting provenance flags: root public_redistribution_permitted=True vs non-redistributable node.")
        restricted_nodes.append("PROVENANCE_ROOT_CONFLICT")
        c3_or_restricted_hit = True
    if provenance.get("rights_withdrawn") is False and any_node_withdrawn:
        reasons.append("Conflicting provenance flags: root rights_withdrawn=False vs withdrawn node.")
        withdrawn_nodes.append("PROVENANCE_ROOT_CONFLICT")
    if provenance.get("private_fingerprint_present") is False and any_node_private_fingerprint:
        reasons.append("Conflicting provenance flags: root private_fingerprint_present=False vs node private_fingerprint_present=True.")
        restricted_nodes.append("PROVENANCE_ROOT_CONFLICT")
        c3_or_restricted_hit = True

    if provenance.get("independent_public_reproducibility_verified") is not True:
        reasons.append(
            "Public assertion lacks independent_public_reproducibility_verified=True from permitted public sources alone."
        )
        restricted_nodes.append("REPRODUCIBILITY_GATE")

    rights_status = provenance.get("rights_status")
    if rights_status == "rights_withdrawn":
        reasons.append("Record publication rights have been withdrawn.")
        withdrawn_nodes.append("RECORD_RIGHTS")
    elif rights_status == "private_local_only":
        reasons.append("Record rights_status='private_local_only' is excluded from all public projections and snapshots.")
        restricted_nodes.append("PRIVATE_LOCAL_ONLY")
        private_local_denied = True
    elif rights_status != "permitted_public":
        reasons.append(
            f"Record rights_status must be 'permitted_public' for public export, got {rights_status!r} (fail-closed)."
        )
        restricted_nodes.append("RECORD_RIGHTS")
        c3_or_restricted_hit = True

    if provenance.get("rights_withdrawn") is False and rights_status == "rights_withdrawn":
        reasons.append("Conflicting provenance flags: rights_status='rights_withdrawn' vs rights_withdrawn=False.")
        withdrawn_nodes.append("PROVENANCE_ROOT_CONFLICT")

    # 4. Enforce exact public-bundle allowlist on raw_source_digests when supplied
    if allow_set is not None:
        if not isinstance(raw_source_digests, Mapping) or len(raw_source_digests) == 0:
            reasons.append("Public claim lacks non-empty raw_source_digests required for public allowlist check.")
            restricted_nodes.append("PUBLIC_ALLOWLIST_GATE")
        else:
            raw_disallowed: List[str] = []
            for src_key in sorted(raw_source_digests.keys()):
                if not isinstance(src_key, str) or src_key not in allow_set:
                    raw_disallowed.append(str(src_key))
            if raw_disallowed:
                disallowed_sources.extend(raw_disallowed)
                reasons.append(
                    f"Claim raw_source_digests contains non-public source(s) outside the public bundle allowlist: {raw_disallowed}"
                )
                for ds in raw_disallowed:
                    restricted_nodes.append(f"NON_PUBLIC_SOURCE:{ds}")

    # 5. Deep recursive forbidden-private-key & excluded-path scan across the entire claim_record (ASTRA-R02-03)
    if isinstance(claim_record, Mapping):
        priv_key_hits, priv_path_hits = scan_record_for_forbidden_private_exports(
            claim_record,
            allow_private_local=is_private_local_record,
            check_excluded_paths=(allow_set is not None),
        )
        if priv_key_hits:
            c3_or_restricted_hit = True
            for hit in priv_key_hits:
                reasons.append(f"Claim record contains forbidden nested private key at {hit} (Rule C3 / ASTRA-R02-03).")
                restricted_nodes.append(f"FORBIDDEN_PRIVATE_KEY:{hit}")
        if priv_path_hits:
            for hit in priv_path_hits:
                reasons.append(f"Public claim record contains excluded private path reference at {hit} (ASTRA-R02-03).")
                disallowed_sources.append(hit)
                restricted_nodes.append(f"NON_PUBLIC_EXPORT_PATH:{hit}")

    # Secondary text-lint backstop (never sufficient alone; recursive provenance check above is primary).
    text_lint_hits: List[str] = []
    for txt in public_text_fields:
        if not isinstance(txt, str):
            continue
        for pat in C3_TEXT_LINT_PATTERNS:
            if pat.search(txt):
                hit = f"C3_TEXT_LINT_MATCH:{pat.pattern}"
                text_lint_hits.append(hit)
                reasons.append(f"Secondary text-lint backstop matched {pat.pattern!r}.")

    if withdrawn_nodes:
        status = "DENIED_RIGHTS_WITHDRAWN"
    elif private_local_denied and not c3_or_restricted_hit:
        status = "DENIED_PRIVATE_LOCAL_ONLY"
    elif disallowed_sources and not c3_or_restricted_hit:
        status = "DENIED_NON_PUBLIC_ALLOWLIST_SOURCE"
    elif restricted_nodes:
        status = "DENIED_RULE_C3_RESTRICTED_PROVENANCE"
    elif text_lint_hits:
        status = "DENIED_RULE_C3_TEXT_BACKSTOP"
    else:
        status = "PERMITTED_PUBLIC"

    return {
        "permitted": (status == "PERMITTED_PUBLIC"),
        "status": status,
        "reasons": reasons,
        "restricted_node_ids": sorted(set(restricted_nodes)),
        "withdrawn_node_ids": sorted(set(withdrawn_nodes)),
        "text_lint_hits": sorted(set(text_lint_hits)),
    }


def validate_subject_binding(
    evidence_subject: Mapping[str, Any],
    target_subject: Mapping[str, Any],
) -> Dict[str, Any]:
    """Refuse silent evidence inheritance across archival revisions, null keys, variants, or scope levels.

    Uses the EXACT same closed canonical subject schema as `canonicalize_subject_for_hash`,
    preserving typed optional state (`present` vs `absent` vs `unresolved` vs `inapplicable`)
    and enforcing `product_variant_id`, `parent_subject_id`, and `child_subject_ids`.
    """
    reasons: List[str] = []

    if not isinstance(evidence_subject, Mapping) or not isinstance(target_subject, Mapping):
        return {
            "valid_binding": False,
            "reasons": ["REFUSED_INVALID_SUBJECT_MAPPING: both subjects must be mappings."],
            "preserved_target_product_id": None,
            "preserved_target_subject_id": None,
        }

    # Validate BOTH subjects through the single closed canonical identity schema first
    try:
        ev_canon = canonicalize_subject_for_hash(evidence_subject)
    except ValueError as exc:
        tgt_id_safe = (
            target_subject.get("subject_id").strip()
            if _is_nonempty_str(target_subject.get("subject_id"))
            else None
        )
        return {
            "valid_binding": False,
            "reasons": [f"REFUSED_INVALID_EVIDENCE_SUBJECT_SCHEMA: {exc}"],
            "preserved_target_product_id": None,
            "preserved_target_subject_id": tgt_id_safe,
        }
    try:
        tgt_canon = canonicalize_subject_for_hash(target_subject)
    except ValueError as exc:
        return {
            "valid_binding": False,
            "reasons": [f"REFUSED_INVALID_TARGET_SUBJECT_SCHEMA: {exc}"],
            "preserved_target_product_id": None,
            "preserved_target_subject_id": None,
        }

    ev_type = ev_canon["subject_type"]
    tgt_type = tgt_canon["subject_type"]
    ev_id = ev_canon["subject_id"]
    tgt_id = tgt_canon["subject_id"]

    ev_t2_st, ev_t2 = ev_canon["track2_v2_arm_id"]["state"], ev_canon["track2_v2_arm_id"]["value"]
    tgt_t2_st, tgt_t2 = tgt_canon["track2_v2_arm_id"]["state"], tgt_canon["track2_v2_arm_id"]["value"]
    ev_prod_st, ev_prod = ev_canon["product_id"]["state"], ev_canon["product_id"]["value"]
    tgt_prod_st, tgt_prod = tgt_canon["product_id"]["state"], tgt_canon["product_id"]["value"]
    ev_rev_st, ev_rev = ev_canon["product_revision"]["state"], ev_canon["product_revision"]["value"]
    tgt_rev_st, tgt_rev = tgt_canon["product_revision"]["state"], tgt_canon["product_revision"]["value"]
    ev_pvar_st, ev_pvar = ev_canon["product_variant_id"]["state"], ev_canon["product_variant_id"]["value"]
    tgt_pvar_st, tgt_pvar = tgt_canon["product_variant_id"]["state"], tgt_canon["product_variant_id"]["value"]

    # 1. Refuse null-key fallback joins AND null <-> non-null track2_v2_arm_id mismatch EVEN on same subject/product!
    if ev_t2 is None and tgt_t2 is None and ev_id != tgt_id:
        reasons.append(
            f"REFUSED_NULL_V2_KEY_JOIN: cannot join {ev_id!r} to {tgt_id!r} via null track2_v2_arm_id."
        )
    elif ev_t2 is None and tgt_t2 is None and ev_t2_st != tgt_t2_st:
        reasons.append(
            f"REFUSED_TRACK2_V2_ARM_STATE_MISMATCH: evidence track2_v2_arm_id state={ev_t2_st!r} != target state={tgt_t2_st!r}."
        )
    if ev_t2 is None and tgt_t2 is not None:
        reasons.append(
            f"REFUSED_NULL_TO_V2_INHERITANCE: evidence product {ev_prod!r} "
            f"(null track2_v2_arm_id, state={ev_t2_st!r}) cannot bind to {tgt_id!r} (track2_v2_arm_id={tgt_t2!r})."
        )
    if ev_t2 is not None and tgt_t2 is None:
        reasons.append(
            f"REFUSED_V2_TO_NULL_INHERITANCE: cannot overwrite valid separate product "
            f"{tgt_prod!r} (null track2_v2_arm_id, state={tgt_t2_st!r}) with {ev_id!r} (track2_v2_arm_id={ev_t2!r})."
        )
    if ev_t2 is not None and tgt_t2 is not None and ev_t2 != tgt_t2:
        reasons.append(
            f"REFUSED_TRACK2_V2_ARM_MISMATCH: evidence track2_v2_arm_id={ev_t2!r} != target {tgt_t2!r}."
        )

    # 2. Refuse archival-to-v2 or explicitly non-interchangeable revision/variant inheritance.
    tgt_non_inter = set(tgt_canon["archival_non_interchangeable_ids"])
    ev_non_inter = set(ev_canon["archival_non_interchangeable_ids"])

    ev_all_ids = {x for x in (ev_id, ev_prod, ev_rev, ev_pvar) if x}
    tgt_all_ids = {x for x in (tgt_id, tgt_prod, tgt_rev, tgt_pvar) if x}
    if ev_all_ids & tgt_non_inter:
        reasons.append(
            f"REFUSED_ARCHIVAL_TO_V2_INHERITANCE: archival evidence {sorted(ev_all_ids & tgt_non_inter)} is explicitly "
            f"non-interchangeable with target {tgt_prod or tgt_id!r}."
        )
    if tgt_all_ids & ev_non_inter:
        reasons.append(
            f"REFUSED_NON_INTERCHANGEABLE_REVISION_BINDING: {ev_prod or ev_id!r} vs {tgt_prod or tgt_id!r}."
        )

    # 3. Refuse product/revision/variant/subject mismatches preserving typed optional state!
    if (ev_prod_st, ev_prod) != (tgt_prod_st, tgt_prod):
        reasons.append(
            f"REFUSED_PRODUCT_IDENTITY_MISMATCH: evidence product_id=({ev_prod_st!r}, {ev_prod!r}) != target ({tgt_prod_st!r}, {tgt_prod!r})."
        )
    if (ev_rev_st, ev_rev) != (tgt_rev_st, tgt_rev):
        reasons.append(
            f"REFUSED_PRODUCT_REVISION_MISMATCH: evidence product_revision=({ev_rev_st!r}, {ev_rev!r}) != target ({tgt_rev_st!r}, {tgt_rev!r})."
        )
    if (ev_pvar_st, ev_pvar) != (tgt_pvar_st, tgt_pvar):
        reasons.append(
            f"REFUSED_PRODUCT_VARIANT_ID_MISMATCH: evidence product_variant_id=({ev_pvar_st!r}, {ev_pvar!r}) != target ({tgt_pvar_st!r}, {tgt_pvar!r})."
        )
    if ev_id != tgt_id:
        reasons.append(
            f"REFUSED_SUBJECT_ID_MISMATCH: evidence subject_id={ev_id!r} != target subject_id={tgt_id!r}."
        )

    # 4. Refuse bidirectional scope-level inheritance (locus <-> route/arm_route and other cross-type joins).
    if ev_type == "locus" and tgt_type in ("route", "arm_route"):
        reasons.append(
            "REFUSED_LOCUS_TO_ROUTE_INHERITANCE: route-level claim cannot inherit a locus-level key."
        )
    elif tgt_type == "locus" and ev_type in ("route", "arm_route"):
        reasons.append(
            "REFUSED_ROUTE_TO_LOCUS_INHERITANCE: locus-level claim cannot inherit a route-level key."
        )
    elif ev_type != tgt_type:
        reasons.append(
            f"REFUSED_CROSS_SCOPE_TYPE_INHERITANCE: evidence subject_type={ev_type!r} != target {tgt_type!r}."
        )

    # 5. Refuse route, variant, locus, cohort, gate, parent_subject_id mismatches (preserving typed state!)
    for field_name in ("route_id", "variant_id", "locus_id", "cohort_id", "gate_id", "parent_subject_id"):
        ev_pair = (ev_canon[field_name]["state"], ev_canon[field_name]["value"])
        tgt_pair = (tgt_canon[field_name]["state"], tgt_canon[field_name]["value"])
        if ev_pair != tgt_pair:
            if field_name == "route_id":
                reasons.append(
                    f"REFUSED_ROUTE_MISMATCH: evidence route_id={ev_pair!r} != target route_id={tgt_pair!r}."
                )
            else:
                reasons.append(
                    f"REFUSED_{field_name.upper()}_MISMATCH: evidence {field_name}={ev_pair!r} != target {tgt_pair!r}."
                )

    # 6. Refuse child_subject_ids membership mismatch
    if ev_canon["child_subject_ids"] != tgt_canon["child_subject_ids"]:
        reasons.append(
            f"REFUSED_CHILD_SUBJECT_IDS_MISMATCH: evidence child_subject_ids={ev_canon['child_subject_ids']!r} "
            f"!= target {tgt_canon['child_subject_ids']!r}."
        )

    return {
        "valid_binding": len(reasons) == 0,
        "reasons": reasons,
        "preserved_target_product_id": tgt_prod,
        "preserved_target_subject_id": tgt_id,
    }


def _validate_json_prop_value(field_path: str, val: Any, spec: Mapping[str, Any]) -> List[str]:
    """Pure-stdlib validator mirroring the subset of Draft 2020-12 used in EVIDENCE_PAYLOAD_SUBSCHEMAS_V1."""
    errs: List[str] = []
    if "const" in spec:
        const_val = spec["const"]
        if type(val) is not type(const_val) or val != const_val:
            errs.append(f"EVIDENCE_PAYLOAD_CONST_MISMATCH: {field_path} must be strictly {const_val!r}, got {val!r}.")
            return errs
    if "enum" in spec:
        if val not in spec["enum"] or isinstance(val, bool):
            errs.append(f"EVIDENCE_PAYLOAD_ENUM_MISMATCH: {field_path} must be one of {spec['enum']}, got {val!r}.")
            return errs

    expected_type = spec.get("type")
    if expected_type is not None:
        allowed_types = [expected_type] if isinstance(expected_type, str) else list(expected_type)
        type_ok = False
        for tname in allowed_types:
            if tname == "string" and isinstance(val, str):
                type_ok = True
            elif tname == "integer" and _is_strict_int(val):
                type_ok = True
            elif tname == "number" and _is_strict_number(val):
                type_ok = True
            elif tname == "boolean" and isinstance(val, bool):
                type_ok = True
            elif tname == "object" and isinstance(val, Mapping):
                type_ok = True
            elif tname == "array" and isinstance(val, list):
                type_ok = True
            elif tname == "null" and val is None:
                type_ok = True
        if not type_ok:
            errs.append(
                f"EVIDENCE_PAYLOAD_TYPE_ERROR: {field_path} expected {allowed_types}, got {type(val).__name__}."
            )
            return errs

    if isinstance(val, str):
        min_len = spec.get("minLength")
        if isinstance(min_len, int) and len(val) < min_len:
            errs.append(f"EVIDENCE_PAYLOAD_MIN_LENGTH: {field_path} must have length >= {min_len}.")
        if min_len and min_len >= 1 and not _is_nonempty_str(val):
            errs.append(f"EVIDENCE_PAYLOAD_BLANK_STRING: {field_path} must not be whitespace-only.")
        pat = spec.get("pattern")
        if isinstance(pat, str) and not re.search(pat, val):
            errs.append(f"EVIDENCE_PAYLOAD_PATTERN_MISMATCH: {field_path} does not match {pat!r}.")
    elif _is_strict_int(val):
        minimum = spec.get("minimum")
        if minimum is not None and val < minimum:
            errs.append(f"EVIDENCE_PAYLOAD_MINIMUM: {field_path}={val} < {minimum}.")
    elif isinstance(val, Mapping):
        min_props = spec.get("minProperties")
        if isinstance(min_props, int) and len(val) < min_props:
            errs.append(f"EVIDENCE_PAYLOAD_MIN_PROPERTIES: {field_path} must have >= {min_props} properties.")
    elif isinstance(val, list):
        min_items = spec.get("minItems")
        if isinstance(min_items, int) and len(val) < min_items:
            errs.append(f"EVIDENCE_PAYLOAD_MIN_ITEMS: {field_path} must have >= {min_items} items.")
        item_spec = spec.get("items")
        if isinstance(item_spec, Mapping):
            for idx, item in enumerate(val):
                errs.extend(_validate_json_prop_value(f"{field_path}[{idx}]", item, item_spec))
    return errs


def validate_evidence_payload(
    evidence_type: str,
    payload: Any,
    *,
    require_nonempty: bool = False,
) -> List[str]:
    """Strictly validate `evidence_payload` against its per-evidence-type sub-schema.

    Backwards-compatible when `require_nonempty=False` and `payload == {}` (empty legacy
    Stage-2/3 payloads); ANY non-empty payload OR `require_nonempty=True` is locked against
    `EVIDENCE_PAYLOAD_SUBSCHEMAS_V1[evidence_type]`.
    """
    if evidence_type not in EVIDENCE_PAYLOAD_SUBSCHEMAS_V1:
        return [f"EVIDENCE_PAYLOAD_UNKNOWN_TYPE: invalid evidence_type={evidence_type!r}."]
    if payload is None:
        if require_nonempty:
            return [f"EVIDENCE_PAYLOAD_REQUIRED: non-empty {evidence_type!r} evidence_payload is required."]
        return []
    if not isinstance(payload, Mapping):
        return ["evidence_payload must be a mapping when provided."]
    if len(payload) == 0:
        if require_nonempty:
            return [f"EVIDENCE_PAYLOAD_REQUIRED: non-empty {evidence_type!r} evidence_payload is required."]
        return []

    subschema = EVIDENCE_PAYLOAD_SUBSCHEMAS_V1[evidence_type]
    errs: List[str] = []

    if payload.get("payload_type") != evidence_type:
        errs.append(
            f"EVIDENCE_PAYLOAD_TYPE_MISMATCH: evidence_type={evidence_type!r} requires "
            f"evidence_payload.payload_type={evidence_type!r}, got {payload.get('payload_type')!r}."
        )

    props = subschema["properties"]
    required_keys = subschema["required"]
    missing = [k for k in required_keys if k not in payload]
    if missing:
        errs.append(f"EVIDENCE_PAYLOAD_MISSING_REQUIRED_KEYS ({evidence_type}): {missing}")

    extra = sorted(set(payload.keys()) - set(props.keys()))
    if extra:
        errs.append(f"EVIDENCE_PAYLOAD_DISALLOWED_ADDITIONAL_PROPERTIES ({evidence_type}): {extra}")

    for k, val in payload.items():
        if k in props:
            errs.extend(_validate_json_prop_value(f"evidence_payload.{k}", val, props[k]))

    return errs


def validate_claim_record(
    record: Mapping[str, Any],
    *,
    require_evidence_payload: bool = False,
    public_allowlist: Optional[Iterable[str]] = None,
) -> Dict[str, Any]:
    """Strictly validate a Stage 2 + Stage 4 claim record against Astra's schema & epistemic rules."""
    errors: List[str] = []

    if not isinstance(record, Mapping):
        return {"valid": False, "errors": ["Claim record must be a mapping."]}

    allowed_top_keys = set(CLAIM_RECORD_JSON_SCHEMA_V1["properties"].keys())
    unknown_top_keys = sorted(set(record.keys()) - allowed_top_keys)
    if unknown_top_keys:
        errors.append(f"DISALLOWED_ADDITIONAL_PROPERTIES: {unknown_top_keys}")

    if record.get("schema_version") != SCHEMA_VERSION:
        errors.append(f"schema_version must be {SCHEMA_VERSION!r}.")
    if not _is_nonempty_str(record.get("claim_id")):
        errors.append("claim_id must be a non-empty string.")
    if not _is_nonempty_str(record.get("claim_statement")):
        errors.append("claim_statement must be a non-empty string.")
    if "display_prose" in record and not isinstance(record.get("display_prose"), str):
        errors.append("display_prose must be a string when provided.")

    # Ownership: owning_source, decision_it_may_change, named_reviewer all mandatory; no extra keys.
    ownership = record.get("ownership")
    if not isinstance(ownership, Mapping):
        errors.append("ownership block is required.")
    else:
        own_allowed = {"owning_source", "decision_it_may_change", "named_reviewer"}
        extra_own = sorted(set(ownership.keys()) - own_allowed)
        if extra_own:
            errors.append(f"ownership has disallowed additionalProperties: {extra_own}")
        for f in ("owning_source", "decision_it_may_change", "named_reviewer"):
            if not _is_nonempty_str(ownership.get(f)):
                errors.append(f"ownership.{f} must be a non-empty string (suppress column/record otherwise).")

    # Evidence type & invalid inference checks (strict list check prevents bare-string bypass!)
    ev_type = record.get("evidence_type")
    raw_tags = record.get("claimed_inference_tags")
    if raw_tags is not None and (not isinstance(raw_tags, list) or not all(isinstance(x, str) for x in raw_tags)):
        errors.append("claimed_inference_tags must be a list of strings.")
        claimed_tags: Set[str] = set()
    else:
        claimed_tags = set(raw_tags or [])

    if ev_type not in VALID_EVIDENCE_TYPES:
        errors.append(f"evidence_type must be one of {VALID_EVIDENCE_TYPES}, got {ev_type!r}.")
    else:
        forbidden_tags = claimed_tags & FORBIDDEN_OVERCLAIM_BY_EVIDENCE_TYPE[ev_type]
        if forbidden_tags:
            errors.append(
                f"INVALID_INFERENCE_FOR_EVIDENCE_TYPE: {ev_type!r} cannot support {sorted(forbidden_tags)}."
            )

    # Generic forbidden clearance phrase check
    for txt_field in ("claim_statement", "display_prose"):
        txt = record.get(txt_field)
        if isinstance(txt, str):
            low = txt.lower()
            for phrase in FORBIDDEN_GENERIC_CLEARANCE_PHRASES:
                if phrase in low:
                    errors.append(
                        f"FORBIDDEN_GENERIC_CLEARANCE_PHRASE in {txt_field}: {phrase!r}."
                    )

    # Subject validation (single closed canonical identity schema)
    subject = record.get("subject")
    try:
        canonicalize_subject_for_hash(subject)  # type: ignore[arg-type]
    except Exception as exc:
        errors.append(f"Invalid subject: {exc}")

    # Context & endpoint presence
    context = record.get("context")
    if not isinstance(context, Mapping):
        errors.append("context block is required.")
    else:
        excls = context.get("exclusions")
        if not isinstance(excls, list) or not all(isinstance(x, str) for x in excls):
            errors.append("context.exclusions must be an explicit list of strings.")
    endpoint = record.get("endpoint")
    if not isinstance(endpoint, Mapping) or not _is_nonempty_str(endpoint.get("endpoint_id")):
        errors.append("endpoint.endpoint_id must be a non-empty string.")

    # Validate open_adverse_findings & linked_dispositions with STRICT 1-to-1 discharge enforcement!
    adv_allowed_keys = set(
        CLAIM_RECORD_JSON_SCHEMA_V1["properties"]["open_adverse_findings"]["items"]["properties"].keys()
    )
    disp_allowed_keys = set(
        CLAIM_RECORD_JSON_SCHEMA_V1["properties"]["linked_dispositions"]["items"]["properties"].keys()
    )

    raw_open_adv = record.get("open_adverse_findings")
    open_adv_list: List[Mapping[str, Any]] = []
    finding_by_id: Dict[str, Mapping[str, Any]] = {}
    if not isinstance(raw_open_adv, list):
        errors.append("open_adverse_findings must be a list.")
    else:
        for idx, item in enumerate(raw_open_adv):
            if not isinstance(item, Mapping):
                errors.append(f"open_adverse_findings[{idx}] must be a mapping.")
                continue
            extra_adv = sorted(set(item.keys()) - adv_allowed_keys)
            if extra_adv:
                errors.append(f"open_adverse_findings[{idx}] has disallowed additionalProperties: {extra_adv}")
            open_adv_list.append(item)
            fid = item.get("finding_id")
            if not _is_nonempty_str(fid):
                errors.append(f"open_adverse_findings[{idx}].finding_id must be non-empty str.")
            else:
                fid_clean = str(fid).strip()
                if fid_clean in finding_by_id:
                    errors.append(f"DUPLICATE_ADVERSE_FINDING_ID: {fid_clean!r}")
                else:
                    finding_by_id[fid_clean] = item
            if item.get("finding") not in ADVERSE_OR_OPEN_FINDINGS:
                errors.append(f"open_adverse_findings[{idx}].finding invalid: {item.get('finding')!r}.")
            adv_status = item.get("status")
            if adv_status not in ("OPEN", "DISCHARGED_BY_LINKED_DISPOSITION"):
                errors.append(f"open_adverse_findings[{idx}].status invalid: {adv_status!r}.")
            for rk in ("origin_run_key", "origin_assessment_key"):
                v = item.get(rk)
                if not isinstance(v, str) or not re.fullmatch(r"[0-9a-f]{64}", v):
                    errors.append(f"open_adverse_findings[{idx}].{rk} must be 64-hex SHA-256.")
            if "carried_over_assessment_key" in item:
                v = item.get("carried_over_assessment_key")
                if not isinstance(v, str) or not re.fullmatch(r"[0-9a-f]{64}", v):
                    errors.append(f"open_adverse_findings[{idx}].carried_over_assessment_key must be 64-hex SHA-256.")
            if adv_status == "OPEN" and "disposition_id" in item:
                errors.append(
                    f"OPEN_FINDING_CANNOT_CARRY_DISPOSITION_ID: open_adverse_findings[{idx}] status='OPEN' has disposition_id={item.get('disposition_id')!r}."
                )
            if adv_status == "DISCHARGED_BY_LINKED_DISPOSITION" and not _is_nonempty_str(item.get("disposition_id")):
                errors.append(
                    f"DISCHARGED_FINDING_MISSING_DISPOSITION_ID: open_adverse_findings[{idx}] status='DISCHARGED_BY_LINKED_DISPOSITION' requires non-empty disposition_id."
                )

    raw_disps = record.get("linked_dispositions")
    disp_by_id: Dict[str, Mapping[str, Any]] = {}
    disp_by_target: Dict[str, Mapping[str, Any]] = {}
    if not isinstance(raw_disps, list):
        errors.append("linked_dispositions must be a list.")
    else:
        req_disp_fields = (
            "disposition_id",
            "target_finding_id",
            "reviewer",
            "decision_id",
            "rationale",
            "supporting_evidence_ref",
            "disposition_action",
        )
        for idx, d in enumerate(raw_disps):
            if not isinstance(d, Mapping):
                errors.append(f"linked_dispositions[{idx}] must be a mapping.")
                continue
            extra_d = sorted(set(d.keys()) - disp_allowed_keys)
            if extra_d:
                errors.append(f"linked_dispositions[{idx}] has disallowed additionalProperties: {extra_d}")
            for f in req_disp_fields:
                if not _is_nonempty_str(d.get(f)):
                    errors.append(f"linked_dispositions[{idx}].{f} must be non-empty str.")
            if d.get("disposition_action") not in VALID_DISPOSITION_ACTIONS:
                errors.append(f"linked_dispositions[{idx}].disposition_action invalid: {d.get('disposition_action')!r}.")
            for rk in ("target_origin_run_key", "target_origin_assessment_key"):
                v = d.get(rk)
                if not isinstance(v, str) or not re.fullmatch(r"[0-9a-f]{64}", v):
                    errors.append(
                        f"LINKED_DISPOSITION_MISSING_OR_INVALID_{rk.upper()}: linked_dispositions[{idx}].{rk} must be 64-hex SHA-256."
                    )
            if _is_nonempty_str(d.get("disposition_id")) and _is_nonempty_str(d.get("target_finding_id")):
                did = str(d["disposition_id"]).strip()
                tfid = str(d["target_finding_id"]).strip()
                if did in disp_by_id:
                    errors.append(f"DUPLICATE_LINKED_DISPOSITION_ID: {did!r}")
                else:
                    disp_by_id[did] = d
                if tfid in disp_by_target:
                    errors.append(f"CONFLICTING_LINKED_DISPOSITIONS_FOR_TARGET: {tfid!r}")
                else:
                    disp_by_target[tfid] = d

    # Bidirectional 1-to-1 verification between discharged findings and linked_dispositions
    for idx, item in enumerate(open_adv_list):
        if item.get("status") != "DISCHARGED_BY_LINKED_DISPOSITION":
            continue
        fid_raw = item.get("finding_id")
        did_raw = item.get("disposition_id")
        if not _is_nonempty_str(fid_raw) or not _is_nonempty_str(did_raw):
            continue
        fid_clean = str(fid_raw).strip()
        did_clean = str(did_raw).strip()
        matched_disp = disp_by_id.get(did_clean)
        if matched_disp is None:
            errors.append(
                f"MISSING_LINKED_DISPOSITION_FOR_DISCHARGED_FINDING: finding_id={fid_clean!r} references missing disposition_id={did_clean!r}."
            )
            continue
        if str(matched_disp.get("target_finding_id", "")).strip() != fid_clean:
            errors.append(
                f"LINKED_DISPOSITION_TARGET_MISMATCH: finding_id={fid_clean!r} references disposition_id={did_clean!r} whose target_finding_id={matched_disp.get('target_finding_id')!r}."
            )
        if matched_disp.get("target_origin_run_key") != item.get("origin_run_key"):
            errors.append(
                f"LINKED_DISPOSITION_ORIGIN_RUN_KEY_MISMATCH: disposition_id={did_clean!r} target_origin_run_key != finding origin_run_key."
            )
        if matched_disp.get("target_origin_assessment_key") != item.get("origin_assessment_key"):
            errors.append(
                f"LINKED_DISPOSITION_ORIGIN_ASSESSMENT_KEY_MISMATCH: disposition_id={did_clean!r} target_origin_assessment_key != finding origin_assessment_key."
            )

    for did, d in disp_by_id.items():
        tfid = str(d["target_finding_id"]).strip()
        target_finding = finding_by_id.get(tfid)
        if target_finding is None:
            errors.append(
                f"ORPHAN_LINKED_DISPOSITION: disposition_id={did!r} targets unknown finding_id={tfid!r}."
            )
        elif target_finding.get("status") != "DISCHARGED_BY_LINKED_DISPOSITION":
            errors.append(
                f"LINKED_DISPOSITION_TARGET_NOT_DISCHARGED: disposition_id={did!r} targets finding_id={tfid!r} with status={target_finding.get('status')!r}."
            )
        elif str(target_finding.get("disposition_id") or "").strip() != did:
            errors.append(
                f"LINKED_DISPOSITION_ID_CONFLICT: disposition_id={did!r} targets finding_id={tfid!r} linked to {target_finding.get('disposition_id')!r}."
            )

    # Separate 5 state dimensions
    state = record.get("state")
    if not isinstance(state, Mapping):
        errors.append("state block is required.")
    else:
        st_allowed = {"applicability", "execution", "finding", "freshness", "authority"}
        extra_st = sorted(set(state.keys()) - st_allowed)
        if extra_st:
            errors.append(f"state has disallowed additionalProperties: {extra_st}")
        app = state.get("applicability")
        exe = state.get("execution")
        fnd = state.get("finding")
        frsh = state.get("freshness")
        auth = state.get("authority")

        if app not in VALID_APPLICABILITY_STATES:
            errors.append(f"Invalid state.applicability: {app!r}")
        if exe not in VALID_EXECUTION_STATES:
            errors.append(f"Invalid state.execution: {exe!r}")
        if fnd not in VALID_FINDING_STATES:
            errors.append(f"Invalid state.finding: {fnd!r}")
        if frsh not in VALID_FRESHNESS_STATES:
            errors.append(f"Invalid state.freshness: {frsh!r}")
        if auth not in VALID_AUTHORITY_STATES:
            errors.append(f"Invalid state.authority: {auth!r}")

        # Unsupported/error/unverified/synthetic execution can NEVER produce a favourable verdict!
        if exe in NON_FAVOURABLE_EXECUTIONS and fnd in FAVOURABLE_FINDINGS:
            errors.append(
                f"REFUSED_FAVOURABLE_ON_NON_COMPLETED_EXECUTION: execution={exe!r} cannot yield finding={fnd!r}."
            )
        if app in ("forbidden_out_of_scope", "unknown_applicability") and fnd in FAVOURABLE_FINDINGS:
            errors.append(
                f"REFUSED_FAVOURABLE_ON_INVALID_APPLICABILITY: applicability={app!r} cannot yield finding={fnd!r}."
            )
        if app == "inapplicable" and fnd in FAVOURABLE_FINDINGS and frsh != "superseded":
            errors.append(
                f"REFUSED_FAVOURABLE_ON_INAPPLICABLE_STATE: applicability='inapplicable' with freshness={frsh!r} cannot yield favourable finding={fnd!r} (only explicitly applicable states may emit current favourable results)."
            )
        # Stale input/threshold/assessment records cannot remain favourable!
        if frsh in ("stale_input_changed", "stale_threshold_changed", "stale_assessment_changed") and fnd in FAVOURABLE_FINDINGS:
            errors.append(
                f"REFUSED_FAVOURABLE_ON_STALE_STATE: freshness={frsh!r} cannot carry favourable finding={fnd!r}."
            )

        raw_payload = record.get("evidence_payload")
        if raw_payload is None:
            payload: Mapping[str, Any] = {}
        elif isinstance(raw_payload, Mapping):
            payload = raw_payload
        else:
            errors.append("evidence_payload must be a mapping when provided.")
            payload = {}

        is_preserved_stale_downgrade = (
            frsh in ("stale_input_changed", "stale_threshold_changed", "stale_assessment_changed")
            and fnd in ("unresolved", "hold")
            and isinstance(record.get("superseded_assessment"), Mapping)
        )

        # Governance WARN rule can never be inflated to BLOCK or silently cleared when triggered
        if ev_type == "governance_rule":
            aspec_gov = record.get("assessment_spec") or {}
            aspec_sev = aspec_gov.get("rule_severity")
            pay_sev = payload.get("rule_severity")
            if aspec_sev is not None and pay_sev is not None and aspec_sev != pay_sev:
                errors.append(
                    f"GOVERNANCE_RULE_SEVERITY_CONFLICT: assessment_spec.rule_severity={aspec_sev!r} != evidence_payload.rule_severity={pay_sev!r}."
                )
            aspec_rid = aspec_gov.get("rule_id")
            pay_rid = payload.get("rule_id")
            if _is_nonempty_str(aspec_rid) and _is_nonempty_str(pay_rid) and str(aspec_rid).strip() != str(pay_rid).strip():
                errors.append(
                    f"GOVERNANCE_RULE_ID_CONFLICT: assessment_spec.rule_id={aspec_rid!r} != evidence_payload.rule_id={pay_rid!r}."
                )
            rule_sev = pay_sev or aspec_sev
            rule_trig = (
                aspec_gov.get("rule_triggered") is True
                or payload.get("rule_triggered") is True
            )
            if rule_sev == "WARN" and fnd == "contradicts_spec":
                errors.append(
                    "WARN_RULE_SEVERITY_INFLATION: an exact match to a precautionary WARN rule remains 'warning'."
                )
            if rule_sev == "WARN" and rule_trig and fnd in FAVOURABLE_FINDINGS:
                errors.append(
                    "TRIGGERED_WARN_RULE_CANNOT_BE_FAVOURABLE: triggered WARN rule cannot report favourable finding."
                )
            if rule_sev == "WARN" and rule_trig and exe == "completed" and fnd == "hold":
                errors.append(
                    "WARN_RULE_SEVERITY_INFLATION: triggered WARN rule cannot be inflated to 'hold'."
                )
            if rule_sev in ("HOLD", "BLOCK") and rule_trig and fnd in FAVOURABLE_FINDINGS:
                errors.append(
                    f"TRIGGERED_{rule_sev}_RULE_CANNOT_BE_FAVOURABLE: triggered {rule_sev} rule cannot report favourable finding."
                )
            if rule_sev == "HOLD" and rule_trig and exe == "completed" and fnd != "hold":
                errors.append(
                    f"TRIGGERED_HOLD_RULE_MUST_REMAIN_HOLD: triggered HOLD rule cannot be downgraded to finding={fnd!r}."
                )
            if rule_sev == "BLOCK" and rule_trig and exe == "completed" and fnd in ("warning", "unresolved"):
                errors.append(
                    f"TRIGGERED_BLOCK_RULE_CANNOT_BE_DOWNGRADED: triggered BLOCK rule cannot be downgraded to finding={fnd!r}."
                )

        # Per-evidence-type semantic & internal receipt cross-checks (ASTRA-R01-08)
        if ev_type == "exact_assertion" and len(payload) > 0:
            ak = payload.get("assertion_kind")
            chk_cnt = payload.get("checked_object_count")
            m_cnt = payload.get("matched_count")
            c_cnt = payload.get("contradiction_count")
            mismatched = payload.get("mismatched_items")
            raw_obs = payload.get("observed_summary")
            obs = raw_obs if isinstance(raw_obs, Mapping) else {}
            dig_v = payload.get("digests_verified")
            inp_map = record.get("inputs") if isinstance(record.get("inputs"), Mapping) else {}
            c_fields = inp_map.get("consumed_fields") if isinstance(inp_map.get("consumed_fields"), Mapping) else {}
            raw_digs = inp_map.get("raw_source_digests") if isinstance(inp_map.get("raw_source_digests"), Mapping) else {}
            aspec_map = record.get("assessment_spec") if isinstance(record.get("assessment_spec"), Mapping) else {}
            t_spec = aspec_map.get("threshold_spec") if isinstance(aspec_map.get("threshold_spec"), Mapping) else {}

            if ak in (
                "digest_pin_match",
                "topology_invariant_check",
                "p0_whole_product_consistency",
                "p0_cross_obligation_feasibility",
                "p0_genome_integrity_scope",
                "p0_safeguard_independence_graph",
            ) and not isinstance(raw_obs, Mapping):
                errors.append(
                    f"EXACT_ASSERTION_OBSERVED_SUMMARY_MUST_BE_OBJECT: assertion_kind={ak!r} requires structured observed_summary mapping."
                )

            # Closed observed_summary key allowlist for structured assertion kinds (ASTRA-R03-04)
            allowed_obs_keys = EXACT_OBSERVED_SUMMARY_ALLOWED_KEYS_BY_KIND.get(str(ak or ""))
            if allowed_obs_keys is not None and isinstance(raw_obs, Mapping):
                unrec_obs = sorted(set(str(k) for k in raw_obs.keys()) - allowed_obs_keys)
                if unrec_obs:
                    errors.append(
                        f"EXACT_ASSERTION_OBSERVED_SUMMARY_UNRECOGNIZED_KEYS: assertion_kind={ak!r} observed_summary contains disallowed keys {unrec_obs}."
                    )

            # Explicit inputs.configuration vs performed-check receipt binding (ASTRA-R03-04)
            cfg_map = inp_map.get("configuration") if isinstance(inp_map.get("configuration"), Mapping) else {}
            if fnd == "matches_spec":
                stmt_l = str(record.get("claim_statement") or "").lower()
                prose_l = str(record.get("display_prose") or "").lower()
                if cfg_map.get("compare_manifest") is False:
                    if (
                        ak == "digest_pin_match"
                        or "manifest" in stmt_l
                        or "manifest" in prose_l
                        or obs.get("registry_disk_matches_manifest") is True
                        or obs.get("manifest_compared") is True
                        or "matched_disk_and_manifest_count" in c_fields
                    ):
                        errors.append(
                            "EXACT_ASSERTION_MANIFEST_CHECK_DISABLED_IN_CONFIG: inputs.configuration.compare_manifest=False cannot claim manifest match (matches_spec)."
                        )
                if cfg_map.get("compare_disk") is False:
                    if (
                        ak == "digest_pin_match"
                        or "disk" in stmt_l
                        or "disk" in prose_l
                        or obs.get("registry_disk_matches_manifest") is True
                        or obs.get("disk_compared") is True
                        or isinstance(dig_v, Mapping)
                    ):
                        errors.append(
                            "EXACT_ASSERTION_DISK_CHECK_DISABLED_IN_CONFIG: inputs.configuration.compare_disk=False cannot claim disk digest match (matches_spec)."
                        )
                if ak == "digest_pin_match":
                    if "compare_manifest" in cfg_map:
                        if cfg_map.get("compare_manifest") is not True:
                            errors.append(
                                "EXACT_ASSERTION_MANIFEST_CHECK_DISABLED_IN_CONFIG: digest_pin_match requires compare_manifest=True when configured."
                            )
                        elif obs.get("manifest_compared") is not True:
                            errors.append(
                                "EXACT_ASSERTION_MISSING_MANIFEST_COMPARED_RECEIPT: compare_manifest=True requires observed_summary.manifest_compared=True."
                            )
                    if "compare_disk" in cfg_map:
                        if cfg_map.get("compare_disk") is not True:
                            errors.append(
                                "EXACT_ASSERTION_DISK_CHECK_DISABLED_IN_CONFIG: digest_pin_match requires compare_disk=True when configured."
                            )
                        elif obs.get("disk_compared") is not True:
                            errors.append(
                                "EXACT_ASSERTION_MISSING_DISK_COMPARED_RECEIPT: compare_disk=True requires observed_summary.disk_compared=True."
                            )
                if ak == "topology_invariant_check":
                    if "verify_exclusive_partition" in cfg_map:
                        if cfg_map.get("verify_exclusive_partition") is not True:
                            errors.append(
                                "EXACT_ASSERTION_PARTITION_CHECK_DISABLED_IN_CONFIG: topology_invariant_check requires verify_exclusive_partition=True when configured."
                            )
                        elif obs.get("exclusive_partition_verified") is not True:
                            errors.append(
                                "EXACT_ASSERTION_MISSING_PARTITION_VERIFIED_RECEIPT: verify_exclusive_partition=True requires observed_summary.exclusive_partition_verified=True."
                            )

            if _is_strict_int(c_cnt) and c_cnt > 0 and fnd in FAVOURABLE_FINDINGS:
                errors.append(
                    "EXACT_ASSERTION_CONTRADICTION_CANNOT_BE_FAVOURABLE: contradiction_count > 0 cannot yield favourable finding."
                )
            if _is_strict_int(chk_cnt) and _is_strict_int(m_cnt) and _is_strict_int(c_cnt):
                if m_cnt + c_cnt > chk_cnt:
                    errors.append(
                        f"EXACT_ASSERTION_COUNT_OVERFLOW: matched_count ({m_cnt}) + contradiction_count ({c_cnt}) > checked_object_count ({chk_cnt})."
                    )
                if fnd == "matches_spec":
                    if chk_cnt < 1 or m_cnt != chk_cnt or c_cnt != 0:
                        errors.append(
                            f"EXACT_ASSERTION_EMPTY_OR_INCOMPLETE_MATCH: matches_spec requires checked_object_count >= 1, matched_count == checked_object_count, and contradiction_count == 0 (got checked={chk_cnt}, matched={m_cnt}, contra={c_cnt})."
                        )
                    if isinstance(mismatched, list) and len(mismatched) > 0:
                        errors.append(
                            "EXACT_ASSERTION_NONEMPTY_MISMATCHED_ITEMS_ON_MATCH: matches_spec cannot carry non-empty mismatched_items."
                        )
                if fnd == "contradicts_spec":
                    if c_cnt < 1:
                        errors.append(
                            "EXACT_ASSERTION_CONTRADICTION_COUNT_ZERO: contradicts_spec requires contradiction_count >= 1."
                        )
                    if not is_preserved_stale_downgrade:
                        if not isinstance(mismatched, list) or len(mismatched) == 0:
                            errors.append(
                                "EXACT_ASSERTION_MISSING_MISMATCHED_ITEMS_ON_CONTRADICTION: contradicts_spec requires non-empty mismatched_items."
                            )
                        elif len(mismatched) != c_cnt:
                            errors.append(
                                f"EXACT_ASSERTION_MISMATCHED_ITEMS_VS_COUNT_MISMATCH: len(mismatched_items)={len(mismatched)} != contradiction_count={c_cnt} (keep mismatching objects distinct from reason counts)."
                            )

            # Internal consistency between top-level counts and observed_summary
            if "matched_count" in obs:
                if not _is_strict_int(obs["matched_count"]) or obs["matched_count"] != m_cnt:
                    errors.append(
                        f"EXACT_ASSERTION_OBSERVED_SUMMARY_MATCHED_COUNT_MISMATCH: observed_summary.matched_count={obs['matched_count']!r} != matched_count={m_cnt!r}."
                    )
            if "contradiction_count" in obs:
                if not _is_strict_int(obs["contradiction_count"]) or obs["contradiction_count"] != c_cnt:
                    errors.append(
                        f"EXACT_ASSERTION_OBSERVED_SUMMARY_CONTRADICTION_COUNT_MISMATCH: observed_summary.contradiction_count={obs['contradiction_count']!r} != contradiction_count={c_cnt!r}."
                    )
            if "checked_object_count" in obs:
                if not _is_strict_int(obs["checked_object_count"]) or obs["checked_object_count"] != chk_cnt:
                    errors.append(
                        f"EXACT_ASSERTION_OBSERVED_SUMMARY_CHECKED_COUNT_MISMATCH: observed_summary.checked_object_count={obs['checked_object_count']!r} != checked_object_count={chk_cnt!r}."
                    )
            if ak == "digest_pin_match" and "source_pin_count" in obs:
                if not _is_strict_int(obs["source_pin_count"]) or obs["source_pin_count"] != chk_cnt:
                    errors.append(
                        f"EXACT_ASSERTION_SOURCE_PIN_COUNT_MISMATCH: observed_summary.source_pin_count={obs['source_pin_count']!r} != checked_object_count={chk_cnt!r}."
                    )
            if ak == "topology_invariant_check":
                if "total_pairs" in obs and (not _is_strict_int(obs["total_pairs"]) or obs["total_pairs"] != chk_cnt):
                    errors.append(
                        f"EXACT_ASSERTION_TOTAL_PAIRS_MISMATCH: observed_summary.total_pairs={obs['total_pairs']!r} != checked_object_count={chk_cnt!r}."
                    )
                if "overlap_count" in obs and (not _is_strict_int(obs["overlap_count"]) or obs["overlap_count"] != c_cnt):
                    errors.append(
                        f"EXACT_ASSERTION_OVERLAP_COUNT_MISMATCH: observed_summary.overlap_count={obs['overlap_count']!r} != contradiction_count={c_cnt!r}."
                    )
                if isinstance(obs.get("exclusive_bucket_counts"), Mapping):
                    bmap = obs["exclusive_bucket_counts"]
                    if not all(_is_strict_int(v) and v >= 0 for v in bmap.values()):
                        errors.append("EXACT_ASSERTION_INVALID_EXCLUSIVE_BUCKET_COUNTS: counts must be non-negative strict ints.")
                    elif _is_strict_int(obs.get("total_pairs")) and obs.get("overlap_count") == 0:
                        if sum(bmap.values()) != obs["total_pairs"]:
                            errors.append(
                                f"EXACT_ASSERTION_EXCLUSIVE_BUCKET_SUM_MISMATCH: sum={sum(bmap.values())} != total_pairs={obs['total_pairs']}."
                            )
                    if not is_preserved_stale_downgrade:
                        for cf_bkey in ("exclusive_bucket_counts", "exclusive_counts"):
                            if isinstance(c_fields.get(cf_bkey), Mapping):
                                expected_bmap = c_fields[cf_bkey]
                                if dict(bmap) != dict(expected_bmap):
                                    errors.append(
                                        f"EXACT_ASSERTION_TOPOLOGY_BUCKET_HISTOGRAM_MISMATCH: observed_summary.exclusive_bucket_counts={dict(bmap)!r} != consumed_fields.{cf_bkey}={dict(expected_bmap)!r}."
                                    )

            # Verify digests_verified receipt integrity against actual consumed inputs!
            donor_digs = (
                c_fields.get("donor_itr_sha256")
                if isinstance(c_fields.get("donor_itr_sha256"), Mapping)
                else {}
            )
            if ak == "digest_pin_match" and fnd == "matches_spec" and not isinstance(dig_v, Mapping):
                errors.append(
                    "EXACT_ASSERTION_MISSING_DIGESTS_VERIFIED: digest_pin_match with finding='matches_spec' requires a non-empty digests_verified mapping."
                )
            if dig_v is not None:
                if not isinstance(dig_v, Mapping):
                    errors.append("EXACT_ASSERTION_INVALID_DIGESTS_VERIFIED_TYPE: digests_verified must be a mapping.")
                else:
                    for dk, dv in dig_v.items():
                        if not _is_nonempty_str(dk) or not isinstance(dv, str) or not re.fullmatch(r"[0-9a-f]{64}", dv):
                            errors.append(
                                f"EXACT_ASSERTION_INVALID_DIGEST_ENTRY: key={dk!r} must map to a 64-hex SHA-256 string."
                            )
                        elif dk in raw_digs:
                            if raw_digs[dk] != dv:
                                errors.append(
                                    f"EXACT_ASSERTION_DIGEST_VS_INPUT_MISMATCH: digests_verified[{dk!r}] != inputs.raw_source_digests[{dk!r}]."
                                )
                        elif dk in donor_digs:
                            if donor_digs[dk] != dv:
                                errors.append(
                                    f"EXACT_ASSERTION_DIGEST_VS_CONSUMED_DONOR_MISMATCH: digests_verified[{dk!r}] != consumed_fields.donor_itr_sha256[{dk!r}]."
                                )
                        elif ak in ("digest_pin_match", "p0_whole_product_consistency"):
                            errors.append(
                                f"EXACT_ASSERTION_UNBOUND_DIGEST_KEY: digests_verified key {dk!r} is not present in inputs.raw_source_digests or consumed donor digests."
                            )
                    if fnd == "matches_spec" and _is_strict_int(m_cnt):
                        if len(dig_v) < 1 or len(dig_v) < m_cnt:
                            errors.append(
                                f"EXACT_ASSERTION_DIGESTS_VERIFIED_COUNT_MISMATCH: len(digests_verified)={len(dig_v)} < matched_count={m_cnt}."
                            )
                        if ak == "digest_pin_match" and len(dig_v) != m_cnt:
                            errors.append(
                                f"EXACT_ASSERTION_DIGEST_PIN_COUNT_MISMATCH: len(digests_verified)={len(dig_v)} != matched_count={m_cnt}."
                            )
                        if ak == "digest_pin_match" and not is_preserved_stale_downgrade:
                            exp_keys_spec = t_spec.get("expected_pin_keys")
                            exp_keys_consumed = c_fields.get("expected_pin_keys")
                            ord_rels = inp_map.get("ordered_relationships")
                            if isinstance(exp_keys_spec, list) and len(exp_keys_spec) > 0:
                                if set(dig_v.keys()) != {str(k) for k in exp_keys_spec}:
                                    errors.append(
                                        f"EXACT_ASSERTION_DIGEST_PIN_KEY_SET_MISMATCH_VS_THRESHOLD: digests_verified keys differ from threshold_spec.expected_pin_keys."
                                    )
                            if isinstance(exp_keys_consumed, list) and len(exp_keys_consumed) > 0:
                                if set(dig_v.keys()) != {str(k) for k in exp_keys_consumed}:
                                    errors.append(
                                        f"EXACT_ASSERTION_DIGEST_PIN_KEY_SET_MISMATCH_VS_CONSUMED: digests_verified keys differ from consumed_fields.expected_pin_keys."
                                    )
                            if isinstance(ord_rels, list) and len(ord_rels) > 0 and all(_is_nonempty_str(x) for x in ord_rels):
                                if set(dig_v.keys()) != {str(k).strip() for k in ord_rels}:
                                    errors.append(
                                        f"EXACT_ASSERTION_DIGEST_PIN_KEY_SET_MISMATCH_VS_ORDERED_RELATIONSHIPS: digests_verified keys {sorted(dig_v.keys())!r} != ordered_relationships {sorted(str(k).strip() for k in ord_rels)!r}."
                                    )
            if (
                fnd == "matches_spec"
                and not is_preserved_stale_downgrade
                and ak in ("digest_pin_match", "topology_invariant_check", "p0_whole_product_consistency")
                and "multiplicity" in inp_map
                and _is_strict_int(inp_map["multiplicity"])
            ):
                inp_mult = int(inp_map["multiplicity"])
                if _is_strict_int(chk_cnt) and chk_cnt != inp_mult:
                    errors.append(
                        f"EXACT_ASSERTION_MULTIPLICITY_VS_CHECKED_COUNT_MISMATCH: inputs.multiplicity={inp_mult} != checked_object_count={chk_cnt}."
                    )
                if _is_strict_int(m_cnt) and m_cnt != inp_mult:
                    errors.append(
                        f"EXACT_ASSERTION_MULTIPLICITY_VS_MATCHED_COUNT_MISMATCH: inputs.multiplicity={inp_mult} != matched_count={m_cnt}."
                    )
                if ak == "digest_pin_match" and isinstance(dig_v, Mapping) and len(dig_v) != inp_mult:
                    errors.append(
                        f"EXACT_ASSERTION_MULTIPLICITY_VS_DIGESTS_COUNT_MISMATCH: inputs.multiplicity={inp_mult} != len(digests_verified)={len(dig_v)}."
                    )

            # Boolean consistency checks on matches_spec
            if fnd == "matches_spec":
                if obs.get("registry_disk_matches_manifest") is False:
                    errors.append("EXACT_ASSERTION_REGISTRY_MANIFEST_MISMATCH_ON_MATCH")
                if obs.get("coherent") is False:
                    errors.append("EXACT_ASSERTION_INCOHERENT_OBSERVED_SUMMARY_ON_MATCH")
                if obs.get("all_component_hashes_valid") is False:
                    errors.append("EXACT_ASSERTION_INVALID_COMPONENT_HASHES_ON_MATCH")
                if obs.get("independence_credit_permitted") is False:
                    errors.append("EXACT_ASSERTION_INDEPENDENCE_DENIED_ON_MATCH")
                if isinstance(obs.get("conflicts"), list) and len(obs["conflicts"]) > 0:
                    errors.append("EXACT_ASSERTION_NONEMPTY_OBSERVED_CONFLICTS_ON_MATCH")

            # Cross-checks against consumed_fields, threshold_spec, and p0_check_result (when NOT a preserved stale downgrade)
            if not is_preserved_stale_downgrade:
                if "matched_disk_and_manifest_count" in c_fields and _is_strict_int(m_cnt):
                    if not _is_strict_int(c_fields["matched_disk_and_manifest_count"]) or c_fields["matched_disk_and_manifest_count"] != m_cnt:
                        errors.append(
                            f"EXACT_ASSERTION_CONSUMED_MATCHED_COUNT_MISMATCH: consumed_fields.matched_disk_and_manifest_count={c_fields['matched_disk_and_manifest_count']!r} != matched_count={m_cnt!r}."
                        )
                if ak == "digest_pin_match" and "source_pin_count" in c_fields and _is_strict_int(chk_cnt):
                    if not _is_strict_int(c_fields["source_pin_count"]) or c_fields["source_pin_count"] != chk_cnt:
                        errors.append(
                            f"EXACT_ASSERTION_CONSUMED_SOURCE_PIN_COUNT_MISMATCH: consumed_fields.source_pin_count={c_fields['source_pin_count']!r} != checked_object_count={chk_cnt!r}."
                        )
                if "registry_disk_matches_manifest" in c_fields and "registry_disk_matches_manifest" in obs:
                    if c_fields["registry_disk_matches_manifest"] is not obs["registry_disk_matches_manifest"]:
                        errors.append("EXACT_ASSERTION_CONSUMED_VS_OBSERVED_REGISTRY_MATCH_CONFLICT")
                if ak == "topology_invariant_check":
                    if "total_pairs" in c_fields and _is_strict_int(chk_cnt) and c_fields["total_pairs"] != chk_cnt:
                        errors.append("EXACT_ASSERTION_CONSUMED_TOTAL_PAIRS_MISMATCH")
                    if "overlap_count" in c_fields and _is_strict_int(c_cnt) and c_fields["overlap_count"] != c_cnt:
                        errors.append("EXACT_ASSERTION_CONSUMED_OVERLAP_COUNT_MISMATCH")
                if c_fields.get("all_hashes_verified") is False and fnd == "matches_spec":
                    errors.append("EXACT_ASSERTION_UNVERIFIED_CONSUMED_HASHES_ON_MATCH")

                p0_res = payload.get("p0_check_result")
                if ak in (
                    "p0_whole_product_consistency",
                    "p0_cross_obligation_feasibility",
                    "p0_genome_integrity_scope",
                    "p0_safeguard_independence_graph",
                ):
                    if not isinstance(p0_res, Mapping) or len(p0_res) == 0:
                        errors.append(
                            f"EXACT_ASSERTION_MISSING_P0_CHECK_RESULT: assertion_kind={ak!r} requires non-empty p0_check_result."
                        )
                    else:
                        if p0_res.get("finding") != fnd:
                            errors.append(
                                f"EXACT_ASSERTION_P0_FINDING_MISMATCH: p0_check_result.finding={p0_res.get('finding')!r} != state.finding={fnd!r}."
                            )
                        if ak == "p0_whole_product_consistency":
                            if fnd == "matches_spec" and (
                                p0_res.get("coherent") is not True
                                or p0_res.get("all_component_hashes_valid") is not True
                            ):
                                errors.append("EXACT_ASSERTION_P0_1_RESULT_CONTRADICTS_MATCH")
                            if fnd == "contradicts_spec" and p0_res.get("coherent") is not False:
                                errors.append("EXACT_ASSERTION_P0_1_RESULT_CONTRADICTS_REJECTION")
                        elif ak == "p0_cross_obligation_feasibility":
                            feas = p0_res.get("feasible_options")
                            if fnd == "matches_spec" and (not isinstance(feas, list) or len(feas) == 0):
                                errors.append("EXACT_ASSERTION_P0_2_EMPTY_FEASIBLE_ON_MATCH")
                            if fnd == "contradicts_spec" and isinstance(feas, list) and len(feas) > 0:
                                errors.append("EXACT_ASSERTION_P0_2_NONEMPTY_FEASIBLE_ON_CONTRADICTION")
                        elif ak == "p0_genome_integrity_scope":
                            if fnd == "no_verdict_refused" and p0_res.get("claim_rejected") is not True:
                                errors.append("EXACT_ASSERTION_P0_3_NOT_REJECTED_ON_REFUSAL")
                            if fnd == "matches_spec" and p0_res.get("claim_rejected") is not False:
                                errors.append("EXACT_ASSERTION_P0_3_REJECTED_ON_MATCH")
                        elif ak == "p0_safeguard_independence_graph":
                            if fnd == "matches_spec" and p0_res.get("independence_credit_permitted") is not True:
                                errors.append("EXACT_ASSERTION_P0_4_INDEPENDENCE_DENIED_ON_MATCH")
                            if fnd == "contradicts_spec" and p0_res.get("independence_credit_permitted") is not False:
                                errors.append("EXACT_ASSERTION_P0_4_INDEPENDENCE_PERMITTED_ON_CONTRADICTION")
                elif isinstance(p0_res, Mapping) and p0_res.get("finding") in VALID_FINDING_STATES:
                    if p0_res["finding"] != fnd:
                        errors.append(
                            f"EXACT_ASSERTION_P0_FINDING_MISMATCH: p0_check_result.finding={p0_res['finding']!r} != state.finding={fnd!r}."
                        )

                if fnd == "matches_spec":
                    if "expected_pin_count" in t_spec:
                        exp_pins = t_spec["expected_pin_count"]
                        if not _is_strict_int(exp_pins) or exp_pins < 1:
                            errors.append(f"EXACT_ASSERTION_INVALID_EXPECTED_PIN_COUNT: {exp_pins!r}")
                        elif _is_strict_int(m_cnt) and _is_strict_int(chk_cnt):
                            if m_cnt < exp_pins or chk_cnt < exp_pins:
                                errors.append(
                                    f"EXACT_ASSERTION_THRESHOLD_EXPECTED_PIN_COUNT_NOT_MET: matched_count={m_cnt}, checked_object_count={chk_cnt} < threshold_spec.expected_pin_count={exp_pins}."
                                )
                            if isinstance(dig_v, Mapping) and len(dig_v) < exp_pins:
                                errors.append(
                                    f"EXACT_ASSERTION_DIGESTS_BELOW_EXPECTED_PIN_COUNT: len(digests_verified)={len(dig_v)} < expected_pin_count={exp_pins}."
                                )
                    if "required_matched_fraction" in t_spec and _is_strict_number(t_spec["required_matched_fraction"]):
                        if _is_strict_int(chk_cnt) and chk_cnt > 0 and _is_strict_int(m_cnt):
                            if (float(m_cnt) / float(chk_cnt)) + 1e-12 < float(t_spec["required_matched_fraction"]):
                                errors.append(
                                    "EXACT_ASSERTION_THRESHOLD_MATCHED_FRACTION_NOT_MET"
                                )
                    if "expected_total_pairs" in t_spec:
                        exp_tp = t_spec["expected_total_pairs"]
                        if not _is_strict_int(exp_tp) or exp_tp < 1:
                            errors.append(f"EXACT_ASSERTION_INVALID_EXPECTED_TOTAL_PAIRS: {exp_tp!r}")
                        elif _is_strict_int(chk_cnt) and _is_strict_int(m_cnt):
                            if chk_cnt != exp_tp or m_cnt != exp_tp:
                                errors.append(
                                    f"EXACT_ASSERTION_THRESHOLD_EXPECTED_TOTAL_PAIRS_NOT_MET: checked={chk_cnt}, matched={m_cnt} != expected_total_pairs={exp_tp}."
                                )
                    if "max_overlap_pairs" in t_spec and _is_strict_int(t_spec["max_overlap_pairs"]) and _is_strict_int(c_cnt):
                        if c_cnt > t_spec["max_overlap_pairs"]:
                            errors.append("EXACT_ASSERTION_THRESHOLD_MAX_OVERLAP_EXCEEDED")
                    if "max_conflicts" in t_spec and _is_strict_int(t_spec["max_conflicts"]) and _is_strict_int(c_cnt):
                        if c_cnt > t_spec["max_conflicts"]:
                            errors.append("EXACT_ASSERTION_THRESHOLD_MAX_CONFLICTS_EXCEEDED")
                    if t_spec.get("required_coherent") is True and obs.get("coherent") is not True:
                        errors.append("EXACT_ASSERTION_THRESHOLD_REQUIRED_COHERENT_NOT_MET")
                    if "min_feasible_options" in t_spec and _is_strict_int(t_spec["min_feasible_options"]) and _is_strict_int(m_cnt):
                        if m_cnt < t_spec["min_feasible_options"]:
                            errors.append("EXACT_ASSERTION_THRESHOLD_MIN_FEASIBLE_OPTIONS_NOT_MET")

        if ev_type == "conditional_model" and len(payload) > 0:
            if payload.get("uncertainty_crosses_decision_boundary") is True and exe == "completed":
                # Uncertainty crossing decision boundary forbids favourable/hard-veto claims,
                # while still permitting explicit unresolved or solver-failure adverse findings.
                if fnd in ("inside_bound", "outside_bound", "matches_spec"):
                    errors.append(
                        f"MODEL_UNCERTAINTY_CROSSES_BOUNDARY_MUST_BE_UNRESOLVED: when uncertainty crosses decision boundary, finding cannot be {fnd!r} (must be unresolved, no_verdict_refused, or solver-failure adverse_concern)."
                    )
            if (
                payload.get("model_out_of_scope") is True
                or payload.get("model_uncalibrated_or_failed_benchmark") is True
            ) and exe == "completed" and fnd == "outside_bound":
                errors.append(
                    "REFUSED_UNCALIBRATED_OR_OUT_OF_SCOPE_HARD_VETO: out-of-scope or uncalibrated model cannot issue 'outside_bound' veto (must remain unresolved or no_verdict_refused)."
                )
            # ASTRA-R05-01: When non-stale, enforce threshold_spec <-> bound_spec contract agreement.
            if not is_preserved_stale_downgrade:
                cm_aspec = record.get("assessment_spec") if isinstance(record.get("assessment_spec"), Mapping) else {}
                cm_tspec = cm_aspec.get("threshold_spec") if isinstance(cm_aspec.get("threshold_spec"), Mapping) else {}
                cm_bspec = payload.get("bound_spec") if isinstance(payload.get("bound_spec"), Mapping) else {}
                if cm_tspec and cm_bspec:
                    t_ver = cm_tspec.get("contract_version")
                    b_ver = cm_bspec.get("contract_version")
                    if (t_ver is not None or b_ver is not None) and t_ver != b_ver:
                        errors.append(
                            f"CONDITIONAL_MODEL_THRESHOLD_VS_BOUND_SPEC_CONFLICT: contract_version threshold_spec={t_ver!r} != bound_spec={b_ver!r}."
                        )
                    key_pairs = (
                        ("t50_screen_max_min", "t50_screen_max_min"),
                        ("bpr15_glucose_nadir_min_mM", "bpr15_exercise_nadir_min_mM"),
                        ("analytic_tol_min", "analytic_tol_min"),
                        ("solver_agreement_tol_min", "solver_agreement_tol_min"),
                        ("dt_finest_tol_min", "dt_finest_tol_min"),
                        ("conservation_tol", "conservation_tol"),
                        ("holdup_identity_tol_min", "holdup_identity_tol_min"),
                        ("bpr15_nadir_agreement_tol_mM", "bpr15_nadir_agreement_tol_mM"),
                        ("buckingham_fvm_tol_min", "buckingham_fvm_tol_min"),
                        ("buckingham_spectral_tol_min", "buckingham_spectral_tol_min"),
                        ("time_scale_fvm_tol_min", "time_scale_fvm_tol_min"),
                        ("time_scale_spectral_tol_min", "time_scale_spectral_tol_min"),
                    )
                    for tk, bk in key_pairs:
                        if tk in cm_tspec and bk in cm_bspec:
                            tv = cm_tspec[tk]
                            bv = cm_bspec[bk]
                            if not _is_strict_number(tv) or not _is_strict_number(bv) or float(tv) <= 0.0 or float(bv) <= 0.0:
                                errors.append(
                                    f"CONDITIONAL_MODEL_THRESHOLD_NONFINITE_OR_NONPOSITIVE: {tk}={tv!r}, {bk}={bv!r}."
                                )
                            elif abs(float(tv) - float(bv)) > 1e-12:
                                errors.append(
                                    f"CONDITIONAL_MODEL_THRESHOLD_VS_BOUND_SPEC_CONFLICT: threshold_spec.{tk}={tv!r} != bound_spec.{bk}={bv!r}."
                                )
                    dec_b = cm_bspec.get("dec134_full_washout_bounds_min")
                    if isinstance(dec_b, Mapping):
                        for tk, bk in (
                            ("dec134_t50_max_min", "t50_max"),
                            ("dec134_mean_transit_max_min", "mean_transit_max"),
                            ("dec134_t90_max_min", "t90_max"),
                        ):
                            if tk in cm_tspec and bk in dec_b:
                                tv = cm_tspec[tk]
                                bv = dec_b[bk]
                                if not _is_strict_number(tv) or not _is_strict_number(bv) or float(tv) <= 0.0 or float(bv) <= 0.0:
                                    errors.append(
                                        f"CONDITIONAL_MODEL_THRESHOLD_NONFINITE_OR_NONPOSITIVE: {tk}={tv!r}, dec134.{bk}={bv!r}."
                                    )
                                elif abs(float(tv) - float(bv)) > 1e-12:
                                    errors.append(
                                        f"CONDITIONAL_MODEL_THRESHOLD_VS_BOUND_SPEC_CONFLICT: threshold_spec.{tk}={tv!r} != bound_spec.dec134_full_washout_bounds_min.{bk}={bv!r}."
                                    )
        if ev_type == "empirical_observation" and len(payload) > 0:
            if payload.get("stop_rule_fired") is True:
                if fnd in FAVOURABLE_FINDINGS:
                    errors.append(
                        "STOP_RULE_FIRED_CANNOT_BE_FAVOURABLE: empirical benchmark with stop_rule_fired=True cannot yield favourable finding."
                    )
                if payload.get("column_withheld_from_v1") is False:
                    errors.append(
                        "STOP_RULE_FIRED_MUST_WITHHOLD_COLUMN: stop_rule_fired=True cannot declare column_withheld_from_v1=False."
                    )
            if payload.get("synthetic_fixture") is True and exe == "completed":
                errors.append(
                    "SYNTHETIC_FIXTURE_REQUIRES_SYNTHETIC_EXECUTION: synthetic_fixture=True cannot report execution='completed'."
                )
        # Source receipt digest reconciliation (ASTRA-R02-04): verify source_receipt_sha256 against inputs.raw_source_digests!
        if len(payload) > 0 and ("source_receipt_sha256" in payload or "source_receipt_path" in payload):
            rec_inputs_map = record.get("inputs") if isinstance(record.get("inputs"), Mapping) else {}
            rec_raw_digs = rec_inputs_map.get("raw_source_digests") if isinstance(rec_inputs_map.get("raw_source_digests"), Mapping) else {}
            r_path = payload.get("source_receipt_path")
            r_sha = payload.get("source_receipt_sha256")
            if r_sha is not None:
                if not isinstance(r_sha, str) or not re.fullmatch(r"[0-9a-f]{64}", r_sha):
                    errors.append("SOURCE_RECEIPT_INVALID_SHA256: source_receipt_sha256 must be 64-hex lowercase SHA-256.")
                if not _is_nonempty_str(r_path):
                    errors.append("SOURCE_RECEIPT_MISSING_PATH: source_receipt_sha256 requires a non-empty source_receipt_path.")
                else:
                    r_path_clean = str(r_path).strip()
                    if r_path_clean not in rec_raw_digs:
                        errors.append(
                            f"SOURCE_RECEIPT_PATH_UNBOUND: source_receipt_path={r_path_clean!r} is missing from inputs.raw_source_digests."
                        )
                    elif rec_raw_digs[r_path_clean] != r_sha:
                        errors.append(
                            f"SOURCE_RECEIPT_SHA256_MISMATCH: evidence_payload.source_receipt_sha256 ({r_sha[:16]}) != inputs.raw_source_digests[{r_path_clean!r}] ({str(rec_raw_digs[r_path_clean])[:16]})."
                        )
        # Mandatory assessed_run_key receipt binding (ASTRA-R02-05 & ASTRA-R03-04)
        if len(payload) > 0:
            ark = payload.get("assessed_run_key")
            if is_preserved_stale_downgrade:
                sup_prior_rk = (
                    record.get("superseded_assessment", {}).get("prior_run_key")
                    if isinstance(record.get("superseded_assessment"), Mapping)
                    else None
                )
                if ark is not None and ark not in (record.get("run_key"), sup_prior_rk):
                    errors.append(
                        f"EVIDENCE_PAYLOAD_RUN_KEY_MISMATCH: stale downgrade assessed_run_key={ark!r} matches neither run_key nor prior_run_key."
                    )
            else:
                if require_evidence_payload and ark is None:
                    errors.append(
                        "EVIDENCE_PAYLOAD_MISSING_ASSESSED_RUN_KEY: non-stale evidence_payload requires assessed_run_key == record.run_key."
                    )
                elif ark is not None and ark != record.get("run_key"):
                    errors.append(
                        f"EVIDENCE_PAYLOAD_RUN_KEY_MISMATCH: evidence_payload.assessed_run_key={ark!r} != record.run_key={record.get('run_key')!r}."
                    )
        if ev_type == "exploratory_prediction":
            if fnd in FAVOURABLE_FINDINGS:
                errors.append(
                    "EXPLORATORY_PREDICTION_CANNOT_BE_FAVOURABLE: exploratory_prediction cannot issue matches_spec or inside_bound."
                )
            if (
                payload.get("raw_run_verified_here") is False
                or payload.get("verification_status") == "reported_raw_unverified_here"
            ) and exe == "completed":
                errors.append(
                    "UNVERIFIED_EXPLORATORY_RUN_CANNOT_BE_COMPLETED: raw_run_verified_here=False requires non-completed execution state (e.g. unassessable or reported_raw_unverified)."
                )
            if (
                payload.get("verification_status") == "reported_raw_unverified_here"
                and payload.get("raw_run_verified_here") is True
            ):
                errors.append(
                    "EXPLORATORY_STATUS_CONTRADICTION: verification_status='reported_raw_unverified_here' contradicts raw_run_verified_here=True."
                )
            if (
                payload.get("public_verifier_passes_raw_results_none") is True
                and payload.get("raw_run_verified_here") is True
            ):
                errors.append(
                    "EXPLORATORY_VERIFIER_NONE_CONTRADICTION: public_verifier_passes_raw_results_none=True contradicts raw_run_verified_here=True."
                )

        # Model scope / calibration / synthetic fixture check
        if payload.get("model_out_of_scope") is True and fnd in FAVOURABLE_FINDINGS:
            errors.append("REFUSED_OUT_OF_SCOPE_MODEL_VERDICT: out-of-scope model cannot issue favourable finding.")
        if payload.get("model_uncalibrated_or_failed_benchmark") is True and fnd in FAVOURABLE_FINDINGS:
            errors.append("REFUSED_UNCALIBRATED_MODEL_VERDICT: uncalibrated/failed model cannot issue favourable finding.")
        if payload.get("synthetic_fixture") is True and (
            fnd in FAVOURABLE_FINDINGS or auth == "disposition_locked"
        ):
            errors.append("REFUSED_SYNTHETIC_FIXTURE_VERDICT: synthetic fixture cannot issue biological or release verdict.")
        open_holds = [
            c
            for c in open_adv_list
            if c.get("status") == "OPEN" and c.get("finding") == "hold"
        ]
        if open_holds and fnd in FAVOURABLE_FINDINGS:
            errors.append(
                "UNRESOLVED_OPEN_HOLD_BLOCKS_FAVOURABLE_FINDING: explicit LinkedDisposition required to discharge hold."
            )

    # Per-evidence-type `evidence_payload` sub-schema lock + RFC 8259 canonical JSON check (no NaN/Inf)
    if ev_type in VALID_EVIDENCE_TYPES:
        raw_ep = record.get("evidence_payload")
        if raw_ep is None or isinstance(raw_ep, Mapping):
            errors.extend(
                validate_evidence_payload(
                    str(ev_type),
                    raw_ep,
                    require_nonempty=require_evidence_payload,
                )
            )
            if isinstance(raw_ep, Mapping):
                try:
                    _canonicalize_json_value(raw_ep)
                except ValueError as exc:
                    errors.append(f"EVIDENCE_PAYLOAD_NON_CANONICAL_JSON: {exc}")
        elif "evidence_payload must be a mapping when provided." not in errors:
            errors.append("evidence_payload must be a mapping when provided.")

    # Separate Run key and Assessment key verification
    inputs = record.get("inputs")
    assessment_spec = record.get("assessment_spec")
    if not isinstance(inputs, Mapping):
        errors.append("inputs block must be a mapping.")
    if not isinstance(assessment_spec, Mapping):
        errors.append("assessment_spec block must be a mapping.")
    if isinstance(subject, Mapping) and isinstance(inputs, Mapping) and not any(
        e.startswith("Invalid subject:") for e in errors
    ):
        try:
            expected_run_key = compute_run_key(subject, inputs)
            if record.get("run_key") != expected_run_key:
                errors.append(
                    f"run_key mismatch: recorded={record.get('run_key')!r} != computed={expected_run_key!r}."
                )
            if isinstance(assessment_spec, Mapping) and _is_nonempty_str(record.get("claim_id")):
                expected_assess_key = compute_assessment_key(
                    expected_run_key, str(record["claim_id"]), assessment_spec
                )
                if record.get("assessment_key") != expected_assess_key:
                    errors.append(
                        f"assessment_key mismatch: recorded={record.get('assessment_key')!r} != computed={expected_assess_key!r}."
                    )
        except ValueError as exc:
            errors.append(f"Invalid key computation input: {exc}")

    # Strict +0.00 pp odds isolation
    delta_pp = record.get("live_odds_delta_pp")
    if isinstance(delta_pp, bool) or not _is_strict_number(delta_pp) or float(delta_pp) != 0.0:
        errors.append("ODDS_ISOLATION_VIOLATION: live_odds_delta_pp must be strictly 0.0.")
    if record.get("odds_mutation_permitted") is not False:
        errors.append("ODDS_ISOLATION_VIOLATION: odds_mutation_permitted must be strictly False.")

    # Deep recursive forbidden private key check across the entire record (ASTRA-R02-03)
    rec_priv_keys, _ = scan_record_for_forbidden_private_exports(
        record,
        allow_private_local=True,
        check_excluded_paths=False,
    )
    for fk_hit in rec_priv_keys:
        errors.append(f"FORBIDDEN_NESTED_PRIVATE_KEY: {fk_hit}")

    # Publication permission verification (closed recursive provenance gate + allowlist + deep private scan + text backstop)
    pub_perm = record.get("publication_permission")
    raw_source_digests = inputs.get("raw_source_digests") if isinstance(inputs, Mapping) else None
    recomputed_perm = evaluate_publication_permission(
        record.get("provenance") or {},
        public_text_fields=_extract_public_text_fields(record),
        raw_source_digests=raw_source_digests,
        public_allowlist=public_allowlist,
        claim_record=record,
    )
    if (
        not isinstance(pub_perm, Mapping)
        or pub_perm.get("permitted") != recomputed_perm["permitted"]
        or pub_perm.get("status") != recomputed_perm["status"]
    ):
        errors.append(
            f"publication_permission mismatch vs provenance gate: recorded={pub_perm!r}, recomputed={recomputed_perm!r}."
        )

    return {
        "valid": len(errors) == 0,
        "errors": errors,
        "recomputed_publication_permission": recomputed_perm,
    }


def evaluate_model_or_fixture_refusal(
    *,
    evidence_type: str,
    model_supported_endpoint: bool = True,
    model_calibrated: bool = True,
    benchmark_failed: bool = False,
    synthetic_fixture: bool = False,
    numeric_value: Optional[float] = None,
    requested_verdict: str = "biological_clearance",
) -> Dict[str, Any]:
    """Enforce Astra Test 6: unsupported affinity, uncalibrated model, or synthetic gate receipt
    can NEVER yield a biological or release verdict even when a numeric value exists."""
    if evidence_type not in VALID_EVIDENCE_TYPES:
        raise ValueError(f"Invalid evidence_type: {evidence_type!r}")
    reasons: List[str] = []
    execution = "completed"

    if not model_supported_endpoint:
        reasons.append("UNSUPPORTED_MODEL_ENDPOINT_SCOPE")
        execution = "unassessable"
    if not model_calibrated:
        reasons.append("UNCALIBRATED_MODEL")
        execution = "unassessable"
    if benchmark_failed:
        reasons.append("PREREGISTERED_BENCHMARK_STOP_RULE_FAILED")
        execution = "unassessable"
    if synthetic_fixture:
        reasons.append("SYNTHETIC_FIXTURE_NOT_PHYSICAL_EVIDENCE")
        execution = "synthetic_fixture_only"

    if reasons:
        return {
            "verdict_permitted": False,
            "biological_verdict": None,
            "release_verdict": None,
            "execution": execution,
            "finding": "no_verdict_refused",
            "authority": "non_authorizing_record",
            "numeric_value_observed_non_binding": numeric_value,
            "requested_verdict_refused": requested_verdict,
            "reasons": reasons,
        }

    # Even if calibrated and non-synthetic, conditional models / exploratory predictions cannot grant release authority.
    if evidence_type in ("conditional_model", "exploratory_prediction") and requested_verdict in (
        "biological_clearance",
        "release_authorized",
    ):
        return {
            "verdict_permitted": False,
            "biological_verdict": None,
            "release_verdict": None,
            "execution": "completed",
            "finding": "no_verdict_refused",
            "authority": "non_authorizing_record",
            "numeric_value_observed_non_binding": numeric_value,
            "requested_verdict_refused": requested_verdict,
            "reasons": [f"EVIDENCE_TYPE_{evidence_type.upper()}_CANNOT_GRANT_{requested_verdict.upper()}"],
        }

    return {
        "verdict_permitted": True,
        "execution": "completed",
        "finding": "inside_bound",
        "authority": "non_authorizing_record",
        "numeric_value_observed": numeric_value,
        "reasons": [],
    }


def _payload_has_positive_numerical_subdecision(payload: Any) -> bool:
    """Detect whether an evidence_payload carries a positive numerical verification subdecision
    (e.g. Stage-5 conditional_model with all_verification_checks_passed=True, positive
    verification_checks flags, or bound_spec) whose validity depends on assessment thresholds."""
    if not isinstance(payload, Mapping) or len(payload) == 0:
        return False
    cq = payload.get("computed_quantities")
    if isinstance(cq, Mapping) and cq.get("all_verification_checks_passed") is True:
        return True
    vc = payload.get("verification_checks")
    if isinstance(vc, Mapping) and any(v is True for v in vc.values()):
        return True
    if payload.get("payload_type") == "conditional_model" and isinstance(payload.get("bound_spec"), Mapping) and len(payload["bound_spec"]) > 0:
        return True
    return False


def reassess_existing_run_on_threshold_change(
    prior_record: Mapping[str, Any],
    new_assessment_spec: Mapping[str, Any],
    new_finding: Optional[str],
    *,
    new_evidence_payload: Optional[Mapping[str, Any]] = None,
    public_allowlist: Optional[Iterable[str]] = None,
) -> Dict[str, Any]:
    """Enforce Astra Test 2 & ASTRA-R01-06: same 4 design hashes + revised decision threshold ->
    run_key stays identical, assessment_key changes, prior favourable conclusion cannot stay current
    without a compatible receipt proving the new threshold is satisfied, and an open hold or
    non-completed run cannot be silently cleared by relaxing thresholds."""
    if new_finding is not None and new_finding not in VALID_FINDING_STATES:
        raise ValueError(f"Invalid new_finding: {new_finding!r}")

    prior_run_key = str(prior_record["run_key"])
    claim_id = str(prior_record["claim_id"])
    new_assessment_key = compute_assessment_key(prior_run_key, claim_id, new_assessment_spec)
    threshold_changed = new_assessment_key != prior_record["assessment_key"]

    updated = json.loads(json.dumps(prior_record))
    prior_state = dict(prior_record["state"])
    if prior_state.get("execution") in NON_FAVOURABLE_EXECUTIONS and new_finding in FAVOURABLE_FINDINGS:
        raise ValueError(
            f"Cannot assign favourable finding {new_finding!r} when run execution is {prior_state.get('execution')!r}"
        )

    open_concerns: List[Dict[str, Any]] = list(updated.get("open_adverse_findings") or [])
    prior_finding = prior_state["finding"]
    prior_fid = f"{claim_id}:{prior_record['assessment_key'][:12]}"
    if prior_finding in ADVERSE_OR_OPEN_FINDINGS:
        already_tracked = any(
            c.get("finding_id") == prior_fid
            or (
                c.get("status") == "OPEN"
                and c.get("finding") == prior_finding
                and c.get("carried_over_assessment_key") == prior_record["assessment_key"]
            )
            for c in open_concerns
        )
        if not already_tracked:
            open_concerns.append(
                {
                    "finding_id": prior_fid,
                    "finding": prior_finding,
                    "origin_run_key": prior_run_key,
                    "origin_assessment_key": prior_record["assessment_key"],
                    "status": "OPEN",
                    "display_note": "Earlier concern still open.",
                }
            )

    hold_retained = False
    if threshold_changed:
        for c in open_concerns:
            if c.get("status") == "OPEN":
                c["stale_since_threshold_change"] = True
                c["display_note"] = "Earlier concern still open. The decision threshold has changed since this check."

        only_threshold_changed = (
            new_assessment_spec.get("threshold_spec") != prior_record["assessment_spec"].get("threshold_spec")
            and {k: v for k, v in new_assessment_spec.items() if k != "threshold_spec"}
            == {k: v for k, v in prior_record["assessment_spec"].items() if k != "threshold_spec"}
        )
        prior_stale_freshness = "stale_threshold_changed" if only_threshold_changed else "stale_assessment_changed"
        prior_stale_record = {
            "prior_run_key": prior_run_key,
            "prior_assessment_key": prior_record["assessment_key"],
            "prior_finding": prior_state["finding"],
            "prior_freshness": prior_stale_freshness,
            "reassessment_required": True,
        }
        updated["assessment_spec"] = json.loads(json.dumps(dict(new_assessment_spec)))
        updated["assessment_key"] = new_assessment_key
        updated["superseded_assessment"] = prior_stale_record
        if new_evidence_payload is not None:
            updated["evidence_payload"] = json.loads(json.dumps(dict(new_evidence_payload)))

        has_open_hold = any(c.get("status") == "OPEN" and c.get("finding") == "hold" for c in open_concerns)
        prior_ep = prior_record.get("evidence_payload") if isinstance(prior_record.get("evidence_payload"), Mapping) else {}
        has_prior_payload = len(prior_ep) > 0
        prior_has_positive_subdecision = _payload_has_positive_numerical_subdecision(prior_ep)
        stale_reassessment_without_payload = (
            new_finding is None
            or (
                has_prior_payload
                and new_evidence_payload is None
                and (
                    new_finding in FAVOURABLE_FINDINGS
                    or (new_finding == "unresolved" and prior_has_positive_subdecision)
                )
            )
        )
        if stale_reassessment_without_payload:
            updated["state"]["finding"] = "hold" if has_open_hold else "unresolved"
            updated["state"]["freshness"] = prior_stale_freshness
            hold_retained = has_open_hold
        elif has_open_hold and new_finding in FAVOURABLE_FINDINGS:
            updated["state"]["finding"] = "hold"
            hold_retained = True
            for c in open_concerns:
                if c.get("status") == "OPEN" and c.get("finding") == "hold":
                    c["carried_over_assessment_key"] = new_assessment_key
            updated["state"]["freshness"] = (
                "current" if prior_state.get("execution") == "completed" else "stale_assessment_changed"
            )
        else:
            updated["state"]["finding"] = new_finding
            updated["state"]["freshness"] = (
                "current" if prior_state.get("execution") == "completed" else "stale_assessment_changed"
            )
            # If favourable under a changed threshold, verify receipt compatibility against the new spec!
            if new_finding in FAVOURABLE_FINDINGS or (new_finding == "unresolved" and prior_has_positive_subdecision):
                updated["open_adverse_findings"] = open_concerns
                raw_digs = (updated.get("inputs") or {}).get("raw_source_digests")
                recomp_perm = evaluate_publication_permission(
                    updated.get("provenance") or {},
                    public_text_fields=_extract_public_text_fields(updated),
                    raw_source_digests=raw_digs,
                    public_allowlist=public_allowlist,
                    claim_record=updated,
                )
                prior_perm = prior_record.get("publication_permission") or {}
                if (
                    public_allowlist is None
                    and prior_perm.get("permitted") is False
                    and prior_perm.get("status") == "DENIED_NON_PUBLIC_ALLOWLIST_SOURCE"
                    and recomp_perm.get("permitted") is True
                ):
                    recomp_perm = dict(prior_perm)
                updated["publication_permission"] = recomp_perm
                probe_val = validate_claim_record(updated, public_allowlist=public_allowlist)
                if not probe_val["valid"]:
                    updated["state"]["finding"] = "hold" if has_open_hold else "unresolved"
                    updated["state"]["freshness"] = prior_stale_freshness
            elif new_finding in ADVERSE_OR_OPEN_FINDINGS:
                nfid = f"{claim_id}:{new_assessment_key[:12]}"
                if not any(c.get("finding_id") == nfid for c in open_concerns):
                    open_concerns.append(
                        {
                            "finding_id": nfid,
                            "finding": new_finding,
                            "origin_run_key": prior_run_key,
                            "origin_assessment_key": new_assessment_key,
                            "status": "OPEN",
                        }
                    )

        updated["open_adverse_findings"] = open_concerns
        raw_digs = (updated.get("inputs") or {}).get("raw_source_digests")
        final_perm = evaluate_publication_permission(
            updated.get("provenance") or {},
            public_text_fields=_extract_public_text_fields(updated),
            raw_source_digests=raw_digs,
            public_allowlist=public_allowlist,
            claim_record=updated,
        )
        prior_perm = prior_record.get("publication_permission") or {}
        if (
            public_allowlist is None
            and prior_perm.get("permitted") is False
            and prior_perm.get("status") == "DENIED_NON_PUBLIC_ALLOWLIST_SOURCE"
            and final_perm.get("permitted") is True
        ):
            final_perm = dict(prior_perm)
        updated["publication_permission"] = final_perm

    prior_has_pos_sub = _payload_has_positive_numerical_subdecision(prior_record.get("evidence_payload"))
    return {
        "run_key_unchanged": (updated["run_key"] == prior_run_key),
        "assessment_key_changed": threshold_changed,
        "prior_favourable_invalidated": threshold_changed and (prior_state["finding"] in FAVOURABLE_FINDINGS),
        "prior_numerical_subdecision_invalidated": bool(
            threshold_changed and prior_has_pos_sub and updated["state"]["freshness"] != "current"
        ),
        "open_hold_retained_pending_disposition": hold_retained,
        "record": updated,
    }


def reconcile_claim_lifecycle(
    prior_record: Mapping[str, Any],
    *,
    new_inputs: Optional[Mapping[str, Any]] = None,
    new_assessment_spec: Optional[Mapping[str, Any]] = None,
    new_execution: str = "completed",
    new_finding: Optional[str] = None,
    new_evidence_payload: Optional[Mapping[str, Any]] = None,
    new_error_reason: Optional[str] = None,
    explicit_disposition: Optional[Mapping[str, Any]] = None,
    public_allowlist: Optional[Iterable[str]] = None,
) -> Dict[str, Any]:
    """Enforce sticky adverse findings, staleness on input/threshold changes, and explicit linked dispositions
    (Astra Test 5, P1, and ASTRA-R01-06 / ASTRA-R01-07).

    - Input change without a compatible new run receipt marks `stale_input_changed` + `unresolved` (or `hold`
      if an open hold remains) and NEVER retains `current` + favourable finding.
    - Assessment/threshold change without a compatible new assessment & receipt marks `stale_assessment_changed`
      + `unresolved` (or `hold` if an open hold remains) and preserves earlier evidence in `superseded_assessment`.
    - Next run erroring (`execution == 'error'`) preserves BOTH all earlier open adverse findings AND the
      current run error AND prior staleness simultaneously.
    - A rerun alone NEVER discharges a reviewed hold; requires an explicit LinkedDisposition whose
      target_finding_id matches an actual OPEN finding (attaching historical target origin keys).
    """
    if new_execution not in VALID_EXECUTION_STATES:
        raise ValueError(f"Invalid new_execution: {new_execution!r}")
    if new_finding is not None and new_finding not in VALID_FINDING_STATES:
        raise ValueError(f"Invalid new_finding: {new_finding!r}")

    updated = json.loads(json.dumps(prior_record))
    open_concerns: List[Dict[str, Any]] = list(updated.get("open_adverse_findings") or [])

    # Bootstrap prior adverse finding if it is neither already indexed by finding_id nor an
    # already-carried-over OPEN finding under the same assessment_key.
    prior_finding = prior_record["state"]["finding"]
    prior_assess_key = str(prior_record["assessment_key"])
    prior_run_key = str(prior_record["run_key"])
    prior_fid = f"{prior_record['claim_id']}:{prior_assess_key[:12]}"
    if prior_finding in ADVERSE_OR_OPEN_FINDINGS:
        already_tracked = any(
            c.get("finding_id") == prior_fid
            or (
                c.get("status") == "OPEN"
                and c.get("finding") == prior_finding
                and c.get("carried_over_assessment_key") == prior_assess_key
            )
            for c in open_concerns
        )
        if not already_tracked:
            open_concerns.append(
                {
                    "finding_id": prior_fid,
                    "finding": prior_finding,
                    "origin_run_key": prior_run_key,
                    "origin_assessment_key": prior_assess_key,
                    "status": "OPEN",
                    "display_note": "Earlier concern still open.",
                }
            )

    input_changed = False
    if new_inputs is not None:
        new_run_key = compute_run_key(prior_record["subject"], new_inputs)
        input_changed = new_run_key != prior_run_key
        updated["inputs"] = json.loads(json.dumps(dict(new_inputs)))
        updated["run_key"] = new_run_key

    effective_spec = new_assessment_spec if new_assessment_spec is not None else updated["assessment_spec"]
    new_assess_key = compute_assessment_key(updated["run_key"], updated["claim_id"], effective_spec)
    threshold_changed = (new_assessment_spec is not None) and (
        compute_assessment_key(prior_run_key, prior_record["claim_id"], effective_spec)
        != prior_assess_key
    )
    if new_assessment_spec is not None:
        updated["assessment_spec"] = json.loads(json.dumps(dict(new_assessment_spec)))
    updated["assessment_key"] = new_assess_key

    if new_evidence_payload is not None:
        updated["evidence_payload"] = json.loads(json.dumps(dict(new_evidence_payload)))

    def _restore_prior_evidence() -> None:
        if "evidence_payload" in prior_record:
            updated["evidence_payload"] = json.loads(json.dumps(prior_record["evidence_payload"]))
        else:
            updated.pop("evidence_payload", None)

    if input_changed:
        for c in open_concerns:
            if c.get("status") == "OPEN":
                c["stale_since_input_change"] = True
                c["display_note"] = "Earlier concern still open. The design has changed since this check."
    if threshold_changed:
        for c in open_concerns:
            if c.get("status") == "OPEN":
                c["stale_since_threshold_change"] = True
                if not input_changed:
                    c["display_note"] = (
                        "Earlier concern still open. The decision threshold has changed since this check."
                    )

    # Handle explicit linked disposition (MUST match an actual OPEN finding!)
    dispositions = list(updated.get("linked_dispositions") or [])
    if explicit_disposition is not None:
        req_disp_fields = (
            "disposition_id",
            "target_finding_id",
            "reviewer",
            "decision_id",
            "rationale",
            "supporting_evidence_ref",
            "disposition_action",
        )
        missing = [f for f in req_disp_fields if not _is_nonempty_str(explicit_disposition.get(f))]
        if missing:
            raise ValueError(f"Incomplete LinkedDisposition missing fields: {missing}")
        if explicit_disposition["disposition_action"] not in VALID_DISPOSITION_ACTIONS:
            raise ValueError(f"Invalid disposition_action: {explicit_disposition['disposition_action']!r}")
        target_fid = str(explicit_disposition["target_finding_id"]).strip()
        matched_open = [
            c for c in open_concerns if c.get("finding_id") == target_fid and c.get("status") == "OPEN"
        ]
        if not matched_open:
            raise ValueError(
                f"LinkedDisposition target_finding_id={target_fid!r} does not match any OPEN finding."
            )
        disp_copy = dict(explicit_disposition)
        # Bind historical target keys explicitly if omitted; verify if provided.
        target_item = matched_open[0]
        if disp_copy.get("target_origin_run_key") is None:
            disp_copy["target_origin_run_key"] = target_item["origin_run_key"]
        elif disp_copy["target_origin_run_key"] != target_item["origin_run_key"]:
            raise ValueError("LinkedDisposition target_origin_run_key does not match OPEN finding origin_run_key.")
        if disp_copy.get("target_origin_assessment_key") is None:
            disp_copy["target_origin_assessment_key"] = target_item["origin_assessment_key"]
        elif disp_copy["target_origin_assessment_key"] != target_item["origin_assessment_key"]:
            raise ValueError(
                "LinkedDisposition target_origin_assessment_key does not match OPEN finding origin_assessment_key."
            )
        dispositions.append(disp_copy)
        for c in matched_open:
            c["status"] = "DISCHARGED_BY_LINKED_DISPOSITION"
            c["disposition_id"] = disp_copy["disposition_id"]

    still_open = [c for c in open_concerns if c.get("status") == "OPEN"]
    prior_freshness = str(prior_record["state"]["freshness"])
    has_prior_payload = isinstance(prior_record.get("evidence_payload"), Mapping) and len(
        prior_record.get("evidence_payload") or {}
    ) > 0

    def _stale_or_prior_freshness() -> str:
        if input_changed:
            return "stale_input_changed"
        if threshold_changed:
            return "stale_assessment_changed"
        if prior_freshness != "current":
            return prior_freshness
        return "current"

    def _record_superseded(stale_reason: str) -> None:
        updated["superseded_assessment"] = {
            "prior_run_key": prior_run_key,
            "prior_assessment_key": prior_assess_key,
            "prior_finding": prior_finding,
            "prior_freshness": stale_reason,
            "reassessment_required": True,
        }

    if new_execution == "error":
        err_reason = new_error_reason or "RUN_EXECUTION_ERROR"
        updated["state"]["execution"] = "error"
        updated["state"]["finding"] = "unresolved"
        updated["state"]["freshness"] = _stale_or_prior_freshness()
        updated["latest_run_error"] = err_reason
        err_hist = list(updated.get("run_error_history") or [])
        err_hist.append({"run_key": updated["run_key"], "error_reason": err_reason})
        updated["run_error_history"] = err_hist
        if input_changed or threshold_changed:
            _record_superseded(updated["state"]["freshness"])
    elif new_execution in NON_FAVOURABLE_EXECUTIONS:
        updated["state"]["execution"] = new_execution
        updated["state"]["finding"] = "unresolved"
        updated["state"]["freshness"] = _stale_or_prior_freshness()
        if input_changed or threshold_changed:
            _record_superseded(updated["state"]["freshness"])
    else:
        has_open_hold = any(c.get("finding") == "hold" for c in still_open)

        # ASTRA-R01-06, ASTRA-R02-05 & ASTRA-R03-04: Input change MUST bind a new run receipt
        # (`assessed_run_key == updated["run_key"]`) with closed per-type semantic receipt
        # validation and explicit configuration-vs-evidence check binding; reusing an old payload
        # (even with added cosmetic keys such as `caption='unchanged'`) ALWAYS fails closed to
        # stale_input_changed + unresolved/hold!
        stale_without_receipt = False
        ev_type_rec = str(updated.get("evidence_type") or "")
        new_ep_binds_run_key = (
            isinstance(new_evidence_payload, Mapping)
            and len(new_evidence_payload) > 0
            and new_evidence_payload.get("assessed_run_key") == updated["run_key"]
        )
        reused_stale_payload = (
            has_prior_payload
            and new_evidence_payload is not None
            and (
                not new_ep_binds_run_key
                or canonical_sha256(_extract_semantic_evidence_receipt(ev_type_rec, dict(new_evidence_payload)))
                == canonical_sha256(
                    _extract_semantic_evidence_receipt(ev_type_rec, dict(prior_record["evidence_payload"]))
                )
            )
        )
        prior_mult = (prior_record.get("inputs") or {}).get("multiplicity")
        new_mult = (updated.get("inputs") or {}).get("multiplicity")
        multiplicity_changed = input_changed and (new_mult != prior_mult)
        if input_changed:
            if new_finding is None or (
                new_finding in FAVOURABLE_FINDINGS
                and (
                    new_evidence_payload is None
                    or len(new_evidence_payload) == 0
                    or not new_ep_binds_run_key
                    or reused_stale_payload
                )
            ):
                stale_without_receipt = True
                _restore_prior_evidence()
                updated["state"]["execution"] = str(prior_record["state"]["execution"])
                updated["state"]["finding"] = "hold" if has_open_hold else "unresolved"
                updated["state"]["freshness"] = "stale_input_changed"
                _record_superseded("stale_input_changed")
        elif threshold_changed:
            prior_has_pos_sub_lc = _payload_has_positive_numerical_subdecision(prior_record.get("evidence_payload"))
            if new_finding is None or (
                has_prior_payload
                and (new_evidence_payload is None or len(new_evidence_payload) == 0)
                and (
                    new_finding in FAVOURABLE_FINDINGS
                    or (new_finding == "unresolved" and prior_has_pos_sub_lc)
                )
            ):
                stale_without_receipt = True
                _restore_prior_evidence()
                updated["state"]["execution"] = str(prior_record["state"]["execution"])
                updated["state"]["finding"] = "hold" if has_open_hold else "unresolved"
                updated["state"]["freshness"] = "stale_assessment_changed"
                _record_superseded("stale_assessment_changed")

        if not stale_without_receipt:
            updated["state"]["execution"] = "completed"
            updated["state"]["freshness"] = "current"
            updated["latest_run_error"] = None
            if input_changed or threshold_changed:
                _record_superseded("stale_input_changed" if input_changed else "stale_assessment_changed")

            if new_finding is not None:
                if has_open_hold and new_finding in FAVOURABLE_FINDINGS:
                    # A rerun (even after an intermediate error or stale run!) cannot silently discharge a reviewed hold.
                    updated["state"]["finding"] = "hold"
                    for c in still_open:
                        if c.get("finding") == "hold":
                            c["carried_over_assessment_key"] = updated["assessment_key"]
                else:
                    updated["state"]["finding"] = new_finding
                    if new_finding in FAVOURABLE_FINDINGS and (input_changed or threshold_changed):
                        # Verify strict receipt compatibility against the new inputs, configuration,
                        # closed per-type semantic receipt, multiplicity, and assessment_spec!
                        updated["open_adverse_findings"] = open_concerns
                        updated["linked_dispositions"] = dispositions
                        raw_digs_probe = (updated.get("inputs") or {}).get("raw_source_digests")
                        probe_perm = evaluate_publication_permission(
                            updated.get("provenance") or {},
                            public_text_fields=_extract_public_text_fields(updated),
                            raw_source_digests=raw_digs_probe,
                            public_allowlist=public_allowlist,
                            claim_record=updated,
                        )
                        prior_perm_p = prior_record.get("publication_permission") or {}
                        if (
                            public_allowlist is None
                            and prior_perm_p.get("permitted") is False
                            and prior_perm_p.get("status") == "DENIED_NON_PUBLIC_ALLOWLIST_SOURCE"
                            and probe_perm.get("permitted") is True
                        ):
                            probe_perm = dict(prior_perm_p)
                        updated["publication_permission"] = probe_perm
                        probe_val = validate_claim_record(
                            updated,
                            require_evidence_payload=bool(has_prior_payload or new_evidence_payload),
                            public_allowlist=public_allowlist,
                        )
                        mult_incompatible = False
                        if multiplicity_changed and _is_strict_int(new_mult):
                            ep_chk = updated.get("evidence_payload") if isinstance(updated.get("evidence_payload"), Mapping) else {}
                            if updated.get("evidence_type") == "exact_assertion" and len(ep_chk) > 0:
                                if (
                                    ep_chk.get("checked_object_count") != new_mult
                                    or ep_chk.get("matched_count") != new_mult
                                ):
                                    mult_incompatible = True
                        if (not probe_val["valid"]) or mult_incompatible:
                            _restore_prior_evidence()
                            updated["state"]["finding"] = "unresolved"
                            updated["state"]["freshness"] = (
                                "stale_input_changed" if input_changed else "stale_assessment_changed"
                            )
                    elif new_finding in ADVERSE_OR_OPEN_FINDINGS:
                        nfid = f"{updated['claim_id']}:{updated['assessment_key'][:12]}"
                        if not any(c.get("finding_id") == nfid for c in open_concerns):
                            open_concerns.append(
                                {
                                    "finding_id": nfid,
                                    "finding": new_finding,
                                    "origin_run_key": updated["run_key"],
                                    "origin_assessment_key": updated["assessment_key"],
                                    "status": "OPEN",
                                }
                            )
            elif prior_freshness != "current" and not explicit_disposition:
                # Preserve prior staleness when neither a new finding nor a new run receipt was provided.
                updated["state"]["freshness"] = prior_freshness

    updated["open_adverse_findings"] = open_concerns
    updated["linked_dispositions"] = dispositions
    raw_digs_final = (updated.get("inputs") or {}).get("raw_source_digests")
    final_perm = evaluate_publication_permission(
        updated.get("provenance") or {},
        public_text_fields=_extract_public_text_fields(updated),
        raw_source_digests=raw_digs_final,
        public_allowlist=public_allowlist,
        claim_record=updated,
    )
    prior_perm_f = prior_record.get("publication_permission") or {}
    if (
        public_allowlist is None
        and prior_perm_f.get("permitted") is False
        and prior_perm_f.get("status") == "DENIED_NON_PUBLIC_ALLOWLIST_SOURCE"
        and final_perm.get("permitted") is True
    ):
        final_perm = dict(prior_perm_f)
    updated["publication_permission"] = final_perm
    return updated


def aggregate_design_route_status(records: Sequence[Mapping[str, Any]]) -> Dict[str, Any]:
    """Enforce Astra Test 4: route-level concerns and matches are BOTH shown; never average
    or grant design-wide clearance when any route has a concern."""
    route_views: List[Dict[str, Any]] = []
    concerns: List[Dict[str, Any]] = []
    matches: List[Dict[str, Any]] = []

    for rec in records:
        subj = rec.get("subject") or {}
        route_id = subj.get("route_id")
        if isinstance(route_id, Mapping):
            route_id = route_id.get("value")
        st = rec.get("state") or {}
        open_adv = [c for c in (rec.get("open_adverse_findings") or []) if c.get("status") == "OPEN"]
        entry = {
            "claim_id": rec.get("claim_id"),
            "subject_id": subj.get("subject_id"),
            "route_id": route_id,
            "execution": st.get("execution"),
            "finding": st.get("finding"),
            "freshness": st.get("freshness"),
            "open_adverse_count": len(open_adv),
        }
        route_views.append(entry)
        if st.get("finding") in ADVERSE_OR_OPEN_FINDINGS or len(open_adv) > 0:
            concerns.append(entry)
        elif st.get("finding") in FAVOURABLE_FINDINGS and st.get("execution") == "completed":
            matches.append(entry)

    return {
        "route_count": len(route_views),
        "design_wide_clearance_permitted": False,
        "silent_averaging_permitted": False,
        "has_route_concern": len(concerns) > 0,
        "has_route_match": len(matches) > 0,
        "route_concerns": concerns,
        "route_matches": matches,
        "all_routes": route_views,
    }


def evaluate_kinetic_trace_claim(
    *,
    times_min: Sequence[float],
    values: Sequence[float],
    mode: str = "falling",
    time_origin_defined: bool = True,
    reference_plateau_defined: bool = True,
    non_response_observed: bool = False,
    peak_amplitude: Optional[float] = None,
    min_amplitude_for_valid_response: float = 0.20,
    conflicting_source_values: Sequence[Mapping[str, Any]] = (),
    t50_max_min: float = 4.5,
    t90_max_min: float = 11.0,
    mean_transit_max_min: float = 5.5,
    min_window_min: float = 15.0,
    tail_closure_tolerance: float = 0.0,
    justified_tail_upper_bound_min: Optional[float] = None,
    trace_source: str = "measured_trace",
    enforce_sampling_cadence: Optional[bool] = None,
) -> Dict[str, Any]:
    """Enforce Astra Test 8, Section 2.2 (Physics/Insulin Dynamics), ASTRA-R01-09, and ASTRA-R02-07:
    - Distinct reasons survive for no plateau, non-response (explicit or flatline zero),
      tiny amplitude, late first observation (no rebasing!), pre-origin baseline separation,
      non-monotonic rebound, conflicting sources, right-censored traces, rising vs falling
      modes, and equal-t50 / divergent-t90.
    - Mirrors live `evaluate_whole_device_washout_gate_dec134` (`R2-MODEL-02`): enforces active
      sampling cadence (`dt <= 0.5 min` for `t < 5.0 min` and `dt <= 1.0 min` for `t >= 5.0 min`)
      on measured traces (`HOLD_DEC134_SPARSE_WASHOUT_SAMPLING_CADENCE`).
    - Computes rigorous monotone-decreasing survival envelope bounds (`L = sum(y[i+1]*dt)`,
      `U = sum(y[i]*dt)`, `[t50_lo, t50_hi]`, `[t90_lo, t90_hi]`), labels the piecewise-linear
      trapezoid strictly as `trapezoidal_interpolated_transit_estimate_min` with
      `estimation_basis='PIECEWISE_LINEAR_INTERPOLATED_ESTIMATE'`, reports `observed_lower_bound_transit_min = L`,
      and withholds positive clearance whenever admissible monotone curves straddle any threshold
      (including with a closed tail `y[-1] == 0`), while preserving definite breaches (`outside_bound`)."""
    if mode not in ("falling", "rising"):
        return {
            "execution": "invalid_input",
            "finding": "no_verdict_refused",
            "reason_code": "INVALID_TRACE_MODE",
            "rebasing_applied": False,
        }

    if trace_source not in ("measured_trace", "synthetic_model_spectral_reference"):
        return {
            "execution": "invalid_input",
            "finding": "no_verdict_refused",
            "reason_code": "INVALID_TRACE_SOURCE",
            "rebasing_applied": False,
        }

    if enforce_sampling_cadence is not None and not isinstance(enforce_sampling_cadence, bool):
        return {
            "execution": "invalid_input",
            "finding": "no_verdict_refused",
            "reason_code": "INVALID_PARAMETER_ENFORCE_SAMPLING_CADENCE",
            "rebasing_applied": False,
        }

    # ASTRA-R03-05: Measured-trace DEC-134 active sampling cadence is NON-OVERRIDABLE!
    cadence_override_ignored_for_measured_trace = False
    if trace_source == "measured_trace":
        enforce_cadence = True
        if enforce_sampling_cadence is False:
            cadence_override_ignored_for_measured_trace = True
    elif enforce_sampling_cadence is None:
        enforce_cadence = False
    else:
        enforce_cadence = bool(enforce_sampling_cadence)

    for pname, pval in (
        ("min_amplitude_for_valid_response", min_amplitude_for_valid_response),
        ("t50_max_min", t50_max_min),
        ("t90_max_min", t90_max_min),
        ("mean_transit_max_min", mean_transit_max_min),
        ("min_window_min", min_window_min),
        ("tail_closure_tolerance", tail_closure_tolerance),
    ):
        if not _is_strict_number(pval) or float(pval) < 0.0:
            return {
                "execution": "invalid_input",
                "finding": "no_verdict_refused",
                "reason_code": f"INVALID_PARAMETER_{pname.upper()}",
                "rebasing_applied": False,
            }

    if justified_tail_upper_bound_min is not None:
        if not _is_strict_number(justified_tail_upper_bound_min) or float(justified_tail_upper_bound_min) < 0.0:
            return {
                "execution": "invalid_input",
                "finding": "no_verdict_refused",
                "reason_code": "INVALID_PARAMETER_JUSTIFIED_TAIL_UPPER_BOUND_MIN",
                "rebasing_applied": False,
            }
        if trace_source == "measured_trace":
            return {
                "execution": "invalid_input",
                "finding": "no_verdict_refused",
                "reason_code": "MODEL_TAIL_EXTRAPOLATION_FORBIDDEN_ON_MEASURED_TRACE",
                "trace_source": trace_source,
                "rebasing_applied": False,
            }

    if conflicting_source_values:
        if len(conflicting_source_values) < 2:
            return {
                "execution": "invalid_input",
                "finding": "no_verdict_refused",
                "reason_code": "SINGLE_SOURCE_NOT_A_CONFLICT",
                "rebasing_applied": False,
            }
        return {
            "execution": "unassessable",
            "finding": "unresolved",
            "reason_code": "CONFLICTING_SOURCE_VALUES",
            "preserved_sources": list(conflicting_source_values),
            "rebasing_applied": False,
        }

    if non_response_observed:
        return {
            "execution": "completed",
            "finding": "no_measurable_outcome",
            "reason_code": "NON_RESPONSE_OBSERVED",
            "rebasing_applied": False,
        }

    if not reference_plateau_defined:
        return {
            "execution": "undefined_reference",
            "finding": "unresolved",
            "reason_code": "UNDEFINED_REFERENCE_PLATEAU",
            "rebasing_applied": False,
        }

    if peak_amplitude is not None:
        if not _is_strict_number(peak_amplitude) or float(peak_amplitude) < 0.0:
            return {
                "execution": "invalid_input",
                "finding": "no_verdict_refused",
                "reason_code": "INVALID_PEAK_AMPLITUDE",
                "rebasing_applied": False,
            }
        if float(peak_amplitude) < float(min_amplitude_for_valid_response):
            return {
                "execution": "completed",
                "finding": "no_measurable_outcome",
                "reason_code": "TINY_AMPLITUDE_BELOW_RESPONSE_FLOOR",
                "peak_amplitude": float(peak_amplitude),
                "min_amplitude_for_valid_response": float(min_amplitude_for_valid_response),
                "rebasing_applied": False,
            }

    if len(times_min) < 2 or len(times_min) != len(values):
        return {
            "execution": "invalid_input",
            "finding": "no_verdict_refused",
            "reason_code": "INVALID_TRACE_LENGTH",
            "rebasing_applied": False,
        }

    if any(not _is_strict_number(t) for t in times_min) or any(not _is_strict_number(v) for v in values):
        return {
            "execution": "invalid_input",
            "finding": "no_verdict_refused",
            "reason_code": "NON_FINITE_OR_BOOL_OBSERVATION",
            "rebasing_applied": False,
        }

    ts_all = [float(t) for t in times_min]
    vs_all = [float(v) for v in values]

    if any(ts_all[i + 1] <= ts_all[i] for i in range(len(ts_all) - 1)):
        return {
            "execution": "invalid_input",
            "finding": "no_verdict_refused",
            "reason_code": "NON_MONOTONIC_TIME_AXIS",
            "rebasing_applied": False,
        }

    if any(v < 0.0 for v in vs_all):
        return {
            "execution": "invalid_input",
            "finding": "no_verdict_refused",
            "reason_code": "INVALID_NEGATIVE_NORMALIZED_SIGNAL",
            "rebasing_applied": False,
        }

    # CRITICAL: Late first observation or undefined time origin MUST NOT rebase to t=0!
    if (not time_origin_defined) or ts_all[0] > 0.0:
        return {
            "execution": "invalid_input",
            "finding": "no_verdict_refused",
            "reason_code": "MISSING_TIME_ORIGIN_NO_REBASING_ALLOWED",
            "first_observation_min": ts_all[0],
            "rebasing_applied": False,
        }

    # Separate pre-origin baseline samples (t < 0) so they NEVER inflate post-origin span or transit time.
    pre_origin_count = 0
    if ts_all[0] < 0.0:
        if 0.0 not in ts_all:
            return {
                "execution": "invalid_input",
                "finding": "no_verdict_refused",
                "reason_code": "MISSING_EXPLICIT_ZERO_TIME_ORIGIN",
                "first_observation_min": ts_all[0],
                "rebasing_applied": False,
            }
        zero_idx = ts_all.index(0.0)
        pre_origin_count = zero_idx
        ts = ts_all[zero_idx:]
        vs = vs_all[zero_idx:]
        if len(ts) < 2:
            return {
                "execution": "censored",
                "finding": "unresolved",
                "reason_code": "OBSERVATION_WINDOW_BELOW_MINIMUM",
                "observed_span_min": 0.0,
                "pre_origin_baseline_samples": pre_origin_count,
                "rebasing_applied": False,
            }
    else:
        ts = ts_all
        vs = vs_all

    # Automatic flatline / zero-response detection
    if max(vs) == 0.0:
        return {
            "execution": "completed",
            "finding": "no_measurable_outcome",
            "reason_code": "NON_RESPONSE_OBSERVED",
            "pre_origin_baseline_samples": pre_origin_count,
            "rebasing_applied": False,
        }

    span = ts[-1] - ts[0]
    if span < min_window_min:
        return {
            "execution": "censored",
            "finding": "unresolved",
            "reason_code": "OBSERVATION_WINDOW_BELOW_MINIMUM",
            "observed_span_min": span,
            "pre_origin_baseline_samples": pre_origin_count,
            "rebasing_applied": False,
        }

    if mode == "falling":
        if vs[0] < 0.5:
            return {
                "execution": "undefined_reference",
                "finding": "unresolved",
                "reason_code": "UNDEFINED_INITIAL_REFERENCE_LEVEL",
                "initial_value": vs[0],
                "pre_origin_baseline_samples": pre_origin_count,
                "rebasing_applied": False,
            }

        def _sustained_falling_crossing(target: float) -> Tuple[Optional[float], bool]:
            """Return (crossing_time, rebounded_above_target_later)."""
            first_cross: Optional[float] = None
            cross_idx = -1
            for i in range(len(ts) - 1):
                v0, v1 = vs[i], vs[i + 1]
                if v0 >= target >= v1 and v0 != v1:
                    frac = (v0 - target) / (v0 - v1)
                    first_cross = ts[i] + frac * (ts[i + 1] - ts[i])
                    cross_idx = i + 1
                    break
                if v0 == target and i > 0:
                    first_cross = ts[i]
                    cross_idx = i
                    break
            if first_cross is None:
                return None, False
            rebounded = any(vs[j] > target + 1e-12 for j in range(cross_idx, len(vs)))
            return first_cross, rebounded

        t50, t50_rebound = _sustained_falling_crossing(0.5)
        t90, t90_rebound = _sustained_falling_crossing(0.1)

        # Exact-rational cadence & monotone survival envelope bounds (ASTRA-R02-07; R2-MODEL-02)
        dt_frac = [Fraction(str(t)) for t in ts]
        s_frac = [Fraction(str(v)) for v in vs]
        t50_max_frac = Fraction(str(float(t50_max_min)))
        t90_max_frac = Fraction(str(float(t90_max_min)))
        mean_max_frac = Fraction(str(float(mean_transit_max_min)))

        cadence_ok = True
        for i in range(len(dt_frac) - 1):
            step_f = dt_frac[i + 1] - dt_frac[i]
            if dt_frac[i] < Fraction(5) and step_f > Fraction(1, 2):
                cadence_ok = False
                break
            if dt_frac[i] >= Fraction(5) and step_f > Fraction(1):
                cadence_ok = False
                break

        is_monotone_nonincreasing = all(s_frac[i] >= s_frac[i + 1] for i in range(len(s_frac) - 1))
        monotone_envelope_valid = bool(is_monotone_nonincreasing)
        area_lb_frac = Fraction(0)
        area_ub_obs_frac = Fraction(0)
        if monotone_envelope_valid:
            for i in range(len(dt_frac) - 1):
                width = dt_frac[i + 1] - dt_frac[i]
                area_lb_frac += width * s_frac[i + 1]
                area_ub_obs_frac += width * s_frac[i]
        area_lb = float(area_lb_frac)
        area_ub_obs = float(area_ub_obs_frac)

        # Piecewise-linear trapezoidal area is strictly an INTERPOLATED ESTIMATE, never a lower bound!
        observed_trapezoid = sum(
            0.5 * (vs[i] + vs[i + 1]) * (ts[i + 1] - ts[i]) for i in range(len(ts) - 1)
        )
        residual_end = vs[-1]

        def _monotone_crossing_interval(target: Fraction) -> Tuple[Optional[Fraction], Optional[Fraction]]:
            if not monotone_envelope_valid:
                return None, None
            if s_frac[0] <= target:
                return Fraction(0), Fraction(0)
            for i in range(len(s_frac) - 1):
                if s_frac[i] > target >= s_frac[i + 1]:
                    return dt_frac[i], dt_frac[i + 1]
                if s_frac[i] == target:
                    return dt_frac[i], dt_frac[i]
            return None, None

        t50_lo_f, t50_ub_f = _monotone_crossing_interval(Fraction(1, 2))
        t90_lo_f, t90_ub_f = _monotone_crossing_interval(Fraction(1, 10))

        # ASTRA-R03-05: A finite detection tolerance CANNOT bound infinite-horizon tail area!
        # Tail area is bounded ONLY when the end residual is strictly 0.0 OR an explicit
        # analytical tail upper bound (`justified_tail_upper_bound_min`, synthetic-only) is supplied.
        tail_exact_zero = s_frac[-1] == Fraction(0)
        tail_below_detection_tolerance = residual_end <= float(tail_closure_tolerance)

        ub_delta_frac: Optional[Fraction] = (
            Fraction(str(float(justified_tail_upper_bound_min)))
            if justified_tail_upper_bound_min is not None
            else None
        )
        tail_area_bounded = bool(tail_exact_zero or (ub_delta_frac is not None))
        total_area_ub_frac: Optional[Fraction]
        if not monotone_envelope_valid:
            total_area_ub_frac = None
        elif tail_exact_zero:
            total_area_ub_frac = area_ub_obs_frac
        elif ub_delta_frac is not None:
            total_area_ub_frac = area_ub_obs_frac + ub_delta_frac
        else:
            total_area_ub_frac = None

        t50_straddles = bool(
            monotone_envelope_valid
            and t50_lo_f is not None
            and t50_ub_f is not None
            and t50_lo_f <= t50_max_frac < t50_ub_f
        )
        t90_straddles = bool(
            monotone_envelope_valid
            and t90_lo_f is not None
            and t90_ub_f is not None
            and t90_lo_f <= t90_max_frac < t90_ub_f
        )
        mean_straddles = bool(
            monotone_envelope_valid
            and total_area_ub_frac is not None
            and area_lb_frac <= mean_max_frac < total_area_ub_frac
        )
        monotone_straddles = bool(t50_straddles or t90_straddles or mean_straddles)

        def _fmt_exact_frac(val: Optional[Fraction]) -> Optional[str]:
            return f"{val.numerator}/{val.denominator}" if val is not None else None

        monotone_bounds: Dict[str, Any] = {
            "trace_monotone_nonincreasing": is_monotone_nonincreasing,
            "monotone_envelope_valid": monotone_envelope_valid,
            "sampling_cadence_satisfied": cadence_ok,
            "cadence_override_ignored_for_measured_trace": cadence_override_ignored_for_measured_trace,
            "t50_monotone_interval_min": (
                [round(float(t50_lo_f), 6), round(float(t50_ub_f), 6)]
                if monotone_envelope_valid and t50_lo_f is not None and t50_ub_f is not None
                else None
            ),
            "t90_monotone_interval_min": (
                [round(float(t90_lo_f), 6), round(float(t90_ub_f), 6)]
                if monotone_envelope_valid and t90_lo_f is not None and t90_ub_f is not None
                else None
            ),
            "observed_integral_monotone_interval_min": (
                [round(area_lb, 6), round(area_ub_obs, 6)] if monotone_envelope_valid else None
            ),
            "total_transit_monotone_interval_min": (
                [round(area_lb, 6), round(float(total_area_ub_frac), 6)]
                if monotone_envelope_valid and total_area_ub_frac is not None
                else None
            ),
            "exact_rational_endpoints": (
                {
                    "t50_lo": _fmt_exact_frac(t50_lo_f),
                    "t50_ub": _fmt_exact_frac(t50_ub_f),
                    "t90_lo": _fmt_exact_frac(t90_lo_f),
                    "t90_ub": _fmt_exact_frac(t90_ub_f),
                    "area_lb": _fmt_exact_frac(area_lb_frac),
                    "area_ub_obs": _fmt_exact_frac(area_ub_obs_frac),
                    "tail_ub_delta": _fmt_exact_frac(ub_delta_frac),
                    "total_area_ub": _fmt_exact_frac(total_area_ub_frac),
                }
                if monotone_envelope_valid
                else None
            ),
            "monotone_interval_straddles_threshold": monotone_straddles,
        }

        # Direct sample-level sustained-level breach checks valid even without monotonicity
        last_above_t50_f = max((dt_frac[i] for i in range(len(s_frac)) if s_frac[i] > Fraction(1, 2)), default=Fraction(0))
        last_above_t90_f = max((dt_frac[i] for i in range(len(s_frac)) if s_frac[i] > Fraction(1, 10)), default=Fraction(0))

        if t50 is None or t90 is None:
            censored_breaches: List[str] = []
            if t50_rebound:
                censored_breaches.append("NON_MONOTONIC_REBOUND_ABOVE_T50")
            if monotone_envelope_valid and t50_lo_f is not None and t50_lo_f > t50_max_frac:
                censored_breaches.append(f"t50_lower_bound={float(t50_lo_f):.6f}>{t50_max_min}")
            elif (not monotone_envelope_valid) and last_above_t50_f > t50_max_frac:
                censored_breaches.append(f"observed_sustained_above_t50_at={float(last_above_t50_f):.6f}>{t50_max_min}")
            if monotone_envelope_valid and area_lb_frac > mean_max_frac:
                censored_breaches.append(f"observed_lower_bound_transit={area_lb:.6f}>{mean_transit_max_min}")
            return {
                "execution": "completed" if censored_breaches else "censored",
                "finding": "outside_bound" if censored_breaches else "unresolved",
                "reason_code": (
                    "RIGHT_CENSORED_WITH_OBSERVED_T50_BREACH"
                    if censored_breaches
                    else "RIGHT_CENSORED_AT_OBSERVATION_LIMIT"
                ),
                "mode": mode,
                "trace_source": trace_source,
                "estimation_basis": "PIECEWISE_LINEAR_INTERPOLATED_ESTIMATE",
                "cadence_override_ignored_for_measured_trace": cadence_override_ignored_for_measured_trace,
                "t50_min": None if (t50 is None or t50_rebound) else round(t50, 6),
                "t90_min": round(t90, 6) if t90 is not None else None,
                "observed_lower_bound_transit_min": round(area_lb, 6) if monotone_envelope_valid else None,
                "observed_upper_bound_transit_min": None,
                "trapezoidal_interpolated_transit_estimate_min": round(observed_trapezoid, 6),
                "monotone_bounds": monotone_bounds,
                "residual_fraction_at_end": round(residual_end, 8),
                "tail_closed": False,
                "tail_below_detection_tolerance": tail_below_detection_tolerance,
                "tail_area_bounded": False,
                "mean_transit_status": "unresolved_right_censored",
                "mean_transit_min": None,
                "breaches": censored_breaches,
                "pre_origin_baseline_samples": pre_origin_count,
                "rebasing_applied": False,
            }

        # Definite mathematical breaches across ALL admissible curves (or non-monotonic rebound):
        breaches: List[str] = []
        if t50_rebound:
            breaches.append("NON_MONOTONIC_REBOUND_ABOVE_T50")
        if t90_rebound:
            breaches.append("NON_MONOTONIC_REBOUND_ABOVE_T90")
        if monotone_envelope_valid:
            if t50_lo_f is not None and t50_lo_f > t50_max_frac:
                breaches.append(f"t50_lower_bound={float(t50_lo_f):.6f}>{t50_max_min}")
            if t90_lo_f is not None and t90_lo_f > t90_max_frac:
                breaches.append(f"t90_lower_bound={float(t90_lo_f):.6f}>{t90_max_min}")
            if area_lb_frac > mean_max_frac:
                breaches.append(f"observed_lower_bound_transit={area_lb:.6f}>{mean_transit_max_min}")
        else:
            if last_above_t50_f > t50_max_frac:
                breaches.append(f"observed_sustained_above_t50_at={float(last_above_t50_f):.6f}>{t50_max_min}")
            if last_above_t90_f > t90_max_frac:
                breaches.append(f"observed_sustained_above_t90_at={float(last_above_t90_f):.6f}>{t90_max_min}")

        # Determine complete-mean closure & monotone interval status (ASTRA-R01-09, ASTRA-R02-07 & ASTRA-R03-05)
        mean_transit_min: Optional[float]
        observed_upper_bound_transit_min: Optional[float] = (
            round(area_ub_obs, 6) if (monotone_envelope_valid and tail_exact_zero) else None
        )
        mean_transit_upper_bound_min: Optional[float] = None
        mean_transit_interval_min: Optional[List[float]] = None
        if not monotone_envelope_valid:
            mean_transit_min = None
            mean_transit_status = "unresolved_non_monotone_trace"
            tail_indeterminate = not tail_area_bounded
        elif tail_exact_zero:
            mean_transit_upper_bound_min = round(area_ub_obs, 6)
            mean_transit_interval_min = [round(area_lb, 6), round(area_ub_obs, 6)]
            if breaches or (enforce_cadence and not cadence_ok) or monotone_straddles:
                mean_transit_min = None
                mean_transit_status = (
                    "unresolved_sparse_sampling_cadence"
                    if (enforce_cadence and not cadence_ok and not breaches)
                    else (
                        "unresolved_monotone_interval_straddles_threshold"
                        if (monotone_straddles and not breaches)
                        else "complete_closed_tail_breached"
                    )
                )
            else:
                mean_transit_min = round(observed_trapezoid, 6)
                mean_transit_status = "complete_closed_tail"
            tail_indeterminate = False
        elif ub_delta_frac is not None:
            ub_delta = float(ub_delta_frac)
            upper_total = float(total_area_ub_frac) if total_area_ub_frac is not None else (area_ub_obs + ub_delta)
            mean_transit_upper_bound_min = round(upper_total, 6)
            mean_transit_interval_min = [round(area_lb, 6), round(upper_total, 6)]
            if total_area_ub_frac is not None and total_area_ub_frac <= mean_max_frac:
                if breaches or (enforce_cadence and not cadence_ok) or monotone_straddles:
                    mean_transit_min = None
                else:
                    mean_transit_min = round(observed_trapezoid, 6) if ub_delta <= 1e-4 else None
                mean_transit_status = "bounded_by_analytical_tail_upper_bound"
                tail_indeterminate = False
            else:
                mean_transit_min = None
                mean_transit_status = "unresolved_tail_bound_crosses_threshold"
                tail_indeterminate = True
        else:
            mean_transit_min = None
            mean_transit_status = (
                "unresolved_nonzero_residual_unbounded_tail"
                if tail_below_detection_tolerance
                else "unresolved_open_tail"
            )
            tail_indeterminate = True

        # Fail-closed verdict precedence:
        # 1. Definite observed breaches -> outside_bound
        # 2. Sparse measured sampling cadence (R2-MODEL-02, non-overridable on measured_trace) -> HOLD_DEC134_SPARSE_WASHOUT_SAMPLING_CADENCE
        # 3. Non-monotone trace invalidating monotone Riemann envelope -> NON_MONOTONE_MEASURED_TRACE_ENVELOPE_INVALID
        # 4. Indeterminate open/nonzero-residual tail -> HOLD_DEC134_INDETERMINATE_TAIL
        # 5. Monotone envelope straddles threshold -> HOLD_DEC134_MONOTONE_INTERVAL_STRADDLES_THRESHOLD
        # 6. All monotone bounds strictly clear -> ALL_CURVE_BOUNDS_SATISFIED
        sparse_cadence_hold = bool(enforce_cadence and not cadence_ok)
        if breaches:
            finding = "outside_bound"
            execution = "completed"
            reason_code = (
                "NON_MONOTONIC_REBOUND_EXCEEDS_TARGET"
                if (t50_rebound or t90_rebound)
                else "TAIL_OR_TRANSIT_BOUND_BREACHED"
            )
            mean_transit_min = None
        elif sparse_cadence_hold:
            finding = "unresolved"
            execution = "unassessable"
            reason_code = "HOLD_DEC134_SPARSE_WASHOUT_SAMPLING_CADENCE"
            mean_transit_min = None
            mean_transit_status = "unresolved_sparse_sampling_cadence"
        elif not monotone_envelope_valid:
            finding = "unresolved"
            execution = "unassessable"
            reason_code = "NON_MONOTONE_MEASURED_TRACE_ENVELOPE_INVALID"
            mean_transit_min = None
            mean_transit_status = "unresolved_non_monotone_trace"
        elif tail_indeterminate:
            finding = "unresolved"
            execution = "censored"
            reason_code = "HOLD_DEC134_INDETERMINATE_TAIL"
            mean_transit_min = None
        elif monotone_straddles:
            finding = "unresolved"
            execution = "unassessable"
            reason_code = "HOLD_DEC134_MONOTONE_INTERVAL_STRADDLES_THRESHOLD"
            mean_transit_min = None
            mean_transit_status = "unresolved_monotone_interval_straddles_threshold"
        else:
            finding = "inside_bound"
            execution = "completed"
            reason_code = "ALL_CURVE_BOUNDS_SATISFIED"

        return {
            "execution": execution,
            "finding": finding,
            "reason_code": reason_code,
            "mode": mode,
            "trace_source": trace_source,
            "estimation_basis": "PIECEWISE_LINEAR_INTERPOLATED_ESTIMATE",
            "cadence_override_ignored_for_measured_trace": cadence_override_ignored_for_measured_trace,
            "t50_min": None if (t50_rebound or sparse_cadence_hold or not monotone_envelope_valid) else round(t50, 6),
            "t90_min": None if (t90_rebound or sparse_cadence_hold or not monotone_envelope_valid) else round(t90, 6),
            "interpolated_t50_estimate_min": round(t50, 6),
            "interpolated_t90_estimate_min": round(t90, 6),
            "first_crossing_t50_min": round(t50, 6),
            "first_crossing_t90_min": round(t90, 6),
            "sustained_t90_reached": not t90_rebound,
            "observed_lower_bound_transit_min": round(area_lb, 6) if monotone_envelope_valid else None,
            "observed_upper_bound_transit_min": observed_upper_bound_transit_min,
            "trapezoidal_interpolated_transit_estimate_min": round(observed_trapezoid, 6),
            "monotone_bounds": monotone_bounds,
            "residual_fraction_at_end": round(residual_end, 8),
            "tail_closed": bool(tail_exact_zero or (ub_delta_frac is not None and not tail_indeterminate)),
            "tail_below_detection_tolerance": tail_below_detection_tolerance,
            "tail_area_bounded": tail_area_bounded,
            "mean_transit_status": mean_transit_status,
            "mean_transit_min": mean_transit_min,
            "mean_transit_upper_bound_min": mean_transit_upper_bound_min,
            "mean_transit_interval_min": mean_transit_interval_min,
            "pre_origin_baseline_samples": pre_origin_count,
            "breaches": breaches,
            "rebasing_applied": False,
        }

    # Rising emergence mode (strictly separated from falling shut-off)
    if vs[0] > 0.5:
        return {
            "execution": "undefined_reference",
            "finding": "unresolved",
            "reason_code": "UNDEFINED_INITIAL_BASELINE_FOR_RISING_TRACE",
            "initial_value": vs[0],
            "pre_origin_baseline_samples": pre_origin_count,
            "rebasing_applied": False,
        }

    def _sustained_rising_crossing(target: float) -> Tuple[Optional[float], bool]:
        first_cross: Optional[float] = None
        cross_idx = -1
        for i in range(len(ts) - 1):
            v0, v1 = vs[i], vs[i + 1]
            if v0 <= target <= v1 and v0 != v1:
                frac = (target - v0) / (v1 - v0)
                first_cross = ts[i] + frac * (ts[i + 1] - ts[i])
                cross_idx = i + 1
                break
        if first_cross is None:
            return None, False
        dropped = any(vs[j] < target - 1e-12 for j in range(cross_idx, len(vs)))
        return first_cross, dropped

    t50_r, t50_drop = _sustained_rising_crossing(0.5)
    t90_r, t90_drop = _sustained_rising_crossing(0.9)
    if t50_r is None or t90_r is None:
        return {
            "execution": "censored",
            "finding": "unresolved",
            "reason_code": "RIGHT_CENSORED_AT_OBSERVATION_LIMIT",
            "mode": mode,
            "trace_source": trace_source,
            "t50_rise_min": round(t50_r, 6) if t50_r is not None else None,
            "t90_rise_min": round(t90_r, 6) if t90_r is not None else None,
            "pre_origin_baseline_samples": pre_origin_count,
            "rebasing_applied": False,
        }

    breaches_r: List[str] = []
    if t50_drop:
        breaches_r.append("NON_MONOTONIC_DROP_BELOW_T50_RISE")
    if t90_drop:
        breaches_r.append("NON_MONOTONIC_DROP_BELOW_T90_RISE")
    if t50_r > t50_max_min:
        breaches_r.append(f"t50_rise={t50_r:.6f}>{t50_max_min}")
    if t90_r > t90_max_min:
        breaches_r.append(f"t90_rise={t90_r:.6f}>{t90_max_min}")

    return {
        "execution": "completed",
        "finding": "outside_bound" if breaches_r else "inside_bound",
        "reason_code": (
            "NON_MONOTONIC_RISE_LOSS"
            if (t50_drop or t90_drop)
            else ("RISE_BOUND_BREACHED" if breaches_r else "ALL_RISE_BOUNDS_SATISFIED")
        ),
        "mode": mode,
        "trace_source": trace_source,
        "t50_rise_min": None if t50_drop else round(t50_r, 6),
        "t90_rise_min": None if t90_drop else round(t90_r, 6),
        "pre_origin_baseline_samples": pre_origin_count,
        "breaches": breaches_r,
        "rebasing_applied": False,
    }


def adjudicate_retrospective_evidence_record(case_record: Mapping[str, Any]) -> Dict[str, Any]:
    """Enforce Astra Test 9, Section 2.7 (Reality Check), and ASTRA-R01-10 FAIL-CLOSED:
    - Never award eligibility for duplicate/overlapping trial reports, a rule's own
      calibration/training source, post-outcome or unknown-timing inputs, partial/unit-conflated
      reports, cross-regimen pooling, non-islet contexts, unblinded adjudication, or missing IDs.
    - Require explicit typed exposure (`used_in_rule_or_model_development is False` and not
      `exposure_unknown`), timing (`known_before_outcome is True`), blinding
      (`independent_blind_adjudication_verified is True`), cohort identity (`cohort_id`),
      overlap audit (`cohort_overlap_checked is True` and `is_duplicate_or_overlapping_cohort is False`),
      and primary endpoint verification (`endpoint_status == 'verified_primary'`).
    - Missing/None/unverified values ALWAYS abstain (`independent_win_permitted=False`).
    - Explicitly separates eligibility from any observed success."""
    if not isinstance(case_record, Mapping):
        raise ValueError("case_record must be a mapping")

    reasons: List[str] = []
    classifications: List[str] = []

    if not _is_nonempty_str(case_record.get("case_id")):
        classifications.append("INVALID_MISSING_CASE_ID")
        reasons.append("Missing required non-empty case_id (fail-closed).")

    # 1. Explicit disqualifiers FIRST (preserve specific primary disqualifier classification!)
    dup_flag = case_record.get("is_duplicate_or_overlapping_cohort")
    if dup_flag is True:
        classifications.append("LINKED_OVERLAPPING_COHORT_OR_LONGITUDINAL_REPORT")
        reasons.append(
            f"Linked to cohort {case_record.get('linked_cohort_id')!r}; cannot count as independent win."
        )

    used_in_dev = case_record.get("used_in_rule_or_model_development")
    if used_in_dev is True:
        classifications.append("IN_SAMPLE_REGRESSION_ONLY")
        reasons.append(
            "Source was previously cited/used in model or graveyard rule development; regression test only."
        )

    kbo = case_record.get("known_before_outcome")
    if kbo is False:
        classifications.append("EXCLUDED_POST_OUTCOME_INPUT")
        reasons.append(
            "Input value derived post-outcome; quarantined from out-of-sample scoring."
        )

    if case_record.get("conflates_unit_denominator_with_patient_rate") is True:
        classifications.append("REFUSED_DENOMINATOR_CONFLATION")
        reasons.append(
            "Refused conflating explanted-unit percentage with participant/patient response rate."
        )

    if case_record.get("cross_product_or_cross_regimen_pooling") is True:
        classifications.append("REFUSED_CROSS_REGIMEN_POOLING")
        reasons.append(
            "Refused pooling outcomes across incompatible products or immunosuppression regimens."
        )

    if case_record.get("non_islet_or_wrong_species_context") is True:
        classifications.append("CONTEXTUAL_NON_ISLET_OR_CROSS_SPECIES_ONLY")
        reasons.append(
            "Contextual non-islet or cross-species evidence; cannot establish whole-graft human islet efficacy."
        )

    if (
        case_record.get("adjudicator_blinded_to_model_verdict") is False
        or case_record.get("independent_blind_adjudication_verified") is False
    ):
        classifications.append("UNBLINDED_ENDPOINT_ADJUDICATION")
        reasons.append(
            "Measured endpoint was not adjudicated blind to the model verdict; independent win refused."
        )

    missing_reason = case_record.get("missingness_reason")
    if missing_reason is not None:
        if missing_reason not in VALID_MISSINGNESS_REASONS:
            raise ValueError(f"Invalid missingness_reason: {missing_reason!r}")
        classifications.append("INELIGIBLE_PARTIAL_OR_MISSING_RECORD")
        reasons.append(f"Excluded for missing/partial inputs ({missing_reason}).")

    # 2. Strict affirmative typed eligibility gates (ALL 6 disqualifiers MUST be explicitly verified False;
    # missing, None, or non-bool ALWAYS abstains fail-closed — ASTRA-R02-08!)
    unknown_disqualifier_flagged = False
    for flag_name in (
        "conflates_unit_denominator_with_patient_rate",
        "cross_product_or_cross_regimen_pooling",
        "non_islet_or_wrong_species_context",
    ):
        fv = case_record.get(flag_name)
        if fv is True:
            continue
        if fv is not False:
            if fv is not None and not isinstance(fv, bool):
                if "INVALID_TYPED_FLAG_UNSCORED" not in classifications:
                    classifications.append("INVALID_TYPED_FLAG_UNSCORED")
                reasons.append(f"{flag_name} must be strictly boolean False for eligibility, got {fv!r} (fail-closed).")
            else:
                reasons.append(
                    f"{flag_name} is missing or explicitly unknown ({fv!r}); must be explicitly verified False (fail-closed)."
                )
            unknown_disqualifier_flagged = True

    if unknown_disqualifier_flagged:
        classifications.append("UNKNOWN_OR_UNVERIFIED_DISQUALIFIER")

    if kbo is not True and kbo is not False:
        classifications.append("UNKNOWN_PRE_OUTCOME_PROVENANCE_UNSCORED")
        reasons.append(
            "known_before_outcome is missing/unverified (fail-closed; cannot award out-of-sample eligibility)."
        )

    exp_unk = case_record.get("exposure_unknown")
    if exp_unk is not False or (used_in_dev is not False and used_in_dev is not True):
        classifications.append("UNKNOWN_EXPOSURE_UNSCORED")
        if exp_unk is not True and (exp_unk is not False or (used_in_dev is not False and used_in_dev is not True)):
            if "UNKNOWN_OR_UNVERIFIED_DISQUALIFIER" not in classifications:
                classifications.append("UNKNOWN_OR_UNVERIFIED_DISQUALIFIER")
        reasons.append(
            "used_in_rule_or_model_development must be explicitly False and exposure_unknown must be explicitly verified False (not None/missing/non-bool)."
        )

    blind_verified = case_record.get("independent_blind_adjudication_verified")
    blind_flag = case_record.get("adjudicator_blinded_to_model_verdict")
    if blind_verified is not True or (blind_flag is not None and blind_flag is not True):
        if "UNBLINDED_ENDPOINT_ADJUDICATION" not in classifications:
            classifications.append("UNVERIFIED_BLIND_ADJUDICATION_UNSCORED")
            reasons.append(
                "independent_blind_adjudication_verified must be explicitly True (fail-closed)."
            )

    cohort_id = case_record.get("cohort_id")
    linked_cohort_id = case_record.get("linked_cohort_id")
    if not _is_nonempty_str(cohort_id):
        classifications.append("MISSING_COHORT_IDENTITY_UNSCORED")
        reasons.append("cohort_id must be a non-empty string for independent cohort eligibility (fail-closed).")
    elif _is_nonempty_str(linked_cohort_id) and str(linked_cohort_id).strip() != str(cohort_id).strip():
        classifications.append("CONFLICTING_COHORT_LINKAGE_UNSCORED")
        reasons.append(
            f"cohort_id={cohort_id!r} conflicts with linked_cohort_id={linked_cohort_id!r}."
        )

    overlap_checked = case_record.get("cohort_overlap_checked")
    if overlap_checked is not True or dup_flag is not False:
        if "LINKED_OVERLAPPING_COHORT_OR_LONGITUDINAL_REPORT" not in classifications:
            classifications.append("UNVERIFIED_COHORT_OVERLAP_UNSCORED")
            if dup_flag is not False and dup_flag is not True:
                if "UNKNOWN_OR_UNVERIFIED_DISQUALIFIER" not in classifications:
                    classifications.append("UNKNOWN_OR_UNVERIFIED_DISQUALIFIER")
            reasons.append(
                "Requires cohort_overlap_checked=True and is_duplicate_or_overlapping_cohort=False (fail-closed)."
            )

    endpoint_status = case_record.get("endpoint_status")
    if endpoint_status != "verified_primary":
        classifications.append("UNVERIFIED_OR_NON_PRIMARY_ENDPOINT_UNSCORED")
        reasons.append(
            f"endpoint_status must be 'verified_primary' for out-of-sample eligibility, got {endpoint_status!r} (fail-closed)."
        )

    if not classifications:
        primary = "ELIGIBLE_OUT_OF_SAMPLE"
        independent_win_permitted = True
    else:
        primary = classifications[0]
        independent_win_permitted = False

    return {
        "case_id": case_record.get("case_id"),
        "cohort_id": cohort_id if _is_nonempty_str(cohort_id) else None,
        "linked_cohort_id": case_record.get("linked_cohort_id"),
        "classification": primary,
        "all_classifications": classifications,
        "eligible_for_out_of_sample_scoring": independent_win_permitted,
        "eligibility_does_not_establish_observed_success": True,
        "independent_win_permitted": independent_win_permitted,
        "reasons": reasons,
    }


# ---------------------------------------------------------------------------
# THE 4 $0-GPU P0 LOGIC CHECKS (Astra Review Section 3)
# ---------------------------------------------------------------------------


_VALID_COMPONENT_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.:/-]*$")


def check_p0_whole_product_consistency(
    combined_claim_id: str,
    constituent_records: Sequence[Mapping[str, Any]],
    *,
    mutually_exclusive_component_pairs: Sequence[Tuple[str, str]] = (
        ("OSH1_VTCN1", "OSH1_IL1RN"),
        ("OSH2_FSP1", "OSH2_DivGuard_ONullOnly"),
        ("ISLET1_OPEN_DOPEN_V1", "D-Open-v2"),
        ("IMMUNOSUPPRESSED_COHORT", "DRUG_FREE_COHORT"),
    ),
) -> Dict[str, Any]:
    """P0-1: Whole-product consistency check (fail-closed, ASTRA-R01-11).

    - Rejects scalar strings, non-list/tuple collections, empty lists, or malformed component IDs
      in `declared_components` BEFORE compatibility checks.
    - Rejects impossible composites built from mutually exclusive variants, mismatched product
      revisions, mismatched routes, mismatched assemblies, or mismatched evidence populations —
      EVEN WHEN every individual component file hashes cleanly.
    - Fails closed (`unresolved`) when required identity dimensions, `declared_components`, or
      component hashes are missing/unverified."""
    if not constituent_records:
        return {
            "check_id": "P0-1_WHOLE_PRODUCT_CONSISTENCY",
            "combined_claim_id": combined_claim_id,
            "finding": "unresolved",
            "coherent": False,
            "all_component_hashes_valid": False,
            "conflicts": ["NO_CONSTITUENT_RECORDS_PROVIDED"],
            "authority": "non_authorizing_record",
        }

    dimensions = (
        "product_id",
        "product_revision",
        "route_id",
        "assembly_id",
        "evidence_population_id",
    )
    observed: Dict[str, Set[str]] = {d: set() for d in dimensions}
    missing_dims: List[str] = []
    missing_declared_components: List[str] = []
    components_present: Set[str] = set()
    all_hashes_valid = True

    # Validate constituent record structure & declared_components BEFORE compatibility checks!
    for idx, rec in enumerate(constituent_records):
        if not isinstance(rec, Mapping):
            return {
                "check_id": "P0-1_WHOLE_PRODUCT_CONSISTENCY",
                "combined_claim_id": combined_claim_id,
                "finding": "no_verdict_refused",
                "coherent": False,
                "all_component_hashes_valid": False,
                "conflicts": [f"INVALID_CONSTITUENT_RECORD_AT_INDEX_{idx}"],
                "authority": "non_authorizing_record",
            }
        if "declared_components" in rec:
            raw_comps = rec["declared_components"]
            if isinstance(raw_comps, (str, bytes)) or not isinstance(raw_comps, (list, tuple)):
                return {
                    "check_id": "P0-1_WHOLE_PRODUCT_CONSISTENCY",
                    "combined_claim_id": combined_claim_id,
                    "finding": "no_verdict_refused",
                    "coherent": False,
                    "all_component_hashes_valid": False,
                    "conflicts": [
                        f"INVALID_DECLARED_COMPONENTS_TYPE_AT_INDEX_{idx}: expected non-empty list of component IDs, got {type(raw_comps).__name__}"
                    ],
                    "authority": "non_authorizing_record",
                }
            if len(raw_comps) == 0:
                return {
                    "check_id": "P0-1_WHOLE_PRODUCT_CONSISTENCY",
                    "combined_claim_id": combined_claim_id,
                    "finding": "no_verdict_refused",
                    "coherent": False,
                    "all_component_hashes_valid": False,
                    "conflicts": [f"EMPTY_DECLARED_COMPONENTS_AT_INDEX_{idx}"],
                    "authority": "non_authorizing_record",
                }
            for c_idx, comp in enumerate(raw_comps):
                if not _is_nonempty_str(comp) or not _VALID_COMPONENT_ID_RE.fullmatch(str(comp).strip()):
                    return {
                        "check_id": "P0-1_WHOLE_PRODUCT_CONSISTENCY",
                        "combined_claim_id": combined_claim_id,
                        "finding": "no_verdict_refused",
                        "coherent": False,
                        "all_component_hashes_valid": False,
                        "conflicts": [
                            f"MALFORMED_COMPONENT_ID_AT_INDEX_{idx}[{c_idx}]: {comp!r}"
                        ],
                        "authority": "non_authorizing_record",
                    }
                components_present.add(str(comp).strip())
        else:
            missing_declared_components.append(f"record[{idx}].declared_components")

        if rec.get("component_hash_valid") is not True:
            all_hashes_valid = False
        for d in dimensions:
            val = rec.get(d)
            if _is_nonempty_str(val):
                observed[d].add(str(val).strip())
            else:
                missing_dims.append(f"record[{idx}].{d}")
        for key in ("product_id", "product_revision", "evidence_population_id"):
            val = rec.get(key)
            if _is_nonempty_str(val):
                components_present.add(str(val).strip())

    conflicts: List[str] = []
    for d, vals in observed.items():
        if len(vals) > 1:
            conflicts.append(f"INCOHERENT_{d.upper()}:{sorted(vals)}")

    for a, b in mutually_exclusive_component_pairs:
        if a in components_present and b in components_present:
            conflicts.append(f"MUTUALLY_EXCLUSIVE_COMPOSITE:{a}_AND_{b}")

    if conflicts:
        return {
            "check_id": "P0-1_WHOLE_PRODUCT_CONSISTENCY",
            "combined_claim_id": combined_claim_id,
            "finding": "contradicts_spec",
            "coherent": False,
            "all_component_hashes_valid": all_hashes_valid,
            "conflicts": sorted(conflicts),
            "missing_identity_dimensions": sorted(missing_dims),
            "authority": "non_authorizing_record",
            "note": (
                "Rejected impossible composite across incompatible revisions/variants/populations "
                "even though constituent component hashes were valid."
            ),
        }

    unresolved_reasons: List[str] = []
    if missing_dims:
        unresolved_reasons.append(f"MISSING_REQUIRED_IDENTITY_DIMENSIONS:{sorted(missing_dims)}")
    if missing_declared_components:
        unresolved_reasons.append(f"MISSING_DECLARED_COMPONENTS:{sorted(missing_declared_components)}")
    if not all_hashes_valid:
        unresolved_reasons.append("UNVERIFIED_OR_INVALID_COMPONENT_HASH")

    if unresolved_reasons:
        return {
            "check_id": "P0-1_WHOLE_PRODUCT_CONSISTENCY",
            "combined_claim_id": combined_claim_id,
            "finding": "unresolved",
            "coherent": False,
            "all_component_hashes_valid": all_hashes_valid,
            "conflicts": unresolved_reasons,
            "missing_identity_dimensions": sorted(missing_dims),
            "authority": "non_authorizing_record",
        }

    return {
        "check_id": "P0-1_WHOLE_PRODUCT_CONSISTENCY",
        "combined_claim_id": combined_claim_id,
        "finding": "matches_spec",
        "coherent": True,
        "all_component_hashes_valid": True,
        "conflicts": [],
        "missing_identity_dimensions": [],
        "coherent_identity": {d: sorted(vals)[0] for d, vals in observed.items()},
        "authority": "non_authorizing_record",
        "note": "Narrow specification coherence match only; does NOT establish biological viability.",
    }


def check_p0_cross_obligation_feasibility(
    obligations: Sequence[Mapping[str, Any]],
) -> Dict[str, Any]:
    """P0-2: Feasibility across mandatory conditions (ASTRA-R01-12).

    Distinguishes missing/malformed `supported_options` from an explicitly documented empty
    feasible set (`supported_options == []` AND `explicit_empty_feasible_set_documented=True`):
      - Missing or `None` `supported_options`, OR `supported_options == []` without
        `explicit_empty_feasible_set_documented=True`, is ALWAYS treated as incomplete (`unresolved`),
        NEVER invented as an impossible empty authoritative set!
      - Bare strings/bytes or non-collection `supported_options` or blank/non-string items raise `ValueError`.
      - Among genuinely complete authoritative obligations, an empty intersection (or explicitly
        documented empty feasible set) returns `contradicts_spec`.
      - Otherwise, if ANY obligation is incomplete -> `unresolved` (`INCOMPLETE_OBLIGATION_SET`).
      - Otherwise -> `matches_spec` with exact sorted `feasible_options`."""
    if not obligations:
        return {
            "check_id": "P0-2_CROSS_OBLIGATION_FEASIBILITY",
            "finding": "unresolved",
            "reason_code": "NO_OBLIGATIONS_PROVIDED",
            "feasible_options": [],
            "incomplete_obligations": [],
            "disjoint_pairs": [],
            "n_way_disjoint_without_pairwise_conflict": False,
        }

    incomplete: List[str] = []
    missing_or_undocumented_empty: List[str] = []
    explicit_empty_ids: List[str] = []
    complete_sets: List[Tuple[str, Set[str]]] = []

    for idx, ob in enumerate(obligations):
        if not isinstance(ob, Mapping):
            raise ValueError(f"Obligation at index {idx} must be a mapping")
        oid = str(ob.get("obligation_id") or f"obligation[{idx}]")
        has_opts_key = "supported_options" in ob
        raw_opts = ob.get("supported_options")

        if (not has_opts_key) or raw_opts is None:
            incomplete.append(oid)
            missing_or_undocumented_empty.append(oid)
            continue

        if isinstance(raw_opts, (str, bytes)) or not isinstance(raw_opts, (list, tuple, set, frozenset)):
            raise ValueError(
                f"Obligation {oid!r} supported_options must be a list/set of strings, got {type(raw_opts).__name__}"
            )

        opts: Set[str] = set()
        for x in raw_opts:
            if not _is_nonempty_str(x):
                raise ValueError(f"Obligation {oid!r} contains empty/non-string option {x!r}")
            opts.add(x.strip())

        if ob.get("authoritative_complete") is True:
            if len(opts) == 0:
                if isinstance(raw_opts, list) and ob.get("explicit_empty_feasible_set_documented") is True:
                    explicit_empty_ids.append(oid)
                    complete_sets.append((oid, opts))
                else:
                    incomplete.append(oid)
                    missing_or_undocumented_empty.append(oid)
            else:
                complete_sets.append((oid, opts))
        else:
            incomplete.append(oid)

    # Check complete authoritative sets FIRST: an empty intersection among genuinely complete sets is
    # mathematically impossible regardless of what an incomplete obligation might later allow!
    complete_intersection: Optional[Set[str]] = None
    if complete_sets:
        complete_intersection = set(complete_sets[0][1])
        for _, opts in complete_sets[1:]:
            complete_intersection &= opts

        if not complete_intersection:
            disjoint_pairs: List[Tuple[str, str]] = []
            for i in range(len(complete_sets)):
                for j in range(i + 1, len(complete_sets)):
                    if not (complete_sets[i][1] & complete_sets[j][1]):
                        disjoint_pairs.append((complete_sets[i][0], complete_sets[j][0]))
            reason_code = (
                "EXPLICIT_EMPTY_FEASIBLE_SET"
                if (explicit_empty_ids and len(complete_sets) == 1)
                else "DISJOINT_MANDATORY_OBLIGATIONS"
            )
            return {
                "check_id": "P0-2_CROSS_OBLIGATION_FEASIBILITY",
                "finding": "contradicts_spec",
                "reason_code": reason_code,
                "feasible_options": [],
                "incomplete_obligations": sorted(incomplete),
                "disjoint_pairs": disjoint_pairs,
                "explicit_empty_obligations": sorted(explicit_empty_ids),
                "n_way_disjoint_without_pairwise_conflict": (
                    len(disjoint_pairs) == 0 and len(complete_sets) >= 3 and not explicit_empty_ids
                ),
            }

    if incomplete:
        return {
            "check_id": "P0-2_CROSS_OBLIGATION_FEASIBILITY",
            "finding": "unresolved",
            "reason_code": "INCOMPLETE_OBLIGATION_SET",
            "feasible_options": [],
            "incomplete_obligations": sorted(incomplete),
            "missing_or_undocumented_empty_obligations": sorted(missing_or_undocumented_empty),
            "disjoint_pairs": [],
            "n_way_disjoint_without_pairwise_conflict": False,
        }

    return {
        "check_id": "P0-2_CROSS_OBLIGATION_FEASIBILITY",
        "finding": "matches_spec",
        "reason_code": "NON_EMPTY_FEASIBLE_INTERSECTION",
        "feasible_options": sorted(complete_intersection or set()),
        "incomplete_obligations": [],
        "disjoint_pairs": [],
        "n_way_disjoint_without_pairwise_conflict": False,
    }


def check_p0_genome_integrity_scope_honesty(claim: Mapping[str, Any]) -> Dict[str, Any]:
    """P0-3: Genome integrity and scope honesty (GY-006 / FDA §IV.C, ASTRA-R01-13).

    - Enforces explicit allowlists for narrow reference-only scopes AND broad genome-integrity
      scopes (rejecting unsupported scope synonyms).
    - Distinguishes absent vs explicit `0` vs `"inapplicable"` on `loci_edited_total` and
      `loci_assessed`, rejecting malformed collections.
    - Before accepting any broad diploid/whole-product scope, requires an explicit applicable
      positive denominator (`loci_edited_total`), complete deduplicated `loci_assessed`, all 3
      direct empirical assays on the same product revision, AND matching `scoped_evidence_identities`."""
    if not isinstance(claim, Mapping):
        raise ValueError("claim must be a mapping")

    claimed_scope = str(claim.get("claimed_scope") or "").strip()
    raw_basis = claim.get("evidence_basis")
    malformed_collections: List[str] = []
    if raw_basis is None:
        evidence_basis: Set[str] = set()
    elif isinstance(raw_basis, (str, bytes)) or not isinstance(raw_basis, (list, tuple, set, frozenset)):
        raise ValueError("evidence_basis must be a list/set of strings, not bare str/bytes or non-collection")
    else:
        evidence_basis = set()
        for item in raw_basis:
            if not _is_nonempty_str(item):
                malformed_collections.append("MALFORMED_EVIDENCE_BASIS_ENTRY")
            else:
                evidence_basis.add(str(item).strip())

    same_product = claim.get("same_product_revision_observed") is True
    complete_mapping = claim.get("complete_locus_mapping") is True

    # Distinguish absent vs unresolved vs inapplicable vs collection for loci_assessed
    has_loci_assessed = "loci_assessed" in claim and claim.get("loci_assessed") is not None
    raw_loci = claim.get("loci_assessed")
    distinct_loci_assessed: Set[str] = set()
    if not has_loci_assessed:
        loci_assessed_status = "absent"
    elif isinstance(raw_loci, Mapping):
        st_l = raw_loci.get("state")
        if set(raw_loci.keys()) - {"state", "value"} or st_l not in ("absent", "unresolved", "inapplicable") or raw_loci.get("value") is not None:
            raise ValueError(f"Invalid typed-optional mapping for loci_assessed: {raw_loci!r}")
        loci_assessed_status = str(st_l)
    elif raw_loci == "inapplicable":
        loci_assessed_status = "inapplicable"
    elif isinstance(raw_loci, (str, bytes)) or not isinstance(raw_loci, (list, tuple, set, frozenset)):
        raise ValueError("loci_assessed must be a list/set of strings or 'inapplicable', not bare str/bytes")
    else:
        loci_assessed_status = "present"
        for item in raw_loci:
            if not _is_nonempty_str(item):
                malformed_collections.append("MALFORMED_LOCI_ASSESSED_ENTRY")
            else:
                distinct_loci_assessed.add(str(item).strip())

    # Distinguish absent vs unresolved vs inapplicable vs explicit zero vs positive integer for loci_edited_total
    has_loci_total = "loci_edited_total" in claim and claim.get("loci_edited_total") is not None
    raw_total = claim.get("loci_edited_total")
    loci_edited_total: Optional[int] = None
    if not has_loci_total:
        loci_edited_total_status = "absent"
    elif isinstance(raw_total, Mapping):
        st_t = raw_total.get("state")
        if set(raw_total.keys()) - {"state", "value"} or st_t not in ("absent", "unresolved", "inapplicable") or raw_total.get("value") is not None:
            raise ValueError(f"Invalid typed-optional mapping for loci_edited_total: {raw_total!r}")
        loci_edited_total_status = str(st_t)
    elif raw_total == "inapplicable":
        loci_edited_total_status = "inapplicable"
    elif _is_strict_int(raw_total) and raw_total == 0:
        loci_edited_total_status = "zero"
        loci_edited_total = 0
    elif _is_strict_int(raw_total) and raw_total > 0:
        loci_edited_total_status = "positive"
        loci_edited_total = raw_total
    else:
        raise ValueError(
            f"loci_edited_total must be a non-negative strict int, 'inapplicable', or absent/None, got {raw_total!r}"
        )

    required_direct_empirical = {
        "observed_phased_diploid_wgs",
        "observed_karyotype_or_ogm_structural_qc",
        "observed_copy_number_and_junction_qc",
    }

    # If the target product revision itself was NOT directly observed, ALL empirical product risks remain unresolved!
    unresolved_risks: List[str] = []
    if not same_product or "observed_karyotype_or_ogm_structural_qc" not in evidence_basis:
        unresolved_risks.extend(["rearrangements", "translocation_gy006"])
    if not same_product or "observed_copy_number_and_junction_qc" not in evidence_basis:
        unresolved_risks.append("copy_state")
    if not same_product or "observed_phased_diploid_wgs" not in evidence_basis:
        unresolved_risks.append("observed_diploid_product_integrity")

    rejection_reasons: List[str] = list(malformed_collections)
    if not claimed_scope:
        rejection_reasons.append("MISSING_CLAIMED_SCOPE")
    elif claimed_scope not in NARROW_REFERENCE_ONLY_SCOPES and claimed_scope not in ALLOWED_BROAD_GENOME_INTEGRITY_SCOPES:
        rejection_reasons.append(f"UNSUPPORTED_CLAIMED_SCOPE:{claimed_scope}")
    if not evidence_basis:
        rejection_reasons.append("MISSING_EVIDENCE_BASIS")

    # Anything outside the explicit narrow reference-only allowlist MUST satisfy full diploid empirical QC,
    # explicit applicable denominator, deduplicated locus mapping, AND matching scoped evidence identities!
    if claimed_scope and claimed_scope not in NARROW_REFERENCE_ONLY_SCOPES:
        if not same_product:
            rejection_reasons.append("DIFFERENT_OR_UNOBSERVED_PRODUCT_REVISION")
        if loci_edited_total_status in ("absent", "unresolved"):
            rejection_reasons.append("MISSING_LOCI_EDITED_TOTAL_DENOMINATOR")
        elif loci_edited_total_status == "inapplicable":
            rejection_reasons.append("INAPPLICABLE_LOCI_EDITED_TOTAL_FOR_BROAD_SCOPE")
        elif loci_edited_total_status == "zero" and claim.get("unedited_product_explicitly_declared") is not True:
            rejection_reasons.append("ZERO_LOCI_EDITED_TOTAL_WITHOUT_UNEDITED_DECLARATION")

        if loci_assessed_status in ("absent", "unresolved"):
            rejection_reasons.append("MISSING_LOCI_ASSESSED")
        elif loci_assessed_status == "inapplicable":
            rejection_reasons.append("INAPPLICABLE_LOCI_ASSESSED_FOR_BROAD_SCOPE")

        if not complete_mapping or (
            loci_edited_total is not None
            and loci_edited_total > 0
            and len(distinct_loci_assessed) < loci_edited_total
        ):
            rejection_reasons.append("SINGLE_LOCUS_OR_PARTIAL_MAPPING_ONLY")

        raw_edited_ids = claim.get("loci_edited_ids")
        if raw_edited_ids is not None:
            if isinstance(raw_edited_ids, (str, bytes)) or not isinstance(raw_edited_ids, (list, tuple, set, frozenset)):
                raise ValueError("loci_edited_ids must be a list/set of strings")
            edited_id_set = {str(x).strip() for x in raw_edited_ids if _is_nonempty_str(x)}
            if len(edited_id_set) != len(list(raw_edited_ids)):
                rejection_reasons.append("MALFORMED_OR_DUPLICATE_LOCI_EDITED_IDS")
            if loci_edited_total is not None and len(edited_id_set) != loci_edited_total:
                rejection_reasons.append("LOCI_EDITED_IDS_COUNT_MISMATCH")
            if not edited_id_set.issubset(distinct_loci_assessed):
                rejection_reasons.append("UNASSESSED_EDITED_LOCI_REMAINING")

        missing_empirical = sorted(required_direct_empirical - evidence_basis)
        if missing_empirical:
            rejection_reasons.append(f"REFERENCE_ONLY_OR_MISSING_EMPIRICAL_QC:{missing_empirical}")
        if evidence_basis and evidence_basis <= {
            "reference_genome_search",
            "annotation_overlap_encode_gtex",
            "repeat_length_screen",
        }:
            rejection_reasons.append("DETERMINISTIC_REFERENCE_SEARCH_CANNOT_CERTIFY_DIPLOID_INTEGRITY")

        # Require matching scoped evidence identities tying all 3 direct empirical assays to the same
        # target product revision and covering all assessed edited loci!
        scoped_ids = claim.get("scoped_evidence_identities")
        if not isinstance(scoped_ids, Mapping):
            rejection_reasons.append("MISSING_SCOPED_EVIDENCE_IDENTITIES")
        else:
            if "target_product_id" in claim and not _is_nonempty_str(claim.get("target_product_id")):
                rejection_reasons.append("INVALID_TARGET_PRODUCT_ID")
            if "target_product_revision" in claim and not _is_nonempty_str(claim.get("target_product_revision")):
                rejection_reasons.append("INVALID_TARGET_PRODUCT_REVISION")
            target_prod = claim.get("target_product_id")
            target_rev = claim.get("target_product_revision")
            seen_prods: Set[str] = set()
            seen_revs: Set[str] = set()
            for req_assay in sorted(required_direct_empirical):
                assay_meta = scoped_ids.get(req_assay)
                if not isinstance(assay_meta, Mapping):
                    rejection_reasons.append(f"MISSING_SCOPED_IDENTITY_FOR:{req_assay}")
                    continue
                if not _is_nonempty_str(assay_meta.get("evidence_id")):
                    rejection_reasons.append(f"MISSING_EVIDENCE_ID_FOR:{req_assay}")
                ap = assay_meta.get("product_id")
                ar = assay_meta.get("product_revision")
                if not _is_nonempty_str(ap) or not _is_nonempty_str(ar):
                    rejection_reasons.append(f"MISSING_PRODUCT_SCOPE_FOR:{req_assay}")
                else:
                    seen_prods.add(str(ap).strip())
                    seen_revs.add(str(ar).strip())
                    if _is_nonempty_str(target_prod) and str(ap).strip() != str(target_prod).strip():
                        rejection_reasons.append(f"SCOPED_PRODUCT_ID_MISMATCH:{req_assay}")
                    if _is_nonempty_str(target_rev) and str(ar).strip() != str(target_rev).strip():
                        rejection_reasons.append(f"SCOPED_PRODUCT_REVISION_MISMATCH:{req_assay}")
                cov = assay_meta.get("loci_covered")
                if isinstance(cov, (str, bytes)) or not isinstance(cov, (list, tuple, set, frozenset)):
                    rejection_reasons.append(f"MISSING_OR_MALFORMED_LOCI_COVERED:{req_assay}")
                else:
                    cov_items = list(cov)
                    if any(not _is_nonempty_str(x) for x in cov_items):
                        rejection_reasons.append(f"MALFORMED_LOCI_COVERED_ENTRY:{req_assay}")
                    cov_set = {str(x).strip() for x in cov_items if _is_nonempty_str(x)}
                    if distinct_loci_assessed and not distinct_loci_assessed.issubset(cov_set):
                        rejection_reasons.append(f"SCOPED_EVIDENCE_MISSING_ASSESSED_LOCI:{req_assay}")
            if len(seen_prods) > 1 or len(seen_revs) > 1:
                rejection_reasons.append("CROSS_ASSAY_PRODUCT_REVISION_MISMATCH")

    if rejection_reasons:
        return {
            "check_id": "P0-3_GENOME_INTEGRITY_SCOPE_HONESTY",
            "finding": "no_verdict_refused",
            "claim_rejected": True,
            "loci_edited_total_status": loci_edited_total_status,
            "loci_assessed_status": loci_assessed_status,
            "rejection_reasons": sorted(set(rejection_reasons)),
            "explicitly_unresolved_risks": sorted(set(unresolved_risks)),
        }

    return {
        "check_id": "P0-3_GENOME_INTEGRITY_SCOPE_HONESTY",
        "finding": "matches_spec",
        "claim_rejected": False,
        "loci_edited_total_status": loci_edited_total_status,
        "loci_assessed_status": loci_assessed_status,
        "rejection_reasons": [],
        "explicitly_unresolved_risks": sorted(set(unresolved_risks)),
    }


def check_p0_safeguard_independence_graph(
    safeguards: Sequence[Mapping[str, Any]],
    *,
    dependency_edges: Sequence[Tuple[str, str]] = (),
    claim_multiplies_marginal_rates: bool = False,
    joint_empirical_evidence_verified: bool = False,
) -> Dict[str, Any]:
    """P0-4: Independence and common-failure dependency graph check (GATE-38 / GY-042 / GY-044, ASTRA-R01-14).

    - Separates the graph diagnostic (`no_declared_common_node`) from permission to take
      multiplicative independence credit (`independence_credit_permitted`).
    - Absence of a declared shared dependency node NEVER grants `independence_credit_permitted=True`
      by itself! Credit stays `False` (`finding="unresolved"`) unless `no_declared_common_node` is
      True AND `joint_empirical_evidence_verified=True` AND all safeguards declare a compatible,
      non-empty `evidence_population_id`!"""
    if len(safeguards) < 2:
        return {
            "check_id": "P0-4_SAFEGUARD_INDEPENDENCE_GRAPH",
            "finding": "unresolved",
            "no_declared_common_node": False,
            "independence_credit_permitted": False,
            "joint_empirical_evidence_verified": bool(joint_empirical_evidence_verified is True),
            "reasons": ["NEED_AT_LEAST_TWO_SAFEGUARDS_TO_EVALUATE_INDEPENDENCE"],
            "shared_failure_nodes": [],
            "observed_populations": [],
            "dependency_graph_cycles_detected": [],
        }

    adj: Dict[str, Set[str]] = {}
    all_edge_nodes: Set[str] = set()
    for edge in dependency_edges:
        if not isinstance(edge, (list, tuple)) or len(edge) != 2:
            raise ValueError(f"Each dependency_edge must be a 2-tuple (child, upstream), got {edge!r}")
        src, dst = edge[0], edge[1]
        if not _is_nonempty_str(src) or not _is_nonempty_str(dst):
            raise ValueError(f"dependency_edges cannot contain empty node IDs: {edge!r}")
        s_clean, d_clean = src.strip(), dst.strip()
        adj.setdefault(s_clean, set()).add(d_clean)
        all_edge_nodes.add(s_clean)
        all_edge_nodes.add(d_clean)

    # Detect directed cycles deterministically via 3-color DFS
    color: Dict[str, int] = {}  # 0=unvisited, 1=visiting, 2=done
    cycles: List[List[str]] = []

    def _dfs_cycle(node: str, trail: List[str]) -> None:
        color[node] = 1
        trail.append(node)
        for nxt in sorted(adj.get(node, ())):
            st = color.get(nxt, 0)
            if st == 1:
                idx = trail.index(nxt)
                cycles.append(trail[idx:] + [nxt])
            elif st == 0:
                _dfs_cycle(nxt, trail)
        trail.pop()
        color[node] = 2

    for n in sorted(all_edge_nodes):
        if color.get(n, 0) == 0:
            _dfs_cycle(n, [])

    def _reachable_dependencies(initial_nodes: Iterable[str]) -> Set[str]:
        visited: Set[str] = set()
        stack = [str(n) for n in initial_nodes]
        while stack:
            cur = stack.pop()
            if cur in visited:
                continue
            visited.add(cur)
            for nxt in adj.get(cur, ()):
                if nxt not in visited:
                    stack.append(nxt)
        return visited

    reasons: List[str] = []
    graph_invalid = False
    if cycles:
        reasons.append("CYCLIC_DEPENDENCY_GRAPH_DETECTED")
        graph_invalid = True

    seen_sg_ids: Set[str] = set()
    sg_essential_nodes: Dict[str, Set[str]] = {}
    populations: Set[str] = set()
    missing_pop_sgs: List[str] = []

    for idx, sg in enumerate(safeguards):
        if not isinstance(sg, Mapping):
            raise ValueError(f"Safeguard at index {idx} must be a mapping")
        raw_sg_id = sg.get("safeguard_id")
        if not _is_nonempty_str(raw_sg_id):
            reasons.append(f"INVALID_SAFEGUARD_ID_AT_INDEX_{idx}")
            graph_invalid = True
            continue
        sg_id = raw_sg_id.strip()
        if sg_id in seen_sg_ids:
            reasons.append(f"DUPLICATE_SAFEGUARD_ID:{sg_id}")
            graph_invalid = True
            continue
        seen_sg_ids.add(sg_id)

        pop = sg.get("evidence_population_id")
        if _is_nonempty_str(pop):
            populations.add(str(pop).strip())
        else:
            missing_pop_sgs.append(sg_id)

        # Support optional disjunctive `support_paths` (list of conjunctive paths); fallback to `critical_dependencies`
        raw_paths = sg.get("support_paths")
        if raw_paths is not None:
            if not isinstance(raw_paths, (list, tuple)) or len(raw_paths) == 0:
                reasons.append(f"MISSING_DEPENDENCY_DECLARATION:{sg_id}")
                graph_invalid = True
                continue
            path_reach_sets: List[Set[str]] = []
            valid_paths = True
            for p_idx, p in enumerate(raw_paths):
                if isinstance(p, (str, bytes)) or not isinstance(p, (list, tuple)) or len(p) == 0:
                    reasons.append(f"EMPTY_OR_INVALID_SUPPORT_PATH:{sg_id}[{p_idx}]")
                    valid_paths = False
                    graph_invalid = True
                    break
                if any(not _is_nonempty_str(d) for d in p):
                    reasons.append(f"EMPTY_DEPENDENCY_NODE_ID:{sg_id}")
                    valid_paths = False
                    graph_invalid = True
                    break
                path_reach_sets.append(_reachable_dependencies(d.strip() for d in p))
            if not valid_paths:
                continue
            essential = set(path_reach_sets[0])
            for rs in path_reach_sets[1:]:
                essential &= rs
            sg_essential_nodes[sg_id] = essential
        else:
            raw_deps = sg.get("critical_dependencies")
            if raw_deps is None or isinstance(raw_deps, (str, bytes)) or not isinstance(raw_deps, (list, tuple, set, frozenset)):
                reasons.append(f"MISSING_DEPENDENCY_DECLARATION:{sg_id}")
                graph_invalid = True
                continue
            deps_list = list(raw_deps)
            if not deps_list:
                reasons.append(f"MISSING_DEPENDENCY_DECLARATION:{sg_id}")
                graph_invalid = True
                continue
            if any(not _is_nonempty_str(d) for d in deps_list):
                reasons.append(f"EMPTY_DEPENDENCY_NODE_ID:{sg_id}")
                graph_invalid = True
                continue
            sg_essential_nodes[sg_id] = _reachable_dependencies(d.strip() for d in deps_list)

    node_to_safeguards: Dict[str, Set[str]] = {}
    for sg_id, essential in sg_essential_nodes.items():
        for dep in essential:
            node_to_safeguards.setdefault(dep, set()).add(sg_id)

    # Single-node ablation test: remove each dependency node in turn
    shared_failure_nodes: List[Dict[str, Any]] = []
    for dep_node in sorted(node_to_safeguards.keys()):
        affected = sorted(node_to_safeguards[dep_node])
        if len(affected) >= 2:
            shared_failure_nodes.append(
                {
                    "removed_node": dep_node,
                    "simultaneously_affected_safeguards": affected,
                }
            )

    no_declared_common_node = (not graph_invalid) and (len(shared_failure_nodes) == 0)

    if shared_failure_nodes:
        reasons.append("INDEPENDENCE_CREDIT_WITHDRAWN_COMMON_FAILURE_NODE")

    pop_mismatch = False
    if missing_pop_sgs:
        reasons.append(
            f"MISSING_EVIDENCE_POPULATION_FOR_INDEPENDENCE_CREDIT:{sorted(missing_pop_sgs)}"
        )
    if len(populations) > 1:
        pop_mismatch = True
        reasons.append(
            f"POPULATION_MISMATCH_NO_MARGINAL_MULTIPLICATION:{sorted(populations)}"
        )
    if joint_empirical_evidence_verified is not True:
        reasons.append("UNVERIFIED_JOINT_EMPIRICAL_INDEPENDENCE_EVIDENCE")

    if reasons:
        is_contradiction = bool(shared_failure_nodes or (pop_mismatch and (claim_multiplies_marginal_rates or joint_empirical_evidence_verified is True)))
        return {
            "check_id": "P0-4_SAFEGUARD_INDEPENDENCE_GRAPH",
            "finding": "contradicts_spec" if is_contradiction else "unresolved",
            "no_declared_common_node": no_declared_common_node,
            "independence_credit_permitted": False,
            "joint_empirical_evidence_verified": bool(joint_empirical_evidence_verified is True),
            "reasons": sorted(set(reasons)),
            "shared_failure_nodes": shared_failure_nodes,
            "observed_populations": sorted(populations),
            "dependency_graph_cycles_detected": cycles,
            "note": (
                "No declared common dependency node found in the current graph, but graph silence alone does NOT grant independence credit without verified joint empirical evidence on a compatible, identified population."
                if no_declared_common_node
                else "Independence credit withdrawn due to common-cause dependency, incompatible/missing populations, or invalid graph."
            ),
        }

    return {
        "check_id": "P0-4_SAFEGUARD_INDEPENDENCE_GRAPH",
        "finding": "matches_spec",
        "no_declared_common_node": True,
        "independence_credit_permitted": True,
        "joint_empirical_evidence_verified": True,
        "reasons": [],
        "shared_failure_nodes": [],
        "observed_populations": sorted(populations),
        "dependency_graph_cycles_detected": [],
        "note": "No declared common dependency node found AND verified joint empirical independence evidence provided on a single compatible population.",
    }


# ---------------------------------------------------------------------------
# PUBLIC EXPORT PROJECTION & CROSS-SURFACE COHERENCE GATE (Astra Section 2.8 & Test 10)
# ---------------------------------------------------------------------------


def build_public_projection(
    *,
    release_generation: str,
    registry_sha256: str,
    records: Sequence[Mapping[str, Any]],
    require_evidence_payload: bool = False,
    public_allowlist: Optional[Iterable[str]] = None,
) -> Dict[str, Any]:
    """Generate the single immutable public projection from append-only claim records.

    Enforces:
      - Restricted/withdrawn (Rule C3), private_local_only, and non-public-allowlist records
        get NO public row, NO count, and NO derived status.
      - Every public-eligible record MUST pass strict `validate_claim_record` (fail-closed!).
      - Coverage counts strictly from explicitly applicable required claims with explicit reasons.
      - Unknown applicability is counted separately and NEVER shrinks a denominator silently.
      - Empty applicable denominator explicitly displays 'No applicable checks'.
      - Open adverse findings / holds are surfaced strictly FIRST ('What is still unresolved?').
    """
    if not _is_nonempty_str(release_generation):
        raise ValueError("release_generation must be a non-empty string")
    if not isinstance(registry_sha256, str) or not re.fullmatch(r"[0-9a-f]{64}", registry_sha256):
        raise ValueError("registry_sha256 must be a 64-hex SHA-256 string")

    allow_set: Optional[Set[str]] = (
        {str(p) for p in public_allowlist} if public_allowlist is not None else None
    )

    public_rows: List[Dict[str, Any]] = []
    adverse_unresolved: List[Dict[str, Any]] = []
    missing_or_unassessable_unresolved: List[Dict[str, Any]] = []
    seen_public_claim_ids: Set[str] = set()

    required_applicable_total = 0
    unknown_applicability_count = 0
    coverage_counts = {
        "current": 0,
        "missing": 0,
        "stale": 0,
        "invalid": 0,
        "unassessable": 0,
        "open_concerns": 0,
    }
    coverage_reasons: Dict[str, Dict[str, int]] = {
        "missing": {},
        "stale": {},
        "invalid": {},
        "unassessable": {},
    }

    for idx, rec in enumerate(records):
        if not isinstance(rec, Mapping):
            raise ValueError(f"Claim record at index {idx} must be a mapping")
        raw_inputs = rec.get("inputs") if isinstance(rec.get("inputs"), Mapping) else {}
        perm = evaluate_publication_permission(
            rec.get("provenance") or {},
            public_text_fields=_extract_public_text_fields(rec),
            raw_source_digests=raw_inputs.get("raw_source_digests"),
            public_allowlist=allow_set,
            claim_record=rec,
        )
        # Rule C3 / private_local_only / public-allowlist gate: denied records receive ZERO public row, count, or derived status!
        if not perm["permitted"]:
            continue

        # Fail-closed schema & invariant validation on every public-eligible record
        val = validate_claim_record(
            rec,
            require_evidence_payload=require_evidence_payload,
            public_allowlist=allow_set,
        )
        if not val["valid"]:
            raise ValueError(
                f"Refusing to publish invalid claim record {rec.get('claim_id')!r}: {val['errors']}"
            )
        cid_clean = str(rec["claim_id"]).strip()
        if cid_clean in seen_public_claim_ids:
            raise ValueError(f"Refusing to publish duplicate claim_id {cid_clean!r} in public projection")
        seen_public_claim_ids.add(cid_clean)

        st = rec["state"]
        app = st["applicability"]
        exe = st["execution"]
        fnd = st["finding"]
        frsh = st["freshness"]
        open_adv = [c for c in (rec.get("open_adverse_findings") or []) if c.get("status") == "OPEN"]

        if app == "unknown_applicability":
            unknown_applicability_count += 1
        elif app == "required_applicable":
            required_applicable_total += 1
            if exe == "not_run":
                coverage_counts["missing"] += 1
                coverage_reasons["missing"]["not_run"] = coverage_reasons["missing"].get("not_run", 0) + 1
            elif exe in ("error", "invalid_input"):
                coverage_counts["invalid"] += 1
                coverage_reasons["invalid"][exe] = coverage_reasons["invalid"].get(exe, 0) + 1
            elif exe in (
                "unassessable",
                "censored",
                "undefined_reference",
                "reported_raw_unverified",
                "synthetic_fixture_only",
            ):
                coverage_counts["unassessable"] += 1
                coverage_reasons["unassessable"][exe] = coverage_reasons["unassessable"].get(exe, 0) + 1
            elif frsh != "current":
                coverage_counts["stale"] += 1
                coverage_reasons["stale"][frsh] = coverage_reasons["stale"].get(frsh, 0) + 1
            else:
                coverage_counts["current"] += 1

        has_open_concern = (fnd in ADVERSE_OR_OPEN_FINDINGS) or (len(open_adv) > 0)
        if has_open_concern:
            coverage_counts["open_concerns"] += 1

        row = {
            "claim_id": rec["claim_id"],
            "subject": rec["subject"],
            "claim_statement": rec["claim_statement"],
            "evidence_type": rec["evidence_type"],
            "state": dict(st),
            "run_key": rec["run_key"],
            "assessment_key": rec["assessment_key"],
            "open_adverse_findings": open_adv,
            "exclusions": list(rec["context"]["exclusions"]),
            "next_review_decision": rec["ownership"]["decision_it_may_change"],
            "named_reviewer": rec["ownership"]["named_reviewer"],
            "owning_source": rec["ownership"]["owning_source"],
        }
        public_rows.append(row)
        if has_open_concern:
            adverse_unresolved.append(row)
        elif (
            exe in NON_FAVOURABLE_EXECUTIONS
            or frsh != "current"
            or fnd in ("unresolved", "no_verdict_refused", "no_measurable_outcome")
        ):
            missing_or_unassessable_unresolved.append(row)

    unresolved_first = adverse_unresolved + missing_or_unassessable_unresolved

    coverage_display = (
        "No applicable checks"
        if required_applicable_total == 0
        else f"{coverage_counts['current']}/{required_applicable_total} required applicable checks current"
    )

    projection: Dict[str, Any] = {
        "schema_version": PUBLIC_EXPORT_SCHEMA_VERSION,
        "release_generation": release_generation.strip(),
        "registry_sha256": registry_sha256,
        "live_odds_delta_pp": 0.0,
        "required_applicable_denominator": required_applicable_total,
        "unknown_applicability_count": unknown_applicability_count,
        "coverage_display": coverage_display,
        "coverage_counts": coverage_counts,
        "coverage_reasons": coverage_reasons,
        "what_is_still_unresolved": unresolved_first,
        "public_rows": public_rows,
    }
    projection["projection_sha256"] = canonical_sha256(projection)
    return projection


def _extract_study_counts(view: Mapping[str, Any]) -> Tuple[Optional[int], Optional[int]]:
    """Extract (ring1_studies, ceg_studies) from top-level or nested counts (snake_case or camelCase)."""
    counts = view.get("counts") if isinstance(view.get("counts"), Mapping) else {}
    ring1 = view.get("studies") if "studies" in view else counts.get("studies")
    ceg = None
    for src in (view, counts):
        if "ceg_studies" in src and src.get("ceg_studies") is not None:
            ceg = src.get("ceg_studies")
            break
        if "cegStudies" in src and src.get("cegStudies") is not None:
            ceg = src.get("cegStudies")
            break
    return (ring1 if _is_strict_int(ring1) else None, ceg if _is_strict_int(ceg) else None)


def validate_public_export_bundle(
    *,
    projection: Mapping[str, Any],
    odds_payload_before: Mapping[str, Any],
    odds_payload_after: Mapping[str, Any],
    page_view: Mapping[str, Any],
    connector_view: Mapping[str, Any],
    last_coherent_generation: str,
    expected_records: Optional[Sequence[Mapping[str, Any]]] = None,
    expected_studies: Optional[int] = None,
    expected_ceg_studies: Optional[int] = None,
    expected_exclusions: Optional[Sequence[str]] = None,
    page_claims: Optional[Sequence[Mapping[str, Any]]] = None,
    connector_claims: Optional[Sequence[Mapping[str, Any]]] = None,
    public_allowlist: Optional[Iterable[str]] = None,
) -> Dict[str, Any]:
    """Enforce Astra Test 10 & ASTRA-R01-17:
    - Require ALL canonical fields + strict types on BOTH page_view and connector_view.
    - Enforce `release_authorizing is False` and exact `odds_snapshot_sha256` on BOTH views.
    - Independently verify BOTH views against `projection` (and `expected_records` when supplied)
      including total_claims, required_applicable_denominator, coverage_current, open_concerns,
      what_is_still_unresolved, studies, ceg_studies, and exclusions (rejecting jointly wrong
      surfaces like total_claims=99 / studies=643!).
    - When `page_claims` / `connector_claims` are supplied, verify per-claim state, claim_statement,
      display_prose, and subject scope against the canonical projection/record set."""
    if not _is_nonempty_str(last_coherent_generation):
        raise ValueError("last_coherent_generation must be a non-empty string")

    reasons: List[str] = []

    if not isinstance(projection, Mapping):
        reasons.append("INVALID_PROJECTION_TYPE")
    if not isinstance(page_view, Mapping):
        reasons.append("INVALID_PAGE_VIEW_TYPE")
    if not isinstance(connector_view, Mapping):
        reasons.append("INVALID_CONNECTOR_VIEW_TYPE")
    if reasons:
        return {
            "publication_accepted": False,
            "active_generation": last_coherent_generation,
            "retained_previous_coherent_view": True,
            "reasons": reasons,
        }

    # 1. Verify projection_sha256 integrity
    recorded_proj_sha = projection.get("projection_sha256")
    stripped_proj = {k: v for k, v in projection.items() if k != "projection_sha256"}
    try:
        recomputed_proj_sha = canonical_sha256(stripped_proj)
        if recorded_proj_sha != recomputed_proj_sha:
            reasons.append("PROJECTION_SHA256_INTEGRITY_MISMATCH")
    except ValueError as exc:
        reasons.append(f"PROJECTION_NON_CANONICAL_JSON:{exc}")

    # 2. Independently re-derive canonical projection from expected_records when supplied
    expected_record_by_id: Dict[str, Mapping[str, Any]] = {}
    if expected_records is not None:
        try:
            rebuilt_proj = build_public_projection(
                release_generation=str(projection.get("release_generation") or ""),
                registry_sha256=str(projection.get("registry_sha256") or ""),
                records=expected_records,
                public_allowlist=public_allowlist,
            )
            if rebuilt_proj["projection_sha256"] != recorded_proj_sha:
                reasons.append("PROJECTION_VS_CANONICAL_RECORDS_MISMATCH")
            for rec in expected_records:
                if isinstance(rec, Mapping) and _is_nonempty_str(rec.get("claim_id")):
                    expected_record_by_id[str(rec["claim_id"]).strip()] = rec
        except ValueError as exc:
            reasons.append(f"CANONICAL_RECORDS_PROJECTION_FAILED:{exc}")

    # 3. Verify odds payload immutability & digest
    odds_sha_before: Optional[str] = None
    odds_sha_after: Optional[str] = None
    try:
        odds_sha_before = canonical_sha256(odds_payload_before)
        odds_sha_after = canonical_sha256(odds_payload_after)
        if odds_sha_before != odds_sha_after:
            reasons.append(
                f"ODDS_PAYLOAD_MUTATED: before={odds_sha_before[:16]} != after={odds_sha_after[:16]}."
            )
    except ValueError as exc:
        reasons.append(f"INVALID_ODDS_PAYLOAD:{exc}")

    if projection.get("live_odds_delta_pp") != 0.0 or isinstance(projection.get("live_odds_delta_pp"), bool):
        reasons.append("NON_ZERO_LIVE_ODDS_DELTA_PP")

    # Derive authoritative canonical counts directly from `projection`
    proj_rows = projection.get("public_rows") if isinstance(projection.get("public_rows"), list) else []
    proj_unresolved = (
        projection.get("what_is_still_unresolved")
        if isinstance(projection.get("what_is_still_unresolved"), list)
        else []
    )
    proj_cov = (
        projection.get("coverage_counts")
        if isinstance(projection.get("coverage_counts"), Mapping)
        else {}
    )
    canonical_total_claims = len(proj_rows)
    canonical_req_denom = projection.get("required_applicable_denominator")
    canonical_cov_current = proj_cov.get("current")
    canonical_open_concerns = proj_cov.get("open_concerns")
    canonical_unresolved_cnt = len(proj_unresolved)

    # 4. Require ALL canonical keys & strict types on BOTH page_view and connector_view!
    for label, view in (("page_view", page_view), ("connector_view", connector_view)):
        u_label = label.upper()
        missing_keys = [k for k in REQUIRED_SURFACE_VIEW_KEYS if k not in view]
        if missing_keys:
            reasons.append(f"MISSING_REQUIRED_KEYS_IN_{u_label}:{missing_keys}")

        if not _is_nonempty_str(view.get("release_generation")):
            reasons.append(f"INVALID_RELEASE_GENERATION_IN_{u_label}")
        for hk in ("registry_sha256", "projection_sha256", "odds_snapshot_sha256"):
            hv = view.get(hk)
            if not isinstance(hv, str) or not re.fullmatch(r"[0-9a-f]{64}", hv):
                reasons.append(f"INVALID_{hk.upper()}_IN_{u_label}")

        v_delta = view.get("live_odds_delta_pp")
        if isinstance(v_delta, bool) or not _is_strict_number(v_delta) or float(v_delta) != 0.0:
            reasons.append(f"NON_ZERO_LIVE_ODDS_DELTA_PP_IN_{u_label}")

        if view.get("release_authorizing") is not False:
            reasons.append(
                f"INVALID_RELEASE_AUTHORIZING_IN_{u_label}: must be strictly False, got {view.get('release_authorizing')!r}"
            )

        if odds_sha_before is not None and view.get("odds_snapshot_sha256") != odds_sha_before:
            reasons.append(f"ODDS_SNAPSHOT_SHA_MISMATCH_IN_{u_label}")

        v_studies = view.get("studies")
        v_ceg = view.get("ceg_studies")
        if not _is_strict_int(v_studies) or v_studies < 1:
            reasons.append(f"INVALID_STUDIES_COUNT_IN_{u_label}")
        if not _is_strict_int(v_ceg) or v_ceg < 1:
            reasons.append(f"INVALID_CEG_STUDIES_COUNT_IN_{u_label}")

        v_excls = view.get("exclusions")
        if not isinstance(v_excls, list) or len(v_excls) == 0 or not all(_is_nonempty_str(x) for x in v_excls):
            reasons.append(f"INVALID_EXCLUSIONS_IN_{u_label}")

        v_counts = view.get("counts")
        if not isinstance(v_counts, Mapping):
            reasons.append(f"INVALID_COUNTS_TYPE_IN_{u_label}")
        else:
            missing_ck = [k for k in REQUIRED_SURFACE_COUNTS_KEYS if k not in v_counts]
            if missing_ck:
                reasons.append(f"MISSING_REQUIRED_COUNTS_KEYS_IN_{u_label}:{missing_ck}")
            for ck in REQUIRED_SURFACE_COUNTS_KEYS:
                if ck in v_counts and (not _is_strict_int(v_counts[ck]) or v_counts[ck] < 0):
                    reasons.append(f"INVALID_COUNT_VALUE_{ck.upper()}_IN_{u_label}")

            # Independent count verification against canonical projection (catches jointly wrong views!)
            if v_counts.get("total_claims") != canonical_total_claims:
                reasons.append(
                    f"TOTAL_CLAIMS_VS_PROJECTION_MISMATCH_IN_{u_label}: view={v_counts.get('total_claims')!r} != projection={canonical_total_claims}"
                )
            if v_counts.get("required_applicable_denominator") != canonical_req_denom:
                reasons.append(
                    f"REQUIRED_APPLICABLE_DENOMINATOR_MISMATCH_IN_{u_label}: view={v_counts.get('required_applicable_denominator')!r} != projection={canonical_req_denom!r}"
                )
            if v_counts.get("coverage_current") != canonical_cov_current:
                reasons.append(
                    f"COVERAGE_CURRENT_MISMATCH_IN_{u_label}: view={v_counts.get('coverage_current')!r} != projection={canonical_cov_current!r}"
                )
            if v_counts.get("projection_open_concerns") != canonical_open_concerns:
                reasons.append(
                    f"OPEN_CONCERNS_MISMATCH_IN_{u_label}: view={v_counts.get('projection_open_concerns')!r} != projection={canonical_open_concerns!r}"
                )
            if v_counts.get("projection_what_is_still_unresolved") != canonical_unresolved_cnt:
                reasons.append(
                    f"UNRESOLVED_COUNT_MISMATCH_IN_{u_label}: view={v_counts.get('projection_what_is_still_unresolved')!r} != projection={canonical_unresolved_cnt}"
                )
            if _is_strict_int(v_studies) and v_counts.get("studies") != v_studies:
                reasons.append(f"TOP_VS_COUNTS_STUDIES_MISMATCH_IN_{u_label}")
            if _is_strict_int(v_ceg) and v_counts.get("ceg_studies") != v_ceg:
                reasons.append(f"TOP_VS_COUNTS_CEG_STUDIES_MISMATCH_IN_{u_label}")
            if "cegStudies" in v_counts and v_counts.get("cegStudies") != v_counts.get("ceg_studies"):
                reasons.append(f"CAMELCASE_CEG_STUDIES_MISMATCH_IN_{u_label}")

        # Verify against independently supplied expected_studies / expected_ceg_studies / expected_exclusions
        if expected_studies is not None and v_studies != expected_studies:
            reasons.append(
                f"EXPECTED_RING1_STUDIES_MISMATCH_IN_{u_label}: view={v_studies!r} != expected={expected_studies}"
            )
        if expected_ceg_studies is not None and v_ceg != expected_ceg_studies:
            reasons.append(
                f"EXPECTED_CEG_STUDIES_MISMATCH_IN_{u_label}: view={v_ceg!r} != expected={expected_ceg_studies}"
            )
        if expected_exclusions is not None and isinstance(v_excls, list):
            if canonical_sha256(v_excls) != canonical_sha256(list(expected_exclusions)):
                reasons.append(f"EXPECTED_EXCLUSIONS_MISMATCH_IN_{u_label}")

    # 5. Cross-surface parity checks (page vs connector vs projection)
    gen_snap = projection.get("release_generation")
    gen_page = page_view.get("release_generation")
    gen_conn = connector_view.get("release_generation")
    if not (gen_snap == gen_page == gen_conn):
        reasons.append(
            f"CROSS_SURFACE_RELEASE_MISMATCH: snapshot={gen_snap!r}, page={gen_page!r}, connector={gen_conn!r}."
        )

    reg_snap = projection.get("registry_sha256")
    reg_page = page_view.get("registry_sha256")
    reg_conn = connector_view.get("registry_sha256")
    if not (reg_snap == reg_page == reg_conn):
        reasons.append(
            f"CROSS_SURFACE_REGISTRY_SHA_MISMATCH: snapshot={reg_snap!r}, page={reg_page!r}, connector={reg_conn!r}."
        )

    if page_view.get("projection_sha256") != recorded_proj_sha:
        reasons.append("PAGE_PROJECTION_SHA_MISMATCH")
    if connector_view.get("projection_sha256") != recorded_proj_sha:
        reasons.append("CONNECTOR_PROJECTION_SHA_MISMATCH")

    # Separate Ring-1 studies vs CEG studies check (both top-level & counts, snake_case & camelCase)
    p_ring1, p_ceg = _extract_study_counts(page_view)
    c_ring1, c_ceg = _extract_study_counts(connector_view)
    if p_ring1 is not None and p_ceg is not None and p_ring1 == p_ceg:
        reasons.append("CONFLATED_RING1_AND_CEG_STUDIES_COUNT_IN_PAGE_VIEW")
    if c_ring1 is not None and c_ceg is not None and c_ring1 == c_ceg:
        reasons.append("CONFLATED_RING1_AND_CEG_STUDIES_COUNT_IN_CONNECTOR_VIEW")
    if p_ring1 is not None and c_ring1 is not None and p_ring1 != c_ring1:
        reasons.append(f"CROSS_SURFACE_RING1_STUDIES_MISMATCH: page={p_ring1} != connector={c_ring1}")
    if p_ceg is not None and c_ceg is not None and p_ceg != c_ceg:
        reasons.append(f"CROSS_SURFACE_CEG_STUDIES_MISMATCH: page={p_ceg} != connector={c_ceg}")

    if isinstance(page_view.get("counts"), Mapping) and isinstance(connector_view.get("counts"), Mapping):
        if canonical_sha256(page_view["counts"]) != canonical_sha256(connector_view["counts"]):
            reasons.append("CROSS_SURFACE_COUNTS_MISMATCH")

    if isinstance(page_view.get("exclusions"), list) and isinstance(connector_view.get("exclusions"), list):
        if canonical_sha256(page_view["exclusions"]) != canonical_sha256(connector_view["exclusions"]):
            reasons.append("CROSS_SURFACE_EXCLUSIONS_MISMATCH")

    # 6. Per-claim state, prose, and scope parity check when surface claim views are supplied!
    proj_row_by_id = {
        str(r["claim_id"]).strip(): r
        for r in proj_rows
        if isinstance(r, Mapping) and _is_nonempty_str(r.get("claim_id"))
    }
    parsed_surfaces: Dict[str, Dict[str, Mapping[str, Any]]] = {}
    for surf_label, surf_claims in (("PAGE_CLAIMS", page_claims), ("CONNECTOR_CLAIMS", connector_claims)):
        if surf_claims is None:
            continue
        if not isinstance(surf_claims, Sequence) or isinstance(surf_claims, (str, bytes)):
            reasons.append(f"INVALID_{surf_label}_COLLECTION")
            continue
        surf_by_id: Dict[str, Mapping[str, Any]] = {}
        for item in surf_claims:
            if not isinstance(item, Mapping) or not _is_nonempty_str(item.get("claim_id")):
                reasons.append(f"MALFORMED_CLAIM_ITEM_IN_{surf_label}")
                continue
            cid = str(item["claim_id"]).strip()
            if cid in surf_by_id:
                reasons.append(f"DUPLICATE_CLAIM_ID_IN_{surf_label}:{cid}")
                continue
            surf_by_id[cid] = item
        parsed_surfaces[surf_label] = surf_by_id
        if set(surf_by_id.keys()) != set(proj_row_by_id.keys()):
            reasons.append(
                f"CLAIM_ID_SET_MISMATCH_IN_{surf_label}: extra={sorted(set(surf_by_id) - set(proj_row_by_id))}, missing={sorted(set(proj_row_by_id) - set(surf_by_id))}"
            )
        for cid, s_item in surf_by_id.items():
            p_row = proj_row_by_id.get(cid)
            if p_row is None:
                continue
            p_subj = p_row.get("subject") if isinstance(p_row.get("subject"), Mapping) else {}
            if s_item.get("state") != p_row.get("state"):
                reasons.append(f"CLAIM_STATE_MISMATCH_IN_{surf_label}:{cid}")
            if s_item.get("claim_statement") != p_row.get("claim_statement"):
                reasons.append(f"CLAIM_STATEMENT_MISMATCH_IN_{surf_label}:{cid}")
            if s_item.get("evidence_type") != p_row.get("evidence_type"):
                reasons.append(f"CLAIM_EVIDENCE_TYPE_MISMATCH_IN_{surf_label}:{cid}")
            if s_item.get("run_key") != p_row.get("run_key"):
                reasons.append(f"CLAIM_RUN_KEY_MISMATCH_IN_{surf_label}:{cid}")
            if s_item.get("assessment_key") != p_row.get("assessment_key"):
                reasons.append(f"CLAIM_ASSESSMENT_KEY_MISMATCH_IN_{surf_label}:{cid}")
            s_subj_id = (
                s_item.get("subject_id")
                if "subject_id" in s_item
                else (s_item.get("subject") or {}).get("subject_id")
                if isinstance(s_item.get("subject"), Mapping)
                else None
            )
            if s_subj_id != p_subj.get("subject_id"):
                reasons.append(f"CLAIM_SUBJECT_SCOPE_MISMATCH_IN_{surf_label}:{cid}")
            if "subject_type" in s_item and s_item.get("subject_type") != p_subj.get("subject_type"):
                reasons.append(f"CLAIM_SUBJECT_TYPE_MISMATCH_IN_{surf_label}:{cid}")
            if "subject_route_id" in s_item and s_item.get("subject_route_id") != p_subj.get("route_id"):
                reasons.append(f"CLAIM_SUBJECT_ROUTE_MISMATCH_IN_{surf_label}:{cid}")
            if "subject_product_revision" in s_item and s_item.get("subject_product_revision") != p_subj.get("product_revision"):
                reasons.append(f"CLAIM_SUBJECT_REVISION_MISMATCH_IN_{surf_label}:{cid}")
            if s_item.get("exclusions") != p_row.get("exclusions"):
                reasons.append(f"CLAIM_EXCLUSIONS_MISMATCH_IN_{surf_label}:{cid}")
            if cid in expected_record_by_id:
                exp_rec = expected_record_by_id[cid]
                exp_prose = exp_rec.get("display_prose") or exp_rec.get("claim_statement")
                if s_item.get("display_prose") != exp_prose:
                    reasons.append(f"CLAIM_DISPLAY_PROSE_MISMATCH_IN_{surf_label}:{cid}")
            elif "display_prose" not in s_item or not _is_nonempty_str(s_item.get("display_prose")):
                reasons.append(f"CLAIM_MISSING_DISPLAY_PROSE_IN_{surf_label}:{cid}")

    # Direct page vs connector per-claim parity on display_prose, scope, exclusions & state
    if "PAGE_CLAIMS" in parsed_surfaces and "CONNECTOR_CLAIMS" in parsed_surfaces:
        p_map = parsed_surfaces["PAGE_CLAIMS"]
        c_map = parsed_surfaces["CONNECTOR_CLAIMS"]
        for cid in sorted(set(p_map.keys()) & set(c_map.keys())):
            for field in (
                "state",
                "claim_statement",
                "display_prose",
                "context_scope",
                "subject_product_revision",
                "subject_route_id",
                "exclusions",
            ):
                if p_map[cid].get(field) != c_map[cid].get(field):
                    reasons.append(f"CROSS_SURFACE_CLAIM_{field.upper()}_MISMATCH:{cid}")

    if reasons:
        return {
            "publication_accepted": False,
            "active_generation": last_coherent_generation,
            "retained_previous_coherent_view": True,
            "reasons": reasons,
        }

    return {
        "publication_accepted": True,
        "active_generation": str(gen_snap),
        "retained_previous_coherent_view": False,
        "reasons": [],
    }
