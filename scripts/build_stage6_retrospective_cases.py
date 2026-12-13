#!/usr/bin/env python3
"""OpenIslet /checks v1 — Stage 6 Worked Retrospective Case Records & Prospective Lane Builder.

Strictly READ-ONLY against the OpenIslet science repository and
OpenIslet-Website repository. Never modifies any file inside either
repository and never accesses or touches `user-home .openislet/land.lock`.

Implements Stage 6 of the OpenIslet /checks v1 Adversarial Architecture Review
(2026-12-12, Section 2.7 Reality Check, Section 5 Stage 6, and Acceptance Case #9):
  - Case 1 — Beta-O2 βAir (Carlsson et al. 2018, Am J Transplant, PMID:29288549, NCT02064309):
      Endpoint ambiguity (retaining BOTH narrative 2-4 weeks AND Figure 2A legend up to 8 weeks
      fasting plasma C-peptide detectability), intact-device vs free-slab ex-vivo perifusion
      separation (12x load attenuation, §3.3 / Fig. 3), explanted slab histology/survival at
      3-6 months in situ (4-5 months early explant pts 2-4; 6 months pt 1 — explicitly kept
      distinct from Ludwig et al. 2013 PMID:24167261 single-patient 10-month case report),
      causal underidentification of delayed outlet insulin (linear filters in series commute),
      prior repo exposure (in_sample_or_exposed_regression_only), and original extraction misses.
  - Case 2 — ViaCyte PEC-Direct / VC-02 (NCT03163511; Shapiro et al. 2021 PMID:35028608 &
      Ramzy et al. 2021 PMID:34861146):
      Denominator discipline (separating 63% of explanted sentinel/VC-02 units showing histology
      engraftment & insulin expression from 6/17 [35.3%] participants with meal-stimulated
      C-peptide >0.1 ng/mL, refusing to call 63% a patient response rate), overlapping cohort
      linkage under ONE canonical cohort ID (`NCT03163511`, never double-counted as two trial
      wins), strict refusal of silent `PEC-Encap` (`VC-01`) substitution for `PEC-Direct` (`VC-02`),
      prior repo exposure, and original extraction misses.
  - Case 3 — Vertex VX-264 (NCT05791201, March 28, 2025 sponsor disclosure):
      Strict separation of sponsor-disclosed facts vs explicitly typed undisclosed engineering
      parameters (`not_reported` / `pending`, never assuming `confirmed_proprietary` solely from
      public absence, never guessing numeric values, never feeding guessed values into an FVM
      pass/fail, never asserting an unestablished causal mechanism), prior repo exposure,
      original proxy-archetype misses, and `ineligible` (`exclusion_accounting`) classification.
  - Dynamic eligibility accounting with mandatory Astra banner (`"No eligible quantitative replay yet"`
    whenever `eligible_quantitative_replays == 0`), refusing pooled hit rates across heterogeneous
    cases or dropped abstentions.
  - Strictly separated `prospective_lane` with full Draft 2020-12 pre-commitment schema,
    RFC 3161 independent timestamp requirement, named-company failure leaderboard prohibition,
    and honestly empty `registered_predictions: []`.
  - Every case emits BOTH its structured retrospective provenance record AND a validated
    `empirical_observation` claim record checked via `adjudicate_retrospective_evidence_record`,
    `validate_claim_record`, `evaluate_publication_permission`, and `Draft202012Validator`
    (`live_odds_delta_pp == 0.0`, `release_authorizing == False`, `gpu_spend_usd == 0.0`).

Zero AST `assert` nodes, zero bare `except:` clauses, zero host user paths in emitted JSON.

Run cleanly without bytecode artifacts:
    PYTHONDONTWRITEBYTECODE=1 python3 -B build_stage6_retrospective_cases.py
    PYTHONDONTWRITEBYTECODE=1 python3 -O -B -W error build_stage6_retrospective_cases.py --check
"""

from __future__ import annotations

import argparse
import datetime
import fnmatch
import hashlib
import json
import re
import sys
from pathlib import Path
from typing import Any, Dict, FrozenSet, List, Mapping, Optional, Sequence, Set, Tuple

from jsonschema import Draft202012Validator

STAGING_DIR = Path(__file__).resolve().parent
if str(STAGING_DIR) not in sys.path:
    sys.path.insert(0, str(STAGING_DIR))

import checks_schema_v1 as cs  # noqa: E402

STAGE6_SCHEMA_VERSION = "openislet_checks_stage6_retrospective_cases_v1.0.0"
PROSPECTIVE_PRECOMMITMENT_SCHEMA_VERSION = "openislet_checks_prospective_precommitment_v1.0.0"
DEFAULT_OPENISLET_ROOT = STAGING_DIR.parent if (STAGING_DIR.parent / "data" / "protocols" / "blueprint_spec_registry.json").is_file() else (Path.home() / "Developer" / "OpenIslet")
DEFAULT_WEBSITE_ROOT = Path.home() / "Developer" / "OpenIslet-Website"
DEFAULT_STAGE1_SNAPSHOT = STAGING_DIR / "stage1_reconciliation_snapshot.json"
DEFAULT_OUTPUT_PATH = STAGING_DIR / "stage6_retrospective_cases.json"

MANDATORY_ZERO_REPLAY_BANNER = "No eligible quantitative replay yet"

# Prospective lane pre-commitment Draft 2020-12 schema (Astra §2.7).
PROSPECTIVE_PRECOMMITMENT_REQUIRED_FIELDS: Tuple[str, ...] = (
    "prediction_id",
    "mechanism",
    "stage0_endpoint",
    "unit",
    "comparator",
    "horizon",
    "eligible_population",
    "independent_sample_unit",
    "prediction_interval_or_direction",
    "decision_threshold",
    "abstention_rule",
    "baseline",
    "adjudicator",
    "scoring_plan",
    "independent_outcome_owner",
    "locked_artifact_sha256",
    "rfc3161_timestamp_token_ref",
    "registered_before_outcome_access",
    "named_company_failure_leaderboard_prohibited",
    "disposition_status",
)

PROSPECTIVE_PRECOMMITMENT_JSON_SCHEMA_V1: Dict[str, Any] = {
    "$schema": "https://json-schema.org/draft/2020-12/schema",
    "$id": "https://openislet.org/schemas/checks_prospective_precommitment_v1.0.0.json",
    "title": "OpenIslet /checks v1 Prospective Mechanism-Level Pre-Commitment Record",
    "type": "object",
    "additionalProperties": False,
    "required": list(PROSPECTIVE_PRECOMMITMENT_REQUIRED_FIELDS),
    "properties": {
        "prediction_id": {"type": "string", "minLength": 1},
        "mechanism": {"type": "string", "minLength": 1},
        "stage0_endpoint": {"type": "string", "minLength": 1},
        "unit": {"type": "string", "minLength": 1},
        "comparator": {"type": "string", "minLength": 1},
        "horizon": {"type": "string", "minLength": 1},
        "eligible_population": {"type": "string", "minLength": 1},
        "independent_sample_unit": {"type": "string", "minLength": 1},
        "prediction_interval_or_direction": {
            "type": "object",
            "required": ["format", "specification"],
            "properties": {
                "format": {"enum": ["interval", "direction", "bound_pair"]},
                "specification": {"type": "string", "minLength": 1},
            },
        },
        "decision_threshold": {"type": "string", "minLength": 1},
        "abstention_rule": {"type": "string", "minLength": 1},
        "baseline": {"type": "string", "minLength": 1},
        "adjudicator": {"type": "string", "minLength": 1},
        "scoring_plan": {"type": "string", "minLength": 1},
        "independent_outcome_owner": {"type": "string", "minLength": 1},
        "locked_artifact_sha256": {"type": "string", "pattern": "^[0-9a-f]{64}$"},
        "rfc3161_timestamp_token_ref": {"type": "string", "minLength": 1},
        "registered_before_outcome_access": {"const": True},
        "named_company_failure_leaderboard_prohibited": {"const": True},
        "disposition_status": {
            "enum": [
                "registered_awaiting_outcome",
                "abandoned_preserved",
                "amended_preserved",
                "adjudicated_agreed",
                "adjudicated_missed",
                "adjudicated_indeterminate",
                "adjudicated_ineligible",
            ]
        },
        "amendment_history": {"type": "array", "items": {"type": "object"}},
        "live_odds_delta_pp": {"const": 0.0},
    },
}

VX264_REQUIRED_UNDISCLOSED_PARAMETERS: Tuple[str, ...] = (
    "membrane_material",
    "membrane_thickness",
    "pore_geometry_and_tortuosity",
    "o2_permeability",
    "cell_packing_density",
    "explant_histology",
)

_WORD_TO_POSITIVE_INT: Dict[str, int] = {
    "one": 1,
    "two": 2,
    "three": 3,
    "four": 4,
    "five": 5,
    "six": 6,
    "seven": 7,
    "eight": 8,
    "nine": 9,
    "ten": 10,
}

_FORBIDDEN_PRIVATE_PROVENANCE_TOKENS: Tuple[str, ...] = (
    "data/dossiers/",
    "clinical_trials_sc_islets_specific",
    "islet1_candidate_stack_rankings",
    "clinicaltrials_gov_",
    "PROJECT-DECISIONS-LOG",
    "CLAUDE.md",
)

_FORBIDDEN_PUBLIC_PAYLOAD_SUBSTRINGS: Tuple[str, ...] = (
    "raw_ct_cache",
    "stage1_scan_total_repo_file_hits",
    "data/dossiers/",
    "clinical_trials_sc_islets_specific",
    "islet1_candidate_stack_rankings",
    "PROJECT-DECISIONS-LOG.md",
    "CLAUDE.md",
)

_REQUIRED_SIX_DISQUALIFIER_BOOLS: Tuple[str, ...] = (
    "is_duplicate_or_overlapping_cohort",
    "used_in_rule_or_model_development",
    "conflates_unit_denominator_with_patient_rate",
    "cross_product_or_cross_regimen_pooling",
    "non_islet_or_wrong_species_context",
    "exposure_unknown",
)

_STAGE6_SCANNABLE_ROOT_FILES: Tuple[str, ...] = (
    "README.md",
    "ISLET-1-BLUEPRINT.md",
    "CLAUDE.md",
)

_STAGE6_SCANNABLE_SUBDIRS: Tuple[str, ...] = (
    "data",
    "docs",
    "scripts",
    "tests",
)

_STAGE6_SCANNABLE_SUFFIXES: Set[str] = {
    ".json",
    ".jsonl",
    ".md",
    ".py",
    ".txt",
    ".fasta",
}

STAGE6_PUBLIC_EXPOSURE_CANDIDATE_SPECS: Tuple[Dict[str, Any], ...] = (
    {
        "candidate_key": "betaAir",
        "display_label": "βAir (PMID:29288549)",
        "pmids": ["29288549"],
        "search_terms": ["29288549", "βAir", "betaAir", "Beta-O2"],
    },
    {
        "candidate_key": "PEC_Direct",
        "display_label": "PEC-Direct (PMID:35028608 / PMID:34861146 / NCT03163511)",
        "pmids": ["35028608", "34861146"],
        "search_terms": ["35028608", "34861146", "PEC-Direct", "NCT03163511"],
    },
    {
        "candidate_key": "VX_264",
        "display_label": "VX-264 (NCT05791201)",
        "pmids": [],
        "search_terms": ["VX-264", "NCT05791201"],
    },
)


def _is_stage6_scannable_rel_path(rel_path: str) -> bool:
    """Match Stage 1's exact text-file scan universe (root MDs + data/docs/scripts/tests text suffixes)."""
    if rel_path in _STAGE6_SCANNABLE_ROOT_FILES:
        return True
    parts = rel_path.split("/")
    if len(parts) >= 2 and parts[0] in _STAGE6_SCANNABLE_SUBDIRS:
        return Path(rel_path).suffix in _STAGE6_SCANNABLE_SUFFIXES
    return False


STAGE6_SELF_AUDIT_EXCLUDED_PATHS: FrozenSet[str] = frozenset(
    {
        "docs/IIP-0084-CHECKS-V1-CLAIM-LEVEL-VERIFICATION-LEDGER.md",
        "docs/OPENISLET-PRELAB-TESTING-PIPELINE-ARCHITECTURE.md",
        "scripts/checks_schema_v1.py",
        "scripts/reconcile_stage1_post_audit.py",
        "scripts/build_stage4_evidence_ledger.py",
        "scripts/verify_stage5_transport_check.py",
        "scripts/build_stage6_retrospective_cases.py",
        "scripts/build_stage7_public_snapshot.py",
        "scripts/verify_iip0084_checks_v1.py",
        "data/extracted/iip0084_stage5_transport_verification.json",
        "tests/test_iip0084_checks_v1_refusals.py",
        "tests/test_iip0084_stage5_transport_and_checks.py",
    }
)


def scan_public_bundle_prior_exposure(
    openislet_root: Path,
    public_allowlist: Set[str],
    ceg: Mapping[str, Any],
    graveyard: Mapping[str, Any],
) -> Dict[str, Any]:
    """Reproducible public-bundle-only prior-exposure search (ASTRA-R02-01).

    Scans ONLY files that belong to BOTH the live manifest.json public-bundle allowlist
    (1,036 files) AND Stage 1's text-file scan universe (975 scannable text files),
    using Stage 1's exact search terms and case-insensitive alphanumeric boundaries.
    Produces bit-for-bit identical results on the full OpenIslet tree and on a
    1,036-file public-bundle-only mirror with zero excluded files present.
    """
    term_matchers: Dict[str, Tuple[Tuple[str, ...], re.Pattern[str]]] = {
        spec["candidate_key"]: (
            tuple(t.lower() for t in spec["search_terms"]),
            re.compile(
                r"(?<![A-Za-z0-9])(?:"
                + "|".join(re.escape(t.lower()) for t in spec["search_terms"])
                + r")(?![A-Za-z0-9])"
            ),
        )
        for spec in STAGE6_PUBLIC_EXPOSURE_CANDIDATE_SPECS
    }

    ceg_studies = ceg.get("studies") if isinstance(ceg.get("studies"), Mapping) else {}
    ceg_study_blobs: List[Tuple[str, str]] = [
        (str(k), f"{k} {json.dumps(v, sort_keys=True, ensure_ascii=False)}".lower())
        for k, v in sorted(ceg_studies.items())
    ]

    gy_records: List[Tuple[str, str]] = []
    for e in graveyard.get("graveyard_entries") or []:
        if not isinstance(e, Mapping):
            continue
        raw_gid = str(e.get("graveyard_id") or "")
        mg = re.match(r"GRAVEYARD_(\d+)", raw_gid)
        cid = f"GY-{int(mg.group(1)):03d}" if mg else raw_gid
        gy_records.append((cid, json.dumps(e, sort_keys=True, ensure_ascii=False).lower()))
    og_block = graveyard.get("off_grid_molecular_dead_end_guardrails") or {}
    if isinstance(og_block, Mapping):
        for g in og_block.get("guardrails") or []:
            if not isinstance(g, Mapping):
                continue
            cid = str(g.get("graveyard_card_id") or g.get("guardrail_id") or "")
            gy_records.append((cid, json.dumps(g, sort_keys=True, ensure_ascii=False).lower()))

    public_scannable_paths: List[str] = sorted(
        rel for rel in public_allowlist if _is_stage6_scannable_rel_path(rel) and rel not in STAGE6_SELF_AUDIT_EXCLUDED_PATHS
    )

    structured_registry_paths = frozenset(
        {
            "data/extracted/context_evidence_graph_v1.json",
            "data/graveyard/idea_graveyard_v0.5.json",
        }
    )
    buckets: Dict[str, Dict[str, List[str]]] = {
        spec["candidate_key"]: {
            "ring1_extracted_files": [],
            "structured_registry_file_hits": [],
            "docs_hits": [],
            "scripts_hits": [],
            "tests_hits": [],
            "other_data_hits": [],
            "all_file_hits": [],
        }
        for spec in STAGE6_PUBLIC_EXPOSURE_CANDIDATE_SPECS
    }

    for rel in public_scannable_paths:
        full_path = openislet_root / rel
        if not full_path.is_file():
            raise FileNotFoundError(
                f"PUBLIC_BUNDLE_INCOMPLETE: manifest allowlist file missing on disk: {rel!r}"
            )
        txt_lower = full_path.read_text(encoding="utf-8", errors="replace").lower()
        for key, (needles, bnd_pat) in term_matchers.items():
            if not any(ndl in txt_lower for ndl in needles):
                continue
            if bnd_pat.search(txt_lower) is None:
                continue
            b = buckets[key]
            b["all_file_hits"].append(rel)
            if re.match(r"^data/extracted/[0-9]+\.json$", rel):
                b["ring1_extracted_files"].append(rel)
            elif rel in structured_registry_paths:
                b["structured_registry_file_hits"].append(rel)
            elif rel.startswith("docs/") or rel in _STAGE6_SCANNABLE_ROOT_FILES:
                b["docs_hits"].append(rel)
            elif rel.startswith("scripts/"):
                b["scripts_hits"].append(rel)
            elif rel.startswith("tests/"):
                b["tests_hits"].append(rel)
            elif rel.startswith("data/"):
                b["other_data_hits"].append(rel)

    candidates_by_key: Dict[str, Dict[str, Any]] = {}
    for spec in STAGE6_PUBLIC_EXPOSURE_CANDIDATE_SPECS:
        key = spec["candidate_key"]
        needles, bnd_pat = term_matchers[key]
        b = buckets[key]
        ceg_hits = sorted(
            k
            for k, blob in ceg_study_blobs
            if any(ndl in blob for ndl in needles) and bnd_pat.search(blob) is not None
        )
        gy_hits = sorted(
            {
                cid
                for cid, blob in gy_records
                if cid and any(ndl in blob for ndl in needles) and bnd_pat.search(blob) is not None
            }
        )
        all_public_hits = sorted(b["all_file_hits"])
        exposed = (len(all_public_hits) > 0) or (len(ceg_hits) > 0) or (len(gy_hits) > 0)
        candidates_by_key[key] = {
            "candidate_key": key,
            "display_label": spec["display_label"],
            "pmids": list(spec["pmids"]),
            "search_terms": list(spec["search_terms"]),
            "scan_scope": "public_bundle_allowlist_text_files_only",
            "public_bundle_allowlist_file_count": len(public_allowlist),
            "public_bundle_scannable_files_checked": len(public_scannable_paths),
            "exposed_in_repo": exposed,
            "ceg_record_ids": ceg_hits,
            "graveyard_card_ids": gy_hits,
            "ring1_extracted_files": sorted(b["ring1_extracted_files"]),
            "structured_registry_file_hits": sorted(b["structured_registry_file_hits"]),
            "docs_hits": sorted(b["docs_hits"]),
            "scripts_hits": sorted(b["scripts_hits"]),
            "tests_hits": sorted(b["tests_hits"]),
            "other_data_hits": sorted(b["other_data_hits"]),
            "public_bundle_file_hits": len(all_public_hits),
            "public_bundle_matching_files": all_public_hits,
            "independent_out_of_sample_win_permitted": (not exposed),
        }

    return {
        "scan_scope": "public_bundle_allowlist_text_files_only",
        "public_allowlist_file_count": len(public_allowlist),
        "scan_total_files_checked": len(public_scannable_paths),
        "boundary_rule": "case_insensitive_alphanumeric_word_boundaries_matching_stage1_terms",
        "candidates_by_key": candidates_by_key,
    }


def _collect_exposure_file_paths(exposure_record: Mapping[str, Any]) -> List[str]:
    """Collect sorted unique relative paths from any Stage 1 or public exposure candidate dict."""
    if isinstance(exposure_record.get("public_bundle_matching_files"), list):
        return sorted({str(p) for p in exposure_record["public_bundle_matching_files"] if p})
    paths: Set[str] = set()
    for list_key in (
        "ring1_extracted_files",
        "structured_registry_file_hits",
        "docs_hits",
        "scripts_hits",
        "tests_hits",
        "other_data_hits",
    ):
        vals = exposure_record.get(list_key)
        if isinstance(vals, list):
            for p in vals:
                if p:
                    paths.add(str(p))
    return sorted(paths)


def _resolve_public_exposure_record(
    exposure_record: Mapping[str, Any],
    public_allowlist: Set[str],
) -> Dict[str, Any]:
    """Normalize a public-bundle exposure record (strictly enforcing public_allowlist membership).

    If a direct unit-test caller passes a legacy Stage-1 full-tree candidate dict containing
    file-hit lists, those paths are intersected with `public_allowlist` so excluded files can
    NEVER inflate public counts. If a synthetic caller explicitly sets `public_bundle_file_hits`
    without matching file lists (or with custom count for dynamic-prose mutation tests), the
    explicit integer count is honored while still verifying every listed path is public.
    """
    listed_paths = _collect_exposure_file_paths(exposure_record)
    if "public_bundle_file_hits" in exposure_record:
        raw_hits = exposure_record.get("public_bundle_file_hits")
        if isinstance(raw_hits, bool) or not isinstance(raw_hits, int) or raw_hits < 0:
            raise ValueError(f"Invalid public_bundle_file_hits: {raw_hits!r}")
        for p in listed_paths:
            if p not in public_allowlist:
                raise ValueError(
                    f"PUBLIC_ALLOWLIST_VIOLATION: excluded path {p!r} passed in public exposure matching files"
                )
        public_paths = listed_paths
        public_hits = raw_hits
    elif listed_paths:
        public_paths = sorted(p for p in listed_paths if p in public_allowlist)
        public_hits = len(public_paths)
    else:
        raw_hits = exposure_record.get("total_repo_file_hits")
        if isinstance(raw_hits, bool) or not isinstance(raw_hits, int) or raw_hits < 0:
            raise ValueError(f"Invalid exposure file hit count: {raw_hits!r}")
        public_paths = []
        public_hits = raw_hits

    scannable_checked = int(
        exposure_record.get("public_bundle_scannable_files_checked")
        or sum(1 for rel in public_allowlist if _is_stage6_scannable_rel_path(rel))
    )
    return {
        "public_bundle_file_hits": public_hits,
        "public_bundle_matching_files": public_paths,
        "public_bundle_allowlist_file_count": len(public_allowlist),
        "public_bundle_scannable_files_checked": scannable_checked,
        "search_terms": list(exposure_record.get("search_terms") or []),
        "ceg_record_ids": sorted(str(x) for x in (exposure_record.get("ceg_record_ids") or [])),
        "graveyard_card_ids": sorted(str(x) for x in (exposure_record.get("graveyard_card_ids") or [])),
    }


def _build_internal_full_tree_exposure_audit(
    internal_exposure: Optional[Mapping[str, Any]],
    public_allowlist: Set[str],
    public_hits: int,
) -> Dict[str, Any]:
    """Segregate optional internal full-tree Stage-1 exposure totals strictly inside private corroboration."""
    if not isinstance(internal_exposure, Mapping):
        return {
            "available": False,
            "excluded_from_public_claims_and_public_sha256": True,
            "note": "Built without internal Stage 1 full-tree exposure snapshot (standalone public-bundle mode).",
        }
    all_paths = _collect_exposure_file_paths(internal_exposure)
    excluded_only_paths = sorted(p for p in all_paths if p not in public_allowlist)
    full_tree_total = int(internal_exposure.get("total_repo_file_hits") or len(all_paths))
    return {
        "available": True,
        "scope": "internal_full_tree_stage1_audit_including_excluded_local_files",
        "full_tree_total_file_hits": full_tree_total,
        "public_bundle_subset_file_hits": public_hits,
        "excluded_only_file_hits_count": len(excluded_only_paths),
        "excluded_only_file_hits": excluded_only_paths,
        "excluded_from_public_claims_and_public_sha256": True,
    }


def _build_public_provenance_nodes(public_digests: Mapping[str, str]) -> List[Dict[str, Any]]:
    """Build closed, allowlist-bound provenance nodes matching every public raw_source_digests entry."""
    nodes: List[Dict[str, Any]] = []
    for rel_path in sorted(public_digests.keys()):
        license_class = "APACHE-2.0" if rel_path.endswith(".py") else "CC-BY-4.0"
        nodes.append(
            {
                "node_id": f"src:{rel_path}",
                "license_class": license_class,
                "source_path": rel_path,
                "source_sha256": str(public_digests[rel_path]),
                "rule_c3_quarantined": False,
                "selection_relied_on_restricted_model": False,
                "public_redistribution_permitted": True,
                "rights_withdrawn": False,
                "private_fingerprint_present": False,
            }
        )
    return nodes


def _collect_keys_with_prefix(obj: Any, prefix: str, path: str = "") -> List[str]:
    """Recursively find any mapping keys starting with `prefix`."""
    hits: List[str] = []
    if isinstance(obj, Mapping):
        for k, v in obj.items():
            k_str = str(k)
            cur = f"{path}.{k_str}" if path else k_str
            if k_str.startswith(prefix):
                hits.append(cur)
            hits.extend(_collect_keys_with_prefix(v, prefix, cur))
    elif isinstance(obj, list):
        for idx, item in enumerate(obj):
            hits.extend(_collect_keys_with_prefix(item, prefix, f"{path}[{idx}]"))
    return hits


def _collect_forbidden_keys(obj: Any, forbidden: Set[str], path: str = "") -> List[str]:
    """Recursively find any mapping keys in `forbidden`."""
    hits: List[str] = []
    if isinstance(obj, Mapping):
        for k, v in obj.items():
            k_str = str(k)
            cur = f"{path}.{k_str}" if path else k_str
            if k_str in forbidden:
                hits.append(cur)
            hits.extend(_collect_forbidden_keys(v, forbidden, cur))
    elif isinstance(obj, list):
        for idx, item in enumerate(obj):
            hits.extend(_collect_forbidden_keys(item, forbidden, f"{path}[{idx}]"))
    return hits


def extract_public_reproducible_payload(bundle: Mapping[str, Any]) -> Dict[str, Any]:
    """Extract strictly the 100% public-bundle-reproducible portion of Stage 6, excluding
    internal Stage 1 audit pins (`stage1_snapshot_*`), private local corroboration blocks
    (`private_local_corroboration_not_in_public_bundle`), and top-level SHA-256 envelopes."""
    excluded_top_keys = {
        "portable_payload_sha256",
        "public_portable_payload_sha256",
        "private_local_corroboration_not_in_public_bundle",
    }
    out: Dict[str, Any] = {}
    for k, v in bundle.items():
        if k in excluded_top_keys or k.startswith("stage1_snapshot_"):
            continue
        if k == "worked_cases" and isinstance(v, list):
            pub_cases: List[Dict[str, Any]] = []
            for wc in v:
                if isinstance(wc, Mapping):
                    pub_cases.append(
                        {
                            ck: cv
                            for ck, cv in wc.items()
                            if ck != "private_local_corroboration_not_in_public_bundle"
                        }
                    )
            out[k] = pub_cases
        else:
            out[k] = v
    return out


def canonical_public_payload_sha256(bundle: Mapping[str, Any]) -> str:
    """Deterministic SHA-256 over strictly the public-bundle-reproducible portion of Stage 6."""
    return cs.canonical_sha256(extract_public_reproducible_payload(bundle))


def _format_iso_date_long(iso_date: str) -> str:
    """Format YYYY-MM-DD portably into 'Month D, YYYY' without platform-specific strftime flags."""
    parsed = datetime.date.fromisoformat(iso_date.strip())
    return f"{parsed.strftime('%B')} {parsed.day}, {parsed.year}"


def load_live_public_bundle_inventory(openislet_root: Path) -> Dict[str, Any]:
    """Derive the exact live public-bundle allowlist directly from manifest.json,
    matching scripts/generate_release_manifest.py:1732-1741."""
    manifest_path = openislet_root / "manifest.json"
    manifest = read_json_strict(manifest_path)
    pinned_artifacts = set((manifest.get("artifacts") or {}).keys()) | {"manifest.json"}
    allow = manifest.get("public_redistribution_allowlist_spec")
    if not isinstance(allow, Mapping):
        raise ValueError("manifest.json missing public_redistribution_allowlist_spec")
    patterns = allow.get("public_package_included_paths")
    excluded = allow.get("local_research_cache_excluded_from_public_bundle")
    if not isinstance(patterns, list) or not patterns:
        raise ValueError("manifest.json missing non-empty public_package_included_paths")
    if not isinstance(excluded, list):
        raise ValueError("manifest.json missing local_research_cache_excluded_from_public_bundle")

    public_allowlist: Set[str] = {
        rel
        for rel in pinned_artifacts
        if any(fnmatch.fnmatchcase(rel, pat) for pat in patterns)
        and not any(fnmatch.fnmatchcase(rel, pat) for pat in excluded)
    }

    explicit_inv = manifest.get("public_export_file_inventory")
    if isinstance(explicit_inv, Mapping):
        explicit_set = set(explicit_inv.keys()) | {"manifest.json"}
        if explicit_set != public_allowlist:
            raise ValueError(
                "manifest.json public_export_file_inventory disagrees with allowlist pattern derivation"
            )
    elif isinstance(explicit_inv, list):
        explicit_set = set(str(x) for x in explicit_inv) | {"manifest.json"}
        if explicit_set != public_allowlist:
            raise ValueError(
                "manifest.json public_export_file_inventory disagrees with allowlist pattern derivation"
            )

    return {
        "manifest_sha256": sha256_file(manifest_path),
        "pinned_artifacts": pinned_artifacts,
        "public_allowlist": public_allowlist,
        "public_allowlist_count": len(public_allowlist),
        "include_patterns_count": len(patterns),
        "exclude_patterns_count": len(excluded),
    }


def classify_public_bundle_file(
    openislet_root: Path,
    rel_path: str,
    public_allowlist: Set[str],
    *,
    pinned_artifacts: Optional[Set[str]] = None,
    require_public: bool = False,
    corroborated_details: Optional[str] = None,
) -> Dict[str, Any]:
    """Dynamically classify a repo-relative path against the live public-bundle allowlist."""
    is_public = rel_path in public_allowlist
    if require_public and not is_public:
        raise ValueError(
            f"PUBLIC_ALLOWLIST_VIOLATION: {rel_path!r} is NOT in the live "
            f"{len(public_allowlist)}-file public-bundle allowlist"
        )
    scope = (
        "public_bundle_included"
        if is_public
        else "local_audit_cache_only_excluded_from_public_bundle"
    )
    entry: Dict[str, Any] = {
        "path": rel_path,
        "public_bundle_included": is_public,
        "redistribution_scope": scope,
    }
    if pinned_artifacts is not None:
        entry["in_manifest_artifacts"] = rel_path in pinned_artifacts
    if is_public:
        entry["sha256"] = sha256_file(openislet_root / rel_path)
    else:
        entry["sha256_omitted_from_public_claim_digests"] = True
        entry["verified_on_local_disk_during_audit"] = (openislet_root / rel_path).is_file()
    if corroborated_details is not None:
        entry["corroborated_details"] = corroborated_details
    return entry


def build_public_raw_source_digests(
    openislet_root: Path,
    rel_paths: Sequence[str],
    public_allowlist: Set[str],
) -> Dict[str, str]:
    """Construct claim_record.inputs.raw_source_digests strictly from verified public-bundle files."""
    digests: Dict[str, str] = {}
    for rel in rel_paths:
        if rel not in public_allowlist:
            raise ValueError(
                f"PUBLIC_ALLOWLIST_VIOLATION: refusing to emit excluded path {rel!r} "
                f"into public claim raw_source_digests"
            )
        digests[rel] = sha256_file(openislet_root / rel)
    if not digests:
        raise ValueError("PUBLIC_ALLOWLIST_VIOLATION: public claim raw_source_digests cannot be empty")
    return digests


def _count_ct_results_entries(results_section: Any) -> int:
    """Count non-empty entries in a ClinicalTrials.gov resultsSection (avoiding Python's 0 == False trap)."""
    if results_section is None or results_section is False:
        return 0
    if isinstance(results_section, Mapping):
        if not results_section:
            return 0
        om_mod = results_section.get("outcomeMeasuresModule")
        if isinstance(om_mod, Mapping) and isinstance(om_mod.get("outcomeMeasures"), list):
            non_empty = [
                x for x in om_mod["outcomeMeasures"] if _count_ct_results_entries(x) > 0
            ]
            if non_empty:
                return len(non_empty)
        non_empty_vals = [
            v for v in results_section.values() if _count_ct_results_entries(v) > 0
        ]
        return len(non_empty_vals)
    if isinstance(results_section, list):
        return sum(1 for x in results_section if _count_ct_results_entries(x) > 0)
    if isinstance(results_section, str):
        return 1 if results_section.strip() != "" else 0
    return 1


ADMITTED_VX264_CEG_O1_QUOTE_SHA256 = "1a6327f5c5e167a4325a0959af516ba3e9c5259d277147c4bef6d8dcbaaa1e5c"
ADMITTED_VX264_CEG_O1_SUMMARY_SHA256 = "a347d268a75e9f72ad2b19f6a2fcdecf7959b462f44d74c08d102d03b68207c5"
ADMITTED_VX264_CEG_O2_QUOTE_SHA256 = "af318191708f06bea523dcfe8146a578982d7ffe667abdb581b85bd3e3212487"
ADMITTED_VX264_CEG_O2_DIRECTION = "unfavorable_or_toxic"
ADMITTED_VX264_CEG_O2_SUMMARY_SHA256 = "b57026f3b5951fed2f94e6ad4e26c0a45ee1fccc169c78e109a05a088382f6f3"

_VX264_O2_NEGATIVE_ENDPOINT_RE = re.compile(
    r"(?:\b(?:did\s+not\s+meet|failed\s+to\s+meet|missed|not\s+met)\b[^.;]*\bday-90\b[^.;]*\bc-peptide\b"
    r"|\bday-90\b[^.;]*\bc-peptide\b[^.;]*\b(?:was\s+not\s+met|not\s+met|missed|failed)\b)",
    re.IGNORECASE,
)
_VX264_O2_POSITIVE_ENDPOINT_RE = re.compile(
    r"(?:(?<!\bnot\s)(?<!\bnever\s)(?<!\bto\s)\b(?:met|achieved|reached|succeeded\s+in\s+meeting)\b[^.;]*\bday-90\b[^.;]*\bc-peptide\b"
    r"|\bday-90\b[^.;]*\bc-peptide\b[^.;]*\b(?<!\bnot\s)(?:was\s+met|met|achieved|reached)\b)",
    re.IGNORECASE,
)
_VX264_O2_POSITIVE_MECH_RE = re.compile(
    r"(?<!\bnot\s)(?<!\bnever\s)\b(?:was|were|is)\s+(?:clinically\s+)?established\b",
    re.IGNORECASE,
)


def parse_vx264_registry_evidence(
    ct_vx: Optional[Mapping[str, Any]],
    ceg_o1: Mapping[str, Any],
    ceg_o2: Mapping[str, Any],
    gy027: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    """Dynamically parse VX-264 (NCT05791201) registry and sponsor evidence from public CEG O1/O2,
    public GY-027, and local raw CT.gov record. Explicitly distinguishes an absent raw CT.gov
    resultsSection/hasResults field from an observed numeric 0, binds the Day-90 endpoint conclusion
    to an unambiguous reviewed source predicate (rejecting positive, negative-rewording, mixed,
    missing, and unrecognized source drift), and detects any cross-source conflict fail-closed."""
    conflict_reasons: List[str] = []

    # 1. Public CEG O1 (registry snapshot)
    o1_summary = str(ceg_o1.get("quantitative_summary") or "").strip()
    o1_pin = ceg_o1.get("source_pin") if isinstance(ceg_o1.get("source_pin"), Mapping) else {}
    o1_nct_id = str(o1_pin.get("nct_id") or "").strip()
    o1_snapshot_date = str(o1_pin.get("snapshot_date") or "").strip()
    o1_quote_sha256 = str(ceg_o1.get("quote_sha256") or "").strip()
    o1_summary_sha256 = sha256_text(normalize_hyphens(o1_summary))

    if o1_nct_id != "NCT05791201":
        conflict_reasons.append(f"CONFLICTING_REGISTRY_EVIDENCE:CEG_O1_UNEXPECTED_NCT_ID({o1_nct_id!r})")
    if not re.fullmatch(r"\d{4}-\d{2}-\d{2}", o1_snapshot_date):
        conflict_reasons.append(
            f"CONFLICTING_REGISTRY_EVIDENCE:CEG_O1_INVALID_SNAPSHOT_DATE({o1_snapshot_date!r})"
        )
    if o1_quote_sha256 != ADMITTED_VX264_CEG_O1_QUOTE_SHA256:
        conflict_reasons.append(
            f"CONFLICTING_REGISTRY_EVIDENCE:CEG_O1_QUOTE_SHA256_DRIFT({o1_quote_sha256!r})"
        )
    if o1_summary_sha256 != ADMITTED_VX264_CEG_O1_SUMMARY_SHA256:
        conflict_reasons.append(
            f"CONFLICTING_REGISTRY_EVIDENCE:CEG_O1_REVIEWED_REPRESENTATION_DRIFT(sha256={o1_summary_sha256[:16]})"
        )

    m_status = re.search(r"\bstatus\s+([A-Z][A-Z0-9_]+)\b", o1_summary)
    o1_status = m_status.group(1) if m_status else ""
    if not o1_status:
        conflict_reasons.append("CONFLICTING_REGISTRY_EVIDENCE:CEG_O1_MISSING_OVERALL_STATUS")

    m_enr = re.search(r"\bn\s*=\s*(\d+)\b", o1_summary)
    if not m_enr:
        m_enr = re.search(r"\bn\s*=\s*(\d+)\b", str(ceg_o1.get("n_summary") or ""))
    o1_enrollment_n: Optional[int] = int(m_enr.group(1)) if m_enr else None
    if o1_enrollment_n is None:
        conflict_reasons.append("CONFLICTING_REGISTRY_EVIDENCE:CEG_O1_MISSING_ENROLLMENT_N")

    # Dynamically parse posted results status from CEG O1 quantitative_summary
    zero_match = re.search(
        r"\b(?:zero|no|0)\s+posted(?:\s+numerical)?\s+results?\b|\bno(?:\s+numerical)?\s+results?\s+posted\b",
        o1_summary,
        re.IGNORECASE,
    )
    pos_count_match = (
        re.search(
            r"\b(one|two|three|four|five|six|seven|eight|nine|ten|[1-9]\d*)\s+(?:posted\s+)?(?:numerical\s+)?results?\s+posted\b",
            o1_summary,
            re.IGNORECASE,
        )
        or re.search(
            r"\bposted\s+(one|two|three|four|five|six|seven|eight|nine|ten|[1-9]\d*)\s+(?:numerical\s+)?results?\b",
            o1_summary,
            re.IGNORECASE,
        )
        or re.search(
            r"\b(one|two|three|four|five|six|seven|eight|nine|ten|[1-9]\d*)\s+posted(?:\s+numerical)?\s+results?\b",
            o1_summary,
            re.IGNORECASE,
        )
    )
    pos_uncounted_match = (
        None
        if zero_match
        else re.search(
            r"(?<!\bno\s)(?<!\bzero\s)(?<!\b0\s)(?<!\bnot\s)(?<!\bwithout\s)"
            r"\b(?:numerical\s+)?results?\s+(?:have\s+been\s+|were\s+|are\s+)?posted\b",
            o1_summary,
            re.IGNORECASE,
        )
    )

    if zero_match and pos_count_match:
        ceg_o1_results_status = "internal_contradiction_in_ceg_o1"
        ceg_o1_posted_count: Optional[int] = None
        conflict_reasons.append(
            f"CONFLICTING_REGISTRY_EVIDENCE:CEG_O1_INTERNAL_CONTRADICTION({o1_summary!r})"
        )
    elif pos_count_match or pos_uncounted_match:
        parsed_pos: Optional[int] = None
        if pos_count_match:
            tok = pos_count_match.group(1).lower()
            parsed_pos = _WORD_TO_POSITIVE_INT.get(tok)
            if parsed_pos is None and tok.isdigit():
                parsed_pos = int(tok)
        ceg_o1_results_status = "nonzero_posted_results_stated"
        ceg_o1_posted_count = parsed_pos
        conflict_reasons.append(
            f"CONFLICTING_REGISTRY_EVIDENCE:CEG_O1_INDICATES_POSTED_RESULTS(count={parsed_pos},summary={o1_summary!r})"
        )
    elif zero_match:
        ceg_o1_results_status = "zero_posted_results_stated"
        ceg_o1_posted_count = 0
    else:
        ceg_o1_results_status = "unrecognized_or_absent_results_statement"
        ceg_o1_posted_count = None
        conflict_reasons.append(
            f"CONFLICTING_REGISTRY_EVIDENCE:CEG_O1_MISSING_EXPLICIT_RESULTS_STATUS({o1_summary!r})"
        )

    # 2. Public CEG O2 (sponsor disclosure — source-bound Day-90 endpoint polarity & reviewed pin, ASTRA-R05-02)
    o2_summary = str(ceg_o2.get("quantitative_summary") or "").strip()
    o2_norm = normalize_hyphens(o2_summary)
    o2_norm_lower = o2_norm.lower()
    o2_direction = str(ceg_o2.get("direction") or "").strip()
    o2_pin = ceg_o2.get("source_pin") if isinstance(ceg_o2.get("source_pin"), Mapping) else {}
    sponsor_date = str(o2_pin.get("date") or "").strip()
    sponsor_url = str(o2_pin.get("url") or "").strip()
    o2_quote_sha256 = str(ceg_o2.get("quote_sha256") or "").strip()
    o2_summary_sha256 = sha256_text(o2_norm)

    if not re.fullmatch(r"\d{4}-\d{2}-\d{2}", sponsor_date):
        conflict_reasons.append(
            f"CONFLICTING_REGISTRY_EVIDENCE:CEG_O2_INVALID_SPONSOR_DATE({sponsor_date!r})"
        )
    if not sponsor_url.startswith("https://"):
        conflict_reasons.append(
            f"CONFLICTING_REGISTRY_EVIDENCE:CEG_O2_MISSING_SPONSOR_URL({sponsor_url!r})"
        )
    if "day-90" not in o2_norm_lower or "c-peptide" not in o2_norm_lower:
        conflict_reasons.append(
            "CONFLICTING_REGISTRY_EVIDENCE:CEG_O2_MISSING_DAY90_CPEPTIDE_PREDICATE"
        )
    if "not established" not in o2_norm_lower or _VX264_O2_POSITIVE_MECH_RE.search(o2_norm_lower):
        conflict_reasons.append(
            "CONFLICTING_REGISTRY_EVIDENCE:CEG_O2_MECHANISM_QUALIFIER_DRIFT"
        )

    neg_ep_match = _VX264_O2_NEGATIVE_ENDPOINT_RE.search(o2_norm_lower)
    pos_ep_match = _VX264_O2_POSITIVE_ENDPOINT_RE.search(o2_norm_lower)
    if neg_ep_match and pos_ep_match:
        ceg_o2_day90_endpoint_status = "mixed_or_contradictory_endpoint_statement"
        day90_primary_c_peptide_endpoint_met: Optional[bool] = None
        conflict_reasons.append(
            f"CONFLICTING_REGISTRY_EVIDENCE:CEG_O2_MIXED_ENDPOINT_OUTCOME({o2_summary!r})"
        )
    elif pos_ep_match:
        ceg_o2_day90_endpoint_status = "day90_endpoint_met_stated"
        day90_primary_c_peptide_endpoint_met = True
        conflict_reasons.append(
            f"CONFLICTING_REGISTRY_EVIDENCE:CEG_O2_ENDPOINT_MET_CONFLICTS_WITH_ADMITTED_V1_DISCONTINUATION({o2_summary!r})"
        )
    elif neg_ep_match:
        ceg_o2_day90_endpoint_status = "day90_endpoint_not_met_stated"
        day90_primary_c_peptide_endpoint_met = False
    else:
        ceg_o2_day90_endpoint_status = "unrecognized_or_missing_endpoint_statement"
        day90_primary_c_peptide_endpoint_met = None
        conflict_reasons.append(
            f"CONFLICTING_REGISTRY_EVIDENCE:CEG_O2_UNRECOGNIZED_OR_MISSING_ENDPOINT_OUTCOME({o2_summary!r})"
        )

    if o2_direction != ADMITTED_VX264_CEG_O2_DIRECTION:
        conflict_reasons.append(
            f"CONFLICTING_REGISTRY_EVIDENCE:CEG_O2_DIRECTION_DRIFT({o2_direction!r})"
        )
    if o2_quote_sha256 != ADMITTED_VX264_CEG_O2_QUOTE_SHA256:
        conflict_reasons.append(
            f"CONFLICTING_REGISTRY_EVIDENCE:CEG_O2_QUOTE_SHA256_DRIFT({o2_quote_sha256!r})"
        )
    if o2_summary_sha256 != ADMITTED_VX264_CEG_O2_SUMMARY_SHA256:
        conflict_reasons.append(
            f"CONFLICTING_REGISTRY_EVIDENCE:CEG_O2_REVIEWED_REPRESENTATION_DRIFT(sha256={o2_summary_sha256[:16]})"
        )

    # 3. Private local raw CT.gov record corroboration (distinguishing absent field vs observed 0)
    raw_nct_id: Optional[str] = None
    raw_status: Optional[str] = None
    raw_start_date: Optional[str] = None
    raw_enrollment_n: Optional[int] = None
    raw_has_results: Optional[bool] = None
    raw_has_results_status = "raw_ct_record_not_provided"
    raw_results_section_status = "raw_ct_record_not_provided"
    raw_results_section_nonempty = False
    raw_observed_results_count: Optional[int] = None

    if isinstance(ct_vx, Mapping):
        ps = ct_vx.get("protocolSection") if isinstance(ct_vx.get("protocolSection"), Mapping) else {}
        raw_nct_id = str(((ps.get("identificationModule") or {}).get("nctId")) or "").strip() or None
        raw_status = str(((ps.get("statusModule") or {}).get("overallStatus")) or "").strip() or None
        raw_start_date = (
            str((((ps.get("statusModule") or {}).get("startDateStruct") or {}).get("date")) or "").strip()
            or None
        )
        enr_val = (((ps.get("designModule") or {}).get("enrollmentInfo") or {}).get("count"))
        if isinstance(enr_val, int) and not isinstance(enr_val, bool):
            raw_enrollment_n = enr_val

        if "hasResults" not in ct_vx:
            raw_has_results = None
            raw_has_results_status = "has_results_field_absent"
        else:
            hr_val = ct_vx.get("hasResults")
            if hr_val is True:
                raw_has_results = True
                raw_has_results_status = "explicit_true"
                conflict_reasons.append("CONFLICTING_REGISTRY_EVIDENCE:RAW_CT_HAS_RESULTS_TRUE")
            elif hr_val is False:
                raw_has_results = False
                raw_has_results_status = "explicit_false"
            elif hr_val is None:
                raw_has_results = None
                raw_has_results_status = "has_results_field_null"
            else:
                raw_has_results = None
                raw_has_results_status = "invalid_type"
                conflict_reasons.append(
                    f"CONFLICTING_REGISTRY_EVIDENCE:RAW_CT_INVALID_HAS_RESULTS_TYPE({type(hr_val).__name__})"
                )

        if "resultsSection" not in ct_vx or ct_vx.get("resultsSection") is None:
            raw_results_section_status = "results_section_absent"
            raw_results_section_nonempty = False
            raw_observed_results_count = None
        else:
            cnt = _count_ct_results_entries(ct_vx.get("resultsSection"))
            if cnt > 0:
                raw_results_section_status = "results_section_present_nonempty"
                raw_results_section_nonempty = True
                raw_observed_results_count = cnt
                conflict_reasons.append(
                    f"CONFLICTING_REGISTRY_EVIDENCE:RAW_CT_RESULTS_SECTION_NONEMPTY(items={cnt})"
                )
            else:
                raw_results_section_status = "results_section_present_empty"
                raw_results_section_nonempty = False
                raw_observed_results_count = 0

        if raw_has_results is False and raw_results_section_nonempty:
            conflict_reasons.append(
                "CONFLICTING_REGISTRY_EVIDENCE:RAW_CT_HAS_RESULTS_FALSE_WITH_NONEMPTY_RESULTS_SECTION"
            )
        if raw_nct_id and o1_nct_id and raw_nct_id != o1_nct_id:
            conflict_reasons.append(
                f"CONFLICTING_REGISTRY_EVIDENCE:NCT_ID_MISMATCH(raw={raw_nct_id!r},ceg_o1={o1_nct_id!r})"
            )
        if raw_status and o1_status and raw_status != o1_status:
            conflict_reasons.append(
                f"CONFLICTING_REGISTRY_EVIDENCE:STATUS_MISMATCH(raw={raw_status!r},ceg_o1={o1_status!r})"
            )
        if raw_enrollment_n is not None and o1_enrollment_n is not None and raw_enrollment_n != o1_enrollment_n:
            conflict_reasons.append(
                f"CONFLICTING_REGISTRY_EVIDENCE:ENROLLMENT_MISMATCH(raw={raw_enrollment_n},ceg_o1={o1_enrollment_n})"
            )

    # 4. Cross-check GY-027 summary consistency when supplied
    if isinstance(gy027, Mapping):
        gy_sum = str(gy027.get("summary") or "")
        gy_states_no_results = bool(
            re.search(r"\b(?:no|zero)\s+posted(?:\s+numerical)?\s+results?\b", gy_sum, re.IGNORECASE)
        )
        if gy_states_no_results and (
            ceg_o1_results_status == "nonzero_posted_results_stated"
            or raw_has_results is True
            or raw_results_section_nonempty
        ):
            conflict_reasons.append(
                "CONFLICTING_REGISTRY_EVIDENCE:GY027_STATES_NO_POSTED_RESULTS_CONFLICTING_WITH_REGISTRY"
            )
        gy_norm_low = normalize_hyphens(gy_sum).lower()
        gy_states_vx_missed = bool(
            re.search(r"vx-?264[^.;]{0,220}(?:missing|did\s+not\s+meet|missed)[^.;]{0,80}day-90", gy_norm_low)
        )
        if not gy_states_vx_missed:
            conflict_reasons.append(
                "CONFLICTING_REGISTRY_EVIDENCE:GY027_MISSING_VX264_DAY90_MISS_PREDICATE"
            )
        if gy_states_vx_missed and day90_primary_c_peptide_endpoint_met is not False:
            conflict_reasons.append(
                "CONFLICTING_REGISTRY_EVIDENCE:GY027_VX264_DAY90_MISS_CONFLICTS_WITH_CEG_O2"
            )

    return {
        "nct_id": o1_nct_id,
        "ceg_o1_overall_status": o1_status,
        "ceg_o1_enrollment_n": o1_enrollment_n,
        "ceg_o1_results_status": ceg_o1_results_status,
        "ceg_o1_posted_numerical_results_count": ceg_o1_posted_count,
        "ceg_registry_snapshot_date": o1_snapshot_date,
        "ceg_o1_quote_sha256": o1_quote_sha256,
        "ceg_o1_summary_sha256": o1_summary_sha256,
        "ceg_o1_summary": o1_summary,
        "sponsor_announcement_date": sponsor_date,
        "sponsor_announcement_url": sponsor_url,
        "ceg_o2_direction": o2_direction,
        "ceg_o2_day90_endpoint_status": ceg_o2_day90_endpoint_status,
        "day90_primary_c_peptide_endpoint_met": day90_primary_c_peptide_endpoint_met,
        "ceg_o2_quote_sha256": o2_quote_sha256,
        "ceg_o2_summary_sha256": o2_summary_sha256,
        "ceg_o2_summary": o2_summary,
        "raw_ct_cache_nct_id": raw_nct_id,
        "raw_ct_cache_status": raw_status,
        "raw_ct_cache_start_date": raw_start_date,
        "raw_ct_cache_enrollment_n": raw_enrollment_n,
        "raw_ct_cache_has_results": raw_has_results,
        "raw_ct_cache_has_results_status": raw_has_results_status,
        "raw_ct_cache_results_field_status": raw_results_section_status,
        "raw_ct_cache_results_section_nonempty": raw_results_section_nonempty,
        "raw_ct_cache_observed_results_count": raw_observed_results_count,
        "conflict_detected": len(conflict_reasons) > 0,
        "conflict_reasons": conflict_reasons,
    }


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def sha256_text(text: str) -> str:
    return sha256_bytes(text.encode("utf-8"))


def normalize_hyphens(text: str) -> str:
    return re.sub(r"[\u2010\u2011\u2012\u2013\u2014\u2212]", "-", text)


def canonical_json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, sort_keys=True, ensure_ascii=False, indent=2) + "\n").encode("utf-8")


def canonical_payload_sha256(obj: Mapping[str, Any]) -> str:
    stripped = {k: v for k, v in obj.items() if k != "portable_payload_sha256"}
    return cs.canonical_sha256(stripped)


def _strict_no_dup_pairs(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key detected: {k!r}")
        out[k] = v
    return out


def read_json_strict(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=_strict_no_dup_pairs)


def _refuse_repo_write(target: Path, openislet_root: Path, website_root: Path) -> None:
    resolved = target.resolve()
    forbidden_roots = (
        openislet_root.resolve(),
        website_root.resolve(),
        (Path.home() / ".openislet").resolve(),
    )
    for forbidden in forbidden_roots:
        try:
            resolved.relative_to(forbidden)
        except ValueError:
            continue
        raise ValueError(
            f"Refusing to write output {resolved} inside protected read-only path {forbidden}"
        )


def _find_line_numbers(path: Path, pattern: str) -> List[int]:
    rx = re.compile(pattern, re.IGNORECASE)
    lines = path.read_text(encoding="utf-8").splitlines()
    return [idx for idx, ln in enumerate(lines, 1) if rx.search(ln)]


def _require_substring(haystack: str, needle: str, label: str) -> None:
    if normalize_hyphens(needle).lower() not in normalize_hyphens(haystack).lower():
        raise ValueError(f"Expected substring {needle!r} not found in {label}")


def _index_ceg_studies(ceg: Mapping[str, Any]) -> Dict[str, Dict[str, Any]]:
    raw = ceg.get("studies")
    indexed: Dict[str, Dict[str, Any]] = {}
    if isinstance(raw, Mapping):
        for k, v in raw.items():
            if isinstance(v, Mapping):
                qid = str(v.get("queue_id") or k)
                indexed[qid] = dict(v)
    elif isinstance(raw, list):
        for item in raw:
            if isinstance(item, Mapping):
                qid = str(item.get("queue_id") or item.get("study_id") or "")
                if qid:
                    indexed[qid] = dict(item)
    return indexed


def _index_graveyard_cards(gy: Mapping[str, Any]) -> Dict[str, Dict[str, Any]]:
    cards: Dict[str, Dict[str, Any]] = {}
    for entry in gy.get("graveyard_entries") or []:
        if isinstance(entry, Mapping):
            gid = str(entry.get("graveyard_id") or "")
            if gid:
                cards[gid] = dict(entry)
    og = gy.get("off_grid_molecular_dead_end_guardrails") or {}
    if isinstance(og, Mapping):
        for item in og.get("guardrails") or []:
            if isinstance(item, Mapping):
                gid = str(item.get("graveyard_card_id") or "")
                if gid:
                    cards[gid] = dict(item)
    return cards


def _find_ct_study(ct_payload: Mapping[str, Any], nct_id: str) -> Optional[Dict[str, Any]]:
    for study in ct_payload.get("studies") or []:
        if not isinstance(study, Mapping):
            continue
        ps = study.get("protocolSection") or {}
        im = ps.get("identificationModule") or {}
        if im.get("nctId") == nct_id:
            return dict(study)
    return None


def _make_claim_record(
    *,
    claim_id: str,
    claim_statement: str,
    display_prose: str,
    subject: Dict[str, Any],
    context: Dict[str, Any],
    endpoint: Dict[str, Any],
    ownership: Dict[str, Any],
    inputs: Dict[str, Any],
    assessment_spec: Dict[str, Any],
    state: Dict[str, Any],
    provenance: Dict[str, Any],
    claimed_inference_tags: List[str],
    evidence_payload: Dict[str, Any],
    public_allowlist: Optional[Set[str]] = None,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Build and strictly validate a Stage 2 empirical_observation claim record."""
    run_key = cs.compute_run_key(subject, inputs)
    assessment_key = cs.compute_assessment_key(run_key, claim_id, assessment_spec)
    bound_evidence_payload = dict(evidence_payload)
    bound_evidence_payload["assessed_run_key"] = run_key

    candidate: Dict[str, Any] = {
        "schema_version": cs.SCHEMA_VERSION,
        "claim_id": claim_id,
        "claim_statement": claim_statement,
        "display_prose": display_prose,
        "evidence_type": "empirical_observation",
        "claimed_inference_tags": list(claimed_inference_tags),
        "subject": subject,
        "context": context,
        "endpoint": endpoint,
        "ownership": ownership,
        "inputs": inputs,
        "assessment_spec": assessment_spec,
        "state": state,
        "run_key": run_key,
        "assessment_key": assessment_key,
        "provenance": provenance,
        "publication_permission": {
            "permitted": False,
            "status": "PENDING_EVALUATION",
            "reasons": [],
            "restricted_node_ids": [],
            "withdrawn_node_ids": [],
            "text_lint_hits": [],
        },
        "open_adverse_findings": [],
        "linked_dispositions": [],
        "live_odds_delta_pp": 0.0,
        "odds_mutation_permitted": False,
        "evidence_payload": bound_evidence_payload,
    }

    pub_perm = cs.evaluate_publication_permission(
        provenance,
        public_text_fields=cs._extract_public_text_fields(candidate),
        raw_source_digests=inputs.get("raw_source_digests"),
        public_allowlist=public_allowlist,
    )
    candidate["publication_permission"] = pub_perm

    val_result = cs.validate_claim_record(
        candidate,
        require_evidence_payload=True,
        public_allowlist=public_allowlist,
    )
    if not val_result["valid"]:
        raise ValueError(
            f"Stage 6 claim record {claim_id!r} failed validate_claim_record: {val_result['errors']}"
        )

    strict_schema = getattr(cs, "CLAIM_RECORD_JSON_SCHEMA_V1_STRICT", cs.CLAIM_RECORD_JSON_SCHEMA_V1)
    Draft202012Validator.check_schema(strict_schema)
    schema_validator = Draft202012Validator(strict_schema)
    schema_errors = [err.message for err in schema_validator.iter_errors(candidate)]
    if schema_errors:
        raise ValueError(
            f"Stage 6 claim record {claim_id!r} failed Draft202012Validator: {schema_errors}"
        )

    if pub_perm["permitted"] is not True or pub_perm["status"] != "PERMITTED_PUBLIC":
        raise ValueError(
            f"Stage 6 public claim record {claim_id!r} denied publication permission: {pub_perm}"
        )

    receipt = {
        "validate_claim_record_valid": val_result["valid"],
        "validate_claim_record_errors": val_result["errors"],
        "draft202012_schema_valid": True,
        "draft202012_schema_errors": [],
        "publication_permission_permitted": pub_perm["permitted"],
        "publication_permission_status": pub_perm["status"],
        "live_odds_delta_pp": candidate["live_odds_delta_pp"],
        "odds_mutation_permitted": candidate["odds_mutation_permitted"],
    }
    return candidate, receipt


# ---------------------------------------------------------------------------
# ADVERSARIAL GUARD & REFUSAL VALIDATORS (Imported directly by Stage 6 tests)
# ---------------------------------------------------------------------------


def validate_beta_air_endpoint_completeness(case_record: Mapping[str, Any]) -> Dict[str, Any]:
    """Refuse cherry-picking a single βAir C-peptide duration, conflating Ludwig 2013 (10 mo)
    with Carlsson 2018 (3-6 mo), or claiming diffusion-only causal identifiability."""
    reasons: List[str] = []
    sep = case_record.get("separated_endpoints")
    if not isinstance(sep, Mapping):
        return {
            "valid": False,
            "refusal_reasons": ["MISSING_SEPARATED_ENDPOINTS_BLOCK"],
        }

    plasma = sep.get("clinical_plasma_c_peptide")
    if not isinstance(plasma, Mapping):
        reasons.append("MISSING_CLINICAL_PLASMA_C_PEPTIDE_ENDPOINT")
    else:
        narr = plasma.get("narrative_detectability_window")
        fig = plasma.get("figure_legend_fasting_detectability_window")
        if not isinstance(narr, Mapping) or "2-4" not in normalize_hyphens(str(narr.get("reported_duration") or "")):
            reasons.append("REFUSED_SINGLE_DURATION_CHERRY_PICK_MISSING_NARRATIVE_2_TO_4_WEEKS")
        if not isinstance(fig, Mapping) or "8" not in normalize_hyphens(str(fig.get("reported_duration") or "")):
            reasons.append("REFUSED_SINGLE_DURATION_CHERRY_PICK_MISSING_FIG2A_UP_TO_8_WEEKS")
        if plasma.get("single_duration_selected_by_convenience") is not False:
            reasons.append("REFUSED_SINGLE_DURATION_SELECTED_BY_CONVENIENCE")

    exvivo = sep.get("ex_vivo_intact_device_vs_slab_perifusion")
    if not isinstance(exvivo, Mapping) or exvivo.get("intact_device_vs_slab_load_ratio") != 12:
        reasons.append("MISSING_EX_VIVO_INTACT_VS_SLAB_SEPARATION")

    hist = sep.get("explanted_slab_histology_and_survival")
    if not isinstance(hist, Mapping):
        reasons.append("MISSING_EXPLANTED_SLAB_HISTOLOGY_ENDPOINT")
    else:
        in_situ_dur = normalize_hyphens(str(hist.get("carlsson_2018_in_situ_duration_reported") or ""))
        if "10 month" in in_situ_dur.lower():
            reasons.append("REFUSED_CONFLATING_LUDWIG_2013_10_MONTH_CASE_WITH_CARLSSON_2018")
        if "3-6" not in in_situ_dur:
            reasons.append("MISSING_CARLSSON_2018_3_TO_6_MONTH_IN_SITU_DURATION")

    causal = case_record.get("causal_underidentification")
    if not isinstance(causal, Mapping):
        reasons.append("MISSING_CAUSAL_UNDERIDENTIFICATION_ANALYSIS")
    else:
        if causal.get("unique_diffusion_parameter_identifiable") is not False:
            reasons.append("REFUSED_DIFFUSION_ONLY_CAUSAL_IDENTIFIABILITY_CLAIM")
        if causal.get("linear_filters_in_series_commute") is not True:
            reasons.append("MISSING_LINEAR_FILTER_COMMUTATIVITY_PROOF")

    return {"valid": len(reasons) == 0, "refusal_reasons": reasons}


def validate_pec_direct_denominator_and_cohort(
    case_record: Mapping[str, Any],
    claimed_independent_trial_wins: Optional[Sequence[Mapping[str, Any]]] = None,
) -> Dict[str, Any]:
    """Refuse 63% unit-vs-patient denominator misuse, duplicate NCT03163511 trial-win
    double-counting, or silent PEC-Encap (VC-01) substitution for PEC-Direct (VC-02)."""
    reasons: List[str] = []

    denom = case_record.get("denominator_discipline")
    if not isinstance(denom, Mapping):
        reasons.append("MISSING_DENOMINATOR_DISCIPLINE_BLOCK")
    else:
        unit_ep = denom.get("explanted_unit_histology")
        pt_ep = denom.get("participant_meal_stimulated_c_peptide")
        if not isinstance(unit_ep, Mapping):
            reasons.append("MISSING_EXPLANTED_UNIT_HISTOLOGY_DENOMINATOR")
        else:
            if unit_ep.get("unit_of_analysis") != "explanted_device_unit":
                reasons.append("REFUSED_63PCT_DENOMINATOR_MISUSE_NOT_EXPLANTED_UNIT")
            if unit_ep.get("called_patient_response_rate") is not False:
                reasons.append("REFUSED_CALLING_63PCT_A_PATIENT_RESPONSE_RATE")
            if unit_ep.get("percentage_reported") != 63.0:
                reasons.append("UNEXPECTED_EXPLANTED_UNIT_PERCENTAGE")
        if not isinstance(pt_ep, Mapping):
            reasons.append("MISSING_PARTICIPANT_C_PEPTIDE_DENOMINATOR")
        else:
            if pt_ep.get("unit_of_analysis") != "human_participant":
                reasons.append("INVALID_PARTICIPANT_DENOMINATOR_UNIT")
            if pt_ep.get("responders_n") != 6 or pt_ep.get("cohort_n") != 17:
                reasons.append("UNEXPECTED_PARTICIPANT_RESPONDER_FRACTION")

    linkage = case_record.get("overlapping_cohort_linkage")
    if not isinstance(linkage, Mapping):
        reasons.append("MISSING_OVERLAPPING_COHORT_LINKAGE")
    else:
        if linkage.get("canonical_cohort_id") != "NCT03163511":
            reasons.append("MISSING_CANONICAL_NCT03163511_COHORT_ID")
        if linkage.get("counted_as_independent_trial_count") != 1:
            reasons.append("REFUSED_DOUBLE_COUNTING_OVERLAPPING_NCT03163511_REPORTS")
        linked_pmids = {
            str(r.get("pmid"))
            for r in (linkage.get("linked_reports") or [])
            if isinstance(r, Mapping) and r.get("pmid")
        }
        if not {"35028608", "34861146"}.issubset(linked_pmids):
            reasons.append("MISSING_SHAPIRO_OR_RAMZY_LINKAGE_UNDER_NCT03163511")

    sub = case_record.get("product_substitution_guard")
    if not isinstance(sub, Mapping):
        reasons.append("MISSING_PRODUCT_SUBSTITUTION_GUARD")
    else:
        if sub.get("silent_substitution_pec_encap_for_pec_direct_permitted") is not False:
            reasons.append("REFUSED_SILENT_PEC_ENCAP_SUBSTITUTION_FOR_PEC_DIRECT")
        if sub.get("evaluated_product_code") != "VC-02":
            reasons.append("REFUSED_WRONG_PRODUCT_SUBSTITUTED_FOR_VC02")
        if sub.get("systemic_immunosuppression_required") is not True:
            reasons.append("REFUSED_DROPPING_PEC_DIRECT_SYSTEMIC_IMMUNOSUPPRESSION_CONTEXT")

    if claimed_independent_trial_wins is not None:
        seen_cohorts: Set[str] = set()
        for entry in claimed_independent_trial_wins:
            if not isinstance(entry, Mapping):
                continue
            cid = str(entry.get("linked_cohort_id") or entry.get("nct_id") or "").strip()
            if cid and cid in seen_cohorts:
                reasons.append(f"REFUSED_DUPLICATE_COHORT_TRIAL_WIN:{cid}")
            if cid:
                seen_cohorts.add(cid)

    return {"valid": len(reasons) == 0, "refusal_reasons": reasons}


def validate_vx264_missingness_and_no_guessed_fvm(case_record: Mapping[str, Any]) -> Dict[str, Any]:
    """Refuse guessed VX-264 engineering parameters, FVM pass/fail on guessed inputs,
    unestablished causal mechanism claims, conflating public absence with confirmed proprietary,
    leaking excluded raw_ct_cache_* fields onto public surfaces, conflating an absent raw
    resultsSection with an observed 0 in private corroboration, or conflicting registry evidence."""
    reasons: List[str] = []

    if case_record.get("eligibility_status") != "ineligible":
        reasons.append("VX264_MUST_BE_CLASSIFIED_INELIGIBLE")
    if case_record.get("exclusion_accounting") is not True:
        reasons.append("VX264_MUST_CARRY_EXCLUSION_ACCOUNTING_TRUE")
    if case_record.get("causal_mechanism_claimed") is not False:
        reasons.append("REFUSED_UNESTABLISHED_VX264_CAUSAL_MECHANISM_CLAIM")
    if case_record.get("fvm_pass_fail_permitted") is not False:
        reasons.append("REFUSED_FVM_PASS_FAIL_ON_GUESSED_VX264_PARAMETERS")

    # Enforce ASTRA-R02-01: ZERO raw_ct_cache_* keys anywhere on public disclosed_facts_only or claim_record
    disclosed = case_record.get("disclosed_facts_only")
    if not isinstance(disclosed, Mapping):
        reasons.append("MISSING_DISCLOSED_FACTS_ONLY_BLOCK")
    else:
        for leaked_key in _collect_keys_with_prefix(disclosed, "raw_ct_cache"):
            reasons.append(f"EXCLUDED_CACHE_FIELD_LEAKED_TO_PUBLIC_DISCLOSED_FACTS:{leaked_key}")
        ct_rec = disclosed.get("clinicaltrials_gov_record")
        if not isinstance(ct_rec, Mapping):
            reasons.append("MISSING_CLINICALTRIALS_GOV_RECORD_BLOCK")
        else:
            if ct_rec.get("registry_evidence_conflict_detected") is not False:
                reasons.append("CONFLICTING_REGISTRY_EVIDENCE:CONFLICT_FLAG_NOT_FALSE")
            o1_status = ct_rec.get("ceg_o1_results_status")
            if o1_status != "zero_posted_results_stated":
                reasons.append(f"CONFLICTING_REGISTRY_EVIDENCE:CEG_O1_RESULTS_STATUS:{o1_status!r}")
            o1_cnt = ct_rec.get("ceg_o1_posted_numerical_results_count")
            if isinstance(o1_cnt, bool) or o1_cnt != 0:
                reasons.append(f"CONFLICTING_REGISTRY_EVIDENCE:CEG_O1_POSTED_COUNT:{o1_cnt!r}")
            snap_date = str(ct_rec.get("ceg_registry_snapshot_date") or "").strip()
            if not re.fullmatch(r"\d{4}-\d{2}-\d{2}", snap_date):
                reasons.append("MISSING_OR_INVALID_CEG_REGISTRY_SNAPSHOT_DATE")
            else:
                claim_rec = case_record.get("claim_record")
                if isinstance(claim_rec, Mapping):
                    stmt = str(claim_rec.get("claim_statement") or "")
                    if snap_date not in stmt:
                        reasons.append("PROSE_DRIFT_VS_CHECKED_SOURCE_PREDICATE:SNAPSHOT_DATE_MISSING_IN_CLAIM")
                    enr = ct_rec.get("enrolled_n")
                    if isinstance(enr, int) and not isinstance(enr, bool) and f"n={enr}" not in stmt:
                        reasons.append("PROSE_DRIFT_VS_CHECKED_SOURCE_PREDICATE:ENROLLMENT_MISSING_IN_CLAIM")
                    ov_status = str(ct_rec.get("overall_status") or "").strip()
                    if not ov_status or ov_status not in stmt:
                        reasons.append("PROSE_DRIFT_VS_CHECKED_SOURCE_PREDICATE:REGISTRY_STATUS_MISSING_IN_CLAIM")
        ep_met = disclosed.get("day90_primary_c_peptide_endpoint_met")
        ep_status = disclosed.get("ceg_o2_day90_endpoint_status")
        if ep_met is not False:
            reasons.append(f"CONFLICTING_REGISTRY_EVIDENCE:DAY90_ENDPOINT_FLAG_NOT_FALSE:{ep_met!r}")
        if ep_status != "day90_endpoint_not_met_stated":
            reasons.append(f"CONFLICTING_REGISTRY_EVIDENCE:CEG_O2_ENDPOINT_STATUS:{ep_status!r}")
        eff_sum = normalize_hyphens(str(disclosed.get("disclosed_efficacy_summary") or "")).lower()
        if "did not meet" not in eff_sum:
            reasons.append("PROSE_DRIFT_VS_CHECKED_SOURCE_PREDICATE:DISCLOSED_EFFICACY_SUMMARY_DRIFT")
        claim_rec_e = case_record.get("claim_record")
        if isinstance(claim_rec_e, Mapping):
            cf_c3 = ((claim_rec_e.get("inputs") or {}).get("consumed_fields")) or {}
            obs_c3 = ((claim_rec_e.get("evidence_payload") or {}).get("observed_metrics")) or {}
            if cf_c3.get("day90_primary_c_peptide_endpoint_met") is not ep_met:
                reasons.append("CONSUMED_FIELD_DRIFT:DAY90_ENDPOINT_MET_CONFLICTS_WITH_DISCLOSED_FACTS")
            if obs_c3.get("day90_primary_c_peptide_endpoint_met") is not ep_met:
                reasons.append("OBSERVED_METRIC_DRIFT:DAY90_ENDPOINT_MET_CONFLICTS_WITH_DISCLOSED_FACTS")
            ov_st = str((disclosed.get("clinicaltrials_gov_record") or {}).get("overall_status") or "").strip()
            if cf_c3.get("registry_status") != ov_st:
                reasons.append("CONSUMED_FIELD_DRIFT:REGISTRY_STATUS_CONFLICTS_WITH_DISCLOSED_FACTS")
            if obs_c3.get("registry_status") != ov_st:
                reasons.append("OBSERVED_METRIC_DRIFT:REGISTRY_STATUS_CONFLICTS_WITH_DISCLOSED_FACTS")
            stmt_l = normalize_hyphens(str(claim_rec_e.get("claim_statement") or "")).lower()
            if "missed its day-90" not in stmt_l and "did not meet" not in stmt_l:
                reasons.append("PROSE_DRIFT_VS_CHECKED_SOURCE_PREDICATE:CLAIM_STATEMENT_MISSING_DAY90_MISS")

    claim_rec_top = case_record.get("claim_record")
    if isinstance(claim_rec_top, Mapping):
        for leaked_key in _collect_keys_with_prefix(claim_rec_top, "raw_ct_cache"):
            reasons.append(f"EXCLUDED_CACHE_FIELD_LEAKED_TO_PUBLIC_CLAIM:{leaked_key}")

    # Enforce ASTRA-R01-16 on optional private local raw CT.gov corroboration when present on disk
    priv_block = case_record.get("private_local_corroboration_not_in_public_bundle")
    if isinstance(priv_block, Mapping):
        raw_corrob = priv_block.get("raw_ct_cache_corroboration")
        if isinstance(raw_corrob, Mapping) and raw_corrob.get("raw_ct_cache_present_on_local_disk") is True:
            raw_hr = raw_corrob.get("raw_ct_cache_has_results")
            if raw_hr is True:
                reasons.append("CONFLICTING_REGISTRY_EVIDENCE:RAW_CT_HAS_RESULTS_TRUE")
            raw_rs = raw_corrob.get("raw_ct_cache_results_field_status")
            if raw_rs == "results_section_present_nonempty":
                reasons.append("CONFLICTING_REGISTRY_EVIDENCE:RAW_CT_RESULTS_SECTION_NONEMPTY")
            elif raw_rs not in ("results_section_absent", "results_section_present_empty"):
                reasons.append(f"CONFLICTING_REGISTRY_EVIDENCE:UNEXPECTED_RAW_RESULTS_STATUS:{raw_rs!r}")
            raw_obs = raw_corrob.get("raw_ct_cache_observed_results_count")
            if raw_rs == "results_section_absent" and raw_obs is not None:
                reasons.append("REFUSED_CONFLATING_ABSENT_RAW_RESULTS_SECTION_WITH_ZERO")

    exp_block = case_record.get("prior_repo_exposure")
    if isinstance(exp_block, Mapping):
        if "stage1_scan_total_repo_file_hits" in exp_block:
            reasons.append("EXCLUDED_FULL_TREE_HIT_COUNT_LEAKED_TO_PUBLIC_EXPOSURE")
        hits = exp_block.get("public_bundle_scan_file_hits")
        audit_note = str(exp_block.get("fitting_influence_audit_note") or "")
        if isinstance(hits, int) and not isinstance(hits, bool) and f"{hits} public-bundle file hits" not in audit_note:
            reasons.append("PROSE_DRIFT_VS_CHECKED_SOURCE_PREDICATE:PUBLIC_HITS_DRIFT_IN_AUDIT_NOTE")

    params = case_record.get("undisclosed_engineering_parameters")
    if not isinstance(params, Mapping):
        reasons.append("MISSING_UNDISCLOSED_ENGINEERING_PARAMETERS_TABLE")
    else:
        for pname in VX264_REQUIRED_UNDISCLOSED_PARAMETERS:
            pobj = params.get(pname)
            if not isinstance(pobj, Mapping):
                reasons.append(f"MISSING_TYPED_PARAMETER:{pname}")
                continue
            mr = pobj.get("missingness_reason")
            if mr not in cs.VALID_MISSINGNESS_REASONS:
                reasons.append(f"INVALID_MISSINGNESS_REASON:{pname}:{mr!r}")
            if pobj.get("value") is not None:
                reasons.append(f"REFUSED_GUESSED_VX264_PARAMETER_VALUE:{pname}")
            if pobj.get("guessed_value_permitted") is not False:
                reasons.append(f"REFUSED_GUESSED_VALUE_PERMITTED_FLAG:{pname}")
            if pobj.get("fvm_replay_input_permitted") is not False:
                reasons.append(f"REFUSED_FVM_REPLAY_INPUT_PERMITTED:{pname}")
            if (
                mr == "confirmed_proprietary"
                and pobj.get("explicit_sponsor_proprietary_attestation") is not True
            ):
                reasons.append(f"REFUSED_INFERRING_PROPRIETARY_FROM_ABSENCE:{pname}")

    return {"valid": len(reasons) == 0, "refusal_reasons": reasons}


def validate_stage6_public_bundle_allowlist(
    bundle_or_cases: Mapping[str, Any],
    public_allowlist: Set[str],
) -> Dict[str, Any]:
    """Fail-closed verifier enforcing ASTRA-R01-01, ASTRA-R02-01, and ASTRA-R02-03 across Stage 6:
    1) 100% of every public claim_record's inputs.raw_source_digests keys and source_receipt_path
       must be verified members of the live public-bundle allowlist.
    2) Every provenance node must carry source_path in both public_allowlist and raw_source_digests,
       matching source_sha256, node_id == f'src:{source_path}', and zero forbidden private keys
       anywhere inside claim_record.
    3) Zero excluded files may be labeled public_bundle_included=True or
       redistribution_scope='public_bundle_included'.
    4) Every source_records[*].local_files, prior_repo_exposure.verified_code_and_protocol_locators,
       and prior_repo_exposure.public_bundle_matching_files entry must remain strictly inside the
       public allowlist; zero raw_ct_cache_* or stage1_scan_total_repo_file_hits keys may appear
       in public claim_record or public exposure/disclosed blocks.
    5) All non-public corroboration files must be segregated inside
       private_local_corroboration_not_in_public_bundle with public_bundle_included=False and no
       private file SHA-256 digests leaked into public claim_record.
    """
    reasons: List[str] = []
    if "worked_cases" in bundle_or_cases and isinstance(bundle_or_cases["worked_cases"], list):
        cases: Sequence[Mapping[str, Any]] = bundle_or_cases["worked_cases"]
    elif "case_id" in bundle_or_cases:
        cases = [bundle_or_cases]
    else:
        return {
            "valid": False,
            "refusal_reasons": ["INVALID_STAGE6_BUNDLE_OR_CASE_INPUT"],
            "public_claim_digest_paths_checked": 0,
            "public_allowlist_size": len(public_allowlist),
        }

    forbidden_priv_keys = set(getattr(cs, "PROVENANCE_FORBIDDEN_PRIVATE_KEYS", ()))
    total_checked = 0
    for case in cases:
        cid = str(case.get("case_id") or "<unknown>")
        claim = case.get("claim_record")
        if not isinstance(claim, Mapping):
            reasons.append(f"MISSING_CLAIM_RECORD:{cid}")
            continue

        # 1. Public claim raw_source_digests must be 100% inside public_allowlist
        raw_digests = ((claim.get("inputs") or {}).get("raw_source_digests"))
        if not isinstance(raw_digests, Mapping) or len(raw_digests) == 0:
            reasons.append(f"EMPTY_CLAIM_RAW_SOURCE_DIGESTS:{cid}")
        else:
            for rel_path in raw_digests.keys():
                total_checked += 1
                if rel_path not in public_allowlist:
                    reasons.append(f"PUBLIC_ALLOWLIST_VIOLATION_IN_CLAIM_DIGESTS:{cid}:{rel_path}")

        ev_payload = claim.get("evidence_payload") or {}
        receipt_path = ev_payload.get("source_receipt_path")
        if not isinstance(receipt_path, str) or receipt_path not in public_allowlist:
            reasons.append(f"PUBLIC_ALLOWLIST_VIOLATION_IN_SOURCE_RECEIPT:{cid}:{receipt_path!r}")

        # 1b. Zero raw_ct_cache_* or stage1_scan_total_repo_file_hits or forbidden private keys in claim_record
        for leaked_k in _collect_keys_with_prefix(claim, "raw_ct_cache"):
            reasons.append(f"EXCLUDED_CACHE_KEY_IN_PUBLIC_CLAIM:{cid}:{leaked_k}")
        for leaked_k in _collect_keys_with_prefix(claim, "stage1_scan_total_repo_file_hits"):
            reasons.append(f"EXCLUDED_FULL_TREE_HIT_KEY_IN_PUBLIC_CLAIM:{cid}:{leaked_k}")
        for priv_k in _collect_forbidden_keys(claim, forbidden_priv_keys):
            reasons.append(f"FORBIDDEN_PRIVATE_KEY_IN_PUBLIC_CLAIM:{cid}:{priv_k}")

        # 2. Public claim provenance nodes must bind strictly to allowlisted public raw_source_digests
        prov_nodes = ((claim.get("provenance") or {}).get("nodes")) or []
        if not prov_nodes:
            reasons.append(f"EMPTY_PROVENANCE_NODES:{cid}")
        for node in prov_nodes:
            if not isinstance(node, Mapping):
                continue
            nid = str(node.get("node_id") or "")
            for tok in _FORBIDDEN_PRIVATE_PROVENANCE_TOKENS:
                if tok in nid:
                    reasons.append(f"FORBIDDEN_PRIVATE_PROVENANCE_NODE:{cid}:{nid}")
            spath = node.get("source_path")
            ssha = node.get("source_sha256")
            if not isinstance(spath, str) or spath not in public_allowlist:
                reasons.append(f"PROVENANCE_NODE_SOURCE_PATH_NOT_IN_ALLOWLIST:{cid}:{nid}:{spath!r}")
            elif isinstance(raw_digests, Mapping):
                if spath not in raw_digests:
                    reasons.append(f"PROVENANCE_NODE_SOURCE_PATH_NOT_IN_RAW_DIGESTS:{cid}:{spath}")
                elif ssha != raw_digests.get(spath):
                    reasons.append(f"PROVENANCE_NODE_SHA_MISMATCH:{cid}:{spath}")
                if nid != f"src:{spath}":
                    reasons.append(f"PROVENANCE_NODE_ID_PATH_MISMATCH:{cid}:{nid}:{spath}")

        # 3. source_records[*].local_files must accurately reflect allowlist membership & exclude non-public files
        for srec in case.get("source_records") or []:
            if not isinstance(srec, Mapping):
                continue
            for lf in srec.get("local_files") or []:
                if not isinstance(lf, Mapping):
                    continue
                lpath = str(lf.get("path") or "")
                in_pub = lpath in public_allowlist
                declared_pub = lf.get("public_bundle_included")
                declared_scope = lf.get("redistribution_scope")
                if declared_pub is not in_pub:
                    if not in_pub and declared_pub is True:
                        reasons.append(f"MISLABELED_EXCLUDED_FILE_AS_PUBLIC_BUNDLE_INCLUDED:{cid}:{lpath}")
                    else:
                        reasons.append(f"INCONSISTENT_PUBLIC_BUNDLE_INCLUDED_FLAG:{cid}:{lpath}")
                expected_scope = (
                    "public_bundle_included"
                    if in_pub
                    else "local_audit_cache_only_excluded_from_public_bundle"
                )
                if declared_scope != expected_scope:
                    if not in_pub and declared_scope == "public_bundle_included":
                        reasons.append(f"MISLABELED_EXCLUDED_FILE_AS_PUBLIC_BUNDLE_INCLUDED:{cid}:{lpath}")
                    else:
                        reasons.append(f"INCONSISTENT_REDISTRIBUTION_SCOPE:{cid}:{lpath}:{declared_scope!r}")
                if not in_pub:
                    reasons.append(f"EXCLUDED_FILE_NOT_SEGREGATED_FROM_PUBLIC_SOURCE_RECORDS:{cid}:{lpath}")

        # 4. prior_repo_exposure locators and public_bundle_matching_files must be 100% public
        exp = case.get("prior_repo_exposure") or {}
        if "stage1_scan_total_repo_file_hits" in exp:
            reasons.append(f"EXCLUDED_FULL_TREE_HIT_KEY_IN_PUBLIC_EXPOSURE:{cid}")
        for loc in exp.get("verified_code_and_protocol_locators") or []:
            if not isinstance(loc, Mapping):
                continue
            lpath = str(loc.get("path") or "")
            if lpath not in public_allowlist:
                reasons.append(f"EXCLUDED_FILE_IN_PUBLIC_EXPOSURE_LOCATORS:{cid}:{lpath}")
            if loc.get("public_bundle_included") is not True:
                reasons.append(f"MISSING_PUBLIC_BUNDLE_FLAG_IN_EXPOSURE_LOCATOR:{cid}:{lpath}")
        match_files = exp.get("public_bundle_matching_files")
        pub_hits = exp.get("public_bundle_scan_file_hits")
        if not isinstance(match_files, list) or isinstance(pub_hits, bool) or not isinstance(pub_hits, int):
            reasons.append(f"MISSING_PUBLIC_BUNDLE_EXPOSURE_COUNT_OR_LIST:{cid}")
        else:
            if len(match_files) != pub_hits:
                reasons.append(f"PUBLIC_EXPOSURE_COUNT_MISMATCH:{cid}:{pub_hits}!={len(match_files)}")
            for mpath in match_files:
                if str(mpath) not in public_allowlist:
                    reasons.append(f"EXCLUDED_FILE_IN_PUBLIC_EXPOSURE_MATCHES:{cid}:{mpath}")

        # 5. private_local_corroboration_not_in_public_bundle must segregate excluded files cleanly
        priv_block = case.get("private_local_corroboration_not_in_public_bundle")
        if not isinstance(priv_block, Mapping):
            reasons.append(f"MISSING_PRIVATE_LOCAL_CORROBORATION_BLOCK:{cid}")
        else:
            if priv_block.get("excluded_from_public_bundle") is not True:
                reasons.append(f"PRIVATE_CORROBORATION_MISSING_EXCLUDED_FLAG:{cid}")
            if priv_block.get("required_for_public_reproducibility") is not False:
                reasons.append(f"PRIVATE_CORROBORATION_MUST_NOT_BE_REQUIRED_FOR_PUBLIC_REPRO:{cid}")
            claim_serialized = json.dumps(claim, sort_keys=True, ensure_ascii=False)
            for pf in priv_block.get("files") or []:
                if not isinstance(pf, Mapping):
                    continue
                ppath = str(pf.get("path") or "")
                in_pub = ppath in public_allowlist
                if pf.get("public_bundle_included") is not in_pub:
                    reasons.append(f"PRIVATE_CORROBORATION_ALLOWLIST_FLAG_MISMATCH:{cid}:{ppath}")
                if in_pub:
                    reasons.append(f"PUBLIC_FILE_MISPLACED_IN_PRIVATE_CORROBORATION:{cid}:{ppath}")
                if pf.get("redistribution_scope") != "local_audit_cache_only_excluded_from_public_bundle":
                    reasons.append(f"PRIVATE_CORROBORATION_BAD_SCOPE:{cid}:{ppath}")
                if "sha256" in pf:
                    reasons.append(f"PRIVATE_FILE_SHA256_EXPOSED_IN_CORROBORATION:{cid}:{ppath}")
                if isinstance(raw_digests, Mapping) and ppath in raw_digests:
                    reasons.append(f"PRIVATE_FILE_LEAKED_INTO_CLAIM_DIGESTS:{cid}:{ppath}")
                if ppath and ppath in claim_serialized:
                    reasons.append(f"PRIVATE_FILE_PATH_LEAKED_INTO_PUBLIC_CLAIM:{cid}:{ppath}")

    return {
        "valid": len(reasons) == 0,
        "refusal_reasons": reasons,
        "public_claim_digest_paths_checked": total_checked,
        "public_allowlist_size": len(public_allowlist),
    }


def validate_worked_case_fact_coherence(case_record: Mapping[str, Any]) -> Dict[str, Any]:
    """Reconcile cohort identity (ASTRA-R02-11), strict boolean disqualifiers (ASTRA-R02-08),
    and typed numerators/denominators/fractions/eligibility across case & claim (ASTRA-R02-09)."""
    reasons: List[str] = []
    cid = str(case_record.get("case_id") or "<unknown>")

    adj_in = case_record.get("adjudication_input")
    adj = case_record.get("adjudication")
    claim = case_record.get("claim_record")
    if not isinstance(adj_in, Mapping) or not isinstance(adj, Mapping) or not isinstance(claim, Mapping):
        return {"valid": False, "refusal_reasons": [f"MISSING_CORE_CASE_BLOCKS:{cid}"]}

    # 1. Strict boolean disqualifier check (ASTRA-R02-08 alignment)
    for bkey in _REQUIRED_SIX_DISQUALIFIER_BOOLS:
        if not isinstance(adj_in.get(bkey), bool):
            reasons.append(f"NON_BOOL_DISQUALIFIER_IN_ADJUDICATION_INPUT:{cid}:{bkey}:{adj_in.get(bkey)!r}")
    for extra_bkey in ("cohort_overlap_checked", "known_before_outcome", "independent_blind_adjudication_verified"):
        if not isinstance(adj_in.get(extra_bkey), bool):
            reasons.append(f"NON_BOOL_GATE_FLAG_IN_ADJUDICATION_INPUT:{cid}:{extra_bkey}:{adj_in.get(extra_bkey)!r}")

    # 2. Canonical cohort_id consistency & absence of MISSING_COHORT_IDENTITY_UNSCORED (ASTRA-R02-11)
    expected_cohort = str(case_record.get("cohort_id") or "").strip()
    if not expected_cohort:
        reasons.append(f"MISSING_CASE_COHORT_ID:{cid}")
    else:
        consumed = (claim.get("inputs") or {}).get("consumed_fields") or {}
        obs = (claim.get("evidence_payload") or {}).get("observed_metrics") or {}
        subj = claim.get("subject") or {}
        cohort_checks = (
            ("worked_case.linked_cohort_id", case_record.get("linked_cohort_id")),
            ("adjudication_input.cohort_id", adj_in.get("cohort_id")),
            ("adjudication_input.linked_cohort_id", adj_in.get("linked_cohort_id")),
            ("adjudication.cohort_id", adj.get("cohort_id")),
            ("adjudication.linked_cohort_id", adj.get("linked_cohort_id")),
            ("claim.subject.cohort_id", subj.get("cohort_id")),
            ("claim.inputs.consumed_fields.canonical_cohort_id", consumed.get("canonical_cohort_id")),
            ("claim.evidence_payload.observed_metrics.canonical_cohort_id", obs.get("canonical_cohort_id")),
        )
        for label, val in cohort_checks:
            if str(val or "").strip() != expected_cohort:
                reasons.append(f"COHORT_ID_MISMATCH:{cid}:{label}={val!r}!={expected_cohort!r}")

    recomputed_adj = cs.adjudicate_retrospective_evidence_record(adj_in)
    if "MISSING_COHORT_IDENTITY_UNSCORED" in recomputed_adj["all_classifications"]:
        reasons.append(f"FALSE_MISSING_COHORT_IDENTITY_UNSCORED:{cid}")
    if "MISSING_COHORT_IDENTITY_UNSCORED" in (adj.get("all_classifications") or []):
        reasons.append(f"STORED_FALSE_MISSING_COHORT_IDENTITY_UNSCORED:{cid}")
    if adj.get("classification") != recomputed_adj["classification"]:
        reasons.append(f"ADJUDICATION_CLASSIFICATION_DRIFT:{cid}")
    if list(adj.get("all_classifications") or []) != list(recomputed_adj["all_classifications"]):
        reasons.append(f"ADJUDICATION_ALL_CLASSIFICATIONS_DRIFT:{cid}")
    if adj.get("independent_win_permitted") is not recomputed_adj["independent_win_permitted"]:
        reasons.append(f"ADJUDICATION_INDEPENDENT_WIN_DRIFT:{cid}")

    sec_adj = case_record.get("secondary_report_linkage_adjudication")
    if isinstance(sec_adj, Mapping):
        if "MISSING_COHORT_IDENTITY_UNSCORED" in (sec_adj.get("all_classifications") or []):
            reasons.append(f"SECONDARY_FALSE_MISSING_COHORT_IDENTITY_UNSCORED:{cid}")
        if str(sec_adj.get("cohort_id") or "").strip() != expected_cohort:
            reasons.append(f"SECONDARY_COHORT_ID_MISMATCH:{cid}")

    # 3. Cross-surface eligibility & exposure coherence (ASTRA-R02-09 alignment)
    obs = (claim.get("evidence_payload") or {}).get("observed_metrics") or {}
    consumed = (claim.get("inputs") or {}).get("consumed_fields") or {}
    exp_block = case_record.get("prior_repo_exposure") or {}
    if case_record.get("independent_win_permitted") is not recomputed_adj["independent_win_permitted"]:
        reasons.append(f"CASE_INDEPENDENT_WIN_DISAGREES_WITH_ADJUDICATION:{cid}")
    if obs.get("independent_win_permitted") is not recomputed_adj["independent_win_permitted"]:
        reasons.append(f"CLAIM_OBSERVED_INDEPENDENT_WIN_DISAGREES_WITH_ADJUDICATION:{cid}")
    if consumed.get("independent_win_permitted") is not recomputed_adj["independent_win_permitted"]:
        reasons.append(f"CLAIM_CONSUMED_INDEPENDENT_WIN_DISAGREES_WITH_ADJUDICATION:{cid}")
    if obs.get("quantitative_replay_eligible") is not bool(case_record.get("quantitative_replay_eligible")):
        reasons.append(f"CLAIM_OBSERVED_QUANTITATIVE_ELIGIBLE_MISMATCH:{cid}")
    if consumed.get("quantitative_replay_eligible") is not bool(case_record.get("quantitative_replay_eligible")):
        reasons.append(f"CLAIM_CONSUMED_QUANTITATIVE_ELIGIBLE_MISMATCH:{cid}")
    if bool(case_record.get("quantitative_replay_eligible")) and not recomputed_adj["independent_win_permitted"]:
        reasons.append(f"QUANTITATIVE_REPLAY_ELIGIBLE_CONTRADICTS_ADJUDICATION:{cid}")
    if obs.get("prior_repo_exposed") is not bool(exp_block.get("exposed_in_repo")):
        reasons.append(f"PRIOR_EXPOSURE_FLAG_MISMATCH_OBSERVED:{cid}")
    if consumed.get("prior_repo_exposed") is not bool(exp_block.get("exposed_in_repo")):
        reasons.append(f"PRIOR_EXPOSURE_FLAG_MISMATCH_CONSUMED:{cid}")
    if obs.get("public_bundle_scan_file_hits") != exp_block.get("public_bundle_scan_file_hits"):
        reasons.append(f"PUBLIC_EXPOSURE_HITS_MISMATCH_OBSERVED:{cid}")
    if consumed.get("public_bundle_scan_file_hits") != exp_block.get("public_bundle_scan_file_hits"):
        reasons.append(f"PUBLIC_EXPOSURE_HITS_MISMATCH_CONSUMED:{cid}")
    if consumed.get("public_bundle_scannable_files_checked") != exp_block.get("public_bundle_scannable_files_checked"):
        reasons.append(f"PUBLIC_EXPOSURE_SCANNABLE_DENOM_MISMATCH_CONSUMED:{cid}")
    if consumed.get("public_bundle_allowlist_file_count") != exp_block.get("public_bundle_allowlist_file_count"):
        reasons.append(f"PUBLIC_EXPOSURE_ALLOWLIST_DENOM_MISMATCH_CONSUMED:{cid}")

    # 3b. Case-specific source-bound consumed_fields coherence (ASTRA-R05-02)
    if cid == "CASE-01-BETAO2-BETAAIR-NCT02064309":
        src_recs_c1 = case_record.get("source_records") or []
        src_pmid_c1 = str((src_recs_c1[0] if src_recs_c1 and isinstance(src_recs_c1[0], Mapping) else {}).get("pmid") or "").strip()
        if not src_pmid_c1 or consumed.get("pmid") != src_pmid_c1:
            reasons.append(f"CONSUMED_FIELD_DRIFT:{cid}:pmid={consumed.get('pmid')!r}!=source={src_pmid_c1!r}")
        clin_c1 = (case_record.get("separated_endpoints") or {}).get("clinical_plasma_c_peptide") or {}
        narr_short_c1 = str(clin_c1.get("narrative_c_peptide_window_short") or "").strip()
        narr_cf_c1 = str(consumed.get("narrative_c_peptide_window") or "").strip()
        if not narr_short_c1 or not narr_cf_c1.startswith(narr_short_c1):
            reasons.append(f"CONSUMED_FIELD_DRIFT:{cid}:narrative_c_peptide_window={narr_cf_c1!r}")
        fig2a_short_c1 = str(clin_c1.get("figure2a_legend_c_peptide_window_short") or "").strip()
        fig2a_cf_c1 = str(consumed.get("figure2a_legend_fasting_c_peptide_window") or "").strip()
        if not fig2a_cf_c1 or not fig2a_short_c1.startswith(fig2a_cf_c1):
            reasons.append(f"CONSUMED_FIELD_DRIFT:{cid}:figure2a_legend_fasting_c_peptide_window={fig2a_cf_c1!r}")
    elif cid == "CASE-02-VIACYTE-PECDIRECT-VC02-NCT03163511":
        psg_c2 = case_record.get("product_substitution_guard") or {}
        if consumed.get("evaluated_product_code") != psg_c2.get("evaluated_product_code"):
            reasons.append(f"CONSUMED_FIELD_DRIFT:{cid}:evaluated_product_code")
        if consumed.get("systemic_immunosuppression_required") is not psg_c2.get("systemic_immunosuppression_required"):
            reasons.append(f"CONSUMED_FIELD_DRIFT:{cid}:systemic_immunosuppression_required")
    elif cid == "CASE-03-VERTEX-VX264-NCT05791201":
        df_c3 = case_record.get("disclosed_facts_only") or {}
        ct_c3 = df_c3.get("clinicaltrials_gov_record") or {}
        if consumed.get("registry_status") != ct_c3.get("overall_status"):
            reasons.append(f"CONSUMED_FIELD_DRIFT:{cid}:registry_status")
        if consumed.get("day90_primary_c_peptide_endpoint_met") is not df_c3.get("day90_primary_c_peptide_endpoint_met"):
            reasons.append(f"CONSUMED_FIELD_DRIFT:{cid}:day90_primary_c_peptide_endpoint_met")

    # 4. Typed numerator / denominator / formatted-fraction reconciliation (ASTRA-R02-09)
    fraction_specs: Tuple[Tuple[str, str, str], ...] = (
        ("participants_fbr_count", "participants_total_n", "participants_fbr_fraction"),
        ("participants_slab_glucose_responsive_count", "participants_total_n", "participants_slab_glucose_responsive_fraction"),
        ("participants_slab_gpais_responsive_count", "participants_total_n", "participants_slab_gpais_responsive_fraction"),
        ("participants_amyloid_count", "participants_total_n", "participants_amyloid_fraction"),
        ("participants_stimulated_c_peptide_count", "participants_total_n", "participants_stimulated_c_peptide_fraction"),
        ("participants_sentinel_histology_count", "participants_total_n", "participants_sentinel_histology_fraction"),
        ("participants_sentinel_histology_count", "participants_total_n", "participants_any_sentinel_histology_fraction"),
        ("undisclosed_engineering_parameters_count", "undisclosed_engineering_parameters_total", "undisclosed_engineering_parameters_fraction"),
    )
    for num_k, den_k, frac_k in fraction_specs:
        for block_name, blk in (("observed_metrics", obs), ("consumed_fields", consumed)):
            if frac_k not in blk:
                continue
            num_v = blk.get(num_k)
            den_v = blk.get(den_k)
            frac_v = blk.get(frac_k)
            if (
                isinstance(num_v, bool)
                or not isinstance(num_v, int)
                or isinstance(den_v, bool)
                or not isinstance(den_v, int)
                or den_v <= 0
                or num_v < 0
                or num_v > den_v
            ):
                reasons.append(f"INVALID_TYPED_NUM_DEN:{cid}:{block_name}:{num_k}={num_v!r}/{den_k}={den_v!r}")
                continue
            expected_frac = f"{num_v}/{den_v}"
            if frac_v != expected_frac:
                reasons.append(
                    f"FORMATTED_FRACTION_MISMATCH:{cid}:{block_name}:{frac_k}={frac_v!r}!={expected_frac!r}"
                )

    return {"valid": len(reasons) == 0, "refusal_reasons": reasons}


def validate_no_prior_exposure_independent_win(case_record: Mapping[str, Any]) -> Dict[str, Any]:
    """Refuse awarding an independent out-of-sample win for any case with prior repo exposure."""
    reasons: List[str] = []
    exp = case_record.get("prior_repo_exposure")
    exposed = bool(isinstance(exp, Mapping) and exp.get("exposed_in_repo") is True)
    adj = case_record.get("adjudication")
    adj_win = bool(isinstance(adj, Mapping) and adj.get("independent_win_permitted") is True)

    if exposed and (
        case_record.get("independent_win_permitted") is True
        or case_record.get("quantitative_replay_eligible") is True
        or adj_win
    ):
        reasons.append("REFUSED_INDEPENDENT_WIN_FOR_PRIOR_EXPOSED_CASE")

    if case_record.get("live_odds_delta_pp") != 0.0 or isinstance(case_record.get("live_odds_delta_pp"), bool):
        reasons.append("ODDS_ISOLATION_VIOLATION_IN_CASE_RECORD")
    if case_record.get("release_authorizing") is not False:
        reasons.append("RELEASE_AUTHORIZING_MUST_BE_FALSE")
    if case_record.get("gpu_spend_usd") != 0.0 or isinstance(case_record.get("gpu_spend_usd"), bool):
        reasons.append("GPU_SPEND_MUST_BE_ZERO")

    return {"valid": len(reasons) == 0, "refusal_reasons": reasons}


def validate_prospective_precommitment_entry(entry: Mapping[str, Any]) -> Dict[str, Any]:
    """Validate a prospective lane pre-commitment record against Astra §2.7 fail-closed."""
    Draft202012Validator.check_schema(PROSPECTIVE_PRECOMMITMENT_JSON_SCHEMA_V1)
    validator = Draft202012Validator(PROSPECTIVE_PRECOMMITMENT_JSON_SCHEMA_V1)
    errors = [err.message for err in validator.iter_errors(entry)]
    if isinstance(entry, Mapping):
        if entry.get("registered_before_outcome_access") is not True:
            errors.append("REFUSED_POST_OUTCOME_PROSPECTIVE_REGISTRATION")
        if entry.get("named_company_failure_leaderboard_prohibited") is not True:
            errors.append("REFUSED_NAMED_COMPANY_FAILURE_LEADERBOARD")
        ts_ref = str(entry.get("rfc3161_timestamp_token_ref") or "").strip()
        if not ts_ref or ts_ref.lower() in ("none", "tbd", "self-signed-local-clock"):
            errors.append("REFUSED_MISSING_INDEPENDENT_RFC3161_TIMESTAMP")
    return {"valid": len(errors) == 0, "errors": errors}


def compute_eligibility_summary(worked_cases: Sequence[Mapping[str, Any]]) -> Dict[str, Any]:
    """Dynamically compute exact Stage 6 eligibility accounting and mandatory Astra banner."""
    eligible_quantitative_replays = 0
    ineligible_count = 0
    in_sample_regression_only_count = 0
    prior_repo_exposed_count = 0
    overlapping_cohort_linked_count = 0
    partial_or_conflicting_missingness_count = 0
    original_misses_logged = 0
    cohort_ids: Set[str] = set()
    source_reports_linked = 0
    case_breakdown: List[Dict[str, Any]] = []

    for c in worked_cases:
        adj = c.get("adjudication") or {}
        all_cls = set(adj.get("all_classifications") or [])
        indep_win = bool(adj.get("independent_win_permitted") is True)
        q_elig = bool(c.get("quantitative_replay_eligible") is True) and indep_win
        elig_status = str(c.get("eligibility_status") or "")

        if q_elig:
            eligible_quantitative_replays += 1
        elif elig_status == "ineligible":
            ineligible_count += 1
        elif elig_status == "in_sample_or_exposed_regression_only":
            in_sample_regression_only_count += 1
        else:
            ineligible_count += 1

        exp = c.get("prior_repo_exposure") or {}
        if exp.get("exposed_in_repo") is True:
            prior_repo_exposed_count += 1
        if "LINKED_OVERLAPPING_COHORT_OR_LONGITUDINAL_REPORT" in all_cls:
            overlapping_cohort_linked_count += 1
        if "INELIGIBLE_PARTIAL_OR_MISSING_RECORD" in all_cls:
            partial_or_conflicting_missingness_count += 1

        misses = c.get("original_misses") or []
        original_misses_logged += len(misses)

        cid = str(c.get("cohort_id") or c.get("linked_cohort_id") or "")
        if cid:
            cohort_ids.add(cid)

        src_recs = c.get("source_records") or []
        source_reports_linked += len(src_recs)

        case_breakdown.append(
            {
                "case_id": c.get("case_id"),
                "cohort_id": cid,
                "linked_cohort_id": str(c.get("linked_cohort_id") or cid),
                "eligibility_status": elig_status,
                "primary_adjudication_classification": adj.get("classification"),
                "all_adjudication_classifications": list(adj.get("all_classifications") or []),
                "quantitative_replay_eligible": q_elig,
                "independent_win_permitted": indep_win,
                "original_misses_count": len(misses),
            }
        )

    banner = (
        MANDATORY_ZERO_REPLAY_BANNER
        if eligible_quantitative_replays == 0
        else f"{eligible_quantitative_replays} eligible quantitative replay(s) adjudicated"
    )

    return {
        "total_worked_cases": len(worked_cases),
        "distinct_cohorts_represented": len(cohort_ids),
        "distinct_cohort_ids": sorted(cohort_ids),
        "source_reports_linked": source_reports_linked,
        "eligible_quantitative_replays": eligible_quantitative_replays,
        "ineligible_count": ineligible_count,
        "in_sample_regression_only_count": in_sample_regression_only_count,
        "total_not_eligible_for_quantitative_replay": len(worked_cases) - eligible_quantitative_replays,
        "prior_repo_exposed_count": prior_repo_exposed_count,
        "overlapping_cohort_linked_count": overlapping_cohort_linked_count,
        "partial_or_conflicting_missingness_count": partial_or_conflicting_missingness_count,
        "original_misses_logged": original_misses_logged,
        "replay_banner": banner,
        "pooled_hit_rate_permitted": False,
        "pooled_hit_rate_value": None,
        "abstentions_silently_dropped": 0,
        "case_eligibility_breakdown": case_breakdown,
    }


# ---------------------------------------------------------------------------
# CASE BUILDERS (Live Read-Only Verification from Local OpenIslet Disk)
# ---------------------------------------------------------------------------


def _build_case1_beta_air(
    openislet_root: Path,
    ceg: Mapping[str, Any],
    ceg_studies: Mapping[str, Dict[str, Any]],
    gy_cards: Mapping[str, Dict[str, Any]],
    public_exposure: Mapping[str, Any],
    *,
    public_allowlist: Optional[Set[str]] = None,
    pinned_artifacts: Optional[Set[str]] = None,
    internal_full_tree_exposure: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    if public_allowlist is None or pinned_artifacts is None:
        inv = load_live_public_bundle_inventory(openislet_root)
        public_allowlist = inv["public_allowlist"]
        pinned_artifacts = inv["pinned_artifacts"]

    ext_rel = "data/extracted/29288549.json"
    dos_rel = "data/dossiers/29288549.json"
    ceg_rel = "data/extracted/context_evidence_graph_v1.json"
    gy_rel = "data/graveyard/idea_graveyard_v0.5.json"
    l4_rel = "scripts/run_layer4_tissue_and_metabolic_twin.py"
    l2_rel = "scripts/run_layer2_perturbation_and_regulatory_plane.py"
    dt_rel = "data/protocols/stage0_decision_tree_v1.json"
    w6_rel = "scripts/verify_iip0073_0076_wave.py"

    ext_path = openislet_root / ext_rel
    dos_path = openislet_root / dos_rel
    ext_data = read_json_strict(ext_path)

    if str((ext_data.get("study_metadata") or {}).get("pmid")) != "29288549":
        raise ValueError("Expected PMID 29288549 in data/extracted/29288549.json")

    # Optional local-audit corroboration against excluded dossier (never required in public-only mode!)
    dos_verified_on_disk = dos_path.is_file()
    if dos_verified_on_disk:
        dos_data = read_json_strict(dos_path)
        if str(dos_data.get("pmid")) != "29288549":
            raise ValueError("Expected PMID 29288549 in data/dossiers/29288549.json")

        ft = dos_data.get("fulltext_data_sections") or {}
        res_paras: List[str] = list(ft.get("results_paragraphs") or [])
        meth_paras: List[str] = list(ft.get("methods_paragraphs") or [])
        fig_legs: List[Dict[str, Any]] = list(ft.get("figure_legends") or [])

        if len(res_paras) < 15 or len(fig_legs) < 3 or len(meth_paras) < 11:
            raise ValueError("Unexpected fulltext_data_sections layout in data/dossiers/29288549.json")

        _require_substring(meth_paras[1], "NCT02064309", "29288549 methods_paragraphs[1]")
        _require_substring(meth_paras[1], "180 days", "29288549 methods_paragraphs[1]")
        _require_substring(meth_paras[3], "12 separate alginate slabs", "29288549 methods_paragraphs[3]")
        _require_substring(res_paras[4], "3-6 months", "29288549 results_paragraphs[4]")
        _require_substring(res_paras[5], "3 of 4 patients", "29288549 results_paragraphs[5]")
        _require_substring(res_paras[7], "2-4 weeks", "29288549 results_paragraphs[7]")
        _require_substring(res_paras[7], "0.028-0.093 nmol/L", "29288549 results_paragraphs[7]")
        _require_substring(res_paras[7], "0.06 nmol/L", "29288549 results_paragraphs[7]")
        _require_substring(res_paras[7], "4-5 months", "29288549 results_paragraphs[7]")
        _require_substring(str(fig_legs[1].get("caption") or ""), "up to 8 weeks", "29288549 figure_legends[1]")
        _require_substring(res_paras[11], "15O", "29288549 results_paragraphs[11]")
        _require_substring(res_paras[12], "12 times more islets", "29288549 results_paragraphs[12]")
        _require_substring(res_paras[12], "2 of 4 patients", "29288549 results_paragraphs[12]")
        _require_substring(res_paras[12], "3 of 4", "29288549 results_paragraphs[12]")
        _require_substring(res_paras[14], "amyloid was detected in islets from all patients", "29288549 results_paragraphs[14]")

    # Verify Ring-1 extracted misses directly in public data/extracted/29288549.json
    eff_by_id = {e["effect_id"]: e for e in (ext_data.get("atomic_effects") or [])}
    eff3 = eff_by_id.get("pmid29288549_eff3") or {}
    eff4 = eff_by_id.get("pmid29288549_eff4") or {}
    if eff3.get("treatment_mean") != 8.0 or eff3.get("measurement_unit") != "weeks":
        raise ValueError("Expected pmid29288549_eff3 to record 8.0 weeks from Figure 2A legend")
    if eff4.get("effect_direction") != "Protective_or_Improved":
        raise ValueError("Expected original extraction miss pmid29288549_eff4 effect_direction='Protective_or_Improved'")
    eff3_mean = eff3.get("treatment_mean")
    eff3_unit = str(eff3.get("measurement_unit") or "")
    eff3_domain = str(eff3.get("outcome_domain") or "")
    eff4_dir = str(eff4.get("effect_direction") or "")

    # Verify CEG & Graveyard & Script line locators dynamically in public-bundle files
    if "R1_0112" not in ceg_studies or "M0276" not in ceg_studies or "M0245" not in ceg_studies:
        raise ValueError("Expected CEG studies R1_0112, M0276, M0245 for Beta-O2 βAir")
    ludwig_m0124 = ceg_studies.get("M0124")
    if not ludwig_m0124 or str(ludwig_m0124.get("pmid")) != "24167261":
        raise ValueError("Expected separate CEG record M0124 (Ludwig et al. 2013 PMID:24167261, 10 months)")

    for gid in ("GY-023", "GY-027", "GY-039", "GY-041"):
        if gid not in gy_cards:
            raise ValueError(f"Expected Graveyard card {gid} in idea_graveyard_v0.5.json")

    l4_lines = _find_line_numbers(openislet_root / l4_rel, r"29288549")
    l2_lines = _find_line_numbers(openislet_root / l2_rel, r"29288549")
    dt_lines = _find_line_numbers(openislet_root / dt_rel, r"29288549")
    w6_lines = _find_line_numbers(openislet_root / w6_rel, r"Beta-O2")

    if not l4_lines or not dt_lines or not w6_lines:
        raise ValueError("Failed to verify live script/protocol line locators for βAir")

    public_case1_paths: Tuple[str, ...] = (
        ext_rel,
        ceg_rel,
        gy_rel,
        l4_rel,
        l2_rel,
        dt_rel,
        w6_rel,
    )
    public_digests = build_public_raw_source_digests(
        openislet_root, public_case1_paths, public_allowlist
    )
    ext_sha = public_digests[ext_rel]
    ceg_sha = public_digests[ceg_rel]
    gy_sha = public_digests[gy_rel]
    l4_sha = public_digests[l4_rel]
    l2_sha = public_digests[l2_rel]
    dt_sha = public_digests[dt_rel]
    w6_sha = public_digests[w6_rel]

    ceg_outcomes = ceg.get("outcomes") or {}
    r1_0112_outcome_ids = sorted(k for k in ceg_outcomes.keys() if k.startswith("R1_0112:"))
    o10_qsha = str((ceg_outcomes.get("R1_0112:O10") or {}).get("quote_sha256") or "")
    o15_qsha = str((ceg_outcomes.get("R1_0112:O15") or {}).get("quote_sha256") or "")
    o18_qsha = str((ceg_outcomes.get("R1_0112:O18") or {}).get("quote_sha256") or "")

    pub_exp = _resolve_public_exposure_record(public_exposure, public_allowlist)
    public_hits = pub_exp["public_bundle_file_hits"]
    public_matching_files = pub_exp["public_bundle_matching_files"]
    public_scannable_count = pub_exp["public_bundle_scannable_files_checked"]
    allowlist_count = pub_exp["public_bundle_allowlist_file_count"]

    cohort_n = 4
    devices_total = 5
    fbr_count = 3
    slab_glucose_count = 2
    slab_gpais_count = 3
    amyloid_count = 4
    fbr_fraction = f"{fbr_count}/{cohort_n}"
    slab_glucose_fraction = f"{slab_glucose_count}/{cohort_n}"
    slab_gpais_fraction = f"{slab_gpais_count}/{cohort_n}"
    amyloid_fraction = f"{amyloid_count}/{cohort_n}"

    adjudication_input = {
        "case_id": "CASE-01-BETAO2-BETAAIR-NCT02064309",
        "cohort_id": "NCT02064309",
        "linked_cohort_id": "NCT02064309",
        "cohort_id_resolution": "clinicaltrials_gov_trial_nct_id",
        "cohort_overlap_checked": True,
        "participant_level_overlap_verified": True,
        "is_duplicate_or_overlapping_cohort": False,
        "used_in_rule_or_model_development": True,
        "known_before_outcome": False,
        "conflates_unit_denominator_with_patient_rate": False,
        "cross_product_or_cross_regimen_pooling": False,
        "non_islet_or_wrong_species_context": False,
        "adjudicator_blinded_to_model_verdict": False,
        "independent_blind_adjudication_verified": False,
        "endpoint_status": "conflicting_internal_source_durations",
        "missingness_reason": "conflicting",
        "exposure_unknown": False,
    }
    adjudication = cs.adjudicate_retrospective_evidence_record(adjudication_input)

    separated_endpoints = {
        "clinical_plasma_c_peptide": {
            "endpoint_class": "in_vivo_clinical_plasma_c_peptide",
            "cohort_n_patients": cohort_n,
            "implanted_devices_total": devices_total,
            "participants_denominator_unit": "human_participant",
            "narrative_c_peptide_window_short": "2-4 weeks",
            "figure2a_legend_c_peptide_window_short": "up to 8 weeks fasting",
            "day1_detectable_range_nmol_l": [0.028, 0.093],
            "assay_lloq_nmol_l": 0.003,
            "narrative_detectability_window": {
                "reported_duration": "2-4 weeks posttransplantation",
                "public_bundle_locator": (
                    f"{ceg_rel}::outcomes[R1_0112:O10] (redacted non-OA excerpt summary pointer; "
                    f"published article Carlsson et al. 2018 PMID:29288549 / PMCID:PMC6055594 Results §3.2)"
                ),
                "public_ceg_quote_sha256": o10_qsha,
                "corroboration_boundary_note": (
                    "Full-text narrative '2-4 weeks' and Day-1 '0.028-0.093 nmol/L' come from published "
                    "Carlsson et al. 2018 (PMID:29288549 / PMCID:PMC6055594) and were corroborated locally "
                    "against the excluded local audit cache outside the public bundle (see private_local_corroboration_not_in_public_bundle)."
                ),
                "context": "Main Results narrative summarizing circulating plasma C-peptide persistence across n=4 patients (citing Figure 2A).",
            },
            "figure_legend_fasting_detectability_window": {
                "reported_duration": "up to 8 weeks posttransplantation (fasting plasma C-peptide)",
                "public_bundle_locator": f"{ext_rel}::atomic_effects[pmid29288549_eff3] (verified in 1,036-file public bundle)",
                "context": "Figure 2A legend caption summarizing fasting plasma C-peptide measurability window.",
            },
            "mmtt_follow_up_observations": {
                "month_3_mmtt": "Patient 1 reached peak 0.06 nmol/L; Patients 2-4 undetectable (<0.003 nmol/L) (CEG R1_0112:O11).",
                "month_6_mmtt": "Patient 1 undetectable (<0.003 nmol/L); Patients 2-4 already explanted at 4-5 months per protocol due to no measurable function (CEG R1_0112 follow_up & O11).",
                "metabolic_endpoints": "No statistically significant change in HbA1c (P=0.21, Fig 2B, CEG R1_0112:O12 & 29288549.json:eff1), daily insulin dose (P=0.33, Fig 2C, CEG R1_0112:O19 & eff8), or blinded CGM variability (P=0.24/0.22/0.49, Fig 2D, CEG R1_0112:O13 & eff8); DTSQ satisfaction increased after device removal (P=0.009, Fig 2E, 29288549.json:eff2).",
            },
            "single_duration_selected_by_convenience": False,
            "endpoint_ambiguity_status": "CONFLICTING_INTERNAL_SOURCE_DURATIONS_PRESERVED_UNRESOLVED",
            "population_vs_individual_resolution_note": (
                "Both narrative (2-4 weeks, published PMC6055594 Results corroborated locally) and Figure 2A legend "
                "(up to 8 weeks fasting, directly in public data/extracted/29288549.json:eff3) are preserved side by side; "
                "whether individual patient curves vs cohort mean summaries explain the 2-4 vs 8-week discrepancy "
                "remains unresolved without raw patient-level C-peptide tables."
            ),
        },
        "ex_vivo_intact_device_vs_slab_perifusion": {
            "endpoint_class": "ex_vivo_secretory_dynamics_and_amplitude",
            "section_and_figure_locator": (
                f"Carlsson et al. 2018 §3.3 / Figure 3A-D (PMID:29288549 / PMCID:PMC6055594); "
                f"public bundle {ceg_rel}::outcomes[R1_0112:O15, R1_0112:O20]"
            ),
            "public_ceg_quote_sha256": o15_qsha,
            "assay_protocol": (
                "Oxygenated intact recovered devices incubated in KRBH across glucose and glucose + arginine steps; "
                "then dismantled and individual free-floating alginate slabs per device tested ex vivo (CEG R1_0112:O15, O20; "
                "100 mL vs 10 mL / 12-slab detail from published PMC6055594 corroborated in private local dossier)."
            ),
            "intact_device_findings": (
                "Overall very low insulin secretion response to glucose and slow rise even in responsive devices (Fig 3A-B, CEG R1_0112:O15); "
                "additional GPAIS response observed from only one device (patient 2)."
            ),
            "dismantled_slab_findings": (
                "Individual alginate slabs responded to glucose ex vivo in 2/4 patients and to GPAIS in 3/4 patients (Fig 3C-D, CEG R1_0112:O20)."
            ),
            "participants_slab_glucose_responsive_count": slab_glucose_count,
            "participants_slab_gpais_responsive_count": slab_gpais_count,
            "intact_device_vs_slab_load_ratio": 12,
            "mass_transfer_attenuation_observation": (
                "Total intact-device insulin release was qualitatively similar to individual dismantled alginate slabs "
                "(CEG R1_0112:O20), with published PMC6055594 §3.3 reporting each intact device contained 12x more islets (12 slabs; "
                "corroborated in local excluded dossier)."
            ),
        },
        "explanted_slab_histology_and_survival": {
            "endpoint_class": "explanted_device_and_peridevice_histology",
            "section_and_figure_locator": (
                f"Carlsson et al. 2018 Figures 1 & 3E-J (PMID:29288549 / PMCID:PMC6055594); "
                f"public bundle {ceg_rel}::outcomes[R1_0112:O5-O8, O14, O16-O18] & {ext_rel}::eff4,eff5"
            ),
            "public_ceg_quote_sha256": o18_qsha,
            "carlsson_2018_planned_in_situ_days": 180,
            "carlsson_2018_in_situ_window_short": "3-6 months (4-5 months pts 2-4; 6 months pt 1)",
            "participants_fbr_count": fbr_count,
            "participants_amyloid_count": amyloid_count,
            "carlsson_2018_in_situ_duration_reported": (
                "3-6 months broadly in Abstract/Results; specifically 4-5 months early explant in patients 2-4 "
                "due to no measurable function and 6-month MMTT in patient 1 (plus 6-month post-explant safety follow-up; CEG R1_0112)."
            ),
            "separate_prior_case_report_non_conflation_note": (
                "DO NOT CONFLATE DURATIONS: Carlsson et al. 2018 (PMID:29288549, NCT02064309, n=4 patients, 5 devices) "
                "explanted devices at 3-6 months (4-5 months pts 2-4; 6 months pt 1). The 10-month βAir follow-up "
                "belongs to the SEPARATE earlier single-patient case report Ludwig et al. 2013 (PMID:24167261, "
                "CEG M0124, n=1) and must never be silently merged onto Carlsson et al. 2018."
            ),
            "separate_ludwig_2013_reference": {
                "ceg_id": "M0124",
                "pmid": "24167261",
                "follow_up": str(ludwig_m0124.get("follow_up") or "10 months"),
                "same_cohort_as_nct02064309": False,
            },
            "histology_heterogeneity": (
                "Surviving intact beta-cell-rich islets found in alginate slabs from all 4 patients (CEG R1_0112:O16, Fig 3G), "
                "coexisting with substantial fragmented islets and central necrosis (CEG R1_0112:O17, Fig 3H), "
                "de novo islet amyloid in all 4 patients (almost 20% islet area in 29288549.json:eff5, absent in donor pancreases; CEG R1_0112:O18, Fig 3I-J), "
                "substantial peri-device foreign-body reaction in 3/4 patients (CD45+, CD68+ macrophages, CD3+/CD8+ T cells; CEG R1_0112:O5-O7, Fig 1A-F), "
                "few CD31+ capillaries near the device surface (CEG R1_0112:O8, Fig 1G-H), and absent intra-device PET tracer activity "
                "in patients 1 and 3 prior to explant (CEG R1_0112:O14)."
            ),
        },
    }

    causal_underidentification = {
        "unique_diffusion_parameter_identifiable": False,
        "clinical_diffusion_only_half_time_permitted": False,
        "linear_filters_in_series_commute": True,
        "mathematical_statement": (
            "For linear time-invariant serial compartments with impulse responses h_input, h_secretion, h_transport, "
            "and h_measurement, convolution commutes (h_1 * h_2 = h_2 * h_1; transfer function product "
            "H_total(s) = H_input(s) * H_secretion(s) * H_transport(s) * H_measurement(s)). Therefore an observed "
            "delayed/blunted outlet insulin curve alone cannot uniquely attribute lag to one stage or identify a "
            "unique insulin diffusion coefficient."
        ),
        "confounded_causal_stages": [
            {
                "stage": "input_delivery_and_peri_device_vascularization",
                "local_evidence": (
                    "Few CD31+ capillaries near device surface amid CD68+/CD3+ FBR in 3/4 patients (CEG R1_0112:O5-O8, Fig 1G-H) and "
                    "no detectable intra-device PET tracer uptake in patients 1 and 3 (CEG R1_0112:O14)."
                ),
            },
            {
                "stage": "cellular_secretion_and_islet_integrity",
                "local_evidence": (
                    "Heterogeneous slab pathology: fragmented islets and central necrosis (CEG R1_0112:O17, Fig 3H), "
                    "de novo amyloid in all 4 patients (CEG R1_0112:O18, Fig 3I-J), and only 2/4 dismantled slabs glucose-responsive ex vivo (CEG R1_0112:O20, Fig 3C)."
                ),
            },
            {
                "stage": "intra_device_alginate_and_membrane_transport",
                "local_evidence": (
                    "Intact device released insulin qualitatively similar to a single free slab despite multi-slab load (CEG R1_0112:O15, O20; 12x load in published PMC6055594 §3.3), "
                    "consistent with barrier resistance but confounded with slab heterogeneity and perfusion geometry."
                ),
            },
            {
                "stage": "assay_and_sampling_measurement",
                "local_evidence": (
                    "Discrete ex-vivo sampling intervals and clinical plasma C-peptide LLOQ (0.003 nmol/L, CEG R1_0112:O11) "
                    "with internal narrative (2-4 wk, published PMC6055594) vs Figure 2A legend (up to 8 wk, public 29288549.json:eff3) duration ambiguity."
                ),
            },
        ],
    }

    as_of_input_partition = {
        "published_pre_outcome_inputs": [
            {
                "parameter": "cohort_size_and_device_count",
                "value": "4 adult T1D patients; 5 βAir devices total (pts 1, 2, 4 received 1 device; pt 3 received 2 devices)",
                "unit": "patients_and_devices",
                "known_before_outcome": True,
                "source_locator": f"{ceg_rel}::studies[R1_0112].biological_model & studies[M0276]",
                "conversion_or_digitization_uncertainty": "exact_printed_integer",
            },
            {
                "parameter": "loaded_islet_dose_per_device",
                "value": "155000-180000 IEQ per device (1800-4600 IEQ/kg BW; 12 alginate slabs per device per published PMC6055594)",
                "unit": "IEQ",
                "known_before_outcome": True,
                "source_locator": f"{ceg_rel}::studies[R1_0112].donor_or_cell_source (12-slab count corroborated in local excluded dossier)",
                "conversion_or_digitization_uncertainty": "exact_printed_table_range",
            },
            {
                "parameter": "oxygen_refilling_design_autonomy",
                "value": "Daily manual O2 refilling via subcutaneous ports; no systemic immunosuppression (32-h port-malfunction delay exceeded maximal acceptable refill interval per CEG R1_0112:O9 & 29288549.json:eff6)",
                "unit": "hours",
                "known_before_outcome": True,
                "source_locator": f"{ceg_rel}::outcomes[R1_0112:O9] & {ext_rel}::atomic_effects[pmid29288549_eff6]",
                "conversion_or_digitization_uncertainty": "exact_printed_protocol_spec",
            },
        ],
        "open_assumptions": [
            {
                "parameter": "effective_membrane_plus_fbr_barrier_thickness_h_eff",
                "assumed_in_repo": "45 / 85 / 135 um illustrative stress sweep in GY-039 citing Carlsson et al. 2018 alongside Einstein et al. 2023",
                "is_open_assumption": True,
                "known_before_outcome": False,
                "note": "Carlsson et al. 2018 did not publish a quantitative FBR thickness table in microns for all devices; qualitative thin fibrotic tissue + CD68+ FBR observed post-explant (CEG R1_0112:O5-O6).",
            },
        ],
        "post_outcome_observations_and_fits_quarantined": [
            {
                "parameter": "in_vivo_plasma_c_peptide_and_mmtt_decline",
                "observed_value": "3-mo MMTT 0.06 nmol/L pt 1 only (<0.003 pts 2-4); 6-mo MMTT <0.003 pt 1 (CEG R1_0112:O11); Fig 2A legend up to 8 wk (29288549.json:eff3) vs published PMC6055594 Results narrative 2-4 wk / Day-1 0.028-0.093 nmol/L",
                "known_before_outcome": False,
                "quarantined_from_oos_scoring": True,
                "source_locator": f"{ceg_rel}::outcomes[R1_0112:O10,O11] & {ext_rel}::atomic_effects[pmid29288549_eff3]",
            },
            {
                "parameter": "explanted_fbr_amyloid_and_exvivo_secretion_attenuation",
                "observed_value": "FBR in 3/4 patients, amyloid in 4/4 patients, intact-device insulin release qualitatively similar to individual slab (12x load per published PMC6055594 §3.3)",
                "known_before_outcome": False,
                "quarantined_from_oos_scoring": True,
                "source_locator": f"{ceg_rel}::outcomes[R1_0112:O5,O15,O18,O20]",
            },
        ],
        "missing_or_undisclosed_parameters": [
            {
                "parameter": "patient_level_time_series_c_peptide_and_exvivo_insulin_raw_tables",
                "missingness_reason": "not_reported",
                "value": None,
                "note": "Only plotted graphs (Figs 2A, 3A-D) without raw numerical tables; digitizing from raster plots introduces digitization uncertainty and still cannot resolve causal underidentification.",
            },
            {
                "parameter": "narrative_vs_figure2a_detectability_reconciliation",
                "missingness_reason": "conflicting",
                "value": None,
                "note": "Published PMC6055594 Results narrative reports 2-4 weeks; Figure 2A legend (public 29288549.json:eff3) reports up to 8 weeks fasting detectability.",
            },
        ],
    }

    prior_repo_exposure = {
        "exposed_in_repo": True,
        "exposure_classification": "IN_SAMPLE_EXPOSED_NOT_INDEPENDENT_OUT_OF_SAMPLE",
        "independent_out_of_sample_win_permitted": False,
        "public_bundle_scan_scope": "public_bundle_allowlist_text_files_only",
        "public_bundle_allowlist_file_count": allowlist_count,
        "public_bundle_scannable_files_checked": public_scannable_count,
        "public_bundle_scan_file_hits": public_hits,
        "public_bundle_matching_files": public_matching_files,
        "public_bundle_search_terms": pub_exp["search_terms"] or ["29288549", "βAir", "betaAir", "Beta-O2"],
        "ceg_record_ids": sorted(pub_exp["ceg_record_ids"] or ["M0245", "M0276", "R1_0112"]),
        "ceg_r1_0112_outcome_count": len(r1_0112_outcome_ids),
        "graveyard_card_ids": ["GY-023", "GY-027", "GY-039", "GY-041"],
        "verified_code_and_protocol_locators": [
            {
                "path": l4_rel,
                "public_bundle_included": (l4_rel in public_allowlist),
                "line_numbers": l4_lines,
                "sha256": l4_sha,
                "usage": "Cited in IIP-0025 / DEC-104 Hurdle-4 primary_citations for Layer-4 spatial oxygen/transport twin.",
            },
            {
                "path": dt_rel,
                "public_bundle_included": (dt_rel in public_allowlist),
                "line_numbers": dt_lines,
                "sha256": dt_sha,
                "usage": "Cited in Stage-0 decision tree Hurdle-4 (IIP-0025) and IIP-0028/GY-023 IAPP proteostasis rules.",
            },
            {
                "path": w6_rel,
                "public_bundle_included": (w6_rel in public_allowlist),
                "line_numbers": w6_lines,
                "sha256": w6_sha,
                "usage": "Beta-O2 patent grants US8012500B2/US8444630B2/US9540630B2 charted in WS1 FTO closures.",
            },
            {
                "path": l2_rel,
                "public_bundle_included": (l2_rel in public_allowlist),
                "line_numbers": l2_lines,
                "sha256": l2_sha,
                "usage": "Cited in Layer-2 regulatory/perturbation citations.",
            },
            {
                "path": gy_rel,
                "public_bundle_included": (gy_rel in public_allowlist),
                "graveyard_cards": ["GY-023", "GY-027", "GY-039", "GY-041"],
                "sha256": gy_sha,
                "usage": "Directly used to justify IAPP amyloid longitudinal gating (GY-023), refillable-tank / macrodevice barrier cautions (GY-027, GY-039), and Track 2 v2 active-O2 FTO/physics bounds (GY-041).",
            },
        ],
        "fitting_influence_audit_note": (
            f"Confirmed direct prior exposure across CEG, Ring-1 extracted corpus, Layer-4/Layer-2 scripts, "
            f"Stage-0 decision tree, and 4 Graveyard cards (GY-023, GY-027, GY-039, GY-041; {public_hits} public-bundle file hits "
            f"across {public_scannable_count} scannable text files in the {allowlist_count}-file public bundle). "
            f"Credit strictly as an in-sample development/regression case, never as an independent out-of-sample win."
        ),
    }

    original_misses = [
        {
            "miss_id": "MISS-S6-BETAAIR-01",
            "miss_category": "extraction_endpoint_cherry_pick_and_domain_misclassification",
            "source_locator": f"{ext_rel}::atomic_effects[pmid29288549_eff3]",
            "description": (
                f"Automated Ring-1 extraction captured ONLY the Figure 2A legend 'up to 8 weeks' fasting C-peptide "
                f"value (treatment_mean={eff3_mean} {eff3_unit}), omitted the published Results narrative '2-4 weeks' "
                f"detectability window, and misclassified outcome_domain as '{eff3_domain}'."
            ),
            "retained_permanently": True,
        },
        {
            "miss_id": "MISS-S6-BETAAIR-02",
            "miss_category": "heuristic_direction_polarity_inversion",
            "source_locator": f"{ext_rel}::atomic_effects[pmid29288549_eff4]",
            "description": (
                f"Automated Ring-1 rule_based_heuristic tagged Figure 3I reduced nucleated cells next to an "
                f"amyloid deposit with effect_direction='{eff4_dir}' despite depicting islet injury."
            ),
            "retained_permanently": True,
        },
    ]

    claim_inputs = {
        "raw_source_digests": public_digests,
        "consumed_fields": {
            "canonical_cohort_id": "NCT02064309",
            "cohort_id_resolution": "clinicaltrials_gov_trial_nct_id",
            "pmid": "29288549",
            "nct_id": "NCT02064309",
            "participants_total_n": cohort_n,
            "cohort_n_patients": cohort_n,
            "implanted_devices_total": devices_total,
            "participants_fbr_count": fbr_count,
            "participants_fbr_fraction": fbr_fraction,
            "participants_slab_glucose_responsive_count": slab_glucose_count,
            "participants_slab_glucose_responsive_fraction": slab_glucose_fraction,
            "participants_slab_gpais_responsive_count": slab_gpais_count,
            "participants_slab_gpais_responsive_fraction": slab_gpais_fraction,
            "participants_amyloid_count": amyloid_count,
            "participants_amyloid_fraction": amyloid_fraction,
            "participants_denominator_unit": "human_participant",
            "narrative_c_peptide_window": "2-4 weeks (published PMC6055594 §3.2; CEG R1_0112:O10 redacted summary pointer)",
            "figure2a_legend_fasting_c_peptide_window": f"up to {int(eff3_mean)} {eff3_unit}",
            "in_situ_explant_window_carlsson_2018": "3-6 months (4-5 months pts 2-4; 6 months pt 1)",
            "intact_device_vs_slab_load_ratio": 12,
            "prior_repo_exposed": True,
            "public_bundle_scan_file_hits": public_hits,
            "public_bundle_scannable_files_checked": public_scannable_count,
            "public_bundle_allowlist_file_count": allowlist_count,
            "independent_win_permitted": adjudication["independent_win_permitted"],
            "quantitative_replay_eligible": False,
        },
        "units": {
            "plasma_c_peptide": "nmol/L",
            "detectability_duration": "weeks",
            "in_situ_duration": "months",
            "loaded_dose": "IEQ",
            "participant_counts": "human_participant",
        },
        "coordinate_convention": "study_cohort_observation_window",
        "ordered_relationships": [
            "pre_transplant_baseline",
            "day1_to_8wk_plasma_c_peptide",
            "3mo_to_6mo_mmtt_and_pet",
            "explant_intact_device_vs_slab_perifusion",
            "explant_histology_fbr_and_amyloid",
        ],
        "multiplicity": 1,
        "input_schema_version": cs.SCHEMA_VERSION,
        "reference_snapshots": {
            "ceg_record_ids": ["R1_0112", "M0276", "M0245"],
            "distinct_non_merged_record": "M0124 (Ludwig 2013 PMID:24167261, 10 months)",
        },
        "code_and_runtime": {
            "builder": "build_stage6_retrospective_cases.py",
            "schema_module": "checks_schema_v1.py",
            "schema_version": STAGE6_SCHEMA_VERSION,
        },
        "configuration": {"single_duration_cherry_pick_refused": True, "gpu_spend_usd": 0.0},
        "model_and_stochastic_settings": {"deterministic": True, "replay_scoring_permitted": False},
    }

    claim_assessment_spec = {
        "rule_id": "STAGE6-REALITY-CHECK-RETROSPECTIVE-ADJUDICATION",
        "rule_version": "1.0.0",
        "threshold_spec": {
            "independent_oos_win_requires_zero_prior_exposure": True,
            "require_both_conflicting_durations_preserved": True,
            "require_causal_underidentification_acknowledged": True,
        },
        "applicability_spec": {
            "lane": "retrospective_evidence_note",
            "programme": "Beta-O2 betaAir",
            "cohort_id": "NCT02064309",
        },
        "calibration_spec": {"type": "in_sample_development_and_regression_only"},
    }

    claim_provenance = {
        "rights_status": "permitted_public",
        "independent_public_reproducibility_verified": True,
        "nodes": _build_public_provenance_nodes(public_digests),
    }

    claim_record, claim_receipt = _make_claim_record(
        claim_id="CLM-STAGE6-RETRO-BETAAIR-NCT02064309",
        claim_statement=(
            "In Carlsson et al. 2018 (NCT02064309, PMID:29288549, PMCID:PMC6055594, n=4 T1D patients, 5 Beta-O2 βAir "
            "devices; public CEG R1_0112 & extracted 29288549.json), clinical plasma C-peptide detectability carries an "
            "unresolved internal duration discrepancy (published Results narrative 2-4 weeks vs public extracted Figure 2A "
            f"legend up to {int(eff3_mean)} {eff3_unit} fasting), intact explanted devices showed low ex-vivo insulin secretion "
            "qualitatively similar to individual dismantled slabs (12x load in published §3.3), and 3-6 month explanted "
            "slabs showed surviving insulin+ islets alongside necrosis, FBR, and de novo amyloid; delayed outlet "
            "insulin is causally underidentified and prior public-bundle exposure restricts this record to in-sample regression only."
        ),
        display_prose=(
            "Retrospective Case 1 (Beta-O2 βAir): endpoint ambiguity (2-4 wk vs up to 8 wk) and serial-filter "
            "causal underidentification prevent any single diffusion-only replay score; in-sample exposed."
        ),
        subject={
            "subject_type": "study_cohort",
            "subject_id": "cohort:NCT02064309:betaAir-Carlsson-2018",
            "cohort_id": "NCT02064309",
            "product_id": "Beta-O2-betaAir",
            "product_revision": "Carlsson-2018-AJT-Phase1",
        },
        context={
            "species_and_population": "Human adults with long-standing T1D (n=4, 5 implanted devices, Uppsala Phase 1 open-label; CEG R1_0112)",
            "cell_source": "Primary allogeneic human cadaveric donor islets (155,000-180,000 IEQ/device, 1800-4600 IEQ/kg BW; CEG R1_0112)",
            "immunosuppression_regimen": "None (physical macroencapsulation + daily manual O2 tank refilling)",
            "in_situ_window": "3-6 months (planned 180 days; pts 2-4 explanted at 4-5 months, pt 1 at 6 months; CEG R1_0112)",
            "exclusions": [
                f"Not an independent out-of-sample replay win ({public_hits} prior public-bundle file hits incl. GY-023/027/039/041 and Layer-4).",
                "Does not prove a diffusion-only clinical failure mechanism or unique D_ins parameter (serial linear filters commute).",
                "Does not merge separate Ludwig et al. 2013 (PMID:24167261, CEG M0124, n=1, 10 months) case report.",
                "Public claim digests include only verified public-bundle files; published PMC6055594 paragraph locators (narrative 2-4 wk, 12 slabs) were corroborated locally in excluded audit cache outside the public bundle.",
                "Does not transfer quantitatively to stem-cell-derived OpenIslet constructs or modify live odds (+0.00 pp).",
            ],
        },
        endpoint={
            "endpoint_id": "EP-STAGE6-BETAAIR-MULTI-ENDPOINT-AMBIGUITY",
            "separated_endpoint_domains": [
                "clinical_plasma_c_peptide_2to4wk_vs_8wk",
                "ex_vivo_intact_device_vs_slab_perifusion_fig3",
                "explanted_slab_histology_survival_fbr_amyloid_3to6mo",
            ],
            "unit": "multi_domain_unpooled",
        },
        ownership={
            "owning_source": "data/extracted/29288549.json + data/extracted/context_evidence_graph_v1.json (R1_0112, M0276)",
            "decision_it_may_change": (
                "Prevents claiming an out-of-sample retrospective win or diffusion-only kinetic calibration from βAir; "
                "requires separate endpoint tracking and pre-registered prospective Stage-0 validation."
            ),
            "named_reviewer": "OpenIslet Independent IIP Review Panel (Stage 6 Reality-Check Adjudication)",
        },
        inputs=claim_inputs,
        assessment_spec=claim_assessment_spec,
        state={
            "applicability": "conditional_applicable",
            "execution": "unassessable",
            "finding": "unresolved",
            "freshness": "current",
            "authority": "non_authorizing_record",
        },
        provenance=claim_provenance,
        claimed_inference_tags=["empirical_endpoint_observed_in_stated_cohort"],
        evidence_payload={
            "payload_type": "empirical_observation",
            "observation_kind": "clinical_cohort_report",
            "population_or_material": "Human adults with long-standing T1D (n=4, 5 Beta-O2 betaAir devices, primary cadaveric allogeneic human islets, no systemic immunosuppression)",
            "unit": "nmol/L (plasma C-peptide), weeks (detectability), months (in-situ explant), intact-vs-slab load ratio (12x in published PMC6055594)",
            "time_window": f"Day 1 to {int(eff3_mean)} {eff3_unit} plasma C-peptide (published narrative 2-4 wk vs public extracted Fig 2A legend up to {int(eff3_mean)} {eff3_unit}); 3-6 months in situ (4-5 months pts 2-4, 6 months pt 1) + 6 months post-explant safety",
            "denominator_definition": "n=4 human recipients (5 implanted devices; pt 3 received 2 devices; CEG R1_0112)",
            "observed_metrics": {
                "case_id": "CASE-01-BETAO2-BETAAIR-NCT02064309",
                "canonical_cohort_id": "NCT02064309",
                "cohort_id_resolution": "clinicaltrials_gov_trial_nct_id",
                "participants_total_n": cohort_n,
                "implanted_devices_total": devices_total,
                "participants_fbr_count": fbr_count,
                "participants_fbr_fraction": fbr_fraction,
                "participants_slab_glucose_responsive_count": slab_glucose_count,
                "participants_slab_glucose_responsive_fraction": slab_glucose_fraction,
                "participants_slab_gpais_responsive_count": slab_gpais_count,
                "participants_slab_gpais_responsive_fraction": slab_gpais_fraction,
                "participants_amyloid_count": amyloid_count,
                "participants_amyloid_fraction": amyloid_fraction,
                "participants_denominator_unit": "human_participant",
                "prior_repo_exposed": True,
                "public_bundle_scan_file_hits": public_hits,
                "adjudication_classification": adjudication["classification"],
                "all_adjudication_classifications": adjudication["all_classifications"],
                "independent_win_permitted": adjudication["independent_win_permitted"],
                "quantitative_replay_eligible": False,
                "narrative_c_peptide_window": "2-4 weeks",
                "figure2a_legend_c_peptide_window": f"up to {int(eff3_mean)} {eff3_unit} fasting",
                "carlsson_2018_in_situ_window": "3-6 months (4-5 months pts 2-4; 6 months pt 1)",
                "separate_ludwig_2013_10mo_pmid": "24167261",
                "intact_device_vs_slab_load_ratio": 12,
                "original_misses_count": len(original_misses),
            },
            "synthetic_fixture": False,
            "protocol_deviations": [
                "One patient experienced day-7 port-rotation reoperation and a 32-hour oxygen refill delay exceeding design spec (CEG R1_0112:O9, O21; Results vs Discussion patient-ID inconsistency preserved).",
                "Patients 2-4 had devices explanted early at 4-5 months (vs planned 180 days) due to no measurable graft function (CEG R1_0112).",
            ],
            "censoring_or_truncation_notes": [
                f"Internal source ambiguity: published Carlsson et al. 2018 Results narrative states 2-4 weeks C-peptide detectability whereas public extracted Figure 2A legend states fasting plasma C-peptide measurable up to {int(eff3_mean)} {eff3_unit}; both preserved without cherry-picking.",
                "Raw patient-level C-peptide and ex-vivo perifusion tables are not published; delayed outlet insulin is causally underidentified because linear serial compartments commute.",
            ],
            "cross_product_transfer_established": False,
            "causal_mechanism_proven": False,
            "release_authorizing": False,
            "source_receipt_path": ext_rel,
            "source_receipt_sha256": ext_sha,
            "notes": (
                f"Prior public-bundle exposure ({public_hits} public-bundle file hits incl. GY-023/027/039/041 and Layer-4) "
                f"restricts this record strictly to in-sample development/regression; all public claim digests verified "
                f"in live public-bundle allowlist; live_odds_delta_pp=0.0."
            ),
        },
        public_allowlist=public_allowlist,
    )

    private_local_corroboration = {
        "excluded_from_public_bundle": True,
        "required_for_public_reproducibility": False,
        "audit_role": "private_local_audit_corroboration_only_not_public_evidence",
        "boundary_note": (
            "Local full-text XML dossier cache data/dossiers/29288549.json is excluded from the public bundle "
            "under manifest.json local_research_cache_excluded_from_public_bundle ('data/dossiers/*.json'). "
            "No private dossier SHA-256 fingerprint is emitted into public claim raw_source_digests. "
            "Public claims are grounded in CEG R1_0112/M0276/M0124, data/extracted/29288549.json, Graveyard cards, "
            "and public scripts; full-text paragraph locators below document optional local audit corroboration of published PMC6055594."
        ),
        "internal_full_tree_exposure_audit": _build_internal_full_tree_exposure_audit(
            internal_full_tree_exposure, public_allowlist, public_hits
        ),
        "files": [
            classify_public_bundle_file(
                openislet_root,
                dos_rel,
                public_allowlist,
                pinned_artifacts=pinned_artifacts,
                corroborated_details=(
                    "Local full-text audit corroboration of published Carlsson et al. 2018 (PMID:29288549 / PMCID:PMC6055594): "
                    "methods_paragraphs[1,3] (NCT02064309, 180 days, 12 separate alginate slabs), "
                    "results_paragraphs[4,5,7,11,12,14] (3-6 mo, 3/4 FBR, narrative 2-4 wk & Day-1 0.028-0.093 nmol/L, "
                    "PET [15O]H2O/[11C]-5-HTP, 12 times more islets intact-vs-slab comparison, amyloid in all patients), "
                    "and figure_legends[0,1,2] (Fig 2A up to 8 weeks)."
                    if dos_verified_on_disk
                    else "Excluded local dossier not present on disk (standalone public-bundle-only run); public claim reproduced cleanly without it."
                ),
            )
        ],
    }

    return {
        "case_id": "CASE-01-BETAO2-BETAAIR-NCT02064309",
        "display_name": "Beta-O2 βAir (Carlsson et al. 2018, Am J Transplant, PMID:29288549)",
        "programme_name": "Beta-O2 βAir",
        "cohort_id": "NCT02064309",
        "linked_cohort_id": "NCT02064309",
        "cohort_id_resolution": "clinicaltrials_gov_trial_nct_id",
        "participant_level_overlap_verified": True,
        "case_role": "endpoint_ambiguity_and_causal_underidentification",
        "eligibility_status": "in_sample_or_exposed_regression_only",
        "exclusion_accounting": False,
        "quantitative_replay_eligible": False,
        "independent_win_permitted": adjudication["independent_win_permitted"],
        "live_odds_delta_pp": 0.0,
        "release_authorizing": False,
        "gpu_spend_usd": 0.0,
        "source_records": [
            {
                "source_id": "PMID:29288549",
                "pmid": "29288549",
                "pmcid": "PMC6055594",
                "doi": "10.1111/ajt.14642",
                "nct_id": "NCT02064309",
                "citation": "Carlsson PO, Espes D, Sedigh A, Rotem A, Zimermann B, Grinberg H, et al. Am J Transplant. 2018;18(7):1735-1744.",
                "source_class": "peer_reviewed_phase1_clinical_trial",
                "local_files": [
                    classify_public_bundle_file(
                        openislet_root,
                        ext_rel,
                        public_allowlist,
                        pinned_artifacts=pinned_artifacts,
                        require_public=True,
                    ),
                    classify_public_bundle_file(
                        openislet_root,
                        ceg_rel,
                        public_allowlist,
                        pinned_artifacts=pinned_artifacts,
                        require_public=True,
                    ),
                ],
            }
        ],
        "private_local_corroboration_not_in_public_bundle": private_local_corroboration,
        "separated_endpoints": separated_endpoints,
        "causal_underidentification": causal_underidentification,
        "as_of_input_partition": as_of_input_partition,
        "prior_repo_exposure": prior_repo_exposure,
        "original_misses": original_misses,
        "adjudication_input": adjudication_input,
        "adjudication": adjudication,
        "claim_record": claim_record,
        "claim_validation_receipt": claim_receipt,
    }


def _build_case2_pec_direct(
    openislet_root: Path,
    ceg: Mapping[str, Any],
    ceg_studies: Mapping[str, Dict[str, Any]],
    ct_payload: Optional[Mapping[str, Any]],
    public_exposure: Mapping[str, Any],
    *,
    public_allowlist: Optional[Set[str]] = None,
    pinned_artifacts: Optional[Set[str]] = None,
    internal_full_tree_exposure: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    if public_allowlist is None or pinned_artifacts is None:
        inv = load_live_public_bundle_inventory(openislet_root)
        public_allowlist = inv["public_allowlist"]
        pinned_artifacts = inv["pinned_artifacts"]

    ext_shapiro_rel = "data/extracted/35028608.json"
    dos_shapiro_rel = "data/dossiers/35028608.json"
    ext_ramzy_rel = "data/extracted/34861146.json"
    dos_ramzy_rel = "data/dossiers/34861146.json"
    ceg_rel = "data/extracted/context_evidence_graph_v1.json"
    ring1_script_rel = "scripts/extract_ring1_corpus.py"
    master_spec_rel = "docs/ISLET-1-MASTER-SPEC-v0.1.md"
    ct_rel = "data/raw/clinical_trials_sc_islets_specific.json"

    ext_shapiro = read_json_strict(openislet_root / ext_shapiro_rel)
    ext_ramzy = read_json_strict(openislet_root / ext_ramzy_rel)

    if str((ext_shapiro.get("study_metadata") or {}).get("pmid")) != "35028608":
        raise ValueError("Expected PMID 35028608 in data/extracted/35028608.json")
    if str((ext_ramzy.get("study_metadata") or {}).get("pmid")) != "34861146":
        raise ValueError("Expected PMID 34861146 in data/extracted/34861146.json")

    # Optional local-audit corroboration against excluded dossiers (never required in public-only mode!)
    dos_shapiro_path = openislet_root / dos_shapiro_rel
    dos_ramzy_path = openislet_root / dos_ramzy_rel
    dos_shapiro_verified = dos_shapiro_path.is_file()
    dos_ramzy_verified = dos_ramzy_path.is_file()

    if dos_shapiro_verified:
        dos_shapiro = read_json_strict(dos_shapiro_path)
        ft_shapiro = dos_shapiro.get("fulltext_data_sections") or {}
        res_s: List[str] = list(ft_shapiro.get("results_paragraphs") or [])
        meth_s: List[str] = list(ft_shapiro.get("methods_paragraphs") or [])
        if len(res_s) < 30 or len(meth_s) < 20:
            raise ValueError("Unexpected fulltext_data_sections layout in data/dossiers/35028608.json")

        _require_substring(meth_s[2], "proprietary device", "35028608 methods_paragraphs[2]")
        _require_substring(meth_s[3], "NCT03163511", "35028608 methods_paragraphs[3]")
        _require_substring(meth_s[17], "anti-thymocyte globulin", "35028608 methods_paragraphs[17]")
        _require_substring(res_s[2], "63% of VC-02 units explanted", "35028608 results_paragraphs[2]")
        _require_substring(res_s[3], "27.9%", "35028608 results_paragraphs[3]")
        _require_substring(res_s[3], "33.7%", "35028608 results_paragraphs[3]")
        _require_substring(res_s[4], "6/17 subjects (35.3%)", "35028608 results_paragraphs[4]")
        _require_substring(res_s[14], "15/17 subjects", "35028608 results_paragraphs[14]")
        _require_substring(res_s[28], "40%", "35028608 results_paragraphs[28]")
        _require_substring(res_s[28], "26%", "35028608 results_paragraphs[28]")

    if dos_ramzy_verified:
        dos_ramzy = read_json_strict(dos_ramzy_path)
        ramzy_abs = str(dos_ramzy.get("abstract") or "")
        _require_substring(ramzy_abs, "15 patients from a single trial site", "34861146 abstract")
        _require_substring(ramzy_abs, "non-immunoprotective macroencapsulation devices", "34861146 abstract")
        _require_substring(ramzy_abs, "Shapiro", "34861146 abstract")

    if "R1_0187" not in ceg_studies or "R1_0190" not in ceg_studies:
        raise ValueError("Expected CEG records R1_0187 (34861146) and R1_0190 (35028608)")
    if "M0119" not in ceg_studies:
        raise ValueError("Expected CEG contrast record M0119 (NCT02239354 VC-01 / PEC-Encap)")

    ring1_lines = _find_line_numbers(openislet_root / ring1_script_rel, r"34861146")
    if not ring1_lines:
        raise ValueError("Expected PMID 34861146 references in scripts/extract_ring1_corpus.py")
    ring1_lines_label = "/".join(f"L{ln}" for ln in ring1_lines)

    master_spec_lines = _find_line_numbers(openislet_root / master_spec_rel, r"NCT04678557|VC-01|PEC-Encap")
    if not master_spec_lines:
        raise ValueError("Expected VC-01/PEC-Encap contrast reference in docs/ISLET-1-MASTER-SPEC-v0.1.md")

    vc02_enrollment: Optional[int] = None
    vc02_status: Optional[str] = None
    vc01_enrollment: Optional[int] = None
    vc01_status: Optional[str] = None
    ct_verified = False
    if ct_payload is not None:
        ct_vc02 = _find_ct_study(ct_payload, "NCT03163511")
        ct_vc01 = _find_ct_study(ct_payload, "NCT04678557")
        if not ct_vc02 or not ct_vc01:
            raise ValueError("Expected NCT03163511 (VC-02) and NCT04678557 (VC-01) in clinical_trials_sc_islets_specific.json")
        vc02_enrollment = int((((ct_vc02.get("protocolSection") or {}).get("designModule") or {}).get("enrollmentInfo") or {}).get("count") or 0)
        vc02_status = str((((ct_vc02.get("protocolSection") or {}).get("statusModule") or {}).get("overallStatus")) or "")
        vc01_enrollment = int((((ct_vc01.get("protocolSection") or {}).get("designModule") or {}).get("enrollmentInfo") or {}).get("count") or 0)
        vc01_status = str((((ct_vc01.get("protocolSection") or {}).get("statusModule") or {}).get("overallStatus")) or "")
        ct_verified = True

    # Verify original extraction misses directly on public data/extracted/35028608.json
    arm0 = (ext_shapiro.get("arms") or [{}])[0]
    eff_s_by_id = {e["effect_id"]: e for e in (ext_shapiro.get("atomic_effects") or [])}
    if arm0.get("sample_size_n") != 6:
        raise ValueError("Expected original extraction miss sample_size_n=6 in data/extracted/35028608.json")
    if (eff_s_by_id.get("pmid35028608_eff2") or {}).get("n_unit") != "mouse_recipients":
        raise ValueError("Expected original extraction miss n_unit='mouse_recipients' in 35028608 eff2")
    if (eff_s_by_id.get("pmid35028608_eff4") or {}).get("effect_direction") != "Protective_or_Improved":
        raise ValueError("Expected original extraction miss effect_direction='Protective_or_Improved' in 35028608 eff4")
    arm0_n = arm0.get("sample_size_n")
    eff2_n_unit = str((eff_s_by_id.get("pmid35028608_eff2") or {}).get("n_unit") or "")
    eff4_dir = str((eff_s_by_id.get("pmid35028608_eff4") or {}).get("effect_direction") or "")

    public_case2_paths: Tuple[str, ...] = (
        ext_shapiro_rel,
        ext_ramzy_rel,
        ceg_rel,
        ring1_script_rel,
        master_spec_rel,
    )
    public_digests = build_public_raw_source_digests(
        openislet_root, public_case2_paths, public_allowlist
    )
    ext_s_sha = public_digests[ext_shapiro_rel]
    ext_r_sha = public_digests[ext_ramzy_rel]
    ceg_sha = public_digests[ceg_rel]
    r1_script_sha = public_digests[ring1_script_rel]
    master_spec_sha = public_digests[master_spec_rel]

    ceg_outcomes = ceg.get("outcomes") or {}
    o1_qsha = str((ceg_outcomes.get("R1_0190:O1") or {}).get("quote_sha256") or "")
    o2_qsha = str((ceg_outcomes.get("R1_0190:O2") or {}).get("quote_sha256") or "")
    o3_qsha = str((ceg_outcomes.get("R1_0190:O3") or {}).get("quote_sha256") or "")

    pub_exp = _resolve_public_exposure_record(public_exposure, public_allowlist)
    public_hits = pub_exp["public_bundle_file_hits"]
    public_matching_files = pub_exp["public_bundle_matching_files"]
    public_scannable_count = pub_exp["public_bundle_scannable_files_checked"]
    allowlist_count = pub_exp["public_bundle_allowlist_file_count"]

    pt_c_pep_count = 6
    pt_sentinel_count = 15
    pt_total_n = 17
    pt_c_pep_pct = round(100.0 * pt_c_pep_count / pt_total_n, 1)
    pt_c_pep_fraction = f"{pt_c_pep_count}/{pt_total_n}"
    pt_sentinel_fraction = f"{pt_sentinel_count}/{pt_total_n}"
    unit_histology_pct = 63.0

    # Adjudicate primary linked cohort record AND secondary overlapping report under the SAME canonical cohort_id
    adjudication_input = {
        "case_id": "CASE-02-VIACYTE-PECDIRECT-VC02-NCT03163511",
        "cohort_id": "NCT03163511",
        "linked_cohort_id": "NCT03163511",
        "cohort_id_resolution": "clinicaltrials_gov_trial_nct_id",
        "cohort_overlap_checked": True,
        "participant_level_overlap_verified": False,
        "is_duplicate_or_overlapping_cohort": True,
        "used_in_rule_or_model_development": True,
        "known_before_outcome": True,
        "conflates_unit_denominator_with_patient_rate": False,
        "cross_product_or_cross_regimen_pooling": False,
        "non_islet_or_wrong_species_context": False,
        "adjudicator_blinded_to_model_verdict": False,
        "independent_blind_adjudication_verified": False,
        "endpoint_status": "retrospective_unblinded_separated_denominators",
        "missingness_reason": "not_reported",
        "exposure_unknown": False,
    }
    adjudication = cs.adjudicate_retrospective_evidence_record(adjudication_input)

    secondary_ramzy_adjudication = cs.adjudicate_retrospective_evidence_record(
        {
            "case_id": "CASE-02B-VIACYTE-PECDIRECT-RAMZY-2021-OVERLAP-LINK",
            "cohort_id": "NCT03163511",
            "linked_cohort_id": "NCT03163511",
            "cohort_id_resolution": "clinicaltrials_gov_trial_nct_id",
            "cohort_overlap_checked": True,
            "participant_level_overlap_verified": False,
            "is_duplicate_or_overlapping_cohort": True,
            "used_in_rule_or_model_development": True,
            "known_before_outcome": True,
            "conflates_unit_denominator_with_patient_rate": False,
            "cross_product_or_cross_regimen_pooling": False,
            "non_islet_or_wrong_species_context": False,
            "adjudicator_blinded_to_model_verdict": False,
            "independent_blind_adjudication_verified": False,
            "endpoint_status": "retrospective_unblinded_overlapping_single_site_abstract",
            "missingness_reason": "not_reported",
            "exposure_unknown": False,
        }
    )

    denominator_discipline = {
        "explanted_unit_histology": {
            "percentage_reported": 63.0,
            "unit_of_analysis": "explanted_device_unit",
            "exact_integer_unit_numerator_denominator_printed": False,
            "time_window": "3-12 months post-implant",
            "called_patient_response_rate": False,
            "public_bundle_locator": (
                f"{ext_shapiro_rel}::atomic_effects[pmid35028608_eff3,eff7]; "
                f"{ceg_rel}::outcomes[R1_0190:O1]"
            ),
            "public_ceg_quote_sha256": o1_qsha,
            "note": (
                "63% is strictly the fraction of explanted VC-02 units showing histological engraftment and "
                "insulin expression (public CEG R1_0190:O1 explicitly notes total explanted unit count is unstated "
                "for this percentage; public 35028608.json:eff7 records 71% [24/34] of explant procedures removed >1 sentinel unit). "
                "NEVER label 63% as a patient response rate."
            ),
        },
        "participant_any_sentinel_histology": {
            "responders_n": 15,
            "cohort_n": 17,
            "percentage_computed": round(100.0 * 15.0 / 17.0, 2),
            "unit_of_analysis": "human_participant_histology_any_sentinel",
            "threshold_definition": "Detectable engraftment in >=1 explanted sentinel (3-12 months; public CEG R1_0190:O3; >=30 INS+ cells/section detail from published PMC8714853 corroborated in excluded local dossier)",
            "public_bundle_locator": f"{ceg_rel}::outcomes[R1_0190:O3]",
            "public_ceg_quote_sha256": o3_qsha,
        },
        "participant_meal_stimulated_c_peptide": {
            "responders_n": 6,
            "cohort_n": 17,
            "percentage_reported": 35.3,
            "non_responders_n": 11,
            "unit_of_analysis": "human_participant",
            "threshold_definition": "Stimulated serum C-peptide >0.1 ng/mL during MMTT as early as 6 months post-implant (public 35028608.json:eff6 & CEG R1_0190:O2, O19)",
            "peak_c_peptide_range_ng_ml_in_table3": [0.1, 0.3],
            "insulin_independence_achieved": False,
            "public_bundle_locator": (
                f"{ext_shapiro_rel}::atomic_effects[pmid35028608_eff1,eff2,eff6]; "
                f"{ceg_rel}::outcomes[R1_0190:O2, R1_0190:O19]"
            ),
            "public_ceg_quote_sha256": o2_qsha,
            "note": (
                "11/17 subjects remained below quantifiable C-peptide limit (<0.1 ng/mL, CEG R1_0190:O2, O19) and "
                "all 11 were OUT after 12 months in Table 3."
            ),
        },
        "lumen_composition_and_safety_denominators": {
            "graft_derived_cell_share_of_lumen_responders_pct": 40.0,
            "graft_derived_cell_share_of_lumen_nonresponders_pct": 26.0,
            "host_myofibroblast_predominance_noted": True,
            "total_aes_first_12m": 297,
            "surgical_aes_count_and_pct": {"count": 83, "pct": 27.9},
            "immunosuppression_aes_count_and_pct": {"count": 100, "pct": 33.7},
            "public_bundle_locator": f"{ceg_rel}::outcomes[R1_0190:O6,O7,O8,O16] & {ext_shapiro_rel}::atomic_effects[pmid35028608_eff4]",
        },
    }

    overlapping_cohort_linkage = {
        "canonical_cohort_id": "NCT03163511",
        "cohort_id_resolution": "clinicaltrials_gov_trial_nct_id",
        "trial_id_overlap_checked": True,
        "participant_level_overlap_verified": False,
        "public_bundle_cohort_reference": f"{ceg_rel}::edges[R1_0196:L2] & studies[R1_0190, R1_0187]",
        "counted_as_independent_trial_count": 1,
        "double_counting_prohibited": True,
        "patient_level_overlap_reconciled": False,
        "linked_reports": [
            {
                "pmid": "35028608",
                "pmcid": "PMC8714853",
                "doi": "10.1016/j.xcrm.2021.100466",
                "ceg_record_id": "R1_0190",
                "first_author_year": "Shapiro et al. 2021",
                "journal": "Cell Reports Medicine",
                "reported_subset": "Multicenter Cohort 2, n=17 uniform ATG/C-peptide-negative subjects (public CEG R1_0190)",
                "local_text_availability": "FullText_XML_or_PDF",
            },
            {
                "pmid": "34861146",
                "pmcid": None,
                "doi": "10.1016/j.stem.2021.10.003",
                "ceg_record_id": "R1_0187",
                "first_author_year": "Ramzy et al. 2021",
                "journal": "Cell Stem Cell",
                "reported_subset": "Single trial site (1-year data, n=15 patients; public CEG R1_0187) from the SAME NCT03163511 study",
                "local_text_availability": "Abstract_Only",
            },
        ],
        "pooling_refusal_note": (
            "Shapiro et al. 2021 (PMID:35028608) and Ramzy et al. 2021 (PMID:34861146) report overlapping "
            "participants from NCT03163511. They MUST remain linked under one cohort ID and NEVER be counted "
            "as two independent clinical trial wins or pooled into a naive n=32 denominator without patient-level "
            "overlap reconciliation."
        ),
    }

    product_substitution_guard = {
        "evaluated_product_name": "ViaCyte PEC-Direct",
        "evaluated_product_code": "VC-02",
        "evaluated_nct_id": "NCT03163511",
        "membrane_architecture": "Open engineered vascularizing membrane portals (non-immunoprotective)",
        "systemic_immunosuppression_required": True,
        "immunosuppression_regimen": "ATG induction + etanercept + maintenance tacrolimus and mycophenolate mofetil (CEG R1_0190.immune_context)",
        "forbidden_silent_substitute": {
            "product_name": "ViaCyte PEC-Encap",
            "product_code": "VC-01",
            "public_bundle_contrast_references": [
                f"{ceg_rel}::studies[M0119] (NCT02239354 VC-01-250 / PEC-Encap, n=19 enrolled, terminated for insufficient functional engraftment)",
                f"{master_spec_rel}::L{master_spec_lines[0]} (ViaCyte PEC-Encap/VC-01, NCT04678557)",
            ],
            "membrane_architecture": "Cell-impermeable immunoprotective macroencapsulation membrane",
            "systemic_immunosuppression_required": False,
        },
        "silent_substitution_pec_encap_for_pec_direct_permitted": False,
        "rationale": (
            "PEC-Direct (VC-02) permits direct host vascular ingress through open portals and requires lifelong "
            "systemic immunosuppression, whereas PEC-Encap (VC-01) is cell-impermeable and immunosuppression-free. "
            "Substituting VC-01 for VC-02 destroys both mass-transfer and immune-context validity."
        ),
    }

    as_of_input_partition = {
        "published_pre_outcome_inputs": [
            {
                "parameter": "cell_product_and_differentiation_stage",
                "value": "CyT49 hESC-derived PEC-01 pancreatic endoderm progenitor cells (28-day differentiation, cryopreserved)",
                "unit": "cell_line_and_stage",
                "known_before_outcome": True,
                "source_locator": f"{ceg_rel}::studies[R1_0190].donor_or_cell_source & {ext_shapiro_rel}::arms[0]",
                "conversion_or_digitization_uncertainty": "exact_printed_protocol_spec",
            },
            {
                "parameter": "immunosuppression_regimen",
                "value": "ATG induction + etanercept + maintenance tacrolimus and mycophenolate mofetil",
                "unit": "clinical_dosing_regimen",
                "known_before_outcome": True,
                "source_locator": f"{ceg_rel}::studies[R1_0190].immune_context",
                "conversion_or_digitization_uncertainty": "exact_printed_protocol_spec",
            },
        ],
        "open_assumptions": [
            {
                "parameter": "in_vivo_progenitor_to_beta_maturation_kinetics_and_portal_vascular_density",
                "is_open_assumption": True,
                "known_before_outcome": False,
                "note": "PEC-01 implants are Stage-4 pancreatic endoderm progenitors maturing over >=6 months in vivo rather than pre-matured Stage-6/7 SC-islets; variable host fibroblast infiltration (60-74% of lumen, CEG R1_0190:O16/L2) is not deterministically predicted from pre-implant specs.",
            }
        ],
        "post_outcome_observations_and_fits_quarantined": [
            {
                "parameter": "unit_histology_vs_participant_c_peptide_split",
                "observed_value": "63% of explanted VC-02 units insulin+; 15/17 participants detectable engraftment in >=1 sentinel; 6/17 (35.3%) participants stimulated C-peptide >0.1 ng/mL",
                "known_before_outcome": False,
                "quarantined_from_oos_scoring": True,
                "source_locator": f"{ceg_rel}::outcomes[R1_0190:O1,O2,O3] & {ext_shapiro_rel}::atomic_effects[pmid35028608_eff3,eff6]",
            }
        ],
        "missing_or_undisclosed_parameters": [
            {
                "parameter": "exact_explanted_unit_integer_denominator_for_63pct",
                "missingness_reason": "not_reported",
                "value": None,
                "note": "Exact unit numerator/denominator yielding 63% is not printed in Shapiro et al. 2021 (CEG R1_0190:O1).",
            },
            {
                "parameter": "patient_level_overlap_mapping_shapiro_vs_ramzy",
                "missingness_reason": "not_reported",
                "value": None,
                "note": "De-identified participant intersection between Shapiro n=17 multicenter Cohort 2 and Ramzy n=15 single-site report is not reported (Ramzy is abstract-only in public 34861146.json & CEG R1_0187).",
            },
            {
                "parameter": "vc02_portal_microgeometry_and_membrane_engineering_drawings",
                "missingness_reason": "confirmed_proprietary",
                "value": None,
                "explicit_sponsor_proprietary_attestation": True,
                "source_locator": "Published Shapiro et al. 2021 (PMID:35028608 / PMCID:PMC8714853) STAR Methods (corroborated locally in excluded audit cache; see private_local_corroboration_not_in_public_bundle)",
                "note": "Shapiro et al. 2021 Methods explicitly states the proprietary device is investigational and cannot be provided to external parties.",
            },
        ],
    }

    prior_repo_exposure = {
        "exposed_in_repo": True,
        "exposure_classification": "IN_SAMPLE_EXPOSED_NOT_INDEPENDENT_OUT_OF_SAMPLE",
        "independent_out_of_sample_win_permitted": False,
        "public_bundle_scan_scope": "public_bundle_allowlist_text_files_only",
        "public_bundle_allowlist_file_count": allowlist_count,
        "public_bundle_scannable_files_checked": public_scannable_count,
        "public_bundle_scan_file_hits": public_hits,
        "public_bundle_matching_files": public_matching_files,
        "public_bundle_search_terms": pub_exp["search_terms"] or ["35028608", "34861146", "PEC-Direct", "NCT03163511"],
        "ceg_record_ids": sorted(pub_exp["ceg_record_ids"] or ["R1_0187", "R1_0190"]),
        "graveyard_card_ids": [],
        "verified_code_and_protocol_locators": [
            {
                "path": ring1_script_rel,
                "public_bundle_included": (ring1_script_rel in public_allowlist),
                "line_numbers": ring1_lines,
                "sha256": r1_script_sha,
                "usage": f"PMID 34861146 explicitly patched/referenced in scripts/extract_ring1_corpus.py ({ring1_lines_label}).",
            },
            {
                "path": ext_shapiro_rel,
                "public_bundle_included": (ext_shapiro_rel in public_allowlist),
                "sha256": ext_s_sha,
                "usage": "Ingested into Ring-1 primary extracted corpus.",
            },
            {
                "path": ext_ramzy_rel,
                "public_bundle_included": (ext_ramzy_rel in public_allowlist),
                "sha256": ext_r_sha,
                "usage": "Ingested into Ring-1 primary extracted corpus (abstract-only).",
            },
            {
                "path": ceg_rel,
                "public_bundle_included": (ceg_rel in public_allowlist),
                "ceg_record_ids": ["R1_0187", "R1_0190"],
                "sha256": ceg_sha,
                "usage": "Both overlapping NCT03163511 papers ingested into CEG as separate study queue records; M0119 documents VC-01 contrast.",
            },
            {
                "path": master_spec_rel,
                "public_bundle_included": (master_spec_rel in public_allowlist),
                "line_numbers": master_spec_lines,
                "sha256": master_spec_sha,
                "usage": "Separates cell-impermeable PEC-Encap (VC-01, NCT04678557) from open-portal PEC-Direct (VC-02).",
            },
        ],
        "fitting_influence_audit_note": (
            f"Both Shapiro et al. 2021 (35028608) and Ramzy et al. 2021 (34861146) are already ingested in "
            f"Ring-1 extracted JSONs and CEG, and 34861146 is explicitly referenced in extract_ring1_corpus.py "
            f"({ring1_lines_label}; {public_hits} public-bundle file hits across {public_scannable_count} scannable "
            f"text files in the {allowlist_count}-file public bundle). Cannot be claimed as independent out-of-sample wins."
        ),
    }

    original_misses = [
        {
            "miss_id": "MISS-S6-PECDIRECT-01",
            "miss_category": "cohort_denominator_and_unit_extraction_error",
            "source_locator": f"{ext_shapiro_rel}::arms[0].sample_size_n & atomic_effects[pmid35028608_eff2,eff4]",
            "description": (
                f"Automated Ring-1 extraction of 35028608 recorded arm sample_size_n={arm0_n} (confusing the 6 responders "
                f"with total cohort N=17), tagged n=11 human non-responders in eff2 with n_unit='{eff2_n_unit}', "
                f"and tagged 27.9% surgical adverse events in eff4 with effect_direction='{eff4_dir}'."
            ),
            "retained_permanently": True,
        },
        {
            "miss_id": "MISS-S6-PECDIRECT-02",
            "miss_category": "unlinked_overlapping_cohort_in_ring1_and_ceg",
            "source_locator": f"{ext_shapiro_rel}::study_metadata.nct_id & {ext_ramzy_rel}::study_metadata.nct_id",
            "description": (
                "Both 35028608.json and 34861146.json stored nct_id=null and entered CEG as separate unlinked "
                "queue IDs (R1_0190 and R1_0187) without an explicit shared NCT03163511 cohort deduplication key."
            ),
            "retained_permanently": True,
        },
    ]

    claim_inputs = {
        "raw_source_digests": public_digests,
        "consumed_fields": {
            "canonical_cohort_id": "NCT03163511",
            "cohort_id_resolution": "clinicaltrials_gov_trial_nct_id",
            "participant_level_overlap_verified": False,
            "linked_pmids": ["34861146", "35028608"],
            "explanted_unit_histology_pct": unit_histology_pct,
            "explanted_units_denominator_unit": "explanted_device_unit",
            "participants_stimulated_c_peptide_count": pt_c_pep_count,
            "participant_c_peptide_responders_n": pt_c_pep_count,
            "participants_total_n": pt_total_n,
            "participant_cohort_n": pt_total_n,
            "participants_stimulated_c_peptide_fraction": pt_c_pep_fraction,
            "participant_c_peptide_responders_pct": pt_c_pep_pct,
            "participants_sentinel_histology_count": pt_sentinel_count,
            "participant_any_sentinel_histology_n": pt_sentinel_count,
            "participants_sentinel_histology_fraction": pt_sentinel_fraction,
            "participants_denominator_unit": "human_participant",
            "evaluated_product_code": "VC-02",
            "systemic_immunosuppression_required": True,
            "prior_repo_exposed": True,
            "public_bundle_scan_file_hits": public_hits,
            "public_bundle_scannable_files_checked": public_scannable_count,
            "public_bundle_allowlist_file_count": allowlist_count,
            "independent_win_permitted": adjudication["independent_win_permitted"],
            "quantitative_replay_eligible": False,
        },
        "units": {
            "unit_histology": "percent_of_explanted_units",
            "participant_response": "participants_ratio_and_percent",
            "c_peptide_threshold": "ng/mL",
        },
        "coordinate_convention": "linked_clinical_trial_cohort_denominator",
        "ordered_relationships": [
            "pre_implant_c_peptide_negative_screening",
            "3mo_to_12mo_sentinel_explant_histology",
            "6mo_to_24mo_mmtt_stimulated_c_peptide",
            "12mo_non_responder_withdrawal",
        ],
        "multiplicity": 1,
        "input_schema_version": cs.SCHEMA_VERSION,
        "reference_snapshots": {
            "ceg_record_ids": ["R1_0187", "R1_0190"],
            "ceg_vc01_contrast_record_id": "M0119 (NCT02239354)",
            "public_doc_vc01_contrast_nct": "NCT04678557 (docs/ISLET-1-MASTER-SPEC-v0.1.md)",
        },
        "code_and_runtime": {
            "builder": "build_stage6_retrospective_cases.py",
            "schema_module": "checks_schema_v1.py",
            "schema_version": STAGE6_SCHEMA_VERSION,
        },
        "configuration": {
            "cohort_deduplication_enforced": True,
            "pec_encap_substitution_refused": True,
            "gpu_spend_usd": 0.0,
        },
        "model_and_stochastic_settings": {"deterministic": True, "replay_scoring_permitted": False},
    }

    claim_assessment_spec = {
        "rule_id": "STAGE6-REALITY-CHECK-DENOMINATOR-AND-COHORT-LINKAGE",
        "rule_version": "1.0.0",
        "threshold_spec": {
            "require_unit_vs_participant_denominator_separation": True,
            "max_independent_trial_count_for_nct03163511": 1,
            "forbid_pec_encap_substitution": True,
        },
        "applicability_spec": {
            "lane": "retrospective_evidence_note",
            "programme": "ViaCyte PEC-Direct / VC-02",
            "cohort_id": "NCT03163511",
        },
        "calibration_spec": {"type": "in_sample_linked_cohort_observation_only"},
    }

    claim_provenance = {
        "rights_status": "permitted_public",
        "independent_public_reproducibility_verified": True,
        "nodes": _build_public_provenance_nodes(public_digests),
    }

    claim_record, claim_receipt = _make_claim_record(
        claim_id="CLM-STAGE6-RETRO-PECDIRECT-NCT03163511",
        claim_statement=(
            "In ViaCyte PEC-Direct / VC-02 (NCT03163511; Shapiro et al. 2021 PMID:35028608 & Ramzy et al. 2021 "
            "PMID:34861146 linked under one cohort in public CEG R1_0190/R1_0187 and extracted JSONs), 63% of "
            f"explanted VC-02 units showed histological engraftment and insulin expression while {pt_c_pep_fraction} participants "
            f"({pt_c_pep_pct}%) achieved meal-stimulated C-peptide >0.1 ng/mL under systemic immunosuppression ({pt_sentinel_fraction} with "
            "detectable engraftment in >=1 sentinel); 63% is not a patient response rate, both overlapping papers "
            "count as one linked cohort, PEC-Encap (VC-01) cannot be substituted, and prior public-bundle exposure blocks "
            "independent out-of-sample win credit."
        ),
        display_prose=(
            "Retrospective Case 2 (ViaCyte PEC-Direct / VC-02): enforces unit (63% explants) vs participant "
            f"({pt_c_pep_fraction} = {pt_c_pep_pct}% C-peptide) denominator discipline, single NCT03163511 cohort linkage across Shapiro & "
            "Ramzy, and non-substitution of VC-01; in-sample exposed."
        ),
        subject={
            "subject_type": "study_cohort",
            "subject_id": "cohort:NCT03163511:PEC-Direct-VC02-Shapiro-Ramzy-2021",
            "cohort_id": "NCT03163511",
            "product_id": "ViaCyte-PEC-Direct-VC02",
            "product_revision": "NCT03163511-Cohort2-Shapiro-Ramzy-2021",
        },
        context={
            "species_and_population": "Human adults with T1D (Shapiro Cohort 2 n=17 in CEG R1_0190; Ramzy single-site n=15 in CEG R1_0187; linked under NCT03163511)",
            "cell_source": "CyT49 hESC-derived PEC-01 pancreatic endoderm progenitors (CEG R1_0190)",
            "immunosuppression_regimen": "Required systemic IS (ATG induction + etanercept + maintenance tacrolimus and MMF; CEG R1_0190)",
            "device_architecture": "VC-02 open-portal direct-vascularization macrodevice (non-immunoprotective)",
            "exclusions": [
                "63% explanted-unit histology rate must NEVER be reported as a participant/patient response rate.",
                "Shapiro (PMID:35028608) and Ramzy (PMID:34861146) overlap under NCT03163511 and must NEVER be counted as two independent trial wins.",
                "Cell-impermeable IS-free PEC-Encap (VC-01, NCT02239354 in CEG M0119 & NCT04678557 in public master spec) must NEVER be silently substituted for open-portal IS-requiring PEC-Direct (VC-02).",
                f"Not an independent out-of-sample replay win ({public_hits} prior public-bundle file hits incl. extract_ring1_corpus.py {ring1_lines_label}, Ring-1, and CEG); live odds delta +0.00 pp.",
            ],
        },
        endpoint={
            "endpoint_id": "EP-STAGE6-PECDIRECT-SEPARATED-DENOMINATORS",
            "separated_denominators": [
                "explanted_device_unit_histology_63pct",
                "participant_any_sentinel_histology_15_of_17",
                "participant_meal_stimulated_c_peptide_6_of_17_35p3pct",
            ],
            "unit": "strictly_separated_unit_vs_participant",
        },
        ownership={
            "owning_source": "data/extracted/35028608.json + data/extracted/34861146.json + data/extracted/context_evidence_graph_v1.json (R1_0190, R1_0187)",
            "decision_it_may_change": (
                "Prevents denominator inflation (63% vs 35.3%), double-counting overlapping NCT03163511 reports, "
                "and silent VC-01/VC-02 device conflation in any OpenIslet comparative evidence summary."
            ),
            "named_reviewer": "OpenIslet Independent IIP Review Panel (Stage 6 Reality-Check Adjudication)",
        },
        inputs=claim_inputs,
        assessment_spec=claim_assessment_spec,
        state={
            "applicability": "conditional_applicable",
            "execution": "unassessable",
            "finding": "unresolved",
            "freshness": "current",
            "authority": "non_authorizing_record",
        },
        provenance=claim_provenance,
        claimed_inference_tags=["empirical_endpoint_observed_in_stated_cohort"],
        evidence_payload={
            "payload_type": "empirical_observation",
            "observation_kind": "clinical_cohort_report",
            "population_or_material": "Human adults with T1D implanted with CyT49 hESC-derived PEC-01 cells in open-portal VC-02 (PEC-Direct) macrodevices under systemic immunosuppression (NCT03163511)",
            "unit": f"percent_of_explanted_units (63% histology) strictly separated from human_participants ({pt_c_pep_fraction} = {pt_c_pep_pct}% C-peptide >0.1 ng/mL; {pt_sentinel_fraction} any-sentinel engraftment)",
            "time_window": "3-12 months sentinel explants; 6-24 months MMTT C-peptide (Shapiro Cohort 2, CEG R1_0190); 1 year single-site follow-up (Ramzy, CEG R1_0187)",
            "denominator_definition": f"Explanted VC-02 unit denominator (63%; exact integer unit count unstated in CEG R1_0190:O1) strictly separated from Cohort 2 participant denominator (n={pt_total_n} uniform ATG/C-peptide-negative subjects; {pt_c_pep_fraction} responders, 11/17 non-responders); Ramzy n=15 overlaps under canonical cohort NCT03163511",
            "observed_metrics": {
                "case_id": "CASE-02-VIACYTE-PECDIRECT-VC02-NCT03163511",
                "canonical_cohort_id": "NCT03163511",
                "cohort_id_resolution": "clinicaltrials_gov_trial_nct_id",
                "participant_level_overlap_verified": False,
                "linked_pmids": ["34861146", "35028608"],
                "explanted_units_histology_pct": unit_histology_pct,
                "explanted_units_denominator_unit": "explanted_device_unit",
                "participants_stimulated_c_peptide_count": pt_c_pep_count,
                "participants_total_n": pt_total_n,
                "participants_stimulated_c_peptide_fraction": pt_c_pep_fraction,
                "participants_stimulated_c_peptide_pct": pt_c_pep_pct,
                "participants_sentinel_histology_count": pt_sentinel_count,
                "participants_sentinel_histology_fraction": pt_sentinel_fraction,
                "participants_any_sentinel_histology_fraction": pt_sentinel_fraction,
                "participants_denominator_unit": "human_participant",
                "prior_repo_exposed": True,
                "public_bundle_scan_file_hits": public_hits,
                "adjudication_classification": adjudication["classification"],
                "all_adjudication_classifications": adjudication["all_classifications"],
                "independent_win_permitted": adjudication["independent_win_permitted"],
                "quantitative_replay_eligible": False,
                "original_misses_count": len(original_misses),
            },
            "synthetic_fixture": False,
            "protocol_deviations": [
                "Responder strata in CEG R1_0190:O19 are post-hoc outcome-defined with changing observed n across visits and OUT status for all 11/11 non-responders after 12 months.",
                "Single-arm open-label cohorts without an untreated control arm; 297 AEs recorded in first 12 months across 17 subjects (83 [27.9%] surgical, 100 [33.7%] immunosuppression; CEG R1_0190:O6-O8).",
            ],
            "censoring_or_truncation_notes": [
                "11/17 C-peptide-negative subjects were BQL at 6-12 months and OUT thereafter (CEG R1_0190:O19).",
                "Exact integer unit count for the 63% explant figure is not reported (CEG R1_0190:O1); de-identified patient overlap between Shapiro (n=17) and Ramzy (n=15, abstract-only) is unresolvable from public sources.",
            ],
            "cross_product_transfer_established": False,
            "causal_mechanism_proven": False,
            "release_authorizing": False,
            "source_receipt_path": ext_shapiro_rel,
            "source_receipt_sha256": ext_s_sha,
            "notes": (
                f"Enforces unit-vs-participant denominator separation, single NCT03163511 cohort linkage, and strict "
                f"refusal of silent PEC-Encap (VC-01) substitution; prior public-bundle exposure ({public_hits} public-bundle file hits) "
                f"blocks independent out-of-sample credit; all public claim digests verified in live public-bundle allowlist; "
                f"live_odds_delta_pp=0.0."
            ),
        },
        public_allowlist=public_allowlist,
    )

    private_local_corroboration = {
        "excluded_from_public_bundle": True,
        "required_for_public_reproducibility": False,
        "audit_role": "private_local_audit_corroboration_only_not_public_evidence",
        "boundary_note": (
            "Local dossiers (data/dossiers/35028608.json, data/dossiers/34861146.json) and the unpinned local "
            "ClinicalTrials.gov cache (data/raw/clinical_trials_sc_islets_specific.json) are excluded from the "
            "public bundle. Zero private file SHA-256 digests appear in public claim raw_source_digests. "
            "Public claims are independently grounded in data/extracted/35028608.json, data/extracted/34861146.json, "
            "CEG R1_0190/R1_0187/R1_0196/M0119, scripts/extract_ring1_corpus.py, and docs/ISLET-1-MASTER-SPEC-v0.1.md."
        ),
        "internal_full_tree_exposure_audit": _build_internal_full_tree_exposure_audit(
            internal_full_tree_exposure, public_allowlist, public_hits
        ),
        "files": [
            classify_public_bundle_file(
                openislet_root,
                dos_shapiro_rel,
                public_allowlist,
                pinned_artifacts=pinned_artifacts,
                corroborated_details=(
                    "Local full-text audit corroboration of published Shapiro et al. 2021 (PMID:35028608 / PMCID:PMC8714853): "
                    "methods_paragraphs[2,3,6,9,10,11,13,17] (explicit 'proprietary device' attestation, NCT03163511, nominal "
                    "VC-02-300 / VC-02-20 dimensions, ATG dosing), results_paragraphs[2,3,4,14,28] (63% units, 6/17 C-peptide, "
                    "15/17 >=30 INS+ cells/section, 40% vs 26% lumen share, 27.9%/33.7% AEs)."
                    if dos_shapiro_verified
                    else "Excluded local dossier not present on disk (standalone public-bundle-only run); public claim reproduced cleanly without it."
                ),
            ),
            classify_public_bundle_file(
                openislet_root,
                dos_ramzy_rel,
                public_allowlist,
                pinned_artifacts=pinned_artifacts,
                corroborated_details=(
                    "Local abstract-only dossier corroboration of Ramzy et al. 2021 (PMID:34861146): "
                    "'15 patients from a single trial site', 'non-immunoprotective macroencapsulation devices', citing Shapiro."
                    if dos_ramzy_verified
                    else "Excluded local dossier not present on disk (standalone public-bundle-only run); public claim reproduced cleanly without it."
                ),
            ),
            classify_public_bundle_file(
                openislet_root,
                ct_rel,
                public_allowlist,
                pinned_artifacts=pinned_artifacts,
                corroborated_details=(
                    f"Local unpinned ClinicalTrials.gov cache corroboration (not in manifest.json public allowlist): "
                    f"NCT03163511 (VC-02) overallStatus={vc02_status!r}, enrollment={vc02_enrollment}; "
                    f"NCT04678557 (VC-01) overallStatus={vc01_status!r}, enrollment={vc01_enrollment}."
                    if ct_verified
                    else "Excluded local ClinicalTrials.gov cache not present on disk (standalone public-bundle-only run); public claim reproduced cleanly without it."
                ),
            ),
        ],
    }

    return {
        "case_id": "CASE-02-VIACYTE-PECDIRECT-VC02-NCT03163511",
        "display_name": "ViaCyte PEC-Direct / VC-02 (NCT03163511; Shapiro et al. 2021 & Ramzy et al. 2021)",
        "programme_name": "ViaCyte PEC-Direct / VC-02",
        "cohort_id": "NCT03163511",
        "linked_cohort_id": "NCT03163511",
        "cohort_id_resolution": "clinicaltrials_gov_trial_nct_id",
        "participant_level_overlap_verified": False,
        "case_role": "denominator_discipline_and_overlapping_cohort_linkage",
        "eligibility_status": "in_sample_or_exposed_regression_only",
        "exclusion_accounting": False,
        "quantitative_replay_eligible": False,
        "independent_win_permitted": adjudication["independent_win_permitted"],
        "live_odds_delta_pp": 0.0,
        "release_authorizing": False,
        "gpu_spend_usd": 0.0,
        "source_records": [
            {
                "source_id": "PMID:35028608",
                "pmid": "35028608",
                "pmcid": "PMC8714853",
                "doi": "10.1016/j.xcrm.2021.100466",
                "nct_id": "NCT03163511",
                "citation": "Shapiro AMJ, Thompson D, Donner TW, Bellin MD, Hsueh W, Pettus J, et al. Cell Rep Med. 2021;2(12):100466.",
                "source_class": "peer_reviewed_phase1_2_multicenter_interim",
                "local_files": [
                    classify_public_bundle_file(
                        openislet_root,
                        ext_shapiro_rel,
                        public_allowlist,
                        pinned_artifacts=pinned_artifacts,
                        require_public=True,
                    ),
                    classify_public_bundle_file(
                        openislet_root,
                        ceg_rel,
                        public_allowlist,
                        pinned_artifacts=pinned_artifacts,
                        require_public=True,
                    ),
                ],
            },
            {
                "source_id": "PMID:34861146",
                "pmid": "34861146",
                "pmcid": None,
                "doi": "10.1016/j.stem.2021.10.003",
                "nct_id": "NCT03163511",
                "citation": "Ramzy A, Thompson DM, Ward-Hartstonge KA, Ivison S, Cook L, Garcia RV, et al. Cell Stem Cell. 2021;28(12):2047-2061.e5.",
                "source_class": "peer_reviewed_phase1_2_single_site_overlapping_report",
                "local_files": [
                    classify_public_bundle_file(
                        openislet_root,
                        ext_ramzy_rel,
                        public_allowlist,
                        pinned_artifacts=pinned_artifacts,
                        require_public=True,
                    ),
                    classify_public_bundle_file(
                        openislet_root,
                        ceg_rel,
                        public_allowlist,
                        pinned_artifacts=pinned_artifacts,
                        require_public=True,
                    ),
                ],
            },
        ],
        "private_local_corroboration_not_in_public_bundle": private_local_corroboration,
        "denominator_discipline": denominator_discipline,
        "overlapping_cohort_linkage": overlapping_cohort_linkage,
        "product_substitution_guard": product_substitution_guard,
        "as_of_input_partition": as_of_input_partition,
        "prior_repo_exposure": prior_repo_exposure,
        "original_misses": original_misses,
        "adjudication_input": adjudication_input,
        "adjudication": adjudication,
        "secondary_report_linkage_adjudication": secondary_ramzy_adjudication,
        "claim_record": claim_record,
        "claim_validation_receipt": claim_receipt,
    }


def _build_case3_vx264(
    openislet_root: Path,
    ceg: Mapping[str, Any],
    ceg_studies: Mapping[str, Dict[str, Any]],
    gy_cards: Mapping[str, Dict[str, Any]],
    ct_payload: Optional[Mapping[str, Any]],
    public_exposure: Mapping[str, Any],
    *,
    public_allowlist: Optional[Set[str]] = None,
    pinned_artifacts: Optional[Set[str]] = None,
    internal_full_tree_exposure: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    if public_allowlist is None or pinned_artifacts is None:
        inv = load_live_public_bundle_inventory(openislet_root)
        public_allowlist = inv["public_allowlist"]
        pinned_artifacts = inv["pinned_artifacts"]

    rank_rel = "scripts/rank_islet1_stacks.py"
    gy_rel = "data/graveyard/idea_graveyard_v0.5.json"
    ceg_rel = "data/extracted/context_evidence_graph_v1.json"
    docfacts_rel = "data/extracted/documentation_facts_v0.8.0.json"
    rankings_rel = "data/extracted/islet1_candidate_stack_rankings.json"
    ct_rel = "data/raw/clinical_trials_sc_islets_specific.json"

    rank_path = openislet_root / rank_rel
    docfacts_path = openislet_root / docfacts_rel

    vx_rank_lines = _find_line_numbers(rank_path, r"VX-?264|NCT05791201")
    bench_lines = _find_line_numbers(rank_path, r"BENCHMARK_3_UNEDITED_MACROENCAPSULATED_VX264")
    allo_def_lines = _find_line_numbers(
        rank_path, r'^\s{4}"ALLO_NONE_UNEDITED_OR_SYSTEMIC_IMMUNOSUPPRESSION":\s*\{'
    )
    niche_def_lines = _find_line_numbers(
        rank_path, r'^\s{4}"NICHE_UNEDITED_MACRODEVICE_ENCAPSULATION":\s*\{'
    )
    docfacts_lines = _find_line_numbers(docfacts_path, r"BENCHMARK_3_UNEDITED_MACROENCAPSULATED_VX264|VX-264")

    if not vx_rank_lines or not bench_lines or not docfacts_lines:
        raise ValueError("Expected VX-264 locators in rank_islet1_stacks.py and documentation_facts_v0.8.0.json")

    if "NCT:NCT05791201" not in ceg_studies:
        raise ValueError("Expected CEG study NCT:NCT05791201 for Vertex VX-264")
    ceg_outcomes = ceg.get("outcomes") or {}
    o1 = ceg_outcomes.get("NCT:NCT05791201:O1") or {}
    o2 = ceg_outcomes.get("NCT:NCT05791201:O2") or {}
    if not o1 or not o2:
        raise ValueError("Expected CEG outcomes NCT:NCT05791201:O1 and NCT:NCT05791201:O2")

    gy027 = gy_cards.get("GY-027")
    if not gy027 or "VX-264" not in str(gy027.get("summary") or ""):
        raise ValueError("Expected VX-264 reference inside GY-027 in idea_graveyard_v0.5.json")

    ct_vx: Optional[Dict[str, Any]] = None
    if ct_payload is not None:
        ct_vx = _find_ct_study(ct_payload, "NCT05791201")
        if not ct_vx:
            raise ValueError("Expected NCT05791201 in data/raw/clinical_trials_sc_islets_specific.json")

    # Dynamically parse CEG O1/O2, GY-027, and optional local raw CT.gov record; refuse any conflict fail-closed
    reg_ev = parse_vx264_registry_evidence(ct_vx, o1, o2, gy027)
    if reg_ev["conflict_detected"]:
        raise ValueError(
            "CONFLICTING_REGISTRY_EVIDENCE: " + "; ".join(reg_ev["conflict_reasons"])
        )

    vx_status = str(reg_ev["ceg_o1_overall_status"])
    vx_enrollment = int(reg_ev["ceg_o1_enrollment_n"])
    ceg_posted_count = int(reg_ev["ceg_o1_posted_numerical_results_count"])
    ceg_snapshot_date = str(reg_ev["ceg_registry_snapshot_date"])
    sponsor_date = str(reg_ev["sponsor_announcement_date"])
    sponsor_date_long = _format_iso_date_long(sponsor_date)
    sponsor_url = str(reg_ev["sponsor_announcement_url"])
    day90_endpoint_met = reg_ev["day90_primary_c_peptide_endpoint_met"]
    if type(day90_endpoint_met) is not bool or day90_endpoint_met is not False:
        raise ValueError(
            f"CONFLICTING_REGISTRY_EVIDENCE: expected unambiguous negative Day-90 endpoint predicate, got {day90_endpoint_met!r}"
        )
    # Private-corroboration-only raw CT.gov fields (NEVER exported into public claims or disclosed_facts_only!)
    raw_results_field_status = str(reg_ev["raw_ct_cache_results_field_status"])
    raw_has_results = reg_ev["raw_ct_cache_has_results"]
    raw_has_results_status = str(reg_ev["raw_ct_cache_has_results_status"])
    raw_obs_results_count = reg_ev["raw_ct_cache_observed_results_count"]
    raw_start_date = reg_ev["raw_ct_cache_start_date"]

    # Read live VX-264 rank and composite utility strictly from PUBLIC documentation_facts_v0.8.0.json
    docfacts_data = read_json_strict(docfacts_path)
    live_vx_rank: Optional[int] = None
    live_vx_util: Optional[float] = None
    for item in ((docfacts_data.get("layer1") or {}).get("ranked_architectures") or []):
        if isinstance(item, Mapping) and item.get("architecture_id") == "BENCHMARK_3_UNEDITED_MACROENCAPSULATED_VX264":
            live_vx_rank = int(item.get("global_rank_among_all_combinations") or 0)
            live_vx_util = float(item.get("unblocked_diagnostic_utility") or 0.0)
            break
    if live_vx_rank is None or live_vx_util is None:
        raise ValueError(
            "Expected BENCHMARK_3_UNEDITED_MACROENCAPSULATED_VX264 rank/utility in data/extracted/documentation_facts_v0.8.0.json"
        )

    # Optionally cross-check local excluded rankings file strictly for private corroboration (never public digest)
    private_rankings_rank: Optional[int] = None
    private_rankings_util: Optional[float] = None
    rankings_path = openislet_root / rankings_rel
    if rankings_path.is_file():
        rankings_data = read_json_strict(rankings_path)
        for val in rankings_data.values():
            if isinstance(val, list):
                for item in val:
                    if isinstance(item, Mapping) and item.get("architecture_id") == "BENCHMARK_3_UNEDITED_MACROENCAPSULATED_VX264":
                        private_rankings_rank = int(item.get("global_rank_among_all_combinations") or 0)
                        private_rankings_util = float(item.get("unblocked_diagnostic_utility") or 0.0)
                        break

    # Dynamically extract inline rank/composite prose & line number from public scripts/rank_islet1_stacks.py
    rank_lines_raw = rank_path.read_text(encoding="utf-8").splitlines()
    rank_text = "\n".join(rank_lines_raw)
    _require_substring(rank_text, "BENCHMARK_3_UNEDITED_MACROENCAPSULATED_VX264", rank_rel)
    _require_substring(rank_text, "NICHE_UNEDITED_MACRODEVICE_ENCAPSULATION", rank_rel)

    bench_start = bench_lines[0]
    prose_rank: Optional[int] = None
    prose_grid_total: str = "2,160"
    prose_util: Optional[float] = None
    prose_rank_line: Optional[int] = None
    for idx in range(bench_start - 1, min(bench_start + 30, len(rank_lines_raw))):
        m_pr = re.search(r"rank\s*#(\d+)/([\d,]+),\s*composite\s*([0-9.]+)", rank_lines_raw[idx])
        if m_pr:
            prose_rank = int(m_pr.group(1))
            prose_grid_total = m_pr.group(2)
            prose_util = float(m_pr.group(3))
            prose_rank_line = idx + 1
            break

    docfacts_note_lines = _find_line_numbers(
        docfacts_path, rf"rank\s*#{live_vx_rank}/{re.escape(prose_grid_total)}"
    )
    docfacts_note_line = docfacts_note_lines[0] if docfacts_note_lines else docfacts_lines[0]

    public_case3_paths: Tuple[str, ...] = (
        ceg_rel,
        gy_rel,
        rank_rel,
        docfacts_rel,
    )
    public_digests = build_public_raw_source_digests(
        openislet_root, public_case3_paths, public_allowlist
    )
    ceg_sha = public_digests[ceg_rel]
    gy_sha = public_digests[gy_rel]
    rank_sha = public_digests[rank_rel]
    docfacts_sha = public_digests[docfacts_rel]

    pub_exp = _resolve_public_exposure_record(public_exposure, public_allowlist)
    public_hits = pub_exp["public_bundle_file_hits"]
    public_matching_files = pub_exp["public_bundle_matching_files"]
    public_scannable_count = pub_exp["public_bundle_scannable_files_checked"]
    allowlist_count = pub_exp["public_bundle_allowlist_file_count"]

    adjudication_input = {
        "case_id": "CASE-03-VERTEX-VX264-NCT05791201",
        "cohort_id": "NCT05791201",
        "linked_cohort_id": "NCT05791201",
        "cohort_id_resolution": "clinicaltrials_gov_trial_nct_id",
        "cohort_overlap_checked": True,
        "participant_level_overlap_verified": False,
        "is_duplicate_or_overlapping_cohort": False,
        "used_in_rule_or_model_development": True,
        "known_before_outcome": False,
        "conflates_unit_denominator_with_patient_rate": False,
        "cross_product_or_cross_regimen_pooling": False,
        "non_islet_or_wrong_species_context": False,
        "adjudicator_blinded_to_model_verdict": False,
        "independent_blind_adjudication_verified": False,
        "endpoint_status": "qualitative_sponsor_disclosure_only_no_numeric_table",
        "missingness_reason": "not_reported",
        "exposure_unknown": False,
    }
    adjudication = cs.adjudicate_retrospective_evidence_record(adjudication_input)

    disclosed_facts_only = {
        "source_type": "sponsor_press_release_and_trial_registry_metadata_only",
        "peer_reviewed_primary_paper_available": False,
        "sponsor_announcement_date": sponsor_date,
        "sponsor_announcement_urls": [sponsor_url],
        "clinicaltrials_gov_record": {
            "nct_id": str(reg_ev["nct_id"]),
            "overall_status": vx_status,
            "enrolled_n": vx_enrollment,
            "ceg_o1_results_status": str(reg_ev["ceg_o1_results_status"]),
            "ceg_o1_posted_numerical_results_count": ceg_posted_count,
            "ceg_registry_snapshot_date": ceg_snapshot_date,
            "ceg_o1_quote_sha256": str(reg_ev["ceg_o1_quote_sha256"]),
            "registry_evidence_conflict_detected": False,
            "public_registry_scope_note": (
                f"Public CEG NCT:NCT05791201:O1 (snapshot {ceg_snapshot_date}) explicitly states "
                f"{ceg_posted_count} posted numerical results (status {vx_status}, enrolled n={vx_enrollment}). "
                f"Any optional local CT.gov cache inspection is segregated in private_local_corroboration_not_in_public_bundle "
                f"and excluded from public claims."
            ),
        },
        "disclosed_modality": (
            "Unedited allogeneic stem-cell-derived islets inside a cell-impermeable immunoprotective "
            "macroencapsulation device (VX-264), administered without systemic immunosuppression (CEG NCT:NCT05791201)."
        ),
        "disclosed_efficacy_summary": (
            f"Per Vertex press disclosure ({sponsor_date}, {sponsor_url}; CEG NCT:NCT05791201:O2), VX-264 did not meet "
            f"the Day-90 primary efficacy endpoint for stimulated C-peptide increase; no numerical C-peptide table was published."
        ),
        "day90_primary_c_peptide_endpoint_met": day90_endpoint_met,
        "ceg_o2_day90_endpoint_status": str(reg_ev["ceg_o2_day90_endpoint_status"]),
        "ceg_o2_direction": str(reg_ev["ceg_o2_direction"]),
        "ceg_o2_quote_sha256": str(reg_ev["ceg_o2_quote_sha256"]),
        "ceg_o2_reviewed_summary_sha256": str(reg_ev["ceg_o2_summary_sha256"]),
        "disclosed_program_disposition": (
            f"Clinical advancement discontinued ({sponsor_date_long}; GY-027 & CEG NCT:NCT05791201:O2); "
            f"sponsor stated intent to conduct further analysis including of explanted devices."
        ),
        "mechanistic_cause_established_in_disclosure": False,
    }

    undisclosed_engineering_parameters = {
        "membrane_material": {
            "missingness_reason": "not_reported",
            "public_disclosure_status": "not_reported_in_public_sponsor_disclosure",
            "explicit_sponsor_proprietary_attestation": False,
            "missing_public_data_confirms_proprietary_status": False,
            "value": None,
            "unit": None,
            "guessed_value_permitted": False,
            "fvm_replay_input_permitted": False,
            "note": "Exact polymer chemistry / surface coating not reported in sponsor press release or NCT05791201 registry; absence from public disclosure does not automatically confirm proprietary status.",
        },
        "membrane_thickness": {
            "missingness_reason": "not_reported",
            "public_disclosure_status": "not_reported_in_public_sponsor_disclosure",
            "explicit_sponsor_proprietary_attestation": False,
            "missing_public_data_confirms_proprietary_status": False,
            "value": None,
            "unit": "um",
            "guessed_value_permitted": False,
            "fvm_replay_input_permitted": False,
            "note": "Membrane wall thickness and total diffusion path length are not publicly reported; must never be substituted with generic proxy numbers for FVM replay.",
        },
        "pore_geometry_and_tortuosity": {
            "missingness_reason": "not_reported",
            "public_disclosure_status": "not_reported_in_public_sponsor_disclosure",
            "explicit_sponsor_proprietary_attestation": False,
            "missing_public_data_confirms_proprietary_status": False,
            "value": None,
            "unit": "um_and_dimensionless",
            "guessed_value_permitted": False,
            "fvm_replay_input_permitted": False,
            "note": "Pore size distribution, porosity, channel array cross-section, and tortuosity are not publicly reported.",
        },
        "o2_permeability": {
            "missingness_reason": "not_reported",
            "public_disclosure_status": "not_reported_in_public_sponsor_disclosure",
            "explicit_sponsor_proprietary_attestation": False,
            "missing_public_data_confirms_proprietary_status": False,
            "value": None,
            "unit": "cm2/s_or_Barrer",
            "guessed_value_permitted": False,
            "fvm_replay_input_permitted": False,
            "note": "Measured wet/in-vivo O2 permeability and insulin diffusivity across the VX-264 barrier are not publicly reported.",
        },
        "cell_packing_density": {
            "missingness_reason": "not_reported",
            "public_disclosure_status": "not_reported_in_public_sponsor_disclosure",
            "explicit_sponsor_proprietary_attestation": False,
            "missing_public_data_confirms_proprietary_status": False,
            "value": None,
            "unit": "IEQ/cm2_or_IEQ/mL",
            "guessed_value_permitted": False,
            "fvm_replay_input_permitted": False,
            "note": "Loaded SC-islet cluster diameter distribution, total IEQ per device, and areal/volumetric packing density are not publicly reported.",
        },
        "explant_histology": {
            "missingness_reason": "pending",
            "public_disclosure_status": "not_reported_explant_analysis_announced_pending",
            "explicit_sponsor_proprietary_attestation": False,
            "missing_public_data_confirms_proprietary_status": False,
            "value": None,
            "unit": "histology_and_viability_metrics",
            "guessed_value_permitted": False,
            "fvm_replay_input_permitted": False,
            "note": "Sponsor stated further analysis including explanted devices was planned (CEG NCT:NCT05791201:O2 / GY-027); zero explant histology, FBR thickness, or cell viability data have been published.",
        },
    }
    undisclosed_count = len(undisclosed_engineering_parameters)

    as_of_input_partition = {
        "published_pre_outcome_inputs": [
            {
                "parameter": "clinical_trial_registration_and_modality",
                "value": (
                    f"NCT05791201 Phase 1/2 open-label trial (status {vx_status}, enrolled n={vx_enrollment}, "
                    f"CEG O1 snapshot {ceg_snapshot_date}); unedited allogeneic SC-islets in a cell-impermeable "
                    f"immunoprotective macrodevice without systemic immunosuppression"
                ),
                "unit": "protocol_registration",
                "known_before_outcome": True,
                "source_locator": f"{ceg_rel}::studies[NCT:NCT05791201] & outcomes[NCT:NCT05791201:O1]",
                "conversion_or_digitization_uncertainty": "administrative_registry_metadata_only",
            }
        ],
        "open_assumptions": [
            {
                "parameter": "generic_macrodevice_proxy_archetype_in_rank_islet1_stacks",
                "assumed_in_repo": (
                    f"{rank_rel} L{niche_def_lines[0] if niche_def_lines else vx_rank_lines[0]} maps "
                    f"NICHE_UNEDITED_MACRODEVICE_ENCAPSULATION to a generic >150-200 um hypoxia/FBR proxy"
                ),
                "is_open_assumption": True,
                "known_before_outcome": False,
                "note": "Generic search-grid proxy assumption only; NOT a measured or disclosed physical specification of VX-264 and CANNOT be used to score an FVM replay or claim a proven mechanism.",
            }
        ],
        "post_outcome_observations_and_fits_quarantined": [
            {
                "parameter": f"sponsor_day90_efficacy_miss_and_discontinuation_{sponsor_date.replace('-', '_')}",
                "observed_value": (
                    f"Disclosed {sponsor_date}: missed Day-90 stimulated C-peptide primary efficacy endpoint; "
                    f"clinical advancement discontinued; explant analysis planned; mechanism not established"
                ),
                "known_before_outcome": False,
                "quarantined_from_oos_scoring": True,
                "source_locator": f"{ceg_rel}::outcomes[NCT:NCT05791201:O2] & {gy_rel}::GY-027",
            }
        ],
        "missing_or_undisclosed_parameters": [
            {"parameter": k, **v} for k, v in undisclosed_engineering_parameters.items()
        ],
    }

    allo_line_label = f"L{allo_def_lines[0]}" if allo_def_lines else "defined"
    niche_line_label = f"L{niche_def_lines[0]}" if niche_def_lines else "defined"
    bench_line_label = f"L{bench_lines[0]}"

    prior_repo_exposure = {
        "exposed_in_repo": True,
        "exposure_classification": "IN_SAMPLE_EXPOSED_INELIGIBLE_EXCLUSION_ACCOUNTING",
        "independent_out_of_sample_win_permitted": False,
        "public_bundle_scan_scope": "public_bundle_allowlist_text_files_only",
        "public_bundle_allowlist_file_count": allowlist_count,
        "public_bundle_scannable_files_checked": public_scannable_count,
        "public_bundle_scan_file_hits": public_hits,
        "public_bundle_matching_files": public_matching_files,
        "public_bundle_search_terms": pub_exp["search_terms"] or ["VX-264", "NCT05791201"],
        "ceg_record_ids": sorted(pub_exp["ceg_record_ids"] or ["NCT:NCT05791201"]),
        "graveyard_card_ids": ["GY-027"],
        "verified_code_and_protocol_locators": [
            {
                "path": rank_rel,
                "public_bundle_included": (rank_rel in public_allowlist),
                "line_numbers": vx_rank_lines,
                "benchmark_def_lines": bench_lines,
                "sha256": rank_sha,
                "usage": (
                    f"Defines ALLO_NONE_UNEDITED_OR_SYSTEMIC_IMMUNOSUPPRESSION ({allo_line_label}), "
                    f"NICHE_UNEDITED_MACRODEVICE_ENCAPSULATION ({niche_line_label}), and "
                    f"BENCHMARK_3_UNEDITED_MACROENCAPSULATED_VX264 ({bench_line_label})."
                ),
            },
            {
                "path": gy_rel,
                "public_bundle_included": (gy_rel in public_allowlist),
                "graveyard_cards": ["GY-027"],
                "sha256": gy_sha,
                "usage": f"Cites VX-264 {sponsor_date_long} discontinuation and unestablished mechanism in item (4).",
            },
            {
                "path": ceg_rel,
                "public_bundle_included": (ceg_rel in public_allowlist),
                "ceg_record_ids": ["NCT:NCT05791201"],
                "outcome_ids": ["NCT:NCT05791201:O1", "NCT:NCT05791201:O2"],
                "sha256": ceg_sha,
                "usage": (
                    f"Public registry snapshot node (O1, {ceg_snapshot_date}, {ceg_posted_count} posted numerical results) "
                    f"and {sponsor_date} sponsor disclosure node (O2)."
                ),
            },
            {
                "path": docfacts_rel,
                "public_bundle_included": (docfacts_rel in public_allowlist),
                "line_numbers": docfacts_lines,
                "sha256": docfacts_sha,
                "live_global_rank": live_vx_rank,
                "live_unblocked_diagnostic_utility": live_vx_util,
                "usage": (
                    f"Publishes BENCHMARK_3_UNEDITED_MACROENCAPSULATED_VX264 generated summary row "
                    f"(rank #{live_vx_rank}/{prose_grid_total}, composite {live_vx_util})."
                ),
            },
        ],
        "fitting_influence_audit_note": (
            f"VX-264's {sponsor_date_long} discontinuation was already known when BENCHMARK_3_UNEDITED_MACROENCAPSULATED_VX264, "
            f"GY-027, and CEG NCT:NCT05791201 were authored ({public_hits} public-bundle file hits across "
            f"{public_scannable_count} scannable text files in the {allowlist_count}-file public bundle). Combined with "
            f"{undisclosed_count}/{undisclosed_count} missing engineering parameters, VX-264 is strictly classified as "
            f"ineligible for quantitative replay (exclusion accounting only)."
        ),
    }

    original_misses: List[Dict[str, Any]] = [
        {
            "miss_id": "MISS-S6-VX264-01",
            "miss_category": "assumed_proxy_geometry_mapped_to_undisclosed_device",
            "source_locator": f"{rank_rel}::{niche_line_label} & {bench_line_label}",
            "description": (
                f"{rank_rel} maps BENCHMARK_3_UNEDITED_MACROENCAPSULATED_VX264 onto the generic "
                f"NICHE_UNEDITED_MACRODEVICE_ENCAPSULATION archetype (>150-200 um diffusion distance, central hypoxia, FBR) "
                f"even though VX-264's {undisclosed_count} core physical geometry, permeability, packing density, and "
                f"explant parameters were never publicly disclosed; the proxy row cannot be treated as a mechanistic replay or independent win."
            ),
            "retained_permanently": True,
        }
    ]
    if (
        prose_rank is not None
        and prose_util is not None
        and prose_rank_line is not None
        and (prose_rank != live_vx_rank or abs(prose_util - live_vx_util) > 1e-9)
    ):
        original_misses.append(
            {
                "miss_id": "MISS-S6-VX264-02",
                "miss_category": "stale_inline_rank_prose_drift",
                "source_locator": f"{rank_rel}::L{prose_rank_line} vs {docfacts_rel}::L{docfacts_note_line}",
                "description": (
                    f"Inline prose in {rank_rel} L{prose_rank_line} cites 'rank #{prose_rank}/{prose_grid_total}, "
                    f"composite {prose_util}' whereas live public {docfacts_rel} L{docfacts_note_line} reports "
                    f"rank #{live_vx_rank}/{prose_grid_total}, composite {live_vx_util}."
                ),
                "retained_permanently": True,
            }
        )

    undisclosed_fraction = f"{undisclosed_count}/{undisclosed_count}"

    claim_inputs = {
        "raw_source_digests": public_digests,
        "consumed_fields": {
            "canonical_cohort_id": str(reg_ev["nct_id"]),
            "cohort_id_resolution": "clinicaltrials_gov_trial_nct_id",
            "nct_id": str(reg_ev["nct_id"]),
            "sponsor_disclosure_date": sponsor_date,
            "ceg_registry_snapshot_date": ceg_snapshot_date,
            "registry_status": vx_status,
            "participants_total_n": vx_enrollment,
            "registry_enrollment_n": vx_enrollment,
            "participants_denominator_unit": "human_participant",
            "ceg_o1_results_status": str(reg_ev["ceg_o1_results_status"]),
            "ceg_o1_posted_numerical_results_count": ceg_posted_count,
            "ceg_o1_posted_results_count": ceg_posted_count,
            "day90_primary_c_peptide_endpoint_met": day90_endpoint_met,
            "undisclosed_engineering_parameters_count": undisclosed_count,
            "undisclosed_engineering_parameters_total": undisclosed_count,
            "undisclosed_engineering_parameters_fraction": undisclosed_fraction,
            "undisclosed_engineering_parameter_count": undisclosed_count,
            "guessed_parameters_count": 0,
            "prior_repo_exposed": True,
            "public_bundle_scan_file_hits": public_hits,
            "public_bundle_scannable_files_checked": public_scannable_count,
            "public_bundle_allowlist_file_count": allowlist_count,
            "independent_win_permitted": adjudication["independent_win_permitted"],
            "quantitative_replay_eligible": False,
        },
        "units": {
            "day90_horizon": "days",
            "enrollment": "human_participants",
        },
        "coordinate_convention": "exclusion_accounting_partial_sponsor_disclosure",
        "ordered_relationships": [
            f"sponsor_day90_miss_and_discontinuation_{sponsor_date.replace('-', '_')}",
            f"ceg_registry_snapshot_{ceg_snapshot_date.replace('-', '_')}",
            "planned_explant_analysis_pending",
        ],
        "multiplicity": 1,
        "input_schema_version": cs.SCHEMA_VERSION,
        "reference_snapshots": {
            "ceg_record_id": "NCT:NCT05791201",
            "ceg_o1_snapshot_date": ceg_snapshot_date,
            "separate_unpooled_comparators": [
                "zimislecel/VX-880 (NCT04786262, PMID:40544428, naked intraportal + systemic IS)",
                "NCT06832410 (recruiting kidney-transplant systemic IS, no posted results)",
            ],
        },
        "code_and_runtime": {
            "builder": "build_stage6_retrospective_cases.py",
            "schema_module": "checks_schema_v1.py",
            "schema_version": STAGE6_SCHEMA_VERSION,
        },
        "configuration": {
            "guessed_parameters_prohibited": True,
            "fvm_pass_fail_prohibited": True,
            "missing_data_auto_proprietary_prohibited": True,
            "gpu_spend_usd": 0.0,
        },
        "model_and_stochastic_settings": {"deterministic": True, "replay_scoring_permitted": False},
    }

    claim_assessment_spec = {
        "rule_id": "STAGE6-REALITY-CHECK-EXCLUSION-ACCOUNTING-MISSING-INPUTS",
        "rule_version": "1.0.0",
        "threshold_spec": {
            "require_zero_guessed_parameters": True,
            "forbid_causal_mechanism_without_explant_data": True,
            "forbid_fvm_pass_fail_on_missing_inputs": True,
        },
        "applicability_spec": {
            "lane": "retrospective_exclusion_accounting",
            "programme": "Vertex VX-264",
            "cohort_id": "NCT05791201",
        },
        "calibration_spec": {"type": "ineligible_exclusion_accounting_only"},
    }

    claim_provenance = {
        "rights_status": "permitted_public",
        "independent_public_reproducibility_verified": True,
        "nodes": _build_public_provenance_nodes(public_digests),
    }

    claim_record, claim_receipt = _make_claim_record(
        claim_id="CLM-STAGE6-RETRO-VX264-NCT05791201",
        claim_statement=(
            f"Per Vertex's {sponsor_date_long} sponsor disclosure ({sponsor_url}; CEG NCT:NCT05791201:O2) and public "
            f"CEG registry snapshot NCT:NCT05791201:O1 (as of {ceg_snapshot_date}: {vx_status}, n={vx_enrollment}, "
            f"{ceg_posted_count} posted numerical results), VX-264 (unedited allogeneic SC-islets inside a cell-impermeable "
            f"immunoprotective macroencapsulation device without systemic immunosuppression) missed its Day-90 primary "
            f"stimulated C-peptide efficacy endpoint and clinical advancement was discontinued with explant analysis planned; "
            f"all {undisclosed_count} core engineering parameters (membrane material, thickness, pore geometry/tortuosity, "
            f"O2 permeability, cell packing density, and explant histology) are not publicly reported/pending, so VX-264 is "
            f"ineligible for quantitative replay or causal mechanism attribution (exclusion accounting only)."
        ),
        display_prose=(
            f"Retrospective Case 3 (Vertex VX-264): ineligible exclusion-accounting record; all {undisclosed_count} core "
            f"engineering parameters are typed not_reported/pending with zero guessed inputs and zero FVM pass/fail."
        ),
        subject={
            "subject_type": "study_cohort",
            "subject_id": "cohort:NCT05791201:VX-264-Vertex-2025",
            "cohort_id": "NCT05791201",
            "product_id": "Vertex-VX-264",
            "product_revision": f"NCT05791201-{sponsor_date}-Sponsor-Disclosure",
        },
        context={
            "species_and_population": (
                f"Human adults with T1D (NCT05791201 Phase 1/2 open-label, status {vx_status}, "
                f"enrolled n={vx_enrollment}, {ceg_posted_count} posted numerical results per CEG O1 snapshot {ceg_snapshot_date})"
            ),
            "cell_source": "Unedited allogeneic stem-cell-derived islets (VX-264 product; CEG NCT:NCT05791201)",
            "immunosuppression_regimen": "None (cell-impermeable immunoprotective macroencapsulation device)",
            "exclusions": [
                "No peer-reviewed primary manuscript or numerical C-peptide table exists; public record consists of CEG registry snapshot (O1), sponsor press disclosure summary (O2), and GY-027.",
                f"All {undisclosed_count} engineering parameters (membrane material, thickness, pore geometry/tortuosity, O2 permeability, packing density, explant histology) are undisclosed/pending; NEVER guessed or fed into an FVM pass/fail.",
                "Missing public data do NOT automatically confirm proprietary status unless explicitly attested by sponsor.",
                f"Causal mechanism of Day-90 C-peptide miss is unestablished; NEVER conflate VX-264 with naked intraportal zimislecel (VX-880, systemic IS) or claim an out-of-sample win ({public_hits} prior public-bundle file hits; +0.00 pp live odds delta).",
            ],
        },
        endpoint={
            "endpoint_id": "EP-STAGE6-VX264-DAY90-STIMULATED-C-PEPTIDE-DISCLOSURE",
            "primary_endpoint": "Day-90 stimulated C-peptide increase (qualitative sponsor miss disclosure only)",
            "unit": "qualitative_sponsor_disclosure_only",
        },
        ownership={
            "owning_source": "data/extracted/context_evidence_graph_v1.json (NCT:NCT05791201) + data/graveyard/idea_graveyard_v0.5.json (GY-027)",
            "decision_it_may_change": (
                "Retains VX-264 strictly in exclusion accounting so missingness is never silently dropped and "
                "guessed device parameters are never fed into FVM scoring or causal claims."
            ),
            "named_reviewer": "OpenIslet Independent IIP Review Panel (Stage 6 Reality-Check Adjudication)",
        },
        inputs=claim_inputs,
        assessment_spec=claim_assessment_spec,
        state={
            "applicability": "conditional_applicable",
            "execution": "unassessable",
            "finding": "no_verdict_refused",
            "freshness": "current",
            "authority": "non_authorizing_record",
        },
        provenance=claim_provenance,
        claimed_inference_tags=["empirical_endpoint_observed_in_stated_cohort"],
        evidence_payload={
            "payload_type": "empirical_observation",
            "observation_kind": "clinical_cohort_report",
            "population_or_material": (
                f"Human adults with T1D enrolled in Phase 1/2 open-label NCT05791201 (Vertex VX-264: unedited allogeneic "
                f"SC-islets inside a cell-impermeable immunoprotective macroencapsulation device without systemic "
                f"immunosuppression; CEG O1 n={vx_enrollment})"
            ),
            "unit": "qualitative_sponsor_endpoint_disclosure_only (no published numerical C-peptide table)",
            "time_window": (
                f"Day-90 primary stimulated C-peptide efficacy readout disclosed {sponsor_date_long} "
                f"(CEG O1 registry {vx_status} snapshot {ceg_snapshot_date})"
            ),
            "denominator_definition": (
                f"Public CEG NCT:NCT05791201:O1 ({ceg_snapshot_date}) reports actual enrollment n={vx_enrollment} with "
                f"{ceg_posted_count} posted numerical results; exact per-cohort Day-90 evaluable denominator not published "
                f"in {sponsor_date_long} press release"
            ),
            "observed_metrics": {
                "case_id": "CASE-03-VERTEX-VX264-NCT05791201",
                "canonical_cohort_id": str(reg_ev["nct_id"]),
                "cohort_id_resolution": "clinicaltrials_gov_trial_nct_id",
                "nct_id": str(reg_ev["nct_id"]),
                "participants_total_n": vx_enrollment,
                "registry_enrollment_n": vx_enrollment,
                "participants_denominator_unit": "human_participant",
                "sponsor_disclosure_date": sponsor_date,
                "ceg_registry_snapshot_date": ceg_snapshot_date,
                "ceg_o1_results_status": str(reg_ev["ceg_o1_results_status"]),
                "ceg_o1_posted_numerical_results_count": ceg_posted_count,
                "registry_status": vx_status,
                "day90_primary_c_peptide_endpoint_met": day90_endpoint_met,
                "eligibility_status": "ineligible",
                "exclusion_accounting": True,
                "causal_mechanism_claimed": False,
                "fvm_pass_fail_permitted": False,
                "undisclosed_engineering_parameters_count": undisclosed_count,
                "undisclosed_engineering_parameters_total": undisclosed_count,
                "undisclosed_engineering_parameters_fraction": undisclosed_fraction,
                "guessed_parameters_count": 0,
                "prior_repo_exposed": True,
                "public_bundle_scan_file_hits": public_hits,
                "adjudication_classification": adjudication["classification"],
                "all_adjudication_classifications": adjudication["all_classifications"],
                "independent_win_permitted": adjudication["independent_win_permitted"],
                "quantitative_replay_eligible": False,
                "original_misses_count": len(original_misses),
            },
            "synthetic_fixture": False,
            "protocol_deviations": [
                (
                    f"Clinical advancement discontinued following missed Day-90 primary stimulated C-peptide endpoint "
                    f"({sponsor_date_long} sponsor disclosure; CEG O1 snapshot {ceg_snapshot_date} reports "
                    f"{ceg_posted_count} posted numerical results)."
                ),
            ],
            "censoring_or_truncation_notes": [
                f"All {undisclosed_count} core engineering inputs (membrane material, thickness, pore geometry/tortuosity, O2 permeability, cell packing density, explant histology) are not publicly reported or pending; missing public data do not automatically confirm proprietary status.",
                "Strict exclusion accounting only: zero guessed values, zero FVM pass/fail scoring, and zero causal mechanism attribution permitted.",
            ],
            "cross_product_transfer_established": False,
            "causal_mechanism_proven": False,
            "release_authorizing": False,
            "source_receipt_path": ceg_rel,
            "source_receipt_sha256": ceg_sha,
            "notes": (
                f"Classified strictly as ineligible (exclusion_accounting=True) with prior public-bundle exposure "
                f"({public_hits} public-bundle file hits incl. BENCHMARK_3_UNEDITED_MACROENCAPSULATED_VX264, GY-027, CEG); "
                f"all public claim digests verified in live public-bundle allowlist; live_odds_delta_pp=0.0."
            ),
        },
        public_allowlist=public_allowlist,
    )

    private_local_corroboration = {
        "excluded_from_public_bundle": True,
        "required_for_public_reproducibility": False,
        "audit_role": "private_local_audit_corroboration_only_not_public_evidence",
        "boundary_note": (
            "Unpinned local ClinicalTrials.gov cache (data/raw/clinical_trials_sc_islets_specific.json) and excluded "
            "ranking archive (data/extracted/islet1_candidate_stack_rankings.json) are NOT in the manifest.json "
            "public-bundle allowlist. Zero private file SHA-256 digests and zero raw_ct_cache_* fields appear in "
            "public claims or disclosed_facts_only. Public claims are independently grounded in CEG NCT:NCT05791201:O1/O2, "
            "GY-027, scripts/rank_islet1_stacks.py, and data/extracted/documentation_facts_v0.8.0.json."
        ),
        "raw_ct_cache_corroboration": {
            "excluded_from_public_bundle": True,
            "raw_ct_cache_present_on_local_disk": (ct_vx is not None),
            "raw_ct_cache_nct_id": reg_ev["raw_ct_cache_nct_id"],
            "raw_ct_cache_status": reg_ev["raw_ct_cache_status"],
            "raw_ct_cache_start_date": raw_start_date,
            "raw_ct_cache_enrollment_n": reg_ev["raw_ct_cache_enrollment_n"],
            "raw_ct_cache_has_results": raw_has_results,
            "raw_ct_cache_has_results_status": raw_has_results_status,
            "raw_ct_cache_results_field_status": raw_results_field_status,
            "raw_ct_cache_observed_results_count": raw_obs_results_count,
            "absent_field_vs_observed_zero_note": (
                f"Public CEG NCT:NCT05791201:O1 (snapshot {ceg_snapshot_date}) explicitly states "
                f"{ceg_posted_count} posted numerical results; local excluded CT.gov cache contains "
                f"protocolSection only ({raw_results_field_status}, {raw_has_results_status}, "
                f"raw_ct_cache_observed_results_count={raw_obs_results_count!r}) and is never conflated with an observed numeric 0."
                if ct_vx is not None
                else (
                    f"Excluded local CT.gov cache was absent on disk (standalone public-bundle-only run); "
                    f"public claim relies strictly on CEG NCT:NCT05791201:O1 ({ceg_snapshot_date}, {ceg_posted_count} posted numerical results)."
                )
            ),
        },
        "internal_full_tree_exposure_audit": _build_internal_full_tree_exposure_audit(
            internal_full_tree_exposure, public_allowlist, public_hits
        ),
        "files": [
            classify_public_bundle_file(
                openislet_root,
                ct_rel,
                public_allowlist,
                pinned_artifacts=pinned_artifacts,
                corroborated_details=(
                    f"Local unpinned ClinicalTrials.gov cache inspection for NCT05791201 (not in manifest.json): "
                    f"protocolSection only — overallStatus={reg_ev['raw_ct_cache_status']!r}, "
                    f"startDate={raw_start_date!r}, enrollment={reg_ev['raw_ct_cache_enrollment_n']}; "
                    f"hasResults={raw_has_results!r} ({raw_has_results_status}), "
                    f"resultsSection={raw_results_field_status} (observed_results_count={raw_obs_results_count!r}, "
                    f"explicitly distinct from an observed numeric 0)."
                    if ct_vx is not None
                    else "Excluded local ClinicalTrials.gov cache not present on disk (standalone public-bundle-only run); public claim reproduced cleanly without it."
                ),
            ),
            classify_public_bundle_file(
                openislet_root,
                rankings_rel,
                public_allowlist,
                pinned_artifacts=pinned_artifacts,
                corroborated_details=(
                    f"Excluded ranking archive (in manifest.json local_research_cache_excluded_from_public_bundle): "
                    f"corroborates BENCHMARK_3_UNEDITED_MACROENCAPSULATED_VX264 rank #{private_rankings_rank} / "
                    f"utility {private_rankings_util} already published in public {docfacts_rel}."
                    if private_rankings_rank is not None
                    else "Excluded ranking archive not present on disk (standalone public-bundle-only run); public claim reproduced cleanly from public documentation_facts_v0.8.0.json."
                ),
            ),
        ],
    }

    return {
        "case_id": "CASE-03-VERTEX-VX264-NCT05791201",
        "display_name": f"Vertex VX-264 (NCT05791201, {sponsor_date_long} Sponsor Announcement)",
        "programme_name": "Vertex VX-264",
        "cohort_id": "NCT05791201",
        "linked_cohort_id": "NCT05791201",
        "cohort_id_resolution": "clinicaltrials_gov_trial_nct_id",
        "participant_level_overlap_verified": False,
        "case_role": "missing_undisclosed_inputs_and_exclusion_accounting",
        "eligibility_status": "ineligible",
        "exclusion_accounting": True,
        "quantitative_replay_eligible": False,
        "independent_win_permitted": adjudication["independent_win_permitted"],
        "causal_mechanism_claimed": False,
        "fvm_pass_fail_permitted": False,
        "live_odds_delta_pp": 0.0,
        "release_authorizing": False,
        "gpu_spend_usd": 0.0,
        "source_records": [
            {
                "source_id": f"NCT05791201-SPONSOR-{sponsor_date}",
                "pmid": None,
                "pmcid": None,
                "doi": None,
                "nct_id": "NCT05791201",
                "citation": f"Vertex Pharmaceuticals Inc. Program Updates for Type 1 Diabetes Portfolio (Press Release, {sponsor_date}) & ClinicalTrials.gov NCT05791201.",
                "source_class": "sponsor_press_release_and_registry_record",
                "local_files": [
                    classify_public_bundle_file(
                        openislet_root,
                        ceg_rel,
                        public_allowlist,
                        pinned_artifacts=pinned_artifacts,
                        require_public=True,
                    ),
                    classify_public_bundle_file(
                        openislet_root,
                        gy_rel,
                        public_allowlist,
                        pinned_artifacts=pinned_artifacts,
                        require_public=True,
                    ),
                    classify_public_bundle_file(
                        openislet_root,
                        rank_rel,
                        public_allowlist,
                        pinned_artifacts=pinned_artifacts,
                        require_public=True,
                    ),
                    classify_public_bundle_file(
                        openislet_root,
                        docfacts_rel,
                        public_allowlist,
                        pinned_artifacts=pinned_artifacts,
                        require_public=True,
                    ),
                ],
            }
        ],
        "private_local_corroboration_not_in_public_bundle": private_local_corroboration,
        "disclosed_facts_only": disclosed_facts_only,
        "undisclosed_engineering_parameters": undisclosed_engineering_parameters,
        "missingness_policy_note": (
            "Distinguishes not_reported, confirmed_proprietary, conflicting, wrong_scope, pending, "
            "no_measurable_outcome, and solver_error per checks_schema_v1.VALID_MISSINGNESS_REASONS. "
            "Missing public data NEVER automatically confirm proprietary status ('confirmed_proprietary' / "
            "'proprietary_undisclosed') without explicit sponsor attestation for that parameter."
        ),
        "refused_inferences": [
            "Guessing undisclosed VX-264 membrane material, thickness, pore geometry/tortuosity, O2 permeability, packing density, or explant histology.",
            "Running an FVM pass/fail replay or awarding a quantitative replay score on guessed VX-264 parameters.",
            f"Claiming a proven clinical failure mechanism (e.g., hypoxia vs fibrosis vs cell death) from the {sponsor_date_long} sponsor announcement.",
            "Inferring confirmed proprietary status solely from public absence.",
            "Conflating an absent raw ClinicalTrials.gov resultsSection field with an observed numeric 0 or ignoring conflicting posted registry results.",
            "Conflating VX-264 (NCT05791201, IS-free macrodevice) with naked intraportal zimislecel / VX-880 (NCT04786262, PMID:40544428, systemic IS) or recruiting kidney-recipient NCT06832410.",
        ],
        "as_of_input_partition": as_of_input_partition,
        "prior_repo_exposure": prior_repo_exposure,
        "original_misses": original_misses,
        "adjudication_input": adjudication_input,
        "adjudication": adjudication,
        "claim_record": claim_record,
        "claim_validation_receipt": claim_receipt,
    }


def _build_prospective_lane() -> Dict[str, Any]:
    Draft202012Validator.check_schema(PROSPECTIVE_PRECOMMITMENT_JSON_SCHEMA_V1)
    return {
        "schema_version": PROSPECTIVE_PRECOMMITMENT_SCHEMA_VERSION,
        "strictly_separated_from_retrospective_cases": True,
        "registration_gate_status": "AWAITING_INDEPENDENT_STAGE0_OUTCOME_OWNER_AND_RFC3161_TIMESTAMP",
        "independent_timestamp_rfc3161_required": True,
        "rfc3161_standard_reference": "https://www.rfc-editor.org/rfc/rfc3161",
        "named_company_failure_leaderboard_prohibited": True,
        "pre_outcome_lock_required": True,
        "abandoned_predictions_must_be_preserved": True,
        "amendments_and_all_dispositions_must_be_published": True,
        "named_programmes_restricted_to_retrospective_notes_only": True,
        "required_precommitment_fields": list(PROSPECTIVE_PRECOMMITMENT_REQUIRED_FIELDS),
        "precommitment_json_schema": PROSPECTIVE_PRECOMMITMENT_JSON_SCHEMA_V1,
        "entry_criteria_for_first_registration": (
            "Pre-register a single mechanism-level Stage-0 claim ONLY once an independent wet-lab outcome "
            "owner exists, all 13 Astra §2.7 pre-commitment fields plus code/input SHA-256 digests are locked "
            "prior to outcome access, and an independently verifiable RFC 3161 timestamp token is archived."
        ),
        "registered_predictions": [],
        "live_odds_delta_pp": 0.0,
        "release_authorizing": False,
    }


def build_stage6_retrospective_bundle(
    *,
    openislet_root: Path = DEFAULT_OPENISLET_ROOT,
    stage1_snapshot_path: Optional[Path] = DEFAULT_STAGE1_SNAPSHOT,
) -> Dict[str, Any]:
    """Build the complete, deterministic, self-validated Stage 6 JSON bundle.

    Runs cleanly on BOTH the full local OpenIslet working tree AND a standalone
    1,036-file public-bundle-only mirror (even with ALL excluded local caches and
    Stage 1 snapshot absent). Emits `public_portable_payload_sha256` strictly over
    the public-reproducible surface so every public claim_record, run_key,
    eligibility_summary, and prospective_lane is 100% bit-for-bit identical across
    full-repo and public-only executions.
    """
    allowlist_info = load_live_public_bundle_inventory(openislet_root)
    public_allowlist: Set[str] = allowlist_info["public_allowlist"]
    pinned_artifacts: Set[str] = allowlist_info["pinned_artifacts"]

    reg_rel = "data/protocols/blueprint_spec_registry.json"
    if reg_rel not in public_allowlist:
        raise ValueError(f"PUBLIC_ALLOWLIST_VIOLATION: expected {reg_rel!r} inside public allowlist")
    reg_sha = sha256_file(openislet_root / reg_rel)

    ceg = read_json_strict(openislet_root / "data/extracted/context_evidence_graph_v1.json")
    ceg_studies = _index_ceg_studies(ceg)
    gy = read_json_strict(openislet_root / "data/graveyard/idea_graveyard_v0.5.json")
    gy_cards = _index_graveyard_cards(gy)

    # Reproducible public-bundle-only exposure search (ASTRA-R02-01)
    public_exposure_scan = scan_public_bundle_prior_exposure(
        openislet_root, public_allowlist, ceg, gy
    )
    public_candidates = public_exposure_scan["candidates_by_key"]

    # Optional excluded local ClinicalTrials.gov cache (strictly for private corroboration)
    ct_path = openislet_root / "data/raw/clinical_trials_sc_islets_specific.json"
    ct_payload: Optional[Dict[str, Any]] = read_json_strict(ct_path) if ct_path.is_file() else None

    # Optional internal Stage 1 audit pin (never alters public claims or public_portable_payload_sha256)
    stage1: Optional[Dict[str, Any]] = None
    stage1_candidates: Dict[str, Dict[str, Any]] = {}
    stage1_pin: Optional[Dict[str, Any]] = None
    if stage1_snapshot_path is not None:
        stage1 = read_json_strict(stage1_snapshot_path)
        s1_reg_sha = str((stage1.get("registry_and_source_pins") or {}).get("registry_disk_sha256") or "")
        if s1_reg_sha and s1_reg_sha != reg_sha:
            raise ValueError(
                f"STAGE6_STAGE1_REGISTRY_SHA_MISMATCH: public {reg_rel} ({reg_sha[:16]}) != Stage 1 ({s1_reg_sha[:16]})"
            )
        stage1_candidates = {
            str(c.get("candidate_key")): c
            for c in (
                ((stage1.get("stage6_exposure_and_tracer_pins") or {}).get("stage6_candidate_exposure_scan") or {}).get(
                    "candidates"
                )
                or []
            )
            if isinstance(c, Mapping)
        }
        for req_key in ("betaAir", "PEC_Direct", "VX_264"):
            if req_key not in stage1_candidates:
                raise ValueError(f"Stage 1 snapshot missing expected Stage 6 exposure entry {req_key!r}")
            s1_pub_subset = sorted(
                p for p in _collect_exposure_file_paths(stage1_candidates[req_key]) if p in public_allowlist
            )
            live_pub_hits = public_candidates[req_key]["public_bundle_matching_files"]
            if s1_pub_subset != live_pub_hits:
                raise ValueError(
                    f"STAGE6_PUBLIC_EXPOSURE_CROSSCHECK_MISMATCH:{req_key}:"
                    f"stage1_public_subset={len(s1_pub_subset)}!=live_public_scan={len(live_pub_hits)}"
                )
        git_pin = stage1.get("git_revision_pin") or {}
        stage1_pin = {
            "snapshot_filename": stage1_snapshot_path.name,
            "schema_version": stage1.get("schema_version"),
            "portable_payload_sha256": stage1.get("portable_payload_sha256"),
            "public_reproducible_stage1_payload_sha256": stage1.get(
                "public_reproducible_stage1_payload_sha256"
            ),
            "registry_disk_sha256": reg_sha,
            "science_head_commit_sha": git_pin.get("head_commit_sha"),
            "science_working_tree_dirty": git_pin.get("working_tree_dirty"),
            "decision_log_latest_decision": git_pin.get("decision_log_latest_decision"),
            "public_bundle_latest_decision": stage1.get("public_bundle_latest_decision"),
            "registry_latest_decision": git_pin.get("registry_latest_decision"),
        }

    case1 = _build_case1_beta_air(
        openislet_root,
        ceg,
        ceg_studies,
        gy_cards,
        public_candidates["betaAir"],
        public_allowlist=public_allowlist,
        pinned_artifacts=pinned_artifacts,
        internal_full_tree_exposure=stage1_candidates.get("betaAir"),
    )
    case2 = _build_case2_pec_direct(
        openislet_root,
        ceg,
        ceg_studies,
        ct_payload,
        public_candidates["PEC_Direct"],
        public_allowlist=public_allowlist,
        pinned_artifacts=pinned_artifacts,
        internal_full_tree_exposure=stage1_candidates.get("PEC_Direct"),
    )
    case3 = _build_case3_vx264(
        openislet_root,
        ceg,
        ceg_studies,
        gy_cards,
        ct_payload,
        public_candidates["VX_264"],
        public_allowlist=public_allowlist,
        pinned_artifacts=pinned_artifacts,
        internal_full_tree_exposure=stage1_candidates.get("VX_264"),
    )

    worked_cases = [case1, case2, case3]

    # Run all domain refusal, fact coherence, and public-bundle allowlist self-checks before emitting
    c1_chk = validate_beta_air_endpoint_completeness(case1)
    if not c1_chk["valid"]:
        raise ValueError(f"Case 1 self-check failed: {c1_chk['refusal_reasons']}")
    c2_chk = validate_pec_direct_denominator_and_cohort(case2)
    if not c2_chk["valid"]:
        raise ValueError(f"Case 2 self-check failed: {c2_chk['refusal_reasons']}")
    c3_chk = validate_vx264_missingness_and_no_guessed_fvm(case3)
    if not c3_chk["valid"]:
        raise ValueError(f"Case 3 self-check failed: {c3_chk['refusal_reasons']}")
    for case in worked_cases:
        exp_chk = validate_no_prior_exposure_independent_win(case)
        if not exp_chk["valid"]:
            raise ValueError(f"Exposure self-check failed for {case['case_id']}: {exp_chk['refusal_reasons']}")
        coh_chk = validate_worked_case_fact_coherence(case)
        if not coh_chk["valid"]:
            raise ValueError(f"Fact-coherence self-check failed for {case['case_id']}: {coh_chk['refusal_reasons']}")

    allowlist_chk = validate_stage6_public_bundle_allowlist(
        {"worked_cases": worked_cases}, public_allowlist
    )
    if not allowlist_chk["valid"]:
        raise ValueError(
            f"Public-bundle allowlist self-check failed: {allowlist_chk['refusal_reasons']}"
        )

    all_public_claim_paths: Set[str] = set()
    all_private_corrob_paths: Set[str] = set()
    for case in worked_cases:
        for rel in (case["claim_record"]["inputs"]["raw_source_digests"] or {}).keys():
            all_public_claim_paths.add(str(rel))
        for pf in (case.get("private_local_corroboration_not_in_public_bundle") or {}).get("files") or []:
            if isinstance(pf, Mapping) and pf.get("path"):
                all_private_corrob_paths.add(str(pf["path"]))

    eligibility_summary = compute_eligibility_summary(worked_cases)
    prospective_lane = _build_prospective_lane()

    # Cross-check public projection compatibility with Stage 2 contract using strictly public pins
    projection = cs.build_public_projection(
        release_generation=f"stage6-public-{allowlist_info['manifest_sha256'][:12]}",
        registry_sha256=reg_sha,
        records=[c["claim_record"] for c in worked_cases],
        require_evidence_payload=True,
        public_allowlist=public_allowlist,
    )

    bundle: Dict[str, Any] = {
        "schema_version": STAGE6_SCHEMA_VERSION,
        "stage": "Stage 6 — Three Worked Retrospective Case Records & Prospective Pre-Commitment Lane",
        "authority_scope": "READ_ONLY_STAGE6_RETROSPECTIVE_EVIDENCE_LEDGER",
        "live_odds_delta_pp": 0.0,
        "odds_mutation_permitted": False,
        "release_authorizing": False,
        "gpu_spend_usd": 0.0,
        "public_bundle_pin": {
            "manifest_sha256": allowlist_info["manifest_sha256"],
            "registry_path": reg_rel,
            "registry_disk_sha256": reg_sha,
            "public_allowlist_file_count": allowlist_info["public_allowlist_count"],
            "public_exposure_scan_universe_files": public_exposure_scan["scan_total_files_checked"],
        },
        "public_exposure_scan_summary": {
            "scan_scope": public_exposure_scan["scan_scope"],
            "public_allowlist_file_count": public_exposure_scan["public_allowlist_file_count"],
            "scannable_text_files_checked": public_exposure_scan["scan_total_files_checked"],
            "boundary_rule": public_exposure_scan["boundary_rule"],
            "worked_case_public_file_hits": {
                "betaAir": public_candidates["betaAir"]["public_bundle_file_hits"],
                "PEC_Direct": public_candidates["PEC_Direct"]["public_bundle_file_hits"],
                "VX_264": public_candidates["VX_264"]["public_bundle_file_hits"],
            },
            "all_hits_verified_in_public_allowlist": True,
        },
        "stage1_snapshot_pin": stage1_pin,
        "rights_and_excerpt_policy": {
            "license": "CC-BY-4.0 (OpenIslet-authored structured annotations, locators, and SHA-256 pointers only)",
            "local_dossier_cache_redistribution": "LOCAL_AUDIT_CACHE_ONLY_EXCLUDED_FROM_PUBLIC_BUNDLE",
            "long_verbatim_third_party_prose_embedded": False,
            "public_bundle_allowlist_verification": {
                "manifest_sha256": allowlist_info["manifest_sha256"],
                "live_public_bundle_file_count": allowlist_info["public_allowlist_count"],
                "public_exposure_scan_universe_files": public_exposure_scan["scan_total_files_checked"],
                "public_claim_raw_source_digest_entries_checked": allowlist_chk["public_claim_digest_paths_checked"],
                "unique_public_claim_source_files": sorted(all_public_claim_paths),
                "unique_public_claim_source_file_count": len(all_public_claim_paths),
                "excluded_files_in_public_claim_digests": 0,
                "excluded_files_mislabeled_public_bundle_included": 0,
                "all_public_claims_strictly_within_allowlist": True,
                "public_only_reproducible_without_excluded_files": True,
            },
        },
        "private_local_corroboration_not_in_public_bundle": {
            "excluded_from_public_bundle": True,
            "required_for_public_reproducibility": False,
            "private_local_corroboration_files_segregated": sorted(all_private_corrob_paths),
            "private_local_corroboration_files_count": len(all_private_corrob_paths),
            "stage1_internal_full_tree_audit_loaded": (stage1 is not None),
            "internal_full_tree_worked_case_hits": (
                {
                    "betaAir": int(stage1_candidates["betaAir"].get("total_repo_file_hits") or 0),
                    "PEC_Direct": int(stage1_candidates["PEC_Direct"].get("total_repo_file_hits") or 0),
                    "VX_264": int(stage1_candidates["VX_264"].get("total_repo_file_hits") or 0),
                }
                if stage1 is not None
                else None
            ),
        },
        "eligibility_summary": eligibility_summary,
        "worked_cases": worked_cases,
        "prospective_lane": prospective_lane,
        "stage2_public_projection_check": {
            "projection_schema_version": projection["schema_version"],
            "projection_sha256": projection["projection_sha256"],
            "public_rows_count": len(projection["public_rows"]),
            "what_is_still_unresolved_count": len(projection["what_is_still_unresolved"]),
            "live_odds_delta_pp": projection["live_odds_delta_pp"],
        },
    }

    # Hard ASTRA-R02-01 guard: zero excluded cache keys or private paths in the public reproducible surface
    public_payload_text = canonical_json_bytes(extract_public_reproducible_payload(bundle)).decode("utf-8")
    for forbidden_sub in _FORBIDDEN_PUBLIC_PAYLOAD_SUBSTRINGS:
        if forbidden_sub in public_payload_text:
            raise ValueError(
                f"PUBLIC_REPRODUCIBILITY_LEAK: forbidden private token {forbidden_sub!r} found in public Stage 6 payload"
            )

    bundle["public_portable_payload_sha256"] = canonical_public_payload_sha256(bundle)
    bundle["portable_payload_sha256"] = canonical_payload_sha256(bundle)

    # Hard privacy/portability guard: zero host user paths anywhere in emitted JSON
    rendered_text = canonical_json_bytes(bundle).decode("utf-8")
    if ("/" + "Users" + "/") in rendered_text:
        raise ValueError("Portability violation: emitted Stage 6 JSON contains a local host user path")

    return bundle


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Stage 6 read-only builder for OpenIslet /checks v1 worked retrospective cases."
    )
    parser.add_argument(
        "--openislet-root",
        type=Path,
        default=DEFAULT_OPENISLET_ROOT,
        help="Path to local OpenIslet science repository (read-only).",
    )
    parser.add_argument(
        "--website-root",
        type=Path,
        default=DEFAULT_WEBSITE_ROOT,
        help="Path to local OpenIslet-Website repository (protected read-only boundary).",
    )
    parser.add_argument(
        "--stage1-snapshot",
        type=Path,
        default=DEFAULT_STAGE1_SNAPSHOT,
        help="Path to Stage 1 reconciliation snapshot JSON (read-only).",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT_PATH,
        help="Output JSON path inside staging (never inside live repos or user-home .openislet).",
    )
    parser.add_argument(
        "--public-only",
        action="store_true",
        help="Run strictly against the public bundle allowlist without loading Stage 1 internal snapshot.",
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify existing output JSON matches freshly recomputed deterministic output byte-for-byte.",
    )
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    _refuse_repo_write(args.output, args.openislet_root, args.website_root)

    bundle = build_stage6_retrospective_bundle(
        openislet_root=args.openislet_root,
        stage1_snapshot_path=None if args.public_only else args.stage1_snapshot,
    )
    rendered = canonical_json_bytes(bundle)

    if args.check:
        if not args.output.is_file():
            sys.stderr.write(f"FAIL: Stage 6 output does not exist at {args.output}\n")
            return 1
        existing = args.output.read_bytes()
        if existing != rendered:
            sys.stderr.write(
                f"FAIL: on-disk Stage 6 output {args.output} differs from deterministic recomputation\n"
            )
            return 1
        print(
            f"OK (--check): {args.output} matches deterministic recomputation "
            f"(portable_payload_sha256={bundle['portable_payload_sha256']}, "
            f"public_portable_payload_sha256={bundle['public_portable_payload_sha256']}, "
            f"banner={bundle['eligibility_summary']['replay_banner']!r})"
        )
        return 0

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_bytes(rendered)
    print(
        f"WROTE {args.output} ({len(rendered)} bytes, "
        f"portable_payload_sha256={bundle['portable_payload_sha256']}, "
        f"public_portable_payload_sha256={bundle['public_portable_payload_sha256']}, "
        f"banner={bundle['eligibility_summary']['replay_banner']!r})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
