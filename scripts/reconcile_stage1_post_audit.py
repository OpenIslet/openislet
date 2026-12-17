#!/usr/bin/env python3
"""OpenIslet /checks v1 — Stage 1 Deterministic Read-Only Post-Audit Reconciler.

Strictly READ-ONLY against the OpenIslet science repository and
OpenIslet-Website repository. Never modifies any file in either
repository and never acquires or touches `user-home .openislet/land.lock`.

Implements Stage 1 of the OpenIslet /checks v1 Adversarial Architecture Review
(2026-12-12):
  - Pins exact git HEAD SHA, working-tree dirty state, and per-file SHA-256 digests.
  - Verifies all 13 `blueprint_spec_registry.json` `source_sha256` pins against live
    disk and `manifest.json`.
  - Preserves exact design tiers (10 published registry designs + 2 Tier-2 Open
    follow-ons = 12 topology arms) without flattening tiers or hiding archival vs v2
    or null-v2 identities (`Open-S` v1 vs v2; `Open-M` null `track2_v2_arm_id`).
  - Enumerates all 30 allowed arm-route pairs and verifies registry/topology parity.
  - Classifies all 324 (12 x 27) arm-gate pairs into mutually exclusive buckets
    (required_base, route_conditional_only, route_conditional_and_optional_module,
    optional_module_only, v090_candidate_extra_only, forbidden, and
    unclassified_in_arm_record) without silently dropping unknown applicability.
  - Reconciles all 44 graveyard rules (10 grid / 34 off-grid; BLOCK vs WARN).
  - Builds an explicit product-to-FASTA & sequence-source map across all 14 tracked
    FASTA files and 12 canonical arms, preserving unmapped/ambiguous/non-FASTA states.
  - Records open holds, prior simulations (`reported_raw_unverified`), Rule C3
    quarantine boundaries (zero raw private scores or quarantined archive hashes),
    failed CellGemma Step-0 benchmark history (`GATE-43`), export-contract gaps,
    cross-surface MCP/website parity, and exact post-audit deltas since `4bc7637`.

Run cleanly without bytecode artifacts:
    PYTHONDONTWRITEBYTECODE=1 python3 -B reconcile_stage1_post_audit.py
    PYTHONDONTWRITEBYTECODE=1 python3 -O -B reconcile_stage1_post_audit.py --check
"""

from __future__ import annotations

import argparse
import ast
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

import checks_schema_v1 as cs

SCHEMA_VERSION = "openislet_checks_stage1_reconciliation_v1.0.0"
DEFAULT_OPENISLET_ROOT = _SCRIPT_DIR.parent if (_SCRIPT_DIR.parent / "data" / "protocols" / "blueprint_spec_registry.json").is_file() else (Path.home() / "Developer" / "OpenIslet")
DEFAULT_WEBSITE_ROOT = Path.home() / "Developer" / "OpenIslet-Website"
DEFAULT_BASELINE_REF = "4bc76375fcc65cc5aea5d6db11893df3bac349a0"
DEFAULT_OUTPUT_PATH = _SCRIPT_DIR / "stage1_reconciliation_snapshot.json"

KEY_INSPECTED_SCIENCE_FILES: Tuple[str, ...] = (
    "README.md",
    "ISLET-1-BLUEPRINT.md",
    "CLAUDE.md",
    "data/protocols/blueprint_spec_registry.json",
    "data/protocols/stage0_master_gate_topology_v0.9.1.json",
    "data/extracted/stage0_master_gate_topology_verification_v0.9.1.json",
    "data/extracted/documentation_facts_v0.8.0.json",
    "data/extracted/islet1_candidate_stack_rankings.json",
    "data/extracted/context_evidence_graph_v1.json",
    "data/graveyard/idea_graveyard_v0.5.json",
    "manifest.json",
    "data/protocols/islet1_product_definitions_v0.8.0.json",
    "data/protocols/wave6_canonical_arm_manifest.json",
    "data/extracted/ws3_public_section9p1_metadata.json",
    "data/extracted/cellgemma_islet_v0_1_receipt.json",
    "docs/PROJECT-DECISIONS-LOG.md",
    "docs/IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md",
    "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md",
    "docs/IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md",
    "docs/IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md",
    "docs/GATE-43-CELLGEMMA-WARN-GUARDRAILS-AND-PILOTS-PROTOCOL.md",
    "docs/GATE-46-FTO-OPEN-TRACK-CLEARANCE-PROTOCOL.md",
    "docs/GATE-51-CD47-PHAGOCYTOSIS-WAIVER-GOVERNANCE-AND-NONWAIVABLE-PHAGOCYTOSIS-PROTOCOL.md",
    "docs/GATE-52-ONULL-INNATE-NK-MACROPHAGE-PROTOCOL.md",
    "scripts/verify_iip0070_stage0_harvest.py",
    "scripts/verify_iip0073_0076_wave.py",
    "scripts/verify_iip0077_cd47_phagocytosis_waiver_governance.py",
    "scripts/verify_track2_v2_open80.py",
    "scripts/generate_release_manifest.py",
    "tests/test_round3_supporting_boundaries.py",
    ".licenses/alphafold_kinome_LICENSE.txt",
)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def canonical_json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, sort_keys=True, ensure_ascii=False, indent=2) + "\n").encode("utf-8")


PUBLIC_BUNDLE_DECISION_SOURCES: Tuple[str, ...] = (
    "README.md",
    "ISLET-1-BLUEPRINT.md",
    "docs/GATE-46-FTO-OPEN-TRACK-CLEARANCE-PROTOCOL.md",
    "docs/GATE-51-CD47-PHAGOCYTOSIS-WAIVER-GOVERNANCE-AND-NONWAIVABLE-PHAGOCYTOSIS-PROTOCOL.md",
    "docs/GATE-52-ONULL-INNATE-NK-MACROPHAGE-PROTOCOL.md",
    "data/protocols/blueprint_spec_registry.json",
    "data/protocols/stage0_master_gate_topology_v0.9.1.json",
    "data/extracted/stage0_master_gate_topology_verification_v0.9.1.json",
    "data/extracted/documentation_facts_v0.8.0.json",
)


PUBLIC_BUNDLE_RELEASE_DECLARATION_SURFACES: Tuple[str, ...] = (
    "README.md (banner latest decision)",
    "ISLET-1-BLUEPRINT.md (banner latest decision)",
    "data/protocols/blueprint_spec_registry.json",
    "data/protocols/stage0_master_gate_topology_v0.9.1.json",
    "data/extracted/stage0_master_gate_topology_verification_v0.9.1.json",
    "data/extracted/documentation_facts_v0.8.0.json",
)


def evaluate_public_decision_declarations(
    openislet_root: Path,
    public_allowlist: Iterable[str],
) -> Dict[str, Any]:
    """Single source-bound public decision engine shared by Stage 1, Stage 4, and Stage 7 (ASTRA-R04-03).

    Reads STRICTLY from admitted public-bundle files inside the 1,036-file allowlist
    (NEVER reading excluded docs/PROJECT-DECISIONS-LOG.md or external website files).

    1. Derives `authoritative_public_latest` = max(DEC-NNN) across all admitted
       `PUBLIC_BUNDLE_DECISION_SOURCES` (the exact single value used for `release_generation`
       AND cross-surface decision parity).
    2. Separates explicit release-level declarations (README/BLUEPRINT banners, any additional
       explicit 'latest decision DEC-NNN' declarations in README/BLUEPRINT, and the 4 JSON
       latest_decision / latest_amendment_decision_id metadata fields) from historical prose citations.
    3. Compares every release-level declaration against `authoritative_public_latest` without
       requiring any hardcoded decision literal (e.g. DEC-167).
    """
    allow_set = {str(p) for p in public_allowlist}
    texts: Dict[str, str] = {}
    all_decs_by_file: Dict[str, List[int]] = {}
    all_dec_nums: set[int] = set()

    for rel in PUBLIC_BUNDLE_DECISION_SOURCES:
        if rel not in allow_set:
            raise ValueError(
                f"PUBLIC_DECISION_SOURCE_NOT_IN_ALLOWLIST: {rel!r} is outside public_allowlist"
            )
        p = openislet_root / rel
        if not p.is_file():
            raise FileNotFoundError(f"Required public decision source missing: {rel}")
        text = p.read_text(encoding="utf-8")
        texts[rel] = text
        nums = sorted({int(m.group(1)) for m in re.finditer(r"\bDEC-(\d{3})\b", text)})
        all_decs_by_file[rel] = nums
        all_dec_nums.update(nums)

    if not all_dec_nums:
        raise ValueError("Unable to derive public_bundle_latest_decision from admitted public sources")

    max_dec_num = max(all_dec_nums)
    authoritative_public_latest = f"DEC-{max_dec_num:03d}"

    reg_doc = read_json_strict(openislet_root / "data/protocols/blueprint_spec_registry.json")
    topo_doc = read_json_strict(openislet_root / "data/protocols/stage0_master_gate_topology_v0.9.1.json")
    topo_ver_doc = read_json_strict(
        openislet_root / "data/extracted/stage0_master_gate_topology_verification_v0.9.1.json"
    )
    doc_facts_doc = read_json_strict(openislet_root / "data/extracted/documentation_facts_v0.8.0.json")

    def _norm_dec(val: Any) -> Optional[str]:
        if isinstance(val, str) and re.fullmatch(r"DEC-\d{3}", val.strip()):
            return val.strip()
        return None

    readme_text = texts["README.md"]
    blueprint_text = texts["ISLET-1-BLUEPRINT.md"]

    readme_banner_m = re.search(r"latest\s+decision\s*[:=]?\s*`(DEC-\d{3})`", readme_text)
    readme_banner_dec = readme_banner_m.group(1) if readme_banner_m else None
    bp_banner_m = re.search(r"latest\s+decision\s*[:=]?\s*`(DEC-\d{3})`", blueprint_text)
    bp_banner_dec = bp_banner_m.group(1) if bp_banner_m else None

    release_declarations: Dict[str, Optional[str]] = {
        "README.md (banner latest decision)": readme_banner_dec,
        "ISLET-1-BLUEPRINT.md (banner latest decision)": bp_banner_dec,
        "data/protocols/blueprint_spec_registry.json": _norm_dec(
            (reg_doc.get("versioning") or {}).get("latest_decision")
        ),
        "data/protocols/stage0_master_gate_topology_v0.9.1.json": _norm_dec(
            topo_doc.get("latest_amendment_decision_id")
        ),
        "data/extracted/stage0_master_gate_topology_verification_v0.9.1.json": _norm_dec(
            topo_ver_doc.get("latest_amendment_decision_id")
        ),
        "data/extracted/documentation_facts_v0.8.0.json": _norm_dec(
            ((doc_facts_doc.get("blueprint_spec_registry") or {}).get("versioning") or {}).get("latest_decision")
        ),
    }

    for rel_md, md_text, banner_val in (
        ("README.md", readme_text, readme_banner_dec),
        ("ISLET-1-BLUEPRINT.md", blueprint_text, bp_banner_dec),
    ):
        extra_explicit = sorted(
            {
                m.group(1)
                for m in re.finditer(r"\blatest\s+decision\s*[:=]?\s*`?(DEC-\d{3})`?\b", md_text, flags=re.IGNORECASE)
                if m.group(1) != banner_val
            },
            key=lambda s: int(s.split("-")[1]),
        )
        for extra_dec in extra_explicit:
            release_declarations[f"{rel_md} (explicit latest-decision declaration: {extra_dec})"] = extra_dec

    surfaces_compared = sorted(release_declarations.keys())
    matched_surfaces = sorted(
        surf for surf, dec in release_declarations.items() if dec == authoritative_public_latest
    )
    lagging_surfaces = sorted(
        surf for surf, dec in release_declarations.items() if dec != authoritative_public_latest
    )
    missing_surfaces = sorted(surf for surf, dec in release_declarations.items() if dec is None)
    lagging_decision_values = sorted(
        {str(release_declarations[surf]) for surf in lagging_surfaces if release_declarations[surf] is not None},
        key=lambda s: int(s.split("-")[1]) if re.fullmatch(r"DEC-\d{3}", s) else 0,
    )
    public_latest_citing_files = sorted(
        rel for rel in PUBLIC_BUNDLE_DECISION_SOURCES if max_dec_num in all_decs_by_file[rel]
    )
    historical_reference_files = sorted(
        rel for rel in PUBLIC_BUNDLE_DECISION_SOURCES if any(d < max_dec_num for d in all_decs_by_file[rel])
    )
    contradiction_detected = len(lagging_surfaces) > 0

    return {
        "authoritative_public_latest": authoritative_public_latest,
        "public_latest_citing_files": public_latest_citing_files,
        "historical_reference_files": historical_reference_files,
        "release_declarations": {k: release_declarations[k] for k in surfaces_compared},
        "surfaces_compared": surfaces_compared,
        "matched_surfaces": matched_surfaces,
        "lagging_surfaces": lagging_surfaces,
        "missing_declaration_surfaces": missing_surfaces,
        "lagging_decision_values": lagging_decision_values,
        "checked_surface_count": len(surfaces_compared),
        "matched_surface_count": len(matched_surfaces),
        "lagging_surface_count": len(lagging_surfaces),
        "contradiction_detected": contradiction_detected,
    }


def compute_public_bundle_latest_decision(
    openislet_root: Path,
    public_allowlist: Iterable[str],
) -> str:
    """Derive the latest DEC-NNN identifier strictly from admitted public-bundle documents
    inside the 1,036-file allowlist (NEVER reading excluded docs/PROJECT-DECISIONS-LOG.md)."""
    return str(evaluate_public_decision_declarations(openislet_root, public_allowlist)["authoritative_public_latest"])


PUBLIC_STAGE1_PROJECTION_SECTIONS: Tuple[str, ...] = (
    "registry_and_source_pins",
    "design_tiers",
    "stage0_gate_topology",
    "stage0_topology_verifier_receipt_pin",
    "graveyard_rules",
    "product_to_fasta_and_sequence_map",
    "ring1_multitier_denominators",
    "open_holds",
    "failed_benchmark_history",
    "prior_simulations_and_rule_c3",
)


def compute_public_reproducible_stage1_payload(
    snapshot: Mapping[str, Any],
    public_allowlist: Iterable[str],
) -> Dict[str, Any]:
    """Extract strictly public-bundle-only Stage 1 inputs/counts/topology for public pinning.

    Excludes non-allowlist `inspected_file_sha256` entries (e.g. CLAUDE.md,
    docs/PROJECT-DECISIONS-LOG.md, islet1_candidate_stack_rankings.json, data/dossiers/*),
    non-semantic local git annotations (`git_revision_pin.note`, working-tree dirty status),
    private-only contradictions, and cross-repo website checks (ASTRA-R02-02 / ASTRA-R03-01).
    """
    allow_set = {str(p) for p in public_allowlist}
    inspected_raw = snapshot.get("inspected_file_sha256")
    if not isinstance(inspected_raw, Mapping):
        raise ValueError("Stage 1 snapshot missing inspected_file_sha256 mapping")
    public_inspected = {
        str(k): str(v)
        for k, v in sorted(inspected_raw.items())
        if str(k) in allow_set
    }
    payload: Dict[str, Any] = {
        "schema_version": snapshot.get("schema_version"),
        "authority_scope": "READ_ONLY_STAGE1_PUBLIC_REPRODUCIBLE_PROJECTION",
        "release_authorizing": snapshot.get("release_authorizing"),
        "live_odds_delta_pp": snapshot.get("live_odds_delta_pp"),
        "gpu_spend_usd": snapshot.get("gpu_spend_usd"),
        "public_bundle_allowlist_count": len(allow_set),
        "public_bundle_latest_decision": snapshot.get("public_bundle_latest_decision"),
        "public_inspected_file_sha256": public_inspected,
    }
    for sec in PUBLIC_STAGE1_PROJECTION_SECTIONS:
        if sec not in snapshot:
            raise ValueError(f"Stage 1 snapshot missing public projection section {sec!r}")
        payload[sec] = snapshot[sec]
    return payload


def compute_public_reproducible_stage1_payload_sha256(
    snapshot: Mapping[str, Any],
    public_allowlist: Iterable[str],
) -> str:
    return cs.canonical_sha256(compute_public_reproducible_stage1_payload(snapshot, public_allowlist))


def canonical_payload_sha256(obj: Mapping[str, Any]) -> str:
    stripped = {k: v for k, v in obj.items() if k != "portable_payload_sha256"}
    compact = json.dumps(stripped, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    return sha256_bytes(compact)


def _strict_no_dup_pairs(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key detected: {k!r}")
        out[k] = v
    return out


def read_json_strict(path: Path) -> Any:
    text = path.read_text(encoding="utf-8")
    return json.loads(text, object_pairs_hook=_strict_no_dup_pairs)


def _git_readonly(repo: Path, args: Sequence[str]) -> Tuple[int, str]:
    proc = subprocess.run(
        ["git", "-C", str(repo), *args],
        capture_output=True,
        text=True,
        check=False,
    )
    return proc.returncode, proc.stdout


def inspect_git_state(
    repo: Path,
    baseline_ref: str,
    latest_decision: Optional[str] = None,
    decision_log_latest_decision: Optional[str] = None,
) -> Dict[str, Any]:
    rc_head, out_head = _git_readonly(repo, ["rev-parse", "HEAD"])
    if rc_head != 0:
        raise RuntimeError(f"Unable to read git HEAD in {repo}")
    head_sha = out_head.strip()

    rc_base, out_base = _git_readonly(repo, ["rev-parse", baseline_ref])
    baseline_sha = out_base.strip() if rc_base == 0 else None

    rc_branch, out_branch = _git_readonly(repo, ["rev-parse", "--abbrev-ref", "HEAD"])
    branch = out_branch.strip() if rc_branch == 0 else "UNKNOWN"

    rc_status, out_status = _git_readonly(repo, ["status", "--porcelain", "-uall"])
    if rc_status != 0:
        raise RuntimeError(f"Unable to read git status in {repo}")
    status_lines = [ln for ln in out_status.splitlines() if ln.strip()]

    modified_tracked: List[str] = []
    untracked: List[str] = []
    other_status: List[str] = []
    for ln in status_lines:
        code = ln[:2]
        rel = ln[3:].strip()
        if code == "??":
            untracked.append(rel)
        elif "M" in code or "A" in code or "D" in code or "R" in code:
            modified_tracked.append(rel)
        else:
            other_status.append(ln)

    key_modified = sorted(p for p in modified_tracked if p in set(KEY_INSPECTED_SCIENCE_FILES))
    study_json_modified_count = sum(
        1 for p in modified_tracked if re.match(r"^data/extracted/[0-9]+\.json$", p)
    )

    eff_dec = decision_log_latest_decision or latest_decision or "uncommitted"
    reg_dec = latest_decision or "UNKNOWN"
    lag_clause = (
        f"; blueprint_spec_registry.json version tag still lags at {reg_dec}"
        if decision_log_latest_decision and latest_decision and decision_log_latest_decision != latest_decision
        else ""
    )

    return {
        "repo_label": repo.name,
        "branch": branch,
        "head_commit_sha": head_sha,
        "baseline_commit_sha": baseline_sha,
        "head_matches_baseline_commit": (head_sha == baseline_sha),
        "decision_log_latest_decision": decision_log_latest_decision,
        "registry_latest_decision": latest_decision,
        "working_tree_dirty": len(status_lines) > 0,
        "working_tree_total_status_entries": len(status_lines),
        "working_tree_modified_tracked_count": len(modified_tracked),
        "working_tree_untracked_count": len(untracked),
        "working_tree_untracked_files": sorted(untracked),
        "working_tree_modified_study_json_count": study_json_modified_count,
        "working_tree_modified_key_inspected_files": key_modified,
        "note": (
            f"Post-audit changes (through {eff_dec}{lag_clause}) currently reside in the uncommitted "
            f"working tree on top of HEAD commit {(baseline_sha or head_sha)[:7]}. Both HEAD SHA and live "
            "working-tree file SHA-256 digests are pinned explicitly so Stage 1 cannot conflate committed "
            "HEAD with post-audit disk state."
            if len(status_lines) > 0 and head_sha == baseline_sha
            else "Git HEAD and working-tree state pinned verbatim."
        ),
    }


def _collect_all_dict_keys(obj: Any, acc: set[str]) -> None:
    if isinstance(obj, dict):
        for k, v in obj.items():
            acc.add(k)
            _collect_all_dict_keys(v, acc)
    elif isinstance(obj, list):
        for item in obj:
            _collect_all_dict_keys(item, acc)


def audit_registry_keys_and_source_pins(
    repo: Path,
    registry: Mapping[str, Any],
    manifest: Mapping[str, Any],
) -> Dict[str, Any]:
    all_keys: set[str] = set()
    _collect_all_dict_keys(registry, all_keys)

    absent_proposed_keys = [
        "design_id",
        "variant_id",
        "locus_id",
        "sequence_sha256",
        "construct_sha256",
        "protocol_sha256",
        "route_sha256",
    ]
    proposed_key_presence = {k: (k in all_keys) for k in absent_proposed_keys}

    artifacts = manifest.get("artifacts", {})
    source_pins = registry.get("source_sha256", {})
    pin_checks: List[Dict[str, Any]] = []
    all_disk_match = True
    all_manifest_match = True
    has_constructs_path_in_source_pins = False

    for rel_path in sorted(source_pins.keys()):
        expected = source_pins[rel_path]
        if rel_path.startswith("data/constructs/"):
            has_constructs_path_in_source_pins = True
        disk_path = repo / rel_path
        disk_exists = disk_path.is_file()
        disk_sha = sha256_file(disk_path) if disk_exists else None
        man_entry = artifacts.get(rel_path)
        man_sha = man_entry.get("sha256") if isinstance(man_entry, dict) else None
        disk_ok = disk_exists and (disk_sha == expected)
        man_ok = man_sha == expected
        if not disk_ok:
            all_disk_match = False
        if not man_ok:
            all_manifest_match = False
        pin_checks.append(
            {
                "path": rel_path,
                "registry_expected_sha256": expected,
                "disk_sha256": disk_sha,
                "manifest_sha256": man_sha,
                "disk_matches_registry": disk_ok,
                "manifest_matches_registry": man_ok,
            }
        )

    reg_path = "data/protocols/blueprint_spec_registry.json"
    reg_disk_sha = sha256_file(repo / reg_path)
    reg_man_sha = (
        artifacts.get(reg_path, {}).get("sha256")
        if isinstance(artifacts.get(reg_path), dict)
        else None
    )

    return {
        "registry_path": reg_path,
        "registry_disk_sha256": reg_disk_sha,
        "registry_manifest_sha256": reg_man_sha,
        "registry_disk_matches_manifest": (reg_disk_sha == reg_man_sha),
        "registry_versioning": dict(registry.get("versioning", {})),
        "registry_counts": dict(registry.get("counts", {})),
        "source_pin_count": len(pin_checks),
        "all_source_pins_match_disk": all_disk_match,
        "all_source_pins_match_manifest": all_manifest_match,
        "source_pins_contain_data_constructs_path": has_constructs_path_in_source_pins,
        "proposed_nonexistent_key_presence": proposed_key_presence,
        "canonical_existing_identifier_fields": [
            "canonical_id",
            "track2_v2_arm_id",
            "product_id",
            "product_variant_id",
            "iip0069_v1_archival_product_id_not_interchangeable_with_v2",
            "v090_hygiene_candidate_id",
            "legacy_aliases",
            "selector",
        ],
        "source_pin_verifications": pin_checks,
    }


def reconcile_design_tiers(
    registry: Mapping[str, Any],
    topology: Mapping[str, Any],
) -> Dict[str, Any]:
    catalog = registry["design_catalog"]
    open_core = catalog["open_track"]["core_public_families"]
    open_followons = catalog["open_track"]["track2_v2_staged_followons"]
    ref_core = catalog["reference_track"]["core_3"]
    ref_staged = catalog["reference_track"]["staged_3"]
    arm_matrix = topology["arm_applicability_matrix"]

    tiers: Dict[str, List[str]] = {}
    records: List[Dict[str, Any]] = []

    def _add(entry: Mapping[str, Any], catalog_bucket: str) -> None:
        cid = str(entry["canonical_id"])
        tier = str(entry["tier"])
        tiers.setdefault(tier, []).append(cid)
        topo_arm = arm_matrix.get(cid)
        if topo_arm is None:
            raise ValueError(f"Registry design {cid!r} missing from topology arm_applicability_matrix")

        reg_routes = list(entry.get("allowed_routes", []))
        topo_routes = list(topo_arm.get("allowed_routes", []))
        records.append(
            {
                "canonical_id": cid,
                "track": str(entry["track"]),
                "tier": tier,
                "registry_catalog_bucket": catalog_bucket,
                "counted_in_registry_published_designs_10": catalog_bucket != "open_track.track2_v2_staged_followons",
                "product_id": topo_arm.get("product_id") or entry.get("product_id"),
                "track2_v2_arm_id": entry.get("track2_v2_arm_id") if "track2_v2_arm_id" in entry else topo_arm.get("track2_v2_arm_id"),
                "track2_v2_arm_id_is_null": (
                    entry.get("track2_v2_arm_id") is None if "track2_v2_arm_id" in entry else None
                ),
                "archival_non_interchangeable_product_id": topo_arm.get(
                    "iip0069_v1_archival_product_id_not_interchangeable_with_v2"
                ),
                "v090_hygiene_candidate_id": entry.get("v090_hygiene_candidate_id")
                or topo_arm.get("v090_hygiene_candidate_id"),
                "legacy_aliases": list(entry.get("legacy_aliases", [])),
                "cell_origin": entry.get("cell_origin"),
                "home_route": entry.get("home_route"),
                "allowed_routes": reg_routes,
                "routes_match_topology_exact": (reg_routes == topo_routes),
                "route_policy": entry.get("route_policy") or topo_arm.get("route_policy"),
                "licence_status": entry.get("licence_status"),
                "deferred_deliverable": entry.get("deferred_deliverable"),
                "gating_condition": entry.get("gating_condition"),
            }
        )

    for e in open_core:
        _add(e, "open_track.core_public_families")
    for e in open_followons:
        _add(e, "open_track.track2_v2_staged_followons")
    for e in ref_core:
        _add(e, "reference_track.core_3")
    for e in ref_staged:
        _add(e, "reference_track.staged_3")

    if len(records) != len(arm_matrix):
        raise ValueError(
            f"Design count mismatch: registry total arms={len(records)} vs topology={len(arm_matrix)}"
        )

    records_by_id = {r["canonical_id"]: r for r in records}
    non_interchangeable: List[Dict[str, Any]] = []
    if "Open-S" in records_by_id:
        os_rec = records_by_id["Open-S"]
        non_interchangeable.append(
            {
                "canonical_id": "Open-S",
                "active_v2_product_id": os_rec["product_id"],
                "archival_v1_product_id": os_rec["archival_non_interchangeable_product_id"],
                "rule": "Archival v1 evidence MUST NOT be inherited by active v2 product.",
            }
        )
    if "Open-M" in records_by_id:
        om_rec = records_by_id["Open-M"]
        non_interchangeable.append(
            {
                "canonical_id": "Open-M",
                "track2_v2_arm_id": om_rec["track2_v2_arm_id"],
                "valid_separate_product_id": om_rec["product_id"],
                "rule": (
                    "Null track2_v2_arm_id MUST NOT be hashed into a shared key or fallback-joined; "
                    f"preserve {om_rec['product_id']}."
                ),
            }
        )
    if "A" in records_by_id:
        a_rec = records_by_id["A"]
        non_interchangeable.append(
            {
                "canonical_id": "A",
                "governed_v080_product_id": a_rec["product_id"],
                "separately_versioned_v090_candidate_id": a_rec["v090_hygiene_candidate_id"],
                "rule": "v0.8.0 frozen reference and v0.9.0 TBP candidate are distinct revisions (GATE-34 applies only to v0.9.0 candidate).",
            }
        )

    return {
        "registry_published_designs_total": int(registry["counts"]["published_designs_total"]),
        "registry_open_core_public_families_count": len(open_core),
        "registry_open_staged_followons_count": len(open_followons),
        "registry_reference_core_count": len(ref_core),
        "registry_reference_staged_count": len(ref_staged),
        "topology_total_arms_count": len(arm_matrix),
        "layer1_grid_candidates_total": int(registry["counts"]["designs_grid_total"]),
        "layer1_grid_feasible": int(registry["counts"]["designs_feasible"]),
        "layer1_grid_blocked": int(registry["counts"]["designs_blocked"]),
        "tier_groups": {k: tiers[k] for k in sorted(tiers.keys())},
        "all_arm_routes_match_topology": all(r["routes_match_topology_exact"] for r in records),
        "non_interchangeable_identity_boundaries": non_interchangeable,
        "arms": records,
    }


def classify_topology_matrix(topology: Mapping[str, Any]) -> Dict[str, Any]:
    gates = list(topology["gates"])
    gate_ids = [str(g["gate_id"]) for g in gates]
    gate_id_set = set(gate_ids)
    arm_matrix = topology["arm_applicability_matrix"]

    frozen_core_gates = [g["gate_id"] for g in gates if g.get("gate_class") == "FROZEN_CORE"]
    companion_gates = [g["gate_id"] for g in gates if g.get("gate_class") == "STAGE0_COMPANION"]
    legacy_only_gates = [g["gate_id"] for g in gates if g.get("legacy_only") is True]
    forbidden_w6_gates = [g["gate_id"] for g in gates if g.get("forbidden_on_wave6_plus") is True]
    research_gates = [
        g["gate_id"]
        for g in gates
        if "RESEARCH" in str(g.get("authority_scope", "")).upper()
    ]
    legal_fto_gates = [
        g["gate_id"]
        for g in gates
        if "FTO" in str(g.get("authority_scope", "")).upper()
        or "FTO" in str(g.get("canonical_name", "")).upper()
    ]

    arm_route_pairs: List[Dict[str, Any]] = []
    arm_gate_pairs_summary: List[Dict[str, Any]] = []
    exclusive_counts: Dict[str, int] = {
        "required_base": 0,
        "route_conditional_only": 0,
        "route_conditional_and_optional_module": 0,
        "optional_module_only": 0,
        "v090_candidate_extra_only": 0,
        "forbidden": 0,
        "unclassified_in_arm_record": 0,
    }
    dual_classified_pairs: List[Dict[str, Any]] = []
    unclassified_by_gate: Dict[str, List[str]] = {}
    per_arm_breakdown: Dict[str, Dict[str, Any]] = {}
    route_conditional_subgates_total = 0

    for arm_id, arm in arm_matrix.items():
        allowed_routes = list(arm.get("allowed_routes", []))
        allowed_route_set = set(allowed_routes)
        rcond_map = arm.get("route_conditional_gates") or {}
        rsub_map = arm.get("route_conditional_subgates") or {}
        extra_rcond_routes = sorted(set(rcond_map.keys()) - allowed_route_set)
        extra_rsub_routes = sorted(set(rsub_map.keys()) - allowed_route_set)
        if extra_rcond_routes or extra_rsub_routes:
            raise ValueError(
                f"Arm {arm_id} declares conditional gates on unallowed routes: "
                f"route_conditional_gates={extra_rcond_routes}, route_conditional_subgates={extra_rsub_routes}"
            )
        opt_map = arm.get("optional_module_gates") or {}
        v090_extra = set(arm.get("v090_candidate_extra_gates") or [])
        req_set = set(arm.get("required_base_gates") or [])
        forb_set = set(arm.get("forbidden_gates") or [])

        rcond_set: set[str] = set()
        for r in allowed_routes:
            rc_gates = list(rcond_map.get(r, []))
            rcond_set.update(rc_gates)
            sub_gates = list(rsub_map.get(r, []))
            route_conditional_subgates_total += len(sub_gates)
            arm_route_pairs.append(
                {
                    "arm_id": arm_id,
                    "product_id": arm.get("product_id"),
                    "route_id": r,
                    "is_home_route": (r == arm.get("home_route")),
                    "route_policy": arm.get("route_policy"),
                    "route_conditional_gates": rc_gates,
                    "route_conditional_subgates": sub_gates,
                }
            )

        opt_set: set[str] = set()
        gate_to_opt_modules: Dict[str, List[str]] = {}
        for mod_name, gl in opt_map.items():
            for g in gl:
                opt_set.add(g)
                gate_to_opt_modules.setdefault(g, []).append(mod_name)

        gate_to_routes: Dict[str, List[str]] = {}
        for r, gl in rcond_map.items():
            for g in gl:
                gate_to_routes.setdefault(g, []).append(r)

        arm_counts = {k: 0 for k in exclusive_counts}
        for g in gate_ids:
            in_req = g in req_set
            in_rcond = g in rcond_set
            in_opt = g in opt_set
            in_v090 = g in v090_extra
            in_forb = g in forb_set

            flags = [
                name
                for name, present in (
                    ("required_base", in_req),
                    ("route_conditional", in_rcond),
                    ("optional_module", in_opt),
                    ("v090_candidate_extra", in_v090),
                    ("forbidden", in_forb),
                )
                if present
            ]

            if not flags:
                bucket = "unclassified_in_arm_record"
                unclassified_by_gate.setdefault(g, []).append(arm_id)
            elif flags == ["required_base"]:
                bucket = "required_base"
            elif flags == ["route_conditional"]:
                bucket = "route_conditional_only"
            elif flags == ["route_conditional", "optional_module"]:
                bucket = "route_conditional_and_optional_module"
                dual_classified_pairs.append(
                    {
                        "arm_id": arm_id,
                        "gate_id": g,
                        "routes": sorted(gate_to_routes.get(g, [])),
                        "optional_modules": sorted(gate_to_opt_modules.get(g, [])),
                    }
                )
            elif flags == ["optional_module"]:
                bucket = "optional_module_only"
            elif flags == ["v090_candidate_extra"]:
                bucket = "v090_candidate_extra_only"
            elif flags == ["forbidden"]:
                bucket = "forbidden"
            else:
                raise ValueError(f"Unexpected overlapping gate classification on ({arm_id}, {g}): {flags}")

            exclusive_counts[bucket] += 1
            arm_counts[bucket] += 1
            arm_gate_pairs_summary.append(
                {
                    "arm_id": arm_id,
                    "gate_id": g,
                    "classification": bucket,
                    "routes": sorted(gate_to_routes.get(g, [])),
                    "optional_modules": sorted(gate_to_opt_modules.get(g, [])),
                }
            )

        referenced = req_set | rcond_set | opt_set | v090_extra | forb_set
        unknown_gate_refs = sorted(referenced - gate_id_set)
        if unknown_gate_refs:
            raise ValueError(f"Arm {arm_id} references unregistered gates: {unknown_gate_refs}")

        per_arm_breakdown[arm_id] = {
            "track": arm.get("track"),
            "product_id": arm.get("product_id"),
            "allowed_routes_count": len(allowed_routes),
            "allowed_routes": allowed_routes,
            "counts": arm_counts,
            "sum_check": sum(arm_counts.values()),
        }

    total_pairs = len(arm_matrix) * len(gates)
    if sum(exclusive_counts.values()) != total_pairs:
        raise ValueError(
            f"Classification sum {sum(exclusive_counts.values())} != expected {total_pairs}"
        )

    historical_overlay = topology.get("historical_replay_overlay")
    wave7_module_scopes = topology.get("wave7_module_scopes")
    wave7_route_tracks = topology.get("wave7_route_tracks")

    return {
        "schema_version": topology.get("schema_version"),
        "decision_id": topology.get("decision_id"),
        "latest_amendment_decision_id": topology.get("latest_amendment_decision_id"),
        "governance_mode": dict(topology.get("governance_mode", {})),
        "gate_inventory": {
            "total_gates": len(gates),
            "frozen_core_count": len(frozen_core_gates),
            "frozen_core_gates": frozen_core_gates,
            "stage0_companion_count": len(companion_gates),
            "stage0_companion_gates": companion_gates,
            "legacy_only_gates": legacy_only_gates,
            "forbidden_on_wave6_plus_gates": forbidden_w6_gates,
            "research_pilot_gates": research_gates,
            "legal_fto_gates": legal_fto_gates,
        },
        "allowed_arm_route_pairs_count": len(arm_route_pairs),
        "route_conditional_subgate_bindings_count": route_conditional_subgates_total,
        "allowed_arm_route_pairs": arm_route_pairs,
        "arm_gate_matrix_total_pairs": total_pairs,
        "arm_gate_exclusive_counts": exclusive_counts,
        "forbidden_share_pct": round(100.0 * exclusive_counts["forbidden"] / total_pairs, 2),
        "dual_classified_pairs": dual_classified_pairs,
        "unclassified_in_arm_record_by_gate": {
            g: unclassified_by_gate[g] for g in sorted(unclassified_by_gate.keys())
        },
        "per_arm_breakdown": per_arm_breakdown,
        "arm_gate_matrix_324": arm_gate_pairs_summary,
        "historical_replay_overlay": historical_overlay,
        "wave7_module_scopes": wave7_module_scopes,
        "wave7_route_tracks": wave7_route_tracks,
    }


def reconcile_graveyard(graveyard: Mapping[str, Any]) -> Dict[str, Any]:
    grid_entries = list(graveyard["graveyard_entries"])
    offgrid_guardrails = list(graveyard["off_grid_molecular_dead_end_guardrails"]["guardrails"])

    def _count_sevs(items: Sequence[Mapping[str, Any]]) -> Dict[str, int]:
        counts: Dict[str, int] = {}
        for item in items:
            sev = str(item.get("severity_level", "UNKNOWN"))
            counts[sev] = counts.get(sev, 0) + 1
        return {k: counts[k] for k in sorted(counts.keys())}

    grid_sevs = _count_sevs(grid_entries)
    offgrid_sevs = _count_sevs(offgrid_guardrails)
    combined_sevs: Dict[str, int] = {}
    for k in sorted(set(grid_sevs) | set(offgrid_sevs)):
        combined_sevs[k] = grid_sevs.get(k, 0) + offgrid_sevs.get(k, 0)

    return {
        "schema_version": graveyard.get("schema_version"),
        "total_rules": len(grid_entries) + len(offgrid_guardrails),
        "grid_rules_count": len(grid_entries),
        "offgrid_rules_count": len(offgrid_guardrails),
        "grid_severity_counts": grid_sevs,
        "offgrid_severity_counts": offgrid_sevs,
        "total_severity_counts": combined_sevs,
        "warn_preservation_policy": (
            "An exact match to a precautionary WARN rule remains WARN; never promoted to BLOCK "
            "and never treated as biological ground truth."
        ),
    }


def build_product_to_fasta_map(
    repo: Path,
    registry: Mapping[str, Any],
    topology: Mapping[str, Any],
    manifest: Mapping[str, Any],
    product_defs: Mapping[str, Any],
    ws3_public: Mapping[str, Any],
) -> Dict[str, Any]:
    constructs_dir = repo / "data/constructs"
    fasta_paths = sorted(constructs_dir.glob("*.fasta"))
    manifest_artifacts = manifest.get("artifacts", {})

    # Pre-read protocol files and extracted JSONs once for deterministic reference scanning.
    protocol_texts: Dict[str, str] = {
        str(p.relative_to(repo)): p.read_text(encoding="utf-8", errors="replace")
        for p in sorted((repo / "data/protocols").glob("*.json"))
    }
    extracted_texts: Dict[str, str] = {
        str(p.relative_to(repo)): p.read_text(encoding="utf-8", errors="replace")
        for p in sorted((repo / "data/extracted").glob("*.json"))
    }

    # Build direct product_variant_id -> fasta hits from islet1_product_definitions_v0.8.0.json
    pdef_products = list(product_defs.get("products", []))
    pdef_by_id: Dict[str, Mapping[str, Any]] = {
        str(p["product_variant_id"]): p for p in pdef_products
    }
    fasta_to_pdef_variants: Dict[str, List[str]] = {}
    for p in pdef_products:
        pid = str(p["product_variant_id"])
        blob = json.dumps(p, sort_keys=True)
        for fp in fasta_paths:
            if fp.name in blob:
                fasta_to_pdef_variants.setdefault(fp.name, []).append(pid)

    fasta_records: List[Dict[str, Any]] = []
    for fp in fasta_paths:
        rel = str(fp.relative_to(repo))
        raw = fp.read_bytes()
        h = sha256_bytes(raw)
        headers = [
            line[1:].strip()
            for line in raw.decode("utf-8", errors="replace").splitlines()
            if line.startswith(">")
        ]
        proto_refs = sorted(k for k, txt in protocol_texts.items() if fp.name in txt)
        extr_refs = sorted(k for k, txt in extracted_texts.items() if fp.name in txt)
        pdef_variants = sorted(fasta_to_pdef_variants.get(fp.name, []))
        in_manifest = rel in manifest_artifacts
        man_sha = (
            manifest_artifacts[rel].get("sha256")
            if in_manifest and isinstance(manifest_artifacts[rel], dict)
            else None
        )

        if pdef_variants:
            mapping_state = "mapped_to_product_variant_ids_in_product_definitions"
        elif proto_refs:
            mapping_state = "referenced_in_protocol_side_contracts_or_decision_tree_not_canonical_arm_1to1"
        elif extr_refs:
            mapping_state = "unmapped_in_protocols_extracted_or_archival_only"
        else:
            mapping_state = "unmapped_orphan"

        fasta_records.append(
            {
                "path": rel,
                "filename": fp.name,
                "bytes": len(raw),
                "sha256": h,
                "in_manifest": in_manifest,
                "manifest_sha256_matches": (man_sha == h),
                "fasta_record_count": len(headers),
                "first_record_header": headers[0] if headers else None,
                "mapping_state": mapping_state,
                "mapped_product_variant_ids": pdef_variants,
                "protocol_references": proto_refs,
                "extracted_references_count": len(extr_refs),
            }
        )

    # Canonical 12-arm sequence-source mapping (explicitly preserving unmapped / non-FASTA / deferred states!)
    ws3_donors = set((ws3_public.get("locked_donors_7_plus_1_backup") or {}).keys())
    arm_matrix = topology["arm_applicability_matrix"]
    reg_entries: Dict[str, Mapping[str, Any]] = {}
    for bucket in (
        registry["design_catalog"]["open_track"]["core_public_families"],
        registry["design_catalog"]["open_track"]["track2_v2_staged_followons"],
        registry["design_catalog"]["reference_track"]["core_3"],
        registry["design_catalog"]["reference_track"]["staged_3"],
    ):
        for item in bucket:
            reg_entries[str(item["canonical_id"])] = item

    arm_sequence_map: List[Dict[str, Any]] = []
    for arm_id, topo_arm in arm_matrix.items():
        pid = topo_arm.get("product_id")
        reg_e = reg_entries[arm_id]
        track = str(topo_arm["track"])
        pdef_entry = pdef_by_id.get(str(pid)) if pid is not None else None

        if track == "reference":
            direct_fasta_hits = [
                f["path"]
                for f in fasta_records
                if pid in f["mapped_product_variant_ids"]
            ]
            mat_status = (
                pdef_entry.get("sequence_materialization_status")
                if pdef_entry is not None
                else "NOT_REGISTERED_IN_PRODUCT_DEFINITIONS"
            )
            exec_supported = (
                pdef_entry.get("execution_supported")
                if pdef_entry is not None
                else False
            )
            arm_sequence_map.append(
                {
                    "arm_id": arm_id,
                    "product_id": pid,
                    "track": track,
                    "direct_fasta_files_in_product_definition": direct_fasta_hits,
                    "product_definition_materialization_status": mat_status,
                    "product_definition_execution_supported": exec_supported,
                    "sequence_binding_state": (
                        "DIRECT_FASTA_BOUND"
                        if direct_fasta_hits
                        else (
                            "UNMAPPED_NOT_MATERIALIZED_SEPARATE_DONOR_LEDGER_REQUIRED"
                            if mat_status == "NOT_MATERIALIZED_SEPARATE_DONOR_LEDGER_REQUIRED"
                            else "AMBIGUOUS_NO_DIRECT_1TO1_FASTA_ON_CANONICAL_PRODUCT_ID"
                        )
                    ),
                    "notes": (
                        "Canonical v0.9.0 / v0.8.0 reference product entry in islet1_product_definitions_v0.8.0.json "
                        "does not carry a direct single FASTA path; component/comparator FASTAs live in data/constructs/ "
                        "under distinct product_variant_ids or side contracts and MUST NOT be silently fallback-joined."
                    ),
                }
            )
        else:
            diploid_occ = reg_e.get("diploid_occupancy")
            if isinstance(diploid_occ, dict):
                donors_in_ws3 = sorted(v for v in diploid_occ.values() if v in ws3_donors)
                donors_missing_ws3 = sorted(v for v in diploid_occ.values() if v not in ws3_donors)
            else:
                donors_in_ws3 = []
                donors_missing_ws3 = []
            deferred = reg_e.get("deferred_deliverable")
            if arm_id == "Open-M":
                seq_state = "UNMAPPED_NO_FASTA_NO_WS3_DONOR_SEPARATE_IIP0069_PRODUCT"
            elif deferred:
                seq_state = "PARTIAL_JSON_DONORS_IN_WS3_PLUS_DEFERRED_FOLLOWON_DONOR_NO_FASTA"
            elif donors_in_ws3 and not donors_missing_ws3:
                seq_state = "JSON_DONOR_REGISTRY_IN_WS3_ZERO_FASTA_IN_DATA_CONSTRUCTS"
            else:
                seq_state = "UNRESOLVED_OPEN_TRACK_SEQUENCE_SOURCE"
            arm_sequence_map.append(
                {
                    "arm_id": arm_id,
                    "product_id": pid,
                    "track2_v2_arm_id": reg_e.get("track2_v2_arm_id"),
                    "track": track,
                    "direct_fasta_files_in_data_constructs": [],
                    "ws3_json_donors_resolved": donors_in_ws3,
                    "ws3_json_donors_missing": donors_missing_ws3,
                    "deferred_deliverable": deferred,
                    "sequence_binding_state": seq_state,
                    "notes": (
                        "Open-Track v2 donor sequences/digests are serialized in "
                        "data/extracted/ws3_public_section9p1_metadata.json (not data/constructs/*.fasta). "
                        "Open-M has track2_v2_arm_id=null and valid separate product ISLET1_OPEN_OHAPLO_V1."
                    ),
                }
            )

    mapping_state_counts: Dict[str, int] = {}
    for rec in fasta_records:
        st = rec["mapping_state"]
        mapping_state_counts[st] = mapping_state_counts.get(st, 0) + 1

    return {
        "tracked_fasta_count": len(fasta_records),
        "all_fastas_in_manifest_with_matching_sha256": all(
            r["in_manifest"] and r["manifest_sha256_matches"] for r in fasta_records
        ),
        "fasta_mapping_state_counts": {k: mapping_state_counts[k] for k in sorted(mapping_state_counts)},
        "fasta_files": fasta_records,
        "canonical_arm_sequence_sources": arm_sequence_map,
    }


def _extract_python_string_collection(py_text: str, symbol_name: str) -> List[str]:
    """Safely extract a literal string tuple/list/set/frozenset constant via AST without executing code."""
    tree = ast.parse(py_text)
    for node in tree.body:
        target_name: Optional[str] = None
        value_node: Optional[ast.AST] = None
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            target_name = node.target.id
            value_node = node.value
        elif isinstance(node, ast.Assign):
            for tgt in node.targets:
                if isinstance(tgt, ast.Name) and tgt.id == symbol_name:
                    target_name = tgt.id
                    value_node = node.value
                    break
        if target_name != symbol_name or value_node is None:
            continue

        lit_node: ast.AST = value_node
        if (
            isinstance(value_node, ast.Call)
            and isinstance(value_node.func, ast.Name)
            and value_node.func.id in ("frozenset", "set", "tuple", "list")
            and len(value_node.args) == 1
        ):
            lit_node = value_node.args[0]

        val = ast.literal_eval(lit_node)
        if not isinstance(val, (tuple, list, set, frozenset)):
            raise ValueError(f"Symbol {symbol_name!r} did not evaluate to a string collection")
        items = list(val)
        if not all(isinstance(x, str) for x in items):
            raise ValueError(f"Symbol {symbol_name!r} contains non-string entries")
        return items
    raise ValueError(f"Unable to locate literal string collection {symbol_name!r}")


def _normalize_alnum_token(token: str) -> str:
    return "".join(ch for ch in token.lower() if ch.isalnum())


def _parse_dec_number(token: Optional[str]) -> Optional[int]:
    if not isinstance(token, str):
        return None
    m = re.fullmatch(r"DEC-(\d{3,})", token.strip())
    return int(m.group(1)) if m else None


def _inspect_gate51_default_evidence_tier(py_text: str) -> Dict[str, Any]:
    """Verify GATE-51 default evidence_tier fails closed (non-authorizing) via AST."""
    tree = ast.parse(py_text)

    # Collect top-level literal string constants so references like UNVERIFIED_EVIDENCE_TIER resolve strictly.
    module_str_consts: Dict[str, str] = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and isinstance(node.value, ast.Constant) and isinstance(node.value.value, str):
            for tgt in node.targets:
                if isinstance(tgt, ast.Name):
                    module_str_consts[tgt.id] = node.value.value
        elif (
            isinstance(node, ast.AnnAssign)
            and isinstance(node.target, ast.Name)
            and isinstance(node.value, ast.Constant)
            and isinstance(node.value.value, str)
        ):
            module_str_consts[node.target.id] = node.value.value

    fn_node: Optional[ast.FunctionDef] = None
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == "evaluate_gate51_cd47_phagocytosis_waiver":
            fn_node = node
            break
    if fn_node is None:
        raise ValueError("Missing evaluate_gate51_cd47_phagocytosis_waiver in GATE-51 verifier script")

    def _extract_default_expr(dflt_node: Optional[ast.AST]) -> Tuple[bool, Any, Any]:
        if dflt_node is None:
            return False, "__REQUIRED_NO_DEFAULT__", "__REQUIRED_NO_DEFAULT__"
        if isinstance(dflt_node, ast.Constant):
            return True, dflt_node.value, dflt_node.value
        if isinstance(dflt_node, ast.Name) and dflt_node.id in module_str_consts:
            resolved = module_str_consts[dflt_node.id]
            return True, dflt_node.id, resolved
        unparsed = ast.unparse(dflt_node)
        return True, unparsed, unparsed

    param_found = False
    param_kind: Optional[str] = None
    has_default = False
    default_val: Any = "__NO_PARAMETER__"
    resolved_default: Any = "__NO_PARAMETER__"

    # Check positional-only and positional-or-keyword arguments aligned from the right with args.defaults
    pos_all = list(fn_node.args.posonlyargs) + list(fn_node.args.args)
    n_posonly = len(fn_node.args.posonlyargs)
    pad_count = len(pos_all) - len(fn_node.args.defaults)
    pos_defaults: List[Optional[ast.AST]] = [None] * pad_count + list(fn_node.args.defaults)
    for idx, (arg, dflt) in enumerate(zip(pos_all, pos_defaults)):
        if arg.arg == "evidence_tier":
            param_found = True
            param_kind = "posonly" if idx < n_posonly else "pos_or_kw"
            has_default, default_val, resolved_default = _extract_default_expr(dflt)
            break

    # Check keyword-only arguments
    if not param_found:
        for arg, dflt in zip(fn_node.args.kwonlyargs, fn_node.args.kw_defaults):
            if arg.arg == "evidence_tier":
                param_found = True
                param_kind = "kwonly"
                has_default, default_val, resolved_default = _extract_default_expr(dflt)
                break

    allowed_non_authorizing_strings = frozenset(
        {"UNVERIFIED_UNAUTHENTICATED", "UNVERIFIED", "UNSPECIFIED"}
    )
    non_authorizing_default = bool(
        param_found
        and (
            (not has_default)
            or (resolved_default is None)
            or (
                isinstance(resolved_default, str)
                and resolved_default.strip().upper() in allowed_non_authorizing_strings
            )
        )
    )
    return {
        "function_name": fn_node.name,
        "def_line": fn_node.lineno,
        "parameter_found": param_found,
        "parameter_kind": param_kind,
        "evidence_tier_default": default_val,
        "non_authorizing_default_verified": non_authorizing_default,
        "missing_tier_hold_present": "HOLD_DEC159_MISSING_EVIDENCE_TIER" in py_text,
        "unauthenticated_tier_hold_present": "HOLD_DEC159_UNAUTHENTICATED_EVIDENCE_TIER" in py_text,
        "phagocytosis_nonwaivable_hold_present": "HOLD_DEC159_PHAGOCYTOSIS_NONWAIVABLE_ABOVE_5PCT" in py_text,
        "c3b_phagocytosis_nonwaivable_hold_present": "HOLD_DEC159_C3B_PHAGOCYTOSIS_NONWAIVABLE_ABOVE_5PCT" in py_text,
    }


def inspect_prerequisite_id_ledger_and_manifest_integrity(
    repo: Path,
    registry: Mapping[str, Any],
    topology: Mapping[str, Any],
    graveyard: Mapping[str, Any],
    manifest: Mapping[str, Any],
    decision_log_text: str,
    untracked_files: Sequence[str],
) -> Dict[str, Any]:
    # 1. Highest IIP across docs/*.md (handling BOTH IIP-#### and snake_case IIP_####_...), PROJECT-DECISIONS-LOG.md, registry, topology, graveyard
    iip_nums: set[int] = set()
    iip_id_re = re.compile(r"(?<![A-Za-z0-9])IIP[-_](\d{4,})(?!\d)")
    docs_dir = repo / "docs"
    for p in sorted(docs_dir.glob("*.md")):
        for m in iip_id_re.finditer(p.name):
            iip_nums.add(int(m.group(1)))
    for blob in (
        decision_log_text,
        json.dumps(registry, sort_keys=True),
        json.dumps(topology, sort_keys=True),
        json.dumps(graveyard, sort_keys=True),
    ):
        for m in iip_id_re.finditer(blob):
            iip_nums.add(int(m.group(1)))
    if not iip_nums:
        raise ValueError("Unable to resolve any IIP-#### identifiers from repository")
    max_iip = max(iip_nums)

    # 2. Highest DEC from PROJECT-DECISIONS-LOG.md headings & DEC_* docs + DEC-167 summary
    dec_heading_nums: set[int] = set()
    dec167_heading: Optional[str] = None
    dec167_date: Optional[str] = None
    for m in re.finditer(r"(?m)^##+\s+(DEC-(\d{3,})\b[^\n]*)$", decision_log_text):
        dnum = int(m.group(2))
        dec_heading_nums.add(dnum)
        if dnum == 167 and dec167_heading is None:
            dec167_heading = m.group(1).strip()
            dm = re.search(r"\((\d{4}-\d{2}-\d{2})\)", dec167_heading)
            if dm:
                dec167_date = dm.group(1)
    dec_all_nums = set(dec_heading_nums)
    for m in re.finditer(r"(?<![A-Za-z0-9])DEC-(\d{3,})(?!\d)", decision_log_text):
        dec_all_nums.add(int(m.group(1)))
    for p in sorted(docs_dir.glob("DEC_*.md")):
        m_multi = re.match(
            r"^DEC[-_]((?:\d{3,})(?:[-_]\d{3,})*)(?=[-_](?:ENTRY|ENTRIES)(?=[-_.]|$)|\.)",
            p.name,
        )
        if m_multi:
            for num_s in re.findall(r"\d{3,}", m_multi.group(1)):
                dec_all_nums.add(int(num_s))
        else:
            m_single = re.match(r"^DEC[-_](\d{3,})(?!\d)", p.name)
            if m_single:
                dec_all_nums.add(int(m_single.group(1)))
    if not dec_all_nums:
        raise ValueError("Unable to resolve any DEC-### identifiers from repository")
    max_dec = max(dec_all_nums)

    # Scan repo-wide files mentioning DEC-167 (strictly relative paths, read-only)
    dec167_files: List[str] = []
    scan_roots: List[Path] = []
    for cand in sorted(repo.iterdir()):
        if cand.is_file() and cand.suffix in (".md", ".json", ".py", ".txt", ".toml"):
            scan_roots.append(cand)
    for sub in ("docs", "data", "scripts", "tests", ".github"):
        sub_dir = repo / sub
        if sub_dir.is_dir():
            for f in sorted(sub_dir.rglob("*")):
                if f.is_file() and f.suffix in (".md", ".json", ".py", ".txt", ".yml", ".yaml"):
                    scan_roots.append(f)
    for f in scan_roots:
        if "DEC-167" in f.read_text(encoding="utf-8", errors="replace"):
            dec167_files.append(str(f.relative_to(repo)))
    dec167_files = sorted(set(dec167_files))

    # 3. Highest GY and OFFGRID_GUARD from idea_graveyard_v0.5.json
    gy_nums: set[int] = set()
    for e in graveyard.get("graveyard_entries", []):
        m = re.match(r"(?:GY-|GRAVEYARD_)(\d+)", str(e.get("graveyard_id") or "").strip())
        if m:
            gy_nums.add(int(m.group(1)))
    offgrid_nums: Dict[int, str] = {}
    for g in graveyard.get("off_grid_molecular_dead_end_guardrails", {}).get("guardrails", []):
        card = str(g.get("graveyard_card_id") or "").strip()
        mc = re.fullmatch(r"GY-(\d+)", card)
        if mc:
            gy_nums.add(int(mc.group(1)))
        gid = str(g.get("guardrail_id") or "").strip()
        mg = re.match(r"OFFGRID_GUARD_(\d+)", gid)
        if mg:
            offgrid_nums[int(mg.group(1))] = gid
    if not gy_nums or not offgrid_nums:
        raise ValueError("Unable to resolve GY-### or OFFGRID_GUARD_### IDs from graveyard JSON")
    max_gy = max(gy_nums)
    max_offgrid = max(offgrid_nums.keys())

    # 4. Highest GATE verified against BOTH docs/GATE-*.md AND stage0_master_gate_topology_v0.9.1.json
    gate_doc_nums_set: set[int] = set()
    gate_doc_non_numeric_set: set[str] = set()
    for p in sorted(docs_dir.glob("GATE-*.md")):
        m = re.match(r"GATE-([A-Za-z0-9]+)-", p.name)
        if m:
            tok = m.group(1)
            if tok.isdigit():
                gate_doc_nums_set.add(int(tok))
            else:
                gate_doc_non_numeric_set.add(f"GATE-{tok}")
    gate_doc_nums = sorted(gate_doc_nums_set)
    gate_doc_non_numeric = sorted(gate_doc_non_numeric_set)
    gate_topo_nums: List[int] = []
    gate_topo_non_numeric: List[str] = []
    for g in topology.get("gates", []):
        gid = str(g.get("gate_id") or "").strip()
        m = re.fullmatch(r"GATE-(\d+)", gid)
        if m:
            gate_topo_nums.append(int(m.group(1)))
        else:
            gate_topo_non_numeric.append(gid)
    gate_topo_nums = sorted(set(gate_topo_nums))
    gate_topo_non_numeric = sorted(set(gate_topo_non_numeric))
    if not gate_doc_nums or not gate_topo_nums:
        raise ValueError("Unable to resolve GATE-# numbers from docs/GATE-*.md and topology JSON")
    max_gate_docs = max(gate_doc_nums)
    max_gate_topo = max(gate_topo_nums)
    max_gate = max(max_gate_docs, max_gate_topo)

    # 5. Full manifest integrity check + 4 untracked-but-manifest-pinned files
    artifacts = manifest.get("artifacts", {})
    missing_files: List[str] = []
    mismatched_files: List[str] = []
    for rel, meta in sorted(artifacts.items()):
        p = repo / rel
        if not p.is_file():
            missing_files.append(rel)
            continue
        expected_sha = meta.get("sha256") if isinstance(meta, Mapping) else None
        if sha256_file(p) != expected_sha:
            mismatched_files.append(rel)

    untracked_pin_records: List[Dict[str, Any]] = []
    for rel in sorted(untracked_files):
        p = repo / rel
        in_man = rel in artifacts
        disk_sha = sha256_file(p) if p.is_file() else None
        man_sha = artifacts[rel].get("sha256") if in_man and isinstance(artifacts[rel], Mapping) else None
        untracked_pin_records.append(
            {
                "path": rel,
                "in_manifest": in_man,
                "disk_sha256": disk_sha,
                "manifest_sha256": man_sha,
                "sha256_matches_manifest": bool(in_man and disk_sha is not None and disk_sha == man_sha),
                "must_not_delete": in_man,
            }
        )

    reg_latest_iip = str(registry.get("versioning", {}).get("latest_iip") or "")
    reg_latest_dec = str(registry.get("versioning", {}).get("latest_decision") or "")
    reg_dec_num = _parse_dec_number(reg_latest_dec)
    dl_latest_num = max(dec_heading_nums) if dec_heading_nums else None

    return {
        "highest_iip": f"IIP-{max_iip:04d}",
        "next_free_iip": f"IIP-{max_iip + 1:04d}",
        "registry_latest_iip": reg_latest_iip,
        "highest_iip_matches_registry": (f"IIP-{max_iip:04d}" == reg_latest_iip),
        "highest_dec": f"DEC-{max_dec:03d}",
        "next_free_dec": f"DEC-{max_dec + 1:03d}",
        "decision_log_latest_decision": f"DEC-{dl_latest_num:03d}" if dl_latest_num is not None else None,
        "registry_latest_decision": reg_latest_dec,
        "dec_167_summary": {
            "decision_id": "DEC-167",
            "present_in_decision_log": (167 in dec_heading_nums),
            "heading": dec167_heading,
            "date": dec167_date,
            "files_mentioning_dec167_count": len(dec167_files),
            "files_mentioning_dec167": dec167_files,
            "registry_version_tag_lags_behind_dec167": (reg_dec_num is None or reg_dec_num < 167),
            "registry_version_tag_lags_behind_decision_log": (
                dl_latest_num is not None and (reg_dec_num is None or reg_dec_num < dl_latest_num)
            ),
        },
        "highest_gy": f"GY-{max_gy:03d}",
        "next_free_gy": f"GY-{max_gy + 1:03d}",
        "graveyard_distinct_gy_ids_count": len(gy_nums),
        "highest_offgrid_guard": f"OFFGRID_GUARD_{max_offgrid:03d}",
        "next_free_offgrid_guard": f"OFFGRID_GUARD_{max_offgrid + 1:03d}",
        "highest_offgrid_guard_full_id": offgrid_nums[max_offgrid],
        "highest_gate": f"GATE-{max_gate}",
        "next_free_gate": f"GATE-{max_gate + 1}",
        "highest_gate_from_docs": f"GATE-{max_gate_docs}",
        "highest_gate_from_topology": f"GATE-{max_gate_topo}",
        "docs_and_topology_highest_gate_match": (max_gate_docs == max_gate_topo),
        "docs_gate_numeric_ids": gate_doc_nums,
        "docs_non_numeric_gate_ids": gate_doc_non_numeric,
        "topology_gate_numeric_ids": gate_topo_nums,
        "topology_non_numeric_gate_ids": gate_topo_non_numeric,
        "manifest_integrity_and_untracked_pins": {
            "manifest_total_pinned_artifacts": len(artifacts),
            "missing_files_count": len(missing_files),
            "missing_files": missing_files,
            "sha256_mismatch_count": len(mismatched_files),
            "sha256_mismatched_files": mismatched_files,
            "manifest_integrity_errors_count": len(missing_files) + len(mismatched_files),
            "manifest_integrity_ok": (len(missing_files) == 0 and len(mismatched_files) == 0),
            "untracked_working_tree_files_count": len(untracked_pin_records),
            "untracked_manifest_pinned_count": sum(1 for r in untracked_pin_records if r["in_manifest"]),
            "all_untracked_files_pinned_in_manifest": all(
                r["in_manifest"] and r["sha256_matches_manifest"] for r in untracked_pin_records
            ),
            "untracked_files_deletion_policy": (
                "DO_NOT_DELETE: All untracked working-tree files pinned in manifest.json are required "
                "for 0-error manifest integrity."
            ),
            "untracked_files": untracked_pin_records,
        },
    }


def extract_ring1_multitier_denominators(
    doc_facts: Mapping[str, Any],
    ceg: Mapping[str, Any],
    openislet_root: Optional[Path] = None,
) -> Dict[str, Any]:
    corpus = doc_facts["corpus"]
    recon = corpus["ring1_corpus_count_reconciliation"]
    l1_ledger = doc_facts["layer1"]["audit_ledger"]
    l1_src = l1_ledger["source_counts"]
    l1_elig = l1_ledger["corpus_eligibility"]
    reg_counts = doc_facts["blueprint_spec_registry"]["counts"]

    raw_extracted = int(corpus["raw_inventory_studies_count"])
    non_superseded = int(corpus["non_superseded_studies_count"])
    active_dedup = int(corpus["active_deduplicated_studies_count"])
    active_empirical = int(corpus["active_empirical_studies_count"])
    strict_peer_reviewed = int(recon["strict_active_peer_reviewed_empirical_studies_total"])

    superseded_excl = int(corpus["superseded_preprint_studies_excluded_count"])
    proj_sum_excl = int(corpus["project_summary_studies_excluded_count"])
    citation_only_excl = int(corpus["citation_only_studies_excluded_count"])
    reviews_count = int(corpus["review_studies_in_corpus_count"])
    active_preprints_no_twin = int(recon["active_preprints_without_in_corpus_twin_flagged"])

    waterfall_exact = (
        raw_extracted == int(recon["validated_studies_total"])
        and raw_extracted - superseded_excl - proj_sum_excl == non_superseded
        and non_superseded == int(recon["non_superseded_studies_total"])
        and non_superseded - citation_only_excl == active_dedup
        and active_dedup == int(recon["active_deduplicated_studies_total"])
        and active_dedup - reviews_count == active_empirical
        and active_empirical - active_preprints_no_twin == strict_peer_reviewed
    )

    # ASTRA-R01-20: Reconcile non-empirical computational studies (PMID:39266581, PMID:39919147)
    # that carry study_metadata.evidence_scope_limits starting with NON_EMPIRICAL_COMPUTATIONAL_
    # while remaining inside the source-reported 618 / 600 active counts!
    doc_flagged_pmids = [str(p) for p in (corpus.get("computational_non_empirical_context_pmids") or [])]
    elig_flagged_pmids = [str(p) for p in (l1_elig.get("computational_non_empirical_context_pmids") or [])]
    review_pmids = {str(p) for p in (l1_elig.get("review_studies_pmids") or [])}
    preprint_pmids = {
        str(p) for p in (l1_elig.get("active_preprints_without_in_corpus_peer_reviewed_twin_pmids") or [])
    }

    disk_flagged_details: List[Dict[str, Any]] = []
    if openislet_root is not None and (openislet_root / "data/extracted").is_dir():
        for sp in sorted((openislet_root / "data/extracted").glob("*.json")):
            if not re.fullmatch(r"\d+\.json", sp.name):
                continue
            sdoc = read_json_strict(sp)
            if not isinstance(sdoc, Mapping):
                continue
            sm = sdoc.get("study_metadata")
            if not isinstance(sm, Mapping):
                continue
            scope_lim = sm.get("evidence_scope_limits")
            if isinstance(scope_lim, str) and scope_lim.strip().startswith("NON_EMPIRICAL_COMPUTATIONAL_"):
                pmid_str = str(sm.get("pmid") or sp.stem)
                disk_flagged_details.append(
                    {
                        "study_id": f"PMID:{pmid_str}",
                        "pmid": pmid_str,
                        "path": f"data/extracted/{sp.name}",
                        "journal": sm.get("journal"),
                        "title": sm.get("title"),
                        "evidence_scope_limits": scope_lim.strip(),
                        "in_review_exclusions": (pmid_str in review_pmids),
                        "in_preprint_exclusions": (pmid_str in preprint_pmids),
                    }
                )
    else:
        for pmid_str in sorted(set(doc_flagged_pmids) | set(elig_flagged_pmids)):
            disk_flagged_details.append(
                {
                    "study_id": f"PMID:{pmid_str}",
                    "pmid": pmid_str,
                    "path": f"data/extracted/{pmid_str}.json",
                    "journal": None,
                    "title": None,
                    "evidence_scope_limits": "NON_EMPIRICAL_COMPUTATIONAL_CONTEXT (from documentation_facts_v0.8.0.json)",
                    "in_review_exclusions": (pmid_str in review_pmids),
                    "in_preprint_exclusions": (pmid_str in preprint_pmids),
                }
            )

    flagged_pmids_sorted = sorted(d["pmid"] for d in disk_flagged_details)
    flagged_active_not_review = [d for d in disk_flagged_details if not d["in_review_exclusions"]]
    flagged_strict_not_preprint = [
        d for d in flagged_active_not_review if not d["in_preprint_exclusions"]
    ]
    excl_flagged_active = active_empirical - len(flagged_active_not_review)
    excl_flagged_strict = strict_peer_reviewed - len(flagged_strict_not_preprint)
    non_empirical_reconciliation = {
        "flagged_study_ids": [f"PMID:{p}" for p in flagged_pmids_sorted],
        "flagged_pmids": flagged_pmids_sorted,
        "flagged_count": len(flagged_pmids_sorted),
        "doc_facts_computational_non_empirical_pmids": sorted(doc_flagged_pmids),
        "disk_matches_doc_facts_flagged_pmids": (
            flagged_pmids_sorted == sorted(doc_flagged_pmids)
            and sorted(doc_flagged_pmids) == sorted(elig_flagged_pmids)
        ),
        "flagged_study_details": disk_flagged_details,
        "source_reported_active_empirical_label": active_empirical,
        "source_reported_strict_peer_reviewed_empirical_label": strict_peer_reviewed,
        "excluding_flagged_non_empirical_active_count": excl_flagged_active,
        "excluding_flagged_non_empirical_strict_peer_reviewed_count": excl_flagged_strict,
        "conditional_on_other_exclusions": True,
        "proves_all_remaining_papers_empirical": False,
        "reconciliation_note": (
            f"Source documentation_facts_v0.8.0.json labels {active_empirical} 'active empirical' and "
            f"{strict_peer_reviewed} 'strict peer-reviewed empirical' studies after excluding {superseded_excl} "
            f"superseded preprints, {citation_only_excl} citation-only record, {reviews_count} reviews, and "
            f"{active_preprints_no_twin} active preprints without an in-corpus peer-reviewed twin. However, "
            f"{len(flagged_pmids_sorted)} peer-reviewed records remaining inside those source-reported counts "
            f"({', '.join('PMID:' + p for p in flagged_pmids_sorted)}) carry study_metadata.evidence_scope_limits "
            "starting with NON_EMPIRICAL_COMPUTATIONAL_. Keeping the source-reported labels "
            f"({active_empirical}/{strict_peer_reviewed}) distinct from excluding those {len(flagged_pmids_sorted)} "
            f"flagged non-empirical computational records yields {excl_flagged_active}/{excl_flagged_strict} "
            "(conditional on the other exclusions, without asserting that every remaining paper in the corpus "
            "is proven empirical)."
        ),
    }

    raw_edit_entries = int(corpus["raw_edit_entries"])
    expanded_gene_occ = int(corpus["expanded_gene_occurrences"])
    l1_parity = (
        int(l1_src["studies"]) == raw_extracted
        and int(l1_src["raw_edit_rows"]) == raw_edit_entries
        and int(l1_src["expanded_edit_gene_occurrences"]) == expanded_gene_occ
        and int(l1_elig["non_superseded_studies_count"]) == non_superseded
        and int(l1_elig["active_deduplicated_studies_count"]) == active_dedup
        and int(l1_elig["active_empirical_studies_count"]) == active_empirical
    )

    ceg_studies_obj = ceg.get("studies", {})
    ceg_actual_count = len(ceg_studies_obj)
    ceg_reg_total = int(reg_counts["ceg_studies"])
    ring1_tier_values = {
        raw_extracted,
        non_superseded,
        active_dedup,
        active_empirical,
        strict_peer_reviewed,
        excl_flagged_active,
        excl_flagged_strict,
    }

    return {
        "source_path": "data/extracted/documentation_facts_v0.8.0.json",
        "ring1_tiers": {
            "raw_extracted_studies": raw_extracted,
            "non_superseded_studies": non_superseded,
            "active_deduplicated_studies": active_dedup,
            "active_empirical_studies": active_empirical,
            "strict_peer_reviewed_empirical_studies": strict_peer_reviewed,
            "excluding_flagged_non_empirical_active_studies": excl_flagged_active,
            "excluding_flagged_non_empirical_strict_peer_reviewed_studies": excl_flagged_strict,
        },
        "non_empirical_scope_limit_reconciliation": non_empirical_reconciliation,
        "exclusions_waterfall": {
            "superseded_preprint_studies_excluded": superseded_excl,
            "project_summary_studies_excluded": proj_sum_excl,
            "citation_only_studies_excluded": citation_only_excl,
            "review_studies_in_corpus": reviews_count,
            "active_preprints_without_in_corpus_peer_reviewed_twin": active_preprints_no_twin,
            "flagged_non_empirical_computational_studies_inside_source_labels": len(flagged_pmids_sorted),
            "arithmetic_waterfall_exact": waterfall_exact,
        },
        "edit_and_corpus_counts": {
            "raw_edit_entries": raw_edit_entries,
            "expanded_gene_occurrences": expanded_gene_occ,
            "arms": int(corpus["arms"]),
            "reference_control_arms": int(corpus["reference_control_arms"]),
            "atomic_effects": int(corpus["atomic_effects"]),
            "corpus_vs_layer1_audit_ledger_parity": l1_parity,
        },
        "ceg_separate_denominators": {
            "ceg_total_records": ceg_reg_total,
            "ceg_empirical_primary_studies": int(reg_counts["ceg_empirical_studies"]),
            "ceg_non_empirical_or_duplicate_records": int(reg_counts["ceg_non_empirical_studies"]),
            "ceg_json_studies_count_verified": ceg_actual_count,
            "ceg_registry_matches_ceg_json": (ceg_reg_total == ceg_actual_count),
            "ring1_strictly_separate_from_ceg": (
                ceg_reg_total not in ring1_tier_values and ceg_actual_count not in ring1_tier_values
            ),
            "non_conflation_rule": (
                f"Ring-1 multi-tier study denominators ({raw_extracted} raw -> {non_superseded} non-superseded -> "
                f"{active_dedup} active deduplicated -> source-reported {active_empirical} active empirical / "
                f"{strict_peer_reviewed} strict peer-reviewed empirical; or {excl_flagged_active}/{excl_flagged_strict} "
                f"excluding {len(flagged_pmids_sorted)} flagged non-empirical computational studies "
                f"{', '.join('PMID:' + p for p in flagged_pmids_sorted)}, conditional on other exclusions without "
                "claiming every remaining paper is proven empirical) are strictly separate from the "
                f"{ceg_reg_total:,}-record CEG and MUST NEVER be conflated."
            ),
        },
    }


def extract_open_holds(
    registry: Mapping[str, Any],
    iip0073_text: str,
    iip0074_text: str,
    iip0075_text: str,
    iip0076_text: str,
    gate46_text: str,
    gate51_text: str,
    gate51_script_text: str,
    open80_script_text: str,
    product_defs: Mapping[str, Any],
    *,
    gate52_text: str = "",
    topology: Optional[Mapping[str, Any]] = None,
) -> List[Dict[str, Any]]:
    holds: List[Dict[str, Any]] = []

    # 1. Open-C Kyoto/CiRA licence hold from blueprint_spec_registry.json
    for e in registry["design_catalog"]["open_track"]["core_public_families"]:
        if e["canonical_id"] == "Open-C":
            holds.append(
                {
                    "hold_id": "HOLD-OPENC-KYOTO-CIRA-GATE46",
                    "subject_id": "Open-C",
                    "product_id": e.get("track2_v2_arm_id"),
                    "gate_id": "GATE-46",
                    "category": "legal_fto_licence",
                    "status": "OPEN_HOLD",
                    "source_path": "data/protocols/blueprint_spec_registry.json",
                    "recorded_condition": e.get("licence_status"),
                    "clearable_by_public_label": False,
                }
            )

    # 2. Allogeneic R4-Open holds on Open Track
    allo_r4_held_arms = [
        e["canonical_id"]
        for e in (
            registry["design_catalog"]["open_track"]["core_public_families"]
            + registry["design_catalog"]["open_track"]["track2_v2_staged_followons"]
        )
        if "R4-Open" not in e.get("allowed_routes", [])
    ]
    holds.append(
        {
            "hold_id": "HOLD_R4_ALLO_AWAITING_PATENT_CLEAN_SMALL_MOLECULE_2ND_SWITCH",
            "subject_ids": allo_r4_held_arms,
            "gate_id": "GATE-48",
            "category": "stage0_safety_and_fto",
            "status": "OPEN_HOLD",
            "source_path": "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md",
            "confirmed_present_in_doc": (
                "HOLD_R4_ALLO_AWAITING_PATENT_CLEAN_SMALL_MOLECULE_2ND_SWITCH" in iip0074_text
            ),
        }
    )

    # 3. WS6 4A-OpenV3 device hold from registry
    ws6_status = registry["design_catalog"]["open_track"].get("ws6_aggregate_device_status")
    holds.append(
        {
            "hold_id": "HOLD-WS6-4A-OPENV3-GATE47",
            "subject_id": "4A-OpenV3",
            "gate_id": "GATE-47",
            "category": "stage0_empirical_perifusion_and_pressure",
            "status": "OPEN_HOLD",
            "source_path": "data/protocols/blueprint_spec_registry.json",
            "recorded_condition": ws6_status,
        }
    )

    # 4. Verbatim holds pinned in IIP-0074 and GATE-46
    explicit_doc_holds = [
        (
            "HOLD-EU-EP3117004A1-INSULATOR",
            "EP 3,117,004 A1",
            "GATE-46",
            "legal_fto_eu_insulator",
            "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md",
            "EP 3,117,004 A1" in iip0074_text,
        ),
        (
            "US_HELD_US10975393B2_US11827900B2",
            "OpenFokI-Het-v2/Het-v3",
            "GATE-49",
            "legal_fto_us_editor",
            "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md",
            ("US_HELD_US10975393B2_US11827900B2" in iip0074_text)
            and ("US_HELD_US10975393B2_US11827900B2" in iip0075_text),
        ),
        (
            "HOLD_GATE0V_UNREGISTERED_PRODUCT_VARIANT_ID",
            "Track2-v2-Open-Arms",
            "GATE-0V",
            "evaluator_registration",
            "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md",
            "HOLD_GATE0V_UNREGISTERED_PRODUCT_VARIANT_ID" in iip0074_text,
        ),
        (
            "HOLD_COMPOSITE_UNREGISTERED_PRODUCT_VARIANT_ID",
            "Track2-v2-Open-Arms",
            "GATE-0V",
            "composite_release_registration",
            "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md",
            "HOLD_COMPOSITE_UNREGISTERED_PRODUCT_VARIANT_ID" in iip0074_text,
        ),
        (
            "HELD_PENDING_ICASP8_EFFECTOR_MEASUREMENT_CONTRACT_AND_SAME_BANK_VALIDATION",
            "OSH1_Switch1",
            "GATE-48",
            "effector_measurement_contract",
            "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md",
            "HELD_PENDING_ICASP8_EFFECTOR_MEASUREMENT_CONTRACT_AND_SAME_BANK_VALIDATION" in iip0074_text,
        ),
        (
            "HELD_PENDING_SEPARATELY_ATTRIBUTABLE_SECOND_AND_DUAL_TRIGGER_EVALUATOR_PATH",
            "OpenSwitch-2",
            "GATE-48",
            "dual_trigger_evaluator",
            "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md",
            "HELD_PENDING_SEPARATELY_ATTRIBUTABLE_SECOND_AND_DUAL_TRIGGER_EVALUATOR_PATH" in iip0074_text,
        ),
        (
            "HOLD_PENDING_GATE5_NATIVE_MISSING_DENOMINATOR_SURVIVOR_PRECEDENCE_ALIGNMENT",
            "GATE-5",
            "GATE-5",
            "evaluator_precedence_alignment",
            "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md",
            "HOLD_PENDING_GATE5_NATIVE_MISSING_DENOMINATOR_SURVIVOR_PRECEDENCE_ALIGNMENT" in iip0074_text,
        ),
        (
            "HOLD_UNDECLARED_PRODUCT_ID_GATE39_TRACK2_V1",
            "Track2-v1-Products",
            "GATE-39",
            "cuff_registration",
            "docs/GATE-46-FTO-OPEN-TRACK-CLEARANCE-PROTOCOL.md",
            "HOLD_UNDECLARED_PRODUCT_ID" in gate46_text,
        ),
        (
            "HOLD_GATE46_FTO_LEGAL_COUNSEL_PENDING",
            "Track2-All-Open-Arms",
            "GATE-46",
            "legal_fto_counsel_opinion",
            "docs/GATE-46-FTO-OPEN-TRACK-CLEARANCE-PROTOCOL.md",
            "GATE-46-FTO-LEGAL" in gate46_text,
        ),
    ]
    for hid, subj, gate_id, cat, src, present in explicit_doc_holds:
        holds.append(
            {
                "hold_id": hid,
                "subject_id": subj,
                "gate_id": gate_id,
                "category": cat,
                "status": "OPEN_HOLD",
                "source_path": src,
                "confirmed_present_in_doc": present,
            }
        )

    # 5. Tier-2 deferred follow-on arms
    for e in registry["design_catalog"]["open_track"]["track2_v2_staged_followons"]:
        holds.append(
            {
                "hold_id": f"HOLD-TIER2-DEFERRED-{e['canonical_id']}",
                "subject_id": e["canonical_id"],
                "gate_id": "GATE-48",
                "category": "tier2_deferred_deliverable",
                "status": "OPEN_HOLD",
                "source_path": "data/protocols/blueprint_spec_registry.json",
                "deferred_deliverable": e.get("deferred_deliverable"),
                "recorded_condition": e.get("gating_condition"),
            }
        )

    # 6. GATE-49 complete holds (IIP-0075): PCV banned, G49-03 Tier-2 PASS strictly held, G49-04 rearrangements outside G49-03
    holds.append(
        {
            "hold_id": "HOLD-GATE49-PCV-HARD-BANNED",
            "subject_id": "WO 2018/039448 A1 (PCV ZFP attenuation family)",
            "gate_id": "GATE-49",
            "category": "legal_fto_zfp_attenuation_ban",
            "status": "OPEN_HOLD",
            "source_path": "docs/IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md",
            "confirmed_present_in_doc": (
                "WO 2018/039448 A1" in iip0075_text
                and "PCV" in iip0075_text
                and "HARD-BANNED" in iip0075_text
            ),
            "recorded_condition": (
                "Phosphate-contact variant (PCV) ZFP framework attenuation (WO 2018/039448 A1) is HARD-BANNED "
                "under a provisional family-level hold pending operative national claim & prosecution-status "
                "review by patent counsel under GATE-46-FTO-LEGAL."
            ),
        }
    )
    g49_03_tokens = [
        "HELD_PENDING_STAGE0_RECOVERY_BACKGROUND_JOINT_COVERAGE_AND_ENDPOINT_QUALIFICATION",
        "HOLD_PENDING_STAGE0_WETLAB_QUALIFICATION",
        "HELD_OUTSIDE_INDEL_ENDPOINT_PENDING_DEDICATED_SNV_COUNTED_ENDPOINT_AND_LOT_RULE",
        "HELD_PENDING_SITESEQ_CLEAVAGE_DETECTION_QUALIFICATION",
        "HELD_PENDING_LIVE_CELL_QUALIFICATION",
    ]
    holds.append(
        {
            "hold_id": "HOLD-GATE49-G49-03-TIER2-PASS-STRICTLY-HELD",
            "subject_id": "G49-03 (Small 1-20 bp Indel General <=0.10% & High-Consequence <=0.05% Tiers)",
            "gate_id": "GATE-49",
            "category": "stage0_zfp_offtarget_release_hold",
            "status": "OPEN_HOLD",
            "source_path": "docs/IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md",
            "confirmed_present_in_doc": all(tok in iip0075_text for tok in g49_03_tokens),
            "verified_hold_tokens": {tok: (tok in iip0075_text) for tok in g49_03_tokens},
            "recorded_condition": (
                "BOTH general-site (<=0.10%) and high-consequence (<=0.05%) G49-03 Tier-2 PASS verdicts are "
                "STRICTLY HELD pending Stage-0 recovery/background, known-input, formal joint coverage, Track B "
                "SITE-Seq, and Track C IDLV/DISCOVER-Seq qualification; nominated-site SNVs are held outside "
                "the indel numerator."
            ),
        }
    )
    holds.append(
        {
            "hold_id": "HOLD-GATE49-G49-04-REARRANGEMENTS-OUTSIDE-G49-03",
            "subject_id": "G49-04 (>20 bp Indels, Translocations, Rearrangements, CNVs, Karyotype) & G49-05",
            "gate_id": "GATE-49",
            "category": "stage0_structural_rearrangement_scope_boundary",
            "status": "OPEN_HOLD",
            "source_path": "docs/IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md",
            "confirmed_present_in_doc": (
                "G49-04" in iip0075_text
                and "EXPLICITLY OUTSIDE" in iip0075_text
                and "CAST-Seq" in iip0075_text
                and "G49-05" in iip0075_text
            ),
            "recorded_condition": (
                "Larger indels (>20 bp), chromosomal translocations, rearrangements, CNVs, and karyotypic "
                "instability are EXPLICITLY OUTSIDE the G49-03 small-indel numerator and held separately "
                "under G49-04 (CAST-Seq/UDiTaS, 20/20 karyotyping, SNP-array/OGM, 30x WGS), alongside separate "
                "G49-05 residual FokI protein-clearance and finite-sampling vector-DNA non-detection holds."
            ),
        }
    )

    # 7. GATE-50 complete holds (IIP-0076 & verify_track2_v2_open80.py): E4/E6 +5.0 pp held, GY-041 blocked strings, Thymoglobuline firewall
    gy041_raw_tokens = _extract_python_string_collection(open80_script_text, "FORBIDDEN_GY041_CONSTRUCT_TOKENS")
    gy041_norm_tokens = sorted({_normalize_alnum_token(t) for t in gy041_raw_tokens})
    holds.append(
        {
            "hold_id": "HOLD-GATE50-E4-E6-PLUS5PP-AND-THYMOGLOBULINE-FIREWALL",
            "subject_id": "E4/E6 Optional 1-Day 0.5 mg/kg Thymoglobuline (MELD-ATG)",
            "gate_id": "GATE-50",
            "category": "clinical_bridge_and_regimen_firewall",
            "status": "OPEN_HOLD",
            "source_path": "docs/IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md",
            "confirmed_present_in_doc": (
                "+5.0 pp" in iip0076_text
                and "OPTIONAL_1DAY_0P5MGKG_THYMOGLOBULINE_MELD_ATG_SUBSTITUTION_HELD" in iip0076_text
                and "GATE-50-MELD-ATG-CONSENT" in iip0076_text
                and "Gate 30-ATG-XREACT" in iip0076_text
            ),
            "confirmed_regimen_id_in_verifier": (
                "OPTIONAL_1DAY_0P5MGKG_THYMOGLOBULINE_MELD_ATG_SUBSTITUTION_HELD" in open80_script_text
            ),
            "recorded_condition": (
                "E4/E6 nominal +5.0 pp per-arm H3 lift (and AE downside) are unvalidated conditional "
                "graft-model scenarios held pending a clinical islet-transplant bridge, mandatory Gate 30-ATG-XREACT "
                "first, Design A strict exclusion, side-by-side zero-drug reporting, and the non-bioequivalence "
                "Thymoglobuline firewall (OPTIONAL_1DAY_0P5MGKG_THYMOGLOBULINE_MELD_ATG_SUBSTITUTION_HELD)."
            ),
        }
    )
    holds.append(
        {
            "hold_id": "HOLD-GATE50-GY041-BLOCKED-STRINGS",
            "subject_id": "GY-041 / OFFGRID_GUARD_030 Option-C NO-GO Biologics & Wave-3 Foundry Bar",
            "gate_id": "GATE-50",
            "category": "graveyard_block_foundry_reentry",
            "status": "OPEN_HOLD",
            "source_path": "scripts/verify_track2_v2_open80.py",
            "gy041_blocked_identifier_strings_raw_count": len(gy041_raw_tokens),
            "gy041_blocked_identifier_strings_normalized_count": len(gy041_norm_tokens),
            "confirmed_present_in_iip0076": (
                f"`{len(gy041_raw_tokens)}` blocked `GY-041` identifier strings" in iip0076_text
                and f"`{len(gy041_norm_tokens)}` distinct normalized strings" in iip0076_text
            ),
            "recorded_condition": (
                f"GY-041 (OFFGRID_GUARD_030, BLOCK) and GATE-50-FOUNDRY-PROTOCOL enforce zero unearned "
                f"credit across all {len(gy041_raw_tokens)} raw ({len(gy041_norm_tokens)} normalized) blocked "
                "identifier strings across both Zero-Drug and Thymoglobuline regimens."
            ),
        }
    )

    # 8. GATE-51 complete hold (post-DEC-167 non-authorizing default & non-waivable <= 5.0% phagocytosis)
    g51_ast = _inspect_gate51_default_evidence_tier(gate51_script_text)
    holds.append(
        {
            "hold_id": "HOLD-GATE51-NON-AUTHORIZING-DEFAULT-AND-NONWAIVABLE-PHAGOCYTOSIS",
            "subject_id": "GATE-51 (All 6 Reference Arms A, B, X, Y, D, Z)",
            "gate_id": "GATE-51",
            "category": "stage0_nonwaivable_phagocytosis_and_default_authority",
            "status": "OPEN_HOLD",
            "source_path": "docs/GATE-51-CD47-PHAGOCYTOSIS-WAIVER-GOVERNANCE-AND-NONWAIVABLE-PHAGOCYTOSIS-PROTOCOL.md",
            "confirmed_present_in_doc": (
                "DEC-167" in gate51_text
                and "non-authorizing default" in gate51_text
                and "<= 5.0%" in gate51_text
                and "HOLD_DEC159_PHAGOCYTOSIS_NONWAIVABLE_ABOVE_5PCT" in gate51_text
            ),
            "verifier_ast_audit": g51_ast,
            "recorded_condition": (
                "Post-DEC-167 GATE-51 defaults strictly to non-authorizing fail-closed evidence_tier "
                "(evidence_tier=None -> HOLD_DEC159_MISSING_EVIDENCE_TIER; UNVERIFIED_UNAUTHENTICATED -> "
                "HOLD_DEC159_UNAUTHENTICATED_EVIDENCE_TIER) and enforces strictly non-waivable primary and "
                "C3b-opsonized macrophage phagocytosis <= 5.0% (point estimate and one-sided 95% upper bound)."
            ),
        }
    )

    # 9. IIP-0073 / IIP-0074 / IIP-0076 operative patent claim holds + GATE-46 Track-2 POLY-06 vs Track-1 boundary
    patent_hold_sources = (
        ("docs/IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md", iip0073_text),
        ("docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md", iip0074_text),
        ("docs/IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md", iip0076_text),
        ("docs/GATE-46-FTO-OPEN-TRACK-CLEARANCE-PROTOCOL.md", gate46_text),
    )
    patent_token_re = re.compile(
        r"\b(?:UNRESOLVED_PENDING_[A-Z0-9_]+|PENDING_OPERATIVE_[A-Z0-9_]+|PENDING_WRITTEN_GATE46_COUNSEL_[A-Z0-9_]+)\b"
    )
    per_doc_patent_tokens: Dict[str, Dict[str, int]] = {}
    all_patent_tokens: set[str] = set()
    for rel, txt in patent_hold_sources:
        counts: Dict[str, int] = {}
        for tok in patent_token_re.findall(txt):
            counts[tok] = counts.get(tok, 0) + 1
            all_patent_tokens.add(tok)
        per_doc_patent_tokens[rel] = {k: counts[k] for k in sorted(counts)}
    holds.append(
        {
            "hold_id": "HOLD-IIP0073-0074-0076-OPERATIVE-PATENT-CLAIM-HOLDS",
            "subject_id": "Track2-v2 Operative Patent Claim / Formula Retrieval & Written Counsel Review",
            "gate_id": "GATE-46",
            "category": "legal_fto_operative_claim_retrieval",
            "status": "OPEN_HOLD",
            "source_path": "docs/IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md",
            "distinct_unresolved_patent_hold_tokens": sorted(all_patent_tokens),
            "per_doc_token_counts": per_doc_patent_tokens,
            "confirmed_claim1_gate46_token_present": (
                "UNRESOLVED_PENDING_OPERATIVE_CLAIM1_RETRIEVAL_AND_WRITTEN_GATE46_COUNSEL_REVIEW"
                in all_patent_tokens
            ),
        }
    )
    poly06_bound_m = re.search(r"dP_O2\s*<=\s*([0-9]+(?:\.[0-9]+)?)\s*mmHg", gate46_text)
    poly06_stress_m = re.search(
        r"Boundary Stress\s*\(`?3\.50\s*(?:um|µm)`?\s*@\s*Conservative\s*`?0\.75\s*Pw`?\)\**\s*\|\s*`?3\.50`?\s*\|\s*`?0\.75`?\s*\|\s*`?[0-9.]+`?\s*\|\s*`?([0-9]+(?:\.[0-9]+)?)`?",
        gate46_text,
    )
    if poly06_stress_m is None:
        poly06_stress_m = re.search(
            r"3\.50\s*(?:um|µm)\s*@\s*0\.75\s*Pw[^\n]*?dP_O2\s*=\s*([0-9]+(?:\.[0-9]+)?)",
            gate46_text,
        )
    poly06_bound_val = float(poly06_bound_m.group(1)) if poly06_bound_m else None
    poly06_stress_val = float(poly06_stress_m.group(1)) if poly06_stress_m else None
    poly06_confirmed = (
        "POLY-06" in gate46_text
        and poly06_bound_val is not None
        and poly06_stress_val is not None
        and poly06_stress_val > poly06_bound_val
        and bool(re.search(r"3\.50\s*(?:um|µm)\s*@\s*0\.75\s*Pw", gate46_text))
        and "DEC-167" in gate46_text
    )
    holds.append(
        {
            "hold_id": "HOLD-GATE46-POLY06-TRACK2-0P65-MMHG-VS-TRACK1-3P50UM-0P75PW",
            "subject_id": "POLY-06 Track-2 Linear Zwitterionic Brush O2 Transport Boundary",
            "gate_id": "GATE-46",
            "category": "stage0_o2_transport_cross_track_boundary",
            "status": "OPEN_HOLD",
            "source_path": "docs/GATE-46-FTO-OPEN-TRACK-CLEARANCE-PROTOCOL.md",
            "confirmed_present_in_doc": poly06_confirmed,
            "track2_poly06_hard_bound_mmhg": poly06_bound_val,
            "track1_boundary_stress_3p50um_at_0p75pw_dp_o2_mmhg": poly06_stress_val,
            "recorded_condition": (
                f"Track-2 POLY-06 enforces conjunctive baseline dP_O2 <= {poly06_bound_val} mmHg as a hard software "
                f"rejection bound (failing 3.50 um @ 0.75 Pw at dP_O2 = {poly06_stress_val} mmHg and requiring <= 3.44 um "
                "display / <= 3.44419298556... um exact), whereas Track-1 (IIP-0072 / OFFGRID_GUARD_029) "
                "accepts 3.50 um @ 0.75 Pw (h_weq = 4.6667 <= 4.67 um). Binding Stage-0 qualification across "
                "both tracks requires measured coated worst-face pO2 >= 15.0 mmHg."
                if poly06_confirmed
                else "POLY-06 Track-2 vs Track-1 O2 transport boundary tokens were not fully matched in GATE-46."
            ),
        }
    )

    # 10. islet1_product_definitions_v0.8.0.json execution_supported: false & Design B unmaterialized
    pdef_products = list(product_defs.get("products", []))
    exec_true_ids = sorted(
        str(p["product_variant_id"]) for p in pdef_products if p.get("execution_supported") is True
    )
    exec_false_ids = sorted(
        str(p["product_variant_id"]) for p in pdef_products if p.get("execution_supported") is False
    )
    exec_other_ids = sorted(
        str(p["product_variant_id"])
        for p in pdef_products
        if p.get("execution_supported") not in (True, False)
    )
    not_mat_ids = sorted(
        str(p["product_variant_id"])
        for p in pdef_products
        if p.get("sequence_materialization_status") == "NOT_MATERIALIZED_SEPARATE_DONOR_LEDGER_REQUIRED"
    )
    active_ref_pids = sorted(
        str(e["product_id"])
        for e in (
            registry["design_catalog"]["reference_track"]["core_3"]
            + registry["design_catalog"]["reference_track"]["staged_3"]
        )
        if e.get("product_id")
    )
    active_ref_exec_false = [pid for pid in active_ref_pids if pid in set(exec_false_ids)]
    holds.append(
        {
            "hold_id": "HOLD-PRODUCT-DEFS-36OF44-NON-EXECUTABLE-AND-DESIGN-B-UNMATERIALIZED",
            "subject_id": (
                f"islet1_product_definitions_v0.8.0.json "
                f"({len(exec_false_ids)}/{len(pdef_products)} Non-Executable Variants & ISLET1_DESIGN_B_V090)"
            ),
            "gate_id": "GATE-0V",
            "category": "lims_product_execution_and_materialization_hold",
            "status": "OPEN_HOLD",
            "source_path": "data/protocols/islet1_product_definitions_v0.8.0.json",
            "total_product_variants": len(pdef_products),
            "execution_supported_true_count": len(exec_true_ids),
            "execution_supported_false_count": len(exec_false_ids),
            "execution_supported_other_or_missing_count": len(exec_other_ids),
            "execution_supported_true_ids": exec_true_ids,
            "execution_supported_false_ids": exec_false_ids,
            "execution_supported_other_or_missing_ids": exec_other_ids,
            "active_reference_product_ids": active_ref_pids,
            "all_6_active_reference_products_execution_supported_false": (
                len(active_ref_pids) == 6 and len(active_ref_exec_false) == 6
            ),
            "not_materialized_separate_donor_ledger_required_count": len(not_mat_ids),
            "not_materialized_separate_donor_ledger_required_ids": not_mat_ids,
            "design_b_v090_not_materialized": ("ISLET1_DESIGN_B_V090" in not_mat_ids),
        }
    )

    # 11. Complete GATE-48 OpenSwitch-2 umbrella Stage-0 hold & GATE-52 Open-N/Arm-Z innate hold (ASTRA-R01-21)
    holds.append(
        {
            "hold_id": "HOLD-GATE48-OPENSWITCH2-G48-01-TO-09",
            "subject_id": "OpenSwitch-2 (OSH1_Switch1 + OSH2_Switch2_C_Cterm / D_Cterm_DEVDGGSP, G48-01..G48-09)",
            "gate_id": "GATE-48",
            "category": "stage0_dual_safety_switch_qualification",
            "status": "OPEN_HOLD",
            "source_path": "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md",
            "linked_sub_hold_ids": [
                "HOLD_R4_ALLO_AWAITING_PATENT_CLEAN_SMALL_MOLECULE_2ND_SWITCH",
                "HELD_PENDING_ICASP8_EFFECTOR_MEASUREMENT_CONTRACT_AND_SAME_BANK_VALIDATION",
                "HELD_PENDING_SEPARATELY_ATTRIBUTABLE_SECOND_AND_DUAL_TRIGGER_EVALUATOR_PATH",
            ],
            "confirmed_present_in_doc": (
                "G48-01" in iip0074_text
                and "G48-09" in iip0074_text
                and "HELD_PENDING_ICASP8_EFFECTOR_MEASUREMENT_CONTRACT_AND_SAME_BANK_VALIDATION" in iip0074_text
                and "HELD_PENDING_SEPARATELY_ATTRIBUTABLE_SECOND_AND_DUAL_TRIGGER_EVALUATOR_PATH" in iip0074_text
            ),
            "recorded_condition": (
                "OpenSwitch-2 (OSH1_Switch1 + OSH2_Switch2_C_Cterm / D_Cterm_DEVDGGSP) remains held across "
                "G48-01 through G48-09 pending Stage-0 wet-lab escape, effector measurement contract, same-bank "
                "validation, separately attributable second/dual-trigger evaluator path, and allogeneic R4-Open "
                "patent-clean second-switch clearance."
            ),
        }
    )

    gate52_required_arms: List[str] = []
    if isinstance(topology, Mapping):
        for arm_id, arm_rec in (topology.get("arm_applicability_matrix") or {}).items():
            if "GATE-52" in (arm_rec.get("required_base_gates") or []):
                gate52_required_arms.append(str(arm_id))
    gate52_required_arms.sort()
    if not gate52_required_arms:
        gate52_required_arms = ["Arm-Z-Open-EP", "Open-N"]

    holds.append(
        {
            "hold_id": "HOLD-GATE52-OPENN-ARMZ-INNATE-NK-MACROPHAGE",
            "subject_id": "Open-N (O-Null-v2) & Arm-Z-Open-EP Cloak-Free B2M-/- CIITA-/- Innate NK & Macrophage Gate",
            "subject_ids": gate52_required_arms,
            "gate_id": "GATE-52",
            "category": "stage0_innate_nk_and_macrophage_clearance",
            "status": "OPEN_HOLD",
            "source_path": "docs/GATE-52-ONULL-INNATE-NK-MACROPHAGE-PROTOCOL.md",
            "confirmed_present_in_doc": (
                "GATE-52" in gate52_text
                and "GATE-46-ONULL" in gate52_text
                and "<= 15.0%" in gate52_text
                and "<= 10.0%" in gate52_text
                and "HOLD_MISSING_STRATIFICATION_DATA" in gate52_text
            ),
            "topology_required_base_arms": gate52_required_arms,
            "recorded_condition": (
                "Cloak-free B2M-/- CIITA-/- Open-N (O-Null-v2) and Arm-Z-Open-EP remain strictly held under "
                "GATE-52 / GATE-46-ONULL pending primary human NK cytotoxicity (n >= 6 CMV-serotyped donors, "
                "resting and IFN-gamma-primed mean <= 15.0%, one-sided 95% upper bound <= 20.0%), strictly "
                "non-waivable macrophage phagocytosis (n >= 3 donors, mean <= 10.0%, u95 <= 15.0%), isogenic "
                "controls, and mandatory subset/activating-ligand stratifications on the same physical Stage-7 lot."
            ),
        }
    )

    return holds


def inspect_prior_simulations_and_c3(
    ws3_public: Mapping[str, Any],
    iip0074_text: str,
    wave_verifier_text: str,
    kinome_license_text: str,
) -> Dict[str, Any]:
    # Confirm whether public verifier passes ws5a_results=None, ws5a_manifest=None
    public_passes_none_ws5a = (
        "ws5a_results=None" in wave_verifier_text and "ws5a_manifest=None" in wave_verifier_text
    )
    sw_ver = ws3_public.get("ws5a_frozen_switch2_verification", {})
    construct_summaries = {
        k: {
            "aa_sha256": v.get("aa_sha256"),
            "length_aa": v.get("length_aa"),
            "length_bp": v.get("length_bp"),
            "exact_match_to_ws5a_tier3_manifest": v.get("exact_match_to_ws5a_tier3_manifest"),
            "homodimer_denominators": v.get("homodimer_denominators"),
            "homodimer_protenix_best_ab_clashes_lt2A": v.get("homodimer_protenix_best_ab_clashes_lt2A"),
        }
        for k, v in sorted(sw_ver.items())
        if isinstance(v, Mapping)
    }
    engines_confirmed = [
        eng
        for eng, marker in (
            ("OpenFold3-patched", "OpenFold3"),
            ("Protenix-v1", "Protenix"),
            ("Boltz-2 v2.2.1", "Boltz-2"),
        )
        if marker in iip0074_text
    ]
    apo_md_confirmed = ("5.0 ns" in iip0074_text or "5 ns" in iip0074_text) and ("apo" in iip0074_text.lower())

    return {
        "ws5a_openswitch2_structural_and_md": {
            "verification_status": "reported_raw_unverified",
            "public_verifier_passes_ws5a_none": public_passes_none_ws5a,
            "public_verifier_path": "scripts/verify_iip0073_0076_wave.py",
            "reported_constructs": sorted(sw_ver.keys()),
            "reported_construct_locks": construct_summaries,
            "reported_engines_confirmed_in_iip0074": engines_confirmed,
            "reported_openmm_md_scope": "5.0 ns apo Switch2_C_Cterm monomer ONLY (no 4-OHT-bound homodimer MD)",
            "reported_openmm_apo_md_confirmed_in_iip0074": apo_md_confirmed,
            "protenix_best_sample_ab_clashes_switch2_c": (
                sw_ver.get("Switch2_C_Cterm", {}).get("homodimer_protenix_best_ab_clashes_lt2A")
            ),
            "functional_validation_established": False,
            "complete_coverage_established": False,
            "source_doc": "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md",
            "note": (
                "Public verifier checks translated AA SHA-256 lock in ws3_public_section9p1_metadata.json "
                "with ws5a_results=None and ws5a_manifest=None. Raw GPU structural and apo-MD runs are "
                "therefore recorded strictly as reported_raw_unverified."
            ),
        },
        "rule_c3_quarantined_resources": [
            {
                "resource": "Track 2 AlphaGenome 2 safe-harbor pre-screens",
                "quarantine_status": "QUARANTINED_PRIVATE_RND_PER_RULE_C3",
                "public_export_permitted": False,
                "private_hashes_excluded_by_policy": True,
                "confirmed_in_iip0074": ("QUARANTINED_PRIVATE_RND_PER_RULE_C3" in iip0074_text),
            },
            {
                "resource": "AlphaFold Kinome (Google DeepMind / EMBL-EBI)",
                "upstream_license": "CC BY-NC 4.0",
                "quarantine_status": "QUARANTINED_PRIVATE_RND_PER_RULE_C3",
                "public_export_permitted": False,
                "private_hashes_excluded_by_policy": True,
                "license_notice_path": ".licenses/alphafold_kinome_LICENSE.txt",
                "confirmed_cc_by_nc_in_license": ("CC BY-NC 4.0" in kinome_license_text),
            },
        ],
    }


def inspect_failed_benchmark_history(
    cellgemma_receipt: Mapping[str, Any],
    gate43_text: str,
) -> Dict[str, Any]:
    layer2 = " ".join(cellgemma_receipt.get("epistemic_contract", {}).get("layer_2_repeat_inference_reproducibility", []))
    limitations = list(cellgemma_receipt.get("model_provenance", {}).get("known_v0_1_scoring_limitations", []))

    # Dynamically compute ALL Step-0 metrics directly from structured `step0_benchmark_audit`!
    step0_audit = cellgemma_receipt["step0_benchmark_audit"]
    dv = step0_audit["domain_verdicts"]
    d20276_beta = dv["beta_alpha_multi_cytokine_and_synergy_c1"]["gse254985_beta_cm"]
    d20276_r = float(d20276_beta["pearson_r_r4"])
    d20276_nr = float(d20276_beta["nr_vs_b1_r4"])

    flex_block = dv["tenx_flex_probe_capture_endocrine"]
    flex_arms = [
        v for k, v in sorted(flex_block.items())
        if isinstance(v, Mapping) and k.startswith("gse237448_beta_")
    ]
    if not flex_arms:
        raise ValueError("Missing gse237448_beta_* structured entries in cellgemma_islet_v0_1_receipt.json")
    flex_r = round(sum(float(x["pearson_r_r4"]) for x in flex_arms) / len(flex_arms), 7)
    flex_nr = round(sum(float(x["nr_vs_b1_r4"]) for x in flex_arms) / len(flex_arms), 7)

    rqc_block = dv["endoc_bh1_3p_crispri_zero_leakage"]["all_8_rqc_targets"]
    if not rqc_block:
        raise ValueError("Missing all_8_rqc_targets structured entries in cellgemma_islet_v0_1_receipt.json")
    rqc_r = round(sum(float(x["pearson_r_r4"]) for x in rqc_block.values()) / len(rqc_block), 6)
    rqc_nr = round(sum(float(x["nr_vs_b1_r4"]) for x in rqc_block.values()) / len(rqc_block), 6)

    track1_req = {"r_min": 0.25, "norm_recovery_min": 0.25}
    track2_req = {"r_min": 0.15, "norm_recovery_min": 0.20}
    track1_failed = (
        d20276_r < track1_req["r_min"]
        or d20276_nr < track1_req["norm_recovery_min"]
        or flex_r < track1_req["r_min"]
        or flex_nr < track1_req["norm_recovery_min"]
    )
    track2_failed = (rqc_r < track2_req["r_min"]) or (rqc_nr < track2_req["norm_recovery_min"])
    stop_rule_fired = bool(track1_failed or track2_failed)

    cap_audit = step0_audit["generation_cap_and_truncation_audit"]
    step0_hits, step0_total = (int(cap_audit["step0_4096_token_cap_hits"][0]), int(cap_audit["step0_4096_token_cap_hits"][1]))
    phase1_hits, phase1_total = (
        int(cap_audit["phase1_retained_3072_token_cap_hits"][0]),
        int(cap_audit["phase1_retained_3072_token_cap_hits"][1]),
    )
    phase1_unknown = int(cap_audit["phase1_unknown_stopping_reason_runs"])

    step0_cap_tokens = sorted(
        {
            int(v["token_cap"])
            for k, v in cap_audit.get("by_raw_file", {}).items()
            if k.startswith("step0_") and "token_cap" in v
        }
    )
    phase1_cap_tokens = sorted(
        {
            int(v["token_cap"])
            for k, v in cap_audit.get("by_raw_file", {}).items()
            if k.startswith("phase1_") and "token_cap" in v
        }
    )

    return {
        "benchmark_name": "CellGemma-e4b Step-0 Preregistered Islet Benchmark (GATE-43 / GY-037)",
        "receipt_path": "data/extracted/cellgemma_islet_v0_1_receipt.json",
        "model_id": cellgemma_receipt.get("model_provenance", {}).get("model_id"),
        "model_commit_sha": cellgemma_receipt.get("model_provenance", {}).get("huggingface_commit_sha"),
        "evidence_tier": cellgemma_receipt.get("evidence_tier"),
        "live_headline_delta_pp_today": cellgemma_receipt.get("live_headline_delta_pp_today"),
        "stop_rule_fired": stop_rule_fired,
        "track1_status": "FAILED" if track1_failed else "PASSED",
        "track1_required": track1_req,
        "track1_observed": {
            "d20276_beta_cm_r": d20276_r,
            "d20276_beta_cm_norm_recovery": d20276_nr,
            "flex_6cond_beta_count": len(flex_arms),
            "flex_6cond_beta_r": flex_r,
            "flex_6cond_beta_norm_recovery": flex_nr,
            "computed_from_structured_json": True,
            "confirmed_in_receipt_text": (f"{d20276_r}" in layer2 and f"{flex_r}" in layer2),
        },
        "track2_status": "FAILED" if track2_failed else "PASSED",
        "track2_required": track2_req,
        "track2_observed": {
            "rqc_target_count": len(rqc_block),
            "rqc_8target_r": rqc_r,
            "rqc_8target_norm_recovery": rqc_nr,
            "computed_from_structured_json": True,
            "confirmed_in_receipt_text": (f"{rqc_r}" in layer2 and f"{rqc_nr}" in layer2),
        },
        "domain_verdict_statuses": {k: v.get("status") for k, v in sorted(dv.items())},
        "sampling_protocol_deviation": {
            "planned": "5 input pseudobulks x 3 stochastic draws = 15 samples",
            "executed": "3 input pseudobulks x 1 stochastic draw = 3 samples",
            "confirmed_in_receipt_text": ("3 input pseudobulks x 1 stochastic draw" in layer2),
        },
        "generation_cap_truncation": {
            "step0_cap_hits": step0_hits,
            "step0_total_runs": step0_total,
            "step0_token_cap": step0_cap_tokens[0] if len(step0_cap_tokens) == 1 else step0_cap_tokens,
            "phase1_cap_hits": phase1_hits,
            "phase1_retained_runs": phase1_total,
            "phase1_token_cap": phase1_cap_tokens[0] if len(phase1_cap_tokens) == 1 else phase1_cap_tokens,
            "phase1_unknown_stopping_runs": phase1_unknown,
            "computed_from_structured_json": True,
            "confirmed_in_receipt_text": (
                f"{step0_hits}/{step0_total}" in layer2 and f"{phase1_hits}/{phase1_total}" in layer2
            ),
        },
        "retrospective_concordance_counts": {
            "adversely_flagged_controls": len(
                cellgemma_receipt.get("graveyard_retrospective_concordance_audit", {}).get(
                    "adversely_flagged_controls", {}
                )
            ),
            "missed_or_discrepant_controls": len(
                cellgemma_receipt.get("graveyard_retrospective_concordance_audit", {}).get(
                    "missed_or_discrepant_controls", {}
                )
            ),
            "audit_classification": cellgemma_receipt.get(
                "graveyard_retrospective_concordance_audit", {}
            ).get("audit_classification"),
        },
        "gate43_gy037_warn_retained": ("gy037_warn_retained = True" in gate43_text),
        "known_scoring_limitations_count": len(limitations),
        "v1_checks_disposition": (
            "CUT CellGemma column from /checks v1; retain historical failed-benchmark record "
            "and GATE-43 / GY-037 precautionary WARN history."
        ),
    }


def inspect_export_and_website_contract(
    science_repo: Path,
    website_repo: Path,
    manifest: Mapping[str, Any],
) -> Dict[str, Any]:
    gen_script = (science_repo / "scripts/generate_release_manifest.py").read_text(encoding="utf-8")
    py_allowlist = _extract_python_string_collection(gen_script, "PUBLIC_PACKAGE_INCLUDED_PATHS")
    man_allowlist = list(
        manifest.get("public_redistribution_allowlist_spec", {}).get("public_package_included_paths", [])
    )
    in_manifest_not_in_py = sorted(set(man_allowlist) - set(py_allowlist))
    in_py_not_in_manifest = sorted(set(py_allowlist) - set(man_allowlist))
    data_checks_in_script = "data/checks" in gen_script
    data_checks_in_manifest_allowlist = any("data/checks" in p for p in man_allowlist)

    web_info: Dict[str, Any] = {"website_repo_label": website_repo.name, "available": website_repo.is_dir()}
    if website_repo.is_dir():
        mcp_path = website_repo / "mcp_tool_schemas.json"
        if mcp_path.is_file():
            mcp_doc = read_json_strict(mcp_path)
            tools = mcp_doc.get("tools", mcp_doc) if isinstance(mcp_doc, dict) else mcp_doc
            overview_enum: List[str] = []
            graveyard_enum: List[str] = []
            for t in tools:
                name = t.get("name")
                props = (t.get("inputSchema") or {}).get("properties") or {}
                if name == "get_blueprint_overview":
                    overview_enum = list((props.get("design") or {}).get("enum") or [])
                elif name == "check_against_graveyard":
                    graveyard_enum = list((props.get("design") or {}).get("enum") or [])
            web_info["mcp_tool_schemas_sha256"] = sha256_file(mcp_path)
            web_info["mcp_get_blueprint_overview_design_enum_count"] = len(overview_enum)
            web_info["mcp_get_blueprint_overview_design_enum"] = overview_enum
            web_info["mcp_check_against_graveyard_design_enum_count"] = len(graveyard_enum)
            web_info["mcp_check_against_graveyard_design_enum"] = graveyard_enum
            web_info["mcp_discoverable_vs_executable_selector_gap_still_present"] = (
                len(overview_enum) != len(graveyard_enum)
            )

        smoke_path = website_repo / "connector/scripts/smoke-http.mjs"
        if smoke_path.is_file():
            smoke_text = smoke_path.read_text(encoding="utf-8")
            web_info["smoke_http_sha256"] = sha256_file(smoke_path)
            web_info["smoke_http_checks_studies_642_and_ceg_1289"] = (
                "counts?.studies === 642" in smoke_text and "counts?.ceg_studies === 1289" in smoke_text
            )

        overview_bundle_path = website_repo / "connector/bundle/islet-1-draft/blueprint/overview.json"
        if overview_bundle_path.is_file():
            ov_doc = read_json_strict(overview_bundle_path)
            ov_counts = ov_doc.get("counts", {})
            web_info["connector_overview_bundle_counts_schema"] = {
                "studies": ov_counts.get("studies"),
                "cegStudies": ov_counts.get("cegStudies"),
                "ceg_studies": ov_counts.get("ceg_studies"),
                "dual_key_parity_exact": (
                    ov_counts.get("cegStudies") == ov_counts.get("ceg_studies")
                    and ov_counts.get("studies") != ov_counts.get("ceg_studies")
                ),
            }

        release_bundle_path = website_repo / "connector/bundle/islet-1-draft/release.json"
        if release_bundle_path.is_file():
            rel_doc = read_json_strict(release_bundle_path)
            rel_counts = rel_doc.get("counts", {})
            web_info["connector_release_bundle_counts_schema"] = {
                "latestDecision": rel_doc.get("latestDecision"),
                "studies": rel_counts.get("studies"),
                "cegStudies": rel_counts.get("cegStudies"),
                "ceg_studies_present": ("ceg_studies" in rel_counts),
            }

        src_release_path = website_repo / "src/data/release.json"
        if src_release_path.is_file():
            src_rel_doc = read_json_strict(src_release_path)
            web_info["website_src_release_json_latest_decision"] = src_rel_doc.get("latestDecision")

        export_path = website_repo / "scripts/export/export-public.mjs"
        if export_path.is_file():
            web_info["export_public_mjs_sha256"] = sha256_file(export_path)

    public_bundle_allowlist = cs.compute_public_bundle_allowlist(manifest)
    inspected_allowlist_status = {
        rel: (rel in public_bundle_allowlist) for rel in KEY_INSPECTED_SCIENCE_FILES
    }

    return {
        "data_checks_in_generate_release_manifest_py": data_checks_in_script,
        "data_checks_in_manifest_public_allowlist": data_checks_in_manifest_allowlist,
        "public_package_included_paths_py_count": len(py_allowlist),
        "manifest_public_allowlist_count": len(man_allowlist),
        "public_bundle_allowlist_count": len(public_bundle_allowlist),
        "public_bundle_allowlist_sha256": cs.canonical_sha256(sorted(public_bundle_allowlist)),
        "inspected_files_public_allowlist_status": inspected_allowlist_status,
        "inspected_files_outside_public_allowlist": sorted(
            rel for rel, allowed in inspected_allowlist_status.items() if not allowed
        ),
        "allowlist_paths_in_manifest_omitted_from_py_constant": in_manifest_not_in_py,
        "allowlist_paths_in_py_constant_omitted_from_manifest": in_py_not_in_manifest,
        "manifest_total_artifacts": len(manifest.get("artifacts", {})),
        "website_cross_surface_audit": web_info,
    }


def _find_privacy_guard_allowlist_callers(py_text: str) -> List[Dict[str, Any]]:
    """Locate single-line and multi-line calls to verify_public_bundle_privacy_guard using PUBLIC_PACKAGE_INCLUDED_PATHS."""
    tree = ast.parse(py_text)
    lines = py_text.splitlines()
    callers: List[Dict[str, Any]] = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        fn_name: Optional[str] = None
        if isinstance(node.func, ast.Name):
            fn_name = node.func.id
        elif isinstance(node.func, ast.Attribute):
            fn_name = node.func.attr
        if fn_name != "verify_public_bundle_privacy_guard":
            continue
        ref_found = False
        for arg_node in list(node.args) + [kw.value for kw in node.keywords]:
            for sub in ast.walk(arg_node):
                if isinstance(sub, ast.Name) and sub.id == "PUBLIC_PACKAGE_INCLUDED_PATHS":
                    ref_found = True
                    break
                if isinstance(sub, ast.Attribute) and sub.attr == "PUBLIC_PACKAGE_INCLUDED_PATHS":
                    ref_found = True
                    break
            if ref_found:
                break
        if ref_found:
            end_ln = getattr(node, "end_lineno", node.lineno) or node.lineno
            stmt = " ".join(lines[i - 1].strip() for i in range(node.lineno, end_ln + 1))
            callers.append({"line": node.lineno, "end_line": end_ln, "statement": stmt})
    callers.sort(key=lambda item: (item["line"], item["end_line"]))
    return callers


def detect_post_audit_contradictions_and_allowlist_audit(
    website_repo: Path,
    registry: Mapping[str, Any],
    topology: Mapping[str, Any],
    topo_ver: Mapping[str, Any],
    doc_facts: Mapping[str, Any],
    rankings: Optional[Mapping[str, Any]],
    product_defs: Mapping[str, Any],
    manifest: Mapping[str, Any],
    readme_text: str,
    claude_text: Optional[str],
    gen_manifest_text: str,
    supporting_boundaries_test_text: str,
    prereq_ledger: Mapping[str, Any],
    blueprint_text: Optional[str] = None,
) -> Dict[str, Any]:
    contradictions: List[Dict[str, Any]] = []

    # 1. DEC-166 vs DEC-167 version-tag lag across registry/topology/docs/website release JSON
    dec_log_latest = prereq_ledger.get("decision_log_latest_decision")
    readme_banner_m = re.search(r"latest decision `(DEC-\d{3,})`", readme_text)
    readme_banner_dec = readme_banner_m.group(1) if readme_banner_m else None
    readme_mentions_dec167 = "DEC-167" in readme_text

    blueprint_banner_dec: Optional[str] = None
    blueprint_mentions_dec167: Optional[bool] = None
    if blueprint_text is not None:
        bp_banner_m = re.search(r"latest decision `(DEC-\d{3,})`", blueprint_text)
        blueprint_banner_dec = bp_banner_m.group(1) if bp_banner_m else None
        blueprint_mentions_dec167 = "DEC-167" in blueprint_text

    website_available = website_repo.is_dir()
    website_conn_rel_dec: Optional[str] = None
    website_src_rel_dec: Optional[str] = None
    conn_rel_p = website_repo / "connector/bundle/islet-1-draft/release.json"
    if conn_rel_p.is_file():
        website_conn_rel_dec = read_json_strict(conn_rel_p).get("latestDecision")
    src_rel_p = website_repo / "src/data/release.json"
    if src_rel_p.is_file():
        website_src_rel_dec = read_json_strict(src_rel_p).get("latestDecision")

    in_repo_surfaces: Dict[str, Optional[str]] = {
        "docs/PROJECT-DECISIONS-LOG.md": dec_log_latest,
        "README.md (banner latest decision)": readme_banner_dec,
        "data/protocols/blueprint_spec_registry.json": registry.get("versioning", {}).get("latest_decision"),
        "data/protocols/stage0_master_gate_topology_v0.9.1.json": topology.get("latest_amendment_decision_id"),
        "data/extracted/stage0_master_gate_topology_verification_v0.9.1.json": topo_ver.get(
            "latest_amendment_decision_id"
        ),
        "data/extracted/documentation_facts_v0.8.0.json": doc_facts.get("blueprint_spec_registry", {})
        .get("versioning", {})
        .get("latest_decision"),
    }
    if blueprint_text is not None:
        in_repo_surfaces["ISLET-1-BLUEPRINT.md (banner latest decision)"] = blueprint_banner_dec

    surface_decisions: Dict[str, Optional[str]] = dict(in_repo_surfaces)
    surface_decisions["OpenIslet-Website/connector/bundle/islet-1-draft/release.json"] = website_conn_rel_dec
    surface_decisions["OpenIslet-Website/src/data/release.json"] = website_src_rel_dec

    lagging_surfaces = sorted(
        surf
        for surf, dec in surface_decisions.items()
        if dec is not None and dec_log_latest is not None and dec != dec_log_latest
    )
    missing_in_repo_tags = sorted(surf for surf, dec in in_repo_surfaces.items() if dec is None)
    c1_detected = (len(lagging_surfaces) > 0) or (len(missing_in_repo_tags) > 0)

    if c1_detected:
        lag_summary = ", ".join(f"{s}={surface_decisions[s]}" for s in lagging_surfaces)
        miss_note = (
            f"; missing required in-repo tags: {missing_in_repo_tags}" if missing_in_repo_tags else ""
        )
        web_note = "" if website_available else " (OpenIslet-Website directory not present; website surfaces skipped)"
        c1_details = (
            f"Authoritative docs/PROJECT-DECISIONS-LOG.md latest decision is {dec_log_latest}, "
            f"but {len(lagging_surfaces)} checked surface(s) lag ({lag_summary}){miss_note}.{web_note}"
        )
    else:
        web_note = (
            "including OpenIslet-Website release JSONs"
            if website_available
            else "(OpenIslet-Website directory not present; in-repo surfaces checked)"
        )
        c1_details = (
            f"No version-tag lag detected: all checked surfaces match docs/PROJECT-DECISIONS-LOG.md "
            f"({dec_log_latest}) {web_note}."
        )

    contradictions.append(
        {
            "contradiction_id": "CONTRADICTION-01-DEC166-VS-DEC167-VERSION-TAG-LAG",
            "detected": c1_detected,
            "severity": "cross_surface_version_lag",
            "authoritative_decision_log_latest": dec_log_latest,
            "website_available": website_available,
            "readme_body_mentions_dec167": readme_mentions_dec167,
            "blueprint_body_mentions_dec167": blueprint_mentions_dec167,
            "public_bundle_only_contradiction_confirmed": bool(
                (readme_mentions_dec167 and readme_banner_dec == "DEC-166")
                or (blueprint_mentions_dec167 and blueprint_banner_dec == "DEC-166")
            ),
            "public_bundle_dec167_evidence_surfaces": [
                s
                for s, present in (
                    ("README.md (body references under DEC-167)", readme_mentions_dec167),
                    ("ISLET-1-BLUEPRINT.md (body references DEC-167)", bool(blueprint_mentions_dec167)),
                )
                if present
            ],
            "surface_declared_latest_decisions": surface_decisions,
            "lagging_surfaces": lagging_surfaces,
            "lagging_surfaces_count": len(lagging_surfaces),
            "missing_in_repo_decision_tags": missing_in_repo_tags,
            "details": c1_details,
        }
    )

    # 2. README.md current Layer-1 replay scores vs blueprint_spec_registry.json & islet1_candidate_stack_rankings.json
    readme_scores_m = re.search(
        r"current Layer-1 replay `A #1 = ([0-9.]+)`, `X #2 = ([0-9.]+)`, `B #25 = ([0-9.]+)`",
        readme_text,
    )
    readme_a = float(readme_scores_m.group(1)) if readme_scores_m else None
    readme_x = float(readme_scores_m.group(2)) if readme_scores_m else None
    readme_b = float(readme_scores_m.group(3)) if readme_scores_m else None

    reg_core3 = {e["canonical_id"]: e for e in registry["design_catalog"]["reference_track"]["core_3"]}
    reg_a = float(reg_core3["A"]["layer1_composite_score"])
    reg_x = float(reg_core3["X"]["historical_layer1_comparator"]["layer1_composite_score"])
    reg_b = float(reg_core3["B"]["historical_layer1_comparator"]["layer1_composite_score"])

    top15 = rankings.get("top_15_combinatorial_search_results", []) if isinstance(rankings, Mapping) else []
    rank1_a_score: Optional[float] = None
    rank2_x_score: Optional[float] = None
    for row in top15:
        rk_num = row.get("global_rank_among_all_combinations")
        if rk_num == 1 and rank1_a_score is None:
            rank1_a_score = float(row["composite_series_system_utility"])
        elif rk_num == 2 and rank2_x_score is None:
            rank2_x_score = float(row["composite_series_system_utility"])

    c2_mismatches: List[str] = []
    if readme_a is not None and readme_a != reg_a:
        c2_mismatches.append(f"README.md A #1 ({readme_a}) != registry ({reg_a})")
    if readme_x is not None and readme_x != reg_x:
        c2_mismatches.append(f"README.md X #2 ({readme_x}) != registry ({reg_x})")
    if readme_b is not None and readme_b != reg_b:
        c2_mismatches.append(f"README.md B #25 ({readme_b}) != registry ({reg_b})")
    if rank1_a_score is not None and readme_a is not None and readme_a != rank1_a_score:
        c2_mismatches.append(f"README.md A #1 ({readme_a}) != rankings rank 1 ({rank1_a_score})")
    if rank2_x_score is not None and readme_x is not None and readme_x != rank2_x_score:
        c2_mismatches.append(f"README.md X #2 ({readme_x}) != rankings rank 2 ({rank2_x_score})")
    if rank1_a_score is not None and reg_a != rank1_a_score:
        c2_mismatches.append(f"registry A ({reg_a}) != rankings rank 1 ({rank1_a_score})")
    if rank2_x_score is not None and reg_x != rank2_x_score:
        c2_mismatches.append(f"registry X ({reg_x}) != rankings rank 2 ({rank2_x_score})")

    c2_detected = len(c2_mismatches) > 0
    c2_details = (
        f"Score discrepancy detected: {'; '.join(c2_mismatches)}."
        if c2_detected
        else (
            f"No score discrepancy detected: README.md current Layer-1 replay "
            f"(A={readme_a}, X={readme_x}, B={readme_b}) matches blueprint_spec_registry.json "
            f"(A={reg_a}, X={reg_x}, B={reg_b}) and islet1_candidate_stack_rankings.json "
            f"(rank 1={rank1_a_score}, rank 2={rank2_x_score})."
        )
    )
    contradictions.append(
        {
            "contradiction_id": "CONTRADICTION-02-README-DESIGN-X-SCORE-0P1052-VS-0P1053",
            "detected": c2_detected,
            "severity": "numeric_score_discrepancy",
            "surfaces": [
                "README.md",
                "data/protocols/blueprint_spec_registry.json",
                "data/extracted/islet1_candidate_stack_rankings.json",
            ],
            "public_bundle_surfaces": [
                "README.md",
                "ISLET-1-BLUEPRINT.md",
                "data/protocols/blueprint_spec_registry.json",
                "data/extracted/documentation_facts_v0.8.0.json",
            ],
            "public_bundle_only_contradiction_confirmed": bool(
                (readme_a is not None and readme_a != reg_a)
                or (readme_x is not None and readme_x != reg_x)
                or (readme_b is not None and readme_b != reg_b)
            ),
            "mismatched_fields": c2_mismatches,
            "observed_values": {
                "readme_replay_line_found": (readme_scores_m is not None),
                "readme_current_replay_A_X_B": {"A": readme_a, "X": readme_x, "B": readme_b},
                "registry_core3_A_X_B": {"A": reg_a, "X": reg_x, "B": reg_b},
                "rankings_rank1_composite_utility": rank1_a_score,
                "rankings_rank2_composite_utility": rank2_x_score,
            },
            "details": c2_details,
        }
    )

    # 3. CLAUDE.md internal & vs-doc_facts edit-count contradiction (261 vs 244 edits) and stale 0.1093 / 0.0673 / 0.1055
    claude_available = isinstance(claude_text, str)
    claude_src = claude_text if claude_available else ""
    claude_gen_edits_m = re.search(r"(\d+)\s+edit entries and\s+(\d+)\s+expanded gene occurrences", claude_src)
    claude_prose_edits_m = re.search(
        r"`(\d+)/\1`\s+genetic edit entries\s+\[`(\d+)`\s+expanded gene tokens",
        claude_src,
    )
    gen_edits = int(claude_gen_edits_m.group(1)) if claude_gen_edits_m else None
    gen_expanded = int(claude_gen_edits_m.group(2)) if claude_gen_edits_m else None
    prose_edits = int(claude_prose_edits_m.group(1)) if claude_prose_edits_m else None
    prose_expanded = int(claude_prose_edits_m.group(2)) if claude_prose_edits_m else None

    doc_corpus = doc_facts.get("corpus", {})
    auth_edits = int(doc_corpus["raw_edit_entries"]) if "raw_edit_entries" in doc_corpus else None
    auth_expanded = int(doc_corpus["expanded_gene_occurrences"]) if "expanded_gene_occurrences" in doc_corpus else None

    slot_a_m = re.search(r"`Slot A` `#1`[^`]*`ISLET1_CHASSIS_A_UNIVERSAL_LEAN_4LOCUS`[^\n]*?`([0-9.]+)`", claude_src)
    slot_b_m = re.search(
        r"`Slot B` `#25`[^`]*`ISLET1_CHASSIS_B_HLA_C_RETAINED_6LOCUS_HYPOTHESIS`[^\n]*?`([0-9.]+)`",
        claude_src,
    )
    slot_x_m = re.search(r"`Slot X` `#2`[^`]*`ISLET1_CHASSIS_X_EMERGENT_CHALLENGER`[^\n]*?`([0-9.]+)`", claude_src)
    claude_slot_a = float(slot_a_m.group(1)) if slot_a_m else None
    claude_slot_b = float(slot_b_m.group(1)) if slot_b_m else None
    claude_slot_x = float(slot_x_m.group(1)) if slot_x_m else None

    claude_internal_edit_mismatch = (
        (gen_edits is not None and prose_edits is not None and gen_edits != prose_edits)
        or (gen_expanded is not None and prose_expanded is not None and gen_expanded != prose_expanded)
    )
    claude_doc_facts_edit_mismatch = (
        (auth_edits is not None and gen_edits is not None and gen_edits != auth_edits)
        or (auth_edits is not None and prose_edits is not None and prose_edits != auth_edits)
        or (auth_expanded is not None and gen_expanded is not None and gen_expanded != auth_expanded)
        or (auth_expanded is not None and prose_expanded is not None and prose_expanded != auth_expanded)
    )
    claude_edit_contradiction = bool(claude_internal_edit_mismatch or claude_doc_facts_edit_mismatch)
    claude_stale_scores = (
        (claude_slot_a is not None and claude_slot_a != reg_a)
        or (claude_slot_b is not None and claude_slot_b != reg_b)
        or (claude_slot_x is not None and claude_slot_x != reg_x)
    )
    c3_detected = bool(claude_edit_contradiction or claude_stale_scores)

    c3_issues: List[str] = []
    if claude_edit_contradiction:
        c3_issues.append(
            f"edit/expanded-gene mismatch (CLAUDE generated={gen_edits}/{gen_expanded}, "
            f"CLAUDE prose={prose_edits}/{prose_expanded}, documentation_facts={auth_edits}/{auth_expanded})"
        )
    if claude_stale_scores:
        c3_issues.append(
            f"stale slot scores ({claude_slot_a} / {claude_slot_b} / {claude_slot_x} "
            f"vs registry {reg_a} / {reg_b} / {reg_x})"
        )
    c3_details = (
        f"CLAUDE.md discrepancy detected: {'; '.join(c3_issues)}."
        if c3_detected
        else (
            f"No CLAUDE.md edit-count or slot-score discrepancy detected: edits ({gen_edits}/{gen_expanded} "
            f"generated and {prose_edits}/{prose_expanded} prose match documentation_facts "
            f"{auth_edits}/{auth_expanded}) and slot scores ({claude_slot_a} / {claude_slot_b} / "
            f"{claude_slot_x}) match blueprint_spec_registry.json."
        )
    )
    contradictions.append(
        {
            "contradiction_id": "CONTRADICTION-03-CLAUDE-MD-INTERNAL-EDIT-COUNT-AND-STALE-SCORES",
            "detected": c3_detected,
            "severity": "internal_doc_contradiction_and_stale_scores",
            "public_bundle_eligible": False,
            "public_exclusion_reason": (
                "CLAUDE.md is a private local-only repository file outside the 1,036-file public bundle allowlist; "
                "retained in private Stage-1/Stage-4 audit ledgers only and excluded from all public projections."
            ),
            "surfaces": [
                "CLAUDE.md",
                "data/extracted/documentation_facts_v0.8.0.json",
                "data/protocols/blueprint_spec_registry.json",
            ],
            "edit_count_contradiction_detected": claude_edit_contradiction,
            "internal_edit_mismatch_detected": claude_internal_edit_mismatch,
            "doc_facts_edit_mismatch_detected": claude_doc_facts_edit_mismatch,
            "stale_scores_detected": claude_stale_scores,
            "observed_values": {
                "claude_generated_facts_edits": gen_edits,
                "claude_generated_facts_expanded_genes": gen_expanded,
                "claude_prose_genetic_edits": prose_edits,
                "claude_prose_expanded_gene_tokens": prose_expanded,
                "authoritative_doc_facts_edits": auth_edits,
                "authoritative_doc_facts_expanded_genes": auth_expanded,
                "claude_prose_slot_scores": {"A": claude_slot_a, "B": claude_slot_b, "X": claude_slot_x},
                "authoritative_registry_scores": {"A": reg_a, "B": reg_b, "X": reg_x},
            },
            "details": c3_details,
        }
    )

    # 4. ISLET1_DESIGN_A_V080_REF Gate 34 applicability contradiction (product_defs vs topology)
    pdef_design_a = next(
        (p for p in product_defs.get("products", []) if p.get("product_variant_id") == "ISLET1_DESIGN_A_V080_REF"),
        None,
    )
    pdef_a_pending_gates = (
        list(pdef_design_a.get("pending_assay_gates", [])) if isinstance(pdef_design_a, Mapping) else []
    )
    gate34_re = re.compile(r"(?<![A-Za-z0-9])(?:Gate\s+34|GATE-34)(?![A-Za-z0-9])", re.IGNORECASE)
    pdef_a_lists_gate34 = any(bool(gate34_re.search(str(g))) for g in pdef_a_pending_gates)

    topo_arm_a = topology.get("arm_applicability_matrix", {}).get("A", {})
    topo_a_v090_cand = topo_arm_a.get("v090_hygiene_candidate_id")
    topo_a_v090_extra = list(topo_arm_a.get("v090_candidate_extra_gates") or [])
    topo_a_req = list(topo_arm_a.get("required_base_gates") or [])
    topo_gate34_v090_only = ("GATE-34" in topo_a_v090_extra) and ("GATE-34" not in topo_a_req)
    c4_detected = bool(pdef_a_lists_gate34 and ("GATE-34" not in topo_a_req))
    c4_details = (
        (
            "islet1_product_definitions_v0.8.0.json lists Gate 34 in pending_assay_gates on "
            "ISLET1_DESIGN_A_V080_REF, whereas stage0_master_gate_topology_v0.9.1.json scopes GATE-34 "
            f"strictly to v090_candidate_extra_gates for {topo_a_v090_cand}."
            if topo_gate34_v090_only
            else (
                "islet1_product_definitions_v0.8.0.json lists Gate 34 in pending_assay_gates on "
                "ISLET1_DESIGN_A_V080_REF, but GATE-34 is not in topology required_base_gates for Arm A."
            )
        )
        if c4_detected
        else (
            "No Gate 34 applicability contradiction detected between ISLET1_DESIGN_A_V080_REF in "
            "islet1_product_definitions_v0.8.0.json and Arm A in stage0_master_gate_topology_v0.9.1.json."
        )
    )
    contradictions.append(
        {
            "contradiction_id": "CONTRADICTION-04-DESIGN-A-V080-REF-GATE34-APPLICABILITY",
            "detected": c4_detected,
            "severity": "gate_applicability_contradiction",
            "surfaces": [
                "data/protocols/islet1_product_definitions_v0.8.0.json",
                "data/protocols/stage0_master_gate_topology_v0.9.1.json",
            ],
            "observed_values": {
                "product_defs_ISLET1_DESIGN_A_V080_REF_pending_assay_gates": pdef_a_pending_gates,
                "product_defs_lists_gate34_on_v080_ref": pdef_a_lists_gate34,
                "topology_arm_A_product_id": topo_arm_a.get("product_id"),
                "topology_arm_A_v090_hygiene_candidate_id": topo_a_v090_cand,
                "topology_arm_A_v090_candidate_extra_gates": topo_a_v090_extra,
                "topology_arm_A_gate34_in_required_base_gates": ("GATE-34" in topo_a_req),
                "topology_arm_A_gate34_v090_only": topo_gate34_v090_only,
            },
            "details": c4_details,
        }
    )

    # 5. PUBLIC_PACKAGE_INCLUDED_PATHS (38 entries) omitting .github/workflows/ci.yml (39 entries in manifest.json)
    py_allowlist = _extract_python_string_collection(gen_manifest_text, "PUBLIC_PACKAGE_INCLUDED_PATHS")
    man_allowlist = list(
        manifest.get("public_redistribution_allowlist_spec", {}).get("public_package_included_paths", [])
    )
    omitted_from_py = sorted(set(man_allowlist) - set(py_allowlist))
    omitted_from_manifest = sorted(set(py_allowlist) - set(man_allowlist))
    caller_lines = _find_privacy_guard_allowlist_callers(supporting_boundaries_test_text)

    c5_detected = len(omitted_from_py) > 0 or len(omitted_from_manifest) > 0
    c5_details = (
        f"PUBLIC_PACKAGE_INCLUDED_PATHS in scripts/generate_release_manifest.py has {len(py_allowlist)} "
        f"entries (omitting {omitted_from_py} vs manifest.json's {len(man_allowlist)} entries; extra in py: "
        f"{omitted_from_manifest}), while tests/test_round3_supporting_boundaries.py has "
        f"{len(caller_lines)} active verify_public_bundle_privacy_guard() caller(s) passing PUBLIC_PACKAGE_INCLUDED_PATHS."
        if c5_detected
        else (
            f"No allowlist gap detected: PUBLIC_PACKAGE_INCLUDED_PATHS ({len(py_allowlist)} entries) "
            f"matches manifest.json ({len(man_allowlist)} entries) exactly across {len(caller_lines)} "
            "active verify_public_bundle_privacy_guard() caller(s)."
        )
    )
    contradictions.append(
        {
            "contradiction_id": "CONTRADICTION-05-ALLOWLIST-PRIVACY-GUARD-OMITS-CI-YML",
            "detected": c5_detected,
            "severity": "privacy_guard_allowlist_gap",
            "surfaces": [
                "scripts/generate_release_manifest.py",
                "manifest.json",
                "tests/test_round3_supporting_boundaries.py",
            ],
            "observed_values": {
                "generate_release_manifest_py_constant_name": "PUBLIC_PACKAGE_INCLUDED_PATHS",
                "generate_release_manifest_py_count": len(py_allowlist),
                "manifest_json_public_package_included_paths_count": len(man_allowlist),
                "paths_in_manifest_omitted_from_py_constant": omitted_from_py,
                "paths_in_py_constant_omitted_from_manifest": omitted_from_manifest,
                "active_privacy_guard_callers_in_supporting_boundaries_test": caller_lines,
            },
            "details": c5_details,
        }
    )

    return {
        "total_contradiction_checks": len(contradictions),
        "detected_count": sum(1 for c in contradictions if c["detected"]),
        "contradictions": contradictions,
    }


def _inspect_tracer_step_origin_lines(py_text: str) -> Dict[str, Any]:
    lines = py_text.splitlines()
    tree = ast.parse(py_text)

    fn_spans: Dict[str, Tuple[int, int]] = {}
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name in (
            "_resolve_and_verify_tracer_step_origin",
            "_resolve_and_verify_dec134_step_origin",
        ):
            if node.end_lineno is None:
                raise ValueError(f"Missing end_lineno for {node.name}")
            fn_spans[node.name] = (node.lineno, node.end_lineno)

    if "_resolve_and_verify_tracer_step_origin" not in fn_spans:
        raise ValueError("Missing _resolve_and_verify_tracer_step_origin in verify_iip0070_stage0_harvest.py")
    tr_start, tr_end = fn_spans["_resolve_and_verify_tracer_step_origin"]
    tr_last_hold_line = tr_start
    for ln_no in range(tr_start, tr_end + 1):
        if "HOLD_HARVEST1_TRACER_ORIGIN_MISSING_OR_CENSORED" in lines[ln_no - 1]:
            tr_last_hold_line = ln_no

    dec134_span = fn_spans.get("_resolve_and_verify_dec134_step_origin")

    tr61_start: Optional[int] = None
    tr68_msg_line: Optional[int] = None
    tr69_start: Optional[int] = None
    tr74_verdict_line: Optional[int] = None
    highest_tr_num = 0

    for idx, ln in enumerate(lines, 1):
        for m in re.finditer(r"#\s*TR(\d+)(?:\.\.TR(\d+))?\b", ln):
            n = int(m.group(1))
            if n > highest_tr_num:
                highest_tr_num = n
            if m.group(2) is not None:
                n2 = int(m.group(2))
                if n2 > highest_tr_num:
                    highest_tr_num = n2
        if tr61_start is None and re.search(r"#\s*TR61\.\.TR68\b", ln):
            tr61_start = idx
        if tr68_msg_line is None and "TR68 fail-first precedence" in ln:
            tr68_msg_line = idx
        if tr69_start is None and re.search(r"#\s*TR69\.\.TR74\b", ln):
            tr69_start = idx
        if tr69_start is not None and tr74_verdict_line is None and 'tr74a["verdict"]' in ln:
            tr74_verdict_line = idx

    if tr61_start is None or tr68_msg_line is None or tr69_start is None or tr74_verdict_line is None:
        raise ValueError(
            f"Unable to locate TR61..TR68 / TR69..TR74 line anchors: "
            f"tr61={tr61_start}, tr68={tr68_msg_line}, tr69={tr69_start}, tr74={tr74_verdict_line}"
        )
    if not (tr61_start < tr68_msg_line < tr69_start < tr74_verdict_line):
        raise ValueError(
            f"TR61..TR68 / TR69..TR74 anchors out of order: "
            f"tr61={tr61_start}, tr68={tr68_msg_line}, tr69={tr69_start}, tr74={tr74_verdict_line}"
        )

    def _enclosing_stmt_end(target_line: int) -> int:
        best_span: Optional[int] = None
        best_end = target_line
        compound_types = (
            ast.FunctionDef,
            ast.AsyncFunctionDef,
            ast.ClassDef,
            ast.If,
            ast.For,
            ast.AsyncFor,
            ast.While,
            ast.With,
            ast.AsyncWith,
            ast.Try,
        )
        for node in ast.walk(tree):
            if isinstance(node, ast.stmt) and not isinstance(node, compound_types):
                st_ln = getattr(node, "lineno", None)
                en_ln = getattr(node, "end_lineno", None)
                if st_ln is not None and en_ln is not None and st_ln <= target_line <= en_ln:
                    span = en_ln - st_ln
                    if best_span is None or span < best_span:
                        best_span = span
                        best_end = en_ln
        return best_end

    tr68_stmt_end = _enclosing_stmt_end(tr68_msg_line)
    tr74_stmt_end = _enclosing_stmt_end(tr74_verdict_line)

    return {
        "script_path": "scripts/verify_iip0070_stage0_harvest.py",
        "resolver_function_name": "_resolve_and_verify_tracer_step_origin",
        "resolver_start_line": tr_start,
        "resolver_last_hold_return_line": tr_last_hold_line,
        "resolver_def_end_line": tr_end,
        "resolver_pin": f"verify_iip0070_stage0_harvest.py:{tr_start}-{tr_last_hold_line}",
        "dec134_resolver_function_name": "_resolve_and_verify_dec134_step_origin",
        "dec134_resolver_span": list(dec134_span) if dec134_span is not None else None,
        "tr61_to_tr68_start_line": tr61_start,
        "tr61_to_tr68_end_line": tr68_msg_line,
        "tr61_to_tr68_statement_end_line": tr68_stmt_end,
        "tr61_to_tr68_pin": f"L{tr61_start}-{tr68_msg_line}",
        "tr69_to_tr74_start_line": tr69_start,
        "tr69_to_tr74_end_line": tr74_verdict_line,
        "tr69_to_tr74_statement_end_line": tr74_stmt_end,
        "tr69_to_tr74_pin": f"L{tr69_start}-{tr74_verdict_line}",
        "highest_tr_self_test_id": f"TR{highest_tr_num}" if highest_tr_num else None,
        "zero_silent_origin_rebasing_enforced": (
            "HOLD_HARVEST1_TRACER_ORIGIN_MISSING_OR_CENSORED" in py_text
            and "HOLD_HARVEST1_DEC134_ORIGIN_MISSING_OR_CENSORED" in py_text
        ),
    }


def inspect_stage6_exposure_and_tracer_pins(
    repo: Path,
    harvest_script_text: str,
    ceg: Mapping[str, Any],
    graveyard: Mapping[str, Any],
) -> Dict[str, Any]:
    tracer_pin = _inspect_tracer_step_origin_lines(harvest_script_text)
    tracer_pin["script_sha256"] = sha256_file(repo / "scripts/verify_iip0070_stage0_harvest.py")

    candidate_specs: Tuple[Dict[str, Any], ...] = (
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
            "candidate_key": "UP421",
            "display_label": "UP421 (PMID:40757665 / PMID:42430558)",
            "pmids": ["40757665", "42430558"],
            "search_terms": ["40757665", "42430558", "UP421"],
        },
        {
            "candidate_key": "zimislecel",
            "display_label": "zimislecel / VX-880 (PMID:40544428)",
            "pmids": ["40544428"],
            "search_terms": ["40544428", "zimislecel", "VX-880"],
        },
        {
            "candidate_key": "Di_Stasi",
            "display_label": "Di Stasi iCasp9 (PMID:22047558)",
            "pmids": ["22047558"],
            "search_terms": ["22047558", "Di Stasi"],
        },
        {
            "candidate_key": "VX_264",
            "display_label": "VX-264 (NCT05791201)",
            "pmids": [],
            "search_terms": ["VX-264", "NCT05791201"],
        },
    )

    term_matchers: Dict[str, Tuple[Tuple[str, ...], re.Pattern[str]]] = {
        spec["candidate_key"]: (
            tuple(t.lower() for t in spec["search_terms"]),
            re.compile(
                r"(?<![A-Za-z0-9])(?:"
                + "|".join(re.escape(t.lower()) for t in spec["search_terms"])
                + r")(?![A-Za-z0-9])"
            ),
        )
        for spec in candidate_specs
    }

    # Structured CEG and Graveyard matching
    ceg_studies = ceg.get("studies", {})
    ceg_study_blobs: List[Tuple[str, str]] = [
        (str(k), f"{k} {json.dumps(v, sort_keys=True, ensure_ascii=False)}".lower())
        for k, v in sorted(ceg_studies.items())
    ]
    gy_records: List[Tuple[str, str]] = []
    for e in graveyard.get("graveyard_entries", []):
        raw_gid = str(e.get("graveyard_id") or "")
        mg = re.match(r"GRAVEYARD_(\d+)", raw_gid)
        cid = f"GY-{int(mg.group(1)):03d}" if mg else raw_gid
        gy_records.append((cid, json.dumps(e, sort_keys=True, ensure_ascii=False).lower()))
    for g in graveyard.get("off_grid_molecular_dead_end_guardrails", {}).get("guardrails", []):
        cid = str(g.get("graveyard_card_id") or g.get("guardrail_id") or "")
        gy_records.append((cid, json.dumps(g, sort_keys=True, ensure_ascii=False).lower()))

    # Collect repo files once for deterministic single-pass scanning
    scan_files: List[Path] = []
    for root_md in ("README.md", "ISLET-1-BLUEPRINT.md", "CLAUDE.md"):
        p = repo / root_md
        if p.is_file():
            scan_files.append(p)
    for sub in ("data", "docs", "scripts", "tests"):
        d = repo / sub
        if d.is_dir():
            for f in sorted(d.rglob("*")):
                if f.is_file() and f.suffix in (".json", ".jsonl", ".md", ".py", ".txt", ".fasta"):
                    scan_files.append(f)

    structured_registry_paths = frozenset(
        {
            "data/extracted/context_evidence_graph_v1.json",
            "data/graveyard/idea_graveyard_v0.5.json",
        }
    )
    stage6_self_audit_excluded_paths = frozenset(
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
        for spec in candidate_specs
    }

    for f in scan_files:
        rel = str(f.relative_to(repo))
        if rel in stage6_self_audit_excluded_paths:
            continue
        txt_lower = f.read_text(encoding="utf-8", errors="replace").lower()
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
            elif rel.startswith("docs/") or rel in ("README.md", "ISLET-1-BLUEPRINT.md", "CLAUDE.md"):
                b["docs_hits"].append(rel)
            elif rel.startswith("scripts/"):
                b["scripts_hits"].append(rel)
            elif rel.startswith("tests/"):
                b["tests_hits"].append(rel)
            elif rel.startswith("data/"):
                b["other_data_hits"].append(rel)

    candidate_results: List[Dict[str, Any]] = []
    for spec in candidate_specs:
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
        ring1_files = sorted(b["ring1_extracted_files"])
        structured_reg_hits = sorted(b["structured_registry_file_hits"])
        docs_hits = sorted(b["docs_hits"])
        scripts_hits = sorted(b["scripts_hits"])
        tests_hits = sorted(b["tests_hits"])
        other_data_hits = sorted(b["other_data_hits"])
        total_hits = len(b["all_file_hits"])
        exposed = (total_hits > 0) or (len(ceg_hits) > 0) or (len(gy_hits) > 0)

        candidate_results.append(
            {
                "candidate_key": key,
                "display_label": spec["display_label"],
                "pmids": spec["pmids"],
                "search_terms": spec["search_terms"],
                "exposed_in_repo": exposed,
                "in_ring1_extracted_corpus": len(ring1_files) > 0,
                "ring1_extracted_files": ring1_files,
                "in_ceg": len(ceg_hits) > 0,
                "ceg_record_ids": ceg_hits,
                "in_graveyard": len(gy_hits) > 0,
                "graveyard_card_ids": gy_hits,
                "structured_registry_file_hit_count": len(structured_reg_hits),
                "structured_registry_file_hits": structured_reg_hits,
                "docs_hit_count": len(docs_hits),
                "docs_hits": docs_hits,
                "scripts_hit_count": len(scripts_hits),
                "scripts_hits": scripts_hits,
                "tests_hit_count": len(tests_hits),
                "tests_hits": tests_hits,
                "other_data_hit_count": len(other_data_hits),
                "other_data_hits": other_data_hits,
                "total_repo_file_hits": total_hits,
                "independent_out_of_sample_win_permitted": (not exposed),
                "retrospective_eligibility_status": (
                    "IN_SAMPLE_EXPOSED_NOT_INDEPENDENT_OUT_OF_SAMPLE"
                    if exposed
                    else "UNSEEN_CANDIDATE_CHECK_REQUIRED"
                ),
            }
        )

    exposed_count = sum(1 for c in candidate_results if c["exposed_in_repo"])
    total_scanned = len(candidate_results)
    honesty_policy = (
        f"All {total_scanned} Stage-6 candidates already appear in OpenIslet's live repository "
        "(CEG/Ring-1/Graveyard/docs/scripts) and MUST be adjudicated as in-sample regression "
        "or partial/overlapping records — NEVER awarded as independent out-of-sample wins."
        if exposed_count == total_scanned
        else (
            f"{exposed_count}/{total_scanned} Stage-6 candidates appear in OpenIslet's repository and MUST be "
            "adjudicated as in-sample regression or partial/overlapping records; any unexposed candidate still "
            "requires explicit pre-outcome / independent-OOS qualification before credit."
        )
    )

    return {
        "tracer_step_origin_pin": tracer_pin,
        "stage6_candidate_exposure_scan": {
            "scan_total_files_checked": len(scan_files),
            "candidates_scanned_count": total_scanned,
            "candidates_exposed_in_repo_count": exposed_count,
            "candidates_eligible_for_independent_oos_win_count": sum(
                1 for c in candidate_results if c["independent_out_of_sample_win_permitted"]
            ),
            "stage6_honesty_policy": honesty_policy,
            "candidates": candidate_results,
        },
    }


def compute_delta_since_baseline(
    repo: Path,
    baseline_ref: str,
    live_registry: Mapping[str, Any],
    live_topology_summary: Mapping[str, Any],
    live_graveyard_summary: Mapping[str, Any],
    live_export_audit: Mapping[str, Any],
    live_decision_log_latest: Optional[str] = None,
) -> Dict[str, Any]:
    def _git_json(rel: str) -> Optional[Any]:
        rc, out = _git_readonly(repo, ["show", f"{baseline_ref}:{rel}"])
        if rc != 0:
            return None
        return json.loads(out, object_pairs_hook=_strict_no_dup_pairs)

    base_reg = _git_json("data/protocols/blueprint_spec_registry.json")
    base_top = _git_json("data/protocols/stage0_master_gate_topology_v0.9.1.json")
    base_gy = _git_json("data/graveyard/idea_graveyard_v0.5.json")
    base_man = _git_json("manifest.json")

    rc_base_dl, base_dl_text = _git_readonly(repo, ["show", f"{baseline_ref}:docs/PROJECT-DECISIONS-LOG.md"])
    base_dl_nums = (
        sorted(set(int(m.group(1)) for m in re.finditer(r"(?m)^##+\s+DEC-(\d{3})\b", base_dl_text)))
        if rc_base_dl == 0
        else []
    )
    base_dl_latest = f"DEC-{base_dl_nums[-1]:03d}" if base_dl_nums else None

    if base_reg is None or base_top is None or base_gy is None:
        return {
            "baseline_ref": baseline_ref,
            "baseline_available": False,
            "deltas": [],
        }

    base_top_summary = classify_topology_matrix(base_top)
    base_gy_summary = reconcile_graveyard(base_gy)

    def _git_blob_sha(rel: str) -> Optional[str]:
        proc = subprocess.run(
            ["git", "-C", str(repo), "show", f"{baseline_ref}:{rel}"],
            capture_output=True,
            check=False,
        )
        return sha256_bytes(proc.stdout) if proc.returncode == 0 else None

    base_reg_sha = _git_blob_sha("data/protocols/blueprint_spec_registry.json")
    live_reg_sha = sha256_file(repo / "data/protocols/blueprint_spec_registry.json")
    base_gy_sha = _git_blob_sha("data/graveyard/idea_graveyard_v0.5.json")
    live_gy_sha = sha256_file(repo / "data/graveyard/idea_graveyard_v0.5.json")
    base_man_sha = _git_blob_sha("manifest.json")
    live_man_sha = sha256_file(repo / "manifest.json")

    deltas: List[Dict[str, Any]] = []

    def _cmp(field: str, before: Any, after: Any) -> None:
        if before != after:
            deltas.append({"field": field, "baseline_4bc7637": before, "live_post_audit": after})

    if base_dl_latest is not None and live_decision_log_latest is not None:
        _cmp("decision_log.latest_decision", base_dl_latest, live_decision_log_latest)
    _cmp("registry.versioning.latest_decision", base_reg["versioning"]["latest_decision"], live_registry["versioning"]["latest_decision"])
    _cmp("registry.versioning.last_updated", base_reg["versioning"]["last_updated"], live_registry["versioning"]["last_updated"])
    _cmp("registry.file_sha256", base_reg_sha, live_reg_sha)
    _cmp("graveyard.file_sha256", base_gy_sha, live_gy_sha)
    _cmp("manifest.file_sha256", base_man_sha, live_man_sha)
    if isinstance(base_man, Mapping):
        _cmp(
            "manifest.total_artifacts",
            len(base_man.get("artifacts", {})),
            live_export_audit.get("manifest_total_artifacts"),
        )
    _cmp(
        "topology.latest_amendment_decision_id",
        base_top_summary["latest_amendment_decision_id"],
        live_topology_summary["latest_amendment_decision_id"],
    )
    _cmp(
        "topology.gate_inventory.legacy_only_gates",
        base_top_summary["gate_inventory"]["legacy_only_gates"],
        live_topology_summary["gate_inventory"]["legacy_only_gates"],
    )
    _cmp(
        "topology.gate_inventory.forbidden_on_wave6_plus_gates",
        base_top_summary["gate_inventory"]["forbidden_on_wave6_plus_gates"],
        live_topology_summary["gate_inventory"]["forbidden_on_wave6_plus_gates"],
    )
    _cmp(
        "topology.arm_gate_exclusive_counts",
        base_top_summary["arm_gate_exclusive_counts"],
        live_topology_summary["arm_gate_exclusive_counts"],
    )
    _cmp(
        "topology.forbidden_share_pct",
        base_top_summary["forbidden_share_pct"],
        live_topology_summary["forbidden_share_pct"],
    )
    _cmp(
        "topology.historical_replay_overlay_present",
        base_top_summary["historical_replay_overlay"] is not None,
        live_topology_summary["historical_replay_overlay"] is not None,
    )
    _cmp(
        "topology.governance_mode.layer1_2160_stack_canonical_digest_pin",
        base_top_summary["governance_mode"].get("layer1_2160_stack_canonical_digest_pin"),
        live_topology_summary["governance_mode"].get("layer1_2160_stack_canonical_digest_pin"),
    )
    _cmp(
        "topology.governance_mode.pareto_json_sha256_pin",
        base_top_summary["governance_mode"].get("pareto_json_sha256_pin"),
        live_topology_summary["governance_mode"].get("pareto_json_sha256_pin"),
    )
    _cmp(
        "graveyard.total_severity_counts",
        base_gy_summary["total_severity_counts"],
        live_graveyard_summary["total_severity_counts"],
    )

    # Registry graveyard_catalog decision_id backfill count
    base_gy_dec_filled = sum(
        1 for g in base_reg.get("graveyard_catalog", []) if isinstance(g, Mapping) and str(g.get("decision_id") or "").strip()
    )
    live_gy_dec_filled = sum(
        1 for g in live_registry.get("graveyard_catalog", []) if isinstance(g, Mapping) and str(g.get("decision_id") or "").strip()
    )
    _cmp("registry.graveyard_catalog.nonempty_decision_id_count", base_gy_dec_filled, live_gy_dec_filled)

    # Layer-1 core_3 score deltas (composite, child, adult)
    base_core3 = {e["canonical_id"]: e for e in base_reg["design_catalog"]["reference_track"]["core_3"]}
    live_core3 = {e["canonical_id"]: e for e in live_registry["design_catalog"]["reference_track"]["core_3"]}
    for cid in ("A", "B", "X"):
        # Pre-migration snapshots kept historical scores on the parent row.
        base_scores = base_core3[cid].get("historical_layer1_comparator", base_core3[cid])
        live_scores = live_core3[cid] if cid == "A" else live_core3[cid]["historical_layer1_comparator"]
        for score_field in ("layer1_composite_score", "layer1_child_score", "layer1_adult_score"):
            _cmp(
                f"registry.reference_track.core_3.{cid}.{score_field}",
                base_scores.get(score_field),
                live_scores.get(score_field),
            )

    # Keep website observation separated honestly from git-tracked OpenIslet baseline diff
    smoke_fixed = (
        live_export_audit.get("website_cross_surface_audit", {}).get(
            "smoke_http_checks_studies_642_and_ceg_1289"
        )
    )
    website_note = (
        "Local OpenIslet-Website (not a git repo) connector/scripts/smoke-http.mjs now checks "
        "counts?.studies === 642 && counts?.ceg_studies === 1289."
        if smoke_fixed is True
        else "Local OpenIslet-Website smoke-http.mjs check did not confirm 642/1289 split."
    )

    return {
        "baseline_ref": baseline_ref,
        "baseline_available": True,
        "delta_count": len(deltas),
        "deltas": deltas,
        "website_local_post_review_note": website_note,
        "baseline_arm_gate_exclusive_counts": base_top_summary["arm_gate_exclusive_counts"],
        "live_arm_gate_exclusive_counts": live_topology_summary["arm_gate_exclusive_counts"],
    }


def build_stage1_reconciliation_snapshot(
    openislet_root: Path = DEFAULT_OPENISLET_ROOT,
    website_root: Path = DEFAULT_WEBSITE_ROOT,
    baseline_ref: str = DEFAULT_BASELINE_REF,
) -> Dict[str, Any]:
    if not openislet_root.is_dir():
        raise FileNotFoundError(f"OpenIslet repository not found: {openislet_root}")

    registry = read_json_strict(openislet_root / "data/protocols/blueprint_spec_registry.json")
    topology = read_json_strict(openislet_root / "data/protocols/stage0_master_gate_topology_v0.9.1.json")
    topo_ver = read_json_strict(
        openislet_root / "data/extracted/stage0_master_gate_topology_verification_v0.9.1.json"
    )
    doc_facts = read_json_strict(openislet_root / "data/extracted/documentation_facts_v0.8.0.json")
    rankings = read_json_strict(openislet_root / "data/extracted/islet1_candidate_stack_rankings.json")
    ceg = read_json_strict(openislet_root / "data/extracted/context_evidence_graph_v1.json")
    graveyard = read_json_strict(openislet_root / "data/graveyard/idea_graveyard_v0.5.json")
    manifest = read_json_strict(openislet_root / "manifest.json")
    product_defs = read_json_strict(openislet_root / "data/protocols/islet1_product_definitions_v0.8.0.json")
    ws3_public = read_json_strict(openislet_root / "data/extracted/ws3_public_section9p1_metadata.json")
    cellgemma_receipt = read_json_strict(
        openislet_root / "data/extracted/cellgemma_islet_v0_1_receipt.json"
    )
    readme_text = (openislet_root / "README.md").read_text(encoding="utf-8")
    blueprint_text = (openislet_root / "ISLET-1-BLUEPRINT.md").read_text(encoding="utf-8")
    claude_text = (openislet_root / "CLAUDE.md").read_text(encoding="utf-8")
    decision_log_text = (openislet_root / "docs/PROJECT-DECISIONS-LOG.md").read_text(encoding="utf-8")
    iip0073_text = (
        openislet_root / "docs/IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md"
    ).read_text(encoding="utf-8")
    iip0074_text = (
        openislet_root / "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md"
    ).read_text(encoding="utf-8")
    iip0075_text = (
        openislet_root / "docs/IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md"
    ).read_text(encoding="utf-8")
    iip0076_text = (
        openislet_root / "docs/IIP_0076_TRACK2_V2_EARNED_PORTFOLIO_SIDE_BY_SIDE_AND_GY041.md"
    ).read_text(encoding="utf-8")
    gate43_text = (
        openislet_root / "docs/GATE-43-CELLGEMMA-WARN-GUARDRAILS-AND-PILOTS-PROTOCOL.md"
    ).read_text(encoding="utf-8")
    gate46_text = (
        openislet_root / "docs/GATE-46-FTO-OPEN-TRACK-CLEARANCE-PROTOCOL.md"
    ).read_text(encoding="utf-8")
    gate51_text = (
        openislet_root / "docs/GATE-51-CD47-PHAGOCYTOSIS-WAIVER-GOVERNANCE-AND-NONWAIVABLE-PHAGOCYTOSIS-PROTOCOL.md"
    ).read_text(encoding="utf-8")
    gate52_text = (
        openislet_root / "docs/GATE-52-ONULL-INNATE-NK-MACROPHAGE-PROTOCOL.md"
    ).read_text(encoding="utf-8")
    harvest_script_text = (
        openislet_root / "scripts/verify_iip0070_stage0_harvest.py"
    ).read_text(encoding="utf-8")
    wave_verifier_text = (
        openislet_root / "scripts/verify_iip0073_0076_wave.py"
    ).read_text(encoding="utf-8")
    gate51_script_text = (
        openislet_root / "scripts/verify_iip0077_cd47_phagocytosis_waiver_governance.py"
    ).read_text(encoding="utf-8")
    open80_script_text = (
        openislet_root / "scripts/verify_track2_v2_open80.py"
    ).read_text(encoding="utf-8")
    gen_manifest_text = (
        openislet_root / "scripts/generate_release_manifest.py"
    ).read_text(encoding="utf-8")
    supporting_boundaries_test_text = (
        openislet_root / "tests/test_round3_supporting_boundaries.py"
    ).read_text(encoding="utf-8")
    kinome_license_text = (
        openislet_root / ".licenses/alphafold_kinome_LICENSE.txt"
    ).read_text(encoding="utf-8")

    inspected_file_digests = {
        rel: sha256_file(openislet_root / rel) for rel in KEY_INSPECTED_SCIENCE_FILES
    }

    dec_headings = sorted(
        {int(m.group(1)) for m in re.finditer(r"(?m)^##+\s+DEC-(\d{3})\b", decision_log_text)}
    )
    decision_log_latest = f"DEC-{dec_headings[-1]:03d}" if dec_headings else None

    git_pin = inspect_git_state(
        openislet_root,
        baseline_ref,
        latest_decision=str(registry.get("versioning", {}).get("latest_decision") or ""),
        decision_log_latest_decision=decision_log_latest,
    )
    prereq_ledger = inspect_prerequisite_id_ledger_and_manifest_integrity(
        openislet_root,
        registry,
        topology,
        graveyard,
        manifest,
        decision_log_text,
        git_pin["working_tree_untracked_files"],
    )
    ring1_denominators = extract_ring1_multitier_denominators(doc_facts, ceg, openislet_root=openislet_root)
    registry_audit = audit_registry_keys_and_source_pins(openislet_root, registry, manifest)
    design_tiers = reconcile_design_tiers(registry, topology)
    topology_summary = classify_topology_matrix(topology)
    graveyard_summary = reconcile_graveyard(graveyard)
    product_fasta_map = build_product_to_fasta_map(
        openislet_root, registry, topology, manifest, product_defs, ws3_public
    )
    open_holds = extract_open_holds(
        registry,
        iip0073_text,
        iip0074_text,
        iip0075_text,
        iip0076_text,
        gate46_text,
        gate51_text,
        gate51_script_text,
        open80_script_text,
        product_defs,
        gate52_text=gate52_text,
        topology=topology,
    )
    prior_sims_c3 = inspect_prior_simulations_and_c3(
        ws3_public, iip0074_text, wave_verifier_text, kinome_license_text
    )
    failed_benchmarks = inspect_failed_benchmark_history(cellgemma_receipt, gate43_text)
    export_audit = inspect_export_and_website_contract(openislet_root, website_root, manifest)
    contradictions_audit = detect_post_audit_contradictions_and_allowlist_audit(
        website_root,
        registry,
        topology,
        topo_ver,
        doc_facts,
        rankings,
        product_defs,
        manifest,
        readme_text,
        claude_text,
        gen_manifest_text,
        supporting_boundaries_test_text,
        prereq_ledger,
        blueprint_text=blueprint_text,
    )
    stage6_and_tracer = inspect_stage6_exposure_and_tracer_pins(
        openislet_root, harvest_script_text, ceg, graveyard
    )
    delta_since_baseline = compute_delta_since_baseline(
        openislet_root,
        baseline_ref,
        registry,
        topology_summary,
        graveyard_summary,
        export_audit,
        live_decision_log_latest=decision_log_latest,
    )

    public_allowlist = cs.compute_public_bundle_allowlist(manifest)
    public_bundle_latest_decision = compute_public_bundle_latest_decision(openislet_root, public_allowlist)
    snapshot: Dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "authority_scope": "READ_ONLY_STAGE1_RECONCILIATION_SNAPSHOT",
        "release_authorizing": False,
        "live_odds_delta_pp": 0.0,
        "gpu_spend_usd": 0.0,
        "public_bundle_allowlist_count": len(public_allowlist),
        "public_bundle_latest_decision": public_bundle_latest_decision,
        "public_inspected_file_count": sum(1 for k in inspected_file_digests if k in public_allowlist),
        "git_revision_pin": git_pin,
        "prerequisite_id_ledger": prereq_ledger,
        "ring1_multitier_denominators": ring1_denominators,
        "inspected_file_sha256": inspected_file_digests,
        "registry_and_source_pins": registry_audit,
        "design_tiers": design_tiers,
        "stage0_gate_topology": topology_summary,
        "stage0_topology_verifier_receipt_pin": {
            "path": "data/extracted/stage0_master_gate_topology_verification_v0.9.1.json",
            "latest_amendment_decision_id": topo_ver.get("latest_amendment_decision_id"),
            "all_checks_passed": topo_ver.get("all_checks_passed"),
            "self_tests_passed": topo_ver.get("self_tests_passed"),
            "self_tests_total": topo_ver.get("self_tests_total"),
            "topology_sha256_in_receipt": topo_ver.get("topology_sha256"),
            "topology_sha256_matches_disk": (
                topo_ver.get("topology_sha256")
                == inspected_file_digests["data/protocols/stage0_master_gate_topology_v0.9.1.json"]
            ),
        },
        "graveyard_rules": graveyard_summary,
        "product_to_fasta_and_sequence_map": product_fasta_map,
        "open_holds": open_holds,
        "post_audit_contradictions_detected": contradictions_audit,
        "stage6_exposure_and_tracer_pins": stage6_and_tracer,
        "prior_simulations_and_rule_c3": prior_sims_c3,
        "failed_benchmark_history": failed_benchmarks,
        "export_and_cross_surface_contract": export_audit,
        "post_audit_delta_since_4bc7637": delta_since_baseline,
    }
    snapshot["public_reproducible_stage1_payload_sha256"] = compute_public_reproducible_stage1_payload_sha256(
        snapshot, public_allowlist
    )
    snapshot["portable_payload_sha256"] = canonical_payload_sha256(snapshot)
    return snapshot


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Stage 1 read-only post-audit reconciler for OpenIslet /checks v1."
    )
    parser.add_argument(
        "--openislet-root",
        type=Path,
        default=DEFAULT_OPENISLET_ROOT,
        help="Path to local OpenIslet science repo (read-only).",
    )
    parser.add_argument(
        "--website-root",
        type=Path,
        default=DEFAULT_WEBSITE_ROOT,
        help="Path to local OpenIslet-Website repo (read-only).",
    )
    parser.add_argument(
        "--baseline-ref",
        default=DEFAULT_BASELINE_REF,
        help="Git baseline commit ref for post-audit delta comparison.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT_PATH,
        help="Output JSON snapshot path (must be inside staging, never inside OpenIslet repos).",
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify existing output snapshot matches freshly recomputed deterministic output byte-for-byte.",
    )
    return parser.parse_args(argv)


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


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    _refuse_repo_write(args.output, args.openislet_root, args.website_root)

    snapshot = build_stage1_reconciliation_snapshot(
        openislet_root=args.openislet_root,
        website_root=args.website_root,
        baseline_ref=args.baseline_ref,
    )
    rendered = canonical_json_bytes(snapshot)

    if args.check:
        if not args.output.is_file():
            sys.stderr.write(f"FAIL: snapshot does not exist at {args.output}\n")
            return 1
        existing = args.output.read_bytes()
        if existing != rendered:
            sys.stderr.write(
                f"FAIL: on-disk snapshot {args.output} differs from freshly recomputed deterministic output\n"
            )
            return 1
        print(
            f"OK (--check): {args.output} matches deterministic recomputation "
            f"(portable_payload_sha256={snapshot['portable_payload_sha256']})"
        )
        return 0

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_bytes(rendered)
    print(
        f"WROTE {args.output} ({len(rendered)} bytes, "
        f"portable_payload_sha256={snapshot['portable_payload_sha256']})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
