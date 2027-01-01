#!/usr/bin/env python3
"""OpenIslet /checks v1 — Stage 4 Live Evidence Ledger & Public Projection Builder.

Pure Python standard library, strictly READ-ONLY against the OpenIslet science repository,
OpenIslet-Website repository, and `user-home .openislet`. Never modifies any file in
either repository, never touches `user-home .openislet/land.lock`, has ZERO AST `assert` statements and
ZERO bare `except:` blocks, spends `$0.00` GPU, and maintains strict `+0.00 pp` live odds isolation.

Implements Astra 6.3's Stage 4 deliverable:
  1. Valid exact specification assertions (`exact_assertion` -> `matches_spec`):
       - Revision-specific `blueprint_spec_registry.json` `source_sha256` pins verified live against
         on-disk files and `manifest.json`.
       - 324-pair (`12 arms x 27 gates`) `stage0_master_gate_topology_v0.9.1.json` zero
         required/forbidden overlap and exact 7-bucket exclusive partition verified live.
  2. All 5 live post-audit specification contradictions (`exact_assertion` -> `contradicts_spec`):
       - CONTRADICTION-01 (DEC-166 vs DEC-167 version tag lag)
       - CONTRADICTION-02 (`README.md` X #2 = 0.1052 vs 0.1053 + `ISLET-1-BLUEPRINT.md:37` note)
       - CONTRADICTION-03 (`CLAUDE.md` 261 vs 244 edit count & stale 0.1093/0.0673/0.1055 scores)
       - CONTRADICTION-04 (`ISLET1_DESIGN_A_V080_REF` Gate 34 applicability mismatch)
       - CONTRADICTION-05 (`PUBLIC_PACKAGE_INCLUDED_PATHS` omits `.github/workflows/ci.yml`)
  3. Governed precautionary warnings (`governance_rule` -> `warning`):
       - `GY-037` (DEC-146 / GATE-43), `GY-042` (DEC-162 / GATE-48),
         `GY-043` (DEC-163 / GATE-52), `GY-044` (DEC-164 / GATE-48)
  4. Failed benchmark history (`empirical_observation` -> `contradicts_spec`, column withheld):
       - CellGemma Step-0 benchmark (`cellgemma_islet_v0_1_receipt.json`, Track 1 & Track 2 below
         preregistered thresholds, 3x1 vs 5x3 protocol deviation, 142/147 generation cap hits).
  5. Archived prior private simulation status (`exploratory_prediction` -> `unassessable`):
       - `IIP-0074` Boltz-2 / OF3 / Protenix-v1 & apo-C monomer OpenMM MD explicitly marked
         `reported, raw private run unverified here` (`ws5a_results=None` in public verifier).
  6. Unresolved holds (`governance_rule` -> `hold`):
       - `GATE-46` (`Open-C` Kyoto/CiRA licence), `GATE-49` (`OpenFokI-Het-v2` `US_HELD`),
         `GATE-47` (`4A-OpenV3` `G47-02`/`G47-05`), `GATE-48` (`OpenSwitch-2` `G48-01..09`),
         `GATE-52` (`Open-N` / `Arm-Z-Open-EP` mandatory NK/macrophage gate).
  7. Live `$0`-GPU runs of all 4 Astra Section 3 P0 consistency checks (`P0-1`, `P0-2`, `P0-3`,
     `P0-4`) stored as validated typed claim records.
  8. Generates `stage4_public_projection.json` via `checks_schema_v1.build_public_projection`
     with strict typed payload validation, Rule C3 provenance gate, zero host user paths,
     `live_odds_delta_pp == 0.0`, and adverse-first ordering.

Run cleanly without bytecode artifacts:
    PYTHONDONTWRITEBYTECODE=1 python3 -B build_stage4_evidence_ledger.py
    PYTHONDONTWRITEBYTECODE=1 python3 -O -B build_stage4_evidence_ledger.py --check
"""

from __future__ import annotations

import argparse
import ast
import hashlib
import json
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Set

STAGING_DIR = Path(__file__).resolve().parent
if str(STAGING_DIR) not in sys.path:
    sys.path.insert(0, str(STAGING_DIR))

import checks_schema_v1 as cs  # noqa: E402
import reconcile_stage1_post_audit as r1  # noqa: E402

STAGE4_LEDGER_SCHEMA_VERSION = "openislet_checks_stage4_evidence_ledger_v1.0.0"
DEFAULT_OPENISLET_ROOT = r1.DEFAULT_OPENISLET_ROOT
DEFAULT_WEBSITE_ROOT = r1.DEFAULT_WEBSITE_ROOT
DEFAULT_STAGE1_SNAPSHOT = STAGING_DIR / "stage1_reconciliation_snapshot.json"
DEFAULT_LEDGER_OUTPUT = STAGING_DIR / "stage4_evidence_ledger.json"
DEFAULT_PROJECTION_OUTPUT = STAGING_DIR / "stage4_public_projection.json"


# Independent of the registry being checked. These are the exact public source
# lists of the two registry compiler revisions. No Stage 1/5/7 pins are migrated.
_IIP0083_PIN_KEYS = frozenset({
    "data/extracted/context_evidence_graph_v1.json",
    "data/extracted/iip0058_armz_ensc_isletsort_v2_and_2p24_portfolio_v0.9.0.json",
    "data/extracted/islet1_combinatorial_pareto_and_ladder_v0.8.0.json",
    "data/extracted/layer3_structural_verification_atlas.json",
    "data/extracted/phase1_megawave_receipt.json",
    "data/extracted/receipt_iip0069.json",
    "data/extracted/receipt_iip0072.json",
    "data/extracted/ws3_public_section9p1_metadata.json",
    "data/extracted/ws6_4a_openv3_results.json",
    "data/extracted/ws7_open80_receipt.json",
    "data/graveyard/idea_graveyard_v0.5.json",
    "data/protocols/stage0_master_gate_topology_v0.9.1.json",
    "data/protocols/wave6_canonical_arm_manifest.json",
})
_IIP0085_PIN_KEYS = _IIP0083_PIN_KEYS.union({
    "data/extracted/iip0081_onull_innate_gate_and_h2_sensitivity_v0.9.1.json",
    "data/extracted/iip0085_open80_class0_six_arm_research_frontier_v0.9.1.json",
})
_IIP0087_PIN_KEYS = _IIP0085_PIN_KEYS | frozenset({
    "data/extracted/iip0086_0087_open_track_two_pathway_frontier_v0.9.1.json",
})


def _expected_registry_pin_keys(registry: Mapping[str, Any]) -> List[str]:
    """Refuse unknown or substituted source lists before opening any pinned file."""
    version = registry.get("versioning")
    if registry.get("schema_version") != "blueprint_spec_registry_v1.0.0" or not isinstance(version, Mapping):
        raise ValueError("Unsupported Stage 4 registry schema or missing versioning")
    identity = (version.get("draft_revision"), version.get("latest_iip"), version.get("latest_decision"))
    if identity == ("v0.8.0-iip0083", "IIP-0083", "DEC-166"):
        expected = _IIP0083_PIN_KEYS
    elif identity == ("v0.8.0-iip0085", "IIP-0085", "DEC-169"):
        expected = _IIP0085_PIN_KEYS
    elif identity == ("v0.8.0-iip0087", "IIP-0087", "DEC-171"):
        expected = _IIP0087_PIN_KEYS
    elif identity == ("v0.8.0-iip0089", "IIP-0089", "DEC-173"):
        expected = _IIP0087_PIN_KEYS
    elif identity == ("v0.8.0-iip0091", "IIP-0091", "DEC-174"):
        expected = _IIP0087_PIN_KEYS
    elif identity == ("v0.8.0-iip0092", "IIP-0092", "DEC-175"):
        expected = _IIP0087_PIN_KEYS
    elif identity == ("v0.8.0-iip0093", "IIP-0093", "DEC-176"):
        expected = _IIP0087_PIN_KEYS
    elif identity == ("v0.8.0-iip0094", "IIP-0094", "DEC-177"):
        expected = _IIP0087_PIN_KEYS
    elif identity == ("v0.8.0-iip0095", "IIP-0095", "DEC-178"):
        expected = _IIP0087_PIN_KEYS
    else:
        raise ValueError("Unsupported Stage 4 registry revision")
    pins = registry.get("source_sha256")
    if not isinstance(pins, Mapping) or set(pins) != expected:
        raise ValueError(f"Stage 4 registry source_sha256 key set mismatch for {identity[0]} (expected {len(expected)} pins)")
    return sorted(expected)


def canonical_json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, sort_keys=True, ensure_ascii=False, indent=2) + "\n").encode("utf-8")


def _refuse_repo_write(target: Path, openislet_root: Path, website_root: Path) -> None:
    resolved = target.resolve()
    forbidden_roots = (
        DEFAULT_OPENISLET_ROOT.resolve(),
        DEFAULT_WEBSITE_ROOT.resolve(),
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


def _ast_verify_ws5a_none_call(wave_ver_text: str) -> Dict[str, Any]:
    """Parse scripts/verify_iip0073_0076_wave.py via AST to confirm execute_installed_public_verification
    passes ws5a_results=None & ws5a_manifest=None into run_gate_w6."""
    tree = ast.parse(wave_ver_text)
    public_calls: List[Dict[str, Any]] = []
    staged_calls: List[int] = []
    for node in tree.body:
        if not isinstance(node, ast.FunctionDef):
            continue
        for sub in ast.walk(node):
            if not isinstance(sub, ast.Call):
                continue
            func_name = None
            if isinstance(sub.func, ast.Name):
                func_name = sub.func.id
            elif isinstance(sub.func, ast.Attribute):
                func_name = sub.func.attr
            if func_name != "run_gate_w6":
                continue
            lineno = int(getattr(sub, "lineno", 0))
            if node.name == "execute_installed_public_verification":
                kw_map = {kw.arg: kw.value for kw in sub.keywords if kw.arg is not None}
                res_is_none = (
                    isinstance(kw_map.get("ws5a_results"), ast.Constant)
                    and kw_map["ws5a_results"].value is None
                )
                man_is_none = (
                    isinstance(kw_map.get("ws5a_manifest"), ast.Constant)
                    and kw_map["ws5a_manifest"].value is None
                )
                public_calls.append(
                    {
                        "function": node.name,
                        "line": lineno,
                        "ws5a_results_is_none_literal": res_is_none,
                        "ws5a_manifest_is_none_literal": man_is_none,
                    }
                )
            else:
                staged_calls.append(lineno)
    all_public_none = bool(public_calls) and all(
        c["ws5a_results_is_none_literal"] and c["ws5a_manifest_is_none_literal"] for c in public_calls
    )
    return {
        "public_verifier_function": "execute_installed_public_verification",
        "public_run_gate_w6_calls": public_calls,
        "other_function_run_gate_w6_lines": staged_calls,
        "all_calls_pass_none_literals": all_public_none,
    }


def _extract_iip74_openmm_md_scope(iip74_text: str) -> str:
    """Dynamically extract the OpenMM MD scope line from live IIP-0074 markdown."""
    m = re.search(r"5\.0\s*ns[^\n]*OpenMM[^\n]*MD[^\n]*", iip74_text)
    if m:
        has_apo_only = ("apo" in m.group(0).lower()) and ("monomer" in m.group(0).lower())
        if has_apo_only:
            return "5.0 ns explicit-solvent OpenMM MD on apo Switch2_C_Cterm monomer ONLY (no 4-OHT-bound homodimer MD)."
    return "OpenMM MD scope unconfirmed in live IIP-0074 markdown."


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _make_public_provenance(sources: Sequence[tuple[str, str]]) -> Dict[str, Any]:
    """Build Rule-C3-compliant public provenance from permitted OpenIslet sources."""
    nodes: List[Dict[str, Any]] = []
    for node_id, license_class in sources:
        nodes.append(
            {
                "node_id": node_id,
                "license_class": license_class,
                "rule_c3_quarantined": False,
                "selection_relied_on_restricted_model": False,
                "public_redistribution_permitted": True,
                "rights_withdrawn": False,
                "private_fingerprint_present": False,
            }
        )
    return {
        "rights_status": "permitted_public",
        "independent_public_reproducibility_verified": True,
        "nodes": nodes,
    }


def _make_private_local_provenance(
    private_sources: Sequence[tuple[str, str]],
    public_sources: Sequence[tuple[str, str]],
) -> Dict[str, Any]:
    """Build private_local_only provenance so a claim stays strictly in the private ledger
    and is cleanly excluded from all public projections and snapshots (ASTRA-R01-01)."""
    nodes: List[Dict[str, Any]] = []
    for node_id, license_class in private_sources:
        nodes.append(
            {
                "node_id": node_id,
                "license_class": license_class,
                "rule_c3_quarantined": False,
                "selection_relied_on_restricted_model": False,
                "public_redistribution_permitted": False,
                "rights_withdrawn": False,
                "private_fingerprint_present": False,
            }
        )
    for node_id, license_class in public_sources:
        nodes.append(
            {
                "node_id": node_id,
                "license_class": license_class,
                "rule_c3_quarantined": False,
                "selection_relied_on_restricted_model": False,
                "public_redistribution_permitted": True,
                "rights_withdrawn": False,
                "private_fingerprint_present": False,
            }
        )
    return {
        "rights_status": "private_local_only",
        "public_redistribution_permitted": False,
        "independent_public_reproducibility_verified": False,
        "nodes": nodes,
    }


def _build_validated_claim(
    *,
    claim_id: str,
    claim_statement: str,
    display_prose: str,
    evidence_type: str,
    subject: Dict[str, Any],
    context: Dict[str, Any],
    endpoint: Dict[str, Any],
    ownership: Dict[str, Any],
    inputs: Dict[str, Any],
    assessment_spec: Dict[str, Any],
    state: Dict[str, Any],
    provenance: Dict[str, Any],
    evidence_payload: Dict[str, Any],
    claimed_inference_tags: Optional[List[str]] = None,
    public_allowlist: Optional[Set[str]] = None,
    allow_private_ledger_only: bool = False,
) -> Dict[str, Any]:
    """Construct and fail-closed validate a Stage 4 typed claim record."""
    run_key = cs.compute_run_key(subject, inputs)
    assessment_key = cs.compute_assessment_key(run_key, claim_id, assessment_spec)
    bound_evidence_payload = dict(evidence_payload)
    bound_evidence_payload["assessed_run_key"] = run_key

    open_adverse: List[Dict[str, Any]] = []
    finding = state["finding"]
    if finding in cs.ADVERSE_OR_OPEN_FINDINGS:
        open_adverse.append(
            {
                "finding_id": f"{claim_id}:{assessment_key[:12]}",
                "finding": finding,
                "origin_run_key": run_key,
                "origin_assessment_key": assessment_key,
                "status": "OPEN",
                "display_note": display_prose,
            }
        )

    draft: Dict[str, Any] = {
        "schema_version": cs.SCHEMA_VERSION,
        "claim_id": claim_id,
        "claim_statement": claim_statement,
        "display_prose": display_prose,
        "evidence_type": evidence_type,
        "claimed_inference_tags": list(claimed_inference_tags or []),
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
        "publication_permission": {"permitted": False, "status": "PENDING", "reasons": []},
        "open_adverse_findings": open_adverse,
        "linked_dispositions": [],
        "live_odds_delta_pp": 0.0,
        "odds_mutation_permitted": False,
        "evidence_payload": bound_evidence_payload,
    }
    draft["publication_permission"] = cs.evaluate_publication_permission(
        provenance,
        public_text_fields=cs._extract_public_text_fields(draft),
        raw_source_digests=inputs.get("raw_source_digests"),
        public_allowlist=public_allowlist,
        claim_record=draft,
    )

    val = cs.validate_claim_record(
        draft,
        require_evidence_payload=True,
        public_allowlist=public_allowlist,
    )
    if not val["valid"]:
        raise RuntimeError(
            f"Stage 4 claim record {claim_id!r} failed strict validation: {val['errors']}"
        )
    if allow_private_ledger_only:
        if draft["publication_permission"]["permitted"]:
            raise RuntimeError(
                f"Stage 4 private-only claim {claim_id!r} unexpectedly passed public publication gate!"
            )
    else:
        if not draft["publication_permission"]["permitted"]:
            raise RuntimeError(
                f"Stage 4 public claim record {claim_id!r} failed Rule C3 / public-allowlist publication gate: "
                f"{draft['publication_permission']}"
            )
    return draft


def _find_offgrid_guardrail(graveyard: Mapping[str, Any], gy_card_id: str) -> Dict[str, Any]:
    guardrails = graveyard.get("off_grid_molecular_dead_end_guardrails", {}).get("guardrails", [])
    for entry in guardrails:
        if entry.get("graveyard_card_id") == gy_card_id:
            return dict(entry)
    raise ValueError(f"Off-grid guardrail {gy_card_id!r} not found in idea_graveyard_v0.5.json")


def _find_grid_graveyard_entry(graveyard: Mapping[str, Any], gy_prefix: str) -> Dict[str, Any]:
    for entry in graveyard.get("graveyard_entries", []):
        gid = str(entry.get("graveyard_id", ""))
        if gid.startswith(gy_prefix):
            return dict(entry)
    raise ValueError(f"Grid graveyard entry starting with {gy_prefix!r} not found in idea_graveyard_v0.5.json")


def _inspect_blueprint_line37_scores(blueprint_text: str) -> Dict[str, Any]:
    lines = blueprint_text.splitlines()
    line37 = lines[36] if len(lines) >= 37 else ""
    m_a = re.search(r"`([0-9]+\.[0-9]+)`\s+for Blueprint A", line37)
    m_x = re.search(r"`([0-9]+\.[0-9]+)`\s+for Challenger X", line37)
    m_b = re.search(r"`([0-9]+\.[0-9]+)`\s+for Blueprint B", line37)
    parsed = {
        "A": float(m_a.group(1)) if m_a else None,
        "X": float(m_x.group(1)) if m_x else None,
        "B": float(m_b.group(1)) if m_b else None,
    }
    return {
        "line_number": 37,
        "scores_found_on_line_37": all(v is not None for v in parsed.values()),
        "historical_line37_composite_scores": parsed,
    }


def inspect_blueprint_current_composite_scores(blueprint_text: str) -> Dict[str, Any]:
    """Locate the unique current overall 50:50 composite A/X/B score block semantically.

    Ignores line numbers, age-specific pediatric/adult subgroup clauses, and historical
    comparison tables. Fails visibly with ValueError if the overall composite block is
    missing, incomplete, duplicated, or ambiguous.
    """
    pattern = re.compile(
        r"overall\s+50:50\s+composite\s+score\b[^;]{0,220}?"
        r"`([0-9]+\.[0-9]+)`\s+for Blueprint A[^;]{0,60}?"
        r"`([0-9]+\.[0-9]+)`\s+for Challenger X[^;]{0,60}?"
        r"`([0-9]+\.[0-9]+)`\s+for Blueprint B",
        re.IGNORECASE,
    )
    matches: List[Dict[str, Any]] = []
    for line_idx, line in enumerate(blueprint_text.splitlines(), start=1):
        for m in pattern.finditer(line):
            matches.append(
                {
                    "line_number": line_idx,
                    "scores": {
                        "A": float(m.group(1)),
                        "X": float(m.group(2)),
                        "B": float(m.group(3)),
                    },
                }
            )
    if len(matches) == 0:
        raise ValueError(
            "Missing current overall 50:50 composite A/X/B score block in ISLET-1-BLUEPRINT.md"
        )
    if len(matches) > 1:
        raise ValueError(
            f"Ambiguous duplicate overall 50:50 composite A/X/B score blocks in ISLET-1-BLUEPRINT.md "
            f"(lines {[m['line_number'] for m in matches]})"
        )
    found = matches[0]
    return {
        "line_number": found["line_number"],
        "overall_composite_scores": found["scores"],
        "unique_match": True,
    }


def _extract_gate_map(topology: Mapping[str, Any]) -> Dict[str, Dict[str, Any]]:
    gates_raw = topology.get("gates", [])
    if isinstance(gates_raw, list):
        return {str(g["gate_id"]): dict(g) for g in gates_raw if isinstance(g, Mapping) and "gate_id" in g}
    if isinstance(gates_raw, Mapping):
        return {str(k): dict(v) for k, v in gates_raw.items() if isinstance(v, Mapping)}
    raise ValueError("Malformed topology.gates structure")


def _verify_stage1_snapshot(stage1_path: Path) -> Dict[str, Any]:
    if not stage1_path.is_file():
        raise FileNotFoundError(f"Stage 1 reconciliation snapshot not found: {stage1_path}")
    snap = r1.read_json_strict(stage1_path)
    recorded_sha = snap.get("portable_payload_sha256")
    recomputed_sha = r1.canonical_payload_sha256(snap)
    if recorded_sha != recomputed_sha:
        raise ValueError(
            f"Stage 1 snapshot integrity mismatch: recorded={recorded_sha} != recomputed={recomputed_sha}"
        )
    return snap


def build_stage4_artifacts(
    *,
    openislet_root: Path = DEFAULT_OPENISLET_ROOT,
    website_root: Path = DEFAULT_WEBSITE_ROOT,
    stage1_snapshot_path: Optional[Path] = DEFAULT_STAGE1_SNAPSHOT,
) -> tuple[Dict[str, Any], Dict[str, Any]]:
    """Build Stage 4 append-only evidence ledger and immutable public projection dynamically.

    Supports BOTH full-repository execution (25 ledger claims: 24 public + 1 private CLAUDE.md)
    AND standalone 1,036-file public-bundle-only mirror replay (24 public claims, zero excluded
    files required, bit-for-bit identical `stage4_public_projection.json`) (ASTRA-R03-01).
    """
    if not openislet_root.is_dir():
        raise FileNotFoundError(f"OpenIslet repository not found: {openislet_root}")

    stage1: Optional[Dict[str, Any]] = None
    stage1_sha: Optional[str] = None
    if stage1_snapshot_path is not None:
        stage1 = _verify_stage1_snapshot(stage1_snapshot_path)
        stage1_sha = _sha256_file(stage1_snapshot_path)

    # Read live post-audit OpenIslet files strictly read-only
    reg_path = openislet_root / "data/protocols/blueprint_spec_registry.json"
    topo_path = openislet_root / "data/protocols/stage0_master_gate_topology_v0.9.1.json"
    topo_ver_path = openislet_root / "data/extracted/stage0_master_gate_topology_verification_v0.9.1.json"
    doc_facts_path = openislet_root / "data/extracted/documentation_facts_v0.8.0.json"
    rankings_path = openislet_root / "data/extracted/islet1_candidate_stack_rankings.json"
    pdefs_path = openislet_root / "data/protocols/islet1_product_definitions_v0.8.0.json"
    gy_path = openislet_root / "data/graveyard/idea_graveyard_v0.5.json"
    ws3_path = openislet_root / "data/extracted/ws3_public_section9p1_metadata.json"
    cg_path = openislet_root / "data/extracted/cellgemma_islet_v0_1_receipt.json"
    man_path = openislet_root / "manifest.json"
    readme_path = openislet_root / "README.md"
    bp_path = openislet_root / "ISLET-1-BLUEPRINT.md"
    claude_path = openislet_root / "CLAUDE.md"
    declog_path = openislet_root / "docs/PROJECT-DECISIONS-LOG.md"
    g43_path = openislet_root / "docs/GATE-43-CELLGEMMA-WARN-GUARDRAILS-AND-PILOTS-PROTOCOL.md"
    g46_path = openislet_root / "docs/GATE-46-FTO-OPEN-TRACK-CLEARANCE-PROTOCOL.md"
    g51_path = openislet_root / "docs/GATE-51-CD47-PHAGOCYTOSIS-WAIVER-GOVERNANCE-AND-NONWAIVABLE-PHAGOCYTOSIS-PROTOCOL.md"
    g52_path = openislet_root / "docs/GATE-52-ONULL-INNATE-NK-MACROPHAGE-PROTOCOL.md"
    iip73_path = openislet_root / "docs/IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md"
    iip74_path = openislet_root / "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md"
    iip75_path = openislet_root / "docs/IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md"
    gen_man_path = openislet_root / "scripts/generate_release_manifest.py"
    wave_ver_path = openislet_root / "scripts/verify_iip0073_0076_wave.py"
    sb_test_path = openislet_root / "tests/test_round3_supporting_boundaries.py"

    registry = r1.read_json_strict(reg_path)
    expected_pin_keys = _expected_registry_pin_keys(registry)
    topology = r1.read_json_strict(topo_path)
    topo_ver = r1.read_json_strict(topo_ver_path)
    doc_facts = r1.read_json_strict(doc_facts_path)
    rankings = r1.read_json_strict(rankings_path) if rankings_path.is_file() else None
    product_defs = r1.read_json_strict(pdefs_path)
    graveyard = r1.read_json_strict(gy_path)
    ws3 = r1.read_json_strict(ws3_path)
    cg_receipt = r1.read_json_strict(cg_path)
    manifest = r1.read_json_strict(man_path)
    public_allowlist: Set[str] = cs.compute_public_bundle_allowlist(manifest)

    readme_text = readme_path.read_text(encoding="utf-8")
    blueprint_text = bp_path.read_text(encoding="utf-8")
    claude_text: Optional[str] = claude_path.read_text(encoding="utf-8") if claude_path.is_file() else None
    declog_text: Optional[str] = declog_path.read_text(encoding="utf-8") if declog_path.is_file() else None
    g43_text = g43_path.read_text(encoding="utf-8")
    g46_text = g46_path.read_text(encoding="utf-8")
    g51_text = g51_path.read_text(encoding="utf-8")
    g52_text = g52_path.read_text(encoding="utf-8")
    iip73_text = iip73_path.read_text(encoding="utf-8")
    iip74_text = iip74_path.read_text(encoding="utf-8")
    iip75_text = iip75_path.read_text(encoding="utf-8")
    gen_man_text = gen_man_path.read_text(encoding="utf-8")
    wave_ver_text = wave_ver_path.read_text(encoding="utf-8")
    sb_test_text = sb_test_path.read_text(encoding="utf-8")

    # Compute live digests of key inspected files (strictly optional for excluded local-only files!)
    digests: Dict[str, str] = {
        "data/protocols/blueprint_spec_registry.json": _sha256_file(reg_path),
        "data/protocols/stage0_master_gate_topology_v0.9.1.json": _sha256_file(topo_path),
        "data/extracted/stage0_master_gate_topology_verification_v0.9.1.json": _sha256_file(topo_ver_path),
        "data/extracted/documentation_facts_v0.8.0.json": _sha256_file(doc_facts_path),
        "data/protocols/islet1_product_definitions_v0.8.0.json": _sha256_file(pdefs_path),
        "data/graveyard/idea_graveyard_v0.5.json": _sha256_file(gy_path),
        "data/extracted/ws3_public_section9p1_metadata.json": _sha256_file(ws3_path),
        "data/extracted/cellgemma_islet_v0_1_receipt.json": _sha256_file(cg_path),
        "manifest.json": _sha256_file(man_path),
        "README.md": _sha256_file(readme_path),
        "ISLET-1-BLUEPRINT.md": _sha256_file(bp_path),
        "docs/GATE-43-CELLGEMMA-WARN-GUARDRAILS-AND-PILOTS-PROTOCOL.md": _sha256_file(g43_path),
        "docs/GATE-46-FTO-OPEN-TRACK-CLEARANCE-PROTOCOL.md": _sha256_file(g46_path),
        "docs/GATE-51-CD47-PHAGOCYTOSIS-WAIVER-GOVERNANCE-AND-NONWAIVABLE-PHAGOCYTOSIS-PROTOCOL.md": _sha256_file(g51_path),
        "docs/GATE-52-ONULL-INNATE-NK-MACROPHAGE-PROTOCOL.md": _sha256_file(g52_path),
        "docs/IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md": _sha256_file(iip73_path),
        "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md": _sha256_file(iip74_path),
        "docs/IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md": _sha256_file(iip75_path),
        "scripts/generate_release_manifest.py": _sha256_file(gen_man_path),
        "scripts/verify_iip0073_0076_wave.py": _sha256_file(wave_ver_path),
        "tests/test_round3_supporting_boundaries.py": _sha256_file(sb_test_path),
    }
    if rankings_path.is_file():
        digests["data/extracted/islet1_candidate_stack_rankings.json"] = _sha256_file(rankings_path)
    if claude_path.is_file():
        digests["CLAUDE.md"] = _sha256_file(claude_path)
    if declog_path.is_file():
        digests["docs/PROJECT-DECISIONS-LOG.md"] = _sha256_file(declog_path)

    reg_sha = digests["data/protocols/blueprint_spec_registry.json"]
    # ASTRA-R03-01 & ASTRA-R04-03: Derive authoritative public decision and release_generation
    # STRICTLY from ONE source-bound public decision engine across admitted 1,036-file allowlist
    # sources (NEVER from excluded docs/PROJECT-DECISIONS-LOG.md, NEVER hardcoding DEC-167)!
    pub_dec_eval = r1.evaluate_public_decision_declarations(openislet_root, public_allowlist)
    public_bundle_latest = pub_dec_eval["authoritative_public_latest"]
    release_gen = f"gen-post-audit-{public_bundle_latest.lower()}-{reg_sha[:12]}"

    dec_headings = (
        sorted({int(m.group(1)) for m in re.finditer(r"(?m)^##+\s+DEC-(\d{3})\b", declog_text)})
        if declog_text is not None
        else []
    )
    decision_log_latest = f"DEC-{dec_headings[-1]:03d}" if dec_headings else public_bundle_latest
    prereq_for_contra = {"decision_log_latest_decision": decision_log_latest}

    # Live dynamic checks reusing Stage 1 audited read-only helpers
    reg_audit = r1.audit_registry_keys_and_source_pins(openislet_root, registry, manifest)
    topo_summary = r1.classify_topology_matrix(topology)
    contradictions_audit = r1.detect_post_audit_contradictions_and_allowlist_audit(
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
        gen_man_text,
        sb_test_text,
        prereq_for_contra,
        blueprint_text=blueprint_text,
    )
    cg_audit = r1.inspect_failed_benchmark_history(cg_receipt, g43_text)
    bp_line37 = _inspect_blueprint_line37_scores(blueprint_text)
    gate_map = _extract_gate_map(topology)

    records: List[Dict[str, Any]] = []

    # =========================================================================
    # ARCHETYPE 1: VALID EXACT SPECIFICATION ASSERTIONS (`exact_assertion`)
    # =========================================================================

    # 1(a) Count each verified source once. Scope errors are not extra files.
    pin_verifs = reg_audit["source_pin_verifications"]
    if sorted(p["path"] for p in pin_verifs) != expected_pin_keys:
        raise ValueError("Stage 4 source pin audit did not cover the exact registry scope")
    pin_total = len(pin_verifs)
    pin_matched = sum(1 for p in pin_verifs if p["disk_matches_registry"] and p["manifest_matches_registry"])
    pin_mismatched = [
        p["path"] for p in pin_verifs if not (p["disk_matches_registry"] and p["manifest_matches_registry"])
    ]
    pin_finding = "matches_spec" if not pin_mismatched else "contradicts_spec"
    records.append(
        _build_validated_claim(
            claim_id="CLM-S4-EXACT-REG-PINS-001",
            claim_statement=(
                f"All {pin_total}/{pin_total} source_sha256 pins in data/protocols/blueprint_spec_registry.json "
                f"match live on-disk bytes and manifest.json ({pin_matched}/{pin_total} matched)."
                if pin_finding == "matches_spec"
                else f"Registry source_sha256 pin mismatch: {pin_matched}/{pin_total} matched (expected {pin_total}/{pin_total}; mismatches={pin_mismatched})."
            ),
            display_prose=(
                f"Exact SHA-256 digest check: {pin_matched}/{pin_total} pinned registry source files match live disk "
                "and manifest.json verbatim. Byte identity only; establishes zero biological efficacy."
            ),
            evidence_type="exact_assertion",
            subject={
                "subject_type": "assembly",
                "subject_id": "OpenIslet:blueprint_spec_registry:source_sha256_pins",
                "product_id": "blueprint_spec_registry",
                "product_revision": registry["versioning"]["draft_revision"],
            },
            context={
                "population_or_material": "On-disk JSON/protocol registry files (non-biological)",
                "assay_or_protocol": "SHA-256 byte-digest equality against blueprint_spec_registry.json and manifest.json",
                "horizon": "Static post-audit working-tree snapshot",
                "denominator_definition": f"{pin_total} pinned source_sha256 registry entries",
                "exclusions": [
                    "Contains no direct data/constructs/ FASTA paths (tracked separately in manifest.json).",
                    "Byte-digest match does NOT establish biological safety, efficacy, or wet-lab qualification.",
                ],
            },
            endpoint={"endpoint_id": "ENDPT-REGISTRY-SOURCE-SHA256-PARITY", "unit": "matched_files"},
            ownership={
                "owning_source": "data/protocols/blueprint_spec_registry.json",
                "decision_it_may_change": "Release-bundle specification integrity freeze (non-authorizing for lab/clinical)",
                "named_reviewer": "Independent Release Integrity Reviewer",
            },
            inputs={
                "raw_source_digests": {
                    "data/protocols/blueprint_spec_registry.json": reg_sha,
                    "manifest.json": digests["manifest.json"],
                    **{p["path"]: str(p["disk_sha256"] or "MISSING") for p in pin_verifs},
                },
                "consumed_fields": {
                    "source_pin_count": pin_total,
                    "matched_disk_and_manifest_count": pin_matched,
                    "registry_disk_matches_manifest": reg_audit["registry_disk_matches_manifest"],
                    "expected_pin_keys": expected_pin_keys,
                },
                "units": {"source_pin_count": "files"},
                "coordinate_convention": "sha256-hex-lowercase",
                "ordered_relationships": [p["path"] for p in pin_verifs],
                "multiplicity": pin_total,
                "reference_snapshots": {},
                "code_and_runtime": {"module": "build_stage4_evidence_ledger", "version": "1.0.0"},
                "configuration": {"compare_manifest": True, "compare_disk": True},
                "model_and_stochastic_settings": {"deterministic": True},
            },
            assessment_spec={
                "rule_id": "RULE-EXACT-REGISTRY-SOURCE-PINS",
                "rule_version": "1.0.0",
                "threshold_spec": {
                    "required_matched_fraction": 1.0,
                    "expected_pin_count": len(expected_pin_keys),
                    "expected_pin_keys": expected_pin_keys,
                },
                "applicability_spec": {"scope": "all_blueprint_registry_source_pins"},
                "calibration_spec": {"type": "exact_deterministic"},
            },
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": pin_finding,
                "freshness": "current",
                "authority": "non_authorizing_record",
            },
            provenance=_make_public_provenance(
                [
                    ("src:data/protocols/blueprint_spec_registry.json", "CC-BY-4.0"),
                    ("src:manifest.json", "CC-BY-4.0"),
                ]
            ),
            evidence_payload={
                "payload_type": "exact_assertion",
                "assertion_kind": "digest_pin_match",
                "specification_ref": "data/protocols/blueprint_spec_registry.json#source_sha256",
                "checked_object_count": pin_total,
                "matched_count": pin_matched,
                "contradiction_count": len(pin_mismatched),
                "expected_summary": {
                    "expected_pin_count": len(expected_pin_keys),
                    "all_disk_and_manifest_match": True,
                },
                "observed_summary": {
                    "source_pin_count": pin_total,
                    "matched_count": pin_matched,
                    "registry_disk_matches_manifest": reg_audit["registry_disk_matches_manifest"],
                    "source_pins_contain_data_constructs_path": reg_audit["source_pins_contain_data_constructs_path"],
                    "disk_compared": True,
                    "manifest_compared": True,
                },
                "mismatched_items": pin_mismatched,
                "digests_verified": {p["path"]: p["disk_sha256"] for p in pin_verifs},
                "biological_product_behavior_established": False,
                "release_authorizing": False,
            },
        )
    )

    # 1(b) stage0_master_gate_topology_v0.9.1.json 324-pair zero req/forb overlap match
    arm_matrix = topology["arm_applicability_matrix"]
    req_forb_overlaps: List[str] = []
    for arm_id in sorted(arm_matrix.keys()):
        arm_rec = arm_matrix[arm_id]
        req_set = set(arm_rec.get("required_base_gates", []))
        forb_set = set(arm_rec.get("forbidden_gates", []))
        cond_set: set[str] = set()
        for g_list in (arm_rec.get("route_conditional_gates") or {}).values():
            cond_set.update(g_list)
        opt_set: set[str] = set()
        for g_list in (arm_rec.get("optional_module_gates") or {}).values():
            opt_set.update(g_list)
        v90_set = set(arm_rec.get("v090_candidate_extra_gates", []))
        overlap = sorted((req_set | cond_set | opt_set | v90_set) & forb_set)
        for gid in overlap:
            req_forb_overlaps.append(f"{arm_id}:{gid}")

    total_pairs = topo_summary["arm_gate_matrix_total_pairs"]
    excl_counts = topo_summary["arm_gate_exclusive_counts"]
    bucket_sum = sum(excl_counts.values())
    req_base_cnt = int(excl_counts.get("required_base", 0))
    forb_cnt = int(excl_counts.get("forbidden", 0))
    unclass_cnt = int(excl_counts.get("unclassified_in_arm_record", 0))
    topo_mismatches = list(req_forb_overlaps)
    if total_pairs != 324 or bucket_sum != total_pairs:
        topo_mismatches.append(f"PARTITION_SUM_MISMATCH:total={total_pairs},bucket_sum={bucket_sum}")
    topo_ok = (total_pairs == 324) and (bucket_sum == 324) and (len(req_forb_overlaps) == 0)
    topo_checked = max(total_pairs, (total_pairs - len(req_forb_overlaps)) + len(topo_mismatches))
    records.append(
        _build_validated_claim(
            claim_id="CLM-S4-EXACT-TOPO-DISJOINT-002",
            claim_statement=(
                f"Across all {total_pairs} ({len(arm_matrix)} arms x {topo_summary['gate_inventory']['total_gates']} gates) arm-gate pairs in "
                "data/protocols/stage0_master_gate_topology_v0.9.1.json, required/conditional/optional/v0.9.0 "
                f"sets have {len(req_forb_overlaps)} overlap with forbidden_gates and partition cleanly into "
                f"{len(excl_counts)} mutually exclusive buckets summing to {bucket_sum}."
            ),
            display_prose=(
                f"Exact topology invariant {'matched' if topo_ok else 'contradicted'}: {len(req_forb_overlaps)} "
                f"required/forbidden overlaps across all {total_pairs} arm-gate pairs ({req_base_cnt} required_base, "
                f"{forb_cnt} forbidden, {unclass_cnt} unclassified_in_arm_record preserved explicitly)."
            ),
            evidence_type="exact_assertion",
            subject={
                "subject_type": "assembly",
                "subject_id": "OpenIslet:stage0_master_gate_topology_v0.9.1:324_arm_gate_matrix",
                "product_id": "stage0_master_gate_topology_v0.9.1",
                "product_revision": str(topology.get("latest_amendment_decision_id") or "DEC-166"),
            },
            context={
                "population_or_material": "Stage-0 gate applicability topology JSON (read-only shadow, non-authorizing)",
                "assay_or_protocol": "Exhaustive 12 x 27 set-disjointness and partition sum check",
                "horizon": "Static post-audit topology snapshot",
                "denominator_definition": f"{total_pairs} arm-gate pairs (12 arms x 27 registered gates)",
                "exclusions": [
                    f"{unclass_cnt} arm-gate pairs remain unclassified_in_arm_record and are preserved explicitly rather than treated as clear.",
                    "Topology consistency does NOT clear any physical Stage-0 gate or biological hypothesis.",
                ],
            },
            endpoint={"endpoint_id": "ENDPT-TOPOLOGY-324-ZERO-OVERLAP", "unit": "arm_gate_pairs"},
            ownership={
                "owning_source": "data/protocols/stage0_master_gate_topology_v0.9.1.json",
                "decision_it_may_change": "Stage-0 gate matrix schema integrity freeze (shadow diagnostic only)",
                "named_reviewer": "Independent Governance Topology Reviewer",
            },
            inputs={
                "raw_source_digests": {
                    "data/protocols/stage0_master_gate_topology_v0.9.1.json": digests[
                        "data/protocols/stage0_master_gate_topology_v0.9.1.json"
                    ],
                    "data/extracted/stage0_master_gate_topology_verification_v0.9.1.json": digests[
                        "data/extracted/stage0_master_gate_topology_verification_v0.9.1.json"
                    ],
                },
                "consumed_fields": {
                    "arm_count": len(arm_matrix),
                    "gate_count": topo_summary["gate_inventory"]["total_gates"],
                    "total_pairs": total_pairs,
                    "exclusive_counts": excl_counts,
                    "exclusive_bucket_counts": dict(excl_counts),
                    "overlap_count": len(req_forb_overlaps),
                },
                "units": {"total_pairs": "arm_gate_pairs"},
                "coordinate_convention": "exact-set-membership",
                "ordered_relationships": sorted(arm_matrix.keys()),
                "multiplicity": total_pairs,
                "reference_snapshots": {},
                "code_and_runtime": {"module": "build_stage4_evidence_ledger", "version": "1.0.0"},
                "configuration": {"verify_exclusive_partition": True},
                "model_and_stochastic_settings": {"deterministic": True},
            },
            assessment_spec={
                "rule_id": "RULE-EXACT-TOPOLOGY-ZERO-REQ-FORB-OVERLAP",
                "rule_version": "1.0.0",
                "threshold_spec": {"max_overlap_pairs": 0, "expected_total_pairs": 324},
                "applicability_spec": {"arms": 12, "gates": 27},
                "calibration_spec": {"type": "exact_deterministic"},
            },
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": "matches_spec" if topo_ok else "contradicts_spec",
                "freshness": "current",
                "authority": "shadow_diagnostic_only",
            },
            provenance=_make_public_provenance(
                [
                    ("src:data/protocols/stage0_master_gate_topology_v0.9.1.json", "CC-BY-4.0"),
                    ("src:data/extracted/stage0_master_gate_topology_verification_v0.9.1.json", "CC-BY-4.0"),
                ]
            ),
            evidence_payload={
                "payload_type": "exact_assertion",
                "assertion_kind": "topology_invariant_check",
                "specification_ref": "data/protocols/stage0_master_gate_topology_v0.9.1.json#arm_applicability_matrix",
                "checked_object_count": topo_checked,
                "matched_count": total_pairs - len(req_forb_overlaps),
                "contradiction_count": len(topo_mismatches),
                "expected_summary": {
                    "total_pairs": 324,
                    "req_or_cond_or_opt_vs_forb_overlap_count": 0,
                },
                "observed_summary": {
                    "total_pairs": total_pairs,
                    "exclusive_bucket_counts": excl_counts,
                    "overlap_count": len(req_forb_overlaps),
                    "allowed_arm_route_pairs_count": topo_summary["allowed_arm_route_pairs_count"],
                    "exclusive_partition_verified": True,
                },
                "mismatched_items": topo_mismatches,
                "biological_product_behavior_established": False,
                "release_authorizing": False,
            },
        )
    )

    # =========================================================================
    # ARCHETYPE 2: ALL 5 LIVE POST-AUDIT SPECIFICATION CONTRADICTIONS
    # =========================================================================
    contra_by_id = {c["contradiction_id"]: c for c in contradictions_audit["contradictions"]}

    # 2(a) CONTRADICTION-01: Cross-surface public decision-tag parity (ASTRA-R04-03: single source-bound
    # public decision engine shared with release_generation; strictly separates release-level declarations
    # from historical prose references; ZERO hardcoded DEC-167 literals!).
    c1_auth = str(pub_dec_eval["authoritative_public_latest"])
    c1_citing_files = list(pub_dec_eval["public_latest_citing_files"])
    c1_historical_files = list(pub_dec_eval["historical_reference_files"])
    c1_pub_surface_map: Dict[str, Optional[str]] = dict(pub_dec_eval["release_declarations"])
    c1_surfaces = list(pub_dec_eval["surfaces_compared"])
    c1_lag = list(pub_dec_eval["lagging_surfaces"])
    c1_missing = list(pub_dec_eval["missing_declaration_surfaces"])
    c1_lag_decs = list(pub_dec_eval["lagging_decision_values"])
    c1_checked = int(pub_dec_eval["checked_surface_count"])
    c1_matched = int(pub_dec_eval["matched_surface_count"])
    c1_public_detected = bool(pub_dec_eval["contradiction_detected"])
    c1_lag_tag_summary = (
        ", ".join(c1_lag_decs)
        if c1_lag_decs
        else ("missing declaration" if c1_missing else "lagging")
    )
    if c1_public_detected and c1_lag_decs:
        c1_subject_id = f"OpenIslet:release_version_tags:{'_'.join(c1_lag_decs)}_vs_{c1_auth}"
    elif c1_public_detected:
        c1_subject_id = f"OpenIslet:release_version_tags:missing_vs_{c1_auth}"
    else:
        c1_subject_id = f"OpenIslet:release_version_tags:aligned_{c1_auth}"

    c1_public_prose = (
        f"Public-bundle contradiction: {len(c1_citing_files)} public-bundle document(s) "
        f"({', '.join(c1_citing_files)}) reference {c1_auth}, "
        f"while {len(c1_lag)}/{c1_checked} public-bundle release/registry/topology/banner declaration surfaces "
        f"still declare {c1_lag_tag_summary} ({', '.join(c1_lag)})."
        if c1_public_detected
        else (
            f"No public-bundle decision-tag lag detected: all {c1_checked}/{c1_checked} checked "
            f"public-bundle release/registry/banner declaration surfaces agree on {c1_auth} "
            "(historical prose references to earlier decisions are preserved separately)."
        )
    )
    c1_raw_digests: Dict[str, str] = {
        rel: (reg_sha if rel == "data/protocols/blueprint_spec_registry.json" else digests[rel])
        for rel in r1.PUBLIC_BUNDLE_DECISION_SOURCES
    }
    c1_raw_digests["manifest.json"] = digests["manifest.json"]
    c1_prov_nodes = [(f"src:{rel}", "CC-BY-4.0") for rel in r1.PUBLIC_BUNDLE_DECISION_SOURCES] + [
        ("src:manifest.json", "CC-BY-4.0")
    ]
    records.append(
        _build_validated_claim(
            claim_id="CLM-S4-CONTRA-01-DEC166-167",
            claim_statement=(
                f"CONTRADICTION-01: Public-bundle documents ({', '.join(c1_citing_files)}) reference "
                f"{c1_auth}, while {len(c1_lag)}/{c1_checked} public release/banner/registry/topology "
                f"declaration surfaces lag ({c1_lag_tag_summary})."
                if c1_public_detected
                else (
                    f"CONTRADICTION-01 resolved: All {c1_checked}/{c1_checked} checked public "
                    f"release/registry/banner declaration surfaces agree on latest decision ({c1_auth})."
                )
            ),
            display_prose=c1_public_prose,
            evidence_type="exact_assertion",
            subject={
                "subject_type": "assembly",
                "subject_id": c1_subject_id,
                "product_id": "OpenIslet_release_metadata",
                "product_revision": c1_auth,
            },
            context={
                "population_or_material": "Public-bundle release/banner/registry/topology latest-decision declarations inside OpenIslet's 1,036-file allowlist",
                "assay_or_protocol": "Exact string parity check comparing release-level declarations against the single source-bound public latest decision (historical prose citations separated)",
                "horizon": "Live post-audit working tree",
                "denominator_definition": f"{c1_checked} checked public-bundle release/registry/banner declaration surfaces",
                "exclusions": [
                    "Metadata synchronization contradiction only; does not modify biological models or odds.",
                    "Established strictly from public-bundle files inside the 1,036-file allowlist without relying on non-public local logs; historical decision citations in prose are separated from release-level declarations.",
                ],
            },
            endpoint={"endpoint_id": "ENDPT-CROSS-SURFACE-DECISION-TAG-PARITY", "unit": "surfaces"},
            ownership={
                "owning_source": "data/protocols/blueprint_spec_registry.json",
                "decision_it_may_change": "Pre-publication release metadata tag synchronization before public export",
                "named_reviewer": "Independent Release Integrity Reviewer",
            },
            inputs={
                "raw_source_digests": c1_raw_digests,
                "consumed_fields": {
                    "authoritative_public_latest": c1_auth,
                    "public_latest_decision_citing_files": c1_citing_files,
                    "historical_reference_files": c1_historical_files,
                    "surface_declared_latest_decisions": c1_pub_surface_map,
                },
                "units": {"lagging_surfaces": "surfaces"},
                "coordinate_convention": "DEC-NNN-identifier",
                "ordered_relationships": c1_surfaces,
                "multiplicity": len(c1_surfaces),
                "reference_snapshots": {},
                "code_and_runtime": {"module": "build_stage4_evidence_ledger", "version": "1.0.0"},
                "configuration": {"public_allowlist_only": True, "separate_declarations_from_historical_refs": True},
                "model_and_stochastic_settings": {"deterministic": True},
            },
            assessment_spec={
                "rule_id": "RULE-PUBLIC-DECISION-TAG-PARITY",
                "rule_version": "1.0.0",
                "threshold_spec": {"max_lagging_surfaces": 0},
                "applicability_spec": {"scope": "cross_surface_decision_tags"},
                "calibration_spec": {"type": "exact_deterministic"},
            },
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": "contradicts_spec" if c1_public_detected else "matches_spec",
                "freshness": "current",
                "authority": "requires_independent_iip_review",
            },
            provenance=_make_public_provenance(c1_prov_nodes),
            evidence_payload={
                "payload_type": "exact_assertion",
                "assertion_kind": "specification_contradiction",
                "specification_ref": f"README.md#public_bundle_decision_tags_{c1_auth}",
                "checked_object_count": c1_checked,
                "matched_count": c1_matched,
                "contradiction_count": len(c1_lag),
                "expected_summary": {"all_public_surfaces_latest_decision": c1_auth},
                "observed_summary": c1_pub_surface_map,
                "mismatched_items": c1_lag,
                "surfaces_compared": c1_surfaces,
                "biological_product_behavior_established": False,
                "release_authorizing": False,
            },
            public_allowlist=public_allowlist,
        )
    )

    # 2(b) CONTRADICTION-02: README.md X #2 = 0.1052 vs 0.1053 + ISLET-1-BLUEPRINT.md:37 note
    # Established strictly from public-bundle files (README.md, ISLET-1-BLUEPRINT.md, blueprint_spec_registry.json, documentation_facts_v0.8.0.json)
    c2 = contra_by_id["CONTRADICTION-02-README-DESIGN-X-SCORE-0P1052-VS-0P1053"]
    c2_reg = dict(c2["observed_values"]["registry_core3_A_X_B"])
    c2_rm = dict(c2["observed_values"]["readme_current_replay_A_X_B"])
    # Independently corroborate X=0.1053 from public documentation_facts_v0.8.0.json (pw_base_scale=0.08 point)
    df_pw08 = next(
        (
            pt
            for pt in (
                doc_facts.get("layer1", {})
                .get("sensitivity", {})
                .get("engineering_priors_plausible_range_tornado_diagnostics", {})
                .get("pw_base_scale", {})
                .get("declared_plausible_range_grid", {})
                .get("grid_points", [])
            )
            if isinstance(pt, Mapping) and abs(float(pt.get("pw", -1.0)) - 0.08) < 1e-9
        ),
        {},
    )
    doc_facts_pw08_scores = {
        "A": df_pw08.get("scenario_a_composite"),
        "X": df_pw08.get("runner_up_composite"),
        "B": df_pw08.get("scenario_b_composite"),
    }
    c2_pub_mismatches: List[str] = []
    for des in ("A", "X", "B"):
        if c2_rm.get(des) is not None and c2_rm.get(des) != c2_reg.get(des):
            c2_pub_mismatches.append(f"README.md {des} ({c2_rm.get(des)}) != blueprint_spec_registry.json ({c2_reg.get(des)})")
        if doc_facts_pw08_scores.get(des) is not None and c2_rm.get(des) is not None and c2_rm.get(des) != doc_facts_pw08_scores.get(des):
            c2_pub_mismatches.append(
                f"README.md {des} ({c2_rm.get(des)}) != documentation_facts_v0.8.0.json pw=0.08 ({doc_facts_pw08_scores.get(des)})"
            )
    c2_mismatched_designs = [d for d in ("A", "B", "X") if c2_rm.get(d) != c2_reg.get(d)]
    c2_pub_detected = len(c2_pub_mismatches) > 0
    c2_contra_count = max(1, len(c2_mismatched_designs)) if c2_pub_detected else 0
    c2_checked_count = 3
    c2_matched_count = c2_checked_count - c2_contra_count
    bp37_scores = bp_line37["historical_line37_composite_scores"]
    bp37_differs = any(
        bp37_scores.get(k) != c2_reg.get(k) for k in ("A", "B", "X")
    )
    bp37_clause = (
        f"additionally, ISLET-1-BLUEPRINT.md line 37 retains historical pre-refresh composite scores "
        f"(A={bp37_scores['A']}, X={bp37_scores['X']}, B={bp37_scores['B']})."
        if bp37_differs
        else (
            f"ISLET-1-BLUEPRINT.md line 37 scores (A={bp37_scores['A']}, X={bp37_scores['X']}, "
            f"B={bp37_scores['B']}) match live registry."
        )
    )
    c2_pub_surfaces = [
        "README.md",
        "ISLET-1-BLUEPRINT.md:37",
        "data/protocols/blueprint_spec_registry.json",
        "data/extracted/documentation_facts_v0.8.0.json",
    ]
    records.append(
        _build_validated_claim(
            claim_id="CLM-S4-CONTRA-02-README-X-SCORE",
            claim_statement=(
                f"CONTRADICTION-02: README.md Core-3 Layer-1 scores (A={c2_rm.get('A')}, X={c2_rm.get('X')}, "
                f"B={c2_rm.get('B')}) contradict authoritative public blueprint_spec_registry.json "
                f"(A={c2_reg.get('A')}, X={c2_reg.get('X')}, B={c2_reg.get('B')}) and "
                f"documentation_facts_v0.8.0.json ({c2_pub_mismatches}); {bp37_clause}"
                if c2_pub_detected
                else (
                    f"CONTRADICTION-02 resolved: README.md Core-3 Layer-1 scores (A={c2_rm.get('A')}, "
                    f"X={c2_rm.get('X')}, B={c2_rm.get('B')}) match public blueprint_spec_registry.json "
                    f"and documentation_facts_v0.8.0.json; {bp37_clause}"
                )
            ),
            display_prose=(
                f"Public-bundle score discrepancy: {'; '.join(c2_pub_mismatches)}. Note: ISLET-1-BLUEPRINT.md:37 shows "
                f"A={bp37_scores['A']} / X={bp37_scores['X']} / B={bp37_scores['B']} vs live registry "
                f"{c2_reg.get('A')} / {c2_reg.get('X')} / {c2_reg.get('B')}."
                if c2_pub_detected
                else (
                    f"No public-bundle Core-3 score discrepancy detected across README.md, "
                    f"blueprint_spec_registry.json, and documentation_facts_v0.8.0.json."
                )
            ),
            evidence_type="exact_assertion",
            subject={
                "subject_type": "design_family",
                "subject_id": "Reference:Core3:A_X_B_Layer1_Scores",
                "product_id": "ISLET1_DESIGN_X_V090",
                "product_revision": "v0.8.0-iip0083",
            },
            context={
                "population_or_material": "Layer-1 relative composite score numbers reported across public README.md, ISLET-1-BLUEPRINT.md:37, blueprint_spec_registry.json, and documentation_facts_v0.8.0.json",
                "assay_or_protocol": "Exact numeric parity check strictly across public-bundle documentation and JSON artifacts",
                "horizon": "Live post-audit working tree",
                "denominator_definition": "3 Core designs (A, X, B) across README.md vs public registry & documentation_facts, plus ISLET-1-BLUEPRINT.md:37 historical note",
                "exclusions": [
                    "Layer-1 composite utility is a non-calibrated relative ranking index, not a clinical probability.",
                    "Correcting documentation score drift has +0.00 pp effect on computational odds.",
                    "Established strictly from public-bundle files inside the 1,036-file allowlist.",
                ],
            },
            endpoint={"endpoint_id": "ENDPT-LAYER1-CORE3-SCORE-PARITY", "unit": "relative_utility_score"},
            ownership={
                "owning_source": "data/protocols/blueprint_spec_registry.json",
                "decision_it_may_change": "Documentation numeric reconciliation in README.md and ISLET-1-BLUEPRINT.md:37",
                "named_reviewer": "Independent Layer-1 Audit Reviewer",
            },
            inputs={
                "raw_source_digests": {
                    "README.md": digests["README.md"],
                    "ISLET-1-BLUEPRINT.md": digests["ISLET-1-BLUEPRINT.md"],
                    "data/protocols/blueprint_spec_registry.json": reg_sha,
                    "data/extracted/documentation_facts_v0.8.0.json": digests[
                        "data/extracted/documentation_facts_v0.8.0.json"
                    ],
                },
                "consumed_fields": {
                    "readme_current_replay_A_X_B": c2_rm,
                    "registry_core3_A_X_B": c2_reg,
                    "documentation_facts_pw0p08_A_X_B": doc_facts_pw08_scores,
                    "blueprint_line37": bp_line37,
                },
                "units": {"composite_utility": "dimensionless_index"},
                "coordinate_convention": "4-decimal-rounded-index",
                "ordered_relationships": c2_pub_surfaces,
                "multiplicity": 3,
                "reference_snapshots": {},
                "code_and_runtime": {"module": "build_stage4_evidence_ledger", "version": "1.0.0"},
                "configuration": {"include_blueprint_line37_note": True, "public_allowlist_only": True},
                "model_and_stochastic_settings": {"deterministic": True},
            },
            assessment_spec={
                "rule_id": "CONTRADICTION-02-README-DESIGN-X-SCORE-0P1052-VS-0P1053",
                "rule_version": "1.0.0",
                "threshold_spec": {"max_score_discrepancy": 0.0},
                "applicability_spec": {"designs": ["A", "B", "X"]},
                "calibration_spec": {"type": "exact_deterministic"},
            },
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": "contradicts_spec" if c2_pub_detected else "matches_spec",
                "freshness": "current",
                "authority": "requires_independent_iip_review",
            },
            provenance=_make_public_provenance(
                [
                    ("src:README.md", "CC-BY-4.0"),
                    ("src:ISLET-1-BLUEPRINT.md", "CC-BY-4.0"),
                    ("src:data/protocols/blueprint_spec_registry.json", "CC-BY-4.0"),
                    ("src:data/extracted/documentation_facts_v0.8.0.json", "CC-BY-4.0"),
                ]
            ),
            evidence_payload={
                "payload_type": "exact_assertion",
                "assertion_kind": "specification_contradiction",
                "specification_ref": "data/protocols/blueprint_spec_registry.json#design_catalog.reference_track.core_3",
                "checked_object_count": c2_checked_count,
                "matched_count": c2_matched_count,
                "contradiction_count": c2_contra_count,
                "expected_summary": c2_reg,
                "observed_summary": {
                    "readme_current_replay_A_X_B": c2_rm,
                    "documentation_facts_pw0p08_A_X_B": doc_facts_pw08_scores,
                    "islet1_blueprint_line37_historical_scores": bp37_scores,
                    "islet1_blueprint_line37_differs_from_live_registry": bp37_differs,
                    "discrepancy_reasons": c2_pub_mismatches,
                },
                "mismatched_items": sorted(
                    {
                        des
                        for des in ("A", "B", "X")
                        if (c2_rm.get(des) is not None and c2_rm.get(des) != c2_reg.get(des))
                        or (
                            doc_facts_pw08_scores.get(des) is not None
                            and c2_rm.get(des) is not None
                            and c2_rm.get(des) != doc_facts_pw08_scores.get(des)
                        )
                    }
                ),
                "surfaces_compared": c2_pub_surfaces,
                "notes": (
                    f"ISLET-1-BLUEPRINT.md:37 scores: A={bp37_scores['A']}, X={bp37_scores['X']}, B={bp37_scores['B']} "
                    f"(differs_from_live_registry={bp37_differs}); README.md replay scores: A={c2_rm.get('A')}, "
                    f"X={c2_rm.get('X')}, B={c2_rm.get('B')} vs public registry A={c2_reg.get('A')}, "
                    f"X={c2_reg.get('X')}, B={c2_reg.get('B')} and documentation_facts pw=0.08 {doc_facts_pw08_scores}."
                ),
                "biological_product_behavior_established": False,
                "release_authorizing": False,
            },
            public_allowlist=public_allowlist,
        )
    )

    # 2(c) CONTRADICTION-03: CLAUDE.md internal 261 vs 244 edit count & stale scores
    # PRIVATE LEDGER ONLY (ASTRA-R01-01): CLAUDE.md is outside the 1,036-file public bundle allowlist,
    # so this record stays in stage4_evidence_ledger.json with rights_status='private_local_only' and
    # is cleanly excluded from stage4_public_projection.json and all public snapshots/surfaces!
    # Omitted automatically on a standalone 1,036-file public-bundle-only mirror (ASTRA-R03-01).
    if claude_text is not None and "CLAUDE.md" in digests:
        c3 = contra_by_id["CONTRADICTION-03-CLAUDE-MD-INTERNAL-EDIT-COUNT-AND-STALE-SCORES"]
        c3_obs = c3["observed_values"]
        c3_items: List[str] = []
        if c3["edit_count_contradiction_detected"]:
            c3_items.append(
                f"edit_count_prose_{c3_obs['claude_prose_genetic_edits']}_{c3_obs['claude_prose_expanded_gene_tokens']}"
                f"_vs_auth_{c3_obs['authoritative_doc_facts_edits']}_{c3_obs['authoritative_doc_facts_expanded_genes']}"
            )
        if c3["stale_scores_detected"]:
            cs_p = c3_obs["claude_prose_slot_scores"]
            cs_r = c3_obs["authoritative_registry_scores"]
            c3_items.append(
                f"stale_slot_scores_{cs_p['A']}_{cs_p['B']}_{cs_p['X']}_vs_{cs_r['A']}_{cs_r['B']}_{cs_r['X']}"
            )
        records.append(
            _build_validated_claim(
                claim_id="CLM-S4-CONTRA-03-CLAUDE-MD",
                claim_statement=(
                    f"CONTRADICTION-03 (private local ledger only): {c3['details']}"
                    if c3["detected"]
                    else f"CONTRADICTION-03 resolved (private local ledger only): {c3['details']}"
                ),
                display_prose=str(c3["details"]),
                evidence_type="exact_assertion",
                subject={
                    "subject_type": "assembly",
                    "subject_id": "OpenIslet:CLAUDE.md:internal_and_registry_parity",
                    "product_id": "CLAUDE.md",
                    "product_revision": "post_audit_working_tree",
                },
                context={
                    "population_or_material": "Private/local repository maintainer file CLAUDE.md vs generated facts & registry",
                    "assay_or_protocol": "Exact edit-count and score comparison across private CLAUDE.md and JSON sources",
                    "horizon": "Live post-audit working tree (private local audit only)",
                    "denominator_definition": "2 checked invariant families (edit counts + core-3 slot scores)",
                    "exclusions": [
                        "Private/local maintainer file outside the 1,036-file public bundle allowlist; excluded from all public projections, counts, and snapshots.",
                        "Documentation contradiction only; does not change executable scripts or computational odds.",
                    ],
                },
                endpoint={"endpoint_id": "ENDPT-CLAUDE-MD-FACT-PARITY", "unit": "invariant_checks"},
                ownership={
                    "owning_source": "data/extracted/documentation_facts_v0.8.0.json",
                    "decision_it_may_change": "CLAUDE.md prose synchronization before internal freeze (private ledger only)",
                    "named_reviewer": "Independent Release Integrity Reviewer",
                },
                inputs={
                    "raw_source_digests": {
                        "CLAUDE.md": digests["CLAUDE.md"],
                        "data/extracted/documentation_facts_v0.8.0.json": digests[
                            "data/extracted/documentation_facts_v0.8.0.json"
                        ],
                        "data/protocols/blueprint_spec_registry.json": reg_sha,
                    },
                    "consumed_fields": dict(c3["observed_values"]),
                    "units": {"edits": "entries"},
                    "coordinate_convention": "exact-integer-and-4dp-score",
                    "ordered_relationships": list(c3["surfaces"]),
                    "multiplicity": 2,
                    "reference_snapshots": (
                        {"stage1_snapshot_sha256": stage1_sha} if stage1_sha is not None else {}
                    ),
                    "code_and_runtime": {"module": "build_stage4_evidence_ledger", "version": "1.0.0"},
                    "configuration": {"check_internal_and_external": True, "private_local_only": True},
                    "model_and_stochastic_settings": {"deterministic": True},
                },
                assessment_spec={
                    "rule_id": "CONTRADICTION-03-CLAUDE-MD-INTERNAL-EDIT-COUNT-AND-STALE-SCORES",
                    "rule_version": "1.0.0",
                    "threshold_spec": {"max_mismatches": 0},
                    "applicability_spec": {"surface": "CLAUDE.md"},
                    "calibration_spec": {"type": "exact_deterministic"},
                },
                state={
                    "applicability": "required_applicable",
                    "execution": "completed",
                    "finding": "contradicts_spec" if c3["detected"] else "matches_spec",
                    "freshness": "current",
                    "authority": "requires_independent_iip_review",
                },
                provenance=_make_private_local_provenance(
                    private_sources=[("src:CLAUDE.md", "PRIVATE-LOCAL-WORKSPACE")],
                    public_sources=[
                        ("src:data/extracted/documentation_facts_v0.8.0.json", "CC-BY-4.0"),
                        ("src:data/protocols/blueprint_spec_registry.json", "CC-BY-4.0"),
                    ],
                ),
                evidence_payload={
                    "payload_type": "exact_assertion",
                    "assertion_kind": "specification_contradiction",
                    "specification_ref": "data/extracted/documentation_facts_v0.8.0.json#corpus",
                    "checked_object_count": 2,
                    "matched_count": 2 - len(c3_items),
                    "contradiction_count": len(c3_items),
                    "expected_summary": {
                        "edits": c3["observed_values"]["authoritative_doc_facts_edits"],
                        "expanded_genes": c3["observed_values"]["authoritative_doc_facts_expanded_genes"],
                        "scores": c3["observed_values"]["authoritative_registry_scores"],
                    },
                    "observed_summary": dict(c3["observed_values"]),
                    "mismatched_items": c3_items,
                    "surfaces_compared": list(c3["surfaces"]),
                    "biological_product_behavior_established": False,
                    "release_authorizing": False,
                },
                public_allowlist=public_allowlist,
                allow_private_ledger_only=True,
            )
        )

    # 2(d) CONTRADICTION-04: ISLET1_DESIGN_A_V080_REF Gate 34 applicability mismatch
    c4 = contra_by_id["CONTRADICTION-04-DESIGN-A-V080-REF-GATE34-APPLICABILITY"]
    records.append(
        _build_validated_claim(
            claim_id="CLM-S4-CONTRA-04-DESIGN-A-GATE34",
            claim_statement=(
                "CONTRADICTION-04: islet1_product_definitions_v0.8.0.json lists Gate 34 in pending_assay_gates "
                "on ISLET1_DESIGN_A_V080_REF, contradicting stage0_master_gate_topology_v0.9.1.json which "
                "scopes GATE-34 strictly to v090_candidate_extra_gates on ISLET1_DESIGN_A_V090_TBP_CANDIDATE."
                if c4["detected"]
                else (
                    "CONTRADICTION-04 resolved: islet1_product_definitions_v0.8.0.json and "
                    "stage0_master_gate_topology_v0.9.1.json agree on GATE-34 applicability for ISLET1_DESIGN_A_V080_REF."
                )
            ),
            display_prose=str(c4["details"]),
            evidence_type="exact_assertion",
            subject={
                "subject_type": "product_revision",
                "subject_id": "Reference:A:ISLET1_DESIGN_A_V080_REF",
                "product_id": "ISLET1_DESIGN_A_V080_REF",
                "product_revision": "v0.8.0_frozen_ref",
                "archival_non_interchangeable_ids": ["ISLET1_DESIGN_A_V090_TBP_CANDIDATE"],
            },
            context={
                "population_or_material": "Product definition vs Stage-0 gate topology applicability records for Design A",
                "assay_or_protocol": "Cross-file gate applicability equality check for GATE-34 on v0.8.0 vs v0.9.0",
                "horizon": "Live post-audit working tree",
                "denominator_definition": "1 disputed gate applicability pair (ISLET1_DESIGN_A_V080_REF x GATE-34)",
                "exclusions": [
                    "Specification-level revision applicability discrepancy only; leaves Design A frozen odds untouched.",
                ],
            },
            endpoint={"endpoint_id": "ENDPT-DESIGN-A-GATE34-APPLICABILITY-PARITY", "unit": "gate_bindings"},
            ownership={
                "owning_source": "data/protocols/stage0_master_gate_topology_v0.9.1.json",
                "decision_it_may_change": "Resolve whether Gate 34 belongs on ISLET1_DESIGN_A_V080_REF or strictly ISLET1_DESIGN_A_V090_TBP_CANDIDATE",
                "named_reviewer": "Independent Governance Topology Reviewer",
            },
            inputs={
                "raw_source_digests": {
                    "data/protocols/islet1_product_definitions_v0.8.0.json": digests[
                        "data/protocols/islet1_product_definitions_v0.8.0.json"
                    ],
                    "data/protocols/stage0_master_gate_topology_v0.9.1.json": digests[
                        "data/protocols/stage0_master_gate_topology_v0.9.1.json"
                    ],
                },
                "consumed_fields": dict(c4["observed_values"]),
                "units": {"gate_bindings": "bindings"},
                "coordinate_convention": "exact-product-revision-binding",
                "ordered_relationships": list(c4["surfaces"]),
                "multiplicity": 1,
                "reference_snapshots": {},
                "code_and_runtime": {"module": "build_stage4_evidence_ledger", "version": "1.0.0"},
                "configuration": {"strict_v080_vs_v090_separation": True},
                "model_and_stochastic_settings": {"deterministic": True},
            },
            assessment_spec={
                "rule_id": "CONTRADICTION-04-DESIGN-A-V080-REF-GATE34-APPLICABILITY",
                "rule_version": "1.0.0",
                "threshold_spec": {"gate34_allowed_on_v080_ref": False},
                "applicability_spec": {"arm": "A", "product_id": "ISLET1_DESIGN_A_V080_REF", "gate": "GATE-34"},
                "calibration_spec": {"type": "exact_deterministic"},
            },
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": "contradicts_spec" if c4["detected"] else "matches_spec",
                "freshness": "current",
                "authority": "requires_independent_iip_review",
            },
            provenance=_make_public_provenance(
                [
                    ("src:data/protocols/islet1_product_definitions_v0.8.0.json", "CC-BY-4.0"),
                    ("src:data/protocols/stage0_master_gate_topology_v0.9.1.json", "CC-BY-4.0"),
                ]
            ),
            evidence_payload={
                "payload_type": "exact_assertion",
                "assertion_kind": "specification_contradiction",
                "specification_ref": "data/protocols/stage0_master_gate_topology_v0.9.1.json#arm_applicability_matrix.A",
                "checked_object_count": 1,
                "matched_count": 0 if c4["detected"] else 1,
                "contradiction_count": 1 if c4["detected"] else 0,
                "expected_summary": {
                    "v080_ref_lists_gate34": False,
                    "gate34_v090_candidate_only": True,
                },
                "observed_summary": dict(c4["observed_values"]),
                "mismatched_items": ["ISLET1_DESIGN_A_V080_REF:GATE-34"] if c4["detected"] else [],
                "surfaces_compared": list(c4["surfaces"]),
                "biological_product_behavior_established": False,
                "release_authorizing": False,
            },
        )
    )

    # 2(e) CONTRADICTION-05: PUBLIC_PACKAGE_INCLUDED_PATHS omits .github/workflows/ci.yml
    c5 = contra_by_id["CONTRADICTION-05-ALLOWLIST-PRIVACY-GUARD-OMITS-CI-YML"]
    c5_missing_from_py = list(c5["observed_values"]["paths_in_manifest_omitted_from_py_constant"])
    c5_extra_in_py = list(c5["observed_values"].get("paths_in_py_constant_omitted_from_manifest") or [])
    c5_sym_diff = sorted(set(c5_missing_from_py) | set(c5_extra_in_py))
    c5_man_cnt = int(c5["observed_values"]["manifest_json_public_package_included_paths_count"])
    c5_py_cnt = int(c5["observed_values"]["generate_release_manifest_py_count"])
    c5_union_cnt = c5_man_cnt + len(c5_extra_in_py)
    c5_matched_cnt = c5_union_cnt - len(c5_sym_diff)
    records.append(
        _build_validated_claim(
            claim_id="CLM-S4-CONTRA-05-ALLOWLIST-CI-YML",
            claim_statement=(
                "CONTRADICTION-05: PUBLIC_PACKAGE_INCLUDED_PATHS in scripts/generate_release_manifest.py "
                f"lists {c5_py_cnt} paths (omitting {c5_missing_from_py}; extra={c5_extra_in_py}) vs "
                f"{c5_man_cnt} paths in manifest.json while tests/test_round3_supporting_boundaries.py passes "
                "the Python constant to verify_public_bundle_privacy_guard()."
                if c5["detected"]
                else (
                    f"CONTRADICTION-05 resolved: PUBLIC_PACKAGE_INCLUDED_PATHS in "
                    f"scripts/generate_release_manifest.py ({c5_py_cnt} paths) matches manifest.json "
                    f"({c5_man_cnt} paths) with 0 symmetric-difference paths."
                )
            ),
            display_prose=str(c5["details"]),
            evidence_type="exact_assertion",
            subject={
                "subject_type": "assembly",
                "subject_id": "OpenIslet:public_export_allowlist:PUBLIC_PACKAGE_INCLUDED_PATHS",
                "product_id": "public_package_export_contract",
                "product_revision": "post_audit_working_tree",
            },
            context={
                "population_or_material": "Public export allowlist in generate_release_manifest.py vs manifest.json",
                "assay_or_protocol": "AST-parsed Python allowlist vs JSON manifest public_package_included_paths set diff",
                "horizon": "Live post-audit working tree",
                "denominator_definition": (
                    f"{c5['observed_values']['manifest_json_public_package_included_paths_count']} manifest allowlist paths"
                ),
                "exclusions": [
                    "Release-contract privacy-guard coverage gap only; does not alter scientific data.",
                ],
            },
            endpoint={"endpoint_id": "ENDPT-PUBLIC-ALLOWLIST-PARITY", "unit": "allowlist_paths"},
            ownership={
                "owning_source": "scripts/generate_release_manifest.py",
                "decision_it_may_change": "Synchronize PUBLIC_PACKAGE_INCLUDED_PATHS and manifest.json before public export",
                "named_reviewer": "Independent Release & Privacy Guard Reviewer",
            },
            inputs={
                "raw_source_digests": {
                    "scripts/generate_release_manifest.py": digests["scripts/generate_release_manifest.py"],
                    "manifest.json": digests["manifest.json"],
                    "tests/test_round3_supporting_boundaries.py": digests[
                        "tests/test_round3_supporting_boundaries.py"
                    ],
                },
                "consumed_fields": dict(c5["observed_values"]),
                "units": {"allowlist_paths": "paths"},
                "coordinate_convention": "repo-relative-posix-path",
                "ordered_relationships": list(c5["surfaces"]),
                "multiplicity": int(c5["observed_values"]["manifest_json_public_package_included_paths_count"]),
                "reference_snapshots": {},
                "code_and_runtime": {"module": "build_stage4_evidence_ledger", "version": "1.0.0"},
                "configuration": {"ast_caller_scan": True},
                "model_and_stochastic_settings": {"deterministic": True},
            },
            assessment_spec={
                "rule_id": "CONTRADICTION-05-ALLOWLIST-PRIVACY-GUARD-OMITS-CI-YML",
                "rule_version": "1.0.0",
                "threshold_spec": {"max_symmetric_diff_paths": 0},
                "applicability_spec": {"scope": "public_export_privacy_guard"},
                "calibration_spec": {"type": "exact_deterministic"},
            },
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": "contradicts_spec" if c5["detected"] else "matches_spec",
                "freshness": "current",
                "authority": "requires_independent_iip_review",
            },
            provenance=_make_public_provenance(
                [
                    ("src:scripts/generate_release_manifest.py", "APACHE-2.0"),
                    ("src:manifest.json", "CC-BY-4.0"),
                    ("src:tests/test_round3_supporting_boundaries.py", "APACHE-2.0"),
                ]
            ),
            evidence_payload={
                "payload_type": "exact_assertion",
                "assertion_kind": "allowlist_contract_check",
                "specification_ref": "manifest.json#public_package_included_paths",
                "checked_object_count": c5_union_cnt,
                "matched_count": c5_matched_cnt,
                "contradiction_count": len(c5_sym_diff),
                "expected_summary": {
                    "py_constant_equals_manifest_allowlist": True,
                    "manifest_count": c5_man_cnt,
                },
                "observed_summary": dict(c5["observed_values"]),
                "mismatched_items": c5_sym_diff,
                "surfaces_compared": list(c5["surfaces"]),
                "biological_product_behavior_established": False,
                "release_authorizing": False,
            },
        )
    )

    # =========================================================================
    # ARCHETYPE 3: GOVERNED PRECAUTIONARY WARNINGS (`governance_rule` -> `warning`)
    # =========================================================================
    gy_schema_ver = str(graveyard.get("schema_version") or "0.6.0")
    warn_specs = [
        (
            "CLM-S4-WARN-GY037",
            "GY-037",
            "Gate:GATE-43:GY-037_CellGemma_Research_Warning",
            "gate",
            "GATE-43",
            ["Nintedanib", "Fingolimod", "WT_IL2", "Upadacitinib", "Pentoxifylline", "Sirolimus", "ICAM1_KO", "CD58_KO", "CD276_KO", "constitutive_NLRC5_KO"],
            "docs/GATE-43-CELLGEMMA-WARN-GUARDRAILS-AND-PILOTS-PROTOCOL.md",
            "Retain precautionary research WARN on 6 candidate coatings & 4 beta-cell genetic challengers until authenticated bench data revoke/narrow under GATE-43",
            "CellGemma provisional research warning (GY-037 / DEC-146): revocable precautionary WARN with zero scoring penalty; does NOT assert biological ground truth or permanent exclusion.",
        ),
        (
            "CLM-S4-WARN-GY042",
            "GY-042",
            "OpenTrack:Track2-v2:PGK1_300_Shared_Switch_Promoter",
            "design_family",
            "GATE-48",
            ["Open-S:D-Open-v2", "Open-N:O-Null-v2", "Open-C:X-Open-v2", "OSH1_Switch1", "OSH2_Switch2_C_Cterm", "OSH2_Switch2_D_Cterm_DEVDGGSP"],
            "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md",
            "Mandate paired per-clone Day-60 G48-02 silencing/correlation measurement before crediting independent dual-switch escape multiplication across PGK1_300",
            "Shared dual-switch promoter warning (GY-042 / DEC-162): OSH1_Switch1 and OSH2_Switch2 share byte-identical 300-bp PGK1_300 promoter (70.0% GC, 38 CpGs); revocable precautionary WARN.",
        ),
        (
            "CLM-S4-WARN-GY043",
            "GY-043",
            "OpenTrack:Open-N_and_Arm-Z-Open-EP:CloakFree_Innate_Warning",
            "design_family",
            "GATE-52",
            ["Open-N:O-Null-v2", "Arm-Z-Open-EP"],
            "docs/GATE-52-ONULL-INNATE-NK-MACROPHAGE-PROTOCOL.md",
            "Require empirical GATE-52 NK cytotoxicity & non-waivable macrophage phagocytosis testing on cloak-free B2M-/- CIITA-/- Open arms prior to H2 adoption",
            "Cloak-free class-I-null innate NK/macrophage warning (GY-043 / DEC-163): Open-N (O-Null-v2) and Arm-Z-Open-EP carry zero NK-inhibitory ligands; revocable precautionary WARN.",
        ),
        (
            "CLM-S4-WARN-GY044",
            "GY-044",
            "OpenTrack:Track2-v2:DualSwitch_Phospho_Escape_Warning",
            "design_family",
            "GATE-48",
            ["OSH1_Switch1:CASP8_S347", "OSH2_Switch2:CASP3_S150", "OSH2_Switch2:ESR1_S305", "Reference_iCasp9:CASP9_S183_S195_S196"],
            "scripts/verify_iip0082_posttranslational_switch_escape_and_phospho_panel.py",
            "Require 4-condition Stressed Switch Kill-Parity pilot + 8-checkpoint phospho-panel before assuming post-translational independence of dual caspase switches",
            "Dual-switch post-translational phospho-escape warning (GY-044 / DEC-164): OSH1_Switch1 (CASP8 S347) and OSH2_Switch2 (CASP3 S150, ESR1 S305) share candidate p38-MAPK phosphorylation motifs; revocable precautionary WARN.",
        ),
    ]

    for (
        cid,
        gy_id,
        subj_id,
        subj_type,
        expected_gate,
        affected,
        rev_ref,
        decision_change,
        prose,
    ) in warn_specs:
        entry = _find_offgrid_guardrail(graveyard, gy_id)
        sev = str(entry.get("severity_level") or "WARN")
        dec_id = str(entry.get("decision_id") or "")
        iip_id = str(entry.get("contribution_id") or "")
        guard_id = str(entry.get("guardrail_id") or "")
        gate_id = str(entry.get("gate_id") or expected_gate)
        status_str = str(entry.get("status") or "")
        is_revocable = "REVOCABLE" in status_str.upper()

        records.append(
            _build_validated_claim(
                claim_id=cid,
                claim_statement=(
                    f"Governance rule {gy_id} ({guard_id}, {dec_id} / {iip_id}, severity={sev}) is active "
                    f"in data/graveyard/idea_graveyard_v0.5.json (schema {gy_schema_ver}) and issues a "
                    f"precautionary warning under {gate_id}."
                ),
                display_prose=prose,
                evidence_type="governance_rule",
                subject={
                    "subject_type": subj_type,
                    "subject_id": subj_id,
                    "gate_id": gate_id,
                },
                context={
                    "population_or_material": "Governed Idea Graveyard off-grid precautionary rule",
                    "assay_or_protocol": f"Idea Graveyard v{gy_schema_ver} rule lookup ({gy_id})",
                    "horizon": "Active pre-wet-lab governance state",
                    "denominator_definition": f"1 active off-grid precautionary rule ({gy_id})",
                    "exclusions": [
                        "An exact match to a precautionary WARN rule remains 'warning' (never inflated to BLOCK).",
                        "Rule issuance does NOT establish that the underlying biological mechanism has been experimentally demonstrated in engineered SC-islets.",
                    ],
                },
                endpoint={"endpoint_id": f"ENDPT-GOV-RULE-{gy_id}", "unit": "governance_disposition"},
                ownership={
                    "owning_source": "data/graveyard/idea_graveyard_v0.5.json",
                    "decision_it_may_change": decision_change,
                    "named_reviewer": f"Independent IIP Reviewer ({gate_id} / {gy_id})",
                },
                inputs={
                    "raw_source_digests": {
                        "data/graveyard/idea_graveyard_v0.5.json": digests[
                            "data/graveyard/idea_graveyard_v0.5.json"
                        ],
                    },
                    "consumed_fields": {
                        "graveyard_card_id": gy_id,
                        "guardrail_id": guard_id,
                        "severity_level": sev,
                        "decision_id": dec_id,
                        "contribution_id": iip_id,
                        "gate_id": gate_id,
                        "status": status_str,
                    },
                    "units": {"scoring_penalty": "logit"},
                    "coordinate_convention": "graveyard-card-id",
                    "ordered_relationships": [gy_id, guard_id, dec_id, gate_id],
                    "multiplicity": 1,
                    "reference_snapshots": {},
                    "code_and_runtime": {"module": "build_stage4_evidence_ledger", "version": "1.0.0"},
                    "configuration": {"preserve_warn_without_inflation": True},
                    "model_and_stochastic_settings": {"deterministic": True},
                },
                assessment_spec={
                    "rule_id": gy_id,
                    "rule_version": gy_schema_ver,
                    "rule_severity": sev,
                    "rule_triggered": True,
                    "threshold_spec": {"scoring_penalty": 0.0},
                    "applicability_spec": {"gate_id": gate_id, "affected_subjects": affected},
                    "calibration_spec": {"type": "governed_precautionary_warn"},
                },
                state={
                    "applicability": "required_applicable",
                    "execution": "completed",
                    "finding": "warning",
                    "freshness": "current",
                    "authority": "requires_stage0_wetlab",
                },
                provenance=_make_public_provenance(
                    [("src:data/graveyard/idea_graveyard_v0.5.json", "CC-BY-4.0")]
                ),
                evidence_payload={
                    "payload_type": "governance_rule",
                    "rule_id": gy_id,
                    "rule_version": gy_schema_ver,
                    "rule_family": "graveyard_offgrid",
                    "rule_severity": sev,
                    "decision_id": dec_id,
                    "gate_id": gate_id,
                    "rule_triggered": True,
                    "revocable": is_revocable,
                    "clearable_by_public_label": False,
                    "mechanism_experimentally_demonstrated": False,
                    "release_authorizing": False,
                    "guardrail_id": guard_id,
                    "source_iip": iip_id,
                    "recorded_condition": status_str,
                    "revocation_criteria_ref": rev_ref,
                    "affected_subjects": affected,
                },
            )
        )

    # =========================================================================
    # ARCHETYPE 4: FAILED BENCHMARK HISTORY (`empirical_observation` -> `contradicts_spec`)
    # =========================================================================
    t1_obs = cg_audit["track1_observed"]
    t2_obs = cg_audit["track2_observed"]
    cap_obs = cg_audit["generation_cap_truncation"]
    dev_obs = cg_audit["sampling_protocol_deviation"]
    cg_stop_fired = bool(cg_audit["stop_rule_fired"])

    records.append(
        _build_validated_claim(
            claim_id="CLM-S4-EMP-CELLGEMMA-STEP0",
            claim_statement=(
                "CellGemma-e4b Step-0 preregistered islet benchmark (data/extracted/cellgemma_islet_v0_1_receipt.json) "
                f"FAILED both preregistered tracks: Track 1 r={t1_obs['d20276_beta_cm_r']} (D20276 beta CM) and "
                f"{t1_obs['flex_6cond_beta_r']} (6-cond Flex beta) < {cg_audit['track1_required']['r_min']} required; "
                f"Track 2 8-target RQC aggregate r={t2_obs['rqc_8target_r']} < {cg_audit['track2_required']['r_min']} "
                f"required; executed {dev_obs['executed']} vs planned {dev_obs['planned']}; "
                f"{cap_obs['step0_cap_hits']}/{cap_obs['step0_total_runs']} Step-0 runs hit "
                f"the {cap_obs['step0_token_cap']}-token generation cap. GATE-43 hard stop retained; CellGemma "
                "column withheld from /checks v1."
                if cg_stop_fired
                else (
                    "CellGemma-e4b Step-0 preregistered islet benchmark receipt evaluated with stop_rule_fired=False "
                    f"(Track 1 r={t1_obs['d20276_beta_cm_r']}/{t1_obs['flex_6cond_beta_r']}; Track 2 r={t2_obs['rqc_8target_r']})."
                )
            ),
            display_prose=(
                "Failed benchmark history: CellGemma-e4b missed both preregistered GATE-43 G1 tracks "
                f"(Track 1: {t1_obs['d20276_beta_cm_r']}/{round(t1_obs['flex_6cond_beta_r'], 4)} < {cg_audit['track1_required']['r_min']}; "
                f"Track 2: {t2_obs['rqc_8target_r']} < {cg_audit['track2_required']['r_min']}) with {dev_obs['executed']} vs "
                f"{dev_obs['planned']} sampling deviation and {cap_obs['step0_cap_hits']}/{cap_obs['step0_total_runs']} "
                "cap hits. Column cut from v1."
                if cg_stop_fired
                else "CellGemma-e4b Step-0 benchmark receipt stop rule did not fire."
            ),
            evidence_type="empirical_observation",
            subject={
                "subject_type": "study_cohort",
                "subject_id": "Benchmark:CellGemma-e4b:Step0_Islet_v0.1",
                "product_id": "google/cellgemma-e4b",
                "product_revision": str(cg_audit["model_commit_sha"]),
                "cohort_id": "Step0_Track1_D20276_Flex6_and_Track2_RQC8",
                "gate_id": "GATE-43",
            },
            context={
                "population_or_material": "Primary human islet & EndoC-betaH1 perturbation benchmark datasets (Track 1 D20276 + 6-cond Flex; Track 2 8-target RQC)",
                "species": "Homo sapiens",
                "assay_or_protocol": "GATE-43 Step-0 preregistered CellGemma-e4b evaluation receipt",
                "horizon": "Static single-step perturbation evaluation",
                "denominator_definition": (
                    f"Track 1: 1 D20276 beta CM + {t1_obs['flex_6cond_beta_count']} Flex beta conditions; "
                    f"Track 2: {t2_obs['rqc_target_count']} RQC CRISPRi targets; {cap_obs['step0_total_runs']} Step-0 runs"
                ),
                "units": "Pearson r & normalized recovery fraction",
                "exclusions": [
                    "Protocol deviation (3x1 vs planned 5x3) and 142/147 generation cap truncation prevent settling performance on every possible task.",
                    "Withholding the /checks v1 CellGemma column does NOT alter live odds (+0.00 pp) or revoke GATE-43 / GY-037.",
                ],
            },
            endpoint={
                "endpoint_id": "ENDPT-GATE43-STEP0-BENCHMARK",
                "metric_name": "track1_and_track2_pearson_r_and_norm_recovery",
                "unit": "correlation_r_and_fraction",
            },
            ownership={
                "owning_source": "data/extracted/cellgemma_islet_v0_1_receipt.json",
                "decision_it_may_change": "Withhold CellGemma column from /checks v1 and enforce separate re-entry benchmark criteria",
                "named_reviewer": "Independent Benchmark & GATE-43 Reviewer",
            },
            inputs={
                "raw_source_digests": {
                    "data/extracted/cellgemma_islet_v0_1_receipt.json": digests[
                        "data/extracted/cellgemma_islet_v0_1_receipt.json"
                    ],
                    "docs/GATE-43-CELLGEMMA-WARN-GUARDRAILS-AND-PILOTS-PROTOCOL.md": digests[
                        "docs/GATE-43-CELLGEMMA-WARN-GUARDRAILS-AND-PILOTS-PROTOCOL.md"
                    ],
                },
                "consumed_fields": {
                    "track1_observed": t1_obs,
                    "track2_observed": t2_obs,
                    "generation_cap_truncation": cap_obs,
                    "sampling_protocol_deviation": dev_obs,
                    "model_commit_sha": cg_audit["model_commit_sha"],
                },
                "units": {"correlation": "pearson_r", "cap_hits": "runs"},
                "coordinate_convention": "preregistered-gate43-g1-metrics",
                "ordered_relationships": ["Track1_D20276_Beta_CM", "Track1_Flex_6cond_Beta", "Track2_RQC_8target"],
                "multiplicity": int(cap_obs["step0_total_runs"]),
                "reference_snapshots": {},
                "code_and_runtime": {"module": "build_stage4_evidence_ledger", "version": "1.0.0"},
                "configuration": {"recompute_from_structured_receipt": True},
                "model_and_stochastic_settings": {"executed_sampling": dev_obs["executed"]},
            },
            assessment_spec={
                "rule_id": "GATE-43-STEP0-PREREGISTERED-STOP-RULE",
                "rule_version": "0.1",
                "threshold_spec": {
                    "track1_r_min": cg_audit["track1_required"]["r_min"],
                    "track1_norm_recovery_min": cg_audit["track1_required"]["norm_recovery_min"],
                    "track2_r_min": cg_audit["track2_required"]["r_min"],
                    "track2_norm_recovery_min": cg_audit["track2_required"]["norm_recovery_min"],
                },
                "applicability_spec": {"gate_id": "GATE-43", "model_id": cg_audit["model_id"]},
                "calibration_spec": {"type": "preregistered_necessary_conditions"},
            },
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": "contradicts_spec" if cg_stop_fired else "matches_spec",
                "freshness": "current",
                "authority": "requires_independent_iip_review",
            },
            provenance=_make_public_provenance(
                [
                    ("src:data/extracted/cellgemma_islet_v0_1_receipt.json", "CC-BY-4.0"),
                    ("src:docs/GATE-43-CELLGEMMA-WARN-GUARDRAILS-AND-PILOTS-PROTOCOL.md", "CC-BY-4.0"),
                ]
            ),
            evidence_payload={
                "payload_type": "empirical_observation",
                "observation_kind": "benchmark_receipt",
                "population_or_material": "Human islet D20276 CM, 10x Flex 6-cond beta, and EndoC-betaH1 8-target CRISPRi RQC datasets",
                "unit": "Pearson r and normalized recovery fraction",
                "time_window": "Step-0 static single-perturbation evaluation receipt (v0.1)",
                "denominator_definition": (
                    f"Track 1: D20276 beta CM + {t1_obs['flex_6cond_beta_count']} Flex beta conditions; "
                    f"Track 2: {t2_obs['rqc_target_count']} RQC targets; {cap_obs['step0_total_runs']} Step-0 runs"
                ),
                "observed_metrics": {
                    "track1_d20276_beta_cm_r": t1_obs["d20276_beta_cm_r"],
                    "track1_d20276_beta_cm_norm_recovery": t1_obs["d20276_beta_cm_norm_recovery"],
                    "track1_flex_6cond_beta_r": t1_obs["flex_6cond_beta_r"],
                    "track1_flex_6cond_beta_norm_recovery": t1_obs["flex_6cond_beta_norm_recovery"],
                    "track2_rqc_8target_r": t2_obs["rqc_8target_r"],
                    "track2_rqc_8target_norm_recovery": t2_obs["rqc_8target_norm_recovery"],
                    "step0_cap_hits": cap_obs["step0_cap_hits"],
                    "step0_total_runs": cap_obs["step0_total_runs"],
                    "phase1_cap_hits": cap_obs["phase1_cap_hits"],
                    "phase1_retained_runs": cap_obs["phase1_retained_runs"],
                },
                "synthetic_fixture": False,
                "protocol_deviations": [
                    f"Sampling deviation: executed {dev_obs['executed']} vs planned {dev_obs['planned']}."
                ],
                "censoring_or_truncation_notes": [
                    f"Step-0 generation truncation: {cap_obs['step0_cap_hits']}/{cap_obs['step0_total_runs']} runs reached {cap_obs['step0_token_cap']}-token cap.",
                    f"Phase-1 generation truncation: {cap_obs['phase1_cap_hits']}/{cap_obs['phase1_retained_runs']} retained runs reached {cap_obs['phase1_token_cap']}-token cap.",
                ],
                "preregistered_thresholds": {
                    "track1": dict(cg_audit["track1_required"]),
                    "track2": dict(cg_audit["track2_required"]),
                },
                "stop_rule_fired": cg_stop_fired,
                "column_withheld_from_v1": cg_stop_fired,
                "model_uncalibrated_or_failed_benchmark": cg_stop_fired,
                "source_receipt_path": "data/extracted/cellgemma_islet_v0_1_receipt.json",
                "source_receipt_sha256": digests["data/extracted/cellgemma_islet_v0_1_receipt.json"],
                "cross_product_transfer_established": False,
                "causal_mechanism_proven": False,
                "release_authorizing": False,
            },
        )
    )

    # =========================================================================
    # ARCHETYPE 5: ARCHIVED PRIOR PRIVATE SIMULATION STATUS (`exploratory_prediction`)
    # =========================================================================
    ws5a_ast = _ast_verify_ws5a_none_call(wave_ver_text)
    ws5a_public_none = bool(ws5a_ast["all_calls_pass_none_literals"])
    ws5a_md_scope_live = _extract_iip74_openmm_md_scope(iip74_text)
    engines_confirmed = [
        eng
        for eng in ("Boltz-2 v2.2.1", "OpenFold3-patched", "Protenix-v1", "OpenMM")
        if eng in iip74_text
    ]
    sw2_locks = ws3.get("openswitch2_structural_locks", {})
    reported_locks_summary = {
        k: {
            "aa_sha256": v.get("aa_sha256"),
            "length_aa": v.get("length_aa"),
            "length_bp": v.get("length_bp"),
        }
        for k, v in sorted(sw2_locks.items())
        if isinstance(v, Mapping)
    }

    records.append(
        _build_validated_claim(
            claim_id="CLM-S4-EXPL-IIP0074-WS5A",
            claim_statement=(
                "IIP-0074 WS5A OpenSwitch-2 structural predictions (Boltz-2 v2.2.1, OpenFold3-patched, "
                "Protenix-v1 homodimers for Switch2_C_Cterm and Switch2_D_Cterm_DEVDGGSP) and separate "
                f"{ws5a_md_scope_live} Archived strictly as 'reported, raw private run unverified here' "
                f"(AST-verified run_gate_w6 ws5a_results=None & ws5a_manifest=None: {ws5a_public_none} in "
                "scripts/verify_iip0073_0076_wave.py), with zero biological clearance."
            ),
            display_prose=(
                "Archived prior simulation status: reported, raw private run unverified here. Public "
                f"verifier scripts/verify_iip0073_0076_wave.py AST-confirmed ws5a_results=None={ws5a_public_none} "
                "and checks only AA sequence locks; establishes zero functional switching or biological clearance."
            ),
            evidence_type="exploratory_prediction",
            subject={
                "subject_type": "component",
                "subject_id": "OpenSwitch-2:Switch2_C_Cterm_and_Switch2_D_Cterm_DEVDGGSP",
                "product_id": "OpenSwitch-2",
                "product_revision": "IIP-0074_WS5A_archived",
                "gate_id": "GATE-48",
            },
            context={
                "population_or_material": "In-silico structure predictions & 5.0 ns apo monomer MD trajectory (not physical protein assay)",
                "assay_or_protocol": "IIP-0074 WS5A multi-engine folding & apo-C monomer OpenMM MD archival note",
                "horizon": "Archived pre-v1 GPU runs (0 GPU spend in /checks v1)",
                "denominator_definition": "2 reported OpenSwitch-2 co-lead constructs (Switch2_C_Cterm, Switch2_D_Cterm_DEVDGGSP)",
                "exclusions": [
                    "Raw GPU outputs and WS5A manifest are NOT verified by public verify_iip0073_0076_wave.py (ws5a_results=None).",
                    "OpenMM MD covered 5.0 ns apo Switch2_C_Cterm monomer ONLY (no 4-OHT-bound homodimer MD).",
                    "Boltz-2 affinity is outside scope for protein-protein / dimer switching; zero biological or functional clearance granted.",
                ],
            },
            endpoint={"endpoint_id": "ENDPT-IIP0074-WS5A-ARCHIVAL-STATUS", "unit": "verification_status"},
            ownership={
                "owning_source": "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md",
                "decision_it_may_change": "Prevent structure-only or unverified private predictions from granting GATE-48 clearance in /checks v1",
                "named_reviewer": "Independent Structural & GATE-48 Reviewer",
            },
            inputs={
                "raw_source_digests": {
                    "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md": digests[
                        "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md"
                    ],
                    "scripts/verify_iip0073_0076_wave.py": digests["scripts/verify_iip0073_0076_wave.py"],
                    "data/extracted/ws3_public_section9p1_metadata.json": digests[
                        "data/extracted/ws3_public_section9p1_metadata.json"
                    ],
                },
                "consumed_fields": {
                    "public_verifier_passes_ws5a_none": ws5a_public_none,
                    "ws5a_ast_call_audit": ws5a_ast,
                    "engines_confirmed_in_iip0074": engines_confirmed,
                    "reported_construct_locks": reported_locks_summary,
                    "reported_openmm_md_scope": ws5a_md_scope_live,
                },
                "units": {"md_duration": "ns"},
                "coordinate_convention": "aa-sequence-sha256-lock",
                "ordered_relationships": sorted(reported_locks_summary.keys()),
                "multiplicity": max(len(reported_locks_summary), 1),
                "reference_snapshots": {},
                "code_and_runtime": {"module": "build_stage4_evidence_ledger", "version": "1.0.0"},
                "configuration": {"raw_private_archive_accessed": False, "gpu_spend_usd": 0.0},
                "model_and_stochastic_settings": {"deterministic_audit_of_archived_status": True},
            },
            assessment_spec={
                "rule_id": "ASTRA-S2-4-ARCHIVE-PRIOR-STRUCTURAL-NO-CLEARANCE",
                "rule_version": "1.0.0",
                "threshold_spec": {"requires_public_raw_verification_for_completion": True},
                "applicability_spec": {"constructs": ["Switch2_C_Cterm", "Switch2_D_Cterm_DEVDGGSP"]},
                "calibration_spec": {"type": "uncalibrated_exploratory_archived"},
            },
            state={
                "applicability": "optional_applicable",
                "execution": "unassessable",
                "finding": "unresolved",
                "freshness": "current",
                "authority": "non_authorizing_record",
            },
            provenance=_make_public_provenance(
                [
                    ("src:docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md", "CC-BY-4.0"),
                    ("src:scripts/verify_iip0073_0076_wave.py", "APACHE-2.0"),
                    ("src:data/extracted/ws3_public_section9p1_metadata.json", "CC-BY-4.0"),
                ]
            ),
            evidence_payload={
                "payload_type": "exploratory_prediction",
                "prediction_engine_ids": engines_confirmed,
                "reported_scope": (
                    "Reported, raw private run unverified here: Boltz-2 v2.2.1 / OpenFold3-patched / "
                    "Protenix-v1 homodimer co-folds (Switch2_C_Cterm, Switch2_D_Cterm_DEVDGGSP) plus "
                    "separate 5.0 ns apo Switch2_C_Cterm monomer OpenMM MD ONLY."
                ),
                "raw_run_verified_here": False,
                "verification_status": "reported_raw_unverified_here",
                "biological_clearance_granted": False,
                "silence_reduces_risk": False,
                "model_out_of_scope": True,
                "model_uncalibrated_or_failed_benchmark": True,
                "release_authorizing": False,
                "public_verifier_path": "scripts/verify_iip0073_0076_wave.py",
                "public_verifier_passes_raw_results_none": ws5a_public_none,
                "reported_constructs": ["Switch2_C_Cterm", "Switch2_D_Cterm_DEVDGGSP"],
                "reported_construct_locks": reported_locks_summary,
                "reported_md_scope": ws5a_md_scope_live,
                "source_doc": "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md",
            },
        )
    )

    # =========================================================================
    # ARCHETYPE 6: UNRESOLVED HOLDS (`governance_rule` -> `hold`)
    # =========================================================================
    topo_schema_ver = str(topology.get("schema_version") or "stage0_master_gate_topology_v0.9.1")

    openc_reg = next(
        e for e in registry["design_catalog"]["open_track"]["core_public_families"] if e["canonical_id"] == "Open-C"
    )
    ws6_dev_status = str(registry["design_catalog"]["open_track"].get("ws6_aggregate_device_status") or "")

    g49_us_held_confirmed = (
        "US_HELD_US10975393B2_US11827900B2" in iip74_text
        and "US_HELD_US10975393B2_US11827900B2" in iip75_text
    )
    g48_tokens_present = all(
        tok in iip74_text
        for tok in (
            "HOLD_R4_ALLO_AWAITING_PATENT_CLEAN_SMALL_MOLECULE_2ND_SWITCH",
            "HELD_PENDING_SEPARATELY_ATTRIBUTABLE_SECOND_AND_DUAL_TRIGGER_EVALUATOR_PATH",
            "G48-01",
            "G48-09",
        )
    )
    g47_tokens_present = ("G47-02" in iip73_text) and ("G47-05" in iip73_text) and ("G47_02" in ws6_dev_status)
    g52_req_arms = sorted(
        arm_id
        for arm_id, arm_rec in arm_matrix.items()
        if "GATE-52" in arm_rec.get("required_base_gates", [])
    )

    hold_specs = [
        (
            "CLM-S4-HOLD-GATE46-OPENC",
            "HOLD-OPENC-KYOTO-CIRA-GATE46",
            "GATE-46",
            "legal_fto_hold",
            "requires_legal_counsel_gate46",
            {
                "subject_type": "product_revision",
                "subject_id": "Open-C:X-Open-v2",
                "product_id": "X-Open-v2",
                "product_revision": "track2_v2",
                "track2_v2_arm_id": "X-Open-v2",
                "gate_id": "GATE-46",
                "archival_non_interchangeable_ids": ["ISLET1_OPEN_XOPEN_V1"],
            },
            str(openc_reg.get("licence_status") or ""),
            "data/protocols/blueprint_spec_registry.json",
            [
                ("src:data/protocols/blueprint_spec_registry.json", "CC-BY-4.0"),
                ("src:docs/GATE-46-FTO-OPEN-TRACK-CLEARANCE-PROTOCOL.md", "CC-BY-4.0"),
            ],
            {
                "data/protocols/blueprint_spec_registry.json": reg_sha,
                "docs/GATE-46-FTO-OPEN-TRACK-CLEARANCE-PROTOCOL.md": digests[
                    "docs/GATE-46-FTO-OPEN-TRACK-CLEARANCE-PROTOCOL.md"
                ],
            },
            ["Open-C:X-Open-v2"],
            "Commercial/clinical progression of Open-C (X-Open-v2) requires executed Kyoto/CiRA licence & written GATE-46 counsel clearance",
            "Patent Counsel & Independent GATE-46 Reviewer",
            True,
        ),
        (
            "CLM-S4-HOLD-GATE49-OPENFOKI",
            "US_HELD_US10975393B2_US11827900B2",
            "GATE-49",
            "legal_fto_hold",
            "requires_legal_counsel_gate46",
            {
                "subject_type": "component",
                "subject_id": "Editor:OpenFokI-Het-v2_and_Het-v3",
                "product_id": "OpenFokI-Het-v2",
                "product_revision": "IIP-0075",
                "gate_id": "GATE-49",
            },
            (
                "OpenFokI-Het-v2/Het-v3 strictly US_HELD_US10975393B2_US11827900B2 (OpenFokI-Het-v1 is "
                "provisional US+global primary with 0.00 pp pre-lab lift); PCV ZFP attenuation hard-banned "
                "and G49-03/G49-04 Stage-0 wet-lab qualification held."
            ),
            "docs/IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md",
            [
                ("src:docs/IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md", "CC-BY-4.0"),
                ("src:docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md", "CC-BY-4.0"),
                ("src:data/protocols/stage0_master_gate_topology_v0.9.1.json", "CC-BY-4.0"),
            ],
            {
                "docs/IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md": digests[
                    "docs/IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md"
                ],
                "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md": digests[
                    "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md"
                ],
                "data/protocols/stage0_master_gate_topology_v0.9.1.json": digests[
                    "data/protocols/stage0_master_gate_topology_v0.9.1.json"
                ],
            },
            ["OpenFokI-Het-v2", "OpenFokI-Het-v3", "G49-03", "G49-04"],
            "US deployment of OpenFokI-Het-v2/Het-v3 blocked pending patent expiry/licence/written GATE-46 counsel clearance; Stage-0 G49-03/G49-04 wet-lab qualification required",
            "Patent Counsel & Independent GATE-49 Reviewer",
            g49_us_held_confirmed,
        ),
        (
            "CLM-S4-HOLD-GATE47-4AOPENV3",
            "HOLD-WS6-4A-OPENV3-GATE47",
            "GATE-47",
            "stage0_gate_hold",
            "requires_stage0_wetlab",
            {
                "subject_type": "route",
                "subject_id": "Route:4A-OpenV3",
                "product_id": "4A-OpenV3",
                "product_revision": "IIP-0073_WIN_A-PosG",
                "route_id": "4A-OpenV3",
                "gate_id": "GATE-47",
            },
            ws6_dev_status,
            "docs/IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md",
            [
                ("src:docs/IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md", "CC-BY-4.0"),
                ("src:data/protocols/blueprint_spec_registry.json", "CC-BY-4.0"),
                ("src:data/protocols/stage0_master_gate_topology_v0.9.1.json", "CC-BY-4.0"),
            ],
            {
                "docs/IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md": digests[
                    "docs/IIP_0073_TRACK2_V2_4A_OPENV3_ACTIVE_O2_AND_2026_FTO.md"
                ],
                "data/protocols/blueprint_spec_registry.json": reg_sha,
                "data/protocols/stage0_master_gate_topology_v0.9.1.json": digests[
                    "data/protocols/stage0_master_gate_topology_v0.9.1.json"
                ],
            },
            ["4A-OpenV3", "G47-02", "G47-05"],
            "4A-OpenV3 candidate lead cannot advance until empirical G47-02 perifusion & G47-05 pressure/aviation envelope qualification pass",
            "Independent Device & GATE-47 Reviewer",
            g47_tokens_present,
        ),
        (
            "CLM-S4-HOLD-GATE48-OPENSWITCH2",
            "HOLD-GATE48-OPENSWITCH2-G48-01-TO-09",
            "GATE-48",
            "stage0_gate_hold",
            "requires_stage0_wetlab",
            {
                "subject_type": "component",
                "subject_id": "Component:OpenSwitch-2:G48-01..09",
                "product_id": "OpenSwitch-2",
                "product_revision": "IIP-0074_track2_v2",
                "gate_id": "GATE-48",
            },
            (
                "OpenSwitch-2 & OSH-1/OSH-2 PD4 AAV6 4-allele banks held pending empirical same-bank "
                "G48-01..09 qualification (including HOLD_R4_ALLO_AWAITING_PATENT_CLEAN_SMALL_MOLECULE_2ND_SWITCH "
                "and HELD_PENDING_SEPARATELY_ATTRIBUTABLE_SECOND_AND_DUAL_TRIGGER_EVALUATOR_PATH)."
            ),
            "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md",
            [
                ("src:docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md", "CC-BY-4.0"),
                ("src:data/protocols/stage0_master_gate_topology_v0.9.1.json", "CC-BY-4.0"),
            ],
            {
                "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md": digests[
                    "docs/IIP_0074_TRACK2_V2_OSH12_PD4_AAV6_AND_OPENSWITCH2.md"
                ],
                "data/protocols/stage0_master_gate_topology_v0.9.1.json": digests[
                    "data/protocols/stage0_master_gate_topology_v0.9.1.json"
                ],
            },
            ["OpenSwitch-2", "OSH1_Switch1", "Open-S:D-Open-v2", "Open-N:O-Null-v2", "Open-C:X-Open-v2"],
            "Release of Track 2 v2 banks and unretrievable allogeneic R4-Open held until G48-01..09 same-bank empirical qualification passes",
            "Independent Safety-Switch & GATE-48 Reviewer",
            g48_tokens_present,
        ),
        (
            "CLM-S4-HOLD-GATE52-OPENN",
            "HOLD-GATE52-OPENN-ARMZ-INNATE-NK-MACROPHAGE",
            "GATE-52",
            "stage0_gate_hold",
            "requires_stage0_wetlab",
            {
                "subject_type": "design_family",
                "subject_id": "OpenTrack:Open-N_and_Arm-Z-Open-EP:GATE-52",
                "product_id": "O-Null-v2",
                "product_revision": "IIP-0081_DEC-163",
                "track2_v2_arm_id": "O-Null-v2",
                "gate_id": "GATE-52",
            },
            (
                f"GATE-52 (GATE-46-ONULL) is a mandatory required_base_gate on {g52_req_arms} requiring "
                "primary human NK cytotoxicity (n >= 6 CMV-serotyped donors, resting + IFN-gamma, mean <= 15%, "
                "u95 <= 20%) AND strictly non-waivable macrophage phagocytosis (n >= 3 donors, mean <= 10%, u95 <= 15%)."
            ),
            "docs/GATE-52-ONULL-INNATE-NK-MACROPHAGE-PROTOCOL.md",
            [
                ("src:docs/GATE-52-ONULL-INNATE-NK-MACROPHAGE-PROTOCOL.md", "CC-BY-4.0"),
                ("src:data/protocols/stage0_master_gate_topology_v0.9.1.json", "CC-BY-4.0"),
            ],
            {
                "docs/GATE-52-ONULL-INNATE-NK-MACROPHAGE-PROTOCOL.md": digests[
                    "docs/GATE-52-ONULL-INNATE-NK-MACROPHAGE-PROTOCOL.md"
                ],
                "data/protocols/stage0_master_gate_topology_v0.9.1.json": digests[
                    "data/protocols/stage0_master_gate_topology_v0.9.1.json"
                ],
            },
            g52_req_arms,
            "Cloak-free Open-N (O-Null-v2) and Arm-Z-Open-EP remain held pending physical GATE-52 primary human NK and macrophage clearance",
            "Independent Innate Immunology & GATE-52 Reviewer",
            ("Open-N" in g52_req_arms and "Arm-Z-Open-EP" in g52_req_arms and "phagocytosis_nonwaivable" in g52_text),
        ),
    ]

    stage1_hold_ids: Optional[Set[str]] = (
        {str(h.get("hold_id")) for h in (stage1.get("open_holds") or []) if isinstance(h, Mapping)}
        if stage1 is not None
        else None
    )

    for (
        cid,
        hold_id,
        gate_id,
        rule_fam,
        auth_state,
        subj,
        cond_str,
        owning_src,
        prov_srcs,
        raw_digs,
        aff_subjs,
        dec_change,
        reviewer,
        confirmed,
    ) in hold_specs:
        if not confirmed:
            raise RuntimeError(f"Expected live hold condition for {cid} ({hold_id}) could not be verified on disk.")
        if stage1_hold_ids is not None and hold_id not in stage1_hold_ids:
            raise RuntimeError(
                f"Stage 4 hold {cid} references hold_id={hold_id!r} which is missing from stage1.open_holds (ASTRA-R01-21)!"
            )
        g_info = gate_map[gate_id]
        dec_id = str(g_info.get("decision_id") or "")
        src_iip = str(g_info.get("source_iip") or "")
        sub_gates = [str(s) for s in (g_info.get("sub_gates") or [])]

        records.append(
            _build_validated_claim(
                claim_id=cid,
                claim_statement=(
                    f"Unresolved hold {hold_id} under {gate_id} ({src_iip} / {dec_id}) remains OPEN: {cond_str}"
                ),
                display_prose=f"OPEN HOLD ({gate_id}): {cond_str}",
                evidence_type="governance_rule",
                subject=subj,
                context={
                    "population_or_material": f"Governed {gate_id} Stage-0 / legal release gate hold",
                    "assay_or_protocol": f"Live inspection of {owning_src} and stage0_master_gate_topology_v0.9.1.json",
                    "horizon": "Unresolved pre-qualification hold (cannot be cleared by rerun or public label)",
                    "denominator_definition": f"1 open mandatory hold ({hold_id})",
                    "exclusions": [
                        "Public-family labels, software self-tests, or reruns CANNOT discharge this hold without an explicit LinkedDisposition backed by required legal or wet-lab evidence.",
                    ],
                },
                endpoint={"endpoint_id": f"ENDPT-HOLD-{gate_id}", "unit": "gate_hold_status"},
                ownership={
                    "owning_source": owning_src,
                    "decision_it_may_change": dec_change,
                    "named_reviewer": reviewer,
                },
                inputs={
                    "raw_source_digests": raw_digs,
                    "consumed_fields": {
                        "hold_id": hold_id,
                        "gate_id": gate_id,
                        "decision_id": dec_id,
                        "source_iip": src_iip,
                        "sub_gates": sub_gates,
                        "confirmed_present_on_disk": confirmed,
                    },
                    "units": {"holds": "count"},
                    "coordinate_convention": "gate-and-hold-id",
                    "ordered_relationships": [gate_id, hold_id, dec_id],
                    "multiplicity": 1,
                    "reference_snapshots": {},
                    "code_and_runtime": {"module": "build_stage4_evidence_ledger", "version": "1.0.0"},
                    "configuration": {"clearable_by_public_label": False},
                    "model_and_stochastic_settings": {"deterministic": True},
                },
                assessment_spec={
                    "rule_id": gate_id,
                    "rule_version": topo_schema_ver,
                    "rule_severity": "HOLD",
                    "rule_triggered": True,
                    "threshold_spec": {"explicit_disposition_required": True},
                    "applicability_spec": {"gate_id": gate_id, "affected_subjects": aff_subjs},
                    "calibration_spec": {"type": "mandatory_gate_hold"},
                },
                state={
                    "applicability": "required_applicable",
                    "execution": "completed",
                    "finding": "hold",
                    "freshness": "current",
                    "authority": auth_state,
                },
                provenance=_make_public_provenance(prov_srcs),
                evidence_payload={
                    "payload_type": "governance_rule",
                    "rule_id": gate_id,
                    "rule_version": topo_schema_ver,
                    "rule_family": rule_fam,
                    "rule_severity": "HOLD",
                    "decision_id": dec_id,
                    "gate_id": gate_id,
                    "rule_triggered": True,
                    "revocable": False,
                    "clearable_by_public_label": False,
                    "mechanism_experimentally_demonstrated": False,
                    "release_authorizing": False,
                    "hold_id": hold_id,
                    "source_iip": src_iip,
                    "recorded_condition": cond_str,
                    "affected_subjects": aff_subjs,
                    "sub_gates": sub_gates,
                },
            )
        )

    # =========================================================================
    # ARCHETYPE 7: LIVE $0-GPU RUNS OF ALL 4 P0 CONSISTENCY CHECKS
    # =========================================================================

    # P0-1(a): Whole-product consistency rejecting Open-S archival v1 mixed with active D-Open-v2
    opens_topo = arm_matrix["Open-S"]
    opens_v1_id = str(opens_topo["iip0069_v1_archival_product_id_not_interchangeable_with_v2"])
    opens_v2_id = str(opens_topo["product_id"])
    p0_1a = cs.check_p0_whole_product_consistency(
        "CLM-S4-P0-1A-OPENS-V1-VS-V2",
        [
            {
                "product_id": opens_v1_id,
                "product_revision": "iip0069_v1_archival",
                "route_id": "R4-Open",
                "assembly_id": "Open-S_v1_archival",
                "evidence_population_id": "POP-AUTOLOGOUS-HIPSC",
                "declared_components": [opens_v1_id],
                "component_hash_valid": True,
            },
            {
                "product_id": opens_v2_id,
                "product_revision": "track2_v2",
                "route_id": "R4-Open",
                "assembly_id": "Open-S_v2_4allele",
                "evidence_population_id": "POP-AUTOLOGOUS-HIPSC",
                "declared_components": [opens_v2_id, "OSH1_Switch1", "OSH2_Switch2_C_Cterm"],
                "component_hash_valid": True,
            },
        ],
    )
    p0_1a_bind = cs.validate_subject_binding(
        {
            "subject_type": "product_revision",
            "subject_id": f"Open-S:{opens_v1_id}",
            "product_id": opens_v1_id,
            "product_revision": "iip0069_v1_archival",
            "track2_v2_arm_id": None,
        },
        {
            "subject_type": "product_revision",
            "subject_id": f"Open-S:{opens_v2_id}",
            "product_id": opens_v2_id,
            "product_revision": "track2_v2",
            "track2_v2_arm_id": opens_v2_id,
            "archival_non_interchangeable_ids": [opens_v1_id],
        },
    )
    records.append(
        _build_validated_claim(
            claim_id="CLM-S4-P0-1A-OPENS-V1-VS-V2",
            claim_statement=(
                f"P0-1 whole-product consistency check REJECTS combining archival {opens_v1_id} with active "
                f"{opens_v2_id} on Open-S even when constituent component hashes match (conflicts="
                f"{p0_1a['conflicts']}; subject binding refused={not p0_1a_bind['valid_binding']})."
            ),
            display_prose=(
                f"P0-1 caught impossible Open-S v1/v2 composite ({opens_v1_id} vs {opens_v2_id}): "
                "archival v1 evidence cannot be inherited by active D-Open-v2."
            ),
            evidence_type="exact_assertion",
            subject={
                "subject_type": "product_revision",
                "subject_id": f"Open-S:{opens_v2_id}",
                "product_id": opens_v2_id,
                "product_revision": "track2_v2",
                "track2_v2_arm_id": opens_v2_id,
                "archival_non_interchangeable_ids": [opens_v1_id],
            },
            context={
                "population_or_material": "Live Open-S archival v1 vs active v2 product revision boundary",
                "assay_or_protocol": "P0-1 whole-product consistency & subject non-inheritance check ($0 GPU)",
                "horizon": "Live post-audit topology & registry snapshot",
                "denominator_definition": "2 Open-S product revisions tested against composite coherence",
                "exclusions": [
                    "Rejects an invalid composite specification claim; does not evaluate biological viability of D-Open-v2.",
                ],
            },
            endpoint={"endpoint_id": "ENDPT-P0-1-OPENS-V1-V2-BOUNDARY", "unit": "conflicts"},
            ownership={
                "owning_source": "data/protocols/stage0_master_gate_topology_v0.9.1.json",
                "decision_it_may_change": "Block archival Open-S v1 evidence from inheriting onto active D-Open-v2",
                "named_reviewer": "Independent P0 Consistency Reviewer",
            },
            inputs={
                "raw_source_digests": {
                    "data/protocols/stage0_master_gate_topology_v0.9.1.json": digests[
                        "data/protocols/stage0_master_gate_topology_v0.9.1.json"
                    ],
                },
                "consumed_fields": {
                    "archival_v1_id": opens_v1_id,
                    "active_v2_id": opens_v2_id,
                },
                "units": {"conflicts": "count"},
                "coordinate_convention": "product-revision-id",
                "ordered_relationships": [opens_v1_id, opens_v2_id],
                "multiplicity": 2,
                "reference_snapshots": {},
                "code_and_runtime": {"module": "checks_schema_v1.check_p0_whole_product_consistency", "version": "1.0.0"},
                "configuration": {"all_component_hashes_valid": True},
                "model_and_stochastic_settings": {"deterministic": True},
            },
            assessment_spec={
                "rule_id": "P0-1_WHOLE_PRODUCT_CONSISTENCY",
                "rule_version": "1.0.0",
                "threshold_spec": {"required_coherent": True, "max_conflicts": 0},
                "applicability_spec": {"arm": "Open-S"},
                "calibration_spec": {"type": "exact_deterministic"},
            },
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": str(p0_1a["finding"]),
                "freshness": "current",
                "authority": "non_authorizing_record",
            },
            provenance=_make_public_provenance(
                [("src:data/protocols/stage0_master_gate_topology_v0.9.1.json", "CC-BY-4.0")]
            ),
            evidence_payload={
                "payload_type": "exact_assertion",
                "assertion_kind": "p0_whole_product_consistency",
                "specification_ref": "data/protocols/stage0_master_gate_topology_v0.9.1.json#arm_applicability_matrix.Open-S",
                "checked_object_count": 6,
                "matched_count": max(0, 6 - len(p0_1a["conflicts"])),
                "contradiction_count": len(p0_1a["conflicts"]),
                "expected_summary": {"coherent_single_product_revision": True, "checked_invariants": 6},
                "observed_summary": {
                    "coherent": p0_1a["coherent"],
                    "conflicts": p0_1a["conflicts"],
                    "subject_binding_valid": p0_1a_bind["valid_binding"],
                    "subject_binding_reasons": p0_1a_bind["reasons"],
                },
                "mismatched_items": list(p0_1a["conflicts"]),
                "p0_check_result": p0_1a,
                "biological_product_behavior_established": False,
                "release_authorizing": False,
            },
        )
    )

    # P0-1(b): Whole-product consistency on ISLET1_DESIGN_A_V080_REF vs ISLET1_DESIGN_A_V090_TBP_CANDIDATE
    arm_a_topo = arm_matrix["A"]
    a_v080 = str(arm_a_topo["product_id"])
    a_v090 = str(arm_a_topo["v090_hygiene_candidate_id"])
    p0_1b = cs.check_p0_whole_product_consistency(
        "CLM-S4-P0-1B-DESIGN-A-V080-VS-V090",
        [
            {
                "product_id": a_v080,
                "product_revision": "v0.8.0_frozen_ref",
                "route_id": "R1",
                "assembly_id": "Design_A_v080_frozen",
                "evidence_population_id": "POP-ALLO-HIPSC-REF",
                "declared_components": [a_v080, "GATE-5", "GATE-28", "GATE-51"],
                "component_hash_valid": True,
            },
            {
                "product_id": a_v090,
                "product_revision": "v0.9.0_tbp_candidate",
                "route_id": "R1",
                "assembly_id": "Design_A_v090_hygiene",
                "evidence_population_id": "POP-ALLO-HIPSC-REF",
                "declared_components": [a_v090, "GATE-34"],
                "component_hash_valid": True,
            },
        ],
        mutually_exclusive_component_pairs=(
            (a_v080, a_v090),
        ),
    )
    records.append(
        _build_validated_claim(
            claim_id="CLM-S4-P0-1B-DESIGN-A-V080-VS-V090",
            claim_statement=(
                f"P0-1 whole-product consistency check REJECTS conflating frozen {a_v080} with separately "
                f"versioned {a_v090} (the live Gate-34 revision boundary; conflicts={p0_1b['conflicts']})."
            ),
            display_prose=(
                f"P0-1 rejected Design A v0.8.0/v0.9.0 composite ({a_v080} vs {a_v090}): "
                "frozen v0.8.0 reference and v0.9.0 TBP hygiene candidate cannot be merged into one product."
            ),
            evidence_type="exact_assertion",
            subject={
                "subject_type": "product_revision",
                "subject_id": f"Reference:A:{a_v080}_vs_{a_v090}",
                "product_id": a_v080,
                "product_revision": "v0.8.0_vs_v0.9.0_boundary",
                "archival_non_interchangeable_ids": [a_v090],
            },
            context={
                "population_or_material": "Live Design A v0.8.0 frozen reference vs v0.9.0 TBP candidate specifications",
                "assay_or_protocol": "P0-1 whole-product consistency check ($0 GPU)",
                "horizon": "Live post-audit product definitions & topology snapshot",
                "denominator_definition": "2 distinct Design A product revisions",
                "exclusions": [
                    "Specification identity boundary check only; leaves frozen Core Design A odds untouched (+0.00 pp).",
                ],
            },
            endpoint={"endpoint_id": "ENDPT-P0-1-DESIGN-A-V080-V090-BOUNDARY", "unit": "conflicts"},
            ownership={
                "owning_source": "data/protocols/stage0_master_gate_topology_v0.9.1.json",
                "decision_it_may_change": "Prevent v0.9.0 GATE-34 obligations from silently conflating with frozen v0.8.0 Design A",
                "named_reviewer": "Independent P0 Consistency Reviewer",
            },
            inputs={
                "raw_source_digests": {
                    "data/protocols/stage0_master_gate_topology_v0.9.1.json": digests[
                        "data/protocols/stage0_master_gate_topology_v0.9.1.json"
                    ],
                    "data/protocols/islet1_product_definitions_v0.8.0.json": digests[
                        "data/protocols/islet1_product_definitions_v0.8.0.json"
                    ],
                },
                "consumed_fields": {
                    "v080_ref_id": a_v080,
                    "v090_candidate_id": a_v090,
                    "v090_extra_gates": list(arm_a_topo.get("v090_candidate_extra_gates", [])),
                },
                "units": {"conflicts": "count"},
                "coordinate_convention": "product-revision-id",
                "ordered_relationships": [a_v080, a_v090],
                "multiplicity": 2,
                "reference_snapshots": {},
                "code_and_runtime": {"module": "checks_schema_v1.check_p0_whole_product_consistency", "version": "1.0.0"},
                "configuration": {"all_component_hashes_valid": True},
                "model_and_stochastic_settings": {"deterministic": True},
            },
            assessment_spec={
                "rule_id": "P0-1_WHOLE_PRODUCT_CONSISTENCY",
                "rule_version": "1.0.0",
                "threshold_spec": {"required_coherent": True, "max_conflicts": 0},
                "applicability_spec": {"arm": "A"},
                "calibration_spec": {"type": "exact_deterministic"},
            },
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": str(p0_1b["finding"]),
                "freshness": "current",
                "authority": "non_authorizing_record",
            },
            provenance=_make_public_provenance(
                [
                    ("src:data/protocols/stage0_master_gate_topology_v0.9.1.json", "CC-BY-4.0"),
                    ("src:data/protocols/islet1_product_definitions_v0.8.0.json", "CC-BY-4.0"),
                ]
            ),
            evidence_payload={
                "payload_type": "exact_assertion",
                "assertion_kind": "p0_whole_product_consistency",
                "specification_ref": "data/protocols/stage0_master_gate_topology_v0.9.1.json#arm_applicability_matrix.A",
                "checked_object_count": 6,
                "matched_count": max(0, 6 - len(p0_1b["conflicts"])),
                "contradiction_count": len(p0_1b["conflicts"]),
                "expected_summary": {"coherent_single_product_revision": True, "checked_invariants": 6},
                "observed_summary": {
                    "coherent": p0_1b["coherent"],
                    "conflicts": p0_1b["conflicts"],
                },
                "mismatched_items": list(p0_1b["conflicts"]),
                "p0_check_result": p0_1b,
                "biological_product_behavior_established": False,
                "release_authorizing": False,
            },
        )
    )

    # P0-1(c): Positive control — coherent 4-allele D-Open-v2 on R4-Open from ws3_public_section9p1_metadata.json
    d_open_donors = ["OSH1_Switch1", "OSH1_IL1RN", "OSH2_Switch2_C_Cterm", "OSH2_FSP1"]
    locked_donors = ws3["locked_donors_7_plus_1_backup"]
    d_open_records = []
    for donor_id in d_open_donors:
        d_info = locked_donors[donor_id]
        raw_dna = str(d_info["full_itr_to_itr_dna"]).encode("ascii")
        recomp_sha = hashlib.sha256(raw_dna).hexdigest()
        d_open_records.append(
            {
                "product_id": "D-Open-v2",
                "product_revision": "track2_v2_ws3_locked",
                "route_id": "R4-Open",
                "assembly_id": "D-Open-v2_4allele_canonical",
                "evidence_population_id": "POP-AUTOLOGOUS-HIPSC-TRACK2V2",
                "declared_components": [donor_id],
                "component_hash_valid": (recomp_sha == d_info["itr_sha256"]),
            }
        )
    p0_1c = cs.check_p0_whole_product_consistency("CLM-S4-P0-1C-OPENS-V2-COHERENT", d_open_records)
    records.append(
        _build_validated_claim(
            claim_id="CLM-S4-P0-1C-OPENS-V2-COHERENT",
            claim_statement=(
                "P0-1 whole-product consistency check MATCHES on canonical 4-allele Open-S (D-Open-v2) "
                "on R4-Open using live SHA-256-verified donors (OSH1_Switch1, OSH1_IL1RN, "
                "OSH2_Switch2_C_Cterm, OSH2_FSP1) from ws3_public_section9p1_metadata.json."
            ),
            display_prose=(
                "P0-1 positive control matched: all 4 canonical D-Open-v2 donor alleles share coherent "
                "product/revision/route/assembly identity and valid SHA-256 digests (spec coherence only; "
                "GATE-48/49 wet-lab holds remain open)."
            ),
            evidence_type="exact_assertion",
            subject={
                "subject_type": "arm_route",
                "subject_id": "Open-S:D-Open-v2:R4-Open",
                "product_id": "D-Open-v2",
                "product_revision": "track2_v2_ws3_locked",
                "track2_v2_arm_id": "D-Open-v2",
                "route_id": "R4-Open",
                "archival_non_interchangeable_ids": [opens_v1_id],
            },
            context={
                "population_or_material": "Canonical 4-allele D-Open-v2 donor JSON records (in-silico DNA specification)",
                "assay_or_protocol": "P0-1 whole-product consistency + live SHA-256 ITR-to-ITR digest check ($0 GPU)",
                "horizon": "Static locked Track 2 v2 donor registry",
                "denominator_definition": "4 single-copy targeted alleles (OSH-1a, OSH-1b, OSH-2a, OSH-2b)",
                "exclusions": [
                    "Narrow specification identity & digest coherence only; does NOT clear GATE-46/48/49 or establish biological function.",
                ],
            },
            endpoint={"endpoint_id": "ENDPT-P0-1-DOPEN-V2-4ALLELE-COHERENCE", "unit": "alleles"},
            ownership={
                "owning_source": "data/extracted/ws3_public_section9p1_metadata.json",
                "decision_it_may_change": "Verify pre-synthesis donor-set internal coherence for canonical D-Open-v2",
                "named_reviewer": "Independent P0 Consistency Reviewer",
            },
            inputs={
                "raw_source_digests": {
                    "data/extracted/ws3_public_section9p1_metadata.json": digests[
                        "data/extracted/ws3_public_section9p1_metadata.json"
                    ],
                },
                "consumed_fields": {
                    "donors": d_open_donors,
                    "donor_itr_sha256": {did: str(locked_donors[did]["itr_sha256"]) for did in d_open_donors},
                    "all_hashes_verified": p0_1c["all_component_hashes_valid"],
                },
                "units": {"alleles": "single_copy_loci"},
                "coordinate_convention": "1-based-closed-dna",
                "ordered_relationships": d_open_donors,
                "multiplicity": 4,
                "reference_snapshots": {},
                "code_and_runtime": {"module": "checks_schema_v1.check_p0_whole_product_consistency", "version": "1.0.0"},
                "configuration": {"verify_raw_dna_sha256": True},
                "model_and_stochastic_settings": {"deterministic": True},
            },
            assessment_spec={
                "rule_id": "P0-1_WHOLE_PRODUCT_CONSISTENCY",
                "rule_version": "1.0.0",
                "threshold_spec": {"required_coherent": True, "max_conflicts": 0},
                "applicability_spec": {"arm": "Open-S", "route": "R4-Open"},
                "calibration_spec": {"type": "exact_deterministic"},
            },
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": str(p0_1c["finding"]),
                "freshness": "current",
                "authority": "non_authorizing_record",
            },
            provenance=_make_public_provenance(
                [("src:data/extracted/ws3_public_section9p1_metadata.json", "CC-BY-4.0")]
            ),
            evidence_payload={
                "payload_type": "exact_assertion",
                "assertion_kind": "p0_whole_product_consistency",
                "specification_ref": "data/extracted/ws3_public_section9p1_metadata.json#diploid_phased_genotype_map.genotypes.D-Open-v2",
                "checked_object_count": 4,
                "matched_count": 4 if p0_1c["coherent"] else 0,
                "contradiction_count": len(p0_1c["conflicts"]),
                "digests_verified": {did: str(locked_donors[did]["itr_sha256"]) for did in d_open_donors},
                "expected_summary": {"coherent": True, "all_component_hashes_valid": True},
                "observed_summary": {
                    "coherent": p0_1c["coherent"],
                    "coherent_identity": p0_1c.get("coherent_identity"),
                    "all_component_hashes_valid": p0_1c["all_component_hashes_valid"],
                },
                "p0_check_result": p0_1c,
                "biological_product_behavior_established": False,
                "release_authorizing": False,
            },
        )
    )

    # P0-2(a): Cross-obligation feasibility across Open-S, Open-N, Open-C allowed routes + live conditional gates
    opens_routes = list(arm_matrix["Open-S"]["allowed_routes"])
    openn_routes = list(arm_matrix["Open-N"]["allowed_routes"])
    openc_routes = list(arm_matrix["Open-C"]["allowed_routes"])

    p0_2_routes_only = cs.check_p0_cross_obligation_feasibility(
        [
            {"obligation_id": "Open-S_allowed_routes", "authoritative_complete": True, "supported_options": opens_routes},
            {"obligation_id": "Open-N_allowed_routes", "authoritative_complete": True, "supported_options": openn_routes},
            {"obligation_id": "Open-C_allowed_routes", "authoritative_complete": True, "supported_options": openc_routes},
        ]
    )
    p0_2_with_cond_gates = cs.check_p0_cross_obligation_feasibility(
        [
            {"obligation_id": "Open-S_allowed_routes", "authoritative_complete": True, "supported_options": opens_routes},
            {"obligation_id": "Open-N_allowed_routes", "authoritative_complete": True, "supported_options": openn_routes},
            {"obligation_id": "Open-C_allowed_routes", "authoritative_complete": True, "supported_options": openc_routes},
            {"obligation_id": "GATE-47_4A-OpenV3_empirical_perifusion", "authoritative_complete": False, "supported_options": []},
            {"obligation_id": "GATE-46_Open-C_Kyoto_CiRA_licence", "authoritative_complete": False, "supported_options": []},
            {"obligation_id": "GATE-48_OpenSwitch2_G48_01_09_bank_qual", "authoritative_complete": False, "supported_options": []},
            {"obligation_id": "GATE-52_Open-N_innate_NK_macrophage", "authoritative_complete": False, "supported_options": []},
        ]
    )
    records.append(
        _build_validated_claim(
            claim_id="CLM-S4-P0-2A-OPEN-ROUTES-CONDITIONAL",
            claim_statement=(
                "P0-2 cross-obligation feasibility across Tier-1 Open arms (Open-S, Open-N, Open-C): "
                f"complete route-set intersection yields {p0_2_routes_only['feasible_options']}, but adding "
                "live pending conditional gates (GATE-46, GATE-47, GATE-48, GATE-52) marks end-to-end "
                f"feasibility '{p0_2_with_cond_gates['finding']}' ({p0_2_with_cond_gates['reason_code']})."
            ),
            display_prose=(
                f"P0-2 route-set intersection across Open-S/Open-N/Open-C is {p0_2_routes_only['feasible_options']} "
                "(excluding R4-Open which is held on allogeneic arms); end-to-end release feasibility stays "
                "unresolved because 4 mandatory conditional gates remain incomplete."
            ),
            evidence_type="exact_assertion",
            subject={
                "subject_type": "design_family",
                "subject_id": "OpenTrack:Tier1_Core:Open-S_Open-N_Open-C:CrossObligation",
                "product_id": "Track2_v2_Tier1_Core",
                "product_revision": "stage0_master_gate_topology_v0.9.1",
            },
            context={
                "population_or_material": "Live allowed_routes & conditional gate obligations for Open-S, Open-N, Open-C",
                "assay_or_protocol": "P0-2 cross-obligation feasibility intersection ($0 GPU)",
                "horizon": "Live post-audit topology snapshot",
                "denominator_definition": "3 complete arm route obligations + 4 incomplete conditional gate obligations",
                "exclusions": [
                    "Route-set intersection reflects topology admissibility only, not completed Stage-0 physical qualification.",
                ],
            },
            endpoint={"endpoint_id": "ENDPT-P0-2-OPEN-TIER1-FEASIBILITY", "unit": "feasible_routes"},
            ownership={
                "owning_source": "data/protocols/stage0_master_gate_topology_v0.9.1.json",
                "decision_it_may_change": "Prevent claiming end-to-end Tier-1 feasibility while mandatory conditional gates are incomplete",
                "named_reviewer": "Independent P0 Consistency Reviewer",
            },
            inputs={
                "raw_source_digests": {
                    "data/protocols/stage0_master_gate_topology_v0.9.1.json": digests[
                        "data/protocols/stage0_master_gate_topology_v0.9.1.json"
                    ],
                    "data/protocols/blueprint_spec_registry.json": reg_sha,
                },
                "consumed_fields": {
                    "Open-S_allowed_routes": opens_routes,
                    "Open-N_allowed_routes": openn_routes,
                    "Open-C_allowed_routes": openc_routes,
                    "incomplete_conditional_gates": p0_2_with_cond_gates["incomplete_obligations"],
                },
                "units": {"obligations": "count"},
                "coordinate_convention": "exact-route-set-intersection",
                "ordered_relationships": ["Open-S", "Open-N", "Open-C"],
                "multiplicity": 7,
                "reference_snapshots": {},
                "code_and_runtime": {"module": "checks_schema_v1.check_p0_cross_obligation_feasibility", "version": "1.0.0"},
                "configuration": {"include_pending_conditional_gates": True},
                "model_and_stochastic_settings": {"deterministic": True},
            },
            assessment_spec={
                "rule_id": "P0-2_CROSS_OBLIGATION_FEASIBILITY",
                "rule_version": "1.0.0",
                "threshold_spec": {"requires_all_obligations_complete_for_match": True},
                "applicability_spec": {"arms": ["Open-S", "Open-N", "Open-C"]},
                "calibration_spec": {"type": "exact_deterministic"},
            },
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": str(p0_2_with_cond_gates["finding"]),
                "freshness": "current",
                "authority": "non_authorizing_record",
            },
            provenance=_make_public_provenance(
                [
                    ("src:data/protocols/stage0_master_gate_topology_v0.9.1.json", "CC-BY-4.0"),
                    ("src:data/protocols/blueprint_spec_registry.json", "CC-BY-4.0"),
                ]
            ),
            evidence_payload={
                "payload_type": "exact_assertion",
                "assertion_kind": "p0_cross_obligation_feasibility",
                "specification_ref": "data/protocols/stage0_master_gate_topology_v0.9.1.json#arm_applicability_matrix",
                "checked_object_count": 7,
                "matched_count": 3,
                "contradiction_count": 0,
                "expected_summary": {
                    "all_obligations_complete_and_nonempty_intersection": True,
                },
                "observed_summary": {
                    "complete_routes_only_intersection": p0_2_routes_only["feasible_options"],
                    "with_conditional_gates_finding": p0_2_with_cond_gates["finding"],
                    "with_conditional_gates_reason": p0_2_with_cond_gates["reason_code"],
                    "incomplete_obligations": p0_2_with_cond_gates["incomplete_obligations"],
                },
                "p0_check_result": p0_2_with_cond_gates,
                "biological_product_behavior_established": False,
                "release_authorizing": False,
            },
        )
    )

    # P0-2(b): Disjoint complete obligations rejecting unretrievable allogeneic R4-Open claim on Open-N/Open-C
    p0_2_disjoint = cs.check_p0_cross_obligation_feasibility(
        [
            {"obligation_id": "Open-N_allowed_routes", "authoritative_complete": True, "supported_options": openn_routes},
            {"obligation_id": "Open-C_allowed_routes", "authoritative_complete": True, "supported_options": openc_routes},
            {"obligation_id": "Hypothetical_Allo_R4_Open_Claim", "authoritative_complete": True, "supported_options": ["R4-Open"]},
            {"obligation_id": "GATE-48_G48_08_dual_switch_pending", "authoritative_complete": False, "supported_options": []},
        ]
    )
    records.append(
        _build_validated_claim(
            claim_id="CLM-S4-P0-2B-ALLO-R4-DISJOINT",
            claim_statement=(
                "P0-2 cross-obligation feasibility REJECTS deploying allogeneic Open-N/Open-C on R4-Open "
                "under live PRE_G48_08_ALLO_3_ROUTE_R4_HELD policy (complete authoritative sets are disjoint "
                "even while GATE-48 G48-08 remains pending)."
            ),
            display_prose=(
                "P0-2 caught disjoint complete obligations: Open-N and Open-C exclude R4-Open until G48-08 "
                "passes; a combined allogeneic R4-Open claim is rejected immediately."
            ),
            evidence_type="exact_assertion",
            subject={
                "subject_type": "arm_route",
                "subject_id": "OpenTrack:Open-N_Open-C:R4-Open",
                "product_id": "O-Null-v2_and_X-Open-v2",
                "product_revision": "PRE_G48_08_ALLO_3_ROUTE_R4_HELD",
                "route_id": "R4-Open",
            },
            context={
                "population_or_material": "Allogeneic Open-N / Open-C route admissibility vs R4-Open requirement",
                "assay_or_protocol": "P0-2 cross-obligation feasibility intersection ($0 GPU)",
                "horizon": "Live post-audit topology snapshot",
                "denominator_definition": "3 complete obligations + 1 pending conditional obligation",
                "exclusions": [
                    "Reflects pre-G48-08 route policy; does not preclude future re-evaluation if G48-08 clears physically.",
                ],
            },
            endpoint={"endpoint_id": "ENDPT-P0-2-ALLO-R4-DISJOINT-CHECK", "unit": "feasible_routes"},
            ownership={
                "owning_source": "data/protocols/stage0_master_gate_topology_v0.9.1.json",
                "decision_it_may_change": "Enforce HOLD_R4_ALLO across Open-N and Open-C in automated check matrices",
                "named_reviewer": "Independent P0 Consistency Reviewer",
            },
            inputs={
                "raw_source_digests": {
                    "data/protocols/stage0_master_gate_topology_v0.9.1.json": digests[
                        "data/protocols/stage0_master_gate_topology_v0.9.1.json"
                    ],
                },
                "consumed_fields": {
                    "Open-N_allowed_routes": openn_routes,
                    "Open-C_allowed_routes": openc_routes,
                    "requested_route": ["R4-Open"],
                },
                "units": {"obligations": "count"},
                "coordinate_convention": "exact-route-set-intersection",
                "ordered_relationships": ["Open-N", "Open-C", "R4-Open"],
                "multiplicity": 4,
                "reference_snapshots": {},
                "code_and_runtime": {"module": "checks_schema_v1.check_p0_cross_obligation_feasibility", "version": "1.0.0"},
                "configuration": {"complete_sets_checked_before_incomplete": True},
                "model_and_stochastic_settings": {"deterministic": True},
            },
            assessment_spec={
                "rule_id": "P0-2_CROSS_OBLIGATION_FEASIBILITY",
                "rule_version": "1.0.0",
                "threshold_spec": {"min_feasible_options": 1},
                "applicability_spec": {"arms": ["Open-N", "Open-C"], "route": "R4-Open"},
                "calibration_spec": {"type": "exact_deterministic"},
            },
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": str(p0_2_disjoint["finding"]),
                "freshness": "current",
                "authority": "non_authorizing_record",
            },
            provenance=_make_public_provenance(
                [("src:data/protocols/stage0_master_gate_topology_v0.9.1.json", "CC-BY-4.0")]
            ),
            evidence_payload={
                "payload_type": "exact_assertion",
                "assertion_kind": "p0_cross_obligation_feasibility",
                "specification_ref": "data/protocols/stage0_master_gate_topology_v0.9.1.json#arm_applicability_matrix",
                "checked_object_count": 3,
                "matched_count": max(0, 3 - len(p0_2_disjoint["disjoint_pairs"])),
                "contradiction_count": len(p0_2_disjoint["disjoint_pairs"]),
                "expected_summary": {"non_empty_feasible_route_intersection": True, "complete_obligation_pairs": 3},
                "observed_summary": {
                    "finding": p0_2_disjoint["finding"],
                    "reason_code": p0_2_disjoint["reason_code"],
                    "disjoint_pairs": [list(p) for p in p0_2_disjoint["disjoint_pairs"]],
                    "incomplete_obligations": p0_2_disjoint["incomplete_obligations"],
                },
                "mismatched_items": [list(p) for p in p0_2_disjoint["disjoint_pairs"]],
                "p0_check_result": {
                    **p0_2_disjoint,
                    "disjoint_pairs": [list(p) for p in p0_2_disjoint["disjoint_pairs"]],
                },
                "biological_product_behavior_established": False,
                "release_authorizing": False,
            },
        )
    )

    # P0-3: Genome-integrity scope honesty on GATE-49 G49-03 small indels vs G49-04/GY-006 rearrangements
    gy006_entry = _find_grid_graveyard_entry(graveyard, "GRAVEYARD_006_")
    g49_04_outside_confirmed = ("G49-04" in iip75_text) and ("EXPLICITLY OUTSIDE" in iip75_text)
    p0_3_broad = cs.check_p0_genome_integrity_scope_honesty(
        {
            "claimed_scope": "diploid_whole_product_genome_integrity",
            "evidence_basis": ["reference_genome_search", "g49_03_small_indel_panel_only"],
            "same_product_revision_observed": False,
            "complete_locus_mapping": False,
            "loci_assessed": ["OSH-1", "OSH-2"],
            "loci_edited_total": 4,
        }
    )
    p0_3_narrow = cs.check_p0_genome_integrity_scope_honesty(
        {
            "claimed_scope": "declared_locus_specification_check_only",
            "evidence_basis": ["reference_genome_search"],
            "same_product_revision_observed": False,
            "complete_locus_mapping": False,
            "loci_assessed": ["OSH-1", "OSH-2"],
            "loci_edited_total": 4,
        }
    )
    records.append(
        _build_validated_claim(
            claim_id="CLM-S4-P0-3-GATE49-SCOPE-HONESTY",
            claim_statement=(
                "P0-3 genome-integrity scope honesty REFUSES any whole-product diploid integrity claim "
                "backed only by reference search or GATE-49 G49-03 small-indel (1-20 bp) screens, keeping "
                "G49-04 (>20 bp indels, translocations, rearrangements, CNVs, karyotype) and GY-006 "
                f"explicitly unresolved ({p0_3_broad['explicitly_unresolved_risks']})."
            ),
            display_prose=(
                "P0-3 enforced genome-integrity scope boundary: G49-03 small-indel screening cannot certify "
                "diploid product integrity; rearrangements, GY-006 translocations, copy state, and phased "
                "diploid WGS remain explicitly unresolved under G49-04."
            ),
            evidence_type="exact_assertion",
            subject={
                "subject_type": "gate",
                "subject_id": "Gate:GATE-49:G49-03_vs_G49-04_and_GY-006",
                "product_id": "OpenFokI-Het-v1_Track2_v2_Edited_Bank",
                "product_revision": "IIP-0075",
                "gate_id": "GATE-49",
            },
            context={
                "population_or_material": "GATE-49 G49-03 small-indel scope vs G49-04 structural rearrangement / GY-006 scope",
                "assay_or_protocol": "P0-3 genome-integrity scope honesty check ($0 GPU)",
                "horizon": "Pre-wet-lab specification boundary",
                "denominator_definition": "4 targeted alleles (OSH-1a/1b/2a/2b) + genome-wide rearrangement risk",
                "exclusions": [
                    "Even narrow declared_locus_specification_check_only leaves rearrangements, translocation_gy006, copy_state, and observed_diploid_product_integrity explicitly unresolved.",
                ],
            },
            endpoint={"endpoint_id": "ENDPT-P0-3-GENOME-INTEGRITY-SCOPE", "unit": "unresolved_risk_classes"},
            ownership={
                "owning_source": "docs/IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md",
                "decision_it_may_change": "Prevent G49-03 small-indel or reference screens from being misreported as diploid genome clearance",
                "named_reviewer": "Independent Genome Integrity & GATE-49 Reviewer",
            },
            inputs={
                "raw_source_digests": {
                    "docs/IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md": digests[
                        "docs/IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md"
                    ],
                    "data/graveyard/idea_graveyard_v0.5.json": digests[
                        "data/graveyard/idea_graveyard_v0.5.json"
                    ],
                },
                "consumed_fields": {
                    "g49_04_explicitly_outside_g49_03_confirmed": g49_04_outside_confirmed,
                    "gy006_graveyard_id": gy006_entry["graveyard_id"],
                    "gy006_severity_level": gy006_entry.get("severity_level"),
                },
                "units": {"unresolved_risks": "risk_classes"},
                "coordinate_convention": "scope-allowlist",
                "ordered_relationships": ["G49-03", "G49-04", "GY-006"],
                "multiplicity": 2,
                "reference_snapshots": {},
                "code_and_runtime": {"module": "checks_schema_v1.check_p0_genome_integrity_scope_honesty", "version": "1.0.0"},
                "configuration": {"narrow_scope_allowlist_enforced": True},
                "model_and_stochastic_settings": {"deterministic": True},
            },
            assessment_spec={
                "rule_id": "P0-3_GENOME_INTEGRITY_SCOPE_HONESTY",
                "rule_version": "1.0.0",
                "threshold_spec": {"broad_claim_without_diploid_empirical_qc_permitted": False},
                "applicability_spec": {"gate_id": "GATE-49", "gy_id": "GY-006"},
                "calibration_spec": {"type": "exact_deterministic"},
            },
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": str(p0_3_broad["finding"]),
                "freshness": "current",
                "authority": "requires_stage0_wetlab",
            },
            provenance=_make_public_provenance(
                [
                    ("src:docs/IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md", "CC-BY-4.0"),
                    ("src:data/graveyard/idea_graveyard_v0.5.json", "CC-BY-4.0"),
                ]
            ),
            evidence_payload={
                "payload_type": "exact_assertion",
                "assertion_kind": "p0_genome_integrity_scope",
                "specification_ref": "docs/IIP_0075_TRACK2_V2_OPENFOKI_HET_V2_AND_CODA_OPEN_ZFP.md#G49-03_G49-04",
                "checked_object_count": 2,
                "matched_count": 1 if not p0_3_narrow["claim_rejected"] else 0,
                "contradiction_count": 1 if p0_3_broad["claim_rejected"] else 0,
                "expected_summary": {
                    "broad_claim_rejected": True,
                    "narrow_reference_scope_permitted_with_unresolved_risks": True,
                },
                "observed_summary": {
                    "broad_claim_rejected": p0_3_broad["claim_rejected"],
                    "broad_rejection_reasons": p0_3_broad["rejection_reasons"],
                    "broad_explicitly_unresolved_risks": p0_3_broad["explicitly_unresolved_risks"],
                    "narrow_scope_claim_rejected": p0_3_narrow["claim_rejected"],
                    "narrow_explicitly_unresolved_risks": p0_3_narrow["explicitly_unresolved_risks"],
                    "g49_04_explicitly_outside_g49_03_confirmed": g49_04_outside_confirmed,
                },
                "mismatched_items": (
                    ["broad_scope:diploid_whole_product_genome_integrity"]
                    if p0_3_broad["claim_rejected"]
                    else []
                ),
                "p0_check_result": p0_3_broad,
                "biological_product_behavior_established": False,
                "release_authorizing": False,
            },
        )
    )

    # P0-4: Safeguard independence graph on PGK1_300 shared promoter in OSH-1a + OpenSwitch-2 (both C & D co-leads)
    sw1 = locked_donors["OSH1_Switch1"]
    sw2c = locked_donors["OSH2_Switch2_C_Cterm"]
    sw2d = locked_donors["OSH2_Switch2_D_Cterm_DEVDGGSP"]
    gy044_entry = _find_offgrid_guardrail(graveyard, "GY-044")
    gy044_guard_id = str(gy044_entry.get("guardrail_id") or "GY-044")
    gy044_pathway_node = f"pathway:{gy044_guard_id}"

    sw1_prom = str(sw1["promoter"])
    sw2c_prom = str(sw2c["promoter"])
    sw2d_prom = str(sw2d["promoter"])
    sw1_polya = str(sw1["polya"])
    sw2c_polya = str(sw2c["polya"])
    sw2d_polya = str(sw2d["polya"])
    sw1_ins_l = str(sw1["left_insulator"])
    sw2c_ins_l = str(sw2c["left_insulator"])
    sw2d_ins_l = str(sw2d["left_insulator"])
    sw1_ins_r = str(sw1["right_insulator"])
    sw2c_ins_r = str(sw2c["right_insulator"])
    sw2d_ins_r = str(sw2d["right_insulator"])

    p0_4_safeguards = [
        {
            "safeguard_id": "OSH-1a:OSH1_Switch1:iCasp8",
            "evidence_population_id": "Track2_v2_Phased_4Allele_Bank",
            "critical_dependencies": [
                "transcriptional_expression:OSH1_Switch1",
                f"polya:{sw1_polya}",
                f"insulator_L:{sw1_ins_l}",
                f"insulator_R:{sw1_ins_r}",
                "posttranslational_activation:CASP8_S347",
            ],
        },
        {
            "safeguard_id": "OSH-2a:OpenSwitch-2:Switch2_C_Cterm",
            "evidence_population_id": "Track2_v2_Phased_4Allele_Bank",
            "critical_dependencies": [
                "transcriptional_expression:OSH2_Switch2_C_Cterm",
                f"polya:{sw2c_polya}",
                f"insulator_L:{sw2c_ins_l}",
                f"insulator_R:{sw2c_ins_r}",
                "posttranslational_activation:CASP3_S150_Switch2C",
            ],
        },
        {
            "safeguard_id": "OSH-2a:OpenSwitch-2:Switch2_D_Cterm_DEVDGGSP",
            "evidence_population_id": "Track2_v2_Phased_4Allele_Bank",
            "critical_dependencies": [
                "transcriptional_expression:OSH2_Switch2_D_Cterm_DEVDGGSP",
                f"polya:{sw2d_polya}",
                f"insulator_L:{sw2d_ins_l}",
                f"insulator_R:{sw2d_ins_r}",
                "posttranslational_activation:CASP3_S150_Switch2D",
            ],
        },
    ]
    p0_4_edges = [
        ("transcriptional_expression:OSH1_Switch1", f"promoter:{sw1_prom}"),
        ("transcriptional_expression:OSH2_Switch2_C_Cterm", f"promoter:{sw2c_prom}"),
        ("transcriptional_expression:OSH2_Switch2_D_Cterm_DEVDGGSP", f"promoter:{sw2d_prom}"),
        ("posttranslational_activation:CASP8_S347", gy044_pathway_node),
        ("posttranslational_activation:CASP3_S150_Switch2C", gy044_pathway_node),
        ("posttranslational_activation:CASP3_S150_Switch2D", gy044_pathway_node),
    ]
    p0_4_all_nodes: Set[str] = set()
    for sg in p0_4_safeguards:
        p0_4_all_nodes.update(sg["critical_dependencies"])
    for src_n, dst_n in p0_4_edges:
        p0_4_all_nodes.add(src_n)
        p0_4_all_nodes.add(dst_n)

    p0_4 = cs.check_p0_safeguard_independence_graph(
        p0_4_safeguards,
        dependency_edges=p0_4_edges,
        claim_multiplies_marginal_rates=True,
    )
    shared_node_names = [n["removed_node"] for n in p0_4["shared_failure_nodes"]]
    p0_4_checked_nodes = len(p0_4_all_nodes)
    records.append(
        _build_validated_claim(
            claim_id="CLM-S4-P0-4-PGK1-SHARED-PROMOTER",
            claim_statement=(
                "P0-4 safeguard independence graph ablation WITHDRAWS independence credit for multiplying "
                "OSH-1a (OSH1_Switch1) and OSH-2a (OpenSwitch-2 C & D co-leads) marginal escape rates: "
                f"single-node ablation across {p0_4_checked_nodes} dependency nodes catches {len(shared_node_names)} "
                f"shared common-mode failure nodes extracted live from ws3_public_section9p1_metadata.json and "
                f"GY-044 ({gy044_guard_id}), including promoter:{sw1_prom} "
                f"(shared by Switch1={sw1_prom}, Switch2_C={sw2c_prom}, Switch2_D={sw2d_prom})."
            ),
            display_prose=(
                f"P0-4 caught common-mode failure across dual switches (OSH-1a + OpenSwitch-2 C & D): "
                f"removing shared node promoter:{sw1_prom} (or shared polyA/insulators/{gy044_pathway_node}) "
                "collapses both safeguards simultaneously; independence credit withdrawn pending paired-clone G48-02/G48-07."
            ),
            evidence_type="exact_assertion",
            subject={
                "subject_type": "assembly",
                "subject_id": "OpenTrack:Track2-v2:DualSwitch_OSH1a_and_OSH2a_IndependenceGraph",
                "product_id": "Track2_v2_DualSwitch_Architecture",
                "product_revision": "IIP-0074_IIP-0080_IIP-0082",
                "gate_id": "GATE-48",
            },
            context={
                "population_or_material": "Live donor part layouts in ws3_public_section9p1_metadata.json + GY-042/GY-044 dependency graph",
                "assay_or_protocol": "P0-4 single-node transitive dependency graph ablation ($0 GPU)",
                "horizon": "Pre-wet-lab dual-switch dependency audit",
                "denominator_definition": f"{p0_4_checked_nodes} unique dependency nodes ablated across 3 locked switch donors (OSH1_Switch1, Switch2_C, Switch2_D)",
                "exclusions": [
                    "Withdraws unmeasured independence multiplication credit; does NOT prove switches will fail physically in wet lab.",
                ],
            },
            endpoint={"endpoint_id": "ENDPT-P0-4-DUAL-SWITCH-COMMON-MODE-ABLATION", "unit": "shared_failure_nodes"},
            ownership={
                "owning_source": "data/extracted/ws3_public_section9p1_metadata.json",
                "decision_it_may_change": "Prohibit multiplying marginal single-switch kill rates into >=8-log10 claims without paired per-clone G48-02/G48-07 data",
                "named_reviewer": "Independent P0 Consistency & GATE-48 Reviewer",
            },
            inputs={
                "raw_source_digests": {
                    "data/extracted/ws3_public_section9p1_metadata.json": digests[
                        "data/extracted/ws3_public_section9p1_metadata.json"
                    ],
                    "data/graveyard/idea_graveyard_v0.5.json": digests[
                        "data/graveyard/idea_graveyard_v0.5.json"
                    ],
                },
                "consumed_fields": {
                    "OSH1_Switch1_promoter": sw1_prom,
                    "OSH2_Switch2_C_Cterm_promoter": sw2c_prom,
                    "OSH2_Switch2_D_Cterm_DEVDGGSP_promoter": sw2d_prom,
                    "OSH1_Switch1_polya": sw1_polya,
                    "OSH2_Switch2_C_Cterm_polya": sw2c_polya,
                    "OSH2_Switch2_D_Cterm_DEVDGGSP_polya": sw2d_polya,
                    "shared_insulators": [sw1_ins_l, sw1_ins_r],
                    "gy044_guardrail_id": gy044_guard_id,
                    "gy044_shared_pathway_node": gy044_pathway_node,
                },
                "units": {"shared_failure_nodes": "nodes"},
                "coordinate_convention": "directed-acyclic-dependency-graph",
                "ordered_relationships": [
                    "OSH-1a:OSH1_Switch1:iCasp8",
                    "OSH-2a:OpenSwitch-2:Switch2_C_Cterm",
                    "OSH-2a:OpenSwitch-2:Switch2_D_Cterm_DEVDGGSP",
                ],
                "multiplicity": p0_4_checked_nodes,
                "reference_snapshots": {},
                "code_and_runtime": {
                    "module": "checks_schema_v1.check_p0_safeguard_independence_graph",
                    "version": "1.0.0",
                },
                "configuration": {"claim_multiplies_marginal_rates": True},
                "model_and_stochastic_settings": {"deterministic": True},
            },
            assessment_spec={
                "rule_id": "P0-4_SAFEGUARD_INDEPENDENCE_GRAPH",
                "rule_version": "1.0.0",
                "threshold_spec": {"max_shared_common_failure_nodes": 0},
                "applicability_spec": {"gate_id": "GATE-48", "rules": ["GY-042", "GY-044"]},
                "calibration_spec": {"type": "exact_deterministic"},
            },
            state={
                "applicability": "required_applicable",
                "execution": "completed",
                "finding": str(p0_4["finding"]),
                "freshness": "current",
                "authority": "requires_stage0_wetlab",
            },
            provenance=_make_public_provenance(
                [
                    ("src:data/extracted/ws3_public_section9p1_metadata.json", "CC-BY-4.0"),
                    ("src:data/graveyard/idea_graveyard_v0.5.json", "CC-BY-4.0"),
                ]
            ),
            evidence_payload={
                "payload_type": "exact_assertion",
                "assertion_kind": "p0_safeguard_independence_graph",
                "specification_ref": "data/extracted/ws3_public_section9p1_metadata.json#locked_donors_7_plus_1_backup",
                "checked_object_count": p0_4_checked_nodes,
                "matched_count": p0_4_checked_nodes - len(shared_node_names),
                "contradiction_count": len(shared_node_names),
                "expected_summary": {"independence_credit_permitted": True, "shared_failure_nodes": []},
                "observed_summary": {
                    "independence_credit_permitted": p0_4["independence_credit_permitted"],
                    "shared_failure_node_names": shared_node_names,
                    "total_unique_dependency_nodes_ablated": p0_4_checked_nodes,
                    "reasons": p0_4["reasons"],
                },
                "mismatched_items": shared_node_names,
                "p0_check_result": p0_4,
                "biological_product_behavior_established": False,
                "release_authorizing": False,
            },
        )
    )

    # ASTRA-R01-01: Programmatically verify EVERY Stage-4 record against the exact 1,036-file public allowlist!
    excluded_private_ids: List[str] = []
    for rec in records:
        cid = str(rec["claim_id"])
        val_allow = cs.validate_claim_record(
            rec,
            require_evidence_payload=True,
            public_allowlist=public_allowlist,
        )
        if not val_allow["valid"]:
            raise RuntimeError(
                f"Stage 4 claim {cid!r} failed strict public-allowlist validation: {val_allow['errors']}"
            )
        perm_allow = val_allow["recomputed_publication_permission"]
        if perm_allow["permitted"]:
            non_pub = [k for k in rec["inputs"]["raw_source_digests"] if k not in public_allowlist]
            if non_pub:
                raise RuntimeError(
                    f"Public Stage 4 claim {cid!r} contains non-public raw_source_digests: {non_pub}"
                )
        else:
            excluded_private_ids.append(cid)

    # Build immutable public projection via checks_schema_v1.build_public_projection (strict typed payload + allowlist lock!)
    projection = cs.build_public_projection(
        release_generation=release_gen,
        registry_sha256=reg_sha,
        records=records,
        require_evidence_payload=True,
        public_allowlist=public_allowlist,
    )

    # Verify zero leakage of private CLAUDE.md filename, digest, whole Stage-1 private hashes,
    # or private-only claim ID in public projection or public claim records!
    proj_text = canonical_json_bytes(projection).decode("utf-8")
    stage1_public_sha: Optional[str] = None
    if stage1 is not None:
        stage1_public_sha = r1.compute_public_reproducible_stage1_payload_sha256(stage1, public_allowlist)
        if (
            stage1.get("public_reproducible_stage1_payload_sha256") is not None
            and stage1.get("public_reproducible_stage1_payload_sha256") != stage1_public_sha
        ):
            raise RuntimeError(
                "Stage 1 public_reproducible_stage1_payload_sha256 mismatch vs public allowlist recomputation!"
            )
    claude_sha_opt = digests.get("CLAUDE.md")
    if (
        (isinstance(claude_sha_opt, str) and claude_sha_opt in proj_text)
        or "CLAUDE.md" in proj_text
        or "CLM-S4-CONTRA-03-CLAUDE-MD" in proj_text
        or (isinstance(stage1_sha, str) and stage1_sha in proj_text)
        or (stage1 is not None and str(stage1["portable_payload_sha256"]) in proj_text)
    ):
        raise RuntimeError("Private CLAUDE.md or aggregate Stage-1 hash leaked into stage4_public_projection.json!")

    # Summary counts by evidence_type & finding
    counts_by_evidence_type: Dict[str, int] = {}
    counts_by_finding: Dict[str, int] = {}
    for rec in records:
        et = rec["evidence_type"]
        fnd = rec["state"]["finding"]
        counts_by_evidence_type[et] = counts_by_evidence_type.get(et, 0) + 1
        counts_by_finding[fnd] = counts_by_finding.get(fnd, 0) + 1

    ledger: Dict[str, Any] = {
        "schema_version": STAGE4_LEDGER_SCHEMA_VERSION,
        "claim_schema_version": cs.SCHEMA_VERSION,
        "authority_scope": "READ_ONLY_STAGE4_APPEND_ONLY_EVIDENCE_LEDGER",
        "release_authorizing": False,
        "live_odds_delta_pp": 0.0,
        "gpu_spend_usd": 0.0,
        "release_generation": release_gen,
        "public_bundle_latest_decision": public_bundle_latest,
        "registry_sha256": reg_sha,
        "stage1_public_reproducible_payload_sha256": stage1_public_sha,
        "stage1_snapshot_portable_sha256": (
            stage1["portable_payload_sha256"] if stage1 is not None else None
        ),
        "stage1_snapshot_file_sha256": stage1_sha,
        "public_bundle_allowlist_count": len(public_allowlist),
        "public_projection_sha256": projection["projection_sha256"],
        "total_claim_records": len(records),
        "public_eligible_claim_records": len(projection["public_rows"]),
        "excluded_private_only_claim_ids": sorted(excluded_private_ids),
        "counts_by_evidence_type": dict(sorted(counts_by_evidence_type.items())),
        "counts_by_finding": dict(sorted(counts_by_finding.items())),
        "claim_records": records,
    }
    ledger["portable_payload_sha256"] = r1.canonical_payload_sha256(ledger)

    # Strict path-leakage guard: zero host user path strings anywhere in either emitted payload
    host_user_marker = "/" + "Users" + "/"
    for label, obj in (("stage4_evidence_ledger", ledger), ("stage4_public_projection", projection)):
        rendered_text = canonical_json_bytes(obj).decode("utf-8")
        if host_user_marker in rendered_text:
            raise RuntimeError(f"Host user path leakage detected in {label}!")

    return ledger, projection


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Stage 4 read-only evidence ledger & public projection builder for OpenIslet /checks v1."
    )
    parser.add_argument("--openislet-root", type=Path, default=DEFAULT_OPENISLET_ROOT)
    parser.add_argument("--website-root", type=Path, default=DEFAULT_WEBSITE_ROOT)
    parser.add_argument("--stage1-snapshot", type=Path, default=DEFAULT_STAGE1_SNAPSHOT)
    parser.add_argument("--ledger-output", type=Path, default=DEFAULT_LEDGER_OUTPUT)
    parser.add_argument("--projection-output", type=Path, default=DEFAULT_PROJECTION_OUTPUT)
    parser.add_argument(
        "--public-only",
        action="store_true",
        help="Run strictly against the 1,036-file public allowlist without loading Stage 1 internal snapshot.",
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify on-disk Stage 4 ledger and projection match deterministic recomputation byte-for-byte.",
    )
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    _refuse_repo_write(args.ledger_output, args.openislet_root, args.website_root)
    _refuse_repo_write(args.projection_output, args.openislet_root, args.website_root)

    ledger, projection = build_stage4_artifacts(
        openislet_root=args.openislet_root,
        website_root=args.website_root,
        stage1_snapshot_path=None if args.public_only else args.stage1_snapshot,
    )
    ledger_bytes = canonical_json_bytes(ledger)
    proj_bytes = canonical_json_bytes(projection)

    if args.check:
        failures: List[str] = []
        for path, expected in ((args.ledger_output, ledger_bytes), (args.projection_output, proj_bytes)):
            if not path.is_file():
                failures.append(f"Missing output file: {path}")
            elif path.read_bytes() != expected:
                failures.append(f"Byte-for-byte drift detected in {path}")
        if failures:
            for msg in failures:
                sys.stderr.write(f"FAIL: {msg}\n")
            return 1
        print(
            f"OK (--check): Stage 4 ledger ({ledger['total_claim_records']} records, "
            f"sha={ledger['portable_payload_sha256'][:16]}) and projection "
            f"(sha={projection['projection_sha256'][:16]}) match byte-for-byte."
        )
        return 0

    args.ledger_output.parent.mkdir(parents=True, exist_ok=True)
    args.projection_output.parent.mkdir(parents=True, exist_ok=True)
    args.ledger_output.write_bytes(ledger_bytes)
    args.projection_output.write_bytes(proj_bytes)
    print(
        f"WROTE {args.ledger_output} ({len(ledger_bytes)} bytes, {ledger['total_claim_records']} claims) "
        f"and {args.projection_output} ({len(proj_bytes)} bytes, "
        f"projection_sha256={projection['projection_sha256']})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
