#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""
Deterministic Blueprint Spec Registry Compiler (Phase 1 Unified 10-Design + Track 2 v2 Spec).

Pure Python stdlib ONLY, ZERO `ast.Assert` nodes, ZERO bare `except:` handlers, ZERO disk writes
during `--check`, strict duplicate-key-rejecting JSON ingestion, LF-only UTF-8 output, and strict
`Rule C3` clean-room hygiene (zero raw AlphaGenome 2 numeric predictions, zero private paths).

Compiles `data/protocols/blueprint_spec_registry.json` deterministically from authoritative
on-disk JSON artifacts in OpenIslet (works identically in both the private upstream repository
and the exported public bundle).

Usage:
  PYTHONDONTWRITEBYTECODE=1 python3 -B -O -W error scripts/build_blueprint_spec_registry.py --write
  PYTHONDONTWRITEBYTECODE=1 python3 -B -O -W error scripts/build_blueprint_spec_registry.py --check
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
from pathlib import Path
from typing import Any, Mapping, Sequence

SCHEMA_VERSION = "blueprint_spec_registry_v1.0.0"
REGISTRY_RELPATH = "data/protocols/blueprint_spec_registry.json"

AUTHORITATIVE_PUBLIC_SOURCES: tuple[str, ...] = (
    "data/extracted/context_evidence_graph_v1.json",
    "data/extracted/iip0058_armz_ensc_isletsort_v2_and_2p24_portfolio_v0.9.0.json",
    "data/extracted/iip0081_onull_innate_gate_and_h2_sensitivity_v0.9.1.json",
    "data/extracted/iip0085_open80_class0_six_arm_research_frontier_v0.9.1.json",
    "data/extracted/iip0086_0087_open_track_two_pathway_frontier_v0.9.1.json",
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
)

OPTIONAL_PRIVATE_CROSSCHECK_SOURCE = "data/extracted/islet1_candidate_stack_rankings.json"


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"FAIL-CLOSED REGISTRY COMPILER ERROR: {msg}")


def _reject_duplicate_keys_hook(pairs: Sequence[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"DUPLICATE_JSON_KEY: {k!r}")
        out[k] = v
    return out


def _read_bytes_lf(path: Path) -> bytes:
    require(path.is_file(), f"Missing required input file: {path}")
    raw = path.read_bytes()
    require(b"\r" not in raw, f"CR/CRLF line endings rejected in {path}")
    return raw


def _load_json_strict(path: Path) -> tuple[Any, str]:
    raw = _read_bytes_lf(path)
    digest = hashlib.sha256(raw).hexdigest()
    obj = json.loads(raw.decode("utf-8"), object_pairs_hook=_reject_duplicate_keys_hook)
    return obj, digest


def _check_finite_number(val: Any, label: str) -> float:
    require(
        isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(float(val)),
        f"Expected finite number for {label}, got {val!r}",
    )
    return float(val)


def _round2(val: float) -> float:
    return round(float(val), 2)


def _round4(val: float) -> float:
    return round(float(val), 4)


def _first_clause_summary(text: str, max_len: int = 240) -> str:
    clean = re.sub(r"\s+", " ", text.strip())
    if len(clean) <= max_len:
        return clean
    cut = clean[: max_len - 1]
    sp = cut.rfind(" ")
    if sp > 80:
        cut = cut[:sp]
    return cut.rstrip(" ,;:") + "..."


def _extract_grid_gy_id(graveyard_id: str, index_1based: int) -> str:
    m = re.match(r"^GRAVEYARD_(\d{3})(?:_|$)", graveyard_id)
    require(m is not None, f"Unexpected grid graveyard_id format: {graveyard_id!r}")
    num = int(m.group(1))
    require(num == index_1based, f"Grid graveyard numbering mismatch: expected {index_1based}, got {num}")
    return f"GY-{num:03d}"


def _build_graveyard_catalog(gy_doc: Mapping[str, Any]) -> tuple[list[dict[str, Any]], dict[str, int]]:
    grid_entries = gy_doc.get("graveyard_entries")
    og_block = gy_doc.get("off_grid_molecular_dead_end_guardrails")
    require(isinstance(grid_entries, list) and len(grid_entries) == 10, "Expected exactly 10 grid graveyard entries")
    require(isinstance(og_block, Mapping), "Missing off_grid_molecular_dead_end_guardrails")
    og_entries = og_block.get("guardrails")
    require(isinstance(og_entries, list) and len(og_entries) >= 34, "Expected >= 34 off-grid guardrails (through GY-044)")

    catalog: list[dict[str, Any]] = []
    block_count = 0
    warn_count = 0

    for idx, entry in enumerate(grid_entries, start=1):
        require(isinstance(entry, Mapping), f"Grid entry {idx} must be an object")
        source_id = str(entry["graveyard_id"])
        card_id = _extract_grid_gy_id(source_id, idx)
        sev = str(entry["severity_level"])
        require(sev in ("BLOCK", "WARN"), f"Unexpected severity_level {sev!r} on {card_id}")
        if sev == "BLOCK":
            block_count += 1
        else:
            warn_count += 1
        catalog.append(
            {
                "id": card_id,
                "source_id": source_id,
                "severity_level": sev,
                "grid_rule": True,
                "title_or_summary": _first_clause_summary(str(entry.get("proposed_idea", source_id))),
                "contribution_id": str(entry.get("contribution_id", "v0.5.0_baseline")),
                "decision_id": str(entry.get("decision_id", "v0.5.0_baseline")),
            }
        )

    for entry in og_entries:
        require(isinstance(entry, Mapping), "Off-grid guardrail entry must be an object")
        card_id = str(entry["graveyard_card_id"])
        source_id = str(entry["guardrail_id"])
        sev = str(entry["severity_level"])
        require(sev in ("BLOCK", "WARN"), f"Unexpected severity_level {sev!r} on {card_id}")
        if sev == "BLOCK":
            block_count += 1
        else:
            warn_count += 1
        catalog.append(
            {
                "id": card_id,
                "source_id": source_id,
                "severity_level": sev,
                "grid_rule": False,
                "title_or_summary": _first_clause_summary(str(entry.get("summary", source_id))),
                "contribution_id": str(entry.get("contribution_id", "")),
                "decision_id": str(entry.get("decision_id", "")),
            }
        )

    def _sort_key(item: Mapping[str, Any]) -> tuple[int, str]:
        m = re.match(r"^GY-(\d+)$", str(item["id"]))
        return (int(m.group(1)) if m else 999999, str(item["id"]))

    catalog.sort(key=_sort_key)
    seen_ids = [item["id"] for item in catalog]
    require(len(seen_ids) == len(set(seen_ids)), "Duplicate graveyard card IDs in catalog")
    require("GY-041" in set(seen_ids), "GY-041 missing from graveyard catalog")
    require("GY-042" in set(seen_ids), "GY-042 missing from graveyard catalog")
    require("GY-043" in set(seen_ids), "GY-043 missing from graveyard catalog")
    require("GY-044" in set(seen_ids), "GY-044 missing from graveyard catalog")

    counts = {
        "graveyard_total": len(catalog),
        "graveyard_grid": len(grid_entries),
        "graveyard_offgrid": len(og_entries),
        "graveyard_block": block_count,
        "graveyard_warn": warn_count,
    }
    return catalog, counts


def _extract_ws7_43_keys(ws7: Mapping[str, Any]) -> tuple[dict[str, float], dict[str, float]]:
    earned = ws7["earned_track2_v2_iip0073_0076"]
    bw = earned["baselines_and_hardware_waterfall"]
    c3s = earned["frozen_deliverable_earned_core_3arm"]["scenarios"]
    c3v = earned["frozen_deliverable_earned_core_3arm"]["sensitivities"]
    s5s = earned["conditional_staged_follow_on_5arm"]["scenarios"]
    s5v = earned["conditional_staged_follow_on_5arm"]["sensitivities"]

    raw_map: dict[str, float] = {
        "track2V2BaselineE0ModularPct": _check_finite_number(bw["E0"]["phi_0p50"]["modular_pct"], "E0.50.mod"),
        "track2V2BaselineE0LockedPct": _check_finite_number(bw["E0"]["phi_0p50"]["locked_pct"], "E0.50.lock"),
        "track2V2CounterfactualNoPdl1PreG48ModularPct": _check_finite_number(bw["E0_NoPDL1_PreG48_2R"]["phi_0p50"]["modular_pct"], "E0_NoPDL1.50.mod"),
        "track2V2HardwarePlusR2ModularPct": _check_finite_number(bw["E1a_PlusR2_3Passive"]["phi_0p50"]["modular_pct"], "E1a.50.mod"),
        "track2V2HardwarePlus4AModularPct": _check_finite_number(bw["E1b_Plus4A_4Route"]["phi_0p50"]["modular_pct"], "E1b.50.mod"),
        "track2V2EarnedCore3ArmZeroDrugModularPct": _check_finite_number(c3s["E3_Earned_3Arm_Locked_ZD"]["phi_0p50"]["modular_pct"], "E3_3A_ZD.50.mod"),
        "track2V2EarnedCore3ArmZeroDrugLockedPct": _check_finite_number(c3s["E3_Earned_3Arm_Locked_ZD"]["phi_0p50"]["locked_pct"], "E3_3A_ZD.50.lock"),
        "track2V2EarnedCore3ArmZeroDrugPhi025ModularPct": _check_finite_number(c3s["E3_Earned_3Arm_Locked_ZD"]["phi_0p25"]["modular_pct"], "E3_3A_ZD.25.mod"),
        "track2V2EarnedCore2ArmNoXZeroDrugModularPct": _check_finite_number(c3v["E3_Earned_2Arm_noX_ZD"]["phi_0p50"]["modular_pct"], "E3_2A_noX.50.mod"),
        "track2V2EarnedCore2ArmNoXZeroDrugLockedPct": _check_finite_number(c3v["E3_Earned_2Arm_noX_ZD"]["phi_0p50"]["locked_pct"], "E3_2A_noX.50.lock"),
        "track2V2EarnedCore2ArmNoXZeroDrugPhi025ModularPct": _check_finite_number(c3v["E3_Earned_2Arm_noX_ZD"]["phi_0p25"]["modular_pct"], "E3_2A_noX.25.mod"),
        "track2V2EarnedCore3ArmMeldAtgModularPct": _check_finite_number(c3s["E4_Earned_3Arm_Locked_ATG"]["phi_0p50"]["modular_pct"], "E4_3A_ATG.50.mod"),
        "track2V2EarnedCore3ArmMeldAtgLockedPct": _check_finite_number(c3s["E4_Earned_3Arm_Locked_ATG"]["phi_0p50"]["locked_pct"], "E4_3A_ATG.50.lock"),
        "track2V2EarnedCore3ArmMeldAtgPhi025ModularPct": _check_finite_number(c3s["E4_Earned_3Arm_Locked_ATG"]["phi_0p25"]["modular_pct"], "E4_3A_ATG.25.mod"),
        "track2V2EarnedCore3ArmMeldAtgAeDownsideModularPct": _check_finite_number(c3v["E4_AE_Downside_3Arm_ATG"]["phi_0p50"]["modular_pct"], "E4_AE_3A.50.mod"),
        "track2V2EarnedCore3ArmMeldAtgAeDownsidePhi025Pct": _check_finite_number(c3v["E4_AE_Downside_3Arm_ATG"]["phi_0p25"]["modular_pct"], "E4_AE_3A.25.mod"),
        "track2V2EarnedGate28A3ArmZeroDrugModularPct": _check_finite_number(c3s["E5_Earned_G28A_3Arm_ZD"]["phi_0p50"]["modular_pct"], "E5_3A_ZD.50.mod"),
        "track2V2EarnedGate28A3ArmZeroDrugLockedPct": _check_finite_number(c3s["E5_Earned_G28A_3Arm_ZD"]["phi_0p50"]["locked_pct"], "E5_3A_ZD.50.lock"),
        "track2V2EarnedGate28A3ArmZeroDrugPhi025ModularPct": _check_finite_number(c3s["E5_Earned_G28A_3Arm_ZD"]["phi_0p25"]["modular_pct"], "E5_3A_ZD.25.mod"),
        "track2V2EarnedGate28A3ArmMeldAtgModularPct": _check_finite_number(c3s["E6_Earned_G28A_3Arm_ATG"]["phi_0p50"]["modular_pct"], "E6_3A_ATG.50.mod"),
        "track2V2EarnedGate28A3ArmMeldAtgLockedPct": _check_finite_number(c3s["E6_Earned_G28A_3Arm_ATG"]["phi_0p50"]["locked_pct"], "E6_3A_ATG.50.lock"),
        "track2V2EarnedGate28A3ArmMeldAtgPhi025ModularPct": _check_finite_number(c3s["E6_Earned_G28A_3Arm_ATG"]["phi_0p25"]["modular_pct"], "E6_3A_ATG.25.mod"),
        "track2V2EarnedGate28A3ArmMeldAtgAeDownsideModularPct": _check_finite_number(c3v["E6_AE_Downside_3Arm_ATG"]["phi_0p50"]["modular_pct"], "E6_AE_3A.50.mod"),
        "track2V2EarnedGate28A3ArmMeldAtgAeDownsidePhi025Pct": _check_finite_number(c3v["E6_AE_Downside_3Arm_ATG"]["phi_0p25"]["modular_pct"], "E6_AE_3A.25.mod"),
        "track2V2Staged5ArmZeroDrugModularPct": _check_finite_number(s5s["E3_Staged_5Arm_FollowOn_ZD"]["phi_0p50"]["modular_pct"], "E3_5A_ZD.50.mod"),
        "track2V2Staged5ArmZeroDrugLockedPct": _check_finite_number(s5s["E3_Staged_5Arm_FollowOn_ZD"]["phi_0p50"]["locked_pct"], "E3_5A_ZD.50.lock"),
        "track2V2Staged5ArmZeroDrugPhi025ModularPct": _check_finite_number(s5s["E3_Staged_5Arm_FollowOn_ZD"]["phi_0p25"]["modular_pct"], "E3_5A_ZD.25.mod"),
        "track2V2Staged4ArmNoXZeroDrugModularPct": _check_finite_number(s5v["E3_Staged_4Arm_noX_ZD"]["phi_0p50"]["modular_pct"], "E3_4A_noX.50.mod"),
        "track2V2Staged4ArmNoXZeroDrugLockedPct": _check_finite_number(s5v["E3_Staged_4Arm_noX_ZD"]["phi_0p50"]["locked_pct"], "E3_4A_noX.50.lock"),
        "track2V2Staged4ArmNoXZeroDrugPhi025ModularPct": _check_finite_number(s5v["E3_Staged_4Arm_noX_ZD"]["phi_0p25"]["modular_pct"], "E3_4A_noX.25.mod"),
        "track2V2Staged5ArmMeldAtgModularPct": _check_finite_number(s5s["E4_Staged_5Arm_FollowOn_ATG"]["phi_0p50"]["modular_pct"], "E4_5A_ATG.50.mod"),
        "track2V2Staged5ArmMeldAtgLockedPct": _check_finite_number(s5s["E4_Staged_5Arm_FollowOn_ATG"]["phi_0p50"]["locked_pct"], "E4_5A_ATG.50.lock"),
        "track2V2Staged5ArmMeldAtgPhi025ModularPct": _check_finite_number(s5s["E4_Staged_5Arm_FollowOn_ATG"]["phi_0p25"]["modular_pct"], "E4_5A_ATG.25.mod"),
        "track2V2Staged5ArmMeldAtgAeDownsideModularPct": _check_finite_number(s5v["E4_AE_Downside_5Arm_ATG"]["phi_0p50"]["modular_pct"], "E4_AE_5A.50.mod"),
        "track2V2Staged5ArmMeldAtgAeDownsidePhi025Pct": _check_finite_number(s5v["E4_AE_Downside_5Arm_ATG"]["phi_0p25"]["modular_pct"], "E4_AE_5A.25.mod"),
        "track2V2StagedGate28A5ArmZeroDrugModularPct": _check_finite_number(s5s["E5_Staged_G28A_EligOnly_5Arm_ZD"]["phi_0p50"]["modular_pct"], "E5_5A_ZD.50.mod"),
        "track2V2StagedGate28A5ArmZeroDrugLockedPct": _check_finite_number(s5s["E5_Staged_G28A_EligOnly_5Arm_ZD"]["phi_0p50"]["locked_pct"], "E5_5A_ZD.50.lock"),
        "track2V2StagedGate28A5ArmZeroDrugPhi025ModularPct": _check_finite_number(s5s["E5_Staged_G28A_EligOnly_5Arm_ZD"]["phi_0p25"]["modular_pct"], "E5_5A_ZD.25.mod"),
        "track2V2StagedGate28A5ArmMeldAtgModularPct": _check_finite_number(s5s["E6_Staged_G28A_EligOnly_5Arm_ATG"]["phi_0p50"]["modular_pct"], "E6_5A_ATG.50.mod"),
        "track2V2StagedGate28A5ArmMeldAtgLockedPct": _check_finite_number(s5s["E6_Staged_G28A_EligOnly_5Arm_ATG"]["phi_0p50"]["locked_pct"], "E6_5A_ATG.50.lock"),
        "track2V2StagedGate28A5ArmMeldAtgPhi025ModularPct": _check_finite_number(s5s["E6_Staged_G28A_EligOnly_5Arm_ATG"]["phi_0p25"]["modular_pct"], "E6_5A_ATG.25.mod"),
        "track2V2StagedGate28A5ArmMeldAtgAeDownsideModularPct": _check_finite_number(s5v["E6_AE_Downside_5Arm_ATG"]["phi_0p50"]["modular_pct"], "E6_AE_5A.50.mod"),
        "track2V2StagedGate28A5ArmMeldAtgAeDownsidePhi025Pct": _check_finite_number(s5v["E6_AE_Downside_5Arm_ATG"]["phi_0p25"]["modular_pct"], "E6_AE_5A.25.mod"),
    }
    require(len(raw_map) == 43, f"Expected 43 WS7 keys, got {len(raw_map)}")
    rounded_2dp = {k: _round2(v) for k, v in raw_map.items()}
    return rounded_2dp, raw_map


# The historical model has no product-ID join to the Wave-6 B and X records.
# Pin the complete model key. Edit counts alone do not identify a grid row.
_HISTORICAL_LAYER1 = {
    "B": (
        "DESIGN_B1_HLAC_COMPARATOR", 6, 1,
        "ALLO_HLA_C_RETAINED_SUPERDONOR_PLUS_TYK2_KO__AUTO_DUAL_INS_LEADER_AND_DRIP_EDIT__CYTO_CXCL10_SWAP_PDL1_SERPINB9__ER_NONE__NICHE_TRIHORMONAL_120UM_MVF_CAO2__SAF_AAVS1_CAG_ICASP9_BIALLELIC",
    ),
    "X": (
        "DESIGN_X_GRID_CHALLENGER", 4, 1,
        "ALLO_B2M_HLAE_CD47_SWAP_CIITA_KO__AUTO_DUAL_INS_LEADER_AND_DRIP_EDIT__CYTO_CXCL10_SWAP_PDL1_SERPINB9__ER_NONE__NICHE_TRIHORMONAL_120UM_MVF_CAO2__SAF_AAVS1_CAG_ICASP9_BIALLELIC",
    ),
}


def _historical_layer1_comparator(key: str, ladder: Mapping[str, Any]) -> dict[str, Any]:
    step, k, b, combination = _HISTORICAL_LAYER1[key]
    row = ladder.get(step)
    require(isinstance(row, Mapping) and row.get("step_id") == step
            and row.get("combination_id") == combination
            and type(row.get("K")) is int and row["K"] == k
            and type(row.get("B")) is int and row["B"] == b,
            f"Wrong historical Layer-1 identity for {key}")
    return {
        "model": "islet1_combinatorial_pareto_and_ladder_v0.8.0",
        "step_id": step,
        "combination_id": combination,
        "K": k,
        "B": b,
        "layer1_grid_rank": int(row["rank"]),
        "layer1_composite_score": _check_finite_number(row["composite_score"], f"{key}.composite"),
        "layer1_child_score": _check_finite_number(row["child_score"], f"{key}.child"),
        "layer1_adult_score": _check_finite_number(row["adult_score"], f"{key}.adult"),
    }


# WS7 has frozen ordered token lists. Inherited edits are separate metadata.
# The later Class-0 family is a comparison only, never an alias or a re-score.
_WS7_MODEL_BINDINGS = {
    "D-Open-v2": ("MHC1_INTACT_AUTOLOGOUS", "ded16fdf3381cb8e0336f444512efb749e23e87c52914e4f93547d8fcda57f2b"),
    "O-Null-v2": ("B2M_NULL_CIITA_NULL", "d9a06454dae31c2a9d662eb90c9b6823747b5b3910344b455e14eeddbaf3e8af"),
    "X-Open-v2": ("MHC1_INTACT_HLA_C_RETAINED", "101c88593413da9d6e683f84cffd2c530ac626ee0ccd3be8f0ca2daeedcbe849"),
    "O-miR-Open": ("MHC1_ATTENUATED_HLAG1", "b6dd6cd888e7ebf19721184655a352627aad0e953c651e47924c48c0353ed8a2"),
    "Arm-Z-Open-EP": ("MHC1_INTACT_ALLO_EP", "8e8c154dcee2b23d24673e83bbdcf3e4af5d4b07447f23de32608465d2fc164f"),
}


def _ws7_inherited_identity(pid: str, tokens: list[str]) -> dict[str, Any]:
    state, expected = _WS7_MODEL_BINDINGS[pid]
    fingerprint = hashlib.sha256(json.dumps(tokens, separators=(",", ":")).encode()).hexdigest()
    require(fingerprint == expected, f"WS7 construct declaration changed for {pid}")
    return {
        "model": "WS7_TRACK2_V2",
        "product_id": pid,
        "immune_state": state,
        "declared_constructs_sha256": fingerprint,
        "inherited_edits": ["HLA_A_KO", "HLA_B_KO", "CIITA_KO"] if pid == "X-Open-v2" else [],
        "loci": ["OSH-1", "OSH-2"],
        "companion_regimen": "OPEN_WEIGHTS_RELEASE_V1_3",
    }


def compile_registry(root: Path) -> dict[str, Any]:
    loaded: dict[str, Any] = {}
    source_sha256: dict[str, str] = {}
    for rel in sorted(AUTHORITATIVE_PUBLIC_SOURCES):
        obj, digest = _load_json_strict(root / rel)
        loaded[rel] = obj
        source_sha256[rel] = digest

    draft85 = loaded["data/extracted/iip0085_open80_class0_six_arm_research_frontier_v0.9.1.json"]
    require((draft85["contribution_id"], draft85["decision_id"], draft85["date_utc"]) ==
            ("IIP-0085", "DEC-169", "2026-12-14"), "Unexpected IIP-0085 baseline revision")
    draft = loaded["data/extracted/iip0086_0087_open_track_two_pathway_frontier_v0.9.1.json"]
    require((draft["contribution_id"], draft["decision_id"], draft["date_utc"]) ==
            ("IIP-0087", "DEC-171", "2026-12-18"), "Unexpected draft base revision")
    require((draft["amended_by_contribution_id"], draft["amended_by_decision_id"], draft["amended_date_utc"]) ==
            ("IIP-0089", "DEC-173", "2026-12-19"), "Unexpected draft amendment revision")
    ceg = loaded["data/extracted/context_evidence_graph_v1.json"]
    iip58 = loaded["data/extracted/iip0058_armz_ensc_isletsort_v2_and_2p24_portfolio_v0.9.0.json"]
    pareto = loaded["data/extracted/islet1_combinatorial_pareto_and_ladder_v0.8.0.json"]
    l3_atlas = loaded["data/extracted/layer3_structural_verification_atlas.json"]
    mw_receipt = loaded["data/extracted/phase1_megawave_receipt.json"]
    r69 = loaded["data/extracted/receipt_iip0069.json"]
    r72 = loaded["data/extracted/receipt_iip0072.json"]
    ws3_pub = loaded["data/extracted/ws3_public_section9p1_metadata.json"]
    ws6 = loaded["data/extracted/ws6_4a_openv3_results.json"]
    ws7 = loaded["data/extracted/ws7_open80_receipt.json"]
    gy_doc = loaded["data/graveyard/idea_graveyard_v0.5.json"]
    gy043_rows = [
        g for g in gy_doc["off_grid_molecular_dead_end_guardrails"]["guardrails"]
        if g.get("graveyard_card_id") == "GY-043"
    ]
    require(len(gy043_rows) == 1, "Expected exactly 1 GY-043 guardrail in idea_graveyard_v0.5.json")
    gy043 = gy043_rows[0]
    require(
        (gy043.get("amended_by_contribution_id"), gy043.get("amended_by_decision_id"), gy043.get("amended_date_utc"))
        == ("IIP-0095", "DEC-178", "2027-01-01"),
        "Unexpected GY-043 amendment revision",
    )
    # Cross-check the IIP-0092 / DEC-175 evidence caveat inside Layer 2 without adding
    # layer2_regulatory_and_perturbation_atlas.json to source_sha256 (its Ring-1 provenance
    # block is rebound during public bundle export while this caveat section is byte-identical).
    l2_doc, _ = _load_json_strict(root / "data/extracted/layer2_regulatory_and_perturbation_atlas.json")
    iip0092_caveat = (
        l2_doc.get("stage0_p2_itm2b_nm021999_reserve_and_brichos_audit_iip_0028", {})
        .get("kolic_2024_proteomics_measurement_caveat_iip_0092")
    )
    require(isinstance(iip0092_caveat, dict), "Missing IIP-0092 proteomics caveat in Layer 2 atlas")
    require(
        (
            iip0092_caveat.get("contribution_id"),
            iip0092_caveat.get("decision_id"),
            iip0092_caveat.get("date_utc"),
            iip0092_caveat.get("design_or_gate_change"),
            iip0092_caveat.get("preserves_gy023_and_zero_weight"),
        )
        == ("IIP-0092", "DEC-175", "2026-12-22", False, True),
        "Unexpected IIP-0092 evidence caveat revision in Layer 2 atlas",
    )
    # Cross-check the IIP-0093 / DEC-176 GY-010 amendment and standalone diagnostic verification receipt
    # while keeping AUTHORITATIVE_PUBLIC_SOURCES fixed at 16 entries.
    gy010_rows = [
        g for g in gy_doc["graveyard_entries"]
        if g.get("graveyard_id") == "GRAVEYARD_010_MHC_NULL_INDIRECT_APC_BYSTANDER_BLINDSPOT"
    ]
    require(len(gy010_rows) == 1, "Expected exactly 1 GY-010 entry in idea_graveyard_v0.5.json")
    gy010 = gy010_rows[0]
    require(
        (gy010.get("amended_by_contribution_id"), gy010.get("amended_by_decision_id"), gy010.get("amended_date_utc"))
        == ("IIP-0093", "DEC-176", "2026-12-25"),
        "Unexpected GY-010 amendment revision",
    )
    iip0093_receipt, _ = _load_json_strict(
        root / "data/extracted/iip0093_gate32_stressed_debris_c19s_diagnostic_verification_v0.9.0.json"
    )
    require(
        (
            iip0093_receipt.get("contribution_id"),
            iip0093_receipt.get("decision_id"),
            iip0093_receipt.get("date_utc"),
            iip0093_receipt.get("overall_status"),
            iip0093_receipt.get("adjudicating"),
            iip0093_receipt.get("trackb_atg_triggered"),
            iip0093_receipt.get("live_odds_delta_pp"),
        )
        == ("IIP-0093", "DEC-176", "2026-12-25", "PASSED", False, False, 0.0),
        "Unexpected IIP-0093 diagnostic verification receipt state",
    )
    gate_topo = loaded["data/protocols/stage0_master_gate_topology_v0.9.1.json"]
    w6_manifest = loaded["data/protocols/wave6_canonical_arm_manifest.json"]

    # Cross-verify private upstream stack rankings when present (excluded in public bundles).
    grid_counts = pareto["grid_counts"]
    designs_grid_total = int(grid_counts["total_combinations_evaluated"])
    designs_feasible = int(grid_counts["feasible_unblocked"])
    designs_blocked = int(grid_counts["graveyard_blocked"])
    require(designs_grid_total == 2160 and designs_feasible == 480 and designs_blocked == 1680, "Layer-1 grid counts diverged")

    ladder_by_step = {row["step_id"]: row for row in pareto["controlled_stepping_stone_ladder"]}
    require(len(ladder_by_step) == len(pareto["controlled_stepping_stone_ladder"]), "Duplicate Layer-1 step")
    priv_rank_path = root / OPTIONAL_PRIVATE_CROSSCHECK_SOURCE
    if priv_rank_path.is_file():
        priv_rank, _ = _load_json_strict(priv_rank_path)
        require(
            int(priv_rank["total_valid_combinatorial_stacks_evaluated"]) == designs_grid_total
            and int(priv_rank["total_feasible_unblocked_stacks"]) == designs_feasible
            and int(priv_rank["total_graveyard_blocked_stacks"]) == designs_blocked,
            "Private islet1_candidate_stack_rankings.json diverged from public Pareto artifact",
        )

    # CEG counts ONLY (zero copyrighted abstracts/quotes).
    ceg_counts = ceg["counts"]
    ceg_studies = int(ceg_counts["studies"])
    ceg_empirical = int(ceg_counts["record_class_counts"]["empirical_primary_study"])
    ceg_non_empirical = ceg_studies - ceg_empirical
    require(ceg_non_empirical >= 0, "Invalid CEG empirical count")

    # Graveyard catalog & counts.
    graveyard_catalog, gy_counts = _build_graveyard_catalog(gy_doc)

    # Layer-3 structure counts.
    l3_sum = l3_atlas["summary"]
    pdb_verified = int(l3_sum["total_experimental_pdb_structures_verified"])
    af_verified = int(l3_sum["total_alphafold_v6_models_verified"])

    # WS6 Model 1b route marginals (exact on-disk).
    ws6_scenarios = ws6["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"]
    ws6_4r = next((row for row in ws6_scenarios if row.get("scenario") == "4R_TwoGate_c4u0p960"), None)
    require(isinstance(ws6_4r, Mapping), "Missing 4R_TwoGate_c4u0p960 in ws6_4a_openv3_results.json")
    ws6_route_m1b = {k: _check_finite_number(v, f"ws6.m1b.{k}") for k, v in ws6_4r["model_1b_route_marginals_pct"].items()}

    # WS7 5-arm marginals (contains all 3 Tier-1 locked core arms + 2 Tier-2 conditional follow-ons).
    ws7_earned = ws7["earned_track2_v2_iip0073_0076"]
    ws7_5arm_marginals = ws7_earned["conditional_staged_follow_on_5arm"]["scenarios"]["E3_Staged_5Arm_FollowOn_ZD"]["arm_marginals"]
    ws7_3arm_marginals = ws7_earned["frozen_deliverable_earned_core_3arm"]["scenarios"]["E3_Earned_3Arm_Locked_ZD"]["arm_marginals"]
    for core_arm in ("D-Open-v2", "O-Null-v2", "X-Open-v2"):
        require(ws7_3arm_marginals[core_arm] == ws7_5arm_marginals[core_arm], f"WS7 3-arm vs 5-arm marginal mismatch on {core_arm}")

    for group, baseline in (("conditional_staged_follow_on_5arm", ws7_5arm_marginals),
                            ("frozen_deliverable_earned_core_3arm", ws7_3arm_marginals)):
        scenarios = ws7_earned[group]["scenarios"]
        require(len(scenarios) == 4 and {key.split("_")[0] for key in scenarios} == {"E3", "E4", "E5", "E6"},
                f"Missing or duplicate WS7 scenario in {group}")
        for scenario, record in scenarios.items():
            marginals = record["arm_marginals"]
            require(marginals.keys() == baseline.keys(), f"WS7 arm set drift in {scenario}")
            for pid, current in marginals.items():
                _ws7_inherited_identity(pid, current["declared_constructs"])
                require(current["routes"] == baseline[pid]["routes"], f"WS7 route drift in {scenario}/{pid}")

    def _open_arm_hurdles(arm_name: str) -> tuple[list[float], float]:
        arm = ws7_5arm_marginals[arm_name]
        h1 = _round2(_check_finite_number(arm["h1"], f"{arm_name}.h1") * 100.0)
        h2 = _round2(_check_finite_number(arm["h2"], f"{arm_name}.h2") * 100.0)
        h3 = _round2(_check_finite_number(arm["h3"], f"{arm_name}.h3") * 100.0)
        home = str(arm["home"])
        h4_full = ws6_route_m1b[home]
        h4_disp = _round2(h4_full)
        standalone = _round4((float(arm["h1"]) * float(arm["h2"]) * float(arm["h3"]) * (h4_full / 100.0)) * 100.0)
        return [h1, h2, h3, h4_disp], standalone

    open_s_hurdles, open_s_standalone = _open_arm_hurdles("D-Open-v2")
    open_n_hurdles, open_n_standalone = _open_arm_hurdles("O-Null-v2")
    open_c_hurdles, open_c_standalone = _open_arm_hurdles("X-Open-v2")
    open_mir_hurdles, open_mir_standalone = _open_arm_hurdles("O-miR-Open")
    open_z_hurdles, open_z_standalone = _open_arm_hurdles("Arm-Z-Open-EP")

    r69_t2 = r69["track2_exact_2p4n_portfolio"]
    r69_t2a2_mod = _check_finite_number(r69_t2["scenarios"]["T2A-2"]["phi_0p50"]["modular_pct"], "r69.T2A-2.mod")

    open_core_families: list[dict[str, Any]] = [
        {
            "canonical_id": "Open-S",
            "legacy_aliases": ["D-Open"],
            "track2_v2_arm_id": "D-Open-v2",
            "track": "open",
            "tier": "tier1_locked_core",
            "anchor": "#spec-open-s",
            "distinct_from_reference_design": "Design D (ISLET1_DESIGN_D1B_LEAN_K2)",
            "cell_origin": "autologous_hiPSC",
            "home_route": str(ws7_5arm_marginals["D-Open-v2"]["home"]),
            "backup_routes": [r for r in ws7_5arm_marginals["D-Open-v2"]["routes"] if r != ws7_5arm_marginals["D-Open-v2"]["home"]],
            "allowed_routes": list(ws7_5arm_marginals["D-Open-v2"]["routes"]),
            "route_policy": str(ws7_5arm_marginals["D-Open-v2"]["delta_attribution"]["routes"]["policy"]),
            "hurdles_pct": open_s_hurdles,
            "standalone_pct": open_s_standalone,
            "diploid_occupancy": dict(ws7_5arm_marginals["D-Open-v2"]["diploid_occupancy"]),
            "declared_constructs": list(ws7_5arm_marginals["D-Open-v2"]["declared_constructs"]),
            "safe_harbors": ["OSH-1", "OSH-2"],
            "editor_chassis": "OpenFokI-Het-v1 (provisional US+global primary; 0.00 pp pre-GATE-49 lift) + Modular_6F_C2H2_ZFP_PreSelection",
            "safety_switch": "Primary OSH1_Switch1 and secondary human-domain OpenSwitch-2 (OSH2_Switch2_C_Cterm), PD4 insulated",
            "licence_status": "Open-access provisional design-around (no Kyoto/CiRA licence required; subject to GATE-46/47/48/49 legal & Stage-0 qualification)",
            "governing_iips": ["IIP-0069", "IIP-0073", "IIP-0074", "IIP-0075", "IIP-0076"],
        },
        {
            "canonical_id": "Open-N",
            "legacy_aliases": ["O-Null"],
            "track2_v2_arm_id": "O-Null-v2",
            "track": "open",
            "tier": "tier1_locked_core",
            "anchor": "#spec-open-n",
            "distinct_from_reference_design": "Design A / Design Y (B2M/CIITA KO, no immune-cloaking fusion transgenes, retains engineered safety-switch fusions and separate listed edits)",
            "cell_origin": "allogeneic_hiPSC",
            "home_route": str(ws7_5arm_marginals["O-Null-v2"]["home"]),
            "backup_routes": [r for r in ws7_5arm_marginals["O-Null-v2"]["routes"] if r != ws7_5arm_marginals["O-Null-v2"]["home"]],
            "allowed_routes": list(ws7_5arm_marginals["O-Null-v2"]["routes"]),
            "route_policy": str(ws7_5arm_marginals["O-Null-v2"]["delta_attribution"]["routes"]["policy"]),
            "hurdles_pct": open_n_hurdles,
            "standalone_pct": open_n_standalone,
            "diploid_occupancy": dict(ws7_5arm_marginals["O-Null-v2"]["diploid_occupancy"]),
            "declared_constructs": list(ws7_5arm_marginals["O-Null-v2"]["declared_constructs"]),
            "safe_harbors": ["OSH-1", "OSH-2"],
            "editor_chassis": "OpenFokI-Het-v1 (provisional US+global primary; 0.00 pp pre-GATE-49 lift) + Modular_6F_C2H2_ZFP_PreSelection",
            "safety_switch": "Primary OSH1_Switch1 and secondary human-domain OpenSwitch-2 (OSH2_Switch2_C_Cterm). Separate yeast FCY1-FUR1 DivGuard (OSH2_DivGuard_ONullOnly). 4-site diploid release pathway required",
            "licence_status": "Open-access provisional design-around (no Kyoto/CiRA licence expected, Gate 46 legal review pending, pre-G48-08 allogeneic R4-Open held)",
            "governing_iips": ["IIP-0069", "IIP-0073", "IIP-0074", "IIP-0075", "IIP-0076"],
        },
        {
            "canonical_id": "Open-C",
            "legacy_aliases": ["X-Open"],
            "track2_v2_arm_id": "X-Open-v2",
            "track": "open",
            "tier": "tier1_locked_core",
            "anchor": "#spec-open-c",
            "distinct_from_reference_design": "Design X (ISLET1_DESIGN_X_V090)",
            "cell_origin": "allogeneic_hiPSC_HLA_C_retained_SP1C",
            "home_route": str(ws7_5arm_marginals["X-Open-v2"]["home"]),
            "backup_routes": [r for r in ws7_5arm_marginals["X-Open-v2"]["routes"] if r != ws7_5arm_marginals["X-Open-v2"]["home"]],
            "allowed_routes": list(ws7_5arm_marginals["X-Open-v2"]["routes"]),
            "route_policy": str(ws7_5arm_marginals["X-Open-v2"]["delta_attribution"]["routes"]["policy"]),
            "hurdles_pct": open_c_hurdles,
            "standalone_pct": open_c_standalone,
            "diploid_occupancy": dict(ws7_5arm_marginals["X-Open-v2"]["diploid_occupancy"]),
            "declared_constructs": list(ws7_5arm_marginals["X-Open-v2"]["declared_constructs"]),
            "safe_harbors": ["OSH-1", "OSH-2"],
            "editor_chassis": "OpenFokI-Het-v1 (provisional US+global primary; 0.00 pp pre-GATE-49 lift) + Modular_6F_C2H2_ZFP_PreSelection",
            "safety_switch": "Primary OSH1_Switch1 and secondary human-domain OpenSwitch-2 (OSH2_Switch2_C_Cterm), PD4 insulated",
            "licence_status": "REQUIRES EXECUTED KYOTO/CiRA LICENCE AGREEMENT UNDER GATE-46 (2-arm fallback excluding X-Open-v2 is tracked separately)",
            "governing_iips": ["IIP-0069", "IIP-0073", "IIP-0074", "IIP-0075", "IIP-0076"],
        },
        {
            "canonical_id": "Open-M",
            "legacy_aliases": ["O-Haplo"],
            "track2_v2_arm_id": None,
            "track": "open",
            "tier": "regional_fallback_iip0069",
            "anchor": "#spec-open-m",
            "distinct_from_reference_design": "Regional matched HLA-homozygous volunteer donor bank fallback (not in Track 1 Reference Track)",
            "cell_origin": "allogeneic_hiPSC_HLA_homozygous_haplobank",
            "home_route": "R3P-Open",
            "backup_routes": ["R2-Open"],
            "iip0069_reference_home_route": "R3P-Open",
            "allowed_routes": ["R3P-Open", "R2-Open"],
            "route_policy": "REGIONAL_DONOR_BANK_FALLBACK_NON_ACTIVE_IN_TRACK2_V2_HEADLINES",
            "route_note": "R3P-Open retrievable porous pouch primary with R2-Open porous pouch backup (unretrievable allogeneic Route 4 hard-held); optional regional matched volunteer donor-bank fallback outside active Track 2 v2 3-arm core and 5-arm staged odds",
            "hurdles_pct": None,
            "iip0069_t2a2_with_d_open_modular_pct": r69_t2a2_mod,
            "diploid_occupancy": None,
            "edits_summary": "HLA-homozygous matched volunteer donor bank + CXCL10::SERPINB9 + TBP::iCasp9",
            "declared_constructs": [
                "OHAPLO_TBP_ICASP9_CXCL10_SERPINB9_V1",
                "chr4:CXCL10_KI(SERPINB9)",
                "chr6:TBP_3UTR_EMCV-IRES_iCasp9",
            ],
            "safe_harbors": [
                "chr6:TBP (3' UTR non-selection knock-in)",
                "chr4:CXCL10 (biallelic SERPINB9 knock-in)",
                "Regional haplobank governance (IIP-0069)",
            ],
            "editor_chassis": "HLA-homozygous matched volunteer donor bank + CXCL10::SERPINB9 (K=2, B=0; IIP-0069 regional fallback)",
            "safety_switch": "TBP::iCasp9 (chr6)",
            "licence_status": "Optional regional matched volunteer donor-bank fallback from IIP-0069 (R3P-Open primary, R2-Open porous pouch backup; unretrievable allogeneic Route 4 hard-held); excluded from active Track 2 v2 3-arm core and 5-arm staged headline odds",
            "governing_iips": ["IIP-0069"],
        },
    ]

    open_staged_followons: list[dict[str, Any]] = [
        {
            "canonical_id": "O-miR-Open",
            "legacy_aliases": [],
            "track2_v2_arm_id": "O-miR-Open",
            "track": "open",
            "tier": "tier2_conditional_staged_followon",
            "anchor": "#spec-open-mir",
            "cell_origin": "allogeneic_hiPSC_fusion_free_B2M_miR_HLAG1",
            "home_route": str(ws7_5arm_marginals["O-miR-Open"]["home"]),
            "allowed_routes": list(ws7_5arm_marginals["O-miR-Open"]["routes"]),
            "route_policy": str(ws7_5arm_marginals["O-miR-Open"]["delta_attribution"]["routes"]["policy"]),
            "hurdles_pct": open_mir_hurdles,
            "standalone_pct": open_mir_standalone,
            "diploid_occupancy": dict(ws7_5arm_marginals["O-miR-Open"]["diploid_occupancy"]),
            "declared_constructs": list(ws7_5arm_marginals["O-miR-Open"]["declared_constructs"]),
            "deferred_deliverable": str(ws7_5arm_marginals["O-miR-Open"]["deferred_deliverable"]),
            "gating_condition": "Segregated in Tier-2 conditional 5-arm follow-on pending construction and verification of the deferred B2M-miR + unfused HLA-G1 donor",
            "governing_iips": ["IIP-0074", "IIP-0075", "IIP-0076"],
        },
        {
            "canonical_id": "Arm-Z-Open-EP",
            "legacy_aliases": [],
            "track2_v2_arm_id": "Arm-Z-Open-EP",
            "track": "open",
            "tier": "tier2_conditional_staged_followon",
            "anchor": "#spec-open-z",
            "cell_origin": "allogeneic_EnSC_open_access_US9476030B2_lapsed",
            "home_route": str(ws7_5arm_marginals["Arm-Z-Open-EP"]["home"]),
            "allowed_routes": list(ws7_5arm_marginals["Arm-Z-Open-EP"]["routes"]),
            "route_policy": str(ws7_5arm_marginals["Arm-Z-Open-EP"]["delta_attribution"]["routes"]["policy"]),
            "hurdles_pct": open_z_hurdles,
            "h4_model_1b_exact_pct": ws6_route_m1b["4A-OpenV3"],
            "standalone_pct": open_z_standalone,
            "diploid_occupancy": dict(ws7_5arm_marginals["Arm-Z-Open-EP"]["diploid_occupancy"]),
            "declared_constructs": list(ws7_5arm_marginals["Arm-Z-Open-EP"]["declared_constructs"]),
            "deferred_deliverable": str(ws7_5arm_marginals["Arm-Z-Open-EP"]["deferred_deliverable"]),
            "gating_condition": "Segregated in Tier-2 conditional 5-arm follow-on pending GATE-37 single-pass EnSC bank-stage lock and GATE-47 empirical perifusion & pressure-envelope qualification on 4A-OpenV3",
            "governing_iips": ["IIP-0073", "IIP-0074", "IIP-0075", "IIP-0076"],
        },
    ]

    for item in open_core_families + open_staged_followons:
        pid = item["track2_v2_arm_id"]
        if pid is None:  # Open-M retains its v1 identity.
            continue
        topology = gate_topo["arm_applicability_matrix"][item["canonical_id"]]
        require(topology["product_id"] == topology["track2_v2_arm_id"] == pid
                and set(item["allowed_routes"]) == set(topology["allowed_routes"]),
                f"Topology identity/route mismatch for {pid}")
        item["inherited_identity"] = _ws7_inherited_identity(pid, item["declared_constructs"])
        if pid in ("O-miR-Open", "Arm-Z-Open-EP"):
            item["identity_review"] = {
                "status": "HOLD_UNRESOLVED_INHERITANCE" if pid == "Arm-Z-Open-EP" else "HOLD_DEFERRED_DONOR",
                "additional_credit_pp": 0.0,
                "comparison_model": "IIP_0085_CLASS_0",
                "comparison_arm_id": "Arm-Z-Open" if pid == "Arm-Z-Open-EP" else "O-miR-Open",
                "comparison_immune_branch": "B2M_NULL" if pid == "Arm-Z-Open-EP" else "MHC1_POS",
                "comparison_regimen": "CLASS_0_BIOLOGIC_FREE",
            }

    # Reference Track (6 designs: Core 3 A/B/X + Staged 3 Y/D/Z) from wave6_canonical_arm_manifest.json + Pareto + Mega-Wave.
    w6_arms = w6_manifest["arms"]
    r72_ba = r72["booking_a_portfolio_verification"]
    design_a_standalone = _check_finite_number(r72_ba["design_a_standalone_pct"], "design_a_standalone_pct")
    require(abs(design_a_standalone - 26.9961) < 1e-6, "Design A standalone invariance check failed")

    ref_core_3: list[dict[str, Any]] = [
        {
            "canonical_id": "A",
            "selector": "A",
            "display_name": "Design A (Frozen Core Lead)",
            "track": "reference",
            "tier": "core_3_frozen",
            "anchor": "#spec-designa",
            "product_id": str(w6_arms["A"]["product_id"]),
            "v090_hygiene_candidate_id": str(w6_arms["A"]["v090_hygiene_candidate_id"]),
            "cell_origin": str(w6_arms["A"]["cell_origin"]),
            "loci": list(w6_arms["A"]["loci"]),
            "hla_state": str(w6_arms["A"]["hla_state"]),
            "complement_module": str(w6_arms["A"]["complement_module"]),
            "bystander_module": str(w6_arms["A"]["bystander_module"]),
            "safety_switch": str(w6_arms["A"]["safety_switch"]),
            "home_route": str(w6_arms["A"]["home_route"]),
            "allowed_routes": list(w6_arms["A"]["allowed_routes"]),
            "zero_drug": True,
            "frozen_firewall": True,
            "coated_route_leak_pp": _check_finite_number(r72_ba["design_a_coated_route_leak_pp"], "design_a_leak"),
            "standalone_pct": design_a_standalone,
            "layer1_grid_rank": int(ladder_by_step["DESIGN_A_LEAD_4LOCUS"]["rank"]),
            "layer1_composite_score": _check_finite_number(ladder_by_step["DESIGN_A_LEAD_4LOCUS"]["composite_score"], "A.composite"),
            "layer1_child_score": _check_finite_number(ladder_by_step["DESIGN_A_LEAD_4LOCUS"]["child_score"], "A.child"),
            "layer1_adult_score": _check_finite_number(ladder_by_step["DESIGN_A_LEAD_4LOCUS"]["adult_score"], "A.adult"),
        },
        {
            "canonical_id": "B",
            "selector": "B",
            "display_name": "Design B (Wave-6/Mega-Wave Core Comparator)",
            "track": "reference",
            "tier": "core_3",
            "anchor": "#spec-designb",
            "product_id": str(w6_arms["B"]["product_id"]),
            "cell_origin": str(w6_arms["B"]["cell_origin"]),
            "loci": list(w6_arms["B"]["loci"]),
            "hla_state": str(w6_arms["B"]["hla_state"]),
            "complement_module": str(w6_arms["B"]["complement_module"]),
            "bystander_module": str(w6_arms["B"]["bystander_module"]),
            "safety_switch": str(w6_arms["B"]["safety_switch"]),
            "home_route": str(w6_arms["B"]["home_route"]),
            "allowed_routes": list(w6_arms["B"]["allowed_routes"]),
            "active_anti_fbr_coating": "Passive drug-free <= 3.5 um linear zwitterionic polymer brush (IIP-0072; GATE-40 pirfenidone retired; GATE-41 deucravacitinib Track-1 cold-storage contingency only)",
            "ins_l82i_retired_by_iip0072": True,
            "historical_layer1_comparator": _historical_layer1_comparator("B", ladder_by_step),
        },
        {
            "canonical_id": "X",
            "selector": "X",
            "display_name": "Design X (HLA-C-Retained Core Challenger)",
            "track": "reference",
            "tier": "core_3",
            "anchor": "#spec-designx",
            "product_id": str(w6_arms["X"]["product_id"]),
            "cell_origin": str(w6_arms["X"]["cell_origin"]),
            "loci": list(w6_arms["X"]["loci"]),
            "hla_state": str(w6_arms["X"]["hla_state"]),
            "complement_module": str(w6_arms["X"]["complement_module"]),
            "bystander_module": str(w6_arms["X"]["bystander_module"]),
            "safety_switch": str(w6_arms["X"]["safety_switch"]),
            "home_route": str(w6_arms["X"]["home_route"]),
            "allowed_routes": list(w6_arms["X"]["allowed_routes"]),
            "distinct_from_open_design": "Open-C / X-Open-v2 (Track 2 open-access arm)",
            "ins_l82i_retired_by_iip0072": True,
            "historical_layer1_comparator": _historical_layer1_comparator("X", ladder_by_step),
        },
    ]

    ref_staged_3: list[dict[str, Any]] = [
        {
            "canonical_id": "Y",
            "selector": "Y",
            "display_name": "Design Y (Staged Hardened Allogeneic Arm)",
            "track": "reference",
            "tier": "staged_3_active_wave6_megawave",
            "anchor": "#spec-designy",
            "product_id": str(w6_arms["Y"]["product_id"]),
            "cell_origin": str(w6_arms["Y"]["cell_origin"]),
            "loci": list(w6_arms["Y"]["loci"]),
            "knockin_locus_count": int(w6_arms["Y"]["knockin_locus_count"]),
            "total_edited_locus_count": int(w6_arms["Y"]["total_edited_locus_count"]),
            "hla_state": str(w6_arms["Y"]["hla_state"]),
            "complement_module": str(w6_arms["Y"]["complement_module"]),
            "bystander_module": str(w6_arms["Y"]["bystander_module"]),
            "safety_switch": str(w6_arms["Y"]["safety_switch"]),
            "dual_switch_required_for_release": bool(w6_arms["Y"]["dual_switch_required_for_release"]),
            "home_route": str(w6_arms["Y"]["home_route"]),
            "allowed_routes": list(w6_arms["Y"]["allowed_routes"]),
            "active_anti_fbr_coating": "Drug-free <= 3.5 um non-crosslinked linear zwitterionic polymer brush (h_weq <= 4.67 um, IIP-0072; GATE-40 pirfenidone retired; GATE-41 deucravacitinib strictly Track-1 cold-storage contingency)",
            "ins_l82i_retired_by_iip0072": True,
            "retired_legacy_comparators": [
                "v0.8.0 hTMPK-F105Y/AZT (GATE-33 LEGACY_V080_COMPARATOR_ONLY; historical reference only, retired by IIP-0055 / GY-033)",
                "INS-L82I base edit (retired by IIP-0072 / DEC-154)",
                "GATE-40 pirfenidone coating (retired by IIP-0072 / GY-040)",
            ],
        },
        {
            "canonical_id": "D",
            "selector": "D1",
            "display_name": "Design D (Staged Autologous Lean-K2 Arm)",
            "track": "reference",
            "tier": "staged_3_active_wave6_megawave",
            "anchor": "#spec-designd",
            "product_id": str(w6_arms["D"]["product_id"]),
            "distinct_from_open_design": "Open-S / D-Open-v2 (Track 2 open-access arm)",
            "cell_origin": str(w6_arms["D"]["cell_origin"]),
            "loci": list(w6_arms["D"]["loci"]),
            "knockin_locus_count": int(w6_arms["D"]["knockin_locus_count"]),
            "total_edited_locus_count": int(w6_arms["D"]["total_edited_locus_count"]),
            "hla_state": str(w6_arms["D"]["hla_state"]),
            "complement_module": str(w6_arms["D"]["complement_module"]),
            "bystander_module": str(w6_arms["D"]["bystander_module"]),
            "safety_switch": str(w6_arms["D"]["safety_switch"]),
            "dual_switch_required_for_release": bool(w6_arms["D"]["dual_switch_required_for_release"]),
            "home_route": str(w6_arms["D"]["home_route"]),
            "allowed_routes": list(w6_arms["D"]["allowed_routes"]),
            "h2_held_fixed_default": 0.92,
            "h2_uncalibrated_conditional_sensitivity": _check_finite_number(r72_ba["design_d_h2_native_cap"], "D.h2_cap"),
            "ins_l82i_retired_by_iip0072": True,
            "retired_legacy_comparators": [
                "v0.8.0 hTMPK-F105Y/AZT (historical comparator only, IIP-0055 / GY-033)",
                "ACTB::huEGFRt (retired by IIP-0055 / GY-033)",
                "INS-L82I base edit (retired by IIP-0072 / DEC-154)",
            ],
        },
        {
            "canonical_id": "Z",
            "selector": "Z",
            "display_name": "Arm Z-EnSC (Staged Endoderm Stem-Cell Arm)",
            "track": "reference",
            "tier": "staged_3_active_wave6_megawave",
            "anchor": "#spec-designz",
            "product_id": str(w6_arms["Z"]["product_id"]),
            "distinct_from_open_design": "Arm-Z-Open-EP (Track 2 v2 open-access conditional follow-on arm)",
            "cell_origin": str(w6_arms["Z"]["cell_origin"]),
            "passage_ceiling_policy": str(w6_arms["Z"]["passage_ceiling_policy"]),
            "loci": list(w6_arms["Z"]["loci"]),
            "knockin_locus_count": int(w6_arms["Z"]["knockin_locus_count"]),
            "total_edited_locus_count": int(w6_arms["Z"]["total_edited_locus_count"]),
            "hla_state": str(w6_arms["Z"]["hla_state"]),
            "complement_module": str(w6_arms["Z"]["complement_module"]),
            "bystander_module": str(w6_arms["Z"]["bystander_module"]),
            "safety_switch": str(w6_arms["Z"]["safety_switch"]),
            "dual_switch_required_for_release": bool(w6_arms["Z"]["dual_switch_required_for_release"]),
            "home_route": str(w6_arms["Z"]["home_route"]),
            "allowed_routes": list(w6_arms["Z"]["allowed_routes"]),
            "ins_l82i_retired_by_iip0072": True,
        },
    ]

    retired_components: list[dict[str, Any]] = [
        {
            "component_id": "hTMPK",
            "label": "hTMPK-F105Y / AZT dividing-cell backup switch (GATE-33)",
            "status": "RETIRED_LEGACY_V080_COMPARATOR_ONLY",
            "retired_by_iip": "IIP-0055",
            "decision_id": "DEC-136",
            "graveyard_id": "GY-033",
            "allowed_context": "Historical v0.8.0 comparator reference only (GATE-33 LEGACY_V080_COMPARATOR_ONLY). Current Reference arms A, B, X and D use a single switch, Y and Z use dual switches. The Track 2 v2 three-arm core uses OpenSwitch-2. The current assignments do not establish prior use of hTMPK on any given arm.",
        },
        {
            "component_id": "INS-L82I",
            "label": "PE2max INS-L82I autoantigen base/prime edit",
            "status": "RETIRED_ACTIVE_PRIMARY_PATH",
            "retired_by_iip": "IIP-0072",
            "decision_id": "DEC-154",
            "graveyard_id": "GY-040",
            "allowed_context": "Historical Wave-6 Foundry v2.0 archive only; retired (Delta K = -1) across active Mega-Wave Track 1 simplified paths and Track 2.",
        },
        {
            "component_id": "GATE-40 pirfenidone",
            "label": "Local 14-day pirfenidone PLGA pouch coating (GATE-40)",
            "status": "PERMANENTLY_RETIRED_PRIMARY_PATH",
            "retired_by_iip": "IIP-0072",
            "decision_id": "DEC-154",
            "graveyard_id": "GY-040",
            "allowed_context": "Historical Wave-7 counterfactual and graveyard record only; replaced by drug-free <= 3.5 um linear zwitterionic polymer brush.",
        },
        {
            "component_id": "1.5 mm TMTD-alginate",
            "label": "1.5 mm TMTD-modified alginate microencapsulation spheres (SIG-001 class)",
            "status": "PERMANENTLY_BLOCKED",
            "retired_by_iip": "IIP-0072",
            "decision_id": "DEC-154",
            "graveyard_id": "GY-040",
            "allowed_context": "Graveyard negative-evidence block only (Krogh O2 vs 50.0 mL implant-volume catch-22).",
        },
        {
            "component_id": "ACTB::huEGFRt",
            "label": "ACTB::huEGFRt cetuximab-ADCC safety switch",
            "status": "PERMANENTLY_BLOCKED",
            "retired_by_iip": "IIP-0055",
            "decision_id": "DEC-136",
            "graveyard_id": "GY-033",
            "allowed_context": "Graveyard record only; replaced by ACTB::iCasp8 on Design D1b-Lean-K2 and OpenSwitch-2 on Track 2 v2.",
        },
        {
            "component_id": "TXNIP-KO",
            "label": "TXNIP knockout metabolic edit",
            "status": "PERMANENTLY_BLOCKED",
            "retired_by_iip": "IIP-0055",
            "decision_id": "DEC-136",
            "graveyard_id": "GY-026",
            "allowed_context": "Graveyard record only; purged from wetlab_endpoint_contract_v0.9.0.json under IIP-0055 / GY-026.",
        },
        {
            "component_id": "SHIELD v3.0",
            "label": "Track 2 Wave-2 de novo HLA-DQ8-InsB SHIELD v3.0 Fab candidates (0/6 passed)",
            "status": "PERMANENTLY_BLOCKED_ZERO_ODDS_CREDIT",
            "retired_by_iip": "IIP-0076",
            "decision_id": "DEC-158",
            "graveyard_id": "GY-041",
            "allowed_context": "Published Option-C negative data & GY-041 (G41-A) foundry protocol guardrail only; strictly 0.00 pp odds credit.",
        },
        {
            "component_id": "DONTEAT",
            "label": "Track 2 Wave-2 62-aa single-knuckle SIRPa miniprotein DONTEAT (failed 25 ns MD)",
            "status": "PERMANENTLY_BLOCKED_ZERO_ODDS_CREDIT",
            "retired_by_iip": "IIP-0076",
            "decision_id": "DEC-158",
            "graveyard_id": "GY-041",
            "allowed_context": "Published Option-C negative data & GY-041 (G41-C) foundry protocol guardrail only; strictly 0.00 pp odds credit.",
        },
        {
            "component_id": "FcCAP",
            "label": "Track 2 Wave-2 outer-CH2 FcCAP Fabs (0/3 passed; FcRn elbow crash)",
            "status": "PERMANENTLY_BLOCKED_ZERO_ODDS_CREDIT",
            "retired_by_iip": "IIP-0076",
            "decision_id": "DEC-158",
            "graveyard_id": "GY-041",
            "allowed_context": "Published Option-C negative data & GY-041 (G41-B) foundry protocol guardrail only; strictly 0.00 pp odds credit.",
        },
        {
            "component_id": "NKCALM",
            "label": "Track 2 Wave-2 E197-targeted NKCALM Fabs (0/5 passed; invariant CD94 sink)",
            "status": "PERMANENTLY_BLOCKED_ZERO_ODDS_CREDIT",
            "retired_by_iip": "IIP-0076",
            "decision_id": "DEC-158",
            "graveyard_id": "GY-041",
            "allowed_context": "Published Option-C negative data & GY-041 (G41-D) foundry protocol guardrail only; strictly 0.00 pp odds credit.",
        },
        {
            "component_id": "PMAIP1 KO",
            "label": "Unqualified PMAIP1 (NOXA) knockout (excluded via WS2 CRISPRi PMAIP1_KD myeloid rebound)",
            "status": "PERMANENTLY_BLOCKED_ZERO_ODDS_CREDIT",
            "retired_by_iip": "IIP-0076",
            "decision_id": "DEC-158",
            "graveyard_id": "GY-041",
            "allowed_context": "Graveyard GY-041 (G41-E) exclusion record only (noting WS2 modeled CRISPRi PMAIP1_KD knockdown); strictly 0.00 pp credit.",
        },
        {
            "component_id": "OpenFokI-Het-v2 [US-held]",
            "label": "OpenFokI-Het-v2 (Q531R) and OpenFokI-Het-v3 (S446D) heterodimer FokI variants",
            "status": "US_HELD_US10975393B2_US11827900B2",
            "retired_by_iip": "IIP-0075",
            "decision_id": "DEC-157",
            "graveyard_id": None,
            "allowed_context": "Segregated structural benchmark / ex-US-only pending written GATE-46-FTO-LEGAL counsel review; US clearance withdrawn; replaced by governed provisional primary OpenFokI-Het-v1 (0.00 pp pre-GATE-49 lift).",
        },
    ]

    # Odds snapshot strictly derived from on-disk receipts.
    w7_live = mw_receipt["live_baseline_parity"]["Wave7_6Arm_Central"]
    l0_core = iip58["master_wave6_2p20_2p24_portfolio_crosswalk"]["reachable_scenarios"]["L0_core_3arm"]
    ws7_43_2dp, ws7_43_full = _extract_ws7_43_keys(ws7)

    odds_snapshot = {
        "track1": {
            "staged_6arm_modular_headline_pct": _round2(_check_finite_number(w7_live["modular_exact"], "w7.mod")),
            "staged_6arm_modular_exact_pct": _check_finite_number(w7_live["modular_pct"], "w7.mod4"),
            "staged_6arm_modular_full_pct": _check_finite_number(w7_live["modular_exact"], "w7.mod_ex"),
            "staged_6arm_locked_pct": _round2(_check_finite_number(w7_live["locked_exact"], "w7.lock")),
            "staged_6arm_locked_exact_pct": _check_finite_number(w7_live["locked_pct"], "w7.lock4"),
            "staged_6arm_ceiling_pct": _round2(_check_finite_number(w7_live["ceiling_exact"], "w7.ceil")),
            "staged_6arm_ceiling_exact_pct": _check_finite_number(w7_live["ceiling_pct"], "w7.ceil4"),
            "drug_free_simplified_strict_gate28a_modular_pct": _round2(_check_finite_number(r72_ba["primary_drug_free_strict_gate28a_design_d_h2_0p92_held_modular_pct"], "df.strict")),
            "drug_free_simplified_strict_gate28a_exact_pct": _check_finite_number(r72_ba["primary_drug_free_strict_gate28a_design_d_h2_0p92_held_modular_pct"], "df.strict4"),
            "drug_free_simplified_strict_gate28a_locked_exact_pct": _check_finite_number(r72_ba["primary_drug_free_strict_gate28a_design_d_h2_0p92_held_locked_pct"], "df.strict_lock"),
            "drug_free_simplified_arch1_modular_pct": _round2(_check_finite_number(r72_ba["primary_drug_free_arch1_design_d_h2_0p92_held_modular_pct"], "df.arch1")),
            "drug_free_simplified_arch1_exact_pct": _check_finite_number(r72_ba["primary_drug_free_arch1_design_d_h2_0p92_held_modular_pct"], "df.arch14"),
            "drug_free_simplified_arch1_locked_exact_pct": _check_finite_number(r72_ba["primary_drug_free_arch1_design_d_h2_0p92_held_locked_pct"], "df.arch1_lock"),
            "regulated_gate28a_88_to_90_modular_pct": _round2(_check_finite_number(r72_ba["primary_live_gate28a_regulated_88_to_90_only_design_d_h2_0p92_held_modular_pct"], "g28a.mod")),
            "regulated_gate28a_88_to_90_exact_pct": _check_finite_number(r72_ba["primary_live_gate28a_regulated_88_to_90_only_design_d_h2_0p92_held_modular_pct"], "g28a.mod4"),
            "design_a_standalone_pct": design_a_standalone,
            "design_a_coated_route_leak_pp": _check_finite_number(r72_ba["design_a_coated_route_leak_pp"], "a.leak"),
            "gate28a_h1_allo_locked_pct": 88.0,
        },
        "core_3design_baseline": {
            "residual_phi": 0.0,
            "residual_phi_scope": "H2/H3_within_shared_ceilings_fixed_AX_route",
            "modular_pct": _round2(_check_finite_number(l0_core["modular_exact"], "l0.mod")),
            "modular_exact_pct": _check_finite_number(l0_core["modular_pct"], "l0.mod4"),
            "modular_full_pct": _check_finite_number(l0_core["modular_exact"], "l0.mod_ex"),
            "locked_pct": _round2(_check_finite_number(l0_core["locked_exact"], "l0.lock")),
            "locked_exact_pct": _check_finite_number(l0_core["locked_pct"], "l0.lock4"),
            "locked_full_pct": _check_finite_number(l0_core["locked_exact"], "l0.lock_ex"),
            "ceiling_pct": _round2(_check_finite_number(l0_core["ceiling_exact"], "l0.ceil")),
            "ceiling_exact_pct": _check_finite_number(l0_core["ceiling_pct"], "l0.ceil4"),
            "ceiling_full_pct": _check_finite_number(l0_core["ceiling_exact"], "l0.ceil_ex"),
        },
        "track2_v1_iip0069_reference": {
            "t2a1_d_open_only_modular_pct": _check_finite_number(r69_t2["scenarios"]["T2A-1"]["phi_0p50"]["modular_pct"], "r69.T2A-1"),
            "t2a2_d_open_plus_o_haplo_modular_pct": r69_t2a2_mod,
            "t2c3_x_eligible_fto13_excluded_pct": _check_finite_number(r69_t2["ancestry_patient_cure"]["T2C-3_x_eligible_vs_noX_pct"]["x_eligible_fto13_excluded_pct"], "r69.T2C3_e0"),
            "t2c3_no_x_fto13_excluded_pct": _check_finite_number(r69_t2["ancestry_patient_cure"]["T2C-3_x_eligible_vs_noX_pct"]["no_x_universal_fto13_excluded_pct"], "r69.T2C3_nox"),
        },
        "track2_v2_ws7_version": str(ws7["verifier_version"]),
        "track2_v2_ws7_portable_payload_sha256": str(ws7["portable_payload_sha256"]),
        "track2_v2_ws7_43_keys_2dp": ws7_43_2dp,
        "track2_v2_ws7_43_keys_full_precision": ws7_43_full,
    }

    shared_anchors: dict[str, str] = {
        "b2m_locus": "#spec-b2m",
        "ciita_locus": "#spec-ciita",
        "cxcl10_locus": "#spec-cxcl10",
        "aavs1_locus": "#spec-aavs1",
        "ins_locus": "#spec-ins",
        "tyk2_locus": "#spec-tyk2",
        "vascular_niche": "#spec-niche",
        "linear_zwitterionic_brush": "#spec-zwit",
        "omental_foldback_route4": "#spec-omentum",
        "active_o2_4a_openv3": "#spec-active-o2",
        "Open-S": "#spec-open-s",
        "Open-M": "#spec-open-m",
        "Open-C": "#spec-open-c",
        "Open-N": "#spec-open-n",
        "O-miR-Open": "#spec-open-mir",
        "Arm-Z-Open-EP": "#spec-open-z",
        "A": "#spec-designa",
        "B": "#spec-designb",
        "X": "#spec-designx",
        "Y": "#spec-designy",
        "D": "#spec-designd",
        "Z": "#spec-designz",
    }

    topology_gates = gate_topo.get("gates")
    require(isinstance(topology_gates, (list, dict)), "Missing gates in stage0_master_gate_topology_v0.9.1.json")

    counts = {
        "ceg_studies": ceg_studies,
        "ceg_empirical_studies": ceg_empirical,
        "ceg_non_empirical_studies": ceg_non_empirical,
        "ceg_arms": int(ceg_counts["arms"]),
        "ceg_outcomes": int(ceg_counts["outcomes"]),
        "ceg_links": int(ceg_counts["edges"]),
        "ceg_screened": int(ceg_counts["screened_records_total"]),
        **gy_counts,
        "pdb_structures_verified": pdb_verified,
        "alphafold_structures_verified": af_verified,
        "designs_grid_total": designs_grid_total,
        "designs_feasible": designs_feasible,
        "designs_blocked": designs_blocked,
        "published_designs_total": len(open_core_families) + len(ref_core_3) + len(ref_staged_3),
        "open_designs_count": len(open_core_families),
        "reference_designs_count": len(ref_core_3) + len(ref_staged_3),
        "track2_v2_staged_followon_count": len(open_staged_followons),
        "stage0_shadow_topology_gates_count": len(topology_gates),
        "stage0_shadow_topology_arms_count": len(gate_topo.get("arm_applicability_matrix", {})),
        "track2_governance_gates_added": len(gate_topo.get("release_wide_registry_invariants", {}).get("track2_governance_gates", [])),
    }

    registry: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "license": "CC-BY-4.0",
        "epistemic_notice": (
            "Unified public-safe computational blueprint specification registry compiled deterministically "
            "from authoritative on-disk OpenIslet JSON artifacts. All computational odds are transparent "
            "conditional engineering judgements assuming each staged design works as designed and passes "
            "its Stage-0 wet-lab, biophysical, and legal (GATE-46..50) checks prior to any human trial; "
            "they are not clinical cure probabilities. Strict Rule C3 clean-room compliant: zero raw "
            "AlphaGenome 2 numeric predictions and zero copyrighted article abstracts."
        ),
        "versioning": {
            "baseline_schema_version": "v0.8.0",
            "baseline_release_date": "2026-11-01",
            "latest_iip": gy043["amended_by_contribution_id"],
            "latest_decision": gy043["amended_by_decision_id"],
            "draft_revision": "v0.8.0-" + gy043["amended_by_contribution_id"].replace("-", "").lower(),
            "last_updated": gy043["amended_date_utc"],
        },
        "counts": counts,
        "design_catalog": {
            "open_track": {
                "core_public_families": open_core_families,
                "track2_v2_staged_followons": open_staged_followons,
                "ws3_public_safe_harbor_schema_version": str(ws3_pub["schema_version"]),
                "ws6_active_o2_patch_revision": str(ws6["patch_revision"]),
                "ws6_aggregate_device_status": str(ws7["ws6_4a_openv3_ingestion"]["aggregate_device_status"]),
            },
            "reference_track": {
                "core_3": ref_core_3,
                "staged_3": ref_staged_3,
                "wave6_manifest_schema_version": str(w6_manifest["schema_version"]),
            },
        },
        "retired_components": retired_components,
        "odds_snapshot": odds_snapshot,
        "shared_anchors": shared_anchors,
        "graveyard_catalog": graveyard_catalog,
        "source_sha256": source_sha256,
    }
    return registry


def serialize_registry(payload: Mapping[str, Any]) -> bytes:
    text = json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    require("\r" not in text, "Serialized registry contains CR byte")
    return text.encode("utf-8")


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Compile or verify data/protocols/blueprint_spec_registry.json from authoritative OpenIslet JSONs."
    )
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true", help="Compile and write data/protocols/blueprint_spec_registry.json")
    mode.add_argument("--check", action="store_true", help="Recompile in memory and verify byte-for-byte parity (zero disk writes)")
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1], help="OpenIslet repository root")
    args = parser.parse_args(argv)

    root = args.root.resolve()
    target = root / REGISTRY_RELPATH
    payload = compile_registry(root)
    compiled_bytes = serialize_registry(payload)
    compiled_sha = hashlib.sha256(compiled_bytes).hexdigest()

    if args.write:
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(compiled_bytes)
        print(
            f"[WROTE] {REGISTRY_RELPATH} | bytes={len(compiled_bytes)} | sha256={compiled_sha} | "
            f"designs={payload['counts']['published_designs_total']}+{payload['counts']['track2_v2_staged_followon_count']} | "
            f"graveyard={payload['counts']['graveyard_total']} | ws7_keys={len(payload['odds_snapshot']['track2_v2_ws7_43_keys_2dp'])}"
        )
        return 0

    existing_bytes = _read_bytes_lf(target)
    existing_sha = hashlib.sha256(existing_bytes).hexdigest()
    require(
        existing_bytes == compiled_bytes,
        f"REGISTRY_DRIFT: on-disk {REGISTRY_RELPATH} ({existing_sha}) != freshly compiled ({compiled_sha})",
    )
    print(
        f"[CHECK PASS] {REGISTRY_RELPATH} | Zero disk writes | bytes={len(existing_bytes)} | sha256={existing_sha} | "
        f"designs={payload['counts']['published_designs_total']}+{payload['counts']['track2_v2_staged_followon_count']} | "
        f"graveyard={payload['counts']['graveyard_total']} | ws7_keys={len(payload['odds_snapshot']['track2_v2_ws7_43_keys_2dp'])}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
