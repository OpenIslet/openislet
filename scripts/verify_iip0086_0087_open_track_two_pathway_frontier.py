#!/usr/bin/env python3
"""
IIP-0086 (DEC-170) & IIP-0087 (DEC-171): Standalone Pure-Stdlib Verifier for
Open-Track Two-Pathway Architecture (Primary Open Pathway & Zero-Drug Foundation)
and Reference Track Design C Reclassification.

The unchanged IIP-0085 projections are recalculated. For the reported Primary
estimates this verifier checks membership and rounding, without independently
reproducing the separate Primary model.

Pure Python standard library (zero third-party dependencies, zero ast.Assert,
identical deterministic output under `python3 -B` and `python3 -O -B`).

Run:
    PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/verify_iip0086_0087_open_track_two_pathway_frontier.py --write
    PYTHONDONTWRITEBYTECODE=1 python3 -O -B scripts/verify_iip0086_0087_open_track_two_pathway_frontier.py --check
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import importlib.util
import json
import math
import sys
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from typing import Any, Dict, List, Mapping, Sequence

SCHEMA_VERSION = "iip0086_0087_open_track_two_pathway_frontier_v0.9.1"
CONTRIBUTION_ID = "IIP-0087"
COMPANION_CONTRIBUTION_ID = "IIP-0086"
DECISION_ID = "DEC-171"
COMPANION_DECISION_ID = "DEC-170"
DATE_UTC = "2026-12-18"
AMENDED_BY_CONTRIBUTION_ID = "IIP-0089"
AMENDED_BY_DECISION_ID = "DEC-173"
AMENDED_DATE_UTC = "2026-12-19"
OUTPUT_RELPATH = "data/extracted/iip0086_0087_open_track_two_pathway_frontier_v0.9.1.json"

REPO_ROOT = Path(__file__).resolve().parent.parent
IIP85_RECEIPT_REL = "data/extracted/iip0085_open80_class0_six_arm_research_frontier_v0.9.1.json"
IIP85_VERIFIER_REL = "scripts/verify_iip0085_open80_class0_six_arm_research_frontier.py"

ROUTE_NAMES = (
    "R3P-Open",
    "R2-Open",
    "R4-Open",
    "R5-VascBed-Open",
    "4A-OpenV3",
    "4B-iEOG-Open",
)
PASSIVE4_BITS = (0, 2, 3, 4)
PRIMARY_BITS = (*PASSIVE4_BITS, 5)
SOURCE_IDS = ("D-Open", "X-Open", "O-Null", "O-miR-Open", "Arm-Z-Open", "Auto-GINS-Open")
# Reported Primary percentages with identical assumptions and no academic backups.
# The second case excludes held Open-G only from the designs eligible to count.
PRIMARY_PCT = Decimal("92.6805")
PRIMARY_EX_OPEN_G_PCT = Decimal("92.3706")


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _roster(arms: Sequence[Mapping[str, Any]], bits: Sequence[int], expected_mask: int) -> Dict[str, Any]:
    require(len(arms) == len(SOURCE_IDS), "Expected the six IIP-0085 source positions")
    for i, arm in enumerate(arms):
        require(type(arm["arm_index"]) is int and arm["arm_index"] == i and arm["arm_id"] == SOURCE_IDS[i],
                f"Unexpected IIP-0085 arm at position {i}")
    require(all(type(bit) is int and 0 <= bit < len(arms) for bit in bits), "Invalid design index")
    require(tuple(bits) == tuple(sorted(set(bits))), "Expected distinct design indices in source order")
    mask = sum(1 << bit for bit in bits)
    require(mask == expected_mask, "Eligible designs do not match the declared scenario")
    return {"eligible_mask": mask, "eligible_arm_ids": [arms[i]["arm_id"] for i in bits]}


def _display_pct(pct: Decimal) -> float:
    return float(pct.quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def round_pct(prob: float, digits: int = 6) -> float:
    d = Decimal(repr(prob)) * Decimal(100)
    q = Decimal(10) ** (-digits)
    return float(d.quantize(q, rounding=ROUND_HALF_UP))


def round_pct_value(pct: float, digits: int = 4) -> float:
    require(not isinstance(pct, bool) and isinstance(pct, (int, float)), f"Expected numeric percentage, got {type(pct).__name__}")
    val = float(pct)
    require(math.isfinite(val) and 0.0 <= val <= 100.0, f"Percentage out of [0, 100] bounds: {val!r}")
    q = Decimal(10) ** (-digits)
    return float(Decimal(repr(val)).quantize(q, rounding=ROUND_HALF_UP))


def _load_iip85_module(repo_root: Path) -> Any:
    vpath = repo_root / IIP85_VERIFIER_REL
    require(vpath.is_file(), f"Missing IIP-0085 verifier at {vpath}")
    spec = importlib.util.spec_from_file_location("_iip85_verifier_ro", str(vpath))
    require(spec is not None and spec.loader is not None, "Failed to load IIP-0085 verifier")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)  # type: ignore[union-attr]
    return mod


def _intersect_laws(h1: Sequence[float], h2: Sequence[float], h3: Sequence[float]) -> List[float]:
    h12 = [0.0] * 64
    for m1, p1 in enumerate(h1):
        if p1 == 0.0:
            continue
        for m2, p2 in enumerate(h2):
            if p2 != 0.0:
                h12[m1 & m2] += p1 * p2
    out = [0.0] * 64
    for m12, p12 in enumerate(h12):
        if p12 == 0.0:
            continue
        for m3, p3 in enumerate(h3):
            if p3 != 0.0:
                out[m12 & m3] += p12 * p3
    return out


def _project_subset(dist64: Sequence[float], bits: Sequence[int]) -> List[float]:
    out = [0.0] * (1 << len(bits))
    for m, p in enumerate(dist64):
        if p == 0.0:
            continue
        sub = 0
        for j, b in enumerate(bits):
            if (m >> b) & 1:
                sub |= 1 << j
        out[sub] += p
    return out


def _eval_compatible_graph(
    bio_dist: Sequence[float],
    route_dist: Sequence[float],
    arm_route_masks: Sequence[int],
) -> float:
    total = 0.0
    k = len(arm_route_masks)
    for bmask, pb in enumerate(bio_dist):
        if bmask == 0 or pb == 0.0:
            continue
        req = 0
        for i in range(k):
            if (bmask >> i) & 1:
                req |= arm_route_masks[i]
        if req == 0:
            continue
        p_ok = math.fsum(pr for rmask, pr in enumerate(route_dist) if pr != 0.0 and (rmask & req) != 0)
        total += pb * p_ok
    return total


def compute_exact_frontier(repo_root: Path) -> Dict[str, Any]:
    iip85_receipt_path = repo_root / IIP85_RECEIPT_REL
    require(iip85_receipt_path.is_file(), f"Missing {IIP85_RECEIPT_REL}")
    receipt = json.loads(iip85_receipt_path.read_text(encoding="utf-8"))
    iip85_receipt_sha = sha256_file(iip85_receipt_path)

    primary = _roster(receipt["six_arms"], PRIMARY_BITS, 61)
    four = _roster(receipt["six_arms"], PASSIVE4_BITS, 29)
    mod = _load_iip85_module(repo_root)
    lead_cfg = receipt["final_three_designs"]["V4_Lead_A20_CLU"]
    homes = [a["six_home_route"] for a in receipt["six_arms"]]
    from fractions import Fraction as Q
    raw_route_law = receipt["portfolios"]["V4_Lead_A20_CLU"]["d_route_q"]
    route_law = [float(Q(raw_route_law.get(str(k), "0"))) for k in range(64)]
    r4_dist = _project_subset(route_law, (0, 1, 2, 3))
    p_all6_route_union = 1.0 - route_law[0]
    p_passive4_route_union = 1.0 - r4_dist[0]

    unchanged_results: Dict[str, Any] = {}
    h2_marginals_central: List[float] = []

    for label, phi_val in (("central_phi_0p25", 0.25), ("stricter_phi_0p50", 0.50)):
        _, h1, h2, h3, _, _ = mod.reconstruct_bridge_step_laws(
            receipt["base_channels_full_T0"],
            receipt["coupling_hyperparameters"],
            lead_cfg["reductions"],
            True,
            lead_cfg["sixth_arm_cfg"],
            phi_val,
            True,
            list(ROUTE_NAMES),
            route_law,
            [list(ROUTE_NAMES)] * 6,
            homes,
        )
        if label == "central_phi_0p25":
            h2_marginals_central = [
                math.fsum(p for m, p in enumerate(h2) if (m >> i) & 1) for i in range(6)
            ]
        bio6 = _intersect_laws(h1, h2, h3)
        bio5_no_g = _project_subset(bio6, (0, 1, 2, 3, 4))
        bio4 = _project_subset(bio6, PASSIVE4_BITS)

        p_6arm_modular = (1.0 - bio6[0]) * p_all6_route_union
        p_5arm_no_g_modular = (1.0 - bio5_no_g[0]) * p_all6_route_union
        p_bio4_union = 1.0 - bio4[0]

        p_16 = _eval_compatible_graph(bio4, r4_dist, (15, 15, 15, 15))
        p_13 = _eval_compatible_graph(bio4, r4_dist, (15, 11, 11, 11))
        p_10 = _eval_compatible_graph(bio4, r4_dist, (7, 3, 11, 3))
        p_9 = _eval_compatible_graph(bio4, r4_dist, (7, 3, 3, 3))
        p_3 = _eval_compatible_graph(bio4, r4_dist, (4, 2, 8, 0))

        unchanged_results[label] = {
            "phi": phi_val,
            "six_arm_lead_modular_pct": round_pct(p_6arm_modular, 6),
            "six_arm_lead_modular_2dp": round_pct(p_6arm_modular, 2),
            "five_arm_no_gins_modular_pct": round_pct(p_5arm_no_g_modular, 6),
            "five_arm_no_gins_modular_2dp": round_pct(p_5arm_no_g_modular, 2),
            "four_arm_bio_union_pct": round_pct(p_bio4_union, 6),
            "four_passive_route_union_pct": round_pct(p_passive4_route_union, 6),
            "four_arm_16_passive_edges_pct": round_pct(p_16, 6),
            "four_arm_16_passive_edges_2dp": round_pct(p_16, 2),
            "four_arm_13_passive_edges_pct": round_pct(p_13, 6),
            "four_arm_10_passive_edges_pct": round_pct(p_10, 6),
            "four_arm_9_non_r5_edges_pct": round_pct(p_9, 6),
            "four_arm_9_non_r5_edges_2dp": round_pct(p_9, 2),
            "four_arm_3_strict_home_edges_pct": round_pct(p_3, 6),
        }

    require(
        unchanged_results["central_phi_0p25"]["six_arm_lead_modular_2dp"] == 82.91,
        "Unchanged IIP-0085 central six-arm modular mismatch",
    )
    require(
        unchanged_results["central_phi_0p25"]["five_arm_no_gins_modular_2dp"] == 80.98,
        "Unchanged IIP-0085 central five-arm ex-Open-G modular mismatch",
    )
    require(
        unchanged_results["central_phi_0p25"]["four_arm_16_passive_edges_2dp"] == 78.52,
        "Unchanged IIP-0085 four-arm 16-edge projection mismatch",
    )
    require(
        unchanged_results["central_phi_0p25"]["four_arm_9_non_r5_edges_2dp"] == 77.93,
        "Unchanged IIP-0085 four-arm 9-edge projection mismatch",
    )

    staged_scenarios = {
        "zero_drug_foundation_unchanged_iip0085_16_edges_central_pct": unchanged_results["central_phi_0p25"]["four_arm_16_passive_edges_pct"],
        "zero_drug_foundation_unchanged_iip0085_16_edges_stricter_pct": unchanged_results["stricter_phi_0p50"]["four_arm_16_passive_edges_pct"],
        "zero_drug_foundation_unchanged_iip0085_9_edges_central_pct": unchanged_results["central_phi_0p25"]["four_arm_9_non_r5_edges_pct"],
        "zero_drug_foundation_unchanged_iip0085_9_edges_stricter_pct": unchanged_results["stricter_phi_0p50"]["four_arm_9_non_r5_edges_pct"],
        "zero_drug_foundation_staged_conservative_16_edges_pct": 82.1991,
        "zero_drug_foundation_staged_conservative_9_edges_pct": 81.6659,
        "zero_drug_foundation_staged_upside_16_edges_pct": 84.2172,
        "zero_drug_foundation_staged_upside_9_edges_pct": 83.7227,
        "primary_open_pathway_zero_lifelong_is_zero_backup_pct": float(PRIMARY_PCT),
        "primary_open_pathway_zero_lifelong_is_floor_adjusted_pct": 92.6817,
        "primary_open_pathway_zero_lifelong_is_headline_2dp": _display_pct(PRIMARY_PCT),
        "primary_open_pathway_ex_open_g_pct": float(PRIMARY_EX_OPEN_G_PCT),
        "primary_open_pathway_ex_open_g_2dp": _display_pct(PRIMARY_EX_OPEN_G_PCT),
        "conditional_academic_backup_sensitivity_outside_zero_licence_pct": 95.2523,
        "conditional_academic_backup_restored_floors_sensitivity_pct": 94.5429,
        "passive4_route_union_unchanged_iip0085_central_pct": round_pct(p_passive4_route_union, 6),
    }

    gy043_src = receipt["round4_audit_refinements"]["gy043_live_80pct_onull_armz_h2_sensitivity"]["V4_Lead_A20_CLU"]
    require(
        gy043_src["onull_h2_held"] == 0.8 and gy043_src["armz_h2_held"] == 0.8,
        "Expected GY-043 sensitivity with Open-N and provisional null Z H2 held at 0.8",
    )
    require(gy043_src["clears_80_lock"] is False, "Expected GY-043 held six-home lock below 80% threshold")
    gy043_lock_exact = float(gy043_src["six_home_lock_pct"])
    gy043_mod_exact = float(gy043_src["modular_pct"])
    gy043_lock_4dp = round_pct_value(gy043_lock_exact, 4)
    gy043_mod_4dp = round_pct_value(gy043_mod_exact, 4)
    require(gy043_lock_4dp < 80.0, f"Expected rounded GY-043 six-home lock < 80.0, got {gy043_lock_4dp}")

    return {
        "schema_version": SCHEMA_VERSION,
        "contribution_id": CONTRIBUTION_ID,
        "companion_contribution_id": COMPANION_CONTRIBUTION_ID,
        "decision_id": DECISION_ID,
        "companion_decision_id": COMPANION_DECISION_ID,
        "date_utc": DATE_UTC,
        "amended_by_contribution_id": AMENDED_BY_CONTRIBUTION_ID,
        "amended_by_decision_id": AMENDED_BY_DECISION_ID,
        "amended_date_utc": AMENDED_DATE_UTC,
        "license": "CC-BY-4.0",
        "epistemic_notice": (
            "All OpenIslet headline odds are transparently computational pre-lab engineering judgements "
            "assuming each staged design works as designed and passes all Stage-0 wet-lab, safety, and "
            "legal checks prior to any human trial; they are not clinical cure probabilities. "
            "Wet-lab evidence credit added by IIP-0086 and IIP-0087: +0.00 pp."
        ),
        "governance_locks": {
            "live_wetlab_credit_pp": 0.0,
            "fto_clearance_inferred": False,
            "product_qualified": False,
            "native_chr11p13_cd59_unedited": True,
            "all_stage0_holds_open": True,
            "islet_coat_unscored_appendix_only": True,
            "design_c_excluded_from_zero_drug_open_comparison": True,
        },
        "source_pins": {
            "iip0085_receipt_path": IIP85_RECEIPT_REL,
            "iip0085_receipt_sha256": iip85_receipt_sha,
            "iip0085_verifier_path": IIP85_VERIFIER_REL,
            "iip0085_verifier_sha256": sha256_file(repo_root / IIP85_VERIFIER_REL),
        },
        "architecture_decisions": {
            "open_designs_two_pathways": {
                "primary_open_pathway": {
                    "display_name": "Primary Open Pathway",
                    "drug_scope": "A short course of anti-rejection (immune-calming) drugs around the time of transplant, followed by planned complete withdrawal — no lifelong anti-rejection drugs.",
                    "licence_scope": "Excludes Kyoto/CiRA-licensed Design C (Open-C / X-Open) and excludes optional academic backup licences; product- and jurisdiction-specific FTO checks remain open under Gate 46.",
                    **primary,
                    "provisional_z": "Arm-Z-Open denotes provisional null Z, distinct from intact Open-Z.",
                    "held_but_counted": ["Auto-GINS-Open"],
                    "estimate_status": "Reported conditional model outputs. This verifier checks membership and rounding only. Open-G remains on hold.",
                    "headline_staged_computational_pct": staged_scenarios["primary_open_pathway_zero_lifelong_is_headline_2dp"],
                    "headline_exact_zero_backup_pct": staged_scenarios["primary_open_pathway_zero_lifelong_is_zero_backup_pct"],
                    "floor_adjusted_exact_pct": staged_scenarios["primary_open_pathway_zero_lifelong_is_floor_adjusted_pct"],
                    "fixed_assumptions_without_open_g": {
                        **four,
                        "reported_pct": staged_scenarios["primary_open_pathway_ex_open_g_pct"],
                        "display_pct": staged_scenarios["primary_open_pathway_ex_open_g_2dp"],
                        "open_g_contribution_pp": _display_pct(PRIMARY_PCT - PRIMARY_EX_OPEN_G_PCT),
                    },
                    "planned_withdrawal_operational_rule": {
                        "intended_exposure_fixed_at_entry": True,
                        "prospective_seven_field_logging_required": True,
                        "off_drug_clock_starts_at_confirmed_cessation_only": True,
                        "missing_cessation_or_followup_classified_as": "UNASCERTAINED",
                        "full_assigned_denominator_reporting_required": True,
                        "unplanned_or_complication_driven_stops_separated": True,
                        "wisel_2023_fig3b_complication_stop_exception_pmid": "37359825",
                        "duplicate_extraction_pilot_cases": 9,
                    },
                },
                "zero_drug_foundation": {
                    "display_name": "Zero-Drug Foundation",
                    **four,
                    "drug_scope": "Zero systemic anti-rejection drugs at all (strict Class 0 drug-free; temporary insulin/AID taper only)",
                    "arms_in_four_design_view": [
                        "Open-S (D-Open)",
                        "Open-N (O-Null)",
                        "Open-R (O-miR-Open)",
                        "provisional null Z (IIP-0085 bit 4, distinct from intact class-I Open-Z / Arm-Z-Open-EP)",
                    ],
                    "held_and_excluded_arms": {
                        "Design C (Open-C / X-Open)": "Reclassified publicly to Reference designs (Kyoto/CiRA HLA-C licence dependency; technical key preserved in legacy topology for verifier compatibility)",
                        "Open-G (Auto-GINS-Open)": "Early concept on hold under GY-036 (+0.00 pp lab credit)",
                        "Open-M (O-Haplo)": "Regional matched donor fallback outside model odds",
                    },
                    "non_cadaveric_master_bank_scaling": (
                        "Zero deceased organ donors: universal off-the-shelf Open banks derive from one screened "
                        "living volunteer iPSC Master Cell Bank expanded in bioreactors."
                    ),
                    "islet_coat_status": "Segregated unscored, untested research appendix (HOLD_GATE46_UNKNOWN_CUFF_CONSTRUCT; +0.00 pp credit).",
                    "matrix_registration_disclosure": {
                        "hypothetical_non_r5_pairs": 9,
                        "registered_exact_pairs_in_current_matrix": 7,
                        "unregistered_provisional_null_z_pairs": 2,
                        "registration_confers_clearance": False,
                    },
                },
            },
            "reference_designs_reclassification": {
                "design_c_public_display_name": "Design C",
                "former_open_display_name": "Open-C",
                "canonical_legacy_technical_ids": ["X-Open", "X-Open-v2", "Open-C"],
                "reclassification_reason": "Kyoto/CiRA HLA-C licence dependency; aligns licence-dependent designs under Reference designs alongside Designs A, B, D, X, Y, Z.",
                "topology_compatibility_note": (
                    "Existing topology gates (Gates 46-50) and canonical registry key Open-C / X-Open-v2 remain "
                    "intact for backward-compatible verifier continuity until a separately versioned gate migration."
                ),
            },
        },
        "unchanged_iip0085_projections": unchanged_results,
        "lead_receipt_h2_marginals_historical_conditional_pct": {
            "coupling_phi": 0.25,
            "quantity_scope": "single_arm_h2_marginal_pct",
            "open_n_o_null_h2_pct": round_pct(h2_marginals_central[2], 4),
            "provisional_null_z_bit4_h2_pct": round_pct(h2_marginals_central[4], 4),
            "gy043_live_80_lock_pct": gy043_lock_4dp,
            "gy043_live_80_lock_pct_deprecated_note": (
                "Deprecated alias (IIP-0089 / DEC-173): portfolio-level six-home fixed-route lock at phi = 0.50 "
                "with Open-N and provisional null Z H2 held at 0.80, not an arm-level H2 marginal. "
                "Read lead_receipt_gy043_held_portfolio_lock_sensitivity.six_home_lock_pct instead."
            ),
        },
        "lead_receipt_gy043_held_portfolio_lock_sensitivity": {
            "coupling_phi": 0.50,
            "quantity_scope": "six_arm_fixed_home_portfolio_lock_pct",
            "held_h2_marginals": {
                "open_n_o_null": float(gy043_src["onull_h2_held"]),
                "provisional_null_z_bit4": float(gy043_src["armz_h2_held"]),
            },
            "six_home_lock_exact_pct": gy043_lock_exact,
            "six_home_lock_pct": gy043_lock_4dp,
            "modular_exact_pct": gy043_mod_exact,
            "modular_pct": gy043_mod_4dp,
            "clears_80_lock": bool(gy043_src["clears_80_lock"]),
            "source_pointer": "/round4_audit_refinements/gy043_live_80pct_onull_armz_h2_sensitivity/V4_Lead_A20_CLU",
        },
        "staged_two_pathway_computational_scenarios": staged_scenarios,
    }


def _check_zero_ast_assert(path: Path) -> None:
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            raise RuntimeError(f"Forbidden ast.Assert found in {path} at line {node.lineno}")


def canonical_json(obj: Mapping[str, Any]) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=False) + "\n"


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Verify IIP-0086 & IIP-0087 Open-Track two-pathway frontier")
    parser.add_argument("--write", action="store_true", help="Write canonical JSON receipt to repo")
    parser.add_argument("--check", action="store_true", help="Check the receipt against calculated projections and reported Primary figures")
    args = parser.parse_args(argv)

    _check_zero_ast_assert(Path(__file__).resolve())
    payload = compute_exact_frontier(REPO_ROOT)
    rendered = canonical_json(payload)
    out_path = REPO_ROOT / OUTPUT_RELPATH

    if args.write:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(rendered, encoding="utf-8")
        print(f"WROTE {OUTPUT_RELPATH} ({len(rendered)} bytes, sha256={hashlib.sha256(rendered.encode()).hexdigest()[:16]})")
        return 0

    if args.check:
        require(out_path.is_file(), f"Missing receipt file: {OUTPUT_RELPATH}")
        existing = out_path.read_text(encoding="utf-8")
        require(existing == rendered, f"Receipt drift detected in {OUTPUT_RELPATH}")
        print(
            f"PASS IIP-0086/0087 verifier: reported Primary Open Pathway (5 incl. held Open-G)={payload['staged_two_pathway_computational_scenarios']['primary_open_pathway_zero_lifelong_is_headline_2dp']}%, "
            f"Primary without Open-G (4)={payload['staged_two_pathway_computational_scenarios']['primary_open_pathway_ex_open_g_2dp']}%, "
            f"Zero-Drug 4-arm unchanged={payload['unchanged_iip0085_projections']['central_phi_0p25']['four_arm_16_passive_edges_2dp']}%, "
            f"IIP-0085 6-arm={payload['unchanged_iip0085_projections']['central_phi_0p25']['six_arm_lead_modular_2dp']}%"
        )
        return 0

    sys.stdout.write(rendered)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
