#!/usr/bin/env python3
"""
IIP-0078 / DEC-160: Interior Grid & Zero-Gap Continuous-Interval Verification of
`pw_base_scale` Layer-1 Rank-1 Invariance (Zero Mutation to scripts/rank_islet1_stacks.py).

Closes the endpoint-only verification gap identified in IIP-0078 (GitHub Issue #78):
  1. Replays `scripts/rank_islet1_stacks.py` read-only (SHA-256 pinned) across:
       - Declared `plausible_range` [0.05, 0.12] at step 0.005 (15 exact grid points,
         covering both endpoints, point estimate 0.08, and every 0.005 interior step),
       - Separately keyed `exploratory_replay_interval` [0.02, 0.20] at step 0.005
         (37 exact grid points, explicitly labelled EXPLORATORY_REPLAY_NOT_DECLARED_PLAUSIBLE_RANGE),
     restoring `COMPLETE_GATE_COEFFICIENT_REGISTRY` identically after replay.
  2. Proves ZERO rank flips across the CONTINUUM of every real `pw` in [0.05, 0.12]
     (140 sub-intervals [width 0.0005] over the 400 non-dominated competitors; 280 sub-intervals
     [width 0.00025] over ALL 479 feasible competitors), [0.02, 0.20] (720 sub-intervals
     [width 0.00025] non-dominated; 1,440 sub-intervals [width 0.000125] over ALL 479), AND the
     lower bridge [pw_crit + 1e-5, 0.02] (160 sub-intervals over ALL 479 competitors) via exact
     affine gate-logit extraction (`ell(pw) = pw * S + E`, verified to < 1e-12 against live
     evaluator calls at pw = 0.02, 0.05, 0.08, 0.12, 0.20), exact non-negative slope strict
     gate-wise dominance classification (79/479 feasible competitors strictly dominated for all
     pw >= 0), and conservative monotone sigmoid interval arithmetic with outward IEEE-754
     safety padding (1e-12).
  3. Bisects and live-verifies the exact degenerate low-pw crossover boundary `pw_crit`
     (~0.00399464, 12.5x below declared 0.05 and 5.0x below exploratory 0.02), demonstrating
     empirically why endpoint checks alone do not imply global rank-1 dominance for all pw > 0.

Pure-stdlib + zero-assert (-O -B safe). Run with:
  PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/verify_iip0078_pw_base_scale_rank_invariance.py --write-receipt
  PYTHONDONTWRITEBYTECODE=1 python3 -O -B scripts/verify_iip0078_pw_base_scale_rank_invariance.py --check
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
from typing import Any, Dict, List, Optional, Tuple

sys.dont_write_bytecode = True

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
RANK_SCRIPT_REL = "scripts/rank_islet1_stacks.py"
# The archived v0.9.1 receipt stays byte-for-byte intact. The current
# replay may differ only in its ranker provenance and derived digest.
ARCHIVED_RANKER_SHA256 = "80503de41a3cb8dce6cb070feda0cd5c3e586fa44fcb997b20f3b99b8f25cf85"
CURRENT_RANKER_SHA256 = "33da037ac21e7bc9db8755fa3a0e245878eba5974eb76477ab952b72aaa96124"
ARCHIVED_RECEIPT_SHA256 = "f0540c6bc0dd7290d5d2ee023828faffa1399dd7424bf7abf837560d6f31d590"
CURRENT_RECEIPT_SHA256 = "71549211e9b2044278086e8a8d101409c6b01cd6c4c13848c73dd8985117337f"
RANK_SCRIPT_SHA256_PIN = CURRENT_RANKER_SHA256
DEFAULT_RECEIPT_PATH = REPO_ROOT / "data" / "extracted" / "iip0078_pw_base_scale_rank_invariance_v0.9.1.json"

GATES = (
    "Gate1_Maturation_GSIS_and_Paracrine",
    "Gate2A_Allo_Adaptive_T_and_DSA_Stealth",
    "Gate2B_Autoimmune_T1D_Memory_and_Indirect_APC_Stealth",
    "Gate3_Innate_NK_Macrophage_and_IBMIR_Shield",
    "Gate4_Intrinsic_Cytokine_ER_Granzyme_and_Amyloid_Resilience",
    "Gate5_72h_Vascular_Oxygen_and_80yr_Safety",
)

DECLARED_STEP = 0.005
EXPLORATORY_INTERVAL = (0.02, 0.20)
EXPLORATORY_STEP = 0.005
DECLARED_CONTINUOUS_SUBINTERVALS = 140
EXPLORATORY_CONTINUOUS_SUBINTERVALS = 720
LOWER_BRIDGE_CONTINUOUS_SUBINTERVALS = 160
INTERVAL_SAFETY_PAD = 1e-12

_RANK_MOD_CACHE: Dict[Path, Any] = {}


def _strict_pairs_hook(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key detected: {k!r}")
        out[k] = v
    return out


def _reject_nonfinite_constant(token: str) -> Any:
    raise ValueError(f"Non-finite JSON constant rejected: {token!r}")


def _load_json_strict(path: Path) -> Any:
    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_strict_pairs_hook,
        parse_constant=_reject_nonfinite_constant,
    )


def _canonical_json(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False)


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    return _sha256_bytes(path.read_bytes())


def _sigmoid(x: float) -> float:
    if x >= 0.0:
        z = math.exp(-x)
        return 1.0 / (1.0 + z)
    z = math.exp(x)
    return z / (1.0 + z)


def _load_rank_module(repo_root: Path = REPO_ROOT) -> Tuple[Any, str, Optional[str]]:
    rank_path = (repo_root / RANK_SCRIPT_REL).resolve()
    if not rank_path.is_file():
        return None, "", f"Missing {rank_path}"
    digest = _sha256_file(rank_path)
    if digest != RANK_SCRIPT_SHA256_PIN:
        return None, digest, f"rank_islet1_stacks.py SHA-256 mismatch: expected {RANK_SCRIPT_SHA256_PIN}, got {digest}"
    if rank_path not in _RANK_MOD_CACHE:
        mod_name = f"openislet_rank_stacks_ro_{_sha256_bytes(str(rank_path).encode('utf-8'))[:16]}"
        spec = importlib.util.spec_from_file_location(mod_name, str(rank_path))
        if spec is None or spec.loader is None:
            return None, digest, f"Could not load module spec for {rank_path}"
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _RANK_MOD_CACHE[rank_path] = mod
    return _RANK_MOD_CACHE[rank_path], digest, None


def _build_grid_values(lo: float, hi: float, step: float) -> List[float]:
    n_steps = round((hi - lo) / step)
    if abs((lo + n_steps * step) - hi) > 1e-9 or n_steps <= 0:
        raise ValueError(f"Grid [{lo}, {hi}] is not evenly divisible by step {step}")
    return [round(lo + i * step, 6) for i in range(n_steps + 1)]


def _evaluate_grid(
    rank_mod: Any,
    profiles: Dict[str, Any],
    chassis_a_id: str,
    chassis_b_id: str,
    grid_vals: List[float],
) -> Dict[str, Any]:
    orig_pw = copy.deepcopy(rank_mod.COMPLETE_GATE_COEFFICIENT_REGISTRY["pw_base_scale"])
    points: List[Dict[str, Any]] = []
    first_flip: Optional[float] = None
    min_rank_a = 999999
    max_rank_a = 0
    min_margin_unrounded = math.inf
    min_margin_pw: Optional[float] = None
    min_margin_runner_up: Optional[str] = None
    try:
        for pw in grid_vals:
            rank_mod.COMPLETE_GATE_COEFFICIENT_REGISTRY["pw_base_scale"]["logit_value"] = float(pw)
            res = rank_mod.run_combinatorial_multi_gate_search(profiles)
            by_id = {c["combination_id"]: c for c in res}
            row_a = by_id[chassis_a_id]
            row_b = by_id[chassis_b_id]
            rank_a = int(row_a["global_rank_among_all_combinations"])
            min_rank_a = min(min_rank_a, rank_a)
            max_rank_a = max(max_rank_a, rank_a)
            if rank_a != 1 and first_flip is None:
                first_flip = float(pw)
            runner_up = res[1] if res[0]["combination_id"] == chassis_a_id else res[0]
            margin_u = float(row_a["composite_series_system_utility_unrounded"]) - float(
                runner_up["composite_series_system_utility_unrounded"]
            )
            if margin_u < min_margin_unrounded:
                min_margin_unrounded = margin_u
                min_margin_pw = float(pw)
                min_margin_runner_up = str(runner_up["combination_id"])
            points.append({
                "pw": float(pw),
                "scenario_a_rank": rank_a,
                "scenario_a_composite": float(row_a["composite_series_system_utility"]),
                "scenario_a_composite_unrounded": round(float(row_a["composite_series_system_utility_unrounded"]), 10),
                "runner_up_id": str(runner_up["combination_id"]),
                "runner_up_composite": float(runner_up["composite_series_system_utility"]),
                "runner_up_composite_unrounded": round(float(runner_up["composite_series_system_utility_unrounded"]), 10),
                "margin_unrounded": round(margin_u, 10),
                "scenario_b_rank": int(row_b["global_rank_among_all_combinations"]),
                "scenario_b_composite": float(row_b["composite_series_system_utility"]),
            })
    finally:
        rank_mod.COMPLETE_GATE_COEFFICIENT_REGISTRY["pw_base_scale"] = orig_pw

    return {
        "interval": [float(grid_vals[0]), float(grid_vals[-1])],
        "grid_step": round(grid_vals[1] - grid_vals[0], 6) if len(grid_vals) > 1 else 0.0,
        "n_grid_points": len(points),
        "scenario_a_min_rank": min_rank_a,
        "scenario_a_max_rank": max_rank_a,
        "scenario_a_rank1_at_every_grid_point": bool(first_flip is None and max_rank_a == 1),
        "first_pw_value_at_which_lead_changes": first_flip,
        "scenario_a_composite_at_low": points[0]["scenario_a_composite"],
        "scenario_a_composite_at_high": points[-1]["scenario_a_composite"],
        "scenario_b_rank_at_low": points[0]["scenario_b_rank"],
        "scenario_b_rank_at_high": points[-1]["scenario_b_rank"],
        "scenario_b_composite_at_low": points[0]["scenario_b_composite"],
        "scenario_b_composite_at_high": points[-1]["scenario_b_composite"],
        "min_unrounded_margin_over_runner_up": round(min_margin_unrounded, 10),
        "min_unrounded_margin_pw": min_margin_pw,
        "min_unrounded_margin_runner_up_id": min_margin_runner_up,
        "grid_points": points,
    }


def _compute_continuous_interval_proof(
    rank_mod: Any,
    profiles: Dict[str, Any],
    chassis_a_id: str,
    declared_interval: Tuple[float, float],
    exploratory_interval: Tuple[float, float],
) -> Dict[str, Any]:
    w_ped, w_adult = rank_mod._composite_utility_weights()
    orig_pw = copy.deepcopy(rank_mod.COMPLETE_GATE_COEFFICIENT_REGISTRY["pw_base_scale"])
    try:
        rank_mod.COMPLETE_GATE_COEFFICIENT_REGISTRY["pw_base_scale"]["logit_value"] = 0.0
        res0 = {c["combination_id"]: c for c in rank_mod.run_combinatorial_multi_gate_search(profiles) if c["is_feasible_candidate"]}
        rank_mod.COMPLETE_GATE_COEFFICIENT_REGISTRY["pw_base_scale"]["logit_value"] = 1.0
        res1 = {c["combination_id"]: c for c in rank_mod.run_combinatorial_multi_gate_search(profiles) if c["is_feasible_candidate"]}

        # Extract exact affine coefficients (S, E) per gate and pw-independent mfg penalty
        stacks: Dict[str, Tuple[List[float], List[float], List[float], List[float], float]] = {}
        for cid, c0 in res0.items():
            c1 = res1[cid]
            ped0 = c0["utility_pediatric_early_onset_t1d"]
            ped1 = c1["utility_pediatric_early_onset_t1d"]
            lad0 = c0["utility_adult_onset_lada"]
            lad1 = c1["utility_adult_onset_lada"]
            ped_E = [float(ped0["gate_logits_unrounded"][g]) for g in GATES]
            ped_S = [float(ped1["gate_logits_unrounded"][g]) - ped_E[i] for i, g in enumerate(GATES)]
            lad_E = [float(lad0["gate_logits_unrounded"][g]) for g in GATES]
            lad_S = [float(lad1["gate_logits_unrounded"][g]) - lad_E[i] for i, g in enumerate(GATES)]
            mfg = float(ped0["series_system_joint_survival_probability_unrounded"]) / math.prod(_sigmoid(e) for e in ped_E)
            stacks[cid] = (ped_S, ped_E, lad_S, lad_E, mfg)

        # Verify exact affine reconstruction across 5 live check points
        max_logit_err = 0.0
        max_comp_err = 0.0
        for pw_chk in (0.02, 0.05, 0.08, 0.12, 0.20):
            rank_mod.COMPLETE_GATE_COEFFICIENT_REGISTRY["pw_base_scale"]["logit_value"] = pw_chk
            res_chk = {c["combination_id"]: c for c in rank_mod.run_combinatorial_multi_gate_search(profiles) if c["is_feasible_candidate"]}
            for cid, (pS, pE, lS, lE, mfg) in stacks.items():
                cc = res_chk[cid]
                ped_c = cc["utility_pediatric_early_onset_t1d"]
                lad_c = cc["utility_adult_onset_lada"]
                for i, g in enumerate(GATES):
                    max_logit_err = max(max_logit_err, abs((pw_chk * pS[i] + pE[i]) - float(ped_c["gate_logits_unrounded"][g])))
                    max_logit_err = max(max_logit_err, abs((pw_chk * lS[i] + lE[i]) - float(lad_c["gate_logits_unrounded"][g])))
                comp_exact = (
                    w_ped * mfg * math.prod(_sigmoid(pw_chk * pS[i] + pE[i]) for i in range(6))
                    + w_adult * mfg * math.prod(_sigmoid(pw_chk * lS[i] + lE[i]) for i in range(6))
                )
                max_comp_err = max(max_comp_err, abs(comp_exact - float(cc["composite_series_system_utility_unrounded"])))

        # Gate-wise strict dominance classification for all pw >= 0 (exact non-negative slope & intercept margins, zero slope slack)
        a_params = stacks[chassis_a_id]
        apS, apE, alS, alE, am = a_params
        strictly_dominated: List[str] = []
        non_dominated: List[str] = []
        for cid, (pS, pE, lS, lE, m) in stacks.items():
            if cid == chassis_a_id:
                continue
            weak_ge = (
                am >= m - 1e-15
                and all(apS[i] >= pS[i] and apE[i] >= pE[i] for i in range(6))
                and all(alS[i] >= lS[i] and alE[i] >= lE[i] for i in range(6))
            )
            strict_gt = (
                am > m + 1e-12
                or any(apE[i] > pE[i] + 1e-12 or alE[i] > lE[i] + 1e-12 for i in range(6))
            )
            if weak_ge and strict_gt:
                strictly_dominated.append(cid)
            else:
                non_dominated.append(cid)

        def _interval_bounds(params: Tuple[List[float], List[float], List[float], List[float], float], a: float, b: float) -> Tuple[float, float]:
            pS, pE, lS, lE, m = params
            p_lo = p_hi = l_lo = l_hi = m
            for i in range(6):
                va, vb = _sigmoid(a * pS[i] + pE[i]), _sigmoid(b * pS[i] + pE[i])
                if pS[i] >= 0.0:
                    p_lo *= va
                    p_hi *= vb
                else:
                    p_lo *= vb
                    p_hi *= va
                va2, vb2 = _sigmoid(a * lS[i] + lE[i]), _sigmoid(b * lS[i] + lE[i])
                if lS[i] >= 0.0:
                    l_lo *= va2
                    l_hi *= vb2
                else:
                    l_lo *= vb2
                    l_hi *= va2
            return (w_ped * p_lo + w_adult * l_lo) - INTERVAL_SAFETY_PAD, (w_ped * p_hi + w_adult * l_hi) + INTERVAL_SAFETY_PAD

        def _prove_interval(lo: float, hi: float, n_sub: int, competitor_ids: List[str]) -> Dict[str, Any]:
            step = (hi - lo) / n_sub
            worst_gap = math.inf
            worst_sub = [lo, lo + step]
            worst_cid = ""
            for k in range(n_sub):
                a = lo + k * step
                b = hi if k == n_sub - 1 else lo + (k + 1) * step
                a_lo, _ = _interval_bounds(a_params, a, b)
                best_hi = -1.0
                best_cid = ""
                for cid in competitor_ids:
                    _, c_hi = _interval_bounds(stacks[cid], a, b)
                    if c_hi > best_hi:
                        best_hi = c_hi
                        best_cid = cid
                gap = a_lo - best_hi
                if gap < worst_gap:
                    worst_gap = gap
                    worst_sub = [round(a, 8), round(b, 8)]
                    worst_cid = best_cid
            return {
                "interval": [lo, hi],
                "subintervals": n_sub,
                "subinterval_width": round(step, 8),
                "competitors_checked": len(competitor_ids),
                "proved_strictly_rank1_everywhere_in_continuum": bool(worst_gap > 0.0),
                "min_conservative_interval_gap_unrounded": round(worst_gap, 10),
                "tightest_subinterval": worst_sub,
                "tightest_competitor_id": worst_cid,
            }

        all_other_ids = [cid for cid in stacks if cid != chassis_a_id]
        proof_decl_nondom = _prove_interval(declared_interval[0], declared_interval[1], DECLARED_CONTINUOUS_SUBINTERVALS, non_dominated)
        proof_decl_all = _prove_interval(declared_interval[0], declared_interval[1], DECLARED_CONTINUOUS_SUBINTERVALS * 2, all_other_ids)
        proof_expl_nondom = _prove_interval(exploratory_interval[0], exploratory_interval[1], EXPLORATORY_CONTINUOUS_SUBINTERVALS, non_dominated)
        proof_expl_all = _prove_interval(exploratory_interval[0], exploratory_interval[1], EXPLORATORY_CONTINUOUS_SUBINTERVALS * 2, all_other_ids)

        # Bisect exact low-pw crossover boundary pw_crit in [0.0005, 0.015] and live-verify at pw_crit +/- 1e-5
        def _exact_eval(params: Tuple[List[float], List[float], List[float], List[float], float], pw: float) -> float:
            pS, pE, lS, lE, m = params
            return (
                w_ped * m * math.prod(_sigmoid(pw * pS[i] + pE[i]) for i in range(6))
                + w_adult * m * math.prod(_sigmoid(pw * lS[i] + lE[i]) for i in range(6))
            )

        lo_c, hi_c = 0.0005, 0.015
        for _ in range(60):
            mid = 0.5 * (lo_c + hi_c)
            if _exact_eval(a_params, mid) > max(_exact_eval(stacks[cid], mid) for cid in non_dominated):
                hi_c = mid
            else:
                lo_c = mid
        pw_crit = hi_c
        crossover_winner = max(non_dominated, key=lambda cid: _exact_eval(stacks[cid], lo_c))

        # Live confirmation right below and right above pw_crit
        rank_mod.COMPLETE_GATE_COEFFICIENT_REGISTRY["pw_base_scale"]["logit_value"] = pw_crit - 1e-5
        res_below = rank_mod.run_combinatorial_multi_gate_search(profiles)
        rank_below = {c["combination_id"]: c for c in res_below}[chassis_a_id]["global_rank_among_all_combinations"]
        winner_below = res_below[0]["combination_id"]

        rank_mod.COMPLETE_GATE_COEFFICIENT_REGISTRY["pw_base_scale"]["logit_value"] = pw_crit + 1e-5
        res_above = rank_mod.run_combinatorial_multi_gate_search(profiles)
        rank_above = {c["combination_id"]: c for c in res_above}[chassis_a_id]["global_rank_among_all_combinations"]
        winner_above = res_above[0]["combination_id"]

        def _prove_interval_adaptive(
            lo: float, hi: float, init_sub: int, competitor_ids: List[str], max_depth: int = 16
        ) -> Dict[str, Any]:
            step = (hi - lo) / init_sub
            work: List[Tuple[float, float, int]] = [
                (lo + k * step, hi if k == init_sub - 1 else lo + (k + 1) * step, 0) for k in range(init_sub)
            ]
            leaves_checked = 0
            max_depth_used = 0
            worst_gap = math.inf
            worst_sub = [lo, hi]
            worst_cid = ""
            while work:
                a, b, depth = work.pop()
                a_lo, _ = _interval_bounds(a_params, a, b)
                best_hi = -1.0
                best_cid = ""
                for cid in competitor_ids:
                    _, c_hi = _interval_bounds(stacks[cid], a, b)
                    if c_hi > best_hi:
                        best_hi = c_hi
                        best_cid = cid
                gap = a_lo - best_hi
                if gap <= 0.0 and depth < max_depth:
                    mid = 0.5 * (a + b)
                    work.append((mid, b, depth + 1))
                    work.append((a, mid, depth + 1))
                    continue
                leaves_checked += 1
                max_depth_used = max(max_depth_used, depth)
                if gap < worst_gap:
                    worst_gap = gap
                    worst_sub = [round(a, 10), round(b, 10)]
                    worst_cid = best_cid
            return {
                "interval": [lo, hi],
                "initial_subintervals": init_sub,
                "adaptive_leaves_verified": leaves_checked,
                "max_bisection_depth_used": max_depth_used,
                "competitors_checked": len(competitor_ids),
                "proved_strictly_rank1_everywhere_in_continuum": bool(worst_gap > 0.0),
                "min_conservative_interval_gap_unrounded": round(worst_gap, 12),
                "tightest_subinterval": worst_sub,
                "tightest_competitor_id": worst_cid,
            }

        # Continuous interval proof closing the bridge [pw_crit + 1e-5, 0.02] across ALL 479 feasible competitors
        proof_bridge_above_crit = _prove_interval_adaptive(
            round(pw_crit + 1e-5, 8),
            exploratory_interval[0],
            LOWER_BRIDGE_CONTINUOUS_SUBINTERVALS,
            all_other_ids,
        )
    finally:
        rank_mod.COMPLETE_GATE_COEFFICIENT_REGISTRY["pw_base_scale"] = orig_pw

    return {
        "feasible_stacks_total": len(stacks),
        "strictly_gatewise_dominated_for_all_pw_ge_0": len(strictly_dominated),
        "non_dominated_competitors": len(non_dominated),
        "affine_reconstruction_max_logit_error": max_logit_err,
        "affine_reconstruction_max_composite_error": max_comp_err,
        "affine_reconstruction_verified_lt_1e12": bool(max_logit_err < 1e-12 and max_comp_err < 1e-12),
        "ieee754_outward_safety_pad": INTERVAL_SAFETY_PAD,
        "declared_plausible_range_nondominated_proof": proof_decl_nondom,
        "declared_plausible_range_all_479_proof": proof_decl_all,
        "exploratory_interval_nondominated_proof": proof_expl_nondom,
        "exploratory_interval_all_479_proof": proof_expl_all,
        "bridge_above_crit_to_0p02_all_479_proof": proof_bridge_above_crit,
        "exact_lower_crossover_pw_crit": round(pw_crit, 8),
        "crossover_winner_below_pw_crit": crossover_winner,
        "live_crossover_check_below_pw_crit_minus_1e5": {
            "pw": round(pw_crit - 1e-5, 8),
            "scenario_a_rank": int(rank_below),
            "rank1_combination_id": str(winner_below),
            "flip_confirmed": bool(rank_below > 1 and winner_below == crossover_winner),
        },
        "live_crossover_check_above_pw_crit_plus_1e5": {
            "pw": round(pw_crit + 1e-5, 8),
            "scenario_a_rank": int(rank_above),
            "rank1_combination_id": str(winner_above),
            "lead_confirmed": bool(rank_above == 1 and winner_above == chassis_a_id),
        },
    }


def run_verification(repo_root: Path = REPO_ROOT) -> Dict[str, Any]:
    rank_mod, rank_sha, rank_err = _load_rank_module(repo_root)
    if rank_err is not None or rank_mod is None:
        return {"all_checks_passed": False, "error": rank_err, "rank_islet1_stacks_sha256": rank_sha}

    _, studies, omics = rank_mod.load_inputs()
    profiles = rank_mod.build_target_evidence_profiles(studies, omics)
    base = rank_mod.run_combinatorial_multi_gate_search(profiles)
    chassis_a_id = str(base[0]["combination_id"])
    chassis_b_id = str(base[24]["combination_id"])

    pw_entry = rank_mod.COMPLETE_GATE_COEFFICIENT_REGISTRY["pw_base_scale"]
    point_est = float(pw_entry["logit_value"])
    decl_lo, decl_hi = float(pw_entry["plausible_range"][0]), float(pw_entry["plausible_range"][1])

    decl_vals = _build_grid_values(decl_lo, decl_hi, DECLARED_STEP)
    expl_vals = _build_grid_values(EXPLORATORY_INTERVAL[0], EXPLORATORY_INTERVAL[1], EXPLORATORY_STEP)

    decl_grid = _evaluate_grid(rank_mod, profiles, chassis_a_id, chassis_b_id, decl_vals)
    decl_grid["interval_status"] = "DECLARED_PLAUSIBLE_RANGE"
    expl_grid = _evaluate_grid(rank_mod, profiles, chassis_a_id, chassis_b_id, expl_vals)
    expl_grid["interval_status"] = "EXPLORATORY_REPLAY_NOT_DECLARED_PLAUSIBLE_RANGE"

    cont_proof = _compute_continuous_interval_proof(
        rank_mod, profiles, chassis_a_id, (decl_lo, decl_hi), EXPLORATORY_INTERVAL
    )

    checks = [
        ("rank_script_sha256_intact", rank_sha == RANK_SCRIPT_SHA256_PIN),
        ("declared_grid_all_rank1", decl_grid["scenario_a_rank1_at_every_grid_point"] is True),
        ("declared_grid_no_flip", decl_grid["first_pw_value_at_which_lead_changes"] is None),
        ("exploratory_grid_all_rank1", expl_grid["scenario_a_rank1_at_every_grid_point"] is True),
        ("exploratory_grid_no_flip", expl_grid["first_pw_value_at_which_lead_changes"] is None),
        ("exploratory_endpoints_match_prose", expl_grid["scenario_a_composite_at_low"] == 0.0293 and expl_grid["scenario_a_composite_at_high"] == 0.4453),
        ("affine_reconstruction_exact", cont_proof["affine_reconstruction_verified_lt_1e12"] is True),
        ("continuous_declared_nondom_proved", cont_proof["declared_plausible_range_nondominated_proof"]["proved_strictly_rank1_everywhere_in_continuum"] is True),
        ("continuous_declared_all479_proved", cont_proof["declared_plausible_range_all_479_proof"]["proved_strictly_rank1_everywhere_in_continuum"] is True),
        ("continuous_exploratory_nondom_proved", cont_proof["exploratory_interval_nondominated_proof"]["proved_strictly_rank1_everywhere_in_continuum"] is True),
        ("continuous_exploratory_all479_proved", cont_proof["exploratory_interval_all_479_proof"]["proved_strictly_rank1_everywhere_in_continuum"] is True),
        ("continuous_bridge_above_crit_to_0p02_all479_proved", cont_proof["bridge_above_crit_to_0p02_all_479_proof"]["proved_strictly_rank1_everywhere_in_continuum"] is True),
        ("live_crossover_below_verified", cont_proof["live_crossover_check_below_pw_crit_minus_1e5"]["flip_confirmed"] is True),
        ("live_crossover_above_verified", cont_proof["live_crossover_check_above_pw_crit_plus_1e5"]["lead_confirmed"] is True),
        ("registry_restored_cleanly", float(rank_mod.COMPLETE_GATE_COEFFICIENT_REGISTRY["pw_base_scale"]["logit_value"]) == point_est),
    ]

    payload: Dict[str, Any] = {
        "schema_version": "iip0078_pw_base_scale_rank_invariance_v0.9.1",
        "iip_id": "IIP-0078",
        "decision_id": "DEC-160",
        "github_issue": 78,
        "live_odds_delta_pp": 0.0,
        "rank_islet1_stacks_path": RANK_SCRIPT_REL,
        "rank_islet1_stacks_sha256": rank_sha,
        "mutates_rank_islet1_stacks": False,
        "scenario_a_combination_id": chassis_a_id,
        "scenario_b_combination_id": chassis_b_id,
        "pw_base_scale_point_estimate": point_est,
        "declared_plausible_range": [decl_lo, decl_hi],
        "scenario_a_rank1_at_every_grid_point": decl_grid["scenario_a_rank1_at_every_grid_point"],
        "first_pw_value_at_which_lead_changes": decl_grid["first_pw_value_at_which_lead_changes"],
        "declared_plausible_range_grid": decl_grid,
        "exploratory_replay_interval_grid": expl_grid,
        "continuous_interval_proof": cont_proof,
        "checks": [{"check_id": k, "passed": bool(v)} for k, v in checks],
        "checks_passed": sum(1 for _, v in checks if v),
        "checks_total": len(checks),
        "all_checks_passed": all(v for _, v in checks),
    }
    payload["receipt_sha256"] = _sha256_bytes(_canonical_json(payload).encode("utf-8"))
    return payload


def _ranker_successor(archive: bytes) -> bytes:
    """Derive the only admissible current receipt from fixed historical evidence."""
    if _sha256_bytes(archive) != ARCHIVED_RECEIPT_SHA256:
        raise ValueError("Historical receipt byte mismatch")
    receipt = json.loads(archive)
    row = receipt
    for field in ("rank_islet1_stacks_sha256",):
        if row[field] != ARCHIVED_RANKER_SHA256:
            raise ValueError("Unexpected archived ranker")
        row[field] = CURRENT_RANKER_SHA256
    del receipt["receipt_sha256"]
    receipt["receipt_sha256"] = _sha256_bytes(_canonical_json(receipt).encode("utf-8"))
    data = (json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n").encode("utf-8")
    if _sha256_bytes(data) != CURRENT_RECEIPT_SHA256:
        raise ValueError("Successor receipt byte mismatch")
    return data


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(allow_abbrev=False, description="IIP-0078 / DEC-160 pw_base_scale interior grid & continuous-interval verifier")
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--check", action="store_true", help="Run full verification and compare against pinned receipt")
    action.add_argument("--write-receipt", action="store_true", help="Write a separate .successor.json, preserving v0.9.1")
    args = parser.parse_args(argv)

    receipt = run_verification()
    serialized = json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n"
    if args.write_receipt:
        if _ranker_successor(DEFAULT_RECEIPT_PATH.read_bytes()) != serialized.encode("utf-8"):
            raise ValueError("Unverified ranker replay")
        target = DEFAULT_RECEIPT_PATH.with_suffix(".successor.json")
        if target.exists() and target.samefile(DEFAULT_RECEIPT_PATH):
            raise ValueError("Historical receipt is immutable")
        target.write_text(serialized, encoding="utf-8")
    ok = bool(receipt.get("all_checks_passed"))
    if args.check:
        if not DEFAULT_RECEIPT_PATH.is_file():
            ok = False
            print(f"ERROR: Missing pinned receipt at {DEFAULT_RECEIPT_PATH}", file=sys.stderr)
        else:
            try:
                pinned = _load_json_strict(DEFAULT_RECEIPT_PATH)
                body = {k: v for k, v in pinned.items() if k != "receipt_sha256"}
                body_sha = _sha256_bytes(_canonical_json(body).encode("utf-8"))
                if body_sha != pinned.get("receipt_sha256"):
                    ok = False
                    print("ERROR: Pinned receipt body hash does not match receipt_sha256!", file=sys.stderr)
                elif _ranker_successor(DEFAULT_RECEIPT_PATH.read_bytes()) != serialized.encode("utf-8"):
                    ok = False
                    print("ERROR: Live receipt diverges from pinned receipt on disk!", file=sys.stderr)
            except Exception as exc:
                ok = False
                print(f"ERROR: Failed to parse pinned receipt: {exc}", file=sys.stderr)
    print(json.dumps({
        "iip_id": receipt.get("iip_id"),
        "decision_id": receipt.get("decision_id"),
        "all_checks_passed": ok,
        "checks_passed": receipt.get("checks_passed"),
        "checks_total": receipt.get("checks_total"),
        "exact_lower_crossover_pw_crit": receipt.get("continuous_interval_proof", {}).get("exact_lower_crossover_pw_crit"),
        "receipt_sha256": receipt.get("receipt_sha256"),
    }, indent=2, sort_keys=True))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
