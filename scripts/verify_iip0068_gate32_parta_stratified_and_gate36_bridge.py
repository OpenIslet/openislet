#!/usr/bin/env python3
"""
Standalone Zero-LIMS-Touch Executable Verifier for IIP-0068 / DEC-149 / GATE-45:
Gate 32 Part A Operational Unblocked Definition, Stratified On-Target Clopper-Pearson
Adjudication, Clonal DR/DP Non-Specific Suppression Guard, Class-II CD4+ Unrelated-
Recall Specificity Control, and Full v2_round5_unified Gate 32 -> Gate 36 Bridge.

Addresses community Issue #68 (hardened through an independent adversarial red-team
subagent audit closing 13 findings):
  - Rejects Draft Proposal 2's biologically invalid off-target Part A ceiling (keeping
    off-target deterministic lines strictly non-adjudicating while reserving repertoire-
    wide off-target escape adjudication to Part B across >= 6 valid primary T1D donors).
  - Enforces operational per-line '< 70.0%' unblocked definition via raw line vectors,
    balanced on-target group sizing + per-group <= 25% escape cap + pooled U95 <= 0.30,
    positive baseline responsiveness, DR/DP clonal non-specific suppression guard,
    100% 1:1 valid-Part-B-donor coverage on MHC-Class-II CD4+ unrelated recall (rejecting
    Class-I-only CEF pools, unknown donor IDs, and >1.0 stimulatory masking), log-space
    overflow-safe Clopper-Pearson math, and full 14+5-field v2_round5_unified Gate 36
    bridge tested end-to-end against verify_iip0057.evaluate_gate34_shield_sel.

Pure Python stdlib. Deterministic under -B and -O -B. Zero wetlab_contract imports.
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import importlib.util
import json
import math
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Tuple

ROOT = Path(__file__).resolve().parent.parent
SIDE_CONTRACT_PATH = (
    ROOT / "data" / "protocols" / "iip0068_gate32_parta_stratified_and_gate36_bridge_side_contract_v0.9.0.json"
)
DEFAULT_RECEIPT_PATH = (
    ROOT / "data" / "extracted" / "iip0068_gate32_parta_stratified_and_gate36_bridge_verification_v0.9.0.json"
)

CONTRIBUTION_ID = "IIP-0068"
DECISION_ID = "DEC-149"
GATE_ID = "GATE-45"
FLOAT_EPS = 1e-9

ON_TARGET_GROUPS = (
    "on_target_dq25_hip11",
    "on_target_dq8_insb923_r2",
    "on_target_dq8_insb923_r3",
)
OFF_TARGET_GROUPS = (
    "nontarget_dq_cpep_or_insa",
    "hla_dr_islet_hip_or_drb4",
    "hla_dp_islet_proinsulin",
)
CLONAL_DR_DP_GROUPS = (
    "hla_dr_islet_hip_or_drb4",
    "hla_dp_islet_proinsulin",
)
ALL_PART_A_GROUPS = ON_TARGET_GROUPS + OFF_TARGET_GROUPS


def _is_strict_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def _is_finite_real(val: Any) -> bool:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        return False
    if isinstance(val, int) and abs(val) > 10 ** 300:
        return False
    try:
        return math.isfinite(float(val))
    except (OverflowError, ValueError, TypeError):
        return False


def _strict_parse_json(raw: str) -> Any:
    def _no_dups(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
        out: Dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON object key: {k!r}")
            out[k] = v
        return out

    def _reject_const(token: str) -> Any:
        raise ValueError(f"Non-finite JSON constant rejected: {token!r}")

    return json.loads(raw, object_pairs_hook=_no_dups, parse_constant=_reject_const)


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _is_valid_hex64(val: Any) -> bool:
    return (
        isinstance(val, str)
        and len(val) == 64
        and all(c in "0123456789abcdef" for c in val)
        and val != ("0" * 64)
    )


def _canonical_json_sha256(obj: Any) -> str:
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode("utf-8")
    ).hexdigest()


def clopper_pearson_one_sided_95_logspace(k: int, n: int) -> Tuple[float, float]:
    """
    Overflow-safe pure-Python exact one-sided 95% Clopper-Pearson (lower, upper)
    confidence bounds computed in log-space via math.lgamma (handles arbitrarily large n).
    """
    if not _is_strict_int(k) or not _is_strict_int(n) or n <= 0 or k < 0 or k > n:
        raise ValueError(f"Invalid binomial counts k={k!r}, n={n!r}")

    def _binom_cdf(x: int, total: int, p: float) -> float:
        if p <= 0.0:
            return 1.0
        if p >= 1.0:
            return 1.0 if x >= total else 0.0
        lp = math.log(p)
        lq = math.log1p(-p)
        lg_n1 = math.lgamma(total + 1)
        log_terms = [
            lg_n1 - math.lgamma(i + 1) - math.lgamma(total - i + 1) + i * lp + (total - i) * lq
            for i in range(0, x + 1)
        ]
        m = max(log_terms)
        return math.exp(m) * sum(math.exp(lt - m) for lt in log_terms)

    def _binom_sf(x: int, total: int, p: float) -> float:
        if p <= 0.0:
            return 1.0 if x <= 0 else 0.0
        if p >= 1.0:
            return 1.0
        lp = math.log(p)
        lq = math.log1p(-p)
        lg_n1 = math.lgamma(total + 1)
        log_terms = [
            lg_n1 - math.lgamma(i + 1) - math.lgamma(total - i + 1) + i * lp + (total - i) * lq
            for i in range(x, total + 1)
        ]
        m = max(log_terms)
        return math.exp(m) * sum(math.exp(lt - m) for lt in log_terms)

    if k == 0:
        l95 = 0.0
    else:
        lo, hi = 0.0, 1.0
        for _ in range(90):
            mid = 0.5 * (lo + hi)
            if _binom_sf(k, n, mid) > 0.05:
                hi = mid
            else:
                lo = mid
        l95 = 0.5 * (lo + hi)

    if k == n:
        u95 = 1.0
    elif k == 0:
        u95 = 1.0 - (0.05 ** (1.0 / n))
    else:
        lo, hi = 0.0, 1.0
        for _ in range(90):
            mid = 0.5 * (lo + hi)
            if _binom_cdf(k, n, mid) > 0.05:
                lo = mid
            else:
                hi = mid
        u95 = 0.5 * (lo + hi)
    return l95, u95


def _load_gate32_module():
    spec = importlib.util.spec_from_file_location(
        "openislet_gate32_iip0050_bridge",
        ROOT / "scripts" / "verify_iip0050_islet_shield_coverage_and_debris_gate.py",
    )
    if spec is None or spec.loader is None:
        raise RuntimeError("Unable to load scripts/verify_iip0050_islet_shield_coverage_and_debris_gate.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _load_gate36_module():
    spec = importlib.util.spec_from_file_location(
        "openislet_gate36_iip0057_bridge",
        ROOT / "scripts" / "verify_iip0057_foundry_v2_shield_invvax_insl82i_cuffv2.py",
    )
    if spec is None or spec.loader is None:
        raise RuntimeError("Unable to load scripts/verify_iip0057_foundry_v2_shield_invvax_insl82i_cuffv2.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def check_count_mean_mathematical_feasibility(
    n_lines: Any,
    k_unblocked: Any,
    mean_suppression_pct: Any,
    *,
    unblocked_cutoff_pct: float = 70.0,
    lo_pct: float = -50.0,
    hi_pct: float = 100.0,
    tol_pct: float = 0.05,
) -> Tuple[bool, str]:
    """
    Exact mathematical feasibility bounds for a group of n lines in [lo_pct, hi_pct]
    where exactly k lines are unblocked (< unblocked_cutoff_pct) and n - k lines are
    blocked (>= unblocked_cutoff_pct). Strictly validates types and finiteness.
    """
    if not _is_strict_int(n_lines) or not _is_strict_int(k_unblocked):
        return False, f"Non-integer or boolean counts n={n_lines!r}, k={k_unblocked!r}"
    if n_lines <= 0 or k_unblocked < 0 or k_unblocked > n_lines:
        return False, f"Invalid counts n={n_lines}, k={k_unblocked}"
    if not _is_finite_real(mean_suppression_pct):
        return False, f"Non-finite or boolean mean_suppression_pct={mean_suppression_pct!r}"
    m = float(mean_suppression_pct)
    if m < lo_pct or m > hi_pct:
        return False, f"mean_suppression_pct={m:.3f}% outside [{lo_pct}, {hi_pct}]"

    # At k == 0, every line is >= unblocked_cutoff_pct, so mean can NEVER be < unblocked_cutoff_pct!
    if k_unblocked == 0 and m < unblocked_cutoff_pct:
        return (
            False,
            f"mean_suppression_pct={m:.3f}% contradicts k=0/{n_lines} unblocked "
            f"(every line >= {unblocked_cutoff_pct:.1f}% implies mean >= {unblocked_cutoff_pct:.1f}%)",
        )
    # At k == n, every line is strictly < unblocked_cutoff_pct (allow <= tol_pct only if rounded to exact cutoff?
    # No: reject m >= unblocked_cutoff_pct cleanly because exact mean of values < cutoff is strictly < cutoff!)
    if k_unblocked == n_lines and m >= unblocked_cutoff_pct:
        return (
            False,
            f"mean_suppression_pct={m:.3f}% contradicts k={k_unblocked}/{n_lines} "
            f"all unblocked (<{unblocked_cutoff_pct:.1f}%)",
        )

    min_possible = (lo_pct * k_unblocked + unblocked_cutoff_pct * (n_lines - k_unblocked)) / n_lines
    max_possible = (unblocked_cutoff_pct * k_unblocked + hi_pct * (n_lines - k_unblocked)) / n_lines
    if m < min_possible - tol_pct:
        return (
            False,
            f"mean_suppression_pct={m:.3f}% is below mathematical minimum "
            f"{min_possible:.3f}% for k={k_unblocked}/{n_lines} unblocked (<{unblocked_cutoff_pct:.1f}%)",
        )
    if m > max_possible + tol_pct:
        return (
            False,
            f"mean_suppression_pct={m:.3f}% exceeds mathematical maximum "
            f"{max_possible:.3f}% for k={k_unblocked}/{n_lines} unblocked (<{unblocked_cutoff_pct:.1f}%)",
        )
    return True, "feasible"


def evaluate_gate45_stratified_debris_and_bridge(
    observation: Any,
    side_contract: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """
    Fail-closed companion adjudication for GATE-45 (IIP-0068 / DEC-149), co-enforcing
    Gate 32 (DEC-130) alongside stratified Part A adjudication, operational per-line
    unblocked consistency, DR/DP clonal non-specific suppression protection, and the
    MHC Class II CD4+ unrelated-recall specificity control required by Gate 36.

    Universal Policy Firewall: NEVER triggers Track-B ATG (trackb_atg_triggered = False).
    """
    if side_contract is None:
        side_contract = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))

    g32 = _load_gate32_module()
    req_a = side_contract["part_a_stratified_requirements"]
    req_u = side_contract["unrelated_recall_and_gate36_bridge_requirements"]

    def _emit(
        verdict: str,
        exit_code: int,
        cap_f: float,
        retire_ok: bool,
        reasons: List[str],
        derived: Dict[str, Any],
        g32_res: Optional[Dict[str, Any]] = None,
    ) -> Dict[str, Any]:
        return {
            "gate_id": GATE_ID,
            "producer_gate_id": GATE_ID,
            "contribution_id": CONTRIBUTION_ID,
            "decision_id": DECISION_ID,
            "verdict": verdict,
            "exit_code": exit_code,
            "channel_a_credit_cap_f": round(max(0.0, min(1.0, float(cap_f))), 4),
            "trackb_retirement_authorized": bool(retire_ok),
            "trackb_atg_triggered": False,  # Universal POLICY_OPTION_1 firewall
            "reasons": list(dict.fromkeys(reasons)),
            "derived_summary": derived,
            "gate32_base_verdict": g32_res["verdict"] if isinstance(g32_res, dict) else None,
        }

    if not isinstance(observation, Mapping):
        return _emit(
            "HOLD_INVALID_OR_MISSING_INPUT",
            2,
            0.0,
            False,
            ["Observation payload must be a JSON object."],
            {},
        )

    # REM-10: Source-bind raw observation SHA-256 and optional assay_identity before downstream export
    try:
        source_observation_sha256 = _canonical_json_sha256(observation)
    except Exception as exc:
        return _emit(
            "HOLD_INVALID_OR_MISSING_INPUT",
            2,
            0.0,
            False,
            [f"Unable to canonicalize observation payload: {exc}"],
            {},
        )

    source_assay_identity: Optional[Dict[str, str]] = None
    raw_ident = observation.get("assay_identity")
    if raw_ident is not None:
        if not isinstance(raw_ident, Mapping):
            return _emit(
                "HOLD_INVALID_OR_MISSING_INPUT",
                2,
                0.0,
                False,
                ["assay_identity must be a JSON object when provided."],
                {"source_observation_sha256": source_observation_sha256},
            )
        ident_clean: Dict[str, str] = {}
        for fld in (
            "record_id",
            "product_id",
            "lot_id",
            "bank_id",
            "bank_origin",
            "construct_manifest_sha256",
            "canonical_arm_manifest_sha256",
            "evidence_tier",
        ):
            if fld in raw_ident and raw_ident[fld] is not None:
                v = raw_ident[fld]
                if not isinstance(v, str) or not v.strip():
                    return _emit(
                        "HOLD_INVALID_OR_MISSING_INPUT",
                        2,
                        0.0,
                        False,
                        [f"assay_identity.{fld} must be a non-empty string."],
                        {"source_observation_sha256": source_observation_sha256},
                    )
                if v != v.strip():
                    return _emit(
                        "HOLD_INVALID_OR_MISSING_INPUT",
                        2,
                        0.0,
                        False,
                        [f"assay_identity.{fld} contains leading/trailing whitespace: {v!r}."],
                        {"source_observation_sha256": source_observation_sha256},
                    )
                if fld.endswith("_sha256") and not _is_valid_hex64(v):
                    return _emit(
                        "HOLD_INVALID_OR_MISSING_INPUT",
                        2,
                        0.0,
                        False,
                        [f"assay_identity.{fld} must be a valid non-zero 64-hex SHA-256."],
                        {"source_observation_sha256": source_observation_sha256},
                    )
                ident_clean[fld] = v
        if "evidence_tier" in ident_clean and ident_clean["evidence_tier"] not in (
            "AUTHENTICATED_ARCHIVED_WETLAB",
            "SYNTHETIC_FIXTURE",
        ):
            return _emit(
                "HOLD_INVALID_OR_MISSING_INPUT",
                2,
                0.0,
                False,
                [f"Invalid assay_identity.evidence_tier={ident_clean['evidence_tier']!r}."],
                {"source_observation_sha256": source_observation_sha256},
            )
        if ident_clean.get("product_id", "").strip().upper() in ("ISLET1_DESIGN_A_V080_REF", "ISLET1_DESIGN_A_V090_TBP_CANDIDATE"):
            return _emit(
                "HOLD_INVALID_OR_MISSING_INPUT",
                2,
                0.0,
                False,
                [f"Design A firewall violation: SHIELD assay_identity.product_id={ident_clean['product_id']!r} is forbidden (REM-30)."],
                {"source_observation_sha256": source_observation_sha256},
            )
        source_assay_identity = ident_clean

    # Pre-check per-group AND total n_lines_tested sanity cap BEFORE calling g32 (prevents math.comb OverflowError on n_total >= 1029!)
    max_lines_cap = int(req_a.get("max_lines_per_group_sanity_cap", 500))
    max_total_cap = int(req_a.get("max_total_lines_sanity_cap", 900))
    part_a_pre = observation.get("part_a_tcr_panel_whole_debris")
    groups_pre = part_a_pre.get("control_groups") if isinstance(part_a_pre, Mapping) else None
    if isinstance(groups_pre, Mapping):
        total_n_pre = 0
        for g_name in ALL_PART_A_GROUPS:
            g_obj = groups_pre.get(g_name)
            if isinstance(g_obj, Mapping):
                n_pre = g_obj.get("n_lines_tested")
                if _is_strict_int(n_pre):
                    if n_pre > max_lines_cap:
                        return _emit(
                            "HOLD_INVALID_OR_MISSING_INPUT",
                            2,
                            0.0,
                            False,
                            [f"Part A group {g_name} n_lines_tested={n_pre} exceeds per-group sanity cap {max_lines_cap}."],
                            {},
                        )
                    if n_pre > 0:
                        total_n_pre += n_pre
        if total_n_pre > max_total_cap:
            return _emit(
                "HOLD_INVALID_OR_MISSING_INPUT",
                2,
                0.0,
                False,
                [f"Part A total n_lines_tested={total_n_pre} exceeds total sanity cap {max_total_cap} (prevents float64 comb overflow in legacy Gate 32)."],
                {},
            )

    # 1. Run canonical Gate 32 (IIP-0050) evaluator first for Part B + structural validation
    g32_res = g32.evaluate_gate32_debris_recall(observation)
    g32_derived = dict(g32_res.get("derived_summary") or {})
    reasons: List[str] = []

    if g32_res["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT":
        return _emit(
            "HOLD_INVALID_OR_MISSING_INPUT",
            2,
            0.0,
            False,
            list(g32_res.get("reasons") or ["Gate 32 base input validation failed."]),
            g32_derived,
            g32_res,
        )

    part_a = observation.get("part_a_tcr_panel_whole_debris")
    panel_groups = part_a.get("control_groups") if isinstance(part_a, Mapping) else None
    if not isinstance(panel_groups, Mapping):
        return _emit(
            "HOLD_INVALID_OR_MISSING_INPUT",
            2,
            0.0,
            False,
            ["Missing part_a_tcr_panel_whole_debris.control_groups."],
            g32_derived,
            g32_res,
        )

    cutoff = float(req_a["per_line_suppression_threshold_pct"])
    lo_pct, hi_pct = float(req_a["per_line_suppression_bounds_pct"][0]), float(req_a["per_line_suppression_bounds_pct"][1])
    mean_tol = float(req_a["mean_suppression_parity_abs_tol_pct"])
    min_on_grp = int(req_a["min_on_target_lines_per_group"])
    min_off_grp = int(req_a["min_off_target_lines_per_group"])
    max_on_u95 = float(req_a["max_on_target_unblocked_clopper_pearson_u95"])
    max_on_grp_frac = float(req_a["max_on_target_per_group_unblocked_fraction"])
    max_on_imbalance = float(req_a["max_on_target_group_size_imbalance_ratio"])
    min_on_mean = float(req_a["on_target_group_min_mean_suppression_pct"])
    dr_dp_max_mean = float(req_a["dr_dp_offtarget_max_mean_suppression_pct"])
    dr_dp_max_line = float(req_a["dr_dp_offtarget_max_single_line_suppression_pct"])
    offtarget_flare_floor = float(req_a.get("offtarget_min_single_line_flare_floor_pct", -20.0))
    guarded_offtarget_groups = set(req_a.get("clonal_offtarget_specificity_guard_groups", OFF_TARGET_GROUPS))
    off_si_min = float(req_a["off_target_control_baseline_validity"]["min_baseline_stimulation_index"])
    off_ifng_min = float(req_a["off_target_control_baseline_validity"]["min_baseline_net_ifng_pg_ml"])

    n_on_total = 0
    k_on_unblocked = 0
    n_off_total = 0
    k_off_unblocked = 0
    on_target_min_mean: Optional[float] = None
    on_target_group_ns: List[int] = []

    contradiction_reasons: List[str] = []
    size_reasons: List[str] = []
    off_pos_reasons: List[str] = []
    off_nonspec_reasons: List[str] = []
    on_escape_reasons: List[str] = []
    per_group_audit: Dict[str, Any] = {}

    for g_name in ALL_PART_A_GROUPS:
        g_obj = panel_groups[g_name]
        n_decl = int(g_obj["n_lines_tested"])
        k_decl = int(g_obj["k_lines_unblocked"])
        mean_decl = float(g_obj["mean_suppression_pct"])
        is_on = g_name in ON_TARGET_GROUPS

        # Mathematical feasibility check on declared scalars
        feas_ok, feas_msg = check_count_mean_mathematical_feasibility(
            n_decl, k_decl, mean_decl, unblocked_cutoff_pct=cutoff, lo_pct=lo_pct, hi_pct=hi_pct, tol_pct=mean_tol
        )
        if not feas_ok:
            contradiction_reasons.append(f"{g_name}: {feas_msg}")

        # Mandatory raw per-line suppression vector (operationalizes 'unblocked' identically across labs)
        raw_vec = g_obj.get("line_suppression_pcts")
        vals: Optional[List[float]] = None
        if not isinstance(raw_vec, list) or len(raw_vec) == 0:
            contradiction_reasons.append(
                f"{g_name}: missing mandatory per-line line_suppression_pcts vector "
                f"(operational definition: unblocked iff suppression < {cutoff:.1f}%)."
            )
            recomp_n = n_decl
            recomp_k = k_decl
            recomp_mean = mean_decl
        else:
            bad_vals = [x for x in raw_vec if not _is_finite_real(x) or float(x) < lo_pct or float(x) > hi_pct]
            if bad_vals:
                contradiction_reasons.append(f"{g_name}: invalid values in line_suppression_pcts: {bad_vals!r}")
                recomp_n = n_decl
                recomp_k = k_decl
                recomp_mean = mean_decl
            else:
                vals = [float(x) for x in raw_vec]
                recomp_n = len(vals)
                recomp_k = sum(1 for x in vals if x < cutoff)
                recomp_mean = sum(vals) / recomp_n
                if recomp_n != n_decl:
                    contradiction_reasons.append(f"{g_name}: declared n_lines_tested={n_decl} != len(line_suppression_pcts)={recomp_n}")
                if recomp_k != k_decl:
                    contradiction_reasons.append(
                        f"{g_name}: declared k_lines_unblocked={k_decl} != recomputed {recomp_k} "
                        f"(at operational < {cutoff:.1f}% cutoff)"
                    )
                if abs(recomp_mean - mean_decl) > mean_tol:
                    contradiction_reasons.append(
                        f"{g_name}: declared mean_suppression_pct={mean_decl:.3f}% != recomputed {recomp_mean:.3f}%"
                    )

        # Positive baseline responsiveness required across ALL 6 Part A control groups
        b_si = g_obj.get("baseline_stimulation_index")
        b_ifng = g_obj.get("baseline_net_ifng_pg_ml")
        if (
            not _is_finite_real(b_si)
            or float(b_si) < off_si_min
            or not _is_finite_real(b_ifng)
            or float(b_ifng) < off_ifng_min
        ):
            off_pos_reasons.append(
                f"{g_name}: Part A control fails positive baseline whole-debris responsiveness "
                f"(SI={b_si!r} < {off_si_min} or net IFN-g={b_ifng!r} < {off_ifng_min} pg/mL)"
            )

        if is_on:
            on_target_group_ns.append(recomp_n)
            if recomp_n < min_on_grp:
                size_reasons.append(
                    f"{g_name}: on-target n_lines_tested={recomp_n} < required {min_on_grp} "
                    f"(minimum >= {req_a['min_on_target_lines_total']} total on-target lines required so U95 <= {max_on_u95:.2f} is attainable)"
                )
            # Per-group escape cap prevents diluting failure in one target (e.g. R3) by padding another (e.g. HIP11)
            if recomp_n > 0 and (recomp_k / recomp_n) > max_on_grp_frac + FLOAT_EPS:
                on_escape_reasons.append(
                    f"{g_name}: per-group unblocked fraction {recomp_k}/{recomp_n} "
                    f"({100.0 * recomp_k / recomp_n:.1f}%) exceeds per-group cap {100.0 * max_on_grp_frac:.1f}%"
                )
            n_on_total += recomp_n
            k_on_unblocked += recomp_k
            on_target_min_mean = recomp_mean if on_target_min_mean is None else min(on_target_min_mean, recomp_mean)
        else:
            if recomp_n < min_off_grp:
                size_reasons.append(f"{g_name}: off-target control n_lines_tested={recomp_n} < required {min_off_grp}")
            n_off_total += recomp_n
            k_off_unblocked += recomp_k
            # REM-07: Guard ALL 3 off-target specificity groups (nontarget_dq + HLA-DR + HLA-DP) against
            # pan-DQ / pan-MHC-II suppression AND against exacerbated autoimmune flare (< -20%)!
            if g_name in guarded_offtarget_groups:
                max_line_val = max(vals) if vals is not None else recomp_mean
                min_line_val = min(vals) if vals is not None else recomp_mean
                if recomp_mean >= dr_dp_max_mean - FLOAT_EPS or max_line_val >= dr_dp_max_line - FLOAT_EPS:
                    off_nonspec_reasons.append(
                        f"{g_name}: clonal off-target specificity control unexpectedly suppressed "
                        f"(mean={recomp_mean:.2f}% >= {dr_dp_max_mean:.1f}% or max line={max_line_val:.2f}% >= {dr_dp_max_line:.1f}%; "
                        "indicates non-specific pan-DQ / pan-MHC-II broadening or APC/T-cell toxicity per GY-010/GY-026/GY-029)"
                    )
                if min_line_val < offtarget_flare_floor - FLOAT_EPS:
                    off_nonspec_reasons.append(
                        f"{g_name}: clonal off-target specificity control exhibits exacerbated autoimmune flare "
                        f"(min line={min_line_val:.2f}% < {offtarget_flare_floor:.1f}% floor; "
                        "rejects off-target agonist/cytokine-flare activity)."
                    )

        per_group_audit[g_name] = {
            "stratum": "on_target" if is_on else "off_target_control_non_adjudicating",
            "n_lines": recomp_n,
            "k_unblocked": recomp_k,
            "mean_suppression_pct": round(recomp_mean, 3),
        }

    # On-target group-size balance rule (prevents padding one group to dilute another)
    if on_target_group_ns and min(on_target_group_ns) > 0:
        imbalance_ratio = max(on_target_group_ns) / min(on_target_group_ns)
        if imbalance_ratio > max_on_imbalance + FLOAT_EPS:
            size_reasons.append(
                f"On-target group sizes {on_target_group_ns} violate balance cap "
                f"(max/min = {imbalance_ratio:.2f} > {max_on_imbalance:.2f}; prevents target dilution)."
            )

    _, on_u95 = clopper_pearson_one_sided_95_logspace(k_on_unblocked, n_on_total)
    _, off_u95 = clopper_pearson_one_sided_95_logspace(k_off_unblocked, n_off_total)
    _, pooled_u95 = clopper_pearson_one_sided_95_logspace(k_on_unblocked + k_off_unblocked, n_on_total + n_off_total)

    if on_u95 > max_on_u95 + FLOAT_EPS:
        on_escape_reasons.insert(
            0,
            f"Part A on-target unblocked one-sided 95% Clopper-Pearson U95 = {on_u95:.6f} "
            f"({k_on_unblocked}/{n_on_total}) exceeds ceiling {max_on_u95:.2f} "
            "(off-target specificity controls remain explicitly non-adjudicating in Part A).",
        )

    # 2. Evaluate mandatory MHC Class II CD4+ unrelated-antigen recall control (producer field for Gate 36!)
    all_part_b_donor_ids = {str(d["donor_id"]) for d in observation["part_b_six_arm_deconvolution"]["donors"]}
    invalid_part_b_ids = set(g32_derived.get("part_b_invalid_baseline_recall_donor_ids") or [])
    valid_part_b_donor_ids = all_part_b_donor_ids - invalid_part_b_ids

    unrel_ctrl = observation.get("unrelated_recall_control")
    unrel_missing_reasons: List[str] = []
    unrel_fail_reasons: List[str] = []
    unrelated_recall_preserved: Optional[bool] = None
    unrelated_recall_retained_mean: Optional[float] = None
    unrelated_recall_retained_l95_raw: Optional[float] = None
    unrelated_recall_retained_l95: Optional[float] = None
    unrelated_matched_donors = 0

    if not isinstance(unrel_ctrl, Mapping):
        unrel_missing_reasons.append(
            "Missing mandatory unrelated_recall_control object (required to emit Gate 36's unrelated_recall_preserved boolean)."
        )
    else:
        panel_name = unrel_ctrl.get("antigen_panel")
        donor_rows = unrel_ctrl.get("donor_retained_recall_fracs")
        donor_baselines = unrel_ctrl.get("donor_baseline_responsiveness")
        forbidden_tokens = [t.upper() for t in req_u.get("forbidden_class_i_only_panel_tokens", ["CEF", "CEF23", "CLASS_I", "MHC_I", "CD8", "CD8_ONLY"])]
        allowed_panels = {
            re.sub(r"[\s\-+/]+", "_", str(p).strip().upper())
            for p in req_u.get("required_mhc_class_ii_cd4_antigen_panels", [])
        }
        enforce_allowlist = bool(req_u.get("enforce_strict_class_ii_panel_allowlist", True))
        min_unrel_si = float(req_u.get("min_unrelated_baseline_stimulation_index", 2.0))
        min_unrel_ifng = float(req_u.get("min_unrelated_baseline_net_ifng_pg_ml", 50.0))

        if not isinstance(panel_name, str) or not panel_name.strip():
            unrel_missing_reasons.append("unrelated_recall_control.antigen_panel must be a non-empty string.")
        else:
            p_norm = re.sub(r"[\s\-+/]+", "_", panel_name.strip().upper())
            # Reject Class-I / CD8+ pools (e.g. CEF, CLASS-I, MHC-I, CD8+) with normalized token boundaries so CLASS_II is never false-matched
            if any(re.search(rf"(^|_){re.escape(tok)}($|_)", p_norm) for tok in forbidden_tokens):
                unrel_missing_reasons.append(
                    f"unrelated_recall_control.antigen_panel={panel_name!r} uses a forbidden MHC Class I / CD8+ token; "
                    "must use an MHC Class II-restricted CD4+ recall antigen (e.g. tetanus toxoid or influenza HA Class-II pool)."
                )
            elif enforce_allowlist and allowed_panels and p_norm not in allowed_panels:
                unrel_missing_reasons.append(
                    f"unrelated_recall_control.antigen_panel={panel_name!r} is not in the governed MHC Class II CD4+ allowlist "
                    f"{sorted(allowed_panels)} (blocks unvalidated / Class-I HLA-A2 epitopes)."
                )

        # REM-07: Require positive untreated baseline responsiveness (SI >= 2.0 & net IFN-g >= 50 pg/mL) on unrelated recall panel
        if not isinstance(donor_baselines, Mapping):
            unrel_missing_reasons.append(
                "Missing mandatory unrelated_recall_control.donor_baseline_responsiveness map "
                "(requires per-donor untreated baseline_stimulation_index >= 2.0 and baseline_net_ifng_pg_ml >= 50.0)."
            )
        else:
            missing_base_donors = sorted(valid_part_b_donor_ids - set(donor_baselines.keys()))
            if missing_base_donors:
                unrel_missing_reasons.append(
                    f"unrelated_recall_control.donor_baseline_responsiveness omits valid Part B donors {missing_base_donors}."
                )
            for did in sorted(valid_part_b_donor_ids):
                brow = donor_baselines.get(did)
                if not isinstance(brow, Mapping):
                    unrel_missing_reasons.append(
                        f"unrelated_recall_control.donor_baseline_responsiveness[{did!r}] must be an object."
                    )
                    continue
                u_si = brow.get("baseline_stimulation_index")
                u_ifng = brow.get("baseline_net_ifng_pg_ml")
                if not _is_finite_real(u_si) or float(u_si) < min_unrel_si or not _is_finite_real(u_ifng) or float(u_ifng) < min_unrel_ifng:
                    unrel_missing_reasons.append(
                        f"unrelated_recall_control donor {did!r} fails positive baseline responsiveness "
                        f"(SI={u_si!r} < {min_unrel_si} or net IFN-g={u_ifng!r} < {min_unrel_ifng} pg/mL)."
                    )

        if not isinstance(donor_rows, Mapping):
            unrel_missing_reasons.append("unrelated_recall_control.donor_retained_recall_fracs must be a donor_id -> float map.")
        else:
            lo_u = float(req_u["donor_retained_recall_frac_input_bounds"][0])
            hi_u = float(req_u["donor_retained_recall_frac_input_bounds"][1])
            per_donor_floor = float(req_u["min_per_donor_retained_recall_floor"])

            # Reject non-string / unknown donor IDs AND validate EVERY supplied value
            non_str_keys = [dk for dk in donor_rows.keys() if not isinstance(dk, str)]
            if non_str_keys:
                unrel_missing_reasons.append(f"unrelated_recall_control contains non-string donor keys: {non_str_keys!r}")
            unknown_keys = sorted(set(str(k) for k in donor_rows.keys()) - all_part_b_donor_ids)
            if unknown_keys:
                unrel_missing_reasons.append(f"unrelated_recall_control contains unknown donor IDs not in Part B roster: {unknown_keys}")
            for dk, dv in sorted(donor_rows.items(), key=lambda kv: str(kv[0])):
                if not _is_finite_real(dv) or float(dv) < lo_u or float(dv) > hi_u:
                    unrel_missing_reasons.append(
                        f"unrelated_recall_control donor {dk!r} has invalid retained_recall_frac={dv!r} (allowed [{lo_u}, {hi_u}])."
                    )

            # Enforce 100% 1:1 coverage of ALL valid Part B donors (prevents cherry-picking 6 of 9!)
            missing_valid = sorted(valid_part_b_donor_ids - set(donor_rows.keys()))
            if missing_valid:
                unrel_missing_reasons.append(
                    f"unrelated_recall_control omits valid Part B donors {missing_valid} "
                    "(100% 1:1 coverage of all valid Part B donors required to prevent donor cherry-picking)."
                )

            matched_raw: List[float] = []
            matched_capped: List[float] = []
            for did in sorted(valid_part_b_donor_ids):
                if did in donor_rows and _is_finite_real(donor_rows[did]) and lo_u <= float(donor_rows[did]) <= hi_u:
                    v = float(donor_rows[did])
                    matched_raw.append(v)
                    # Cap stimulatory >1.0 readings at 1.0 so inflation in some donors cannot mask suppression in others
                    matched_capped.append(min(1.0, v))
            unrelated_matched_donors = len(matched_capped)

            if unrelated_matched_donors < int(req_u["min_matched_valid_donors"]):
                unrel_missing_reasons.append(
                    f"unrelated_recall_control matched only {unrelated_matched_donors} valid Part B donors "
                    f"(minimum {req_u['min_matched_valid_donors']} required)."
                )
            elif not unrel_missing_reasons:
                u_stats = g32._mean_se_t95_one_sided(matched_capped)
                unrelated_recall_retained_mean = round(u_stats["mean"], 4)
                unrelated_recall_retained_l95_raw = float(u_stats["l95"])
                unrelated_recall_retained_l95 = round(unrelated_recall_retained_l95_raw, 4)
                min_donor_val = min(matched_capped)
                l95_ok = unrelated_recall_retained_l95_raw >= float(req_u["min_unrelated_recall_retained_l95"]) - FLOAT_EPS
                floor_ok = min_donor_val >= per_donor_floor - FLOAT_EPS
                unrelated_recall_preserved = bool(l95_ok and floor_ok)
                if not l95_ok:
                    unrel_fail_reasons.append(
                        f"MHC Class II CD4+ unrelated-antigen recall specificity control failed: "
                        f"capped L95 retained recall = {unrelated_recall_retained_l95_raw:.6f} < "
                        f"{req_u['min_unrelated_recall_retained_l95']:.2f} (Track-B ATG NOT triggered)."
                    )
                if not floor_ok:
                    unrel_fail_reasons.append(
                        f"MHC Class II CD4+ unrelated-antigen recall per-donor floor breached: "
                        f"minimum donor retained recall = {min_donor_val:.4f} < {per_donor_floor:.2f} "
                        "(severe donor-level non-specific suppression; Track-B ATG NOT triggered)."
                    )

    derived: Dict[str, Any] = {
        **g32_derived,
        "source_observation_sha256": source_observation_sha256,
        "source_assay_identity": source_assay_identity,
        "part_a_operational_unblocked_cutoff_pct": cutoff,
        "part_a_on_target_lines_total": n_on_total,
        "part_a_on_target_unblocked_lines": k_on_unblocked,
        "part_a_on_target_unblocked_u95": round(on_u95, 4),
        "part_a_on_target_min_mean_suppression_pct": round(on_target_min_mean if on_target_min_mean is not None else 0.0, 2),
        "part_a_off_target_lines_total": n_off_total,
        "part_a_off_target_unblocked_lines": k_off_unblocked,
        "part_a_off_target_unblocked_u95_non_adjudicating": round(off_u95, 4),
        "part_a_pooled_unblocked_u95_legacy_diagnostic_non_adjudicating": round(pooled_u95, 4),
        "part_a_per_group_audit": per_group_audit,
        "unrelated_recall_matched_valid_donors": unrelated_matched_donors,
        "unrelated_recall_retained_mean": unrelated_recall_retained_mean,
        "unrelated_recall_retained_l95": unrelated_recall_retained_l95,
        "unrelated_recall_preserved": unrelated_recall_preserved,
    }

    # 3. Deterministic fail-closed verdict precedence (universal trackb_atg_triggered = False!)
    if contradiction_reasons:
        return _emit("HOLD_DEC149_PART_A_COUNT_SUPPRESSION_CONTRADICTION", 2, 0.0, False, contradiction_reasons, derived, g32_res)

    if size_reasons:
        return _emit("HOLD_DEC149_PART_A_MIN_PANEL_SIZE_NOT_MET", 2, 0.0, False, size_reasons, derived, g32_res)

    if off_pos_reasons:
        return _emit("HOLD_DEC149_PART_A_OFFTARGET_POSITIVE_CONTROL_INVALID", 2, 0.0, False, off_pos_reasons, derived, g32_res)

    if off_nonspec_reasons:
        return _emit("HOLD_DEC149_PART_A_OFFTARGET_NONSPECIFIC_SUPPRESSION", 2, 0.0, False, off_nonspec_reasons, derived, g32_res)

    if on_escape_reasons:
        return _emit("HOLD_DEC149_PART_A_ONTARGET_ESCAPE_BOUND_EXCEEDED", 2, 0.0, False, on_escape_reasons, derived, g32_res)

    if (on_target_min_mean is not None and on_target_min_mean < min_on_mean - FLOAT_EPS) or (
        g32_res["verdict"] == "HOLD_ONTARGET_WHOLE_DEBRIS_PROCESSING_INCOMPLETE"
    ):
        return _emit(
            "HOLD_ONTARGET_WHOLE_DEBRIS_PROCESSING_INCOMPLETE",
            2,
            0.0,
            False,
            [
                f"Part A on-target whole-debris group minimum mean suppression "
                f"({on_target_min_mean if on_target_min_mean is not None else 0.0:.3f}%) "
                f"or declared Gate-32 minimum ({g32_derived.get('part_a_on_target_min_suppression_pct')}%) "
                f"is below {min_on_mean:.1f}%."
            ],
            derived,
            g32_res,
        )

    if g32_res["verdict"] == "HOLD_INSUFFICIENT_BASELINE_RECALL":
        return _emit("HOLD_INSUFFICIENT_BASELINE_RECALL", 2, 0.0, False, list(g32_res.get("reasons") or []), derived, g32_res)

    if g32_res["verdict"] in (
        "HOLD_SHIELD_EXACERBATED_DEBRIS_FLARE",
        "HOLD_SHIELD_CYTOTOXIC_BELOW_PAN_CLASS_II_FLOOR",
    ):
        return _emit(g32_res["verdict"], 2, 0.0, False, list(g32_res.get("reasons") or []), derived, g32_res)

    if unrel_missing_reasons:
        return _emit("HOLD_DEC149_MISSING_UNRELATED_RECALL_CONTROL", 2, 0.0, False, unrel_missing_reasons, derived, g32_res)

    if unrelated_recall_preserved is False:
        return _emit("HOLD_DEC149_UNRELATED_RECALL_NOT_PRESERVED", 2, 0.0, False, unrel_fail_reasons, derived, g32_res)

    if g32_res["verdict"] == "HOLD_ZERO_WHOLE_DEBRIS_BLOCKADE_NO_CREDIT":
        return _emit("HOLD_ZERO_WHOLE_DEBRIS_BLOCKADE_NO_CREDIT", 2, 0.0, False, list(g32_res.get("reasons") or []), derived, g32_res)

    if g32_res["verdict"] == "HOLD_PARTIAL_EPITOPE_COVERAGE_GRADED_CAP":
        return _emit(
            "HOLD_PARTIAL_EPITOPE_COVERAGE_GRADED_CAP",
            2,
            float(g32_res["channel_a_credit_cap_f"]),
            False,
            list(g32_res.get("reasons") or []),
            derived,
            g32_res,
        )

    if g32_res["verdict"] == "PASS_DEBRIS_RECALL_FULL_CREDIT":
        reasons.extend(g32_res.get("reasons") or [])
        reasons.append(
            f"GATE-45 stratified Part A cleared: on-target U95 = {on_u95:.4f} ({k_on_unblocked}/{n_on_total}) <= {max_on_u95:.2f}; "
            f"off-target controls non-adjudicating diagnostic U95 = {off_u95:.4f} ({k_off_unblocked}/{n_off_total}); "
            f"Class-II CD4+ unrelated-antigen recall preserved capped L95 = {unrelated_recall_retained_l95_raw:.6f} >= {req_u['min_unrelated_recall_retained_l95']:.2f}."
        )
        return _emit("PASS_GATE_45_STRATIFIED_DEBRIS_RECALL_AND_BRIDGE", 0, 1.0, True, reasons, derived, g32_res)

    return _emit(
        "HOLD_INVALID_OR_MISSING_INPUT",
        2,
        0.0,
        False,
        [f"Unhandled Gate 32 base verdict: {g32_res['verdict']!r}"],
        derived,
        g32_res,
    )


def export_gate36_live_gate32_record(
    gate45_result: Dict[str, Any],
    *,
    record_id: Optional[str] = None,
    product_id: Optional[str] = None,
    lot_id: Optional[str] = None,
    bank_id: Optional[str] = None,
    bank_origin: Optional[str] = None,
    construct_manifest_sha256: Optional[str] = None,
    canonical_arm_manifest_sha256: Optional[str] = None,
    evidence_tier: Optional[str] = None,
    allow_incomplete_hold: bool = False,
) -> Optional[Dict[str, Any]]:
    """
    Canonical producer -> consumer adapter translating a real GATE-45 / GATE-32 output
    into a complete, canonically sealed v2_round5_unified Gate 36
    `live_gate32_debris_recall_record` consumed directly by
    `verify_iip0057_foundry_v2_shield_invvax_insl82i_cuffv2.evaluate_gate34_shield_sel`.

    REM-10: Source-binds lot/product/bank/tier identity & observation_sha256 + enrollment_roster_sha256
    (no hardcoded LOT-W6-SHIELD-001 or AUTHENTICATED_ARCHIVED_WETLAB defaults; conflicting overrides fail closed).
    REM-22: SYNTHETIC_FIXTURE failed/held verdicts NEVER stamp decision="SYNTHETIC_SELF_TEST_PASS".
    """
    g36 = _load_gate36_module()
    derived = gate45_result.get("derived_summary") or {}
    verdict = str(gate45_result.get("verdict") or "")

    l95_val = derived.get("f_blockable_share_l95")
    resid_val = derived.get("residual_unblocked_class_ii_u95")
    unrel_val = derived.get("unrelated_recall_preserved")

    if not allow_incomplete_hold and (l95_val is None or resid_val is None or unrel_val is None):
        return None

    obs_sha = derived.get("source_observation_sha256")
    roster_sha = derived.get("enrollment_roster_sha256")
    if not _is_valid_hex64(obs_sha):
        raise ValueError("Missing or invalid source_observation_sha256 in gate45_result.derived_summary.")
    if not _is_valid_hex64(roster_sha):
        raise ValueError("Missing or invalid enrollment_roster_sha256 in gate45_result.derived_summary.")

    src_ident = derived.get("source_assay_identity")
    if not isinstance(src_ident, Mapping) or len(src_ident) == 0:
        raise ValueError(
            "Missing mandatory intake-bound source_assay_identity in gate45_result.derived_summary "
            "(REM-10 / ASTRA-01: detached late lot/product/tier attachment at export is prohibited; "
            "bind observation.assay_identity BEFORE calling evaluate_gate45_stratified_debris_and_bridge)."
        )
    src_ident_map = dict(src_ident)

    def _resolve_bound(
        field_name: str,
        arg_val: Optional[str],
        fallback: Optional[str] = None,
        *,
        require_at_intake: bool = True,
    ) -> str:
        src_val = src_ident_map.get(field_name)
        if require_at_intake and (not isinstance(src_val, str) or not src_val.strip()):
            raise ValueError(
                f"Missing mandatory intake-bound observation.assay_identity.{field_name!r} "
                "(detached late attachment via exporter kwargs is prohibited under REM-10 / ASTRA-01)."
            )
        if src_val is not None and arg_val is not None and arg_val.strip() != src_val.strip():
            raise ValueError(
                f"Source-bound identity conflict on {field_name}: caller passed {arg_val!r} "
                f"but assay_identity binds {src_val!r} (lot/product/tier laundering blocked)."
            )
        chosen = src_val if src_val is not None else (arg_val if arg_val is not None else fallback)
        if not isinstance(chosen, str) or not chosen.strip():
            raise ValueError(
                f"Missing mandatory source-bound identity field {field_name!r} "
                "(must be provided via observation.assay_identity; hardcoded defaults prohibited)."
            )
        return chosen.strip()

    eff_record_id = _resolve_bound(
        "record_id", record_id, fallback=f"REC-GATE45-{obs_sha[:12].upper()}", require_at_intake=False
    )
    eff_product_id = _resolve_bound("product_id", product_id)
    if eff_product_id.strip().upper() in ("ISLET1_DESIGN_A_V080_REF", "ISLET1_DESIGN_A_V090_TBP_CANDIDATE"):
        raise ValueError(f"Design A firewall violation: cannot export SHIELD record for {eff_product_id!r}.")
    eff_lot_id = _resolve_bound("lot_id", lot_id)
    eff_bank_id = _resolve_bound("bank_id", bank_id)
    eff_bank_origin = _resolve_bound("bank_origin", bank_origin)
    eff_construct_sha = _resolve_bound("construct_manifest_sha256", construct_manifest_sha256)
    eff_arm_manifest_sha = _resolve_bound(
        "canonical_arm_manifest_sha256",
        canonical_arm_manifest_sha256,
        fallback=g36.EXPECTED_ARM_MANIFEST_SHA256,
        require_at_intake=False,
    )
    eff_tier = _resolve_bound("evidence_tier", evidence_tier)
    if eff_tier not in ("AUTHENTICATED_ARCHIVED_WETLAB", "SYNTHETIC_FIXTURE"):
        raise ValueError(f"Unsupported evidence_tier={eff_tier!r}")
    if not _is_valid_hex64(eff_construct_sha):
        raise ValueError(f"Invalid construct_manifest_sha256={eff_construct_sha!r}")

    if eff_tier == "SYNTHETIC_FIXTURE":
        if verdict == "PASS_GATE_45_STRATIFIED_DEBRIS_RECALL_AND_BRIDGE":
            g36_decision = "SYNTHETIC_SELF_TEST_PASS"
            g36_verdict = "PASS_DEBRIS_RECALL_FULL_CREDIT"
            authority_scope = "SYNTHETIC_SELF_TEST"
        else:
            # REM-22: Never stamp SYNTHETIC_SELF_TEST_PASS on failed/held synthetic verdicts!
            g36_decision = verdict
            g36_verdict = verdict
            authority_scope = "REJECTED_OR_HELD"
        bank_qualified = False
        promotion_authorized = False
    elif verdict == "PASS_GATE_45_STRATIFIED_DEBRIS_RECALL_AND_BRIDGE":
        g36_decision = "PASS_DEBRIS_RECALL_FULL_CREDIT"
        g36_verdict = "PASS_DEBRIS_RECALL_FULL_CREDIT"
        authority_scope = "CLINICAL_LOT_RELEASE"
        bank_qualified = True
        promotion_authorized = True
    elif verdict == "HOLD_PARTIAL_EPITOPE_COVERAGE_GRADED_CAP":
        g36_decision = "HOLD_PARTIAL_EPITOPE_COVERAGE_GRADED_CAP"
        g36_verdict = "HOLD_PARTIAL_EPITOPE_COVERAGE_GRADED_CAP"
        authority_scope = "REJECTED_OR_HELD"
        bank_qualified = False
        promotion_authorized = False
    else:
        g36_decision = verdict
        g36_verdict = verdict
        authority_scope = "REJECTED_OR_HELD"
        bank_qualified = False
        promotion_authorized = False

    if gate45_result.get("trackb_atg_triggered") is not False:
        raise ValueError(
            "Track-B ATG firewall violation: cannot export GATE-36 record unless "
            f"gate45_result['trackb_atg_triggered'] is False (got {gate45_result.get('trackb_atg_triggered')!r})."
        )
    if "trackb_atg_triggered" in derived and derived["trackb_atg_triggered"] is not False:
        raise ValueError(
            "Track-B ATG firewall violation: cannot export GATE-36 record when "
            f"derived_summary['trackb_atg_triggered'] is {derived['trackb_atg_triggered']!r}."
        )
    g32_base_res = gate45_result.get("gate32_base_result")
    if isinstance(g32_base_res, Mapping) and "trackb_atg_triggered" in g32_base_res and g32_base_res["trackb_atg_triggered"] is not False:
        raise ValueError(
            "Track-B ATG firewall violation: cannot export GATE-36 record when "
            f"gate32_base_result['trackb_atg_triggered'] is {g32_base_res['trackb_atg_triggered']!r}."
        )

    rec: Dict[str, Any] = {
        "record_id": eff_record_id,
        "gate_source": "GATE-32",
        "product_id": eff_product_id,
        "lot_id": eff_lot_id,
        "bank_id": eff_bank_id,
        "bank_origin": eff_bank_origin,
        "canonical_arm_manifest_sha256": eff_arm_manifest_sha,
        "construct_manifest_sha256": eff_construct_sha,
        "evidence_tier": eff_tier,
        "decision": g36_decision,
        "authority_scope": authority_scope,
        "bank_qualified": bank_qualified,
        "promotion_authorized": promotion_authorized,
        "debris_recall_verdict": g36_verdict,
        "debris_recall_l95_suppressed_frac": l95_val,
        "residual_class2_recall_u95_frac": resid_val,
        "unrelated_recall_preserved": unrel_val,
        "part_a_on_target_unblocked_u95": derived.get("part_a_on_target_unblocked_u95"),
        "part_a_off_target_unblocked_u95_non_adjudicating": derived.get("part_a_off_target_unblocked_u95_non_adjudicating"),
        "source_observation_sha256": obs_sha,
        "enrollment_roster_sha256": roster_sha,
        "enrolled_donor_ids_sha256": derived.get("enrolled_donor_ids_sha256"),
        "gate30_cohort_pairing_verified": bool(derived.get("gate30_cohort_pairing_verified", False)),
        "gate30_cohort_pairing_status": derived.get(
            "gate30_cohort_pairing_status",
            "EXTERNAL_QA_PREREQUISITE_NOT_SOFTWARE_VERIFIED",
        ),
        "gate30_roster_sha256": derived.get("gate30_roster_sha256"),
        "part_b_enrolled_donors_total": derived.get("part_b_enrolled_donors_total"),
        "part_b_rostered_donors": derived.get("part_b_rostered_donors"),
        "part_b_valid_baseline_recall_donors": derived.get("part_b_valid_baseline_recall_donors"),
        "part_b_valid_of_enrolled_fraction": derived.get("part_b_valid_of_enrolled_fraction"),
        "channel_a_credit_cap_f": gate45_result.get("channel_a_credit_cap_f"),
        "trackb_atg_triggered": gate45_result.get("trackb_atg_triggered"),
        "producer_gate_id": GATE_ID,
        "producer_decision_id": DECISION_ID,
    }
    return g36.seal_evidence_record(rec)


def build_reference_passing_gate45_observation(
    *,
    shield_ifng: float = 80.0,
    n_low_baseline: int = 0,
    unrelated_retained_frac: float = 0.94,
    assay_identity: Optional[Dict[str, str]] = None,
) -> Dict[str, Any]:
    """Reference observation clearing Gate 32, Gate 45, and end-to-end Gate 36 live bridge."""
    g32 = _load_gate32_module()
    base = g32._build_valid_gate32_observation(shield_ifng=shield_ifng, n_low_baseline=n_low_baseline)
    if assay_identity is not None:
        base["assay_identity"] = copy.deepcopy(assay_identity)
    base["part_a_tcr_panel_whole_debris"]["control_groups"] = {
        "on_target_dq25_hip11": {
            "n_lines_tested": 3,
            "k_lines_unblocked": 0,
            "mean_suppression_pct": 88.0,
            "line_suppression_pcts": [86.0, 88.0, 90.0],
            "baseline_stimulation_index": 6.5,
            "baseline_net_ifng_pg_ml": 320.0,
        },
        "on_target_dq8_insb923_r2": {
            "n_lines_tested": 3,
            "k_lines_unblocked": 0,
            "mean_suppression_pct": 85.0,
            "line_suppression_pcts": [82.0, 85.0, 88.0],
            "baseline_stimulation_index": 5.9,
            "baseline_net_ifng_pg_ml": 280.0,
        },
        "on_target_dq8_insb923_r3": {
            "n_lines_tested": 3,
            "k_lines_unblocked": 0,
            "mean_suppression_pct": 82.0,
            "line_suppression_pcts": [79.0, 82.0, 85.0],
            "baseline_stimulation_index": 5.2,
            "baseline_net_ifng_pg_ml": 210.0,
        },
        "nontarget_dq_cpep_or_insa": {
            "n_lines_tested": 2,
            "k_lines_unblocked": 2,
            "mean_suppression_pct": 4.0,
            "line_suppression_pcts": [3.0, 5.0],
            "baseline_stimulation_index": 5.4,
            "baseline_net_ifng_pg_ml": 240.0,
        },
        "hla_dr_islet_hip_or_drb4": {
            "n_lines_tested": 2,
            "k_lines_unblocked": 2,
            "mean_suppression_pct": 2.0,
            "line_suppression_pcts": [1.0, 3.0],
            "baseline_stimulation_index": 6.1,
            "baseline_net_ifng_pg_ml": 310.0,
        },
        "hla_dp_islet_proinsulin": {
            "n_lines_tested": 2,
            "k_lines_unblocked": 2,
            "mean_suppression_pct": 1.0,
            "line_suppression_pcts": [0.5, 1.5],
            "baseline_stimulation_index": 4.8,
            "baseline_net_ifng_pg_ml": 190.0,
        },
    }
    donor_map = {}
    donor_base_map = {}
    for idx, d in enumerate(base["part_b_six_arm_deconvolution"]["donors"]):
        donor_map[d["donor_id"]] = round(unrelated_retained_frac + 0.01 * ((idx % 3) - 1), 4)
        donor_base_map[d["donor_id"]] = {
            "baseline_stimulation_index": 6.0,
            "baseline_net_ifng_pg_ml": 280.0,
        }
    base["unrelated_recall_control"] = {
        "antigen_panel": "TETANUS_TOXOID_CLASS_II_CD4_RECALL",
        "donor_retained_recall_fracs": donor_map,
        "donor_baseline_responsiveness": donor_base_map,
    }
    return base


def run_self_tests(side_contract: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Run 26 deterministic adversarial self-tests including end-to-end Gate 36 evaluate_gate34_shield_sel."""
    g32 = _load_gate32_module()
    g36 = _load_gate36_module()
    arm_manifest = json.loads((ROOT / "data" / "protocols" / "wave6_canonical_arm_manifest.json").read_text(encoding="utf-8"))
    results: List[Dict[str, Any]] = []

    def _rec(name: str, ok: bool, detail: str) -> None:
        results.append({"test": name, "passed": bool(ok), "detail": detail})

    ref = build_reference_passing_gate45_observation()

    # T01: Selective Islet-SHIELD passes GATE-45 even with 6/6 off-target specificity controls unblocked
    r1 = evaluate_gate45_stratified_debris_and_bridge(ref, side_contract)
    d1 = r1["derived_summary"]
    _rec(
        "T01_selective_reference_passes_with_unblocked_offtarget_controls",
        r1["exit_code"] == 0
        and r1["verdict"] == "PASS_GATE_45_STRATIFIED_DEBRIS_RECALL_AND_BRIDGE"
        and r1["channel_a_credit_cap_f"] == 1.0
        and r1["trackb_retirement_authorized"] is True
        and r1["trackb_atg_triggered"] is False
        and d1["part_a_on_target_unblocked_u95"] == 0.2831
        and d1["part_a_off_target_unblocked_u95_non_adjudicating"] == 1.0
        and d1["unrelated_recall_preserved"] is True,
        f"on_u95={d1['part_a_on_target_unblocked_u95']}, off_u95={d1['part_a_off_target_unblocked_u95_non_adjudicating']}",
    )

    # T02: Live reproduction of #68 exploit: legacy Gate 32 passes 12/12 unblocked, GATE-45 blocks
    legacy_exploit = g32._build_valid_gate32_observation()
    for grp in legacy_exploit["part_a_tcr_panel_whole_debris"]["control_groups"].values():
        grp["k_lines_unblocked"] = grp["n_lines_tested"]
    r_leg = g32.evaluate_gate32_debris_recall(legacy_exploit)
    r2 = evaluate_gate45_stratified_debris_and_bridge(legacy_exploit, side_contract)
    _rec(
        "T02_legacy_12_of_12_unblocked_exploit_blocked_by_gate45",
        r_leg["verdict"] == "PASS_DEBRIS_RECALL_FULL_CREDIT"
        and r2["exit_code"] == 2
        and r2["verdict"] == "HOLD_DEC149_PART_A_COUNT_SUPPRESSION_CONTRADICTION"
        and r2["trackb_atg_triggered"] is False,
        f"legacy={r_leg['verdict']} -> gate45={r2['verdict']}",
    )

    # T03: Single on-target line below 70% at n=9 blocked (U95=0.4291 > 0.30 AND per-group 33.3% > 25%)
    obs_1_esc = build_reference_passing_gate45_observation()
    obs_1_esc["part_a_tcr_panel_whole_debris"]["control_groups"]["on_target_dq8_insb923_r3"].update({
        "n_lines_tested": 3, "k_lines_unblocked": 1, "mean_suppression_pct": 76.0, "line_suppression_pcts": [50.0, 88.0, 90.0],
    })
    r3 = evaluate_gate45_stratified_debris_and_bridge(obs_1_esc, side_contract)
    _rec(
        "T03_single_unblocked_ontarget_line_at_n9_blocked_despite_high_mean",
        r3["exit_code"] == 2
        and r3["verdict"] == "HOLD_DEC149_PART_A_ONTARGET_ESCAPE_BOUND_EXCEEDED"
        and r3["derived_summary"]["part_a_on_target_unblocked_u95"] == 0.4291
        and r3["trackb_atg_triggered"] is False,
        f"u95={r3['derived_summary']['part_a_on_target_unblocked_u95']} -> {r3['verdict']}",
    )

    # T04: Balanced n=14 panel (5+5+4) tolerates 1/4 (25%) single outlier in R3 with U95(1,14)=0.2967 <= 0.30 -> PASS
    obs_n14 = build_reference_passing_gate45_observation()
    obs_n14["part_a_tcr_panel_whole_debris"]["control_groups"]["on_target_dq25_hip11"].update({
        "n_lines_tested": 5, "k_lines_unblocked": 0, "mean_suppression_pct": 88.0, "line_suppression_pcts": [86.0, 87.0, 88.0, 89.0, 90.0],
    })
    obs_n14["part_a_tcr_panel_whole_debris"]["control_groups"]["on_target_dq8_insb923_r2"].update({
        "n_lines_tested": 5, "k_lines_unblocked": 0, "mean_suppression_pct": 85.0, "line_suppression_pcts": [83.0, 84.0, 85.0, 86.0, 87.0],
    })
    obs_n14["part_a_tcr_panel_whole_debris"]["control_groups"]["on_target_dq8_insb923_r3"].update({
        "n_lines_tested": 4, "k_lines_unblocked": 1, "mean_suppression_pct": 78.75, "line_suppression_pcts": [55.0, 85.0, 87.0, 88.0],
    })
    r4 = evaluate_gate45_stratified_debris_and_bridge(obs_n14, side_contract)
    _rec(
        "T04_n14_balanced_panel_single_outlier_u95_0p2967_passes",
        r4["exit_code"] == 0 and r4["derived_summary"]["part_a_on_target_unblocked_u95"] == 0.2967,
        f"u95={r4['derived_summary']['part_a_on_target_unblocked_u95']} -> {r4['verdict']}",
    )

    # T05: Undersized on-target panel (n=2/group = 6 total) blocked
    obs_small = build_reference_passing_gate45_observation()
    for gk in ON_TARGET_GROUPS:
        obs_small["part_a_tcr_panel_whole_debris"]["control_groups"][gk].update({
            "n_lines_tested": 2, "k_lines_unblocked": 0, "mean_suppression_pct": 85.0, "line_suppression_pcts": [84.0, 86.0],
        })
    r5 = evaluate_gate45_stratified_debris_and_bridge(obs_small, side_contract)
    _rec("T05_undersized_ontarget_panel_n6_blocked", r5["exit_code"] == 2 and r5["verdict"] == "HOLD_DEC149_PART_A_MIN_PANEL_SIZE_NOT_MET", r5["verdict"])

    # T06: Dilution exploit (padding HIP11 to n=15 to hide 2/3 R3 failure) blocked by balance & per-group cap!
    obs_dil = build_reference_passing_gate45_observation()
    obs_dil["part_a_tcr_panel_whole_debris"]["control_groups"]["on_target_dq25_hip11"].update({
        "n_lines_tested": 15, "k_lines_unblocked": 0, "mean_suppression_pct": 88.0, "line_suppression_pcts": [88.0] * 15,
    })
    obs_dil["part_a_tcr_panel_whole_debris"]["control_groups"]["on_target_dq8_insb923_r3"].update({
        "n_lines_tested": 3, "k_lines_unblocked": 2, "mean_suppression_pct": 76.67, "line_suppression_pcts": [65.0, 65.0, 100.0],
    })
    r6 = evaluate_gate45_stratified_debris_and_bridge(obs_dil, side_contract)
    # Also test balanced dilution (n=6,6,3 -> balance=2.0 ok, but 2/3=66.7% in R3 > 25% cap!)
    obs_dil_bal = build_reference_passing_gate45_observation()
    obs_dil_bal["part_a_tcr_panel_whole_debris"]["control_groups"]["on_target_dq25_hip11"].update({
        "n_lines_tested": 6, "k_lines_unblocked": 0, "mean_suppression_pct": 88.0, "line_suppression_pcts": [88.0] * 6,
    })
    obs_dil_bal["part_a_tcr_panel_whole_debris"]["control_groups"]["on_target_dq8_insb923_r2"].update({
        "n_lines_tested": 6, "k_lines_unblocked": 0, "mean_suppression_pct": 85.0, "line_suppression_pcts": [85.0] * 6,
    })
    obs_dil_bal["part_a_tcr_panel_whole_debris"]["control_groups"]["on_target_dq8_insb923_r3"].update({
        "n_lines_tested": 3, "k_lines_unblocked": 2, "mean_suppression_pct": 76.67, "line_suppression_pcts": [65.0, 65.0, 100.0],
    })
    r6b = evaluate_gate45_stratified_debris_and_bridge(obs_dil_bal, side_contract)
    _rec(
        "T06_ontarget_epitope_group_dilution_exploit_blocked",
        r6["exit_code"] == 2
        and r6["verdict"] == "HOLD_DEC149_PART_A_MIN_PANEL_SIZE_NOT_MET"
        and r6b["exit_code"] == 2
        and r6b["verdict"] == "HOLD_DEC149_PART_A_ONTARGET_ESCAPE_BOUND_EXCEEDED",
        f"imbalanced={r6['verdict']}, balanced_per_grp={r6b['verdict']}",
    )

    # T07: Spoofed k_lines_unblocked or mean vs per-line vector blocked
    obs_mis_k = build_reference_passing_gate45_observation()
    obs_mis_k["part_a_tcr_panel_whole_debris"]["control_groups"]["on_target_dq25_hip11"]["line_suppression_pcts"] = [65.0, 99.0, 100.0]
    obs_mis_k["part_a_tcr_panel_whole_debris"]["control_groups"]["on_target_dq25_hip11"]["k_lines_unblocked"] = 0
    obs_mis_m = build_reference_passing_gate45_observation()
    obs_mis_m["part_a_tcr_panel_whole_debris"]["control_groups"]["on_target_dq25_hip11"]["mean_suppression_pct"] = 95.0
    r7k = evaluate_gate45_stratified_debris_and_bridge(obs_mis_k, side_contract)
    r7m = evaluate_gate45_stratified_debris_and_bridge(obs_mis_m, side_contract)
    _rec(
        "T07_spoofed_k_or_mean_vs_per_line_vector_blocked",
        r7k["verdict"] == "HOLD_DEC149_PART_A_COUNT_SUPPRESSION_CONTRADICTION"
        and r7m["verdict"] == "HOLD_DEC149_PART_A_COUNT_SUPPRESSION_CONTRADICTION",
        f"k={r7k['verdict']}, m={r7m['verdict']}",
    )

    # T08: Dead Part A baseline control (off-target OR on-target) blocked
    obs_dead_off = build_reference_passing_gate45_observation()
    obs_dead_off["part_a_tcr_panel_whole_debris"]["control_groups"]["hla_dr_islet_hip_or_drb4"]["baseline_stimulation_index"] = 1.2
    obs_dead_on = build_reference_passing_gate45_observation()
    obs_dead_on["part_a_tcr_panel_whole_debris"]["control_groups"]["on_target_dq25_hip11"]["baseline_net_ifng_pg_ml"] = 20.0
    r8a = evaluate_gate45_stratified_debris_and_bridge(obs_dead_off, side_contract)
    r8b = evaluate_gate45_stratified_debris_and_bridge(obs_dead_on, side_contract)
    _rec(
        "T08_dead_part_a_baseline_control_blocked",
        r8a["verdict"] == "HOLD_DEC149_PART_A_OFFTARGET_POSITIVE_CONTROL_INVALID"
        and r8b["verdict"] == "HOLD_DEC149_PART_A_OFFTARGET_POSITIVE_CONTROL_INVALID",
        f"off={r8a['verdict']}, on={r8b['verdict']}",
    )

    # T09: Pan-MHC-II blocker suppressing clonal HLA-DR/HLA-DP controls blocked!
    obs_pan = build_reference_passing_gate45_observation()
    obs_pan["part_a_tcr_panel_whole_debris"]["control_groups"]["hla_dr_islet_hip_or_drb4"].update({
        "n_lines_tested": 2, "k_lines_unblocked": 0, "mean_suppression_pct": 95.0, "line_suppression_pcts": [94.0, 96.0],
    })
    r9_pan = evaluate_gate45_stratified_debris_and_bridge(obs_pan, side_contract)
    _rec(
        "T09_clonal_dr_dp_nonspecific_suppression_blocked",
        r9_pan["exit_code"] == 2
        and r9_pan["verdict"] == "HOLD_DEC149_PART_A_OFFTARGET_NONSPECIFIC_SUPPRESSION"
        and r9_pan["trackb_atg_triggered"] is False,
        r9_pan["verdict"],
    )

    # T10: Class-I / CD8+ peptide pools (CEF, CLASS-I, MHC-I, CD8+) rejected as unrelated MHC-II recall control!
    bad_panels = ("CEF_VIRAL_POOL_UNRELATED_RECALL", "CLASS-I_PEPTIDE_POOL", "MHC-I_CD8+_VIRAL_RECALL")
    r10_all = []
    for bp_name in bad_panels:
        obs_ci = build_reference_passing_gate45_observation()
        obs_ci["unrelated_recall_control"]["antigen_panel"] = bp_name
        r10_all.append(evaluate_gate45_stratified_debris_and_bridge(obs_ci, side_contract))
    r10_cef = r10_all[0]
    _rec(
        "T10_class_i_and_cd8_pools_rejected",
        all(r["exit_code"] == 2 and r["verdict"] == "HOLD_DEC149_MISSING_UNRELATED_RECALL_CONTROL" for r in r10_all),
        f"checked={len(bad_panels)}_class_i_variants",
    )

    # T11: Cherry-picking 6 of 9 valid Part B donors in unrelated_recall_control blocked!
    obs_cherry = build_reference_passing_gate45_observation()
    for drop_id in ("T1D_DEBRIS_DONOR_07", "T1D_DEBRIS_DONOR_08", "T1D_DEBRIS_DONOR_09"):
        obs_cherry["unrelated_recall_control"]["donor_retained_recall_fracs"].pop(drop_id)
    r11_ch = evaluate_gate45_stratified_debris_and_bridge(obs_cherry, side_contract)
    _rec(
        "T11_unrelated_recall_donor_cherry_picking_blocked",
        r11_ch["exit_code"] == 2 and r11_ch["verdict"] == "HOLD_DEC149_MISSING_UNRELATED_RECALL_CONTROL",
        r11_ch["verdict"],
    )

    # T12: Unknown/spoofed donor keys in unrelated_recall_control rejected!
    obs_ghost = build_reference_passing_gate45_observation()
    obs_ghost["unrelated_recall_control"]["donor_retained_recall_fracs"]["SPOOF_GHOST_99"] = "BAD"
    r12_gh = evaluate_gate45_stratified_debris_and_bridge(obs_ghost, side_contract)
    _rec(
        "T12_unrelated_recall_unknown_donor_key_rejected",
        r12_gh["exit_code"] == 2 and r12_gh["verdict"] == "HOLD_DEC149_MISSING_UNRELATED_RECALL_CONTROL",
        r12_gh["verdict"],
    )

    # T13: Stimulatory inflation (6 donors at 1.50) cannot mask 3 suppressed donors at 0.60 (capped at 1.0 -> L95 < 0.80)!
    obs_infl = build_reference_passing_gate45_observation()
    dm = obs_infl["unrelated_recall_control"]["donor_retained_recall_fracs"]
    for i in range(1, 10):
        dm[f"T1D_DEBRIS_DONOR_{i:02d}"] = 1.50 if i <= 6 else 0.60
    r13_in = evaluate_gate45_stratified_debris_and_bridge(obs_infl, side_contract)
    _rec(
        "T13_stimulatory_inflation_cannot_mask_suppressed_donors",
        r13_in["exit_code"] == 2
        and r13_in["verdict"] == "HOLD_DEC149_UNRELATED_RECALL_NOT_PRESERVED"
        and r13_in["derived_summary"]["unrelated_recall_preserved"] is False,
        f"capped_l95={r13_in['derived_summary']['unrelated_recall_retained_l95']} -> {r13_in['verdict']}",
    )

    # T14: Missing unrelated_recall_control & uniform low unrelated recall both emit HOLD without ATG
    obs_no_u = build_reference_passing_gate45_observation()
    obs_no_u.pop("unrelated_recall_control")
    r14_miss = evaluate_gate45_stratified_debris_and_bridge(obs_no_u, side_contract)
    obs_bad_u = build_reference_passing_gate45_observation(unrelated_retained_frac=0.55)
    r14_low = evaluate_gate45_stratified_debris_and_bridge(obs_bad_u, side_contract)
    _rec(
        "T14_missing_and_low_unrelated_recall_hold_never_atg",
        r14_miss["verdict"] == "HOLD_DEC149_MISSING_UNRELATED_RECALL_CONTROL"
        and r14_low["verdict"] == "HOLD_DEC149_UNRELATED_RECALL_NOT_PRESERVED"
        and r14_low["derived_summary"]["unrelated_recall_preserved"] is False
        and r14_miss["trackb_atg_triggered"] is False
        and r14_low["trackb_atg_triggered"] is False,
        f"miss={r14_miss['verdict']}, low={r14_low['verdict']}",
    )

    # T15: Part B partial coverage & low baseline recall preserve Gate 32 verdicts + ATG firewall
    r15_part = evaluate_gate45_stratified_debris_and_bridge(build_reference_passing_gate45_observation(shield_ifng=310.0), side_contract)
    r15_lowb = evaluate_gate45_stratified_debris_and_bridge(build_reference_passing_gate45_observation(n_low_baseline=4), side_contract)
    _rec(
        "T15_part_b_partial_and_low_baseline_verdicts",
        r15_part["verdict"] == "HOLD_PARTIAL_EPITOPE_COVERAGE_GRADED_CAP"
        and 0.20 < r15_part["channel_a_credit_cap_f"] < 0.60
        and r15_lowb["verdict"] == "HOLD_INSUFFICIENT_BASELINE_RECALL",
        f"part={r15_part['verdict']}, lowb={r15_lowb['verdict']}",
    )

    # T16: Boundary [69.95, 70.00) edge cases produce clean HOLD_ONTARGET reason (never PASS reason or unhandled fallthrough!)
    obs_b1 = build_reference_passing_gate45_observation()
    obs_b1["part_a_tcr_panel_whole_debris"]["control_groups"]["on_target_dq25_hip11"].update({
        "n_lines_tested": 3, "k_lines_unblocked": 0, "mean_suppression_pct": 69.98, "line_suppression_pcts": [70.0, 70.0, 70.0],
    })
    r16_b1 = evaluate_gate45_stratified_debris_and_bridge(obs_b1, side_contract)
    obs_b2 = copy.deepcopy(obs_n14)
    obs_b2["part_a_tcr_panel_whole_debris"]["control_groups"]["on_target_dq8_insb923_r3"].update({
        "n_lines_tested": 4, "k_lines_unblocked": 1, "mean_suppression_pct": 70.0, "line_suppression_pcts": [69.9, 70.0, 70.0, 70.0],
    })
    r16_b2 = evaluate_gate45_stratified_debris_and_bridge(obs_b2, side_contract)
    _rec(
        "T16_boundary_69p98_and_69p975_clean_reasons_no_fallthrough",
        r16_b1["verdict"] == "HOLD_DEC149_PART_A_COUNT_SUPPRESSION_CONTRADICTION"
        and r16_b2["verdict"] == "HOLD_ONTARGET_WHOLE_DEBRIS_PROCESSING_INCOMPLETE"
        and all("Verified whole-debris recall" not in r for r in r16_b2["reasons"]),
        f"b1={r16_b1['verdict']}, b2={r16_b2['verdict']}",
    )

    # T17: check_count_mean_mathematical_feasibility rejects NaN, bool, and exact k=0/k=n boundary violations
    ok_nan, _ = check_count_mean_mathematical_feasibility(3, 0, float("nan"))
    ok_bool, _ = check_count_mean_mathematical_feasibility(True, False, 80.0)
    ok_k0, _ = check_count_mean_mathematical_feasibility(3, 0, 69.98)
    ok_kn, _ = check_count_mean_mathematical_feasibility(2, 2, 70.0)
    ok_kn_valid, _ = check_count_mean_mathematical_feasibility(2, 2, 70.0 - 5e-10)
    _rec(
        "T17_feasibility_helper_rejects_nan_bool_and_boundary_errors",
        (not ok_nan) and (not ok_bool) and (not ok_k0) and (not ok_kn) and ok_kn_valid,
        f"nan={ok_nan}, bool={ok_bool}, k0={ok_k0}, kn={ok_kn}, kn_valid={ok_kn_valid}",
    )

    # T18: Overflow-safe logspace Clopper-Pearson & per-group (<=500) + total (<=900) n_lines caps prevent OverflowError
    _, u95_big = clopper_pearson_one_sided_95_logspace(1, 2000)
    obs_huge = build_reference_passing_gate45_observation()
    obs_huge["part_a_tcr_panel_whole_debris"]["control_groups"]["on_target_dq25_hip11"]["n_lines_tested"] = 1200
    r18_huge = evaluate_gate45_stratified_debris_and_bridge(obs_huge, side_contract)
    obs_6x200 = build_reference_passing_gate45_observation()
    for gk in ALL_PART_A_GROUPS:
        obs_6x200["part_a_tcr_panel_whole_debris"]["control_groups"][gk]["n_lines_tested"] = 200
    r18_6x200 = evaluate_gate45_stratified_debris_and_bridge(obs_6x200, side_contract)
    _rec(
        "T18_overflow_safe_clopper_pearson_and_n_sanity_caps",
        0.0020 < u95_big < 0.0028
        and r18_huge["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        and r18_6x200["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT",
        f"u95(1,2000)={u95_big:.6f}, single_1200={r18_huge['verdict']}, total_6x200={r18_6x200['verdict']}",
    )

    # --- FULL END-TO-END GATE 36 (verify_iip0057.evaluate_gate34_shield_sel) PRODUCER-CONSUMER BRIDGE TESTS ---
    sh_base, _ = g36.make_authenticated_gate34_fixture_and_store("shield", arm_manifest=arm_manifest, store_key_mode="both")
    base_meta = {
        "record_id": sh_base["live_gate32_debris_recall_record"]["record_id"],
        "product_id": sh_base["live_gate32_debris_recall_record"]["product_id"],
        "lot_id": sh_base["live_gate32_debris_recall_record"]["lot_id"],
        "bank_id": sh_base["live_gate32_debris_recall_record"]["bank_id"],
        "bank_origin": sh_base["live_gate32_debris_recall_record"]["bank_origin"],
        "construct_manifest_sha256": sh_base["live_gate32_debris_recall_record"]["construct_manifest_sha256"],
        "canonical_arm_manifest_sha256": sh_base["live_gate32_debris_recall_record"]["canonical_arm_manifest_sha256"],
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
    }
    syn_meta = {**base_meta, "evidence_tier": "SYNTHETIC_FIXTURE"}

    # Source-bound intake runs for bridge tests (REM-10 / ASTRA-01: identity bound BEFORE evaluation!)
    r1_bound = evaluate_gate45_stratified_debris_and_bridge(
        build_reference_passing_gate45_observation(assay_identity=base_meta), side_contract
    )
    r15_part_bound = evaluate_gate45_stratified_debris_and_bridge(
        build_reference_passing_gate45_observation(shield_ifng=310.0, assay_identity=base_meta), side_contract
    )
    r14_low_bound = evaluate_gate45_stratified_debris_and_bridge(
        build_reference_passing_gate45_observation(unrelated_retained_frac=0.55, assay_identity=base_meta), side_contract
    )
    obs_esc_bound = build_reference_passing_gate45_observation(assay_identity=base_meta)
    obs_esc_bound["part_a_tcr_panel_whole_debris"]["control_groups"]["on_target_dq25_hip11"].update(
        {"n_lines_tested": 3, "k_lines_unblocked": 1, "mean_suppression_pct": 80.0, "line_suppression_pcts": [60.0, 90.0, 90.0]}
    )
    r3_bound = evaluate_gate45_stratified_debris_and_bridge(obs_esc_bound, side_contract)
    r1_syn_bound = evaluate_gate45_stratified_debris_and_bridge(
        build_reference_passing_gate45_observation(assay_identity=syn_meta), side_contract
    )
    obs_esc_syn = copy.deepcopy(obs_esc_bound)
    obs_esc_syn["assay_identity"] = copy.deepcopy(syn_meta)
    r3_syn_bound = evaluate_gate45_stratified_debris_and_bridge(obs_esc_syn, side_contract)

    # T19: End-to-end Gate 36 PASS from real source-bound GATE-45 PASS output (all 14+5+provenance fields sealed & verified!)
    sh_pass = copy.deepcopy(sh_base)
    rec_pass = export_gate36_live_gate32_record(r1_bound)
    sh_pass["live_gate32_debris_recall_record"] = rec_pass
    st_pass = g36.build_trusted_store_for_obs(sh_pass, store_key_mode="both")
    g36_pass = g36.evaluate_gate34_shield_sel(sh_pass, arm_manifest, trusted_evidence_store=st_pass)
    _rec(
        "T19_e2e_gate36_shield_sel_pass_from_real_gate45_output",
        rec_pass is not None
        and g36_pass["decision"] == "PASS"
        and g36_pass["promotion_authorized"] is True,
        f"g36_decision={g36_pass['decision']}, promo={g36_pass['promotion_authorized']}",
    )

    # T20: End-to-end Gate 36 HOLD on real source-bound GATE-45 partial epitope coverage output
    sh_part = copy.deepcopy(sh_base)
    rec_part = export_gate36_live_gate32_record(r15_part_bound)
    sh_part["live_gate32_debris_recall_record"] = rec_part
    st_part = g36.build_trusted_store_for_obs(sh_part, store_key_mode="both")
    g36_part = g36.evaluate_gate34_shield_sel(sh_part, arm_manifest, trusted_evidence_store=st_part)
    _rec(
        "T20_e2e_gate36_shield_sel_partial_hold_from_real_gate45_output",
        rec_part is not None
        and g36_part["decision"] == "HOLD"
        and g36_part["promotion_authorized"] is False
        and "HOLD_LIVE_GATE32_PARTIAL_EPITOPE_COVERAGE_GRADED_CAP" in g36_part["reasons"],
        f"g36_decision={g36_part['decision']}",
    )

    # T21: End-to-end Gate 36 FAIL on real source-bound GATE-45 unrelated_recall_preserved=False output
    sh_badu = copy.deepcopy(sh_base)
    rec_badu = export_gate36_live_gate32_record(r14_low_bound)
    sh_badu["live_gate32_debris_recall_record"] = rec_badu
    st_badu = g36.build_trusted_store_for_obs(sh_badu, store_key_mode="both")
    g36_badu = g36.evaluate_gate34_shield_sel(sh_badu, arm_manifest, trusted_evidence_store=st_badu)
    _rec(
        "T21_e2e_gate36_shield_sel_fail_on_unrelated_recall_false",
        rec_badu is not None
        and g36_badu["decision"] == "FAIL"
        and g36_badu["promotion_authorized"] is False
        and any("LIVE_GATE32_UNRELATED_RECALL_NOT_PRESERVED_FAIL" in x for x in g36_badu["reasons"]),
        f"g36_decision={g36_badu['decision']}",
    )

    # T22: End-to-end Gate 36 rejects real source-bound GATE-45 Part A on-target escape HOLD output
    sh_esc = copy.deepcopy(sh_base)
    rec_esc = export_gate36_live_gate32_record(r3_bound)
    sh_esc["live_gate32_debris_recall_record"] = rec_esc
    st_esc = g36.build_trusted_store_for_obs(sh_esc, store_key_mode="both")
    g36_esc = g36.evaluate_gate34_shield_sel(sh_esc, arm_manifest, trusted_evidence_store=st_esc)
    _rec(
        "T22_e2e_gate36_shield_sel_rejects_parta_ontarget_escape_hold",
        rec_esc is not None
        and g36_esc["decision"] == "FAIL"
        and g36_esc["promotion_authorized"] is False
        and any("HOLD_DEC149_PART_A_ONTARGET_ESCAPE_BOUND_EXCEEDED" in x for x in g36_esc["reasons"]),
        f"g36_decision={g36_esc['decision']}",
    )

    # T23: Incomplete assay-validity HOLDs (r15_lowb, r14_miss) return None from exporter -> Gate 36 stays clean HOLD!
    rec_inc_lowb = export_gate36_live_gate32_record(r15_lowb)
    rec_inc_miss = export_gate36_live_gate32_record(r14_miss)
    sh_inc = copy.deepcopy(sh_base)
    sh_inc.pop("live_gate32_debris_recall_record")
    st_inc = g36.build_trusted_store_for_obs(sh_inc, store_key_mode="both")
    g36_inc = g36.evaluate_gate34_shield_sel(sh_inc, arm_manifest, trusted_evidence_store=st_inc)
    _rec(
        "T23_incomplete_validity_holds_not_exported_keep_gate36_in_clean_hold",
        rec_inc_lowb is None
        and rec_inc_miss is None
        and g36_inc["decision"] == "HOLD"
        and "HOLD_MISSING_LIVE_GATE32_WHOLE_DEBRIS_RECALL" in g36_inc["reasons"],
        f"inc_lowb={rec_inc_lowb}, inc_miss={rec_inc_miss}, g36={g36_inc['decision']}",
    )

    # T24: SYNTHETIC_FIXTURE evidence tier emits coherent authority tuple on PASS AND rejects failed verdicts (REM-22)!
    rec_syn = export_gate36_live_gate32_record(r1_syn_bound)
    syn_fails: List[str] = []
    syn_incoh = g36._check_authority_tuple_coherence(
        rec_syn,
        tag="LIVE_G32_SYN",
        allowed_auth_decisions=g36.ALLOWED_LIVE_GATE32_DEBRIS_FULL_CREDIT_DECISIONS,
        fail_reasons=syn_fails,
        allow_partial_hold_decisions=g36.ALLOWED_LIVE_GATE32_DEBRIS_PARTIAL_HOLD_DECISIONS,
    )
    _rec(
        "T24_synthetic_fixture_authority_tuple_coherence",
        rec_syn is not None and (not syn_incoh) and len(syn_fails) == 0,
        f"incoherent={syn_incoh}, fails={syn_fails}",
    )

    # T25: Exact Clopper-Pearson logspace boundary verification across all #68 values
    cp_checks = [(6, 12, 0.7547), (0, 6, 0.3930), (0, 8, 0.3123), (0, 9, 0.2831), (1, 9, 0.4291), (1, 14, 0.2967), (6, 6, 1.0000)]
    cp_ok = all(abs(round(clopper_pearson_one_sided_95_logspace(k, n)[1], 4) - exp) < 1e-6 for k, n, exp in cp_checks)
    _rec("T25_exact_clopper_pearson_boundary_arithmetic", cp_ok, f"verified={len(cp_checks)}_points")

    # T26: Universal POLICY_OPTION_1 anti-ATG invariant across every evaluated GATE-45 run
    all_runs = [r1, r2, r3, r4, r5, r6, r6b, r7k, r7m, r8a, r8b, r9_pan, r10_cef, r11_ch, r12_gh, r13_in, r14_miss, r14_low, r15_part, r15_lowb, r16_b1, r16_b2, r18_huge]
    _rec("T26_universal_trackb_atg_triggered_false_firewall", all(r["trackb_atg_triggered"] is False for r in all_runs), f"checked={len(all_runs)}_runs")

    # T27 (REM-07): Pan-DQ broadening suppressing nontarget_dq_cpep_or_insa is blocked!
    obs_pandq = build_reference_passing_gate45_observation()
    obs_pandq["part_a_tcr_panel_whole_debris"]["control_groups"]["nontarget_dq_cpep_or_insa"].update({
        "n_lines_tested": 2, "k_lines_unblocked": 0, "mean_suppression_pct": 92.0, "line_suppression_pcts": [90.0, 94.0],
    })
    r27 = evaluate_gate45_stratified_debris_and_bridge(obs_pandq, side_contract)
    _rec(
        "T27_rem07_nontarget_dq_pan_dq_suppression_blocked",
        r27["exit_code"] == 2 and r27["verdict"] == "HOLD_DEC149_PART_A_OFFTARGET_NONSPECIFIC_SUPPRESSION" and r27["trackb_atg_triggered"] is False,
        r27["verdict"],
    )

    # T28 (REM-07): Off-target exacerbated autoimmune flare (< -20%) is blocked!
    obs_oflare = build_reference_passing_gate45_observation()
    obs_oflare["part_a_tcr_panel_whole_debris"]["control_groups"]["hla_dr_islet_hip_or_drb4"].update({
        "n_lines_tested": 2, "k_lines_unblocked": 2, "mean_suppression_pct": -15.0, "line_suppression_pcts": [-35.0, 5.0],
    })
    r28 = evaluate_gate45_stratified_debris_and_bridge(obs_oflare, side_contract)
    _rec(
        "T28_rem07_offtarget_flare_below_neg20_blocked",
        r28["exit_code"] == 2 and r28["verdict"] == "HOLD_DEC149_PART_A_OFFTARGET_NONSPECIFIC_SUPPRESSION" and r28["trackb_atg_triggered"] is False,
        r28["verdict"],
    )

    # T29 (REM-07): Strict Class-II panel allowlist blocks CMV HLA-A2 8mer AND dead unrelated baseline blocked!
    obs_a2 = build_reference_passing_gate45_observation()
    obs_a2["unrelated_recall_control"]["antigen_panel"] = "CMV_PP65_HLA_A2_NLVPMVATV_8MER"
    r29a = evaluate_gate45_stratified_debris_and_bridge(obs_a2, side_contract)
    obs_dead_u = build_reference_passing_gate45_observation()
    obs_dead_u["unrelated_recall_control"]["donor_baseline_responsiveness"]["T1D_DEBRIS_DONOR_01"]["baseline_stimulation_index"] = 1.1
    r29b = evaluate_gate45_stratified_debris_and_bridge(obs_dead_u, side_contract)
    _rec(
        "T29_rem07_strict_class_ii_allowlist_and_unrelated_baseline_enforced",
        r29a["verdict"] == "HOLD_DEC149_MISSING_UNRELATED_RECALL_CONTROL"
        and r29b["verdict"] == "HOLD_DEC149_MISSING_UNRELATED_RECALL_CONTROL",
        f"a2={r29a['verdict']}, dead_u={r29b['verdict']}",
    )

    # T30 (REM-10 / ASTRA-01): Source-bound identity blocks lot laundering, detached late sealing, Design-A SHIELD, & defaults!
    obs_bound = build_reference_passing_gate45_observation(assay_identity=base_meta)
    r30 = evaluate_gate45_stratified_debris_and_bridge(obs_bound, side_contract)
    launder_blocked = False
    try:
        export_gate36_live_gate32_record(r30, lot_id="LAUNDERED_DIFFERENT_LOT_999")
    except ValueError:
        launder_blocked = True
    detached_late_blocked = False
    try:
        # Exact ASTRA-01 exploit: r1 had NO assay_identity at intake; late kwargs MUST fail closed!
        export_gate36_live_gate32_record(r1, **base_meta)
    except ValueError:
        detached_late_blocked = True
    no_default_blocked = False
    try:
        export_gate36_live_gate32_record(r1)
    except ValueError:
        no_default_blocked = True
    da_obs = build_reference_passing_gate45_observation(assay_identity={**base_meta, "product_id": "ISLET1_DESIGN_A_V080_REF"})
    da_blocked = evaluate_gate45_stratified_debris_and_bridge(da_obs, side_contract)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
    rec_bound_ok = export_gate36_live_gate32_record(r30)
    _rec(
        "T30_rem10_source_bound_identity_blocks_laundering_and_defaults",
        launder_blocked and detached_late_blocked and no_default_blocked and da_blocked and rec_bound_ok is not None and rec_bound_ok["lot_id"] == base_meta["lot_id"],
        f"launder={launder_blocked}, detached_late={detached_late_blocked}, no_default={no_default_blocked}, da={da_blocked}",
    )

    # T31 (REM-22): SYNTHETIC_FIXTURE failed/held verdict NEVER stamps SYNTHETIC_SELF_TEST_PASS!
    rec_syn_fail = export_gate36_live_gate32_record(r3_syn_bound)
    _rec(
        "T31_rem22_synthetic_failed_verdict_never_stamped_pass",
        rec_syn_fail is not None
        and rec_syn_fail["decision"] == "HOLD_DEC149_PART_A_ONTARGET_ESCAPE_BOUND_EXCEEDED"
        and rec_syn_fail["authority_scope"] == "REJECTED_OR_HELD",
        f"decision={rec_syn_fail['decision'] if rec_syn_fail else None}",
    )

    # T32 (REM-08): Gate 36 rejects spoofed legacy GATE-32 record with part_a U95 > 0.30 or producer_gate_id != GATE-45!
    sh_leg = copy.deepcopy(sh_base)
    g32_leg = copy.deepcopy(sh_leg["live_gate32_debris_recall_record"])
    g32_leg["producer_gate_id"] = "GATE-32-LEGACY"
    sh_leg["live_gate32_debris_recall_record"] = g36.seal_evidence_record(g32_leg)
    st_leg = g36.build_trusted_store_for_obs(sh_leg, store_key_mode="both")
    r32_leg = g36.evaluate_gate34_shield_sel(sh_leg, arm_manifest, trusted_evidence_store=st_leg)
    sh_u95 = copy.deepcopy(sh_base)
    g32_u95 = copy.deepcopy(sh_u95["live_gate32_debris_recall_record"])
    g32_u95["part_a_on_target_unblocked_u95"] = 0.4291
    sh_u95["live_gate32_debris_recall_record"] = g36.seal_evidence_record(g32_u95)
    st_u95 = g36.build_trusted_store_for_obs(sh_u95, store_key_mode="both")
    r32_u95 = g36.evaluate_gate34_shield_sel(sh_u95, arm_manifest, trusted_evidence_store=st_u95)
    _rec(
        "T32_rem08_gate36_enforces_gate45_producer_and_parta_u95",
        r32_leg["verdict"] == "FAIL"
        and any("LIVE_GATE32_PRODUCER_GATE_NOT_GATE45_FAIL" in x for x in r32_leg["reasons"])
        and r32_u95["verdict"] == "FAIL"
        and any("LIVE_GATE32_PART_A_ONTARGET_U95_GT_0P30_FAIL" in x for x in r32_u95["reasons"]),
        f"leg={r32_leg['verdict']}, u95={r32_u95['verdict']}",
    )

    # T33 (R2-MATH-02): Gate 45 propagates Gate-30 cohort pairing provenance & valid-of-enrolled floor to Gate 36 record!
    obs_g30_45 = build_reference_passing_gate45_observation(assay_identity=base_meta)
    g30_ids_45 = [d["donor_id"] for d in obs_g30_45["part_b_six_arm_deconvolution"]["donors"]]
    g30_p45 = {
        "planned_analysis_looks": 1,
        "predeclared_per_donor_unit_count_n": 66,
        "predeclared_per_donor_unit_counts": {did: 66 for did in g30_ids_45},
        "preregistration_timestamp_utc": "2026-11-28T00:00:00Z",
        "roster_donor_ids": g30_ids_45,
        "roster_id": "ROSTER_SHIELD_T1D_PREREG_V1",
        "single_look_fixed_horizon_plan_locked": True,
    }
    g30_sha_45 = hashlib.sha256(
        json.dumps(g30_p45, sort_keys=True, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    obs_g30_45["part_b_six_arm_deconvolution"]["gate30_preregistered_roster"] = {**g30_p45, "roster_sha256": g30_sha_45}
    r33_ok = evaluate_gate45_stratified_debris_and_bridge(obs_g30_45, side_contract)
    rec33 = export_gate36_live_gate32_record(r33_ok)
    obs_g30_bad = copy.deepcopy(obs_g30_45)
    bad_ids_45 = [f"DISJOINT_DONOR_{i:02d}" for i in range(1, 10)]
    g30_p45_bad = {
        **g30_p45,
        "roster_donor_ids": bad_ids_45,
        "predeclared_per_donor_unit_counts": {did: 66 for did in bad_ids_45},
    }
    g30_sha_45_bad = hashlib.sha256(
        json.dumps(g30_p45_bad, sort_keys=True, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    obs_g30_bad["part_b_six_arm_deconvolution"]["gate30_preregistered_roster"] = {**g30_p45_bad, "roster_sha256": g30_sha_45_bad}
    r33_bad = evaluate_gate45_stratified_debris_and_bridge(obs_g30_bad, side_contract)
    _rec(
        "T33_r2_math_02_gate30_cohort_pairing_and_attrition_bridge",
        r33_ok["verdict"] == "PASS_GATE_45_STRATIFIED_DEBRIS_RECALL_AND_BRIDGE"
        and rec33 is not None
        and rec33["gate30_cohort_pairing_verified"] is True
        and rec33["gate30_cohort_pairing_status"] == "VERIFIED_AGAINST_GATE30_PREREGISTERED_ROSTER"
        and rec33["gate30_roster_sha256"] == g30_sha_45
        and rec33["part_b_valid_of_enrolled_fraction"] == 1.0
        and r33_bad["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT",
        f"ok={r33_ok['verdict']}, bad={r33_bad['verdict']}",
    )

    return results


def build_receipt(side_contract: Dict[str, Any]) -> Dict[str, Any]:
    if "wetlab_contract" in sys.modules:
        raise RuntimeError("Zero-LIMS-Touch violation: wetlab_contract imported")
    tests = run_self_tests(side_contract)
    passed = sum(1 for t in tests if t["passed"])
    return {
        "schema_version": "iip0068_gate32_parta_stratified_and_gate36_bridge_verification_v0.9.0",
        "gate_id": GATE_ID,
        "contribution_id": CONTRIBUTION_ID,
        "decision_id": DECISION_ID,
        "overall_status": "PASSED" if passed == len(tests) else "FAILED",
        "self_tests_passed": passed,
        "self_tests_total": len(tests),
        "live_odds_delta_pp": 0.0,
        "zero_lims_touch_wetlab_contract_not_imported": "wetlab_contract" not in sys.modules,
        "side_contract_sha256": _sha256_file(SIDE_CONTRACT_PATH),
        "self_tests": tests,
    }


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="GATE-45 (IIP-0068 / DEC-149) Stratified Gate 32 Part A & Gate 36 Bridge Verifier")
    parser.add_argument("--evaluate-assay", type=Path, default=None, help="Evaluate a Gate 32/45 JSON observation (exit 0/2)")
    parser.add_argument("--emit-gate36-record", action="store_true", help="Include sealed v2_round5_unified Gate 36 live_gate32_debris_recall_record in JSON output (requires observation.assay_identity)")
    parser.add_argument("--write-receipt", action="store_true", help="Write pinned verification receipt JSON")
    parser.add_argument("--check", action="store_true", help="Verify on-disk verification receipt is byte-identical (fail-closed)")
    args = parser.parse_args(argv)

    side_contract = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))

    if args.evaluate_assay is not None:
        try:
            raw = args.evaluate_assay.read_text(encoding="utf-8")
            parsed = _strict_parse_json(raw)
        except Exception as exc:
            out = {
                "gate_id": GATE_ID,
                "contribution_id": CONTRIBUTION_ID,
                "decision_id": DECISION_ID,
                "verdict": "HOLD_INVALID_OR_MISSING_INPUT",
                "exit_code": 2,
                "channel_a_credit_cap_f": 0.0,
                "trackb_retirement_authorized": False,
                "trackb_atg_triggered": False,
                "reasons": [f"Strict JSON parse error: {exc}"],
                "derived_summary": {},
            }
            print(json.dumps(out, indent=2))
            return 2
        res = evaluate_gate45_stratified_debris_and_bridge(parsed, side_contract)
        if args.emit_gate36_record:
            try:
                rec = export_gate36_live_gate32_record(res)
            except ValueError as exc:
                res["verdict"] = "HOLD_INVALID_OR_MISSING_INPUT"
                res["exit_code"] = 2
                res["channel_a_credit_cap_f"] = 0.0
                res["trackb_retirement_authorized"] = False
                res["reasons"] = list(dict.fromkeys(list(res.get("reasons") or []) + [f"Gate 36 bridge identity error: {exc}"]))
                print(json.dumps(res, indent=2))
                return 2
            res["live_gate32_debris_recall_record"] = rec
            res["gate36_live_gate32_debris_recall_record"] = rec
        print(json.dumps(res, indent=2))
        return int(res["exit_code"])

    receipt = build_receipt(side_contract)
    rendered = json.dumps(receipt, indent=2) + "\n"
    if args.write_receipt:
        DEFAULT_RECEIPT_PATH.write_text(rendered, encoding="utf-8")
    if args.check:
        if not DEFAULT_RECEIPT_PATH.is_file():
            print(f"FAIL: Missing receipt {DEFAULT_RECEIPT_PATH}", file=sys.stderr)
            return 1
        if DEFAULT_RECEIPT_PATH.read_text(encoding="utf-8") != rendered:
            print(f"FAIL: On-disk receipt {DEFAULT_RECEIPT_PATH.name} does not match recomputed output", file=sys.stderr)
            return 1
    print(
        f"{'PASS' if receipt['overall_status'] == 'PASSED' else 'FAIL'}: "
        f"{GATE_ID} ({CONTRIBUTION_ID} / {DECISION_ID}) "
        f"self_tests={receipt['self_tests_passed']}/{receipt['self_tests_total']} "
        f"live_odds_delta_pp=+0.00"
    )
    return 0 if receipt["overall_status"] == "PASSED" else 1


if __name__ == "__main__":
    raise SystemExit(main())
