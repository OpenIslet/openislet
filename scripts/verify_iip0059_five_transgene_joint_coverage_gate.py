#!/usr/bin/env python3
"""
Standalone Zero-LIMS-Touch Executable Verifier for IIP-0059 / DEC-140 / GATE-38:
Five-Transgene 72-h Hypoxic ISR Joint Coverage, Fréchet/Copula Reconciliation,
f_ISR Floor Trajectory Grid, Empirical Marginal/Dependence/sigma_ln Audit, and
Wave-6 Arm Scoping.

Hardened under REM-03 / ASTRA-04 / REM-35:
- Strict non-bool finite-real & exact-integer validation (rejects NaN/Inf/bool/strings)
- Replaces caller-supplied Wald SE with exact log-space one-sided Clopper-Pearson L95
  + biological-replicate/donor-level Student-t clustering schema (min_donors >= 3,
  min_cells_per_donor >= 200, min_total_cells >= 1000)
- Restores wetlab_contract.py:4474 f_ISR L95 >= 0.50 check + physical f_ISR <= 2.0 ceiling
- Requires explicit obs_hypoxic_72h_marginal_stress_o2_regime (no silent default)
- Enforces sigma_ln for ALL active axes (closes empty sigma_ln={} on Arms X/D/B-v080)
- Explicit iCasp8 spec on autologous Design D
- Numeric Hour-0 CD47 ceiling guard (IIP-0047 / GY-018) alongside opt-in flag
- Canonical wetlab_contract.py five-transgene key adapter scoped strictly to 5-axis arms
- CLI modes: default self-tests, --write-receipt, --check, --evaluate-lot <json>

Zero wetlab_contract.py imports; zero mutations to frozen LIMS contracts, FASTAs,
or live published odds (+0.00 pp). Deterministic under -B and -O -B.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
SIDE_CONTRACT_PATH = (
    ROOT / "data" / "protocols" / "iip0059_five_transgene_joint_coverage_side_contract_v0.9.0.json"
)
DEFAULT_RECEIPT_PATH = (
    ROOT / "data" / "extracted" / "iip0059_five_transgene_joint_coverage_verification_v0.9.0.json"
)

CRIT_95_MULT = 1.644854
DEFAULT_JOINT_SE = 0.01
JOINT_MIN_FRAC = 0.90
OPERATIONAL_SIGMA_LN_MAX = 0.28
F_ISR_FLOOR = 0.50
F_ISR_MAX_PHYSICAL = 2.0
CD47_HOUR0_UNQUALIFIED_CEILING = 385784.0
MIN_DONOR_REPLICATES = 3
MIN_CELLS_PER_DONOR = 200
MIN_TOTAL_CELLS = 1000
Z_P10 = -1.2815515655446004
Z_P02 = -2.0537489106318230

DECAY_HALF_LIVES_H = {
    "CD47_IgV_GPI": 20.0,
    "HLAE_SCT": 14.0,
    "PDL1": 16.0,
    "SERPINB9": 6.0,
    "iCasp9": 24.0,
    "iCasp8": 24.0,
}
THRESHOLDS = {
    "CD47_IgV_GPI": 180000.0,
    "HLAE_SCT": 15000.0,
    "PDL1": 5000.0,
    "SERPINB9": 0.30,
    "iCasp9": 0.05,
    "iCasp8": 0.05,
}


def _is_strict_int(v: Any) -> bool:
    return isinstance(v, int) and not isinstance(v, bool)


def _is_strict_finite_real(v: Any) -> bool:
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        return False
    if isinstance(v, int) and abs(v) > 10 ** 300:
        return False
    try:
        return math.isfinite(float(v))
    except (OverflowError, ValueError, TypeError):
        return False


def _is_sha256_hex(v: Any) -> bool:
    return (
        isinstance(v, str)
        and len(v) == 64
        and all(c in "0123456789abcdefABCDEF" for c in v)
        and v != ("0" * 64)
    )


def _load_strict_json_text(raw: str) -> Any:
    def _no_dups(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON object key rejected: {k!r}")
            out[k] = v
        return out

    def _reject_const(tok: str) -> Any:
        raise ValueError(f"Non-finite JSON constant rejected: {tok!r}")

    return json.loads(raw, object_pairs_hook=_no_dups, parse_constant=_reject_const)


def _betacf(a: float, b: float, x: float) -> float:
    """Modified Lentz algorithm for incomplete beta continued fraction (pure stdlib)."""
    max_iter = 200
    eps = 3.0e-14
    fpmin = 1.0e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def regularized_incomplete_beta(a: float, b: float, x: float) -> float:
    """Exact regularized incomplete beta I_x(a, b) in log-space via math.lgamma (overflow-safe)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    log_bt = (
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + a * math.log(x)
        + b * math.log(1.0 - x)
    )
    bt = math.exp(log_bt) if log_bt > -700.0 else 0.0
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def clopper_pearson_l95(k: int, n: int, alpha: float = 0.05) -> float:
    """Exact one-sided (1 - alpha) Clopper-Pearson lower bound for k successes in n trials."""
    if not _is_strict_int(k) or not _is_strict_int(n) or n <= 0 or n > 10 ** 9 or k <= 0:
        return 0.0
    if k > n:
        return 0.0
    if k == n:
        return alpha ** (1.0 / n)
    lo, hi = 0.0, 1.0
    a = float(k)
    b = float(n - k + 1)
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if regularized_incomplete_beta(a, b, mid) < alpha:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def student_t_ppf_one_sided_95(df: int) -> float:
    """Exact one-sided 95% Student-t critical value (P(T <= t) = 0.95) for df >= 1."""
    if df < 1:
        raise ValueError("df must be >= 1")
    # Two-sided tail probability I_{x}(df/2, 1/2) = 0.10 => x = df / (df + t^2)
    lo, hi = 0.0, 1.0
    a = 0.5 * df
    b = 0.5
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if regularized_incomplete_beta(a, b, mid) < 0.10:
            lo = mid
        else:
            hi = mid
    x = 0.5 * (lo + hi)
    return math.sqrt(df * (1.0 - x) / x)


def norm_cdf(x: float) -> float:
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def norm_ppf(p: float) -> float:
    p_clamped = min(max(p, 1e-12), 1.0 - 1e-12)
    lo, hi = -8.0, 8.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if norm_cdf(mid) < p_clamped:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def decay_72h(hour0_mean: float, f_isr: float, t_half_h: float) -> float:
    return hour0_mean * (f_isr + (1.0 - f_isr) * (2.0 ** (-72.0 / t_half_h)))


def lognormal_p10(mean_val: float, sigma_ln: float) -> float:
    mu = math.log(mean_val) - 0.5 * sigma_ln * sigma_ln
    return math.exp(mu + Z_P10 * sigma_ln)


def lognormal_prob_ge(mean_val: float, sigma_ln: float, threshold: float) -> float:
    mu = math.log(mean_val) - 0.5 * sigma_ln * sigma_ln
    return 1.0 - norm_cdf((math.log(threshold) - mu) / sigma_ln)


def required_hour0_mean(
    threshold: float, f_isr: float, t_half_h: float, sigma_ln: float, z_quantile: float
) -> float:
    req_72h_mean = threshold * math.exp(0.5 * sigma_ln * sigma_ln - z_quantile * sigma_ln)
    retention = f_isr + (1.0 - f_isr) * (2.0 ** (-72.0 / t_half_h))
    return req_72h_mean / retention


def _frechet_bounds_exact(marginals: list[float]) -> tuple[float, float, float]:
    """Compute unrounded Fréchet lower bound, independent product, and Fréchet upper bound."""
    k = len(marginals)
    lo = max(0.0, math.fsum(marginals) - (k - 1)) if k else 0.0
    indep = 1.0
    for p in marginals:
        indep *= p
    hi = min(marginals) if marginals else 0.0
    return lo, indep, hi


def frechet_bounds(marginals: list[float]) -> dict[str, float]:
    lo, indep, hi = _frechet_bounds_exact(marginals)
    return {
        "frechet_lower": round(lo, 8),
        "independent_product": round(indep, 8),
        "frechet_upper": round(hi, 8),
    }


def equicorrelated_gaussian_copula_joint(marginals: list[float], rho: float, steps: int = 800) -> float:
    if not marginals:
        return 0.0
    if rho >= 1.0:
        return min(marginals)
    if rho <= 0.0:
        prod = 1.0
        for p in marginals:
            prod *= p
        return prod
    zs = [norm_ppf(p) for p in marginals]
    sr = math.sqrt(rho)
    s1 = math.sqrt(1.0 - rho)
    a, b = -8.0, 8.0
    h = (b - a) / steps
    total = 0.0
    inv_sqrt_2pi = 1.0 / math.sqrt(2.0 * math.pi)
    for idx in range(steps):
        g = a + (idx + 0.5) * h
        w = math.exp(-0.5 * g * g) * inv_sqrt_2pi * h
        p_cond = 1.0
        for z in zs:
            p_cond *= norm_cdf((z + sr * g) / s1)
        total += w * p_cond
    return total


def build_trajectory_and_copula_audit() -> dict[str, Any]:
    """Compute complete f_ISR x sigma_ln Hour-0 requirements and Gaussian-copula stress table."""
    hour0_grid = []
    for f_isr in (0.50, 0.75, 0.85):
        for sigma_ln in (0.28, 0.32, 0.45):
            hour0_grid.append(
                {
                    "f_isr": f_isr,
                    "sigma_ln": sigma_ln,
                    "cd47_hour0_min_for_72h_p10": round(
                        required_hour0_mean(THRESHOLDS["CD47_IgV_GPI"], f_isr, 20.0, sigma_ln, Z_P10), 1
                    ),
                    "cd47_hour0_min_for_72h_p02": round(
                        required_hour0_mean(THRESHOLDS["CD47_IgV_GPI"], f_isr, 20.0, sigma_ln, Z_P02), 1
                    ),
                    "hlae_hour0_min_for_72h_p10": round(
                        required_hour0_mean(THRESHOLDS["HLAE_SCT"], f_isr, 14.0, sigma_ln, Z_P10), 1
                    ),
                    "hlae_hour0_min_for_72h_p02": round(
                        required_hour0_mean(THRESHOLDS["HLAE_SCT"], f_isr, 14.0, sigma_ln, Z_P02), 1
                    ),
                }
            )

    def _lot_marginals(cd47_h0: float, hlae_h0: float, f_isr: float, sigma_ln: float) -> list[float]:
        return [
            lognormal_prob_ge(decay_72h(cd47_h0, f_isr, 20.0), sigma_ln, THRESHOLDS["CD47_IgV_GPI"]),
            lognormal_prob_ge(decay_72h(hlae_h0, f_isr, 14.0), sigma_ln, THRESHOLDS["HLAE_SCT"]),
            lognormal_prob_ge(decay_72h(45000.0, f_isr, 16.0), sigma_ln, THRESHOLDS["PDL1"]),
            lognormal_prob_ge(decay_72h(0.89, f_isr, 6.0), sigma_ln, THRESHOLDS["SERPINB9"]),
            0.99,  # Prospective iCasp9 assumption pending Hour-0 uM calibration
        ]

    copula_cases = {
        "five_equal_p10_0p90": [0.90] * 5,
        "five_equal_p02_0p98": [0.98] * 5,
        "atlas_min_qualifying_lot_320k_26144_f0p85_s0p28": _lot_marginals(320000.0, 26144.0, 0.85, 0.28),
        "upper_remediated_lot_366k_32k_f0p85_s0p28": _lot_marginals(366000.0, 32000.0, 0.85, 0.28),
        "remediated_lot_at_f_isr_0p50_floor_366k_32k_s0p28": _lot_marginals(366000.0, 32000.0, 0.50, 0.28),
    }

    copula_summary: dict[str, Any] = {}
    min_pt = JOINT_MIN_FRAC + CRIT_95_MULT * DEFAULT_JOINT_SE
    for name, margs in copula_cases.items():
        bounds = frechet_bounds(margs)
        by_rho = {
            f"rho_{rho:.2f}": round(equicorrelated_gaussian_copula_joint(margs, rho), 6)
            for rho in (0.0, 0.25, 0.50, 0.75, 0.90, 1.0)
        }
        copula_summary[name] = {
            "marginals": [round(x, 6) for x in margs],
            **bounds,
            "gaussian_copula_joint": by_rho,
            "clears_lower95_at_default_se_under_rho_0p00": by_rho["rho_0.00"] >= min_pt,
            "clears_lower95_at_default_se_under_rho_1p00": by_rho["rho_1.00"] >= min_pt,
        }

    return {
        "min_point_estimate_for_lower95_at_default_se": round(min_pt, 8),
        "hour0_requirement_grid_f_isr_x_sigma_ln": hour0_grid,
        "copula_and_frechet_stress_table": copula_summary,
    }


def adapt_wetlab_contract_joint_record(
    wetlab_observations: dict[str, Any],
    *,
    product_id: str,
    biological_replicate_donors: list[dict[str, Any]],
    per_axis_marginals: dict[str, float],
    sigma_ln_by_axis: dict[str, float],
    stress_o2_regime: str,
    marginal_stress_o2_regime: str,
    calibration_chains_verified: dict[str, bool],
    hour0_cd47_mean_molecules_per_cell: float | None = None,
) -> dict[str, Any]:
    """Translate canonical wetlab_contract.py observations into a GATE-38 lot payload."""
    rec: dict[str, Any] = {
        "product_id": product_id,
        "obs_hypoxic_72h_biological_replicate_donors": list(biological_replicate_donors),
        "obs_hypoxic_72h_per_axis_marginals_above_threshold": dict(per_axis_marginals),
        "obs_hypoxic_72h_sigma_ln_by_axis": dict(sigma_ln_by_axis),
        "obs_hypoxic_72h_stress_o2_regime": stress_o2_regime,
        "obs_hypoxic_72h_marginal_stress_o2_regime": marginal_stress_o2_regime,
        "obs_hypoxic_72h_calibration_chains_verified": dict(calibration_chains_verified),
        "obs_hypoxic_15mmhg_f_isr_translation_ratio": wetlab_observations.get("obs_hypoxic_15mmhg_f_isr_translation_ratio"),
        "obs_hypoxic_15mmhg_f_isr_translation_ratio_se": wetlab_observations.get("obs_hypoxic_15mmhg_f_isr_translation_ratio_se"),
    }
    if "obs_hypoxic_72h_five_transgene_joint_above_threshold_fraction" in wetlab_observations:
        rec["obs_hypoxic_72h_five_transgene_joint_above_threshold_fraction"] = wetlab_observations[
            "obs_hypoxic_72h_five_transgene_joint_above_threshold_fraction"
        ]
    if "obs_hypoxic_72h_five_transgene_joint_above_threshold_se" in wetlab_observations:
        rec["obs_hypoxic_72h_five_transgene_joint_above_threshold_se"] = wetlab_observations[
            "obs_hypoxic_72h_five_transgene_joint_above_threshold_se"
        ]
    if hour0_cd47_mean_molecules_per_cell is not None:
        rec["obs_hour0_cd47_mean_molecules_per_cell"] = hour0_cd47_mean_molecules_per_cell
    return rec


def evaluate_gate38_lot(record: dict[str, Any], side_contract: dict[str, Any]) -> dict[str, Any]:
    """Fail-closed evaluation of a Stage-0 72-h hypoxic joint-coverage lot record."""
    reasons: list[str] = []
    warnings: list[str] = []

    def _gate38_out(payload: dict[str, Any], *, pid: Any = None, lid: Any = None) -> dict[str, Any]:
        out: dict[str, Any] = {
            "gate_id": "GATE-38",
            "producer_gate_id": "GATE-38",
        }
        if isinstance(lid, str) and lid.strip() and lid == lid.strip():
            out["lot_id"] = lid
        if isinstance(pid, str) and pid.strip() and pid == pid.strip():
            out["product_id"] = pid
        out.update(payload)
        return out

    if not isinstance(record, dict):
        return _gate38_out({
            "verdict": "HOLD_MALFORMED_LOT_RECORD",
            "pass": False,
            "release_authorizing": False,
            "authority_scope": "COMPANION_JOINT_COVERAGE_CHECK",
            "reasons": ["HOLD_MALFORMED_LOT_RECORD: record must be a JSON object."],
            "warnings": [],
            "diagnostics": {},
        })

    product_id = record.get("product_id")
    lot_id = record.get("lot_id")
    arm_table = side_contract["arm_scoping_table"]
    if not isinstance(product_id, str) or product_id not in arm_table:
        return _gate38_out({
            "verdict": "HOLD_UNDECLARED_PRODUCT_SCOPE",
            "pass": False,
            "release_authorizing": False,
            "authority_scope": "COMPANION_JOINT_COVERAGE_CHECK",
            "reasons": [f"HOLD_UNDECLARED_PRODUCT_SCOPE: undeclared product_id {product_id!r}; must match Gate 38 arm_scoping_table."],
            "warnings": [],
            "diagnostics": {},
        }, lid=lot_id)

    arm_spec = arm_table[product_id]
    active_axes: list[str] = list(arm_spec["active_axes"])
    is_five_axis_arm = len(active_axes) == 5 and arm_spec["scope"] == "FULL_5_TRANSGENE"

    # 1. Anti-escalation guard (GY-018 / IIP-0047 / LOW-04): strict bool blind flag AND physical Hour-0 CD47 ceiling
    if "blind_p02_cd47_escalation_requested" in record:
        blind_flag = record["blind_p02_cd47_escalation_requested"]
        if not isinstance(blind_flag, bool):
            reasons.append(
                f"HOLD_INVALID_BLIND_P02_CD47_FLAG: blind_p02_cd47_escalation_requested must be strict bool, got {blind_flag!r}."
            )
        elif blind_flag is True:
            reasons.append(
                "BLOCK_GY018_BLIND_P02_CD47_ESCALATION: Raising CD47 floor to p02 without hypoxic TSP-1/UPR ceiling qualification is prohibited (IIP-0047 / OQ-008)."
            )
    if "CD47_IgV_GPI" in active_axes:
        cd47_h0 = record.get("obs_hour0_cd47_mean_molecules_per_cell")
        if not _is_strict_finite_real(cd47_h0) or float(cd47_h0) <= 0.0:
            reasons.append(
                "HOLD_MISSING_HOUR0_CD47_DENSITY: CD47-bearing arm requires finite positive obs_hour0_cd47_mean_molecules_per_cell (IIP-0047 / GY-018)."
            )
        elif float(cd47_h0) > 1e8:
            reasons.append(
                f"HOLD_UNPHYSICAL_HOUR0_CD47_DENSITY: Hour-0 CD47={float(cd47_h0):.3g} exceeds physical ceiling 1e8 mol/cell."
            )
        elif float(cd47_h0) > CD47_HOUR0_UNQUALIFIED_CEILING:
            qual = record.get("hypoxic_tsp1_upr_ceiling_qualification")
            qual_ok = (
                isinstance(qual, dict)
                and qual.get("qualified") is True
                and _is_strict_finite_real(qual.get("tsp1_upr_assay_viability_pct"))
                and 85.0 <= float(qual["tsp1_upr_assay_viability_pct"]) <= 100.0
                and _is_sha256_hex(qual.get("assay_receipt_sha256"))
            )
            if not qual_ok:
                reasons.append(
                    f"BLOCK_GY018_CD47_HOUR0_CEILING_UNQUALIFIED: Hour-0 CD47={float(cd47_h0):.1f} > {CD47_HOUR0_UNQUALIFIED_CEILING:.1f} "
                    "without verified hypoxic_tsp1_upr_ceiling_qualification (IIP-0047 / OQ-008)."
                )

    # 2. Explicit stress-regime matching (NO silent default on marginal regime!)
    allowed_regimes = set(side_contract["stress_regime_matching_rule"]["allowed_matched_regimes"])
    joint_regime = record.get("obs_hypoxic_72h_stress_o2_regime")
    marginal_regime = record.get("obs_hypoxic_72h_marginal_stress_o2_regime")
    if not isinstance(joint_regime, str) or joint_regime not in allowed_regimes:
        reasons.append(f"HOLD_UNDECLARED_STRESS_REGIME: {joint_regime!r} not in allowed matched O2 regimes.")
    if not isinstance(marginal_regime, str) or marginal_regime not in allowed_regimes:
        reasons.append(
            f"HOLD_MISSING_MARGINAL_STRESS_REGIME: explicit obs_hypoxic_72h_marginal_stress_o2_regime required (got {marginal_regime!r})."
        )
    elif isinstance(joint_regime, str) and joint_regime in allowed_regimes and marginal_regime != joint_regime:
        reasons.append(
            f"HOLD_CROSS_REGIME_MISMATCH: marginal regime {marginal_regime!r} != joint regime {joint_regime!r}."
        )

    # 3. Calibration chain provenance for every active axis (incl. iCasp9 & autologous iCasp8)
    cal_chains = record.get("obs_hypoxic_72h_calibration_chains_verified")
    if not isinstance(cal_chains, dict):
        cal_chains = {}
    for axis in active_axes:
        if cal_chains.get(axis) is not True:
            reasons.append(f"HOLD_UNVERIFIED_CALIBRATION_CHAIN: axis {axis} lacks verified calibration chain.")

    # 4. Canonical wetlab_contract.py five-transgene key compatibility & scope check
    has_five_key = "obs_hypoxic_72h_five_transgene_joint_above_threshold_fraction" in record
    has_short_key = "obs_hypoxic_72h_joint_above_threshold_fraction" in record
    p_joint_declared: float | None = None
    if has_five_key and not is_five_axis_arm:
        reasons.append(
            f"FAIL_AXIS_KEY_SCOPE_MISMATCH: five-transgene key obs_hypoxic_72h_five_transgene_joint_above_threshold_fraction "
            f"cannot be used on {len(active_axes)}-axis arm {product_id}."
        )
    else:
        raw_p_short = record.get("obs_hypoxic_72h_joint_above_threshold_fraction") if has_short_key else None
        raw_p_five = record.get("obs_hypoxic_72h_five_transgene_joint_above_threshold_fraction") if has_five_key else None
        if has_short_key and not (_is_strict_finite_real(raw_p_short) and 0.0 <= float(raw_p_short) <= 1.0):
            reasons.append("HOLD_INVALID_JOINT_FRACTION: obs_hypoxic_72h_joint_above_threshold_fraction invalid or non-finite.")
        elif has_five_key and not (_is_strict_finite_real(raw_p_five) and 0.0 <= float(raw_p_five) <= 1.0):
            reasons.append("HOLD_INVALID_JOINT_FRACTION: obs_hypoxic_72h_five_transgene_joint_above_threshold_fraction invalid or non-finite.")
        elif has_short_key and has_five_key:
            if abs(float(raw_p_short) - float(raw_p_five)) > 1e-9:
                reasons.append("FAIL_CONFLICTING_JOINT_FRACTION_KEYS: five-transgene and short joint fraction keys disagree.")
            else:
                p_joint_declared = float(raw_p_short)
        elif has_short_key:
            p_joint_declared = float(raw_p_short)
        elif has_five_key:
            p_joint_declared = float(raw_p_five)

    # Optional external Wald SE (only validated as strict finite positive real; NEVER allowed to relax Clopper-Pearson/cluster L95; S2-LOW-06: reject explicit None)
    has_se_short = "obs_hypoxic_72h_joint_above_threshold_se" in record
    has_se_five = "obs_hypoxic_72h_five_transgene_joint_above_threshold_se" in record
    se_key_short = record.get("obs_hypoxic_72h_joint_above_threshold_se")
    se_key_five = record.get("obs_hypoxic_72h_five_transgene_joint_above_threshold_se")
    se_joint_opt: float | None = None
    if has_se_five and not is_five_axis_arm:
        reasons.append(f"FAIL_AXIS_KEY_SCOPE_MISMATCH: five-transgene SE key cannot be used on {len(active_axes)}-axis arm {product_id}.")
    else:
        parsed_ses: list[float] = []
        for se_name, has_k, se_raw in (
            ("obs_hypoxic_72h_joint_above_threshold_se", has_se_short, se_key_short),
            ("obs_hypoxic_72h_five_transgene_joint_above_threshold_se", has_se_five, se_key_five),
        ):
            if has_k:
                if not _is_strict_finite_real(se_raw) or float(se_raw) <= 0.0 or float(se_raw) >= 1.0:
                    reasons.append(f"HOLD_INVALID_EXTERNAL_SE: {se_name}={se_raw!r} must be finite in (0, 1).")
                else:
                    parsed_ses.append(float(se_raw))
        if len(parsed_ses) == 2 and abs(parsed_ses[0] - parsed_ses[1]) > 1e-9:
            reasons.append("FAIL_CONFLICTING_JOINT_SE_KEYS: five-transgene and short joint SE keys disagree.")
        elif parsed_ses:
            se_joint_opt = parsed_ses[0]

    # 5. Raw-count exact Clopper-Pearson + biological-replicate/donor-level clustering schema (ASTRA-04 / REM-03)
    donors = record.get("obs_hypoxic_72h_biological_replicate_donors")
    donor_props: list[float] = []
    n_cells_total = 0
    k_cells_total = 0
    donors_valid = False
    if not isinstance(donors, list) or len(donors) < MIN_DONOR_REPLICATES:
        reasons.append(
            f"HOLD_MISSING_RAW_COUNTS_OR_DONOR_REPLICATES: obs_hypoxic_72h_biological_replicate_donors requires >= {MIN_DONOR_REPLICATES} "
            "independent biological replicate donors with raw (n_cells, k_passing) counts."
        )
    else:
        seen_donors: set[str] = set()
        donor_errs = False
        for idx, d in enumerate(donors):
            if not isinstance(d, dict):
                reasons.append(f"HOLD_MALFORMED_DONOR_REPLICATE: index {idx} not a dict.")
                donor_errs = True
                continue
            did = d.get("donor_id")
            nc = d.get("n_cells")
            kp = d.get("k_passing")
            if not isinstance(did, str) or not did.strip():
                reasons.append(f"HOLD_MALFORMED_DONOR_REPLICATE: index {idx} missing non-empty donor_id.")
                donor_errs = True
                continue
            if did != did.strip():
                reasons.append(
                    f"HOLD_MALFORMED_DONOR_REPLICATE_WHITESPACE: index {idx} donor_id {did!r} contains leading/trailing whitespace."
                )
                donor_errs = True
                if did.strip() in seen_donors:
                    reasons.append(f"FAIL_DUPLICATE_DONOR_REPLICATE_ID: duplicate donor_id {did!r}.")
                else:
                    seen_donors.add(did.strip())
                continue
            if did in seen_donors:
                reasons.append(f"FAIL_DUPLICATE_DONOR_REPLICATE_ID: duplicate donor_id {did!r}.")
                donor_errs = True
                continue
            seen_donors.add(did)
            if not _is_strict_int(nc) or not _is_strict_int(kp) or nc <= 0 or nc > 10 ** 8 or kp < 0 or kp > nc:
                reasons.append(
                    f"HOLD_INVALID_DONOR_CELL_COUNTS: donor {did!r} requires exact integer counts 0 <= k_passing <= n_cells <= 1e8 (got k={kp!r}, n={nc!r})."
                )
                donor_errs = True
                continue
            if nc < MIN_CELLS_PER_DONOR:
                reasons.append(
                    f"HOLD_DONOR_REPLICATE_UNDERPOWERED: donor {did!r} n_cells={nc} < {MIN_CELLS_PER_DONOR}."
                )
                donor_errs = True
            n_cells_total += nc
            k_cells_total += kp
            donor_props.append(kp / nc)
        if not donor_errs:
            if n_cells_total < MIN_TOTAL_CELLS:
                reasons.append(
                    f"HOLD_TOTAL_CELLS_UNDERPOWERED: total n_cells={n_cells_total} < {MIN_TOTAL_CELLS}."
                )
            else:
                donors_valid = True

    # Cross-check optional top-level cell count fields if present
    decl_n = record.get("obs_hypoxic_72h_joint_cells_tested")
    decl_k = record.get("obs_hypoxic_72h_joint_cells_passing")
    if decl_n is not None and (not _is_strict_int(decl_n) or (donors_valid and decl_n != n_cells_total)):
        reasons.append(f"FAIL_CELL_COUNT_MISMATCH: obs_hypoxic_72h_joint_cells_tested={decl_n!r} != donor total {n_cells_total}.")
    if decl_k is not None and (not _is_strict_int(decl_k) or (donors_valid and decl_k != k_cells_total)):
        reasons.append(f"FAIL_CELL_COUNT_MISMATCH: obs_hypoxic_72h_joint_cells_passing={decl_k!r} != donor total {k_cells_total}.")

    # 6. Empirical marginals (strict finite real in [0, 1] for every active axis)
    marginals_map = record.get("obs_hypoxic_72h_per_axis_marginals_above_threshold")
    if not isinstance(marginals_map, dict):
        marginals_map = {}
    missing_axes = [ax for ax in active_axes if ax not in marginals_map or marginals_map[ax] is None]
    if missing_axes:
        reasons.append(f"HOLD_MISSING_PER_AXIS_MARGINALS: missing {missing_axes}.")
    invalid_marg_axes = [
        ax for ax in active_axes
        if ax in marginals_map and marginals_map[ax] is not None
        and not (_is_strict_finite_real(marginals_map[ax]) and 0.0 <= float(marginals_map[ax]) <= 1.0)
    ]
    if invalid_marg_axes:
        reasons.append(f"HOLD_INVALID_MARGINAL_RANGE: non-finite/bool/out-of-range marginals on {invalid_marg_axes}.")

    # 7. Empirical sigma_ln observation for ALL active axes (closes empty sigma_ln={} on Arms X/D/B-v080)
    sigma_map = record.get("obs_hypoxic_72h_sigma_ln_by_axis")
    if not isinstance(sigma_map, dict):
        sigma_map = {}
    for ax in active_axes:
        s_val = sigma_map.get(ax)
        if not _is_strict_finite_real(s_val) or float(s_val) <= 0.0 or float(s_val) > 2.0:
            reasons.append(
                f"HOLD_MISSING_OR_INVALID_OBSERVED_SIGMA_LN: finite sigma_ln in (0, 2.0] required for every active axis ({ax} got {s_val!r})."
            )
        elif float(s_val) > OPERATIONAL_SIGMA_LN_MAX:
            warnings.append(
                f"SIGMA_LN_ABOVE_OPERATIONAL_TARGET: {ax} sigma_ln={float(s_val):.3f} > {OPERATIONAL_SIGMA_LN_MAX:.2f}."
            )

    # 8. f_ISR floor + wetlab_contract.py:4474 lower95 >= 0.50 parity + physical upper bound <= 2.0
    f_isr = record.get("obs_hypoxic_15mmhg_f_isr_translation_ratio")
    f_isr_se = record.get("obs_hypoxic_15mmhg_f_isr_translation_ratio_se")
    f_isr_l95: float | None = None
    if not _is_strict_finite_real(f_isr):
        reasons.append("HOLD_F_ISR_BELOW_0P50_FLOOR: obs_hypoxic_15mmhg_f_isr_translation_ratio missing or non-finite.")
    elif float(f_isr) > F_ISR_MAX_PHYSICAL:
        reasons.append(f"HOLD_F_ISR_UNPHYSICAL_GT_2P0: obs_hypoxic_15mmhg_f_isr_translation_ratio={float(f_isr):.4f} > {F_ISR_MAX_PHYSICAL:.1f}.")
    elif float(f_isr) < F_ISR_FLOOR:
        reasons.append(f"HOLD_F_ISR_BELOW_0P50_FLOOR: obs_hypoxic_15mmhg_f_isr_translation_ratio={float(f_isr):.4f} < 0.50.")
    else:
        if not _is_strict_finite_real(f_isr_se) or float(f_isr_se) <= 0.0 or float(f_isr_se) > 1.0:
            reasons.append(
                "HOLD_MISSING_F_ISR_SE: explicit finite positive obs_hypoxic_15mmhg_f_isr_translation_ratio_se required (wetlab_contract.py:4474 L95 parity)."
            )
        else:
            f_isr_l95 = float(f_isr) - CRIT_95_MULT * float(f_isr_se)
            if f_isr_l95 < F_ISR_FLOOR:
                reasons.append(
                    f"HOLD_F_ISR_LOWER95_BELOW_0P50_FLOOR: f_ISR lower95={f_isr_l95:.4f} < 0.50 (wetlab_contract.py:4474 parity)."
                )
        if float(f_isr) < 0.75:
            warnings.append(
                f"F_ISR_IN_SCRAP_RISK_BAND: observed f_ISR={float(f_isr):.3f} in [0.50, 0.75); below atlas clearing trajectory band [0.75, 0.85]."
            )

    diagnostics: dict[str, Any] = {
        "arm_scope": arm_spec["scope"],
        "active_axes": active_axes,
        "f_isr_lower95": round(f_isr_l95, 6) if f_isr_l95 is not None else None,
    }

    if donors_valid and not missing_axes and not invalid_marg_axes:
        pj = k_cells_total / n_cells_total
        if p_joint_declared is not None and abs(p_joint_declared - pj) > 1e-4:
            reasons.append(
                f"FAIL_JOINT_FRACTION_COUNT_MISMATCH: declared joint={p_joint_declared:.6f} != raw count k/n={pj:.6f}."
            )

        cp_l95 = clopper_pearson_l95(k_cells_total, n_cells_total, alpha=0.05)
        n_donors = len(donor_props)
        mean_donor_p = sum(donor_props) / n_donors
        var_donor = sum((p - mean_donor_p) ** 2 for p in donor_props) / (n_donors - 1)
        se_donor = math.sqrt(var_donor / n_donors)
        t_crit = student_t_ppf_one_sided_95(n_donors - 1)
        donor_cluster_l95 = max(0.0, mean_donor_p - t_crit * se_donor)
        wald_l95 = (pj - CRIT_95_MULT * se_joint_opt) if se_joint_opt is not None else None

        candidate_bounds = [cp_l95, donor_cluster_l95]
        if wald_l95 is not None:
            candidate_bounds.append(wald_l95)
        authoritative_l95 = min(candidate_bounds)

        marg_vals = [float(marginals_map[ax]) for ax in active_axes]
        lo_raw, indep_raw, hi_raw = _frechet_bounds_exact(marg_vals)
        bounds = {
            "frechet_lower": round(lo_raw, 8),
            "independent_product": round(indep_raw, 8),
            "frechet_upper": round(hi_raw, 8),
        }
        diagnostics.update(bounds)
        diagnostics.update(
            {
                "n_donor_replicates": n_donors,
                "n_cells_total": n_cells_total,
                "k_cells_passing": k_cells_total,
                "observed_joint": round(pj, 6),
                "mean_donor_joint": round(mean_donor_p, 6),
                "clopper_pearson_l95_cells": round(cp_l95, 6),
                "donor_cluster_t_l95": round(donor_cluster_l95, 6),
                "external_wald_l95": round(wald_l95, 6) if wald_l95 is not None else None,
                "observed_lower95": round(authoritative_l95, 6),
            }
        )

        # Same-event mathematical impossibility check (R2-IIPC-04: compare against unrounded Fréchet bounds!)
        if pj > hi_raw + 1e-9 or pj < lo_raw - 1e-9:
            reasons.append(
                f"FAIL_IMPOSSIBLE_FRECHET_VIOLATION: joint={pj:.8f} outside [{lo_raw:.8f}, {hi_raw:.8f}]."
            )
        else:
            denom = hi_raw - indep_raw
            if denom > 1e-9:
                diagnostics["empirical_dependence_index"] = round(
                    (pj - indep_raw) / denom, 6
                )
            else:
                diagnostics["empirical_dependence_index"] = None

        if pj < JOINT_MIN_FRAC or mean_donor_p < JOINT_MIN_FRAC or authoritative_l95 < JOINT_MIN_FRAC:
            reasons.append(
                f"FAIL_JOINT_GATE_BELOW_0P90: joint={pj:.6f}, mean_donor={mean_donor_p:.6f}, "
                f"authoritative_lower95={authoritative_l95:.6f} (cp={cp_l95:.6f}, cluster={donor_cluster_l95:.6f}) < 0.90."
            )

    passed = len(reasons) == 0
    return _gate38_out({
        "verdict": "PASS_GATE38_JOINT_COVERAGE_AND_DEPENDENCE" if passed else reasons[0].split(":")[0],
        "pass": passed,
        "release_authorizing": False,
        "authority_scope": "COMPANION_JOINT_COVERAGE_CHECK",
        "reasons": reasons,
        "warnings": warnings,
        "diagnostics": diagnostics,
    }, pid=product_id, lid=lot_id)


def run_self_tests(side_contract: dict[str, Any]) -> list[dict[str, Any]]:
    """Run 21 deterministic adversarial self-tests covering math, clustering, strict types, and scoping."""
    results: list[dict[str, Any]] = []
    audit = build_trajectory_and_copula_audit()
    cop = audit["copula_and_frechet_stress_table"]

    def _rec(name: str, ok: bool, detail: str) -> None:
        results.append({"test": name, "passed": bool(ok), "detail": detail})

    # T01: Exact p10 / p02 Fréchet & independence arithmetic
    t1 = (
        math.isclose(cop["five_equal_p10_0p90"]["independent_product"], 0.59049, abs_tol=1e-7)
        and math.isclose(cop["five_equal_p10_0p90"]["frechet_lower"], 0.50, abs_tol=1e-7)
        and math.isclose(cop["five_equal_p02_0p98"]["frechet_lower"], 0.90, abs_tol=1e-7)
        and math.isclose(cop["five_equal_p02_0p98"]["independent_product"], 0.9039208, abs_tol=1e-6)
    )
    _rec("T01_exact_frechet_and_independence_identities", t1, "0.9^5=0.59049, p10_lo=0.50, p02_lo=0.90")

    # T02: Minimum qualifying lot (320k / 26,144) cannot clear lower95 >= 0.90 even at rho=1.0
    m_min = cop["atlas_min_qualifying_lot_320k_26144_f0p85_s0p28"]
    t2 = (
        math.isclose(m_min["frechet_upper"], 0.90000, abs_tol=1e-4)
        and not m_min["clears_lower95_at_default_se_under_rho_1p00"]
    )
    _rec("T02_min_qualifying_lot_fails_lower95_in_expectation", t2, f"upper={m_min['frechet_upper']}")

    # T03: Upper remediated lot (366k / 32k, f=0.85, s=0.28) clears lower95 even at rho=0.0
    m_up = cop["upper_remediated_lot_366k_32k_f0p85_s0p28"]
    t3 = m_up["clears_lower95_at_default_se_under_rho_0p00"] and m_up["gaussian_copula_joint"]["rho_0.00"] > 0.93
    _rec("T03_upper_remediated_lot_clears_even_under_independence", t3, f"rho0={m_up['gaussian_copula_joint']['rho_0.00']}")

    # T04: Same upper remediated lot collapses at f_ISR=0.50 floor
    m_f50 = cop["remediated_lot_at_f_isr_0p50_floor_366k_32k_s0p28"]
    t4 = m_f50["frechet_upper"] < 0.60 and m_f50["gaussian_copula_joint"]["rho_0.00"] < 0.35
    _rec("T04_f_isr_0p50_floor_collapse_verified", t4, f"rho0={m_f50['gaussian_copula_joint']['rho_0.00']}, hi={m_f50['frechet_upper']}")

    base_pass_lot: dict[str, Any] = {
        "product_id": "ISLET1_DESIGN_A_V080_REF",
        "obs_hour0_cd47_mean_molecules_per_cell": 366000.0,
        "obs_hypoxic_72h_biological_replicate_donors": [
            {"donor_id": "DON-A1", "n_cells": 500, "k_passing": 472},
            {"donor_id": "DON-A2", "n_cells": 500, "k_passing": 474},
            {"donor_id": "DON-A3", "n_cells": 500, "k_passing": 471},
        ],
        "obs_hypoxic_72h_per_axis_marginals_above_threshold": {
            "CD47_IgV_GPI": 0.968,
            "HLAE_SCT": 0.977,
            "PDL1": 0.999,
            "SERPINB9": 0.998,
            "iCasp9": 0.990,
        },
        "obs_hypoxic_72h_sigma_ln_by_axis": {
            "CD47_IgV_GPI": 0.26,
            "HLAE_SCT": 0.25,
            "PDL1": 0.22,
            "SERPINB9": 0.24,
            "iCasp9": 0.23,
        },
        "obs_hypoxic_72h_stress_o2_regime": "72h_2pct_O2_15mmHg_16p7mM_glc_cytokines_DEC050_052",
        "obs_hypoxic_72h_marginal_stress_o2_regime": "72h_2pct_O2_15mmHg_16p7mM_glc_cytokines_DEC050_052",
        "obs_hypoxic_72h_calibration_chains_verified": {
            "CD47_IgV_GPI": True,
            "HLAE_SCT": True,
            "PDL1": True,
            "SERPINB9": True,
            "iCasp9": True,
        },
        "obs_hypoxic_15mmhg_f_isr_translation_ratio": 0.85,
        "obs_hypoxic_15mmhg_f_isr_translation_ratio_se": 0.03,
    }

    # T05: Valid Arm A lot passes with empirical dependence index & exact CP/donor L95
    r5 = evaluate_gate38_lot(base_pass_lot, side_contract)
    _rec(
        "T05_valid_arm_a_lot_passes",
        r5["pass"] and r5["diagnostics"]["empirical_dependence_index"] is not None,
        f"{r5['verdict']} l95={r5['diagnostics'].get('observed_lower95')}",
    )

    # T06: Impossible joint > min(marginals) rejected fail-closed
    bad_frechet = dict(
        base_pass_lot,
        obs_hypoxic_72h_biological_replicate_donors=[
            {"donor_id": "DON-A1", "n_cells": 500, "k_passing": 495},
            {"donor_id": "DON-A2", "n_cells": 500, "k_passing": 495},
            {"donor_id": "DON-A3", "n_cells": 500, "k_passing": 495},
        ],
    )
    r6 = evaluate_gate38_lot(bad_frechet, side_contract)
    _rec("T06_impossible_frechet_violation_rejected", not r6["pass"] and "FRECHET" in r6["verdict"], r6["verdict"])

    # T07: Cross-regime mismatch (2% marginals vs 1% joint) rejected
    bad_regime = dict(
        base_pass_lot, obs_hypoxic_72h_stress_o2_regime="72h_1pct_O2_16p7mM_glc_cytokines_DEC053"
    )
    r7 = evaluate_gate38_lot(bad_regime, side_contract)
    _rec("T07_cross_regime_o2_mismatch_rejected", not r7["pass"] and "CROSS_REGIME" in r7["verdict"], r7["verdict"])

    # T08: Missing iCasp9 calibration chain rejected
    bad_cal = dict(
        base_pass_lot,
        obs_hypoxic_72h_calibration_chains_verified={
            **base_pass_lot["obs_hypoxic_72h_calibration_chains_verified"],
            "iCasp9": False,
        },
    )
    r8 = evaluate_gate38_lot(bad_cal, side_contract)
    _rec("T08_missing_icasp9_calibration_chain_rejected", not r8["pass"] and "CALIBRATION" in r8["verdict"], r8["verdict"])

    # T09: Missing sigma_ln on any active axis rejected
    bad_sig = dict(base_pass_lot, obs_hypoxic_72h_sigma_ln_by_axis={"CD47_IgV_GPI": 0.26, "HLAE_SCT": 0.25})
    r9 = evaluate_gate38_lot(bad_sig, side_contract)
    _rec("T09_missing_observed_sigma_ln_rejected", not r9["pass"] and "SIGMA_LN" in r9["verdict"], r9["verdict"])

    # T10: Blind p02 CD47 escalation flag blocked (GY-018 / IIP-0047)
    bad_p02 = dict(base_pass_lot, blind_p02_cd47_escalation_requested=True)
    r10 = evaluate_gate38_lot(bad_p02, side_contract)
    _rec("T10_blind_p02_cd47_escalation_blocked", not r10["pass"] and "GY018" in r10["verdict"], r10["verdict"])

    # T11: Arm D autologous 3-axis subset (PDL1, SERPINB9, iCasp8) passes WITH explicit sigma_ln & marginal regime
    arm_d_lot = {
        "product_id": "ISLET1_DESIGN_D1B_LEAN_K2",
        "obs_hypoxic_72h_biological_replicate_donors": [
            {"donor_id": "DON-D1", "n_cells": 400, "k_passing": 388},
            {"donor_id": "DON-D2", "n_cells": 400, "k_passing": 386},
            {"donor_id": "DON-D3", "n_cells": 400, "k_passing": 387},
        ],
        "obs_hypoxic_72h_per_axis_marginals_above_threshold": {
            "PDL1": 0.995,
            "SERPINB9": 0.992,
            "iCasp8": 0.975,
        },
        "obs_hypoxic_72h_sigma_ln_by_axis": {"PDL1": 0.22, "SERPINB9": 0.24, "iCasp8": 0.23},
        "obs_hypoxic_72h_stress_o2_regime": "72h_2pct_O2_15mmHg_16p7mM_glc_cytokines_DEC050_052",
        "obs_hypoxic_72h_marginal_stress_o2_regime": "72h_2pct_O2_15mmHg_16p7mM_glc_cytokines_DEC050_052",
        "obs_hypoxic_72h_calibration_chains_verified": {
            "PDL1": True,
            "SERPINB9": True,
            "iCasp8": True,
        },
        "obs_hypoxic_15mmhg_f_isr_translation_ratio": 0.85,
        "obs_hypoxic_15mmhg_f_isr_translation_ratio_se": 0.03,
    }
    r11 = evaluate_gate38_lot(arm_d_lot, side_contract)
    _rec("T11_arm_d_autologous_3axis_subset_scoped_cleanly", r11["pass"] and r11["diagnostics"]["arm_scope"] == "SUBSET_3_TRANSGENE_AUTOLOGOUS_ICASP8", r11["verdict"])

    # T12 (ASTRA-04 / REM-03): Exact Clopper-Pearson L95 for 29/30 = 0.851398 < 0.90 (vs Wald 0.91276)
    cp_29_30 = clopper_pearson_l95(29, 30, alpha=0.05)
    wald_29_30 = (29.0 / 30.0) - CRIT_95_MULT * math.sqrt((29.0 / 30.0) * (1.0 / 30.0) / 30.0)
    _rec(
        "T12_exact_clopper_pearson_29_of_30_rejects_wald_false_pass",
        math.isclose(cp_29_30, 0.851398, abs_tol=1e-5) and cp_29_30 < 0.90 and wald_29_30 > 0.91,
        f"cp_l95={cp_29_30:.6f} vs wald_l95={wald_29_30:.6f}",
    )

    # T13 (REM-03): Donor-level clustering catches high inter-donor dispersion even when pooled cells & Frechet bounds pass
    dispersed_lot = dict(
        base_pass_lot,
        obs_hypoxic_72h_biological_replicate_donors=[
            {"donor_id": "DON-1", "n_cells": 500, "k_passing": 496},  # 0.992
            {"donor_id": "DON-2", "n_cells": 500, "k_passing": 492},  # 0.984
            {"donor_id": "DON-3", "n_cells": 500, "k_passing": 440},  # 0.880 -> pooled 0.952 inside Frechet [0.932,0.968], cluster L95 < 0.90
        ],
    )
    r13 = evaluate_gate38_lot(dispersed_lot, side_contract)
    _rec(
        "T13_donor_cluster_l95_rejects_heterogeneous_donors",
        not r13["pass"] and r13["verdict"] == "FAIL_JOINT_GATE_BELOW_0P90"
        and r13["diagnostics"]["clopper_pearson_l95_cells"] > 0.91
        and r13["diagnostics"]["donor_cluster_t_l95"] < 0.90,
        f"cp={r13['diagnostics'].get('clopper_pearson_l95_cells')} cluster={r13['diagnostics'].get('donor_cluster_t_l95')}",
    )

    # T14 (REM-03): NaN / Inf / bool / string bypasses all rejected
    nan_inf_bool_ok = True
    for mut in [
        {"obs_hypoxic_72h_joint_above_threshold_se": float("nan")},
        {"obs_hypoxic_15mmhg_f_isr_translation_ratio": float("nan")},
        {"obs_hypoxic_72h_sigma_ln_by_axis": {**base_pass_lot["obs_hypoxic_72h_sigma_ln_by_axis"], "CD47_IgV_GPI": float("inf")}},
        {"obs_hypoxic_72h_per_axis_marginals_above_threshold": {**base_pass_lot["obs_hypoxic_72h_per_axis_marginals_above_threshold"], "PDL1": True}},
        {"obs_hypoxic_72h_per_axis_marginals_above_threshold": {**base_pass_lot["obs_hypoxic_72h_per_axis_marginals_above_threshold"], "PDL1": "0.99"}},
        {"obs_hypoxic_15mmhg_f_isr_translation_ratio": True},
    ]:
        res_m = evaluate_gate38_lot({**base_pass_lot, **mut}, side_contract)
        if res_m["pass"]:
            nan_inf_bool_ok = False
    _rec("T14_nan_inf_bool_string_bypasses_all_rejected", nan_inf_bool_ok, "NaN/Inf/bool/string inputs fail closed")

    # T15 (ASTRA-04 / REM-03): f_ISR lower95 < 0.50 rejected (wetlab_contract.py:4474 parity)
    bad_fisr_l95 = dict(
        base_pass_lot,
        obs_hypoxic_15mmhg_f_isr_translation_ratio=0.52,
        obs_hypoxic_15mmhg_f_isr_translation_ratio_se=0.05,
    )
    r15 = evaluate_gate38_lot(bad_fisr_l95, side_contract)
    _rec("T15_f_isr_lower95_below_0p50_rejected", not r15["pass"] and r15["verdict"] == "HOLD_F_ISR_LOWER95_BELOW_0P50_FLOOR", r15["verdict"])

    # T16 (REM-03): Omitted marginal O2 regime rejected (no silent default)
    no_marg_reg = dict(base_pass_lot)
    no_marg_reg.pop("obs_hypoxic_72h_marginal_stress_o2_regime")
    r16 = evaluate_gate38_lot(no_marg_reg, side_contract)
    _rec("T16_omitted_marginal_regime_rejected", not r16["pass"] and r16["verdict"] == "HOLD_MISSING_MARGINAL_STRESS_REGIME", r16["verdict"])

    # T17 (REM-03): Empty sigma_ln={} on Arm D rejected
    arm_d_empty_sig = dict(arm_d_lot, obs_hypoxic_72h_sigma_ln_by_axis={})
    r17 = evaluate_gate38_lot(arm_d_empty_sig, side_contract)
    _rec("T17_arm_d_empty_sigma_ln_rejected", not r17["pass"] and "SIGMA_LN" in r17["verdict"], r17["verdict"])

    # T18 (REM-03 / IIP-0047): Numeric Hour-0 CD47 > 385,784 blocked without TSP-1/UPR qualification
    high_cd47 = dict(base_pass_lot, obs_hour0_cd47_mean_molecules_per_cell=450000.0)
    r18 = evaluate_gate38_lot(high_cd47, side_contract)
    _rec("T18_numeric_hour0_cd47_ceiling_blocked_without_tsp1_qual", not r18["pass"] and r18["verdict"] == "BLOCK_GY018_CD47_HOUR0_CEILING_UNQUALIFIED", r18["verdict"])

    # T19 (ASTRA-04 / REM-03): Canonical wetlab_contract five-transgene key accepted on 5-axis Arm A, rejected on 3-axis Arm D
    five_key_a = dict(base_pass_lot, obs_hypoxic_72h_five_transgene_joint_above_threshold_fraction=round(1417 / 1500, 6))
    five_key_d = dict(arm_d_lot, obs_hypoxic_72h_five_transgene_joint_above_threshold_fraction=round(1161 / 1200, 6))
    r19a = evaluate_gate38_lot(five_key_a, side_contract)
    r19d = evaluate_gate38_lot(five_key_d, side_contract)
    _rec(
        "T19_wetlab_five_transgene_key_scoped_to_5axis_only",
        r19a["pass"] and (not r19d["pass"]) and r19d["verdict"] == "FAIL_AXIS_KEY_SCOPE_MISMATCH",
        f"armA={r19a['verdict']} armD={r19d['verdict']}",
    )

    # T20 (REM-03): Unphysical f_ISR > 2.0 rejected
    high_fisr = dict(base_pass_lot, obs_hypoxic_15mmhg_f_isr_translation_ratio=2.5)
    r20 = evaluate_gate38_lot(high_fisr, side_contract)
    _rec("T20_unphysical_f_isr_gt_2p0_rejected", not r20["pass"] and r20["verdict"] == "HOLD_F_ISR_UNPHYSICAL_GT_2P0", r20["verdict"])

    # T21 (R2-IIPC-04): Exact Fréchet upper (1200/1260) and lower (65/70) boundary equalities pass without 8-dp rounding false fail
    p_hi_exact = 1200 / 1260
    lot_hi_eq = dict(
        base_pass_lot,
        obs_hypoxic_72h_per_axis_marginals_above_threshold={
            ax: p_hi_exact for ax in base_pass_lot["obs_hypoxic_72h_per_axis_marginals_above_threshold"]
        },
        obs_hypoxic_72h_biological_replicate_donors=[
            {"donor_id": "D1", "n_cells": 420, "k_passing": 400},
            {"donor_id": "D2", "n_cells": 420, "k_passing": 400},
            {"donor_id": "D3", "n_cells": 420, "k_passing": 400},
        ],
    )
    r21_hi = evaluate_gate38_lot(lot_hi_eq, side_contract)

    p_lo_marg = 69 / 70  # 5*(69/70) - 4 = 65/70 = 0.9285714285714286 (rounds UP to 0.92857143 at 8 dp!)
    lot_lo_eq = dict(
        base_pass_lot,
        obs_hypoxic_72h_per_axis_marginals_above_threshold={
            ax: p_lo_marg for ax in base_pass_lot["obs_hypoxic_72h_per_axis_marginals_above_threshold"]
        },
        obs_hypoxic_72h_biological_replicate_donors=[
            {"donor_id": "D1", "n_cells": 700, "k_passing": 650},
            {"donor_id": "D2", "n_cells": 700, "k_passing": 650},
            {"donor_id": "D3", "n_cells": 700, "k_passing": 650},
        ],
    )
    r21_lo = evaluate_gate38_lot(lot_lo_eq, side_contract)
    _rec(
        "T21_exact_frechet_upper_and_lower_boundary_equality_no_rounding_false_fail",
        r21_hi["pass"]
        and r21_lo["pass"]
        and r21_hi["gate_id"] == "GATE-38"
        and r21_hi["producer_gate_id"] == "GATE-38",
        f"hi_1200_1260={r21_hi['verdict']}|lo_65_70={r21_lo['verdict']}",
    )

    return results


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_receipt(side_contract: dict[str, Any]) -> dict[str, Any]:
    audit = build_trajectory_and_copula_audit()
    self_tests = run_self_tests(side_contract)
    passed = sum(1 for t in self_tests if t["passed"])
    all_ok = passed == len(self_tests)
    return {
        "schema_version": "iip0059_five_transgene_joint_coverage_verification_v0.9.0",
        "gate_id": "GATE-38",
        "contribution_id": "IIP-0059",
        "decision_id": "DEC-140",
        "generated_date": "2026-12-03",
        "overall_status": "PASSED" if all_ok else "FAILED",
        "live_odds_delta_pp": 0.0,
        "side_contract_sha256": sha256_file(SIDE_CONTRACT_PATH),
        "self_tests_passed": passed,
        "self_tests_total": len(self_tests),
        "self_tests": self_tests,
        "quantitative_audit": audit,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify GATE-38 (IIP-0059 / DEC-140) five-transgene joint coverage & dependence gate.")
    parser.add_argument("--write-receipt", type=Path, default=None, help="Write deterministic verification receipt JSON.")
    parser.add_argument("--check", action="store_true", help="Verify committed receipt matches live self-tests and side contract SHA.")
    parser.add_argument("--evaluate-lot", type=Path, default=None, help="Evaluate a lot record JSON file fail-closed.")
    args = parser.parse_args()

    side_contract = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))

    if args.evaluate_lot is not None:
        try:
            lot_payload = _load_strict_json_text(args.evaluate_lot.read_text(encoding="utf-8"))
        except Exception as exc:
            err_out = {
                "gate_id": "GATE-38",
                "producer_gate_id": "GATE-38",
                "verdict": "HOLD_MALFORMED_LOT_RECORD",
                "pass": False,
                "release_authorizing": False,
                "authority_scope": "COMPANION_JOINT_COVERAGE_CHECK",
                "reasons": [f"HOLD_MALFORMED_LOT_RECORD: strict JSON parse failed: {exc}"],
                "warnings": [],
                "diagnostics": {},
            }
            print(json.dumps(err_out, indent=2))
            return 2
        verdict = evaluate_gate38_lot(lot_payload, side_contract)
        print(json.dumps(verdict, indent=2))
        return 0 if verdict["pass"] else 2

    receipt = build_receipt(side_contract)
    passed = receipt["self_tests_passed"]
    total = receipt["self_tests_total"]
    all_ok = receipt["overall_status"] == "PASSED"

    if args.write_receipt is not None:
        args.write_receipt.parent.mkdir(parents=True, exist_ok=True)
        args.write_receipt.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")

    if args.check:
        if not DEFAULT_RECEIPT_PATH.exists():
            print(f"FAIL: missing committed receipt {DEFAULT_RECEIPT_PATH}", file=sys.stderr)
            return 1
        committed = json.loads(DEFAULT_RECEIPT_PATH.read_text(encoding="utf-8"))
        if committed != receipt:
            print("FAIL: committed GATE-38 receipt drifts from live verifier output.", file=sys.stderr)
            return 1

    print(
        f"{'PASS' if all_ok else 'FAIL'}: GATE-38 (IIP-0059 / DEC-140) self_tests={passed}/{total} "
        f"odds_delta=+0.00pp side_contract_sha256={receipt['side_contract_sha256'][:16]}..."
    )
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
