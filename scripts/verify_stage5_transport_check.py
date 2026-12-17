#!/usr/bin/env python3
"""OpenIslet /checks v1 — Stage 5 Independent Verification of One Existing Transport Calculation.

Strictly READ-ONLY against the OpenIslet science repository, OpenIslet-Website repository,
and `user-home .openislet`. Uses only Python stdlib + NumPy, has ZERO AST `assert` statements and ZERO bare `except:`
blocks, spends `$0.00` GPU, and maintains strict `+0.00 pp` computational odds isolation.

Implements Astra 6.3's Stage 5 stop-or-proceed contract:
  1. Calls OpenIslet's existing 3D Crank-Nicolson FVM insulin shut-off solver
     (`verify_iip0056_route4_omentum_and_exvivo_rest.compute_3d_fvm_insulin_shutoff_t50`) in its
     actual valid operating domain (read-only), including adverse >3.0 min failure corners, +/-20%
     diffusivity sensitivity, and documenting the solver's 240-step horizon cap and t_50-only output.
  2. Independently verifies dimensional consistency (Buckingham Pi length/diffusivity invariance +
     time-scale scaling law) and mass/flux conservation (steady-state, per-step transient, cumulative,
     and exact integral holdup identity int_0^inf F(t) dt = 1/k_int + M_0/J_0).
  3. Independently verifies 3 exact analytic Fourier-series limiting cases (uniform slab Dirichlet
     clean, Robin 10 um fibrin Bi=3.0, and unilateral top-adiabatic) plus instantaneous-shutoff and
     reaction-limited asymptotes against OpenIslet's 3D FVM solver.
  4. Runs independent numerical cross-checks (exact continuous-time spectral eigenmode solver,
     independent 2nd-order BDF2 direct-Thomas tridiagonal time-marcher out to 30 min, and a standalone
     3D heterogeneous-diffusivity Crank-Nicolson solver) plus a uniform 1.5x 3-mesh & time-step
     convergence study reporting BOTH t_50 AND t_90, mean transit, amplitude, tail S(15 min),
     baseline, time origin, censoring, and tracer step-origin anti-rebasing (`verify_iip0070_stage0_harvest.py`).
  5. Independently reproduces the exact `4.338527 min` BPR-15 equal-half-time counterexample from
     `run_layer4_tissue_and_metabolic_twin.py` (3 curves sharing t_50 = 4.338527 min, t_90 spanning
     10.055-19.173 min, exercise glucose nadirs reversing across 3.50 mM) via an independent RK4 ODE
     integrator at both dt_max=0.25 and refined dt_max=0.10.
  6. Emits and strictly validates the Stage-5 `conditional_model` claim record through
     `checks_schema_v1.validate_claim_record(..., require_evidence_payload=True)` with
     `synthetic_model_evidence=True` and explicit deferral of any new coupled multiphysics rewrite
     unless a named unresolved decision requires it.

Run cleanly without bytecode artifacts:
    PYTHONDONTWRITEBYTECODE=1 python3 -B verify_stage5_transport_check.py
    PYTHONDONTWRITEBYTECODE=1 python3 -O -B verify_stage5_transport_check.py --check
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import re
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np

STAGING_DIR = Path(__file__).resolve().parent
if str(STAGING_DIR) not in sys.path:
    sys.path.insert(0, str(STAGING_DIR))

import checks_schema_v1 as cs  # noqa: E402
import reconcile_stage1_post_audit as r1  # noqa: E402

STAGE5_SCHEMA_VERSION = "openislet_checks_stage5_transport_verification_v1.0.0"
STAGE5_THRESHOLD_CONTRACT_VERSION = "stage5-thresholds-v1"
STAGE5_THRESHOLD_NUMERIC_KEYS: Tuple[str, ...] = (
    "t50_screen_max_min",
    "dec134_t50_max_min",
    "dec134_mean_transit_max_min",
    "dec134_t90_max_min",
    "bpr15_glucose_nadir_min_mM",
    "analytic_tol_min",
    "solver_agreement_tol_min",
    "dt_finest_tol_min",
    "conservation_tol",
    "holdup_identity_tol_min",
    "bpr15_nadir_agreement_tol_mM",
    "buckingham_fvm_tol_min",
    "buckingham_spectral_tol_min",
    "time_scale_fvm_tol_min",
    "time_scale_spectral_tol_min",
)
STAGE5_DEFAULT_THRESHOLD_CONTRACT: Dict[str, Any] = {
    "contract_version": STAGE5_THRESHOLD_CONTRACT_VERSION,
    "t50_screen_max_min": 3.0,
    "dec134_t50_max_min": 4.5,
    "dec134_mean_transit_max_min": 5.5,
    "dec134_t90_max_min": 11.0,
    "bpr15_glucose_nadir_min_mM": 3.50,
    "analytic_tol_min": 0.005,
    "solver_agreement_tol_min": 0.001,
    "dt_finest_tol_min": 1e-4,
    "conservation_tol": 1e-10,
    "holdup_identity_tol_min": 1e-6,
    "bpr15_nadir_agreement_tol_mM": 1e-4,
    "buckingham_fvm_tol_min": 1e-4,
    "buckingham_spectral_tol_min": 1e-5,
    "time_scale_fvm_tol_min": 5e-4,
    "time_scale_spectral_tol_min": 1e-5,
}
DEFAULT_OPENISLET_ROOT = r1.DEFAULT_OPENISLET_ROOT
DEFAULT_WEBSITE_ROOT = r1.DEFAULT_WEBSITE_ROOT
DEFAULT_OUTPUT_PATH = (DEFAULT_OPENISLET_ROOT / "data" / "extracted" / "iip0084_stage5_transport_verification.json") if (STAGING_DIR.parent == DEFAULT_OPENISLET_ROOT) else (STAGING_DIR / "stage5_transport_verification.json")

DEC134_FIXED_15MIN_POLICY_BASIS = "fixed_DEC134_layer4_15min_window_hold_check"

STAGE5_CANONICAL_VALID_DOMAIN_GEOMETRY: Dict[str, Dict[str, Any]] = {
    "monolayer_p150_H95_clean": {
        "h_um": 95.0,
        "pitch_um": 150.0,
        "bilayer": False,
        "fibrin_um": 0.0,
        "top_adiabatic": False,
        "grid": [18, 18, 20],
    },
    "tier1_bilayer_1200IEQ_H120_clean": {
        "h_um": 120.0,
        "pitch_um": 116.45,
        "bilayer": True,
        "fibrin_um": 0.0,
        "top_adiabatic": False,
        "grid": [18, 18, 24],
    },
    "tier1_bilayer_1200IEQ_H120_10um_max_admitted": {
        "h_um": 120.0,
        "pitch_um": 116.45,
        "bilayer": True,
        "fibrin_um": 10.0,
        "top_adiabatic": False,
        "grid": [18, 18, 24],
    },
    "r3p_bilayer_H180_clean": {
        "h_um": 180.0,
        "pitch_um": 104.16,
        "bilayer": True,
        "fibrin_um": 0.0,
        "top_adiabatic": False,
        "grid": [18, 18, 24],
    },
    "r3p_bilayer_H180_10um_adverse_fail": {
        "h_um": 180.0,
        "pitch_um": 104.16,
        "bilayer": True,
        "fibrin_um": 10.0,
        "top_adiabatic": False,
        "grid": [18, 18, 24],
    },
    "sars_unilateral_2500IEQ_H120_adverse_fail": {
        "h_um": 120.0,
        "pitch_um": 80.68,
        "bilayer": True,
        "fibrin_um": 0.0,
        "top_adiabatic": True,
        "grid": [16, 16, 20],
    },
}

# ASTRA-R07-02: Canonical fixed semantic descriptors for Stage-5 conditional_model claim.
# Bound into both `measurement_run_integrity_sha256` and `validate_stage5_transport_receipt`,
# while editorial result strings (`claim_statement`, `display_prose`) stay OUTSIDE `run_key`
# and are validated via the shared deterministic renderer `render_stage5_claim_prose`.
STAGE5_CANONICAL_MODEL_ID = "verify_iip0056.compute_3d_fvm_insulin_shutoff_t50"
STAGE5_CANONICAL_ASSUMPTIONS: Tuple[str, ...] = (
    "Fickian passive insulin diffusion with constant effective diffusivity D_ins = 5.0e-7 cm^2/s in hydrogel and uniform cluster source.",
    "Intrinsic islet secretion shut-off modeled as first-order exponential decay with t50_intrinsic = 1.75 min.",
    "External vascular bed modeled as zero-concentration sink (C=0) across an idealized uniform fibrin resistance film (0.5x D).",
    "No convective washout, cellular internalization, binding/adsorption hysteresis, or physical perifusion calibration.",
)
STAGE5_CANONICAL_NEW_SOLVER_DEFERRAL_REASON = (
    "Per Astra 6.3 Section 2.2 (P2) & Stage-5 stop-rule: defer any new coupled multiphysics "
    "PDE rewrite unless a named, unresolved engineering decision survives existing-solver and "
    "bounding checks and cannot be answered by the existing transport calculation. Priority "
    "goes to independent physical whole-device perifusion data (DEC-134 / GATE-47 G47-02)."
)
STAGE5_CANONICAL_CONTEXT: Dict[str, Any] = {
    "population_or_material": "Synthetic 3D Fickian hydrogel/islet insulin diffusion model (non-physical)",
    "assay_or_protocol": "Stage-5 independent PDE verification (analytic limits, independent solvers, BPR-15 counterexample)",
    "horizon": "0-30 min washout transient (0-1440 min ODE exercise window for BPR-15)",
    "denominator_definition": "6 valid-domain FVM cases + 4 analytic limits + 2 het-3D cases + 3 BPR-15 counterexample curves",
    "exclusions": [
        "Synthetic model verification ONLY; establishes zero physical device safety, viability, or clinical efficacy.",
        "Existing compute_3d_fvm_insulin_shutoff_t50 stops at t_50 without computing t_90 or late tail; independent full-trace solver supplied t_90 and S(15).",
        "New coupled multiphysics solver rewrite is explicitly DEFERRED unless a named unresolved decision requires it.",
    ],
}
STAGE5_CANONICAL_ENDPOINT: Dict[str, Any] = {
    "endpoint_id": "ENDPT-STAGE5-INSULIN-SHUTOFF-VERIFICATION",
    "metric_name": "t50_t90_mean_transit_and_bpr15_nadir",
    "unit": "min_and_mM",
    "time_origin_defined": True,
    "reference_plateau_defined": True,
    "censored": False,
}
STAGE5_CANONICAL_OWNERSHIP: Dict[str, Any] = {
    "owning_source": "scripts/verify_iip0056_route4_omentum_and_exvivo_rest.py",
    "decision_it_may_change": "Defer new multiphysics rewrite and enforce full-curve washout reporting (t_50 + t_90 + tail + origin) before DEC-134 / GATE-47 bench qualification",
    "named_reviewer": "Independent Transport & Metabolic Modeling Reviewer",
}


def format_threshold_number(val: float, min_decimals: int = 2) -> str:
    """Format a threshold preserving full significant precision without rounding away
    boundary distinctions (e.g. 3.5 -> '3.50', 3.5006 -> '3.5006', 0.0001 -> '0.0001') (ASTRA-R06-04)."""
    fv = float(val)
    if not math.isfinite(fv):
        raise ValueError(f"Non-finite threshold value: {val!r}")
    if fv != 0.0 and abs(fv) < 1e-4:
        return f"{fv:.12g}"
    raw = f"{fv:.8f}".rstrip("0")
    if "." not in raw:
        raw += "."
    int_part, frac_part = raw.split(".", 1)
    if len(frac_part) < min_decimals:
        frac_part = frac_part + ("0" * (min_decimals - len(frac_part)))
    return f"{int_part}.{frac_part}" if frac_part else int_part


def format_step_cap_limitation_note(triggered: bool) -> str:
    """Single canonical disclosure generator for the 240-step loop cap limitation (ASTRA-R06-03)."""
    return (
        "Hardcoded range(1, 240) loop fails with RuntimeError if 239*dt_s < t50 "
        f"(verified triggered at dt_s=0.5s: {bool(triggered)}) and halts immediately at t50 without computing t90/tail."
    )


def verify_live_step_cap_limitation(openislet_root: Path = DEFAULT_OPENISLET_ROOT) -> Tuple[bool, str]:
    """Execute the fast (<5 ms) live 240-step cap probe on OpenIslet's verify_iip0056 script (ASTRA-R06-03)."""
    p_v56 = openislet_root / "scripts/verify_iip0056_route4_omentum_and_exvivo_rest.py"
    v56 = _load_readonly_module("_openislet_readonly_v56_stepcap", p_v56)
    c = v56.PINNED_NW08_CONSTANTS
    d_ins = float(c["d_insulin_hydrogel_cm2_s"])
    t50_int = float(c["insulin_intrinsic_t50_min"])
    try:
        v56.compute_3d_fvm_insulin_shutoff_t50(
            h_um=120.0,
            pitch_um=100.0,
            cluster_diam_um=400.0,
            bilayer=False,
            fibrin_um=0.0,
            fibrin_d_factor=0.5,
            d_ins_matrix_cm2_s=d_ins,
            d_ins_islet_cm2_s=d_ins,
            t50_intrinsic_min=t50_int,
            top_adiabatic=False,
            nx=6,
            nz=24,
            dt_s=0.5,
        )
    except RuntimeError as exc:
        return True, str(exc)
    return False, ""


_EXACT_RATIONAL_RE = re.compile(r"^(0|[1-9][0-9]*)/([1-9][0-9]*)$")


def _parse_exact_rational(val: Any, label: str, *, allow_none: bool = False) -> Optional[Fraction]:
    """Parse a canonical reduced non-negative rational string 'n/d' into an exact Fraction (ASTRA-R07-03)."""
    if val is None:
        if allow_none:
            return None
        raise ValueError(f"STAGE5_EXACT_RATIONAL_MISSING ({label})")
    if not isinstance(val, str):
        raise ValueError(f"STAGE5_EXACT_RATIONAL_INVALID_TYPE ({label}): expected 'n/d' string, got {type(val).__name__}")
    m = _EXACT_RATIONAL_RE.fullmatch(val)
    if not m:
        raise ValueError(f"STAGE5_EXACT_RATIONAL_INVALID_FORMAT ({label}): {val!r}")
    num = int(m.group(1))
    den = int(m.group(2))
    if math.gcd(num, den) != 1:
        raise ValueError(f"STAGE5_EXACT_RATIONAL_NOT_REDUCED ({label}): {val!r}")
    return Fraction(num, den)


def _recompute_monotone_trace_verdict(
    *,
    exact_rational_endpoints: Mapping[str, Any],
    has_analytical_tail_bound: bool,
    trapezoidal_est: Optional[float],
    dec134_t50_max: float,
    dec134_t90_max: float,
    dec134_mean_max: float,
) -> Dict[str, Any]:
    """Deterministically reproduce `checks_schema_v1.evaluate_kinetic_trace_claim` verdicts
    on a monotone non-increasing synthetic trace using EXACT rational (`fractions.Fraction`)
    interval endpoints — rounding ONLY for display, never before threshold comparisons
    (ASTRA-R06-02, ASTRA-R07-03)."""
    if not isinstance(exact_rational_endpoints, Mapping):
        raise ValueError("STAGE5_EXACT_RATIONAL_ENDPOINTS_MISSING: expected object.")
    t50_lo_f = _parse_exact_rational(exact_rational_endpoints.get("t50_lo"), "exact_rational.t50_lo")
    t50_ub_f = _parse_exact_rational(exact_rational_endpoints.get("t50_ub"), "exact_rational.t50_ub")
    t90_lo_f = _parse_exact_rational(exact_rational_endpoints.get("t90_lo"), "exact_rational.t90_lo")
    t90_ub_f = _parse_exact_rational(exact_rational_endpoints.get("t90_ub"), "exact_rational.t90_ub")
    area_lb_f = _parse_exact_rational(exact_rational_endpoints.get("area_lb"), "exact_rational.area_lb")
    area_ub_obs_f = _parse_exact_rational(exact_rational_endpoints.get("area_ub_obs"), "exact_rational.area_ub_obs")
    if has_analytical_tail_bound:
        tail_ub_delta_f = _parse_exact_rational(
            exact_rational_endpoints.get("tail_ub_delta"), "exact_rational.tail_ub_delta"
        )
        total_area_ub_f = _parse_exact_rational(
            exact_rational_endpoints.get("total_area_ub"), "exact_rational.total_area_ub"
        )
        if area_ub_obs_f is not None and tail_ub_delta_f is not None and total_area_ub_f != (area_ub_obs_f + tail_ub_delta_f):
            raise ValueError("STAGE5_EXACT_RATIONAL_TOTAL_UB_IDENTITY_MISMATCH")
    else:
        tail_ub_delta_f = _parse_exact_rational(
            exact_rational_endpoints.get("tail_ub_delta"), "exact_rational.tail_ub_delta", allow_none=True
        )
        total_area_ub_f = _parse_exact_rational(
            exact_rational_endpoints.get("total_area_ub"), "exact_rational.total_area_ub", allow_none=True
        )
        if tail_ub_delta_f is not None or total_area_ub_f is not None:
            raise ValueError("STAGE5_EXACT_RATIONAL_UNEXPECTED_OPEN_TAIL_BOUND")

    if (
        t50_lo_f is None
        or t50_ub_f is None
        or t90_lo_f is None
        or t90_ub_f is None
        or area_lb_f is None
        or area_ub_obs_f is None
    ):
        raise ValueError("STAGE5_EXACT_RATIONAL_REQUIRED_ENDPOINT_NONE")

    t50_max_frac = Fraction(str(float(dec134_t50_max)))
    t90_max_frac = Fraction(str(float(dec134_t90_max)))
    mean_max_frac = Fraction(str(float(dec134_mean_max)))

    breaches = (t50_lo_f > t50_max_frac) or (t90_lo_f > t90_max_frac) or (area_lb_f > mean_max_frac)
    t50_straddles = t50_lo_f <= t50_max_frac < t50_ub_f
    t90_straddles = t90_lo_f <= t90_max_frac < t90_ub_f
    mean_straddles = (total_area_ub_f is not None) and (area_lb_f <= mean_max_frac < total_area_ub_f)
    monotone_straddles = bool(t50_straddles or t90_straddles or mean_straddles)

    if total_area_ub_f is not None and tail_ub_delta_f is not None:
        if total_area_ub_f <= mean_max_frac:
            mean_status = "bounded_by_analytical_tail_upper_bound"
            tail_indeterminate = False
            mean_val: Optional[float] = (
                None
                if (breaches or monotone_straddles)
                else (
                    round(float(trapezoidal_est), 6)
                    if (trapezoidal_est is not None and float(tail_ub_delta_f) <= 1e-4)
                    else None
                )
            )
        else:
            mean_status = "unresolved_tail_bound_crosses_threshold"
            tail_indeterminate = True
            mean_val = None
    else:
        mean_status = "unresolved_open_tail"
        tail_indeterminate = True
        mean_val = None

    if breaches:
        return {
            "finding": "outside_bound",
            "reason_code": "TAIL_OR_TRANSIT_BOUND_BREACHED",
            "mean_transit_status": mean_status,
            "mean_transit_min": None,
        }
    if tail_indeterminate:
        return {
            "finding": "unresolved",
            "reason_code": "HOLD_DEC134_INDETERMINATE_TAIL",
            "mean_transit_status": mean_status,
            "mean_transit_min": None,
        }
    if monotone_straddles:
        return {
            "finding": "unresolved",
            "reason_code": "HOLD_DEC134_MONOTONE_INTERVAL_STRADDLES_THRESHOLD",
            "mean_transit_status": "unresolved_monotone_interval_straddles_threshold",
            "mean_transit_min": None,
        }
    return {
        "finding": "inside_bound",
        "reason_code": "ALL_CURVE_BOUNDS_SATISFIED",
        "mean_transit_status": mean_status,
        "mean_transit_min": mean_val,
    }


def render_stage5_claim_prose(stage5_doc: Mapping[str, Any]) -> Tuple[str, str]:
    """Single shared deterministic renderer for Stage-5 `claim_statement` and `display_prose`
    used identically by `build_stage5_transport_verification`, `reassess_stage5_transport_report`,
    and `validate_stage5_transport_receipt` (ASTRA-R07-02)."""
    tc = stage5_doc["threshold_contract"]
    ver = str(tc["contract_version"])
    ana_disp = format_threshold_number(float(tc["analytic_tol_min"]), 2)
    solv_disp = format_threshold_number(float(tc["solver_agreement_tol_min"]), 2)
    t50_scr_disp = format_threshold_number(float(tc["t50_screen_max_min"]), 2)
    nadir_disp = format_threshold_number(float(tc["bpr15_glucose_nadir_min_mM"]), 2)
    dec134_t50_disp = format_threshold_number(float(tc["dec134_t50_max_min"]), 2)
    dec134_t90_disp = format_threshold_number(float(tc["dec134_t90_max_min"]), 2)
    dec134_mean_disp = format_threshold_number(float(tc["dec134_mean_transit_max_min"]), 2)

    all_passed = bool(stage5_doc["all_verification_checks_passed"])
    failed_checks = [str(x) for x in (stage5_doc.get("failed_verification_checks") or [])]

    claim = stage5_doc["stage5_conditional_model_claim_record"]
    cq = claim["evidence_payload"]["computed_quantities"]
    max_spec = float(cq["max_uniform_spectral_diff_min"])
    max_bdf2 = float(cq["max_uniform_bdf2_diff_min"])
    max_bdf2_t90 = float(cq["max_uniform_spectral_vs_bdf2_t90_diff_min"])
    max_het_spec = max(
        float(cq["heterogeneous_3d_t50_abs_diff_min"]),
        float(cq["heterogeneous_3d_asymmetric_bilayer_t50_abs_diff_min"]),
    )

    if not all_passed:
        claim_statement = (
            "SOLVER VERIFICATION FAILED on OpenIslet's 3D FVM insulin shut-off cross-check "
            f"(compute_3d_fvm_insulin_shutoff_t50) under threshold contract ({ver}: "
            f"analytic_tol={ana_disp} min, solver_tol={solv_disp} min, nadir_min={nadir_disp} mM): "
            f"failed checks={failed_checks}; "
            f"max uniform spectral diff={max_spec:.6f} min, "
            f"max uniform BDF2 diff={max_bdf2:.6f} min, "
            f"max uniform BDF2 t90 diff={max_bdf2_t90:.6f} min, "
            f"max het-3D spectral diff={max_het_spec:.6f} min."
        )
        display_prose = (
            f"ADVERSE SOLVER VERIFICATION FAILURE under threshold contract ({ver}: "
            f"analytic_tol={ana_disp} min, solver_tol={solv_disp} min, nadir_min={nadir_disp} mM): "
            f"independent transport verification failed ({', '.join(failed_checks)}); "
            "positive numerical verification withheld."
        )
        return claim_statement, display_prose

    analytic = stage5_doc["analytic_fourier_limiting_cases"]
    max_analytic_err = max(
        float(analytic["dirichlet_clean_uniform_slab_H120um"]["fvm_nz_refinement"][-1]["abs_error_vs_analytic_min"]),
        float(analytic["robin_10um_fibrin_uniform_slab_H120um"]["abs_error_vs_analytic_min"]),
        float(analytic["unilateral_top_adiabatic_uniform_slab_H120um"]["abs_error_vs_analytic_min"]),
        float(analytic["unilateral_top_adiabatic_robin_10um_fibrin_uniform_slab_H120um"]["abs_error_vs_analytic_min"]),
        float(analytic["reaction_limited_fast_diffusion_asymptote_1000xD"]["abs_error_min"]),
    )
    cons = stage5_doc["dimensional_and_conservation_verification"]["mass_and_flux_conservation"]
    max_mbe_all = max(
        float(cons["max_openislet_ss_rel_mbe"]),
        float(cons["max_openislet_step_rel_mbe"]),
        float(cons["max_openislet_cum_rel_mbe"]),
        float(cons["max_independent_bdf2_step_rel_mbe"]),
        float(cons["max_independent_bdf2_cum_rel_mbe"]),
    )
    het_bdf2_raw = [
        cq.get("heterogeneous_3d_bdf2_t50_abs_diff_min"),
        cq.get("heterogeneous_3d_bdf2_t90_abs_diff_min"),
        cq.get("heterogeneous_3d_asymmetric_bilayer_bdf2_t50_abs_diff_min"),
        cq.get("heterogeneous_3d_asymmetric_bilayer_bdf2_t90_abs_diff_min"),
    ]
    het_bdf2_str = (
        f"{max(float(v) for v in het_bdf2_raw):.6f}"
        if all(v is not None and math.isfinite(float(v)) for v in het_bdf2_raw)
        else "n/a"
    )
    r3p_blk = stage5_doc["diffusivity_pm20pct_sensitivity"]["r3p_bilayer_H180_clean"]
    r3p_crosses = bool(r3p_blk["crosses_t50_decision_boundary"])
    r3p_adj_lbl = str(r3p_blk["adjudication"])
    r3p_lo_v = float(r3p_blk["sweeps"][2]["t50_3d_fvm_min"])
    r3p_hi_v = float(r3p_blk["sweeps"][0]["t50_3d_fvm_min"])
    r3p_rel_phrase = (
        "crosses"
        if r3p_crosses
        else ("stays below" if r3p_adj_lbl == "inside_bound_within_pm20pct_d" else "exceeds")
    )
    shared_t50 = float(stage5_doc["bpr15_equal_half_time_counterexample"]["independent_reproduction"]["shared_t50_min"])
    valid_trace_breach_cases = [
        str(vrow["case_id"])
        for vrow in (stage5_doc.get("valid_domain_fvm_and_independent_crosschecks") or [])
        if (vrow.get("checks_schema_full_trace_adjudication") or {}).get("finding") == "outside_bound"
    ]
    still_open_prior = [
        c
        for c in (claim.get("open_adverse_findings") or [])
        if isinstance(c, Mapping) and c.get("status") == "OPEN"
    ]
    curve_breach_clause = (
        f" Note: {len(valid_trace_breach_cases)}/6 synthetic full-trace curves exceed the active DEC-134 bounds "
        f"(t50<={dec134_t50_disp}, t90<={dec134_t90_disp}, mean<={dec134_mean_disp} min); "
        "solver agreement remains distinct from curve-bound breaches."
        if valid_trace_breach_cases
        else ""
    )
    prior_open_clause = (
        f" EARLIER ADVERSE CONCERNS STILL OPEN ({len(still_open_prior)} undischarged: "
        f"{', '.join(str(c['finding_id']) for c in still_open_prior)}); explicit LinkedDisposition required before clearing."
        if still_open_prior
        else ""
    )
    claim_statement = (
        "Synthetic uncalibrated transport verification of OpenIslet's existing 3D FVM insulin shut-off solver "
        f"(compute_3d_fvm_insulin_shutoff_t50) under threshold contract ({ver}: analytic_tol={ana_disp} min, "
        f"solver_tol={solv_disp} min, t50_screen_max={t50_scr_disp} min, nadir_min={nadir_disp} mM): "
        f"all 18 numerical verification checks passed (max rel MBE={max_mbe_all:.2e}, 4 exact analytical Fourier "
        f"slab limits max err={max_analytic_err:.6f} min, max uniform spectral diff={max_spec:.6f} min, "
        f"max uniform BDF2 diff={max_bdf2:.6f} min, max uniform BDF2 t90 diff={max_bdf2_t90:.6f} min, "
        f"max het-3D spectral diff={max_het_spec:.6f} min, max het-3D BDF2 diff={het_bdf2_str} min), "
        f"while +/-20% diffusivity uncertainty on R3P H180 clean {r3p_rel_phrase} the {t50_scr_disp} min "
        f"screen ({r3p_lo_v:.4f}-{r3p_hi_v:.4f} min -> {r3p_adj_lbl}) and the BPR-15 {shared_t50:.6f} min "
        "counterexample confirms t_50 alone cannot settle glycemic safety without full washout tail curves "
        f"(t_90, mean transit, S(15), physical perifusion).{curve_breach_clause}{prior_open_clause}"
    )
    display_prose = (
        f"Existing 3D FVM insulin shut-off solver verified numerically against exact analytic limits "
        f"(analytic_tol={ana_disp} min, solver_tol={solv_disp} min) and independent spectral/BDF2 solvers; "
        "physical decision remains unresolved pending DEC-134 / GATE-47 perifusion data "
        f"(synthetic model evidence only; new multiphysics rewrite deferred).{curve_breach_clause}{prior_open_clause}"
    )
    return claim_statement, display_prose


def extract_stage5_fixed_measurement_payload(stage5_doc: Mapping[str, Any]) -> Dict[str, Any]:
    """Extract the immutable fixed-measurement & case-metadata subset of a Stage-5 report,
    strictly separated from mutable threshold/assessment/verdict fields (ASTRA-R06-03).

    Remains bit-identical across valid threshold reassessments (`reassess_stage5_transport_report`)
    while changing immediately if ANY underlying run measurement, geometry, mode, or solver
    limitation field is mutated.
    """
    valid_cases_fixed = []
    for row in stage5_doc.get("valid_domain_fvm_and_independent_crosschecks") or []:
        ta = row.get("checks_schema_full_trace_adjudication") or {}
        valid_cases_fixed.append(
            {
                "case_id": row.get("case_id"),
                "openislet_3d_fvm": row.get("openislet_3d_fvm"),
                "independent_reference": row.get("independent_reference"),
                "fvm_vs_spectral_t50_abs_diff_min": row.get("fvm_vs_spectral_t50_abs_diff_min"),
                "fvm_vs_bdf2_t50_abs_diff_min": row.get("fvm_vs_bdf2_t50_abs_diff_min"),
                "spectral_vs_bdf2_t50_abs_diff_min": row.get("spectral_vs_bdf2_t50_abs_diff_min"),
                "spectral_vs_bdf2_t90_abs_diff_min": row.get("spectral_vs_bdf2_t90_abs_diff_min"),
                "dec134_finite_15min_verdict": row.get("dec134_finite_15min_verdict"),
                "dec134_finite_15min_policy_basis": row.get("dec134_finite_15min_policy_basis"),
                "trace_fixed_measurements": {
                    "trace_source": ta.get("trace_source"),
                    "t50_min": ta.get("t50_min"),
                    "t90_min": ta.get("t90_min"),
                    "t50_monotone_interval_min": ta.get("t50_monotone_interval_min"),
                    "t90_monotone_interval_min": ta.get("t90_monotone_interval_min"),
                    "observed_lower_bound_transit_min": ta.get("observed_lower_bound_transit_min"),
                    "trapezoidal_interpolated_transit_estimate_min": ta.get(
                        "trapezoidal_interpolated_transit_estimate_min"
                    ),
                    "mean_transit_upper_bound_min": ta.get("mean_transit_upper_bound_min"),
                    "analytical_tail_upper_bound_min": ta.get("analytical_tail_upper_bound_min"),
                    "residual_fraction_at_end": ta.get("residual_fraction_at_end"),
                    "exact_rational_endpoints": ta.get("exact_rational_endpoints"),
                },
            }
        )

    diff_fixed: Dict[str, Any] = {}
    for k, blk in sorted((stage5_doc.get("diffusivity_pm20pct_sensitivity") or {}).items()):
        diff_fixed[k] = [
            {
                "d_multiplier": sw.get("d_multiplier"),
                "d_ins_cm2_s": sw.get("d_ins_cm2_s"),
                "t50_3d_fvm_min": sw.get("t50_3d_fvm_min"),
                "t90_spectral_min": sw.get("t90_spectral_min"),
            }
            for sw in (blk.get("sweeps") or [])
        ]

    dim = stage5_doc.get("dimensional_and_conservation_verification") or {}
    buck_fixed = {
        k: v
        for k, v in (dim.get("buckingham_pi_length_diffusivity_invariance") or {}).items()
        if k != "passed"
    }
    tscl_fixed = {
        k: v
        for k, v in (dim.get("time_scale_scaling_law") or {}).items()
        if k != "passed"
    }
    cons_fixed = {
        k: v
        for k, v in (dim.get("mass_and_flux_conservation") or {}).items()
        if k != "all_conservation_bounds_passed"
    }

    analytic_fixed: Dict[str, Any] = {}
    for k, blk in sorted((stage5_doc.get("analytic_fourier_limiting_cases") or {}).items()):
        analytic_fixed[k] = {bk: bv for bk, bv in blk.items() if bk != "within_analytic_tol"}

    het = stage5_doc.get("heterogeneous_3d_direct_crosscheck") or {}
    asym = het.get("asymmetric_bilayer_adiabatic_robin_crosscheck") or {}
    het_fixed = {
        k: v
        for k, v in het.items()
        if k not in ("within_solver_tol", "asymmetric_bilayer_adiabatic_robin_crosscheck")
    }
    het_fixed["asymmetric_bilayer_adiabatic_robin_crosscheck"] = {
        k: v for k, v in asym.items() if k != "within_solver_tol"
    }

    bpr = stage5_doc.get("bpr15_equal_half_time_counterexample") or {}
    bpr_ind = bpr.get("independent_reproduction") or {}
    bpr_curves_fixed = []
    for c in bpr_ind.get("curves") or []:
        ka = c.get("checks_schema_kinetic_adjudication") or {}
        bpr_curves_fixed.append(
            {
                "curve_id": c.get("curve_id"),
                "t50_min": c.get("t50_min"),
                "t90_min": c.get("t90_min"),
                "mean_transit_min": c.get("mean_transit_min"),
                "tail_s15_pct": c.get("tail_s15_pct"),
                "independent_rk4_nadir_dt0p25_mM": c.get("independent_rk4_nadir_dt0p25_mM"),
                "independent_rk4_nadir_dt0p10_mM": c.get("independent_rk4_nadir_dt0p10_mM"),
                "rk4_step_convergence_diff_mM": c.get("rk4_step_convergence_diff_mM"),
                "kinetic_fixed_measurements": {
                    "t50_min": ka.get("t50_min"),
                    "t90_min": ka.get("t90_min"),
                    "t50_monotone_interval_min": ka.get("t50_monotone_interval_min"),
                    "t90_monotone_interval_min": ka.get("t90_monotone_interval_min"),
                    "observed_lower_bound_transit_min": ka.get("observed_lower_bound_transit_min"),
                    "exact_rational_endpoints": ka.get("exact_rational_endpoints"),
                },
            }
        )
    bpr_cc_fixed = [
        {
            k: v
            for k, v in r.items()
            if k not in ("openislet_passes_nadir_screen", "independent_passes_nadir_screen")
        }
        for r in (bpr.get("cross_check_vs_openislet_layer4") or [])
    ]

    claim_rec = stage5_doc.get("stage5_conditional_model_claim_record") or {}
    claim_ep = claim_rec.get("evidence_payload") or {}
    return {
        "inspected_openislet_scripts_sha256": stage5_doc.get("inspected_openislet_scripts_sha256"),
        "valid_domain_fvm_and_independent_crosschecks": valid_cases_fixed,
        "openislet_solver_limitations_observed": stage5_doc.get("openislet_solver_limitations_observed"),
        "diffusivity_pm20pct_sensitivity": diff_fixed,
        "dimensional_and_conservation_verification": {
            "buckingham_pi_length_diffusivity_invariance": buck_fixed,
            "time_scale_scaling_law": tscl_fixed,
            "mass_and_flux_conservation": cons_fixed,
        },
        "analytic_fourier_limiting_cases": analytic_fixed,
        "mesh_and_timestep_convergence_study": stage5_doc.get("mesh_and_timestep_convergence_study"),
        "heterogeneous_3d_direct_crosscheck": het_fixed,
        "tracer_step_origin_anti_rebasing_check": stage5_doc.get("tracer_step_origin_anti_rebasing_check"),
        "bpr15_equal_half_time_counterexample": {
            "shared_t50_min": bpr_ind.get("shared_t50_min"),
            "t90_span_min": bpr_ind.get("t90_span_min"),
            "curves": bpr_curves_fixed,
            "cross_check_vs_openislet_layer4": bpr_cc_fixed,
            "max_nadir_diff_at_dt0p25_mM": bpr.get("max_nadir_diff_at_dt0p25_mM"),
        },
        "valid_domain": claim_ep.get("valid_domain"),
        # ASTRA-R07-02: Bind fixed semantic claim descriptors (model, endpoint, assumptions,
        # deferral rationale, context scope, ownership) while leaving prose OUTSIDE run_key!
        "claim_fixed_descriptors": {
            "model_id": claim_ep.get("model_id"),
            "assumptions": claim_ep.get("assumptions"),
            "new_solver_deferral_reason": claim_ep.get("new_solver_deferral_reason"),
            "endpoint": claim_rec.get("endpoint"),
            "context": claim_rec.get("context"),
            "ownership": claim_rec.get("ownership"),
        },
    }


def compute_stage5_measurement_run_integrity_sha256(stage5_doc: Mapping[str, Any]) -> str:
    """Compute canonical SHA-256 over fixed Stage-5 run measurements & case metadata (ASTRA-R06-03)."""
    return cs.canonical_sha256(extract_stage5_fixed_measurement_payload(stage5_doc))


def build_stage5_threshold_contract(
    overrides: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    """Build and validate a single versioned Stage-5 threshold contract (ASTRA-R05-01)."""
    contract: Dict[str, Any] = dict(STAGE5_DEFAULT_THRESHOLD_CONTRACT)
    if overrides is not None:
        if not isinstance(overrides, Mapping):
            raise ValueError("STAGE5_THRESHOLD_CONTRACT_INVALID: overrides must be a mapping")
        allowed_override_keys = set(STAGE5_THRESHOLD_NUMERIC_KEYS) | {"contract_version"}
        unknown = sorted(set(overrides.keys()) - allowed_override_keys)
        if unknown:
            raise ValueError(f"STAGE5_THRESHOLD_CONTRACT_UNKNOWN_KEYS: {unknown}")
        for k, v in overrides.items():
            if k == "contract_version":
                if v != STAGE5_THRESHOLD_CONTRACT_VERSION:
                    raise ValueError(
                        f"STAGE5_THRESHOLD_CONTRACT_VERSION_MISMATCH: expected {STAGE5_THRESHOLD_CONTRACT_VERSION!r}, got {v!r}"
                    )
                contract[k] = v
            else:
                if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(float(v)) or float(v) <= 0.0:
                    raise ValueError(
                        f"STAGE5_THRESHOLD_CONTRACT_INVALID_VALUE ({k}): expected finite positive number, got {v!r}"
                    )
                contract[k] = float(v)
    return contract


def build_stage5_bound_spec(contract: Mapping[str, Any]) -> Dict[str, Any]:
    """Build `evidence_payload.bound_spec` strictly from the single versioned threshold contract."""
    tc = build_stage5_threshold_contract(contract)
    return {
        "contract_version": tc["contract_version"],
        "t50_screen_max_min": tc["t50_screen_max_min"],
        "dec134_full_washout_bounds_min": {
            "t50_max": tc["dec134_t50_max_min"],
            "mean_transit_max": tc["dec134_mean_transit_max_min"],
            "t90_max": tc["dec134_t90_max_min"],
        },
        "bpr15_exercise_nadir_min_mM": tc["bpr15_glucose_nadir_min_mM"],
        "analytic_tol_min": tc["analytic_tol_min"],
        "solver_agreement_tol_min": tc["solver_agreement_tol_min"],
        "dt_finest_tol_min": tc["dt_finest_tol_min"],
        "conservation_tol": tc["conservation_tol"],
        "holdup_identity_tol_min": tc["holdup_identity_tol_min"],
        "bpr15_nadir_agreement_tol_mM": tc["bpr15_nadir_agreement_tol_mM"],
        "buckingham_fvm_tol_min": tc["buckingham_fvm_tol_min"],
        "buckingham_spectral_tol_min": tc["buckingham_spectral_tol_min"],
        "time_scale_fvm_tol_min": tc["time_scale_fvm_tol_min"],
        "time_scale_spectral_tol_min": tc["time_scale_spectral_tol_min"],
    }


def extract_and_validate_stage5_threshold_contract(
    stage5_doc: Mapping[str, Any],
) -> Dict[str, Any]:
    """Enforce exact 3-way agreement across `stage5_doc.threshold_contract`,
    `claim.assessment_spec.threshold_spec`, and `claim.evidence_payload.bound_spec` (ASTRA-R05-01).

    Rejects missing, extra, nonfinite, non-positive, boolean, wrong-version, or conflicting
    threshold values across all three surfaces.
    """
    req_keys = set(STAGE5_THRESHOLD_NUMERIC_KEYS) | {"contract_version"}

    def _parse_flat(obj: Any, label: str) -> Dict[str, Any]:
        if not isinstance(obj, Mapping):
            raise ValueError(f"STAGE5_THRESHOLD_CONTRACT_MISSING ({label})")
        missing = sorted(req_keys - set(obj.keys()))
        extra = sorted(set(obj.keys()) - req_keys)
        if missing or extra:
            raise ValueError(
                f"STAGE5_THRESHOLD_CONTRACT_KEY_MISMATCH ({label}): missing={missing}, extra={extra}"
            )
        ver = obj.get("contract_version")
        if ver != STAGE5_THRESHOLD_CONTRACT_VERSION:
            raise ValueError(
                f"STAGE5_THRESHOLD_CONTRACT_VERSION_MISMATCH ({label}): expected {STAGE5_THRESHOLD_CONTRACT_VERSION!r}, got {ver!r}"
            )
        parsed: Dict[str, Any] = {"contract_version": ver}
        for k in STAGE5_THRESHOLD_NUMERIC_KEYS:
            v = obj.get(k)
            if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(float(v)) or float(v) <= 0.0:
                raise ValueError(
                    f"STAGE5_THRESHOLD_CONTRACT_INVALID_VALUE ({label}.{k}): expected finite > 0, got {v!r}"
                )
            parsed[k] = float(v)
        return parsed

    top_tc = _parse_flat(stage5_doc.get("threshold_contract"), "stage5_doc.threshold_contract")

    claim = stage5_doc.get("stage5_conditional_model_claim_record")
    if not isinstance(claim, Mapping):
        raise ValueError("STAGE5_MISSING_CLAIM_RECORD")
    aspec = claim.get("assessment_spec")
    if not isinstance(aspec, Mapping):
        raise ValueError("STAGE5_MISSING_ASSESSMENT_SPEC")
    aspec_tc = _parse_flat(aspec.get("threshold_spec"), "claim.assessment_spec.threshold_spec")

    ep = claim.get("evidence_payload")
    if not isinstance(ep, Mapping):
        raise ValueError("STAGE5_MISSING_EVIDENCE_PAYLOAD")
    bspec = ep.get("bound_spec")
    if not isinstance(bspec, Mapping):
        raise ValueError("STAGE5_THRESHOLD_CONTRACT_MISSING (claim.evidence_payload.bound_spec)")
    expected_bspec_keys = {
        "contract_version",
        "t50_screen_max_min",
        "dec134_full_washout_bounds_min",
        "bpr15_exercise_nadir_min_mM",
        "analytic_tol_min",
        "solver_agreement_tol_min",
        "dt_finest_tol_min",
        "conservation_tol",
        "holdup_identity_tol_min",
        "bpr15_nadir_agreement_tol_mM",
        "buckingham_fvm_tol_min",
        "buckingham_spectral_tol_min",
        "time_scale_fvm_tol_min",
        "time_scale_spectral_tol_min",
    }
    missing_b = sorted(expected_bspec_keys - set(bspec.keys()))
    extra_b = sorted(set(bspec.keys()) - expected_bspec_keys)
    if missing_b or extra_b:
        raise ValueError(
            f"STAGE5_THRESHOLD_CONTRACT_KEY_MISMATCH (bound_spec): missing={missing_b}, extra={extra_b}"
        )
    dec_b = bspec.get("dec134_full_washout_bounds_min")
    if not isinstance(dec_b, Mapping) or set(dec_b.keys()) != {"t50_max", "mean_transit_max", "t90_max"}:
        raise ValueError("STAGE5_THRESHOLD_CONTRACT_KEY_MISMATCH (bound_spec.dec134_full_washout_bounds_min)")
    bspec_flat = _parse_flat(
        {
            "contract_version": bspec.get("contract_version"),
            "t50_screen_max_min": bspec.get("t50_screen_max_min"),
            "dec134_t50_max_min": dec_b.get("t50_max"),
            "dec134_mean_transit_max_min": dec_b.get("mean_transit_max"),
            "dec134_t90_max_min": dec_b.get("t90_max"),
            "bpr15_glucose_nadir_min_mM": bspec.get("bpr15_exercise_nadir_min_mM"),
            "analytic_tol_min": bspec.get("analytic_tol_min"),
            "solver_agreement_tol_min": bspec.get("solver_agreement_tol_min"),
            "dt_finest_tol_min": bspec.get("dt_finest_tol_min"),
            "conservation_tol": bspec.get("conservation_tol"),
            "holdup_identity_tol_min": bspec.get("holdup_identity_tol_min"),
            "bpr15_nadir_agreement_tol_mM": bspec.get("bpr15_nadir_agreement_tol_mM"),
            "buckingham_fvm_tol_min": bspec.get("buckingham_fvm_tol_min"),
            "buckingham_spectral_tol_min": bspec.get("buckingham_spectral_tol_min"),
            "time_scale_fvm_tol_min": bspec.get("time_scale_fvm_tol_min"),
            "time_scale_spectral_tol_min": bspec.get("time_scale_spectral_tol_min"),
        },
        "claim.evidence_payload.bound_spec",
    )

    for k in STAGE5_THRESHOLD_NUMERIC_KEYS:
        if abs(top_tc[k] - aspec_tc[k]) > 1e-12:
            raise ValueError(
                f"STAGE5_THRESHOLD_CONTRACT_CONFLICT ({k}): "
                f"threshold_contract={top_tc[k]!r} != assessment_spec.threshold_spec={aspec_tc[k]!r}"
            )
        if abs(top_tc[k] - bspec_flat[k]) > 1e-12:
            raise ValueError(
                f"STAGE5_THRESHOLD_CONTRACT_CONFLICT ({k}): "
                f"threshold_contract={top_tc[k]!r} != evidence_payload.bound_spec={bspec_flat[k]!r}"
            )
    return top_tc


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


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _load_readonly_module(module_name: str, file_path: Path) -> Any:
    """Load an OpenIslet Python script strictly read-only without emitting any .pyc bytecode.

    Keys the sys.modules cache by the resolved file path + file digest so invoking Stage 5
    against distinct openislet_root directories in the same process never returns a stale module.
    """
    resolved = file_path.resolve()
    path_key = hashlib.sha256(f"{resolved}:{_sha256_file(resolved)}".encode("utf-8")).hexdigest()[:16]
    scoped_name = f"{module_name}_{path_key}"
    prev_dont_write = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        cached = sys.modules.get(scoped_name)
        if cached is not None and getattr(cached, "__file__", None) == str(resolved):
            return cached
        spec = importlib.util.spec_from_file_location(scoped_name, str(resolved))
        if spec is None or spec.loader is None:
            raise ImportError(f"Unable to load module spec from {resolved}")
        mod = importlib.util.module_from_spec(spec)
        sys.modules[scoped_name] = mod
        spec.loader.exec_module(mod)
        return mod
    finally:
        sys.dont_write_bytecode = prev_dont_write


def _stable_modal_response_scalar(mu: float, k_int: float, t_s: float) -> float:
    """Numerically stable modal excess factor k*(exp(-k*t) - exp(-mu*t))/(mu - k) with zero cancellation.

    Uses -expm1(-x)/x where x = (mu - k)*t so the removable 0/0 singularity at mu == k and
    near-resonance regimes (|mu - k| ~ 1e-12..1e-8) remain exact to machine precision.
    """
    if t_s <= 0.0:
        return 0.0
    base_exp = math.exp(-k_int * t_s)
    diff = mu - k_int
    x = diff * t_s
    if abs(x) < 1e-6:
        # Exact Taylor series of -expm1(-x)/x = 1 - x/2 + x^2/6 - x^3/24 + x^4/120
        phi1 = 1.0 - x * (0.5 - x * ((1.0 / 6.0) - x * ((1.0 / 24.0) - x * (1.0 / 120.0))))
    else:
        phi1 = -math.expm1(-x) / x
    return k_int * t_s * base_exp * phi1


def _stable_modal_factors_vector(evals: np.ndarray, k_int: float, t_s: float) -> np.ndarray:
    """Vectorized warning-free modal response factors (mu*exp(-k*t) - k*exp(-mu*t))/(mu - k).

    Avoids evaluating 0/0 in untaken np.where branches (safe under Python -W error) and avoids
    catastrophic cancellation near resonance mu ~= k_int via masked np.expm1.
    """
    if t_s <= 0.0:
        return np.ones_like(evals, dtype=np.float64)
    base_exp = math.exp(-k_int * t_s)
    x = (evals - k_int) * t_s
    small = np.abs(x) < 1e-6
    phi1 = np.empty_like(x, dtype=np.float64)
    xs = x[small]
    phi1[small] = 1.0 - xs * (0.5 - xs * ((1.0 / 6.0) - xs * ((1.0 / 24.0) - xs * (1.0 / 120.0))))
    xl = x[~small]
    phi1[~small] = -np.expm1(-xl) / xl
    return base_exp * (1.0 + (k_int * t_s) * phi1)


def _bisect_descending_quantile(
    fn: Callable[[float], float],
    target: float,
    lo_s: float = 0.0,
    hi_s: float = 60.0,
    max_hi_s: float = 7200.0,
) -> float:
    """Bisect a monotonically decreasing survival/flux curve fn(t_s) to find fn(t*) = target."""
    hi = hi_s
    while fn(hi) > target and hi < max_hi_s:
        hi *= 2.0
    if fn(hi) > target:
        raise RuntimeError(f"Curve did not reach target={target} within {hi} s")
    lo = lo_s
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if fn(mid) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# =============================================================================
# 1. Exact Analytic Fourier-Series Limiting Cases (1D Planar Uniform Slab)
# =============================================================================
def _solve_robin_eigenvalues(biot: float, n_modes: int = 160) -> List[float]:
    """Solve xi_m * tan(xi_m) = Bi for m = 0..n_modes-1 in (m*pi, (m+1/2)*pi)."""
    roots: List[float] = []
    for m in range(n_modes):
        lo = m * math.pi + 1e-12
        hi = (m + 0.5) * math.pi - 1e-12
        for _ in range(90):
            mid = 0.5 * (lo + hi)
            if mid * math.tan(mid) < biot:
                lo = mid
            else:
                hi = mid
        roots.append(0.5 * (lo + hi))
    return roots


def exact_analytic_slab_shutoff(
    *,
    h_um: float,
    fibrin_um: float,
    fibrin_d_factor: float,
    d_ins_cm2_s: float,
    t50_intrinsic_min: float,
    top_adiabatic: bool = False,
    n_modes: int = 200,
) -> Dict[str, Any]:
    """Exact Fourier-series analytical solution for a uniform-source planar slab.

    PDE: dC/dt = D * d^2C/dz^2 + s_0 * exp(-k_int * t) on z in [-L, +L]
         (or [0, H] with dC/dz(H) = 0 when top_adiabatic=True, equivalent by reflection to L_eff = H).
    Boundary condition at active face(s): -D * dC/dn = (D_ext / L_fib) * C (Dirichlet C=0 if L_fib=0).
    """
    h_cm = h_um * 1e-4
    l_eff_cm = h_cm if top_adiabatic else 0.5 * h_cm
    fib_cm = fibrin_um * 1e-4
    d_ext = d_ins_cm2_s * (fibrin_d_factor if fibrin_um > 0.0 else 1.0)
    k_int = math.log(2.0) / (t50_intrinsic_min * 60.0)

    weights: List[float] = []
    mus: List[float] = []
    if fib_cm <= 0.0:
        biot: Optional[float] = None
        for m in range(n_modes):
            xi = 0.5 * (2 * m + 1) * math.pi
            weights.append(2.0 / (xi * xi))
            mus.append(d_ins_cm2_s * ((xi / l_eff_cm) ** 2))
        analytic_holdup_s = (l_eff_cm * l_eff_cm) / (3.0 * d_ins_cm2_s)
    else:
        biot = (d_ext / d_ins_cm2_s) * (l_eff_cm / fib_cm)
        roots = _solve_robin_eigenvalues(biot, n_modes=min(n_modes, 160))
        for xi in roots:
            w = 2.0 * (biot * biot) / ((xi * xi) * (xi * xi + biot * biot + biot))
            weights.append(w)
            mus.append(d_ins_cm2_s * ((xi / l_eff_cm) ** 2))
        analytic_holdup_s = (l_eff_cm * l_eff_cm) / (3.0 * d_ins_cm2_s) + (l_eff_cm * fib_cm) / d_ext

    weight_sum = math.fsum(weights)
    analytic_mean_transit_min = (1.0 / k_int + analytic_holdup_s) / 60.0

    def flux_fraction(t_s: float) -> float:
        # Exact identity: since sum_{m=0}^inf w_m = 1, factoring out exp(-k_int*t) accelerates
        # Fourier convergence from O(m^-2) to O(m^-4), enforces F(0) == 1.0 exactly, and avoids
        # cancellation near mu == k_int via _stable_modal_response_scalar.
        acc = math.exp(-k_int * t_s)
        for w, mu in zip(weights, mus):
            acc += w * _stable_modal_response_scalar(mu, k_int, t_s)
        return acc

    t50_s = _bisect_descending_quantile(flux_fraction, 0.5)
    t90_s = _bisect_descending_quantile(flux_fraction, 0.1)
    return {
        "h_um": h_um,
        "fibrin_um": fibrin_um,
        "top_adiabatic": top_adiabatic,
        "biot_number": round(biot, 6) if biot is not None else None,
        "n_modes": len(weights),
        "mode_weight_sum": round(weight_sum, 8),
        "t50_analytic_min": round(t50_s / 60.0, 6),
        "t90_analytic_min": round(t90_s / 60.0, 6),
        "mean_transit_analytic_min": round(analytic_mean_transit_min, 6),
        "diffusive_holdup_min": round(analytic_holdup_s / 60.0, 6),
        "flux_at_0min": round(flux_fraction(0.0), 8),
        "flux_at_15min_pct": round(100.0 * flux_fraction(900.0), 6),
        "flux_at_30min_pct": round(100.0 * flux_fraction(1800.0), 8),
    }


# =============================================================================
# 2. Independent Reference PDE Solvers (Spectral Eigenmode, BDF2 Thomas, 3D Het-D)
# =============================================================================
def _build_cluster_mask_and_source(
    *,
    h_um: float,
    pitch_um: float,
    cluster_diam_um: float,
    bilayer: bool,
    nx: int,
    nz: int,
    z_c_um: Optional[float] = None,
) -> Tuple[np.ndarray, np.ndarray, float, float]:
    """Independently construct the periodic 3D voxel geometry matching the problem specification."""
    r_cm = 0.5 * cluster_diam_um * 1e-4
    pitch_cm = pitch_um * 1e-4
    h_cm = h_um * 1e-4
    dx = pitch_cm / nx
    dz = h_cm / nz
    xs = (np.arange(nx, dtype=np.float64) + 0.5) * dx
    zs = (np.arange(nz, dtype=np.float64) + 0.5) * dz - 0.5 * h_cm
    X, Y, Z = np.meshgrid(xs, xs, zs, indexing="ij")

    def _pdist(coord: np.ndarray, ctr: float) -> np.ndarray:
        d = np.abs(coord - ctr)
        return np.minimum(d, pitch_cm - d)

    in_cl = np.zeros_like(X, dtype=bool)
    if bilayer:
        margin = 15.0e-4 if h_um >= 170.0 else 5.0e-4
        z_c = (0.5 * h_cm - r_cm - margin) if z_c_um is None else (float(z_c_um) * 1e-4)
        centers = [(0.5 * pitch_cm, 0.5 * pitch_cm, +z_c), (0.0, 0.0, -z_c)]
    else:
        centers = [(0.5 * pitch_cm, 0.5 * pitch_cm, 0.0)]

    for cx, cy, cz in centers:
        in_cl |= (_pdist(X, cx) ** 2 + _pdist(Y, cy) ** 2 + (Z - cz) ** 2) <= (r_cm ** 2)

    n_vox = int(np.sum(in_cl))
    if n_vox == 0:
        raise ValueError("Cluster mask is empty")
    src = np.where(in_cl, 1.0 / float(n_vox), 0.0)
    return in_cl, src, dx, dz


def _build_1d_z_operator(
    *,
    nz: int,
    dz: float,
    d_cm2_s: float,
    fibrin_um: float,
    fibrin_d_factor: float,
    top_adiabatic: bool,
) -> Tuple[np.ndarray, np.ndarray]:
    """Assemble symmetric positive-definite negative-Laplacian Lz and Robin boundary weights b_z."""
    lz = np.zeros((nz, nz), dtype=np.float64)
    gz = d_cm2_s / (dz * dz)
    for k in range(nz - 1):
        lz[k, k] += gz
        lz[k + 1, k + 1] += gz
        lz[k, k + 1] -= gz
        lz[k + 1, k] -= gz

    d_ext = d_cm2_s * (fibrin_d_factor if fibrin_um > 0.0 else 1.0)
    r_b = 0.5 * dz / d_cm2_s + (fibrin_um * 1e-4) / d_ext
    gf_b = 1.0 / (dz * r_b)
    b_z = np.zeros(nz, dtype=np.float64)
    lz[0, 0] += gf_b
    b_z[0] += gf_b
    if not top_adiabatic:
        lz[-1, -1] += gf_b
        b_z[-1] += gf_b
    return lz, b_z


def _solve_tridiagonal_thomas(a_sub: np.ndarray, b_diag: np.ndarray, c_sup: np.ndarray, rhs: np.ndarray) -> np.ndarray:
    """Direct O(n) Thomas algorithm for strictly diagonally dominant SPD tridiagonal systems."""
    n = rhs.size
    c_star = np.zeros(n, dtype=np.float64)
    d_star = np.zeros(n, dtype=np.float64)
    c_star[0] = c_sup[0] / b_diag[0] if n > 1 else 0.0
    d_star[0] = rhs[0] / b_diag[0]
    for i in range(1, n):
        denom = b_diag[i] - a_sub[i - 1] * c_star[i - 1]
        c_star[i] = (c_sup[i] / denom) if i < n - 1 else 0.0
        d_star[i] = (rhs[i] - a_sub[i - 1] * d_star[i - 1]) / denom
    x = np.zeros(n, dtype=np.float64)
    x[-1] = d_star[-1]
    for i in range(n - 2, -1, -1):
        x[i] = d_star[i] - c_star[i] * x[i + 1]
    return x


def independent_spectral_and_bdf2_reference(
    *,
    h_um: float,
    pitch_um: float,
    cluster_diam_um: float,
    bilayer: bool,
    fibrin_um: float,
    fibrin_d_factor: float,
    d_ins_cm2_s: float,
    t50_intrinsic_min: float,
    top_adiabatic: bool = False,
    nx: int = 18,
    nz: int = 24,
    dt_s: float = 2.0,
    horizon_s: float = 1800.0,
    z_c_um: Optional[float] = None,
) -> Dict[str, Any]:
    """Independent reference solver for uniform-D 3D insulin shut-off.

    Exploits exact lateral periodic integration (for laterally uniform D and Robin BCs,
    the total boundary flux J(t) depends solely on the laterally summed z-profile s_bar(z))
    to solve the semi-discrete problem by TWO independent methods:
      (A) Exact continuous-in-time eigendecomposition of Lz (dt -> 0 reference, zero time error).
      (B) Direct Thomas-tridiagonal 2nd-order BDF2 time-marching over [0, horizon_s] with
          per-step and cumulative discrete mass-balance verification.
    """
    _, src, _, dz = _build_cluster_mask_and_source(
        h_um=h_um,
        pitch_um=pitch_um,
        cluster_diam_um=cluster_diam_um,
        bilayer=bilayer,
        nx=nx,
        nz=nz,
        z_c_um=z_c_um,
    )
    lz, b_z = _build_1d_z_operator(
        nz=nz,
        dz=dz,
        d_cm2_s=d_ins_cm2_s,
        fibrin_um=fibrin_um,
        fibrin_d_factor=fibrin_d_factor,
        top_adiabatic=top_adiabatic,
    )
    s_bar = np.sum(src, axis=(0, 1))
    s0 = float(np.sum(s_bar))
    k_int = math.log(2.0) / (t50_intrinsic_min * 60.0)

    # (A) Exact continuous-in-time spectral modal solution (pure elementwise sum avoids BLAS matmul warnings)
    evals, evecs = np.linalg.eigh(lz)
    s_proj = np.sum(evecs * s_bar[:, None], axis=0)
    b_proj = np.sum(evecs * b_z[:, None], axis=0)
    c0_spectral = np.sum(evecs * (s_proj / evals)[None, :], axis=1)
    j0_spectral = float(np.sum(b_z * c0_spectral))
    m0_spectral = float(np.sum(c0_spectral))
    ss_mbe_spectral = abs(j0_spectral - s0) / max(abs(s0), 1e-30)

    def f_spectral(t_s: float) -> float:
        factors = _stable_modal_factors_vector(evals, k_int, t_s)
        return float(np.sum((b_proj * s_proj / evals) * factors)) / j0_spectral

    t50_spec_min = _bisect_descending_quantile(f_spectral, 0.5) / 60.0
    t90_spec_min = _bisect_descending_quantile(f_spectral, 0.1) / 60.0
    exact_mean_transit_min = (1.0 / k_int + m0_spectral / j0_spectral) / 60.0

    # Verify integral holdup identity int_0^60min F(t) dt == 1/k_int + M0/J0
    t_quad = np.linspace(0.0, 3600.0, 3601)
    f_quad = np.array([f_spectral(float(tv)) for tv in t_quad], dtype=np.float64)
    quad_mean_transit_min = float(np.trapezoid(f_quad, t_quad)) / 60.0 if hasattr(np, "trapezoid") else float(np.trapz(f_quad, t_quad)) / 60.0
    holdup_identity_err_min = abs(quad_mean_transit_min - exact_mean_transit_min)

    # (B) Independent 2nd-order BDF2 time-marcher (1st step: 1-step Crank-Nicolson startup, then BDF2)
    a_sub = np.diag(lz, k=-1).copy()
    c_sup = np.diag(lz, k=+1).copy()
    diag_l = np.diag(lz).copy()

    c_ss = _solve_tridiagonal_thomas(a_sub, diag_l, c_sup, s_bar)
    j0_bdf2 = float(np.sum(b_z * c_ss))
    m0_bdf2 = float(np.sum(c_ss))
    ss_mbe_bdf2 = abs(j0_bdf2 - s0) / max(abs(s0), 1e-30)

    n_steps = int(round(horizon_s / dt_s))
    c_prev2 = c_ss.copy()
    times_min: List[float] = [0.0]
    flux_frac: List[float] = [1.0]

    # Step 1: Crank-Nicolson startup (2nd-order accurate)
    inv_2dt = 2.0 / dt_s
    lz_c_prev2 = np.sum(lz * c_prev2[None, :], axis=1)
    rhs1 = inv_2dt * c_prev2 - lz_c_prev2 + s_bar * (1.0 + math.exp(-k_int * dt_s))
    c_prev1 = _solve_tridiagonal_thomas(a_sub, diag_l + inv_2dt, c_sup, rhs1)
    times_min.append(dt_s / 60.0)
    flux_frac.append(float(np.sum(b_z * c_prev1)) / j0_bdf2)

    # Exact mass balance on step 1 (CN)
    m0_mass = float(np.sum(c_prev2))
    m1_mass = float(np.sum(c_prev1))
    dm1 = m1_mass - m0_mass
    s_step1 = 0.5 * dt_s * s0 * (1.0 + math.exp(-k_int * dt_s))
    j_step1 = 0.5 * dt_s * float(np.sum(b_z * (c_prev2 + c_prev1)))
    max_step_mbe = abs(dm1 + j_step1 - s_step1) / max(abs(dm1), abs(j_step1), abs(s_step1), 1e-30)

    # Steps 2..n_steps: BDF2 -> (3/(2*dt) I + Lz) C^{n+1} = (2/dt) C^n - (1/(2*dt)) C^{n-1} + s(t_{n+1})
    bdf2_diag = diag_l + (1.5 / dt_s)
    bdf2_j_cum = 0.0
    bdf2_s_cum = 0.0
    for step in range(2, n_steps + 1):
        t_cur = step * dt_s
        s_cur_vec = s_bar * math.exp(-k_int * t_cur)
        rhs = (2.0 / dt_s) * c_prev1 - (0.5 / dt_s) * c_prev2 + s_cur_vec
        c_next = _solve_tridiagonal_thomas(a_sub, bdf2_diag, c_sup, rhs)

        # Discrete BDF2 conservation identity:
        # sum((1.5*c_next - 2*c_prev1 + 0.5*c_prev2)/dt) + sum(b_z * c_next) == sum(s_cur_vec)
        j_cur_rate = float(np.sum(b_z * c_next))
        s_cur_rate = float(np.sum(s_cur_vec))
        lhs_rate = float(np.sum((1.5 * c_next - 2.0 * c_prev1 + 0.5 * c_prev2) / dt_s)) + j_cur_rate
        step_mbe = abs(lhs_rate - s_cur_rate) / max(abs(lhs_rate), abs(s_cur_rate), 1e-30)
        if step_mbe > max_step_mbe:
            max_step_mbe = step_mbe
        bdf2_j_cum += dt_s * j_cur_rate
        bdf2_s_cum += dt_s * s_cur_rate

        times_min.append(t_cur / 60.0)
        flux_frac.append(j_cur_rate / j0_bdf2)
        c_prev2 = c_prev1
        c_prev1 = c_next

    # Exact telescopic cumulative discrete BDF2 conservation over steps 2..n_steps:
    # sum_{n=2}^N (1.5*M_n - 2*M_{n-1} + 0.5*M_{n-2}) == (1.5*M_N - 0.5*M_{N-1}) - (1.5*M_1 - 0.5*M_0)
    if n_steps >= 2:
        m_n = float(np.sum(c_prev1))
        m_n_minus_1 = float(np.sum(c_prev2))
        dm_bdf2_cum = (1.5 * m_n - 0.5 * m_n_minus_1) - (1.5 * m1_mass - 0.5 * m0_mass)
        cum_bdf2_mbe = abs(dm_bdf2_cum + bdf2_j_cum - bdf2_s_cum) / max(
            abs(m0_mass), abs(bdf2_j_cum), abs(bdf2_s_cum), 1e-30
        )
    else:
        cum_bdf2_mbe = max_step_mbe

    def _interp_crossing(ts: Sequence[float], fs: Sequence[float], target: float) -> Optional[float]:
        for i in range(len(ts) - 1):
            if fs[i] >= target >= fs[i + 1] and fs[i] != fs[i + 1]:
                frac = (fs[i] - target) / (fs[i] - fs[i + 1])
                return ts[i] + frac * (ts[i + 1] - ts[i])
        return None

    t50_bdf2 = _interp_crossing(times_min, flux_frac, 0.5)
    t90_bdf2 = _interp_crossing(times_min, flux_frac, 0.1)
    censored = (t50_bdf2 is None) or (t90_bdf2 is None)
    bdf2_obs_integral_min = sum(
        0.5 * (flux_frac[i] + flux_frac[i + 1]) * (times_min[i + 1] - times_min[i])
        for i in range(len(times_min) - 1)
    )
    idx_15 = min(range(len(times_min)), key=lambda i: abs(times_min[i] - 15.0))

    # Sample at DEC-134 active cadence (0.5 min for t < 5 min, 1.0 min for t >= 5 min up to 30 min)
    cadence_times: List[float] = [0.5 * k for k in range(10)] + [float(k) for k in range(5, 31)]
    cadence_vals: List[float] = [f_spectral(tm * 60.0) for tm in cadence_times]

    return {
        "grid": [nx, nx, nz],
        "dt_s": dt_s,
        "horizon_min": round(horizon_s / 60.0, 4),
        "time_origin_min": 0.0,
        "amplitude_j0": round(j0_spectral, 12),
        "asymptotic_baseline": 0.0,
        "right_censored": censored,
        "spectral_exact_in_time": {
            "t50_min": round(t50_spec_min, 6),
            "t90_min": round(t90_spec_min, 6),
            "mean_transit_min": round(exact_mean_transit_min, 6),
            "quadrature_mean_transit_60min": round(quad_mean_transit_min, 6),
            "holdup_identity_abs_error_min": round(holdup_identity_err_min, 8),
            "tail_s15_pct": round(100.0 * f_spectral(900.0), 6),
            "tail_s30_pct": round(100.0 * f_spectral(1800.0), 8),
            "ss_rel_mass_balance_error": float(f"{ss_mbe_spectral:.4e}"),
        },
        "bdf2_direct_thomas": {
            "t50_min": round(t50_bdf2, 6) if t50_bdf2 is not None else None,
            "t90_min": round(t90_bdf2, 6) if t90_bdf2 is not None else None,
            "observed_integral_30min": round(bdf2_obs_integral_min, 6),
            "tail_s15_pct": round(100.0 * flux_frac[idx_15], 6),
            "tail_s30_pct": round(100.0 * flux_frac[-1], 8),
            "ss_rel_mass_balance_error": float(f"{ss_mbe_bdf2:.4e}"),
            "max_step_bdf2_rel_mass_balance_error": float(f"{max_step_mbe:.4e}"),
            "cumulative_bdf2_rel_mass_balance_error": float(f"{cum_bdf2_mbe:.4e}"),
        },
        "cadence_trace_times_min": cadence_times,
        "cadence_trace_flux_fraction": [round(v, 8) for v in cadence_vals],
    }


def independent_3d_heterogeneous_d_crosscheck(
    *,
    h_um: float = 120.0,
    pitch_um: float = 100.0,
    cluster_diam_um: float = 65.0,
    bilayer: bool = False,
    fibrin_um: float = 10.0,
    fibrin_d_factor: float = 0.5,
    d_islet_cm2_s: float = 2.5e-7,
    d_matrix_cm2_s: float = 5.0e-7,
    t50_intrinsic_min: float = 1.75,
    top_adiabatic: bool = False,
    z_c_um: Optional[float] = None,
    nx: int = 8,
    nz: int = 12,
    dt_s: float = 2.0,
) -> Dict[str, Any]:
    """Independent dense 3D FVM eigensolver + BDF2 modal solver for heterogeneous D_islet != D_matrix.

    Constructs the full 3D negative-Laplacian matrix M directly (size nx*nx*nz) with harmonic-mean
    interior face conductivities and Robin/adiabatic Z-boundaries (zero shared code with OpenIslet's
    Standalone3DFVOperator or PCG!) and solves by TWO time integrators independent of Crank-Nicolson:
      (1) Exact continuous-in-time spectral modal evolution (dt -> 0, zero time-step error), AND
      (2) 2nd-order BDF2 modal time-stepping at dt_s.
    """
    in_cl, src, dx, dz = _build_cluster_mask_and_source(
        h_um=h_um,
        pitch_um=pitch_um,
        cluster_diam_um=cluster_diam_um,
        bilayer=bilayer,
        nx=nx,
        nz=nz,
        z_c_um=z_c_um,
    )
    d3 = np.where(in_cl, d_islet_cm2_s, d_matrix_cm2_s)
    n_tot = nx * nx * nz
    mat = np.zeros((n_tot, n_tot), dtype=np.float64)
    b_rob = np.zeros(n_tot, dtype=np.float64)

    def _idx(i: int, j: int, k: int) -> int:
        return (i * nx + j) * nz + k

    def _hm(a: float, b: float) -> float:
        return 2.0 * a * b / (a + b)

    d_ext = d_matrix_cm2_s * (fibrin_d_factor if fibrin_um > 0.0 else 1.0)
    fib_cm = fibrin_um * 1e-4

    for i in range(nx):
        ip = (i + 1) % nx
        for j in range(nx):
            jp = (j + 1) % nx
            for k in range(nz):
                p = _idx(i, j, k)
                d_here = float(d3[i, j, k])
                # +X periodic face
                px = _idx(ip, j, k)
                gx = _hm(d_here, float(d3[ip, j, k])) / (dx * dx)
                mat[p, p] += gx
                mat[px, px] += gx
                mat[p, px] -= gx
                mat[px, p] -= gx
                # +Y periodic face
                py = _idx(i, jp, k)
                gy = _hm(d_here, float(d3[i, jp, k])) / (dx * dx)
                mat[p, p] += gy
                mat[py, py] += gy
                mat[p, py] -= gy
                mat[py, p] -= gy
                # +Z interior face
                if k + 1 < nz:
                    pz = _idx(i, j, k + 1)
                    gz = _hm(d_here, float(d3[i, j, k + 1])) / (dz * dz)
                    mat[p, p] += gz
                    mat[pz, pz] += gz
                    mat[p, pz] -= gz
                    mat[pz, p] -= gz
                # Z boundaries: bottom always Robin; top Robin unless top_adiabatic=True
                if k == 0 or (k == nz - 1 and not top_adiabatic):
                    r_face = 0.5 * dz / d_here + fib_cm / d_ext
                    gf = 1.0 / (dz * r_face)
                    mat[p, p] += gf
                    b_rob[p] += gf

    s_vec = src.ravel()
    # Exact SPD eigendecomposition of the full 3D heterogeneous FVM matrix (zero BLAS matmul)
    evals, evecs = np.linalg.eigh(mat)
    s_proj = np.sum(evecs * s_vec[:, None], axis=0)
    b_proj = np.sum(evecs * b_rob[:, None], axis=0)
    c0_mode = s_proj / evals
    j0 = float(np.sum(b_proj * c0_mode))
    m0 = float(np.sum(np.sum(evecs * c0_mode[None, :], axis=1)))
    ss_mbe = abs(j0 - float(np.sum(s_vec))) / max(abs(float(np.sum(s_vec))), 1e-30)

    k_int = math.log(2.0) / (t50_intrinsic_min * 60.0)

    # (1) Exact continuous-in-time 3D spectral evolution (truly independent of Crank-Nicolson!)
    def f_3d_spectral(t_s: float) -> float:
        factors = _stable_modal_factors_vector(evals, k_int, t_s)
        return float(np.sum((b_proj * c0_mode) * factors)) / j0

    t50_spec_min = _bisect_descending_quantile(f_3d_spectral, 0.5) / 60.0
    t90_spec_min = _bisect_descending_quantile(f_3d_spectral, 0.1) / 60.0
    mean_transit_min = (1.0 / k_int + m0 / j0) / 60.0

    # (2) Independent 2nd-order BDF2 modal time-march at dt_s (1-step CN startup, then BDF2)
    inv_2dt = 2.0 / dt_s
    c_prev2 = c0_mode.copy()
    c_prev1 = ((inv_2dt - evals) * c_prev2 + s_proj * (1.0 + math.exp(-k_int * dt_s))) / (inv_2dt + evals)
    bdf2_denom = (1.5 / dt_s) + evals

    t_prev = dt_s
    f_prev = float(np.sum(b_proj * c_prev1)) / j0
    t50_bdf2_s: Optional[float] = None
    t90_bdf2_s: Optional[float] = None
    for step in range(2, 901):
        t_cur = step * dt_s
        s_cur = s_proj * math.exp(-k_int * t_cur)
        c_next = ((2.0 / dt_s) * c_prev1 - (0.5 / dt_s) * c_prev2 + s_cur) / bdf2_denom
        f_cur = float(np.sum(b_proj * c_next)) / j0
        if t50_bdf2_s is None and f_cur <= 0.5:
            t50_bdf2_s = t_prev + ((f_prev - 0.5) / max(f_prev - f_cur, 1e-15)) * dt_s
        if t90_bdf2_s is None and f_cur <= 0.1:
            t90_bdf2_s = t_prev + ((f_prev - 0.1) / max(f_prev - f_cur, 1e-15)) * dt_s
            break
        c_prev2 = c_prev1
        c_prev1 = c_next
        t_prev = t_cur
        f_prev = f_cur

    return {
        "grid": [nx, nx, nz],
        "bilayer": bilayer,
        "top_adiabatic": top_adiabatic,
        "fibrin_um": fibrin_um,
        "d_islet_cm2_s": d_islet_cm2_s,
        "d_matrix_cm2_s": d_matrix_cm2_s,
        "t50_independent_direct_3d_min": round(t50_spec_min, 6),
        "t90_independent_direct_3d_min": round(t90_spec_min, 6),
        "t50_independent_3d_bdf2_min": round(t50_bdf2_s / 60.0, 6) if t50_bdf2_s is not None else None,
        "t90_independent_3d_bdf2_min": round(t90_bdf2_s / 60.0, 6) if t90_bdf2_s is not None else None,
        "mean_transit_3d_spectral_min": round(mean_transit_min, 6),
        "tail_s15_pct": round(100.0 * f_3d_spectral(900.0), 6),
        "ss_rel_mass_balance_error": float(f"{ss_mbe:.4e}"),
    }


# =============================================================================
# 3. Independent Reproduction of BPR-15 Equal-Half-Time Counterexample (4.338527 min)
# =============================================================================
def independent_bpr15_equal_t50_counterexample(
    *,
    t_pub_min: float = 5.17,
    viable_endocrine_fraction: float = 0.60,
    dt_max: float = 0.10,
    nadir_min_mM: Optional[float] = None,
    dec134_t50_max_min: Optional[float] = None,
    dec134_t90_max_min: Optional[float] = None,
    dec134_mean_transit_max_min: Optional[float] = None,
) -> Dict[str, Any]:
    """Independently compute the 3 equal-half-time curves (t50 = 4.338527 min) and integrate
    the Layer-4 low-glucose exercise ODE with an independent RK4 stepper."""
    tau_pub = 0.5 * t_pub_min

    def _erlang_surv(t_min: float, k_stages: int, tau_stage: float) -> float:
        x = t_min / tau_stage
        acc = 0.0
        term = 1.0
        for j in range(k_stages):
            if j > 0:
                term *= x / float(j)
            acc += term
        return acc * math.exp(-x)

    def _mix_surv(t_min: float, branches: Sequence[Tuple[float, int, float]]) -> float:
        return sum(w * _erlang_surv(t_min, k, tau) for w, k, tau in branches)

    pub_branches = [(1.0, 2, tau_pub)]
    t50_target = _bisect_descending_quantile(lambda t: _mix_surv(t, pub_branches), 0.5, hi_s=20.0, max_hi_s=200.0)
    one_exp_branches = [(1.0, 1, t50_target / math.log(2.0))]
    tau_slow = 5.0 * t50_target
    tau_fast = -t50_target / math.log((0.5 - 0.2 * math.exp(-t50_target / tau_slow)) / 0.8)
    two_par_branches = [(0.8, 1, tau_fast), (0.2, 1, tau_slow)]

    meals = ((60.0, 60.0), (360.0, 60.0), (840.0, 80.0))
    ex_start, ex_end, ex_int = 448.0, 536.0, 1.51
    k05, nh, g_thresh = 7.2, 4.2, 3.5
    v = float(viable_endocrine_fraction)

    def _meal_rate(t_min: float) -> float:
        r = 0.0
        for t0, grams in meals:
            if t_min > t0:
                dtm = t_min - t0
                r += ((grams * 0.095) / (34.0 * 34.0)) * dtm * math.exp(-dtm / 34.0)
        return r

    def _sec_ins(g_val: float, s_val: float, m_val: float) -> float:
        gp = max(0.5, g_val)
        sp = max(0.0, s_val)
        gs = (sp / (1e-4 + sp)) if sp > 0.0 else 0.0
        base = 6.8 - 0.8 * gs
        clamp = (1.0 - gs * (1.0 - ((gp / 4.20) ** 8))) if gp < 4.20 else 1.0
        return v * (base * clamp + 88.0 * max(0.0, m_val) * clamp)

    def _integrate_nadir(branches: Sequence[Tuple[float, int, float]], step_max: float) -> float:
        n_tr = sum(k for _, k, _ in branches)
        s0 = 0.12 * v
        g0 = 5.1
        m0 = 0.08 * v
        ins0 = _sec_ins(g0, s0, m0)
        y = np.array([g0, 48.0 * v, 0.03 * v, m0, s0, 60.0, m0] + [ins0] * n_tr, dtype=np.float64)

        def _rhs(t: float, state: np.ndarray, ex_val: float) -> np.ndarray:
            G, Ip, X, U, S, Gcg, M_sec = state[0], state[1], state[2], state[3], state[4], state[5], state[6]
            gp = max(0.5, G)
            sp = max(0.0, S)
            gs = (sp / (1e-4 + sp)) if sp > 0.0 else 0.0
            ge = max(0.0, gp - g_thresh)
            ke = max(1.0, k05 - g_thresh)
            hill = (ge ** nh) / ((ke ** nh) + (ge ** nh))
            m_tgt = hill / (1.0 + 1.50 * sp * gs)
            if m_tgt < M_sec:
                tau_sst = 1.85 / (1.0 + 0.8 * sp)
                if gp < 4.20:
                    tau_sst *= (gp / 4.20) ** 4
                tau_m = 6.80 * (1.0 - gs) + tau_sst * gs
            else:
                tau_m = 2.00
            dM = (m_tgt - M_sec) / tau_m
            sec = _sec_ins(gp, sp, M_sec)

            d_tr = np.zeros(n_tr, dtype=np.float64)
            flux_out = 0.0
            pos = 0
            for wb, kb, taub in branches:
                prev_in = sec
                for j in range(kb):
                    cur = state[7 + pos + j]
                    d_tr[pos + j] = (prev_in - cur) / taub
                    prev_in = cur
                flux_out += wb * state[7 + pos + kb - 1]
                pos += kb

            dIp = flux_out - 0.14 * Ip
            dX = 0.035 * (max(0.0, Ip - 45.0) / 100.0 - X)
            dU = (1.2 * v * M_sec - U) / 2.5
            sst_drv = v * (0.65 * U + 0.45 * ((gp ** 4) / (5.8 ** 4 + gp ** 4)))
            dS = (sst_drv - S) / 1.5
            low_g = 1.0 / (1.0 + ((gp / 4.45) ** 6))
            ins_eff = Ip * (1.0 - gs * (1.0 - ((gp / 4.20) ** 8))) if gp < 4.20 else Ip
            gcg_sec = 11.4 + (56.0 * v) * low_g / (1.0 + 0.018 * max(0.0, ins_eff - 52.0) + 0.35 * sp)
            dGcg = gcg_sec - 0.20 * Gcg
            basal = min(1.0, (max(0.0, Ip) / 25.0) ** 2)
            egp = max(0.010, 0.056 * (1.0 + 0.018 * (Gcg - 58.0)) / (1.0 + 0.26 * max(0.0, X)) + 0.068 * (1.0 - basal))
            u_ind = 0.032 * (gp / (1.2 + gp)) * (1.0 + 0.48 * ex_val)
            u_ins = (0.0052 * basal + 0.0135 * max(0.0, X)) * gp * (1.0 + 1.55 * ex_val)
            renal = 0.0065 * max(0.0, gp - 10.0)
            dG = egp + _meal_rate(t) - u_ind - u_ins - renal
            return np.concatenate(([dG, dIp, dX, dU, dS, dGcg, dM], d_tr))

        # Exact breakpoint-aligned piecewise RK4 over [0, 448), [448, 536), [536, 1440]
        # using one-sided open-interval exercise forcing (zero spurious jump exposure at endpoints).
        min_g = float(y[0])
        for seg_a, seg_b, ex_seg in ((0.0, ex_start, 0.0), (ex_start, ex_end, ex_int), (ex_end, 1440.0, 0.0)):
            n_sub = max(1, int(math.ceil((seg_b - seg_a) / step_max)))
            h = (seg_b - seg_a) / float(n_sub)
            for s_idx in range(n_sub):
                t_a = seg_a + s_idx * h
                t_m = t_a + 0.5 * h
                t_b = seg_a + (s_idx + 1) * h
                k1 = _rhs(t_a, y, ex_seg)
                k2 = _rhs(t_m, y + 0.5 * h * k1, ex_seg)
                k3 = _rhs(t_m, y + 0.5 * h * k2, ex_seg)
                k4 = _rhs(t_b, y + h * k3, ex_seg)
                y = y + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
                if float(y[0]) < min_g:
                    min_g = float(y[0])
        return min_g

    eff_nadir_thr = (
        float(nadir_min_mM)
        if nadir_min_mM is not None
        else float(STAGE5_DEFAULT_THRESHOLD_CONTRACT["bpr15_glucose_nadir_min_mM"])
    )
    eff_dec134_t50 = (
        float(dec134_t50_max_min)
        if dec134_t50_max_min is not None
        else float(STAGE5_DEFAULT_THRESHOLD_CONTRACT["dec134_t50_max_min"])
    )
    eff_dec134_t90 = (
        float(dec134_t90_max_min)
        if dec134_t90_max_min is not None
        else float(STAGE5_DEFAULT_THRESHOLD_CONTRACT["dec134_t90_max_min"])
    )
    eff_dec134_mean = (
        float(dec134_mean_transit_max_min)
        if dec134_mean_transit_max_min is not None
        else float(STAGE5_DEFAULT_THRESHOLD_CONTRACT["dec134_mean_transit_max_min"])
    )

    curves: List[Dict[str, Any]] = []
    for cid, branches in (
        ("published_two_equal_serial_stages", pub_branches),
        ("one_exponential_passage_same_t50", one_exp_branches),
        ("two_parallel_80pct_fast_20pct_slow_same_t50", two_par_branches),
    ):
        t50_c = _bisect_descending_quantile(lambda t: _mix_surv(t, branches), 0.5, hi_s=20.0, max_hi_s=200.0)
        t90_c = _bisect_descending_quantile(lambda t: _mix_surv(t, branches), 0.1, hi_s=20.0, max_hi_s=200.0)
        mean_c = sum(w * k * tau for w, k, tau in branches)
        s15_pct = 100.0 * _mix_surv(15.0, branches)
        nadir_025 = _integrate_nadir(branches, 0.25)
        nadir_fine = _integrate_nadir(branches, dt_max)
        # Evaluate sampled trace via checks_schema_v1.evaluate_kinetic_trace_claim under active DEC-134 bounds
        sample_ts = [0.25 * i for i in range(121)]  # 0..30 min
        sample_vs = [_mix_surv(tm, branches) for tm in sample_ts]
        trace_adj = cs.evaluate_kinetic_trace_claim(
            times_min=sample_ts,
            values=sample_vs,
            mode="falling",
            t50_max_min=eff_dec134_t50,
            t90_max_min=eff_dec134_t90,
            mean_transit_max_min=eff_dec134_mean,
            min_window_min=15.0,
        )
        curves.append(
            {
                "curve_id": cid,
                "t50_min": round(t50_c, 6),
                "t90_min": round(t90_c, 6),
                "mean_transit_min": round(mean_c, 6),
                "tail_s15_pct": round(s15_pct, 4),
                "independent_rk4_nadir_dt0p25_mM": round(nadir_025, 6),
                "independent_rk4_nadir_dt0p10_mM": round(nadir_fine, 6),
                "rk4_step_convergence_diff_mM": round(abs(nadir_025 - nadir_fine), 8),
                "passes_nadir_screen": bool(nadir_fine >= eff_nadir_thr),
                "checks_schema_kinetic_adjudication": {
                    "finding": trace_adj["finding"],
                    "reason_code": trace_adj["reason_code"],
                    "t50_min": trace_adj.get("t50_min"),
                    "t90_min": trace_adj.get("t90_min"),
                    "t50_monotone_interval_min": trace_adj["monotone_bounds"]["t50_monotone_interval_min"],
                    "t90_monotone_interval_min": trace_adj["monotone_bounds"]["t90_monotone_interval_min"],
                    "observed_lower_bound_transit_min": trace_adj.get("observed_lower_bound_transit_min"),
                    "mean_transit_min": trace_adj.get("mean_transit_min"),
                    "exact_rational_endpoints": trace_adj["monotone_bounds"]["exact_rational_endpoints"],
                },
            }
        )

    return {
        "shared_t50_min": round(t50_target, 6),
        "nadir_threshold_mM": eff_nadir_thr,
        "t90_span_min": [min(c["t90_min"] for c in curves), max(c["t90_min"] for c in curves)],
        "decisions_reverse_across_nadir_screen": (
            any(c["passes_nadir_screen"] for c in curves)
            and any(not c["passes_nadir_screen"] for c in curves)
        ),
        "curves": curves,
    }


def build_stage5_transport_verification(
    *,
    openislet_root: Path = DEFAULT_OPENISLET_ROOT,
    threshold_overrides: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    """Execute complete Stage 5 independent transport verification read-only."""
    if not openislet_root.is_dir():
        raise FileNotFoundError(f"OpenIslet repository not found: {openislet_root}")

    tc = build_stage5_threshold_contract(threshold_overrides)
    t50_screen_max = float(tc["t50_screen_max_min"])
    dec134_t50_max = float(tc["dec134_t50_max_min"])
    dec134_t90_max = float(tc["dec134_t90_max_min"])
    dec134_mean_max = float(tc["dec134_mean_transit_max_min"])
    analytic_tol_min = float(tc["analytic_tol_min"])
    solver_tol_min = float(tc["solver_agreement_tol_min"])
    dt_finest_tol_min = float(tc["dt_finest_tol_min"])
    conservation_tol = float(tc["conservation_tol"])
    holdup_identity_tol_min = float(tc["holdup_identity_tol_min"])
    bpr15_nadir_min_mM = float(tc["bpr15_glucose_nadir_min_mM"])
    bpr15_nadir_diff_tol_mM = float(tc["bpr15_nadir_agreement_tol_mM"])
    buckingham_fvm_tol = float(tc["buckingham_fvm_tol_min"])
    buckingham_spec_tol = float(tc["buckingham_spectral_tol_min"])
    time_scale_fvm_tol = float(tc["time_scale_fvm_tol_min"])
    time_scale_spec_tol = float(tc["time_scale_spectral_tol_min"])

    p_v56 = openislet_root / "scripts/verify_iip0056_route4_omentum_and_exvivo_rest.py"
    p_l4 = openislet_root / "scripts/run_layer4_tissue_and_metabolic_twin.py"
    p_v70 = openislet_root / "scripts/verify_iip0070_stage0_harvest.py"
    p_reg = openislet_root / "data/protocols/blueprint_spec_registry.json"

    sha_v56 = _sha256_file(p_v56)
    sha_l4 = _sha256_file(p_l4)
    sha_v70 = _sha256_file(p_v70)
    sha_reg = _sha256_file(p_reg)

    v56 = _load_readonly_module("_openislet_readonly_v56", p_v56)
    l4 = _load_readonly_module("_openislet_readonly_l4", p_l4)
    v70 = _load_readonly_module("_openislet_readonly_v70", p_v70)

    c = v56.PINNED_NW08_CONSTANTS
    d_ins = float(c["d_insulin_hydrogel_cm2_s"])
    t50_int = float(c["insulin_intrinsic_t50_min"])
    vol_ieq = float(c["vol_1_ieq_cm3"])
    r_cl = 0.5 * 65.0 * 1e-4
    v_cl = (4.0 / 3.0) * math.pi * (r_cl ** 3)

    def _bilayer_pitch_um(loading_ieq_cm2: float) -> float:
        return math.sqrt(1.0 / (0.5 * (loading_ieq_cm2 * vol_ieq / v_cl))) * 1e4

    p1200 = _bilayer_pitch_um(1200.0)
    p2500 = _bilayer_pitch_um(2500.0)

    # -------------------------------------------------------------------------
    # 1. Valid-domain invocation of OpenIslet's compute_3d_fvm_insulin_shutoff_t50
    #    + Independent Spectral & BDF2 full-trace cross-check (t50, t90, mean, tail)
    # -------------------------------------------------------------------------
    operating_specs = [
        (
            "monolayer_p150_H95_clean",
            dict(h_um=95.0, pitch_um=150.0, cluster_diam_um=65.0, bilayer=False, fibrin_um=0.0, fibrin_d_factor=0.5, top_adiabatic=False, nx=18, nz=20),
        ),
        (
            "tier1_bilayer_1200IEQ_H120_clean",
            dict(h_um=120.0, pitch_um=p1200, cluster_diam_um=65.0, bilayer=True, fibrin_um=0.0, fibrin_d_factor=0.5, top_adiabatic=False, nx=18, nz=24),
        ),
        (
            "tier1_bilayer_1200IEQ_H120_10um_max_admitted",
            dict(h_um=120.0, pitch_um=p1200, cluster_diam_um=65.0, bilayer=True, fibrin_um=10.0, fibrin_d_factor=0.5, top_adiabatic=False, nx=18, nz=24),
        ),
        (
            "r3p_bilayer_H180_clean",
            dict(h_um=180.0, pitch_um=104.155, cluster_diam_um=65.0, bilayer=True, fibrin_um=0.0, fibrin_d_factor=0.5, top_adiabatic=False, nx=18, nz=24),
        ),
        (
            "r3p_bilayer_H180_10um_adverse_fail",
            dict(h_um=180.0, pitch_um=104.155, cluster_diam_um=65.0, bilayer=True, fibrin_um=10.0, fibrin_d_factor=0.5, top_adiabatic=False, nx=18, nz=24),
        ),
        (
            "sars_unilateral_2500IEQ_H120_adverse_fail",
            dict(h_um=120.0, pitch_um=p2500, cluster_diam_um=65.0, bilayer=True, fibrin_um=0.0, fibrin_d_factor=0.5, top_adiabatic=True, nx=16, nz=20),
        ),
    ]

    valid_domain_cases: List[Dict[str, Any]] = []
    max_fvm_vs_spectral_t50_diff = 0.0
    max_fvm_vs_bdf2_t50_diff = 0.0
    max_spectral_vs_bdf2_t50_diff = 0.0
    max_spectral_vs_bdf2_t90_diff = 0.0
    all_uniform_bdf2_present = True
    for label, kw in operating_specs:
        fvm_res = v56.compute_3d_fvm_insulin_shutoff_t50(
            d_ins_matrix_cm2_s=d_ins,
            d_ins_islet_cm2_s=d_ins,
            t50_intrinsic_min=t50_int,
            dt_s=2.0,
            **kw,
        )
        ind_res = independent_spectral_and_bdf2_reference(
            d_ins_cm2_s=d_ins,
            t50_intrinsic_min=t50_int,
            dt_s=2.0,
            horizon_s=1800.0,
            **kw,
        )
        fvm_t50 = float(fvm_res["t50_3d_fvm_min"])
        spec_t50 = float(ind_res["spectral_exact_in_time"]["t50_min"])
        spec_t90 = float(ind_res["spectral_exact_in_time"]["t90_min"])
        bdf2_block = ind_res["bdf2_direct_thomas"]
        bdf2_t50_raw = bdf2_block.get("t50_min")
        bdf2_t90_raw = bdf2_block.get("t90_min")
        diff_spec = abs(fvm_t50 - spec_t50)
        max_fvm_vs_spectral_t50_diff = max(max_fvm_vs_spectral_t50_diff, diff_spec)

        bdf2_block_clean = dict(bdf2_block)
        case_right_censored = bool(ind_res["right_censored"])
        if (
            bdf2_t50_raw is None
            or bdf2_t90_raw is None
            or not math.isfinite(float(bdf2_t50_raw))
            or not math.isfinite(float(bdf2_t90_raw))
        ):
            all_uniform_bdf2_present = False
            bdf2_block_clean["t50_min"] = None
            bdf2_block_clean["t90_min"] = None
            case_right_censored = True
            diff_bdf2 = float("inf")
            diff_spec_bdf2_t50 = float("inf")
            diff_spec_bdf2_t90 = float("inf")
        else:
            bdf2_t50 = float(bdf2_t50_raw)
            bdf2_t90 = float(bdf2_t90_raw)
            diff_bdf2 = abs(fvm_t50 - bdf2_t50)
            diff_spec_bdf2_t50 = abs(spec_t50 - bdf2_t50)
            diff_spec_bdf2_t90 = abs(spec_t90 - bdf2_t90)
            if not (math.isfinite(diff_bdf2) and math.isfinite(diff_spec_bdf2_t50) and math.isfinite(diff_spec_bdf2_t90)):
                all_uniform_bdf2_present = False
                bdf2_block_clean["t50_min"] = None
                bdf2_block_clean["t90_min"] = None
                case_right_censored = True
            else:
                max_fvm_vs_bdf2_t50_diff = max(max_fvm_vs_bdf2_t50_diff, diff_bdf2)
                max_spectral_vs_bdf2_t50_diff = max(max_spectral_vs_bdf2_t50_diff, diff_spec_bdf2_t50)
                max_spectral_vs_bdf2_t90_diff = max(max_spectral_vs_bdf2_t90_diff, diff_spec_bdf2_t90)

        # Adjudicate full 30-min synthetic spectral cadence trace through checks_schema_v1
        # with an explicit analytical tail upper bound (ASTRA-R01-09: strictly separated from measured traces!)
        cad_times = ind_res["cadence_trace_times_min"]
        cad_vals = ind_res["cadence_trace_flux_fraction"]
        obs_trap_30 = sum(
            0.5 * (float(cad_vals[i]) + float(cad_vals[i + 1])) * (float(cad_times[i + 1]) - float(cad_times[i]))
            for i in range(len(cad_times) - 1)
        )
        spectral_mean_exact = float(ind_res["spectral_exact_in_time"]["mean_transit_min"])
        analytical_tail_ub = max(0.0, spectral_mean_exact - obs_trap_30) + float(cad_vals[-1]) * (
            float(t50_int) / math.log(2.0)
        )
        trace_cs = cs.evaluate_kinetic_trace_claim(
            times_min=cad_times,
            values=cad_vals,
            mode="falling",
            t50_max_min=dec134_t50_max,
            t90_max_min=dec134_t90_max,
            mean_transit_max_min=dec134_mean_max,
            min_window_min=15.0,
            justified_tail_upper_bound_min=analytical_tail_ub,
            trace_source="synthetic_model_spectral_reference",
        )
        # Finite 15-min window DEC-134 check (demonstrating DEC-166 positive residual -> HOLD)
        idx_15_cad = cad_times.index(15.0)
        dec134_15min = l4.evaluate_whole_device_washout_gate_dec134(
            cad_times[: idx_15_cad + 1],
            cad_vals[: idx_15_cad + 1],
            mass_recovery_fraction=1.0,
            step_down_time_min=0.0,
        )

        valid_domain_cases.append(
            {
                "case_id": label,
                "openislet_3d_fvm": fvm_res,
                "independent_reference": {
                    "spectral_exact_in_time": ind_res["spectral_exact_in_time"],
                    "bdf2_direct_thomas": bdf2_block_clean,
                    "time_origin_min": ind_res["time_origin_min"],
                    "amplitude_j0": ind_res["amplitude_j0"],
                    "asymptotic_baseline": ind_res["asymptotic_baseline"],
                    "right_censored": case_right_censored,
                },
                "fvm_vs_spectral_t50_abs_diff_min": round(diff_spec, 6),
                "fvm_vs_bdf2_t50_abs_diff_min": round(diff_bdf2, 6) if math.isfinite(diff_bdf2) else None,
                "spectral_vs_bdf2_t50_abs_diff_min": (
                    round(diff_spec_bdf2_t50, 6) if math.isfinite(diff_spec_bdf2_t50) else None
                ),
                "spectral_vs_bdf2_t90_abs_diff_min": (
                    round(diff_spec_bdf2_t90, 6) if math.isfinite(diff_spec_bdf2_t90) else None
                ),
                "checks_schema_full_trace_adjudication": {
                    "finding": trace_cs["finding"],
                    "reason_code": trace_cs["reason_code"],
                    "trace_source": trace_cs["trace_source"],
                    "t50_min": trace_cs["t50_min"],
                    "t90_min": trace_cs["t90_min"],
                    "t50_monotone_interval_min": trace_cs["monotone_bounds"]["t50_monotone_interval_min"],
                    "t90_monotone_interval_min": trace_cs["monotone_bounds"]["t90_monotone_interval_min"],
                    "observed_lower_bound_transit_min": trace_cs["observed_lower_bound_transit_min"],
                    "trapezoidal_interpolated_transit_estimate_min": trace_cs[
                        "trapezoidal_interpolated_transit_estimate_min"
                    ],
                    "residual_fraction_at_end": trace_cs["residual_fraction_at_end"],
                    "analytical_tail_upper_bound_min": round(analytical_tail_ub, 8),
                    "mean_transit_status": trace_cs["mean_transit_status"],
                    "mean_transit_min": trace_cs["mean_transit_min"],
                    "mean_transit_upper_bound_min": trace_cs["mean_transit_upper_bound_min"],
                    "exact_rational_endpoints": trace_cs["monotone_bounds"]["exact_rational_endpoints"],
                },
                "dec134_finite_15min_verdict": dec134_15min["verdict"],
                "dec134_finite_15min_policy_basis": DEC134_FIXED_15MIN_POLICY_BASIS,
            }
        )

    # Document OpenIslet's hardcoded 240-step horizon cap (step in range(1, 240)) when dt_s = 0.5 s
    step_cap_triggered = False
    step_cap_message = ""
    try:
        v56.compute_3d_fvm_insulin_shutoff_t50(
            h_um=120.0,
            pitch_um=100.0,
            cluster_diam_um=400.0,
            bilayer=False,
            fibrin_um=0.0,
            fibrin_d_factor=0.5,
            d_ins_matrix_cm2_s=d_ins,
            d_ins_islet_cm2_s=d_ins,
            t50_intrinsic_min=t50_int,
            top_adiabatic=False,
            nx=6,
            nz=24,
            dt_s=0.5,
        )
    except RuntimeError as exc:
        step_cap_triggered = True
        step_cap_message = str(exc)

    # Plausible +/-20% hydrogel insulin diffusivity sensitivity on Tier-1 H120 10um vs R3P H180 clean
    diffusivity_sensitivity: Dict[str, Any] = {}
    for s_lbl, s_kw in (
        ("tier1_bilayer_1200IEQ_H120_10um", dict(h_um=120.0, pitch_um=p1200, cluster_diam_um=65.0, bilayer=True, fibrin_um=10.0, fibrin_d_factor=0.5, top_adiabatic=False, nx=18, nz=24)),
        ("r3p_bilayer_H180_clean", dict(h_um=180.0, pitch_um=104.155, cluster_diam_um=65.0, bilayer=True, fibrin_um=0.0, fibrin_d_factor=0.5, top_adiabatic=False, nx=18, nz=24)),
    ):
        sweeps = []
        for mult in (0.8, 1.0, 1.2):
            dm = d_ins * mult
            rf = v56.compute_3d_fvm_insulin_shutoff_t50(
                d_ins_matrix_cm2_s=dm,
                d_ins_islet_cm2_s=dm,
                t50_intrinsic_min=t50_int,
                dt_s=2.0,
                **s_kw,
            )
            ri = independent_spectral_and_bdf2_reference(
                d_ins_cm2_s=dm,
                t50_intrinsic_min=t50_int,
                dt_s=2.0,
                horizon_s=1800.0,
                **s_kw,
            )
            sweeps.append(
                {
                    "d_multiplier": mult,
                    "d_ins_cm2_s": dm,
                    "t50_3d_fvm_min": rf["t50_3d_fvm_min"],
                    "t90_spectral_min": ri["spectral_exact_in_time"]["t90_min"],
                    "passes_t50_screen": bool(float(rf["t50_3d_fvm_min"]) < t50_screen_max),
                }
            )
        crosses_t50 = any(x["passes_t50_screen"] for x in sweeps) and any(not x["passes_t50_screen"] for x in sweeps)
        all_pass_t50 = all(x["passes_t50_screen"] for x in sweeps)
        diffusivity_sensitivity[s_lbl] = {
            "sweeps": sweeps,
            "t50_screen_max_min": t50_screen_max,
            "crosses_t50_decision_boundary": crosses_t50,
            "adjudication": (
                "unresolved"
                if crosses_t50
                else ("inside_bound_within_pm20pct_d" if all_pass_t50 else "outside_bound_within_pm20pct_d")
            ),
        }

    # -------------------------------------------------------------------------
    # 2. Dimensional Consistency & Mass/Flux Conservation Checks
    # -------------------------------------------------------------------------
    # (a) Length-diffusivity Buckingham Pi invariance: scale ALL lengths (including z_c_um!)
    #     by 2x and D by 4x, preserving exact Fo = D*t/H^2 and Bi. (Note: leaving z_c_um=None
    #     would trigger OpenIslet's piecewise margin=15um for h>=170um vs 5um for h<170um!)
    base_dim_kw = dict(
        h_um=120.0, pitch_um=p1200, cluster_diam_um=65.0, bilayer=True,
        fibrin_um=10.0, fibrin_d_factor=0.5, top_adiabatic=False, z_c_um=22.5, nx=18, nz=24,
    )
    scaled_dim_kw = dict(
        h_um=240.0, pitch_um=2.0 * p1200, cluster_diam_um=130.0, bilayer=True,
        fibrin_um=20.0, fibrin_d_factor=0.5, top_adiabatic=False, z_c_um=45.0, nx=18, nz=24,
    )
    fvm_dim_base = v56.compute_3d_fvm_insulin_shutoff_t50(
        d_ins_matrix_cm2_s=d_ins, d_ins_islet_cm2_s=d_ins, t50_intrinsic_min=t50_int, dt_s=2.0, **base_dim_kw
    )
    fvm_dim_2x = v56.compute_3d_fvm_insulin_shutoff_t50(
        d_ins_matrix_cm2_s=4.0 * d_ins, d_ins_islet_cm2_s=4.0 * d_ins, t50_intrinsic_min=t50_int, dt_s=2.0, **scaled_dim_kw
    )
    spec_dim_base = independent_spectral_and_bdf2_reference(d_ins_cm2_s=d_ins, t50_intrinsic_min=t50_int, **base_dim_kw)
    spec_dim_2x = independent_spectral_and_bdf2_reference(d_ins_cm2_s=4.0 * d_ins, t50_intrinsic_min=t50_int, **scaled_dim_kw)
    # (b) Time-scale scaling law: D -> 2D and t50_int -> 0.5*t50_int halves t50 and t90
    fvm_time_half = v56.compute_3d_fvm_insulin_shutoff_t50(
        d_ins_matrix_cm2_s=2.0 * d_ins, d_ins_islet_cm2_s=2.0 * d_ins, t50_intrinsic_min=0.5 * t50_int, dt_s=1.0, **base_dim_kw
    )
    spec_time_half = independent_spectral_and_bdf2_reference(
        d_ins_cm2_s=2.0 * d_ins, t50_intrinsic_min=0.5 * t50_int, dt_s=1.0, **base_dim_kw
    )

    dim_invariance_diff_fvm = abs(float(fvm_dim_base["t50_3d_fvm_min"]) - float(fvm_dim_2x["t50_3d_fvm_min"]))
    dim_invariance_diff_spec_t90 = abs(
        spec_dim_base["spectral_exact_in_time"]["t90_min"] - spec_dim_2x["spectral_exact_in_time"]["t90_min"]
    )
    time_scaling_err_fvm = abs(float(fvm_time_half["t50_3d_fvm_min"]) - 0.5 * float(fvm_dim_base["t50_3d_fvm_min"]))
    time_scaling_err_spec_t50 = abs(
        spec_time_half["spectral_exact_in_time"]["t50_min"] - 0.5 * spec_dim_base["spectral_exact_in_time"]["t50_min"]
    )
    time_scaling_err_spec_t90 = abs(
        spec_time_half["spectral_exact_in_time"]["t90_min"] - 0.5 * spec_dim_base["spectral_exact_in_time"]["t90_min"]
    )

    max_oi_ss = max(
        float(x["openislet_3d_fvm"]["ss_rel_mass_balance_error"]) for x in valid_domain_cases
    )
    max_oi_step = max(
        float(x["openislet_3d_fvm"]["max_step_rel_mass_balance_error"]) for x in valid_domain_cases
    )
    max_oi_cum = max(
        float(x["openislet_3d_fvm"]["cumulative_rel_mass_balance_error"]) for x in valid_domain_cases
    )
    max_bdf2_step = max(
        float(x["independent_reference"]["bdf2_direct_thomas"]["max_step_bdf2_rel_mass_balance_error"])
        for x in valid_domain_cases
    )
    max_bdf2_cum = max(
        float(x["independent_reference"]["bdf2_direct_thomas"]["cumulative_bdf2_rel_mass_balance_error"])
        for x in valid_domain_cases
    )
    max_holdup_err = max(
        float(x["independent_reference"]["spectral_exact_in_time"]["holdup_identity_abs_error_min"])
        for x in valid_domain_cases
    )
    all_cons_passed = bool(
        max_oi_ss < conservation_tol
        and max_oi_step < conservation_tol
        and max_oi_cum < conservation_tol
        and max_bdf2_step < conservation_tol
        and max_bdf2_cum < conservation_tol
        and max_holdup_err < holdup_identity_tol_min
    )

    dimensional_and_conservation = {
        "buckingham_pi_length_diffusivity_invariance": {
            "transform": "L -> 2*L, D -> 4*D (preserves Fo = D*t/H^2 and Bi)",
            "fvm_t50_base_min": fvm_dim_base["t50_3d_fvm_min"],
            "fvm_t50_2xL_4xD_min": fvm_dim_2x["t50_3d_fvm_min"],
            "fvm_t50_abs_diff_min": round(dim_invariance_diff_fvm, 6),
            "spectral_t90_base_min": spec_dim_base["spectral_exact_in_time"]["t90_min"],
            "spectral_t90_2xL_4xD_min": spec_dim_2x["spectral_exact_in_time"]["t90_min"],
            "spectral_t90_abs_diff_min": round(dim_invariance_diff_spec_t90, 6),
            "passed": bool(dim_invariance_diff_fvm < buckingham_fvm_tol and dim_invariance_diff_spec_t90 < buckingham_spec_tol),
        },
        "time_scale_scaling_law": {
            "transform": "D -> 2*D, t50_intrinsic -> 0.5*t50_intrinsic (halves t50 and t90)",
            "fvm_t50_base_min": fvm_dim_base["t50_3d_fvm_min"],
            "fvm_t50_expected_half_min": round(0.5 * float(fvm_dim_base["t50_3d_fvm_min"]), 6),
            "fvm_t50_observed_half_min": fvm_time_half["t50_3d_fvm_min"],
            "fvm_t50_abs_diff_min": round(time_scaling_err_fvm, 6),
            "spectral_t50_base_min": spec_dim_base["spectral_exact_in_time"]["t50_min"],
            "spectral_t50_observed_half_min": spec_time_half["spectral_exact_in_time"]["t50_min"],
            "spectral_t50_abs_diff_min": round(time_scaling_err_spec_t50, 6),
            "spectral_t90_base_min": spec_dim_base["spectral_exact_in_time"]["t90_min"],
            "spectral_t90_observed_half_min": spec_time_half["spectral_exact_in_time"]["t90_min"],
            "spectral_t90_abs_diff_min": round(time_scaling_err_spec_t90, 6),
            "passed": bool(
                time_scaling_err_fvm < time_scale_fvm_tol
                and time_scaling_err_spec_t50 < time_scale_spec_tol
                and time_scaling_err_spec_t90 < time_scale_spec_tol
            ),
        },
        "mass_and_flux_conservation": {
            "max_openislet_ss_rel_mbe": max_oi_ss,
            "max_openislet_step_rel_mbe": max_oi_step,
            "max_openislet_cum_rel_mbe": max_oi_cum,
            "max_independent_bdf2_step_rel_mbe": max_bdf2_step,
            "max_independent_bdf2_cum_rel_mbe": max_bdf2_cum,
            "max_holdup_identity_abs_error_min": max_holdup_err,
            "all_conservation_bounds_passed": all_cons_passed,
        },
    }

    # Quantify OpenIslet's piecewise z_c_um=None discontinuity across h_um = 170.0 um (margin 5um -> 15um)
    fvm_169p9 = v56.compute_3d_fvm_insulin_shutoff_t50(
        h_um=169.9, pitch_um=104.155, cluster_diam_um=65.0, bilayer=True,
        fibrin_um=10.0, fibrin_d_factor=0.5, d_ins_matrix_cm2_s=d_ins, d_ins_islet_cm2_s=d_ins,
        t50_intrinsic_min=t50_int, top_adiabatic=False, z_c_um=None, nx=12, nz=24, dt_s=2.0,
    )
    fvm_170p0 = v56.compute_3d_fvm_insulin_shutoff_t50(
        h_um=170.0, pitch_um=104.155, cluster_diam_um=65.0, bilayer=True,
        fibrin_um=10.0, fibrin_d_factor=0.5, d_ins_matrix_cm2_s=d_ins, d_ins_islet_cm2_s=d_ins,
        t50_intrinsic_min=t50_int, top_adiabatic=False, z_c_um=None, nx=12, nz=24, dt_s=2.0,
    )
    zc_discontinuity_jump_min = round(float(fvm_170p0["t50_3d_fvm_min"]) - float(fvm_169p9["t50_3d_fvm_min"]), 4)

    # -------------------------------------------------------------------------
    # 3. Exact Analytic Fourier-Series Limiting Cases (Dirichlet, Robin, Adiabatic + Asymptotes)
    # -------------------------------------------------------------------------
    analytic_dirichlet = exact_analytic_slab_shutoff(
        h_um=120.0, fibrin_um=0.0, fibrin_d_factor=0.5, d_ins_cm2_s=d_ins, t50_intrinsic_min=t50_int, top_adiabatic=False
    )
    dirichlet_nz_convergence = []
    for nz_lvl in (12, 24, 48):
        rf = v56.compute_3d_fvm_insulin_shutoff_t50(
            h_um=120.0, pitch_um=100.0, cluster_diam_um=400.0, bilayer=False,
            fibrin_um=0.0, fibrin_d_factor=0.5, d_ins_matrix_cm2_s=d_ins, d_ins_islet_cm2_s=d_ins,
            t50_intrinsic_min=t50_int, top_adiabatic=False, nx=6, nz=nz_lvl, dt_s=1.0,
        )
        err = abs(float(rf["t50_3d_fvm_min"]) - analytic_dirichlet["t50_analytic_min"])
        dirichlet_nz_convergence.append(
            {"nz": nz_lvl, "t50_3d_fvm_min": rf["t50_3d_fvm_min"], "abs_error_vs_analytic_min": round(err, 6)}
        )

    analytic_robin = exact_analytic_slab_shutoff(
        h_um=120.0, fibrin_um=10.0, fibrin_d_factor=0.5, d_ins_cm2_s=d_ins, t50_intrinsic_min=t50_int, top_adiabatic=False
    )
    fvm_robin = v56.compute_3d_fvm_insulin_shutoff_t50(
        h_um=120.0, pitch_um=100.0, cluster_diam_um=400.0, bilayer=False,
        fibrin_um=10.0, fibrin_d_factor=0.5, d_ins_matrix_cm2_s=d_ins, d_ins_islet_cm2_s=d_ins,
        t50_intrinsic_min=t50_int, top_adiabatic=False, nx=6, nz=48, dt_s=1.0,
    )
    robin_err = abs(float(fvm_robin["t50_3d_fvm_min"]) - analytic_robin["t50_analytic_min"])

    analytic_adiabatic = exact_analytic_slab_shutoff(
        h_um=120.0, fibrin_um=0.0, fibrin_d_factor=0.5, d_ins_cm2_s=d_ins, t50_intrinsic_min=t50_int, top_adiabatic=True
    )
    fvm_adiabatic = v56.compute_3d_fvm_insulin_shutoff_t50(
        h_um=120.0, pitch_um=100.0, cluster_diam_um=400.0, bilayer=False,
        fibrin_um=0.0, fibrin_d_factor=0.5, d_ins_matrix_cm2_s=d_ins, d_ins_islet_cm2_s=d_ins,
        t50_intrinsic_min=t50_int, top_adiabatic=True, nx=6, nz=48, dt_s=2.0,
    )
    adiabatic_err = abs(float(fvm_adiabatic["t50_3d_fvm_min"]) - analytic_adiabatic["t50_analytic_min"])

    analytic_adiabatic_robin = exact_analytic_slab_shutoff(
        h_um=120.0, fibrin_um=10.0, fibrin_d_factor=0.5, d_ins_cm2_s=d_ins, t50_intrinsic_min=t50_int, top_adiabatic=True
    )
    fvm_adiabatic_robin = v56.compute_3d_fvm_insulin_shutoff_t50(
        h_um=120.0, pitch_um=100.0, cluster_diam_um=400.0, bilayer=False,
        fibrin_um=10.0, fibrin_d_factor=0.5, d_ins_matrix_cm2_s=d_ins, d_ins_islet_cm2_s=d_ins,
        t50_intrinsic_min=t50_int, top_adiabatic=True, nx=6, nz=48, dt_s=2.0,
    )
    adiabatic_robin_err = abs(float(fvm_adiabatic_robin["t50_3d_fvm_min"]) - analytic_adiabatic_robin["t50_analytic_min"])

    # Fast-diffusion reaction-limited asymptote (D -> 1000*D => t50 -> t50_intrinsic = 1.75 min exactly)
    fvm_fast_d = v56.compute_3d_fvm_insulin_shutoff_t50(
        h_um=120.0, pitch_um=100.0, cluster_diam_um=400.0, bilayer=False,
        fibrin_um=0.0, fibrin_d_factor=0.5, d_ins_matrix_cm2_s=1000.0 * d_ins, d_ins_islet_cm2_s=1000.0 * d_ins,
        t50_intrinsic_min=t50_int, top_adiabatic=False, nx=6, nz=24, dt_s=1.0,
    )
    fast_d_err = abs(float(fvm_fast_d["t50_3d_fvm_min"]) - t50_int)

    analytic_limiting_cases = {
        "dirichlet_clean_uniform_slab_H120um": {
            "exact_analytic": analytic_dirichlet,
            "fvm_nz_refinement": dirichlet_nz_convergence,
            "monotone_convergence_to_analytic": (
                dirichlet_nz_convergence[0]["abs_error_vs_analytic_min"]
                > dirichlet_nz_convergence[1]["abs_error_vs_analytic_min"]
                > dirichlet_nz_convergence[2]["abs_error_vs_analytic_min"]
            ),
            "within_analytic_tol": dirichlet_nz_convergence[2]["abs_error_vs_analytic_min"] < analytic_tol_min,
        },
        "robin_10um_fibrin_uniform_slab_H120um": {
            "exact_analytic": analytic_robin,
            "fvm_nz48_t50_min": fvm_robin["t50_3d_fvm_min"],
            "abs_error_vs_analytic_min": round(robin_err, 6),
            "within_analytic_tol": robin_err < analytic_tol_min,
        },
        "unilateral_top_adiabatic_uniform_slab_H120um": {
            "exact_analytic": analytic_adiabatic,
            "fvm_nz48_t50_min": fvm_adiabatic["t50_3d_fvm_min"],
            "abs_error_vs_analytic_min": round(adiabatic_err, 6),
            "within_analytic_tol": adiabatic_err < analytic_tol_min,
        },
        "unilateral_top_adiabatic_robin_10um_fibrin_uniform_slab_H120um": {
            "exact_analytic": analytic_adiabatic_robin,
            "fvm_nz48_t50_min": fvm_adiabatic_robin["t50_3d_fvm_min"],
            "abs_error_vs_analytic_min": round(adiabatic_robin_err, 6),
            "within_analytic_tol": adiabatic_robin_err < analytic_tol_min,
        },
        "reaction_limited_fast_diffusion_asymptote_1000xD": {
            "exact_asymptote_t50_min": t50_int,
            "fvm_t50_min": fvm_fast_d["t50_3d_fvm_min"],
            "abs_error_min": round(fast_d_err, 6),
            "within_analytic_tol": fast_d_err < analytic_tol_min,
        },
    }

    # -------------------------------------------------------------------------
    # 4. Mesh & Time-Step Convergence Study + Heterogeneous 3D Direct Cross-Check
    #    + Tracer Step-Origin Anti-Rebasing Verification (verify_iip0070_stage0_harvest.py)
    # -------------------------------------------------------------------------
    spatial_meshes = [(12, 16), (18, 24), (27, 36)]
    spatial_convergence: List[Dict[str, Any]] = []
    for nx_m, nz_m in spatial_meshes:
        rf = v56.compute_3d_fvm_insulin_shutoff_t50(
            h_um=120.0, pitch_um=p1200, cluster_diam_um=65.0, bilayer=True,
            fibrin_um=10.0, fibrin_d_factor=0.5, d_ins_matrix_cm2_s=d_ins, d_ins_islet_cm2_s=d_ins,
            t50_intrinsic_min=t50_int, top_adiabatic=False, nx=nx_m, nz=nz_m, dt_s=2.0,
        )
        ri = independent_spectral_and_bdf2_reference(
            h_um=120.0, pitch_um=p1200, cluster_diam_um=65.0, bilayer=True,
            fibrin_um=10.0, fibrin_d_factor=0.5, d_ins_cm2_s=d_ins,
            t50_intrinsic_min=t50_int, top_adiabatic=False, nx=nx_m, nz=nz_m, dt_s=2.0,
        )
        spatial_convergence.append(
            {
                "grid": [nx_m, nx_m, nz_m],
                "fvm_t50_min": rf["t50_3d_fvm_min"],
                "spectral_t50_min": ri["spectral_exact_in_time"]["t50_min"],
                "fvm_vs_spectral_t50_abs_diff_min": round(
                    abs(float(rf["t50_3d_fvm_min"]) - float(ri["spectral_exact_in_time"]["t50_min"])),
                    6,
                ),
                "spectral_t90_min": ri["spectral_exact_in_time"]["t90_min"],
                "mean_transit_min": ri["spectral_exact_in_time"]["mean_transit_min"],
                "tail_s15_pct": ri["spectral_exact_in_time"]["tail_s15_pct"],
            }
        )

    dt_convergence: List[Dict[str, Any]] = []
    all_dt_bdf2_finite = True
    for dt_val in (4.0, 2.0, 1.0, 0.5):
        ri = independent_spectral_and_bdf2_reference(
            h_um=120.0, pitch_um=p1200, cluster_diam_um=65.0, bilayer=True,
            fibrin_um=10.0, fibrin_d_factor=0.5, d_ins_cm2_s=d_ins,
            t50_intrinsic_min=t50_int, top_adiabatic=False, nx=18, nz=24, dt_s=dt_val,
        )
        spec = ri["spectral_exact_in_time"]
        bdf2 = ri["bdf2_direct_thomas"]
        b_t50 = bdf2.get("t50_min")
        b_t90 = bdf2.get("t90_min")
        if (
            b_t50 is None
            or b_t90 is None
            or not math.isfinite(float(b_t50))
            or not math.isfinite(float(b_t90))
        ):
            all_dt_bdf2_finite = False
            dt_convergence.append(
                {
                    "dt_s": dt_val,
                    "bdf2_t50_min": None,
                    "bdf2_t90_min": None,
                    "abs_err_t50_vs_exact_dt0_min": None,
                    "abs_err_t90_vs_exact_dt0_min": None,
                }
            )
        else:
            dt_convergence.append(
                {
                    "dt_s": dt_val,
                    "bdf2_t50_min": float(b_t50),
                    "bdf2_t90_min": float(b_t90),
                    "abs_err_t50_vs_exact_dt0_min": round(abs(float(b_t50) - float(spec["t50_min"])), 6),
                    "abs_err_t90_vs_exact_dt0_min": round(abs(float(b_t90) - float(spec["t90_min"])), 6),
                }
            )

    # Heterogeneous 3D cross-check (1) Monolayer D_islet = 2.5e-7 != D_matrix = 5.0e-7, bilateral 10 um fibrin
    het_fvm = v56.compute_3d_fvm_insulin_shutoff_t50(
        h_um=120.0, pitch_um=100.0, cluster_diam_um=65.0, bilayer=False,
        fibrin_um=10.0, fibrin_d_factor=0.5, d_ins_matrix_cm2_s=5.0e-7, d_ins_islet_cm2_s=2.5e-7,
        t50_intrinsic_min=t50_int, top_adiabatic=False, nx=8, nz=12, dt_s=2.0,
    )
    het_ind = independent_3d_heterogeneous_d_crosscheck(
        h_um=120.0, pitch_um=100.0, cluster_diam_um=65.0, bilayer=False, fibrin_um=10.0,
        fibrin_d_factor=0.5, d_islet_cm2_s=2.5e-7, d_matrix_cm2_s=5.0e-7,
        t50_intrinsic_min=t50_int, top_adiabatic=False, nx=8, nz=12, dt_s=2.0,
    )
    het_t50_diff = abs(float(het_fvm["t50_3d_fvm_min"]) - float(het_ind["t50_independent_direct_3d_min"]))
    het_bdf2_t50_diff: Optional[float] = (
        abs(float(het_fvm["t50_3d_fvm_min"]) - float(het_ind["t50_independent_3d_bdf2_min"]))
        if het_ind.get("t50_independent_3d_bdf2_min") is not None
        else None
    )
    het_bdf2_t90_diff: Optional[float] = (
        abs(float(het_ind["t90_independent_direct_3d_min"]) - float(het_ind["t90_independent_3d_bdf2_min"]))
        if het_ind.get("t90_independent_3d_bdf2_min") is not None
        else None
    )

    # Heterogeneous 3D cross-check (2) Asymmetric staggered bilayer + top_adiabatic=True + 10 um fibrin + het-D
    het_asym_fvm = v56.compute_3d_fvm_insulin_shutoff_t50(
        h_um=120.0, pitch_um=p1200, cluster_diam_um=65.0, bilayer=True,
        fibrin_um=10.0, fibrin_d_factor=0.5, d_ins_matrix_cm2_s=5.0e-7, d_ins_islet_cm2_s=2.5e-7,
        t50_intrinsic_min=t50_int, top_adiabatic=True, nx=8, nz=12, dt_s=2.0,
    )
    het_asym_ind = independent_3d_heterogeneous_d_crosscheck(
        h_um=120.0, pitch_um=p1200, cluster_diam_um=65.0, bilayer=True, fibrin_um=10.0,
        fibrin_d_factor=0.5, d_islet_cm2_s=2.5e-7, d_matrix_cm2_s=5.0e-7,
        t50_intrinsic_min=t50_int, top_adiabatic=True, nx=8, nz=12, dt_s=2.0,
    )
    het_asym_t50_diff = abs(float(het_asym_fvm["t50_3d_fvm_min"]) - float(het_asym_ind["t50_independent_direct_3d_min"]))
    het_asym_bdf2_t50_diff: Optional[float] = (
        abs(float(het_asym_fvm["t50_3d_fvm_min"]) - float(het_asym_ind["t50_independent_3d_bdf2_min"]))
        if het_asym_ind.get("t50_independent_3d_bdf2_min") is not None
        else None
    )
    het_asym_bdf2_t90_diff: Optional[float] = (
        abs(float(het_asym_ind["t90_independent_direct_3d_min"]) - float(het_asym_ind["t90_independent_3d_bdf2_min"]))
        if het_asym_ind.get("t90_independent_3d_bdf2_min") is not None
        else None
    )

    # Tracer step-origin anti-rebasing check via live verify_iip0070_stage0_harvest._resolve_and_verify_tracer_step_origin
    origin_ok_val, origin_ok_err = v70._resolve_and_verify_tracer_step_origin(
        {"step_down_time_min": 0.0},
        [Fraction(0), Fraction(1), Fraction(5), Fraction(15)],
    )
    origin_late_val, origin_late_err = v70._resolve_and_verify_tracer_step_origin(
        {},
        [Fraction(2), Fraction(5), Fraction(10), Fraction(18)],
    )
    cs_late_trace = cs.evaluate_kinetic_trace_claim(
        times_min=[2.0, 5.0, 10.0, 18.0],
        values=[1.0, 0.5, 0.1, 0.0],
        time_origin_defined=True,
    )
    tracer_anti_rebasing = {
        "valid_origin_zero_accepted": (origin_ok_val == Fraction(0) and origin_ok_err is None),
        "late_first_observation_rejected_by_iip0070": (
            origin_late_val is None and origin_late_err == "HOLD_HARVEST1_TRACER_ORIGIN_MISSING_OR_CENSORED"
        ),
        "iip0070_late_origin_hold_token": origin_late_err,
        "checks_schema_late_origin_reason_code": cs_late_trace["reason_code"],
        "checks_schema_rebasing_applied": cs_late_trace["rebasing_applied"],
    }

    # -------------------------------------------------------------------------
    # 5. Equal-Half-Time Counterexample (4.338527 min; BPR-15)
    # -------------------------------------------------------------------------
    openislet_bpr15 = l4.evaluate_device_insulin_transit_shape_sensitivity_bpr15()
    indep_bpr15 = independent_bpr15_equal_t50_counterexample(
        nadir_min_mM=bpr15_nadir_min_mM,
        dec134_t50_max_min=dec134_t50_max,
        dec134_t90_max_min=dec134_t90_max,
        dec134_mean_transit_max_min=dec134_mean_max,
    )
    oi_bpr15_by_id = {r["curve_id"]: r for r in openislet_bpr15["curves"]}
    bpr15_cross_diffs = []
    for c_row in indep_bpr15["curves"]:
        oi = oi_bpr15_by_id[c_row["curve_id"]]
        oi_nadir = float(oi["simulated_exercise_glucose_nadir_mM"])
        bpr15_cross_diffs.append(
            {
                "curve_id": c_row["curve_id"],
                "openislet_t50_min": oi["step_down_t50_min"],
                "independent_t50_min": c_row["t50_min"],
                "openislet_t90_min": oi["step_down_t90_min"],
                "independent_t90_min": c_row["t90_min"],
                "openislet_nadir_mM": oi_nadir,
                "independent_nadir_dt0p25_mM": c_row["independent_rk4_nadir_dt0p25_mM"],
                "independent_nadir_dt0p10_mM": c_row["independent_rk4_nadir_dt0p10_mM"],
                "nadir_abs_diff_dt0p25_mM": round(
                    abs(oi_nadir - float(c_row["independent_rk4_nadir_dt0p25_mM"])),
                    8,
                ),
                "openislet_passes_nadir_screen": bool(oi_nadir >= bpr15_nadir_min_mM),
                "independent_passes_nadir_screen": bool(c_row["passes_nadir_screen"]),
            }
        )

    # -------------------------------------------------------------------------
    # 6. Compute Immutable Fixed-Measurement Integrity Hash & Build Claim Record
    # -------------------------------------------------------------------------
    uncertainty_crosses = bool(
        diffusivity_sensitivity["r3p_bilayer_H180_clean"]["crosses_t50_decision_boundary"]
    )
    step_cap_limitation_note = format_step_cap_limitation_note(step_cap_triggered)
    valid_domain_block: Dict[str, Any] = {
        "h_um_tested": [95.0, 120.0, 180.0],
        "fibrin_um_tested": [0.0, 10.0],
        "d_ins_cm2_s_nominal": d_ins,
        "t50_intrinsic_min": t50_int,
        "openislet_solver_step_cap_limitation": step_cap_limitation_note,
    }
    inspected_scripts_map = {
        "scripts/verify_iip0056_route4_omentum_and_exvivo_rest.py": sha_v56,
        "scripts/run_layer4_tissue_and_metabolic_twin.py": sha_l4,
        "scripts/verify_iip0070_stage0_harvest.py": sha_v70,
    }
    openislet_limitations_block = {
        "stops_at_t50_omits_t90_and_tail": True,
        "hardcoded_240_step_cap_triggered_at_dt_0p5s": step_cap_triggered,
        "step_cap_error_message": step_cap_message,
        "piecewise_zc_default_discontinuity_at_170um": {
            "h_169p9_um_t50_min": fvm_169p9["t50_3d_fvm_min"],
            "h_170p0_um_t50_min": fvm_170p0["t50_3d_fvm_min"],
            "jump_min": zc_discontinuity_jump_min,
            "note": "When z_c_um=None, compute_3d_fvm_insulin_shutoff_t50 switches margin discontinuously from 5 um (h<170) to 15 um (h>=170); callers testing scaling must pass z_c_um explicitly.",
        },
    }
    mesh_conv_block = {
        "case": "tier1_bilayer_1200IEQ_H120_10um_max_admitted",
        "uniform_spatial_refinement_ratio": 1.5,
        "spatial_meshes": spatial_convergence,
        "spatial_t50_spread_min": round(
            max(x["spectral_t50_min"] for x in spatial_convergence)
            - min(x["spectral_t50_min"] for x in spatial_convergence),
            6,
        ),
        "spatial_t90_spread_min": round(
            max(x["spectral_t90_min"] for x in spatial_convergence)
            - min(x["spectral_t90_min"] for x in spatial_convergence),
            6,
        ),
        "temporal_bdf2_dt_convergence": dt_convergence,
    }
    het_crosscheck_block = {
        "openislet_fvm_t50_min": het_fvm["t50_3d_fvm_min"],
        "independent_direct_3d": het_ind,
        "t50_abs_diff_min": round(het_t50_diff, 6),
        "bdf2_t50_abs_diff_min": round(het_bdf2_t50_diff, 6) if het_bdf2_t50_diff is not None else None,
        "bdf2_t90_abs_diff_min": round(het_bdf2_t90_diff, 6) if het_bdf2_t90_diff is not None else None,
        "within_solver_tol": (
            het_t50_diff < solver_tol_min
            and het_bdf2_t50_diff is not None
            and het_bdf2_t50_diff < solver_tol_min
            and het_bdf2_t90_diff is not None
            and het_bdf2_t90_diff < solver_tol_min
        ),
        "asymmetric_bilayer_adiabatic_robin_crosscheck": {
            "openislet_fvm_t50_min": het_asym_fvm["t50_3d_fvm_min"],
            "independent_direct_3d": het_asym_ind,
            "t50_abs_diff_min": round(het_asym_t50_diff, 6),
            "bdf2_t50_abs_diff_min": (
                round(het_asym_bdf2_t50_diff, 6) if het_asym_bdf2_t50_diff is not None else None
            ),
            "bdf2_t90_abs_diff_min": (
                round(het_asym_bdf2_t90_diff, 6) if het_asym_bdf2_t90_diff is not None else None
            ),
            "within_solver_tol": (
                het_asym_t50_diff < solver_tol_min
                and het_asym_bdf2_t50_diff is not None
                and het_asym_bdf2_t50_diff < solver_tol_min
                and het_asym_bdf2_t90_diff is not None
                and het_asym_bdf2_t90_diff < solver_tol_min
            ),
        },
    }
    bpr15_block = {
        "independent_reproduction": indep_bpr15,
        "cross_check_vs_openislet_layer4": bpr15_cross_diffs,
        "max_nadir_diff_at_dt0p25_mM": max(x["nadir_abs_diff_dt0p25_mM"] for x in bpr15_cross_diffs),
    }
    canonical_context = json.loads(json.dumps(STAGE5_CANONICAL_CONTEXT))
    canonical_endpoint = dict(STAGE5_CANONICAL_ENDPOINT)
    canonical_ownership = dict(STAGE5_CANONICAL_OWNERSHIP)
    canonical_assumptions = list(STAGE5_CANONICAL_ASSUMPTIONS)
    measurement_run_integrity_sha256 = compute_stage5_measurement_run_integrity_sha256(
        {
            "inspected_openislet_scripts_sha256": inspected_scripts_map,
            "valid_domain_fvm_and_independent_crosschecks": valid_domain_cases,
            "openislet_solver_limitations_observed": openislet_limitations_block,
            "diffusivity_pm20pct_sensitivity": diffusivity_sensitivity,
            "dimensional_and_conservation_verification": dimensional_and_conservation,
            "analytic_fourier_limiting_cases": analytic_limiting_cases,
            "mesh_and_timestep_convergence_study": mesh_conv_block,
            "heterogeneous_3d_direct_crosscheck": het_crosscheck_block,
            "tracer_step_origin_anti_rebasing_check": tracer_anti_rebasing,
            "bpr15_equal_half_time_counterexample": bpr15_block,
            "stage5_conditional_model_claim_record": {
                "endpoint": canonical_endpoint,
                "context": canonical_context,
                "ownership": canonical_ownership,
                "evidence_payload": {
                    "model_id": STAGE5_CANONICAL_MODEL_ID,
                    "assumptions": canonical_assumptions,
                    "new_solver_deferral_reason": STAGE5_CANONICAL_NEW_SOLVER_DEFERRAL_REASON,
                    "valid_domain": valid_domain_block,
                },
            },
        }
    )

    claim_subject = {
        "subject_type": "component",
        "subject_id": "TransportModel:3D_FVM_Insulin_Shutoff_t50:verify_iip0056",
        "product_id": "compute_3d_fvm_insulin_shutoff_t50",
        "product_revision": sha_v56[:12],
    }
    claim_inputs = {
        "raw_source_digests": {
            "scripts/verify_iip0056_route4_omentum_and_exvivo_rest.py": sha_v56,
            "scripts/run_layer4_tissue_and_metabolic_twin.py": sha_l4,
            "scripts/verify_iip0070_stage0_harvest.py": sha_v70,
            "data/protocols/blueprint_spec_registry.json": sha_reg,
        },
        "consumed_fields": {
            "d_insulin_hydrogel_cm2_s": d_ins,
            "insulin_intrinsic_t50_min": t50_int,
            "insulin_target_t50_min": float(c["insulin_target_t50_min"]),
            "valid_domain_case_count": len(valid_domain_cases),
            "bpr15_shared_t50_min": indep_bpr15["shared_t50_min"],
        },
        "units": {"t50": "min", "t90": "min", "diffusivity": "cm^2/s", "glucose_nadir": "mM"},
        "coordinate_convention": "3d-cartesian-periodic-xy-robin-z",
        "ordered_relationships": [x["case_id"] for x in valid_domain_cases],
        "multiplicity": len(valid_domain_cases),
        "reference_snapshots": {"blueprint_spec_registry_sha256": sha_reg},
        "code_and_runtime": {"verifier": "verify_stage5_transport_check", "version": "1.0.0"},
        "configuration": {
            "spatial_meshes": spatial_meshes,
            "dt_s_sweep": [4.0, 2.0, 1.0, 0.5],
            "measurement_run_integrity_sha256": measurement_run_integrity_sha256,
        },
        "model_and_stochastic_settings": {"deterministic": True, "gpu_spend_usd": 0.0},
    }
    claim_aspec = {
        "rule_id": "ASTRA-STAGE5-SINGLE-TRANSPORT-VERIFICATION",
        "rule_version": "1.0.0",
        "threshold_spec": dict(tc),
        "applicability_spec": {"domain": "uniform_and_heterogeneous_3d_fvm_insulin_shutoff"},
        "calibration_spec": {"type": "synthetic_uncalibrated_transport_verification"},
    }
    run_key = cs.compute_run_key(claim_subject, claim_inputs)
    claim_id = "CLM-S5-MODEL-TRANSPORT-SHUTOFF-001"
    assessment_key = cs.compute_assessment_key(run_key, claim_id, claim_aspec)

    provenance = {
        "rights_status": "permitted_public",
        "independent_public_reproducibility_verified": True,
        "nodes": [
            {
                "node_id": "src:scripts/verify_iip0056_route4_omentum_and_exvivo_rest.py",
                "license_class": "APACHE-2.0",
                "rule_c3_quarantined": False,
                "selection_relied_on_restricted_model": False,
                "public_redistribution_permitted": True,
                "rights_withdrawn": False,
                "private_fingerprint_present": False,
            },
            {
                "node_id": "src:scripts/run_layer4_tissue_and_metabolic_twin.py",
                "license_class": "APACHE-2.0",
                "rule_c3_quarantined": False,
                "selection_relied_on_restricted_model": False,
                "public_redistribution_permitted": True,
                "rights_withdrawn": False,
                "private_fingerprint_present": False,
            },
            {
                "node_id": "src:scripts/verify_iip0070_stage0_harvest.py",
                "license_class": "APACHE-2.0",
                "rule_c3_quarantined": False,
                "selection_relied_on_restricted_model": False,
                "public_redistribution_permitted": True,
                "rights_withdrawn": False,
                "private_fingerprint_present": False,
            },
        ],
    }

    # ASTRA-R01-15 & ASTRA-R05-01: Gate EVERY advertised solver & endpoint strictly against
    # the single versioned Stage-5 threshold contract (`tc`)!
    finest_t50_raw = dt_convergence[-1]["abs_err_t50_vs_exact_dt0_min"]
    finest_t90_raw = dt_convergence[-1]["abs_err_t90_vs_exact_dt0_min"]
    finest_dt_bdf2_t50_err = float(finest_t50_raw) if finest_t50_raw is not None else float("inf")
    finest_dt_bdf2_t90_err = float(finest_t90_raw) if finest_t90_raw is not None else float("inf")

    def _finite_lt(val: Optional[float], tol: float) -> bool:
        return val is not None and math.isfinite(val) and val < tol

    uniform_spectral_t50_passed = _finite_lt(max_fvm_vs_spectral_t50_diff, solver_tol_min)
    uniform_bdf2_t50_passed = bool(
        all_uniform_bdf2_present
        and _finite_lt(max_fvm_vs_bdf2_t50_diff, solver_tol_min)
        and _finite_lt(max_spectral_vs_bdf2_t50_diff, solver_tol_min)
    )
    uniform_bdf2_t90_passed = bool(
        all_uniform_bdf2_present and _finite_lt(max_spectral_vs_bdf2_t90_diff, solver_tol_min)
    )
    het_3d_spectral_passed = bool(
        _finite_lt(het_t50_diff, solver_tol_min) and _finite_lt(het_asym_t50_diff, solver_tol_min)
    )
    het_3d_bdf2_passed = bool(
        _finite_lt(het_bdf2_t50_diff, solver_tol_min)
        and _finite_lt(het_bdf2_t90_diff, solver_tol_min)
        and _finite_lt(het_asym_bdf2_t50_diff, solver_tol_min)
        and _finite_lt(het_asym_bdf2_t90_diff, solver_tol_min)
    )
    dt_t50_errs = [row["abs_err_t50_vs_exact_dt0_min"] for row in dt_convergence]
    dt_t90_errs = [row["abs_err_t90_vs_exact_dt0_min"] for row in dt_convergence]
    dt_interp_floor_min = 1e-5
    dt_monotone = bool(
        all_dt_bdf2_finite
        and len(dt_t50_errs) >= 2
        and all(_finite_lt(e, solver_tol_min) for e in dt_t50_errs)
        and all(_finite_lt(e, solver_tol_min) for e in dt_t90_errs)
        and dt_t50_errs[-1] < dt_t50_errs[0]
        and dt_t90_errs[-1] < dt_t90_errs[0]
        and all(dt_t50_errs[i + 1] <= dt_t50_errs[i] + dt_interp_floor_min for i in range(len(dt_t50_errs) - 1))
        and all(dt_t90_errs[i + 1] <= dt_t90_errs[i] + dt_interp_floor_min for i in range(len(dt_t90_errs) - 1))
    )
    dt_convergence_bdf2_passed = bool(
        all_dt_bdf2_finite
        and dt_monotone
        and _finite_lt(finest_dt_bdf2_t50_err, dt_finest_tol_min)
        and _finite_lt(finest_dt_bdf2_t90_err, dt_finest_tol_min)
    )
    independent_solver_agreement_passed = bool(
        uniform_spectral_t50_passed
        and uniform_bdf2_t50_passed
        and uniform_bdf2_t90_passed
        and het_3d_spectral_passed
        and het_3d_bdf2_passed
        and dt_convergence_bdf2_passed
    )
    max_bpr15_nadir_diff = max(float(x["nadir_abs_diff_dt0p25_mM"]) for x in bpr15_cross_diffs)

    verification_checks = {
        "dimensional_invariance_passed": dimensional_and_conservation["buckingham_pi_length_diffusivity_invariance"]["passed"],
        "time_scale_scaling_passed": dimensional_and_conservation["time_scale_scaling_law"]["passed"],
        "mass_flux_conservation_passed": dimensional_and_conservation["mass_and_flux_conservation"]["all_conservation_bounds_passed"],
        "analytic_dirichlet_passed": analytic_limiting_cases["dirichlet_clean_uniform_slab_H120um"]["within_analytic_tol"],
        "analytic_robin_passed": analytic_limiting_cases["robin_10um_fibrin_uniform_slab_H120um"]["within_analytic_tol"],
        "analytic_adiabatic_passed": analytic_limiting_cases["unilateral_top_adiabatic_uniform_slab_H120um"]["within_analytic_tol"],
        "analytic_adiabatic_robin_passed": analytic_limiting_cases["unilateral_top_adiabatic_robin_10um_fibrin_uniform_slab_H120um"]["within_analytic_tol"],
        "analytic_reaction_limited_fast_diffusion_passed": analytic_limiting_cases["reaction_limited_fast_diffusion_asymptote_1000xD"]["within_analytic_tol"],
        "uniform_spectral_t50_agreement_passed": uniform_spectral_t50_passed,
        "uniform_bdf2_t50_agreement_passed": uniform_bdf2_t50_passed,
        "uniform_bdf2_t90_agreement_passed": uniform_bdf2_t90_passed,
        "het_3d_spectral_agreement_passed": het_3d_spectral_passed,
        "het_3d_bdf2_agreement_passed": het_3d_bdf2_passed,
        "dt_convergence_bdf2_passed": dt_convergence_bdf2_passed,
        "independent_solver_agreement_passed": independent_solver_agreement_passed,
        "tracer_anti_rebasing_verified": (
            tracer_anti_rebasing["valid_origin_zero_accepted"]
            and tracer_anti_rebasing["late_first_observation_rejected_by_iip0070"]
            and not tracer_anti_rebasing["checks_schema_rebasing_applied"]
        ),
        "bpr15_equal_t50_counterexample_reproduced": indep_bpr15["decisions_reverse_across_nadir_screen"],
        "bpr15_nadir_agreement_passed": _finite_lt(max_bpr15_nadir_diff, bpr15_nadir_diff_tol_mM),
    }
    failed_verification_checks = sorted(k for k, v in verification_checks.items() if v is not True)
    all_verification_checks_passed = (len(failed_verification_checks) == 0)

    het_3d_bdf2_max_diff = (
        max(het_bdf2_t50_diff, het_bdf2_t90_diff, het_asym_bdf2_t50_diff, het_asym_bdf2_t90_diff)
        if (
            het_bdf2_t50_diff is not None
            and math.isfinite(het_bdf2_t50_diff)
            and het_bdf2_t90_diff is not None
            and math.isfinite(het_bdf2_t90_diff)
            and het_asym_bdf2_t50_diff is not None
            and math.isfinite(het_asym_bdf2_t50_diff)
            and het_asym_bdf2_t90_diff is not None
            and math.isfinite(het_asym_bdf2_t90_diff)
        )
        else None
    )

    evidence_payload = {
        "payload_type": "conditional_model",
        "assessed_run_key": run_key,
        "model_id": STAGE5_CANONICAL_MODEL_ID,
        "model_version": f"sha256:{sha_v56[:16]}",
        "synthetic_model_evidence": True,
        "assumptions": canonical_assumptions,
        "valid_domain": valid_domain_block,
        "bound_spec": build_stage5_bound_spec(tc),
        "computed_quantities": {
            "tier1_1200IEQ_H120_10um_t50_min": valid_domain_cases[2]["openislet_3d_fvm"]["t50_3d_fvm_min"],
            "tier1_1200IEQ_H120_10um_t90_min": valid_domain_cases[2]["independent_reference"]["spectral_exact_in_time"]["t90_min"],
            "tier1_1200IEQ_H120_10um_mean_transit_min": valid_domain_cases[2]["independent_reference"]["spectral_exact_in_time"]["mean_transit_min"],
            "r3p_H180_clean_pm20pct_D_t50_range_min": [
                diffusivity_sensitivity["r3p_bilayer_H180_clean"]["sweeps"][2]["t50_3d_fvm_min"],
                diffusivity_sensitivity["r3p_bilayer_H180_clean"]["sweeps"][0]["t50_3d_fvm_min"],
            ],
            "r3p_H180_10um_adverse_t50_min": valid_domain_cases[4]["openislet_3d_fvm"]["t50_3d_fvm_min"],
            "sars_unilateral_adverse_t50_min": valid_domain_cases[5]["openislet_3d_fvm"]["t50_3d_fvm_min"],
            "max_fvm_vs_spectral_t50_diff_min": round(max_fvm_vs_spectral_t50_diff, 6),
            "max_uniform_spectral_diff_min": round(max_fvm_vs_spectral_t50_diff, 6),
            "max_fvm_vs_bdf2_t50_diff_min": round(max_fvm_vs_bdf2_t50_diff, 6),
            "max_uniform_bdf2_diff_min": round(max_fvm_vs_bdf2_t50_diff, 6),
            "max_uniform_spectral_vs_bdf2_t50_diff_min": round(max_spectral_vs_bdf2_t50_diff, 6),
            "max_uniform_spectral_vs_bdf2_t90_diff_min": round(max_spectral_vs_bdf2_t90_diff, 6),
            "heterogeneous_3d_t50_abs_diff_min": round(het_t50_diff, 6),
            "heterogeneous_3d_bdf2_t50_abs_diff_min": (
                round(het_bdf2_t50_diff, 6) if het_bdf2_t50_diff is not None else None
            ),
            "heterogeneous_3d_bdf2_t90_abs_diff_min": (
                round(het_bdf2_t90_diff, 6) if het_bdf2_t90_diff is not None else None
            ),
            "heterogeneous_3d_asymmetric_bilayer_t50_abs_diff_min": round(het_asym_t50_diff, 6),
            "heterogeneous_3d_asymmetric_bilayer_bdf2_t50_abs_diff_min": (
                round(het_asym_bdf2_t50_diff, 6) if het_asym_bdf2_t50_diff is not None else None
            ),
            "heterogeneous_3d_asymmetric_bilayer_bdf2_t90_abs_diff_min": (
                round(het_asym_bdf2_t90_diff, 6) if het_asym_bdf2_t90_diff is not None else None
            ),
            "all_verification_checks_passed": all_verification_checks_passed,
            "failed_verification_checks": failed_verification_checks,
        },
        "verification_checks": verification_checks,
        "uncertainty_crosses_decision_boundary": uncertainty_crosses,
        "model_out_of_scope": False,
        "model_uncalibrated_or_failed_benchmark": True,
        "clinical_or_biological_safety_established": False,
        "release_authorizing": False,
        "new_solver_deferred": True,
        "new_solver_deferral_reason": STAGE5_CANONICAL_NEW_SOLVER_DEFERRAL_REASON,
        "counterexample_summary": {
            "shared_t50_min": indep_bpr15["shared_t50_min"],
            "nadir_threshold_mM": bpr15_nadir_min_mM,
            "t90_span_min": indep_bpr15["t90_span_min"],
            "decisions_reverse_across_nadir_screen": indep_bpr15["decisions_reverse_across_nadir_screen"],
        },
    }

    claim_finding = "unresolved" if all_verification_checks_passed else "adverse_concern"
    open_adverse_findings: List[Dict[str, Any]] = []

    claim_record: Dict[str, Any] = {
        "schema_version": cs.SCHEMA_VERSION,
        "claim_id": claim_id,
        "claim_statement": "",
        "display_prose": "",
        "evidence_type": "conditional_model",
        "claimed_inference_tags": [],
        "subject": claim_subject,
        "context": canonical_context,
        "endpoint": canonical_endpoint,
        "ownership": canonical_ownership,
        "inputs": claim_inputs,
        "assessment_spec": claim_aspec,
        "state": {
            "applicability": "required_applicable",
            "execution": "completed",
            "finding": claim_finding,
            "freshness": "current",
            "authority": "requires_stage0_wetlab",
        },
        "run_key": run_key,
        "assessment_key": assessment_key,
        "provenance": provenance,
        "publication_permission": {"permitted": False, "status": "PENDING", "reasons": []},
        "open_adverse_findings": open_adverse_findings,
        "linked_dispositions": [],
        "live_odds_delta_pp": 0.0,
        "odds_mutation_permitted": False,
        "evidence_payload": evidence_payload,
    }

    report: Dict[str, Any] = {
        "schema_version": STAGE5_SCHEMA_VERSION,
        "authority_scope": "READ_ONLY_STAGE5_TRANSPORT_VERIFICATION",
        "release_authorizing": False,
        "synthetic_model_evidence": True,
        "live_odds_delta_pp": 0.0,
        "gpu_spend_usd": 0.0,
        "measurement_run_integrity_sha256": measurement_run_integrity_sha256,
        "threshold_contract": dict(tc),
        "all_verification_checks_passed": all_verification_checks_passed,
        "failed_verification_checks": failed_verification_checks,
        "new_coupled_multiphysics_rewrite_deferred": True,
        "inspected_openislet_scripts_sha256": inspected_scripts_map,
        "valid_domain_fvm_and_independent_crosschecks": valid_domain_cases,
        "openislet_solver_limitations_observed": openislet_limitations_block,
        "diffusivity_pm20pct_sensitivity": diffusivity_sensitivity,
        "dimensional_and_conservation_verification": dimensional_and_conservation,
        "analytic_fourier_limiting_cases": analytic_limiting_cases,
        "mesh_and_timestep_convergence_study": mesh_conv_block,
        "heterogeneous_3d_direct_crosscheck": het_crosscheck_block,
        "tracer_step_origin_anti_rebasing_check": tracer_anti_rebasing,
        "bpr15_equal_half_time_counterexample": bpr15_block,
        "stage5_conditional_model_claim_record": claim_record,
    }
    claim_statement, display_prose = render_stage5_claim_prose(report)
    claim_record["claim_statement"] = claim_statement
    claim_record["display_prose"] = display_prose
    if not all_verification_checks_passed:
        claim_record["open_adverse_findings"] = [
            {
                "finding_id": f"{claim_id}:{assessment_key[:12]}",
                "finding": "adverse_concern",
                "origin_run_key": run_key,
                "origin_assessment_key": assessment_key,
                "status": "OPEN",
                "display_note": display_prose,
            }
        ]
    public_allowlist = cs.load_public_bundle_allowlist(openislet_root)
    claim_record["publication_permission"] = cs.evaluate_publication_permission(
        provenance,
        public_text_fields=cs._extract_public_text_fields(claim_record),
        raw_source_digests=claim_inputs["raw_source_digests"],
        public_allowlist=public_allowlist,
    )

    val = cs.validate_claim_record(
        claim_record,
        require_evidence_payload=True,
        public_allowlist=public_allowlist,
    )
    if not val["valid"]:
        raise RuntimeError(f"Stage 5 conditional_model claim record failed validation: {val['errors']}")
    if not claim_record["publication_permission"]["permitted"]:
        raise RuntimeError(
            f"Stage 5 claim record failed Rule C3 / public-allowlist publication gate: {claim_record['publication_permission']}"
        )

    report["portable_payload_sha256"] = r1.canonical_payload_sha256(report)
    validate_stage5_transport_receipt(report)

    rendered_text = canonical_json_bytes(report).decode("utf-8")
    if ("/" + "Users" + "/") in rendered_text:
        raise RuntimeError("Host user path leakage detected in Stage 5 transport verification JSON!")

    return report


# =============================================================================
# 7. Authoritative Shared Stage-5 Receipt Validator (Producer + Stage-7 Shared)
# =============================================================================
MANDATORY_STAGE5_VERIFICATION_CHECKS: Tuple[str, ...] = (
    "dimensional_invariance_passed",
    "time_scale_scaling_passed",
    "mass_flux_conservation_passed",
    "analytic_dirichlet_passed",
    "analytic_robin_passed",
    "analytic_adiabatic_passed",
    "analytic_adiabatic_robin_passed",
    "analytic_reaction_limited_fast_diffusion_passed",
    "uniform_spectral_t50_agreement_passed",
    "uniform_bdf2_t50_agreement_passed",
    "uniform_bdf2_t90_agreement_passed",
    "het_3d_spectral_agreement_passed",
    "het_3d_bdf2_agreement_passed",
    "dt_convergence_bdf2_passed",
    "independent_solver_agreement_passed",
    "tracer_anti_rebasing_verified",
    "bpr15_equal_t50_counterexample_reproduced",
    "bpr15_nadir_agreement_passed",
)

REQUIRED_VALID_DOMAIN_CASE_IDS: Tuple[str, ...] = (
    "monolayer_p150_H95_clean",
    "tier1_bilayer_1200IEQ_H120_clean",
    "tier1_bilayer_1200IEQ_H120_10um_max_admitted",
    "r3p_bilayer_H180_clean",
    "r3p_bilayer_H180_10um_adverse_fail",
    "sars_unilateral_2500IEQ_H120_adverse_fail",
)

REQUIRED_ANALYTIC_LIMIT_KEYS: Tuple[str, ...] = (
    "dirichlet_clean_uniform_slab_H120um",
    "robin_10um_fibrin_uniform_slab_H120um",
    "unilateral_top_adiabatic_uniform_slab_H120um",
    "unilateral_top_adiabatic_robin_10um_fibrin_uniform_slab_H120um",
    "reaction_limited_fast_diffusion_asymptote_1000xD",
)

REQUIRED_DIRICHLET_NZ_LEVELS: Tuple[int, ...] = (12, 24, 48)
REQUIRED_SPATIAL_MESH_GRIDS: Tuple[Tuple[int, int, int], ...] = (
    (12, 12, 16),
    (18, 18, 24),
    (27, 27, 36),
)
REQUIRED_TEMPORAL_DT_STEPS: Tuple[float, ...] = (4.0, 2.0, 1.0, 0.5)

REQUIRED_BPR15_CURVE_IDS: Tuple[str, ...] = (
    "published_two_equal_serial_stages",
    "one_exponential_passage_same_t50",
    "two_parallel_80pct_fast_20pct_slow_same_t50",
)

REQUIRED_DIFFUSIVITY_CASES: Tuple[str, ...] = (
    "tier1_bilayer_1200IEQ_H120_10um",
    "r3p_bilayer_H180_clean",
)
REQUIRED_DIFFUSIVITY_MULTIPLIERS: Tuple[float, ...] = (0.8, 1.0, 1.2)

REQUIRED_STAGE5_SCRIPT_PATHS: Tuple[str, ...] = (
    "scripts/run_layer4_tissue_and_metabolic_twin.py",
    "scripts/verify_iip0056_route4_omentum_and_exvivo_rest.py",
    "scripts/verify_iip0070_stage0_harvest.py",
)


def _require_finite_num(val: Any, label: str, *, allow_negative: bool = False) -> float:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        raise ValueError(f"STAGE5_NON_NUMERIC ({label}): expected finite number, got {val!r}")
    fval = float(val)
    if not math.isfinite(fval):
        raise ValueError(f"STAGE5_NON_FINITE ({label}): got {val!r}")
    if not allow_negative and fval < 0.0:
        raise ValueError(f"STAGE5_NEGATIVE_VALUE ({label}): got {fval!r}")
    return fval


def _require_positive_num(val: Any, label: str) -> float:
    fval = _require_finite_num(val, label, allow_negative=False)
    if fval <= 0.0:
        raise ValueError(f"STAGE5_NON_POSITIVE ({label}): expected > 0, got {fval!r}")
    return fval


def _require_opt_positive_num(val: Any, label: str) -> Optional[float]:
    if val is None:
        return None
    return _require_positive_num(val, label)


def _require_bool(val: Any, label: str) -> bool:
    if type(val) is not bool:
        raise ValueError(f"STAGE5_NON_BOOL ({label}): expected bool, got {val!r}")
    return val


def _require_mapping(val: Any, label: str) -> Mapping[str, Any]:
    if not isinstance(val, Mapping):
        raise ValueError(f"STAGE5_NON_MAPPING ({label}): expected object, got {type(val).__name__}")
    return val


def _require_close(actual: float, expected: float, tol: float, label: str) -> None:
    if not math.isfinite(actual) or not math.isfinite(expected) or abs(actual - expected) > tol:
        raise ValueError(
            f"STAGE5_DERIVED_VALUE_MISMATCH ({label}): stored={actual!r} != recomputed={expected!r} (tol={tol})"
        )


def validate_stage5_transport_receipt(stage5_doc: Mapping[str, Any]) -> None:
    """Single authoritative Stage-5 receipt validator shared by Stage 5 and Stage 7 (ASTRA-R04-01).

    Recomputes EVERY derived difference, absolute error, span, maximum, and boolean tolerance
    comparison directly from finite primary operands across ALL 18 verification checks, enforces
    exact unique case IDs, refinement levels, spatial grids, time steps, and counterexample curves,
    and reconciles top-level flags, `computed_quantities`, `verification_checks`, `claim_record.state`,
    and `open_adverse_findings`.

    Raises `ValueError` on ANY inconsistency, missing/duplicate ID, or tampered derived quantity,
    while preserving full support for genuine mutually-consistent adverse solver runs.
    """
    _require_mapping(stage5_doc, "stage5_doc")
    if stage5_doc.get("schema_version") != STAGE5_SCHEMA_VERSION:
        raise ValueError(f"STAGE5_SCHEMA_VERSION_MISMATCH: {stage5_doc.get('schema_version')!r}")
    if stage5_doc.get("authority_scope") != "READ_ONLY_STAGE5_TRANSPORT_VERIFICATION":
        raise ValueError(f"STAGE5_AUTHORITY_SCOPE_MISMATCH: {stage5_doc.get('authority_scope')!r}")
    if _require_bool(stage5_doc.get("release_authorizing"), "release_authorizing") is not False:
        raise ValueError("STAGE5_RELEASE_AUTHORIZING_FORBIDDEN")
    if _require_bool(stage5_doc.get("synthetic_model_evidence"), "synthetic_model_evidence") is not True:
        raise ValueError("STAGE5_SYNTHETIC_MODEL_EVIDENCE_REQUIRED")
    if _require_bool(
        stage5_doc.get("new_coupled_multiphysics_rewrite_deferred"), "new_coupled_multiphysics_rewrite_deferred"
    ) is not True:
        raise ValueError("STAGE5_REWRITE_DEFERRAL_REQUIRED")
    if _require_finite_num(stage5_doc.get("live_odds_delta_pp"), "live_odds_delta_pp", allow_negative=True) != 0.0:
        raise ValueError("STAGE5_ODDS_DELTA_NONZERO")
    if _require_finite_num(stage5_doc.get("gpu_spend_usd"), "gpu_spend_usd") != 0.0:
        raise ValueError("STAGE5_GPU_SPEND_NONZERO")

    claim = _require_mapping(stage5_doc.get("stage5_conditional_model_claim_record"), "stage5_conditional_model_claim_record")
    ep = _require_mapping(claim.get("evidence_payload"), "claim.evidence_payload")
    st = _require_mapping(claim.get("state"), "claim.state")
    inp = _require_mapping(claim.get("inputs"), "claim.inputs")
    cf = _require_mapping(inp.get("consumed_fields"), "claim.inputs.consumed_fields")
    raw_digs = _require_mapping(inp.get("raw_source_digests"), "claim.inputs.raw_source_digests")
    vc = _require_mapping(ep.get("verification_checks"), "claim.evidence_payload.verification_checks")
    cq = _require_mapping(ep.get("computed_quantities"), "claim.evidence_payload.computed_quantities")

    # Verify exact 18 verification_checks key set and strict bool types
    if set(vc.keys()) != set(MANDATORY_STAGE5_VERIFICATION_CHECKS):
        missing_vc = sorted(set(MANDATORY_STAGE5_VERIFICATION_CHECKS) - set(vc.keys()))
        extra_vc = sorted(set(vc.keys()) - set(MANDATORY_STAGE5_VERIFICATION_CHECKS))
        raise ValueError(f"STAGE5_VERIFICATION_CHECKS_KEY_MISMATCH: missing={missing_vc}, extra={extra_vc}")
    for key in MANDATORY_STAGE5_VERIFICATION_CHECKS:
        _require_bool(vc[key], f"verification_checks.{key}")

    # Verify inspected_openislet_scripts_sha256 exact set & agreement with claim raw_source_digests
    scripts_map = _require_mapping(stage5_doc.get("inspected_openislet_scripts_sha256"), "inspected_openislet_scripts_sha256")
    if set(scripts_map.keys()) != set(REQUIRED_STAGE5_SCRIPT_PATHS):
        raise ValueError(f"STAGE5_SCRIPTS_KEY_MISMATCH: {sorted(scripts_map.keys())!r}")
    for s_path in REQUIRED_STAGE5_SCRIPT_PATHS:
        s_sha = scripts_map[s_path]
        if not isinstance(s_sha, str) or len(s_sha) != 64 or raw_digs.get(s_path) != s_sha:
            raise ValueError(f"STAGE5_SCRIPT_SHA_MISMATCH ({s_path})")

    # ASTRA-R05-01 & ASTRA-R06-03: Enforce single versioned threshold contract across top-level receipt,
    # claim.assessment_spec.threshold_spec, and claim.evidence_payload.bound_spec, enforce immutable
    # fixed-measurement digest (`measurement_run_integrity_sha256`), cryptographic run_key/assessment_key
    # parity, and non-stale freshness before verifying checks!
    tc = extract_and_validate_stage5_threshold_contract(stage5_doc)
    recomp_meas_sha = compute_stage5_measurement_run_integrity_sha256(stage5_doc)
    top_meas_sha = stage5_doc.get("measurement_run_integrity_sha256")
    cfg_block = _require_mapping(inp.get("configuration"), "claim.inputs.configuration")
    cfg_meas_sha = cfg_block.get("measurement_run_integrity_sha256")
    if (
        not isinstance(top_meas_sha, str)
        or len(top_meas_sha) != 64
        or top_meas_sha != recomp_meas_sha
        or cfg_meas_sha != recomp_meas_sha
    ):
        raise ValueError(
            "STAGE5_MEASUREMENT_RUN_INTEGRITY_MISMATCH: fixed measurements/metadata disagree with "
            f"measurement_run_integrity_sha256 (top={top_meas_sha!r}, cfg={cfg_meas_sha!r}, recomp={recomp_meas_sha!r})"
        )
    recomp_run_key = cs.compute_run_key(claim.get("subject") or {}, inp)
    if claim.get("run_key") != recomp_run_key:
        raise ValueError("STAGE5_CLAIM_RUN_KEY_MISMATCH")
    if ep.get("assessed_run_key") != recomp_run_key:
        raise ValueError("STAGE5_CLAIM_ASSESSED_RUN_KEY_MISMATCH")
    recomp_assess_key = cs.compute_assessment_key(
        recomp_run_key, str(claim.get("claim_id") or ""), claim.get("assessment_spec") or {}
    )
    if claim.get("assessment_key") != recomp_assess_key:
        raise ValueError("STAGE5_CLAIM_ASSESSMENT_KEY_MISMATCH")
    if st.get("freshness") != "current":
        raise ValueError(
            f"STAGE5_STALE_ASSESSMENT_WITHHOLDS_NUMERICAL_VERIFICATION: claim.state.freshness={st.get('freshness')!r} != 'current'"
        )
    val_claim = cs.validate_claim_record(claim, require_evidence_payload=True)
    if not val_claim["valid"]:
        raise ValueError(f"STAGE5_CLAIM_SCHEMA_INVALID: {val_claim['errors']}")

    solver_tol = float(tc["solver_agreement_tol_min"])
    analytic_tol = float(tc["analytic_tol_min"])
    dt_finest_tol = float(tc["dt_finest_tol_min"])
    conservation_tol = float(tc["conservation_tol"])
    holdup_tol = float(tc["holdup_identity_tol_min"])
    bpr15_nadir_min = float(tc["bpr15_glucose_nadir_min_mM"])
    bpr15_nadir_diff_tol = float(tc["bpr15_nadir_agreement_tol_mM"])
    buckingham_fvm_tol = float(tc["buckingham_fvm_tol_min"])
    buckingham_spec_tol = float(tc["buckingham_spectral_tol_min"])
    time_scale_fvm_tol = float(tc["time_scale_fvm_tol_min"])
    time_scale_spec_tol = float(tc["time_scale_spectral_tol_min"])
    dec134_t50_max = float(tc["dec134_t50_max_min"])
    dec134_t90_max = float(tc["dec134_t90_max_min"])
    dec134_mean_max = float(tc["dec134_mean_transit_max_min"])
    diff_round_tol = 1.5e-6
    t50_intrinsic_consumed = _require_positive_num(
        cf.get("insulin_intrinsic_t50_min"), "consumed_fields.insulin_intrinsic_t50_min"
    )
    t50_target_consumed = _require_positive_num(
        cf.get("insulin_target_t50_min"), "consumed_fields.insulin_target_t50_min"
    )
    vd_ep = _require_mapping(ep.get("valid_domain"), "ep.valid_domain")
    _require_close(
        _require_positive_num(vd_ep.get("t50_intrinsic_min"), "ep.valid_domain.t50_intrinsic_min"),
        t50_intrinsic_consumed,
        1e-12,
        "ep.valid_domain.t50_intrinsic_min",
    )
    d_ins_nominal_ep = _require_positive_num(vd_ep.get("d_ins_cm2_s_nominal"), "ep.valid_domain.d_ins_cm2_s_nominal")
    if _require_bool(ep.get("new_solver_deferred"), "ep.new_solver_deferred") is not _require_bool(
        stage5_doc.get("new_coupled_multiphysics_rewrite_deferred"), "stage5.new_coupled_multiphysics_rewrite_deferred"
    ):
        raise ValueError("STAGE5_NEW_SOLVER_DEFERRED_MISMATCH")
    if _require_bool(ep.get("model_out_of_scope"), "ep.model_out_of_scope") is not False:
        raise ValueError("STAGE5_MODEL_OUT_OF_SCOPE_MUST_BE_FALSE")
    if _require_bool(ep.get("model_uncalibrated_or_failed_benchmark"), "ep.model_uncalibrated") is not True:
        raise ValueError("STAGE5_MODEL_UNCALIBRATED_MUST_BE_TRUE")
    expected_model_ver = f"sha256:{scripts_map['scripts/verify_iip0056_route4_omentum_and_exvivo_rest.py'][:16]}"
    if ep.get("model_version") != expected_model_ver:
        raise ValueError(f"STAGE5_MODEL_VERSION_MISMATCH: {ep.get('model_version')!r} != {expected_model_ver!r}")
    # ASTRA-R07-02: Bind fixed Stage-5 semantic descriptors (model_id, assumptions, deferral rationale,
    # endpoint identifiers/units, scope/exclusions context, and ownership) to canonical run definitions.
    if ep.get("model_id") != STAGE5_CANONICAL_MODEL_ID:
        raise ValueError(f"STAGE5_MODEL_ID_MISMATCH: {ep.get('model_id')!r} != {STAGE5_CANONICAL_MODEL_ID!r}")
    if ep.get("assumptions") != list(STAGE5_CANONICAL_ASSUMPTIONS):
        raise ValueError("STAGE5_ASSUMPTIONS_MISMATCH: evidence_payload.assumptions altered from canonical model assumptions.")
    if ep.get("new_solver_deferral_reason") != STAGE5_CANONICAL_NEW_SOLVER_DEFERRAL_REASON:
        raise ValueError("STAGE5_NEW_SOLVER_DEFERRAL_REASON_MISMATCH")
    endpt = _require_mapping(claim.get("endpoint"), "claim.endpoint")
    if dict(endpt) != STAGE5_CANONICAL_ENDPOINT:
        raise ValueError(
            f"STAGE5_ENDPOINT_DESCRIPTOR_MISMATCH: {dict(endpt)!r} != {STAGE5_CANONICAL_ENDPOINT!r}"
        )
    if _require_bool(endpt.get("time_origin_defined"), "endpoint.time_origin_defined") is not True:
        raise ValueError("STAGE5_ENDPOINT_TIME_ORIGIN_MUST_BE_TRUE")
    if _require_bool(endpt.get("reference_plateau_defined"), "endpoint.reference_plateau_defined") is not True:
        raise ValueError("STAGE5_ENDPOINT_PLATEAU_MUST_BE_TRUE")
    if _require_bool(endpt.get("censored"), "endpoint.censored") is not False:
        raise ValueError("STAGE5_ENDPOINT_CENSORED_MUST_BE_FALSE")
    ctx_blk = _require_mapping(claim.get("context"), "claim.context")
    if dict(ctx_blk) != STAGE5_CANONICAL_CONTEXT:
        raise ValueError("STAGE5_CONTEXT_DESCRIPTOR_MISMATCH: claim.context altered from canonical run scope.")
    own_blk = _require_mapping(claim.get("ownership"), "claim.ownership")
    if dict(own_blk) != STAGE5_CANONICAL_OWNERSHIP:
        raise ValueError("STAGE5_OWNERSHIP_DESCRIPTOR_MISMATCH: claim.ownership altered from canonical source/reviewer.")
    t50_screen_max = float(tc["t50_screen_max_min"])

    # -------------------------------------------------------------------------
    # A. valid_domain_fvm_and_independent_crosschecks (exact 6 unique cases)
    # -------------------------------------------------------------------------
    valid_cases = stage5_doc.get("valid_domain_fvm_and_independent_crosschecks")
    if not isinstance(valid_cases, list) or len(valid_cases) != len(REQUIRED_VALID_DOMAIN_CASE_IDS):
        raise ValueError(
            f"STAGE5_VALID_DOMAIN_CASE_COUNT_MISMATCH: expected {len(REQUIRED_VALID_DOMAIN_CASE_IDS)}, "
            f"got {len(valid_cases) if isinstance(valid_cases, list) else type(valid_cases).__name__}"
        )
    observed_case_ids: List[str] = []
    cases_by_id: Dict[str, Mapping[str, Any]] = {}
    for idx, row in enumerate(valid_cases):
        row_m = _require_mapping(row, f"valid_domain[{idx}]")
        cid = row_m.get("case_id")
        if not isinstance(cid, str) or not cid.strip():
            raise ValueError(f"STAGE5_EMPTY_CASE_ID at valid_domain[{idx}]")
        if cid in cases_by_id:
            raise ValueError(f"STAGE5_DUPLICATE_VALID_DOMAIN_CASE_ID: {cid!r}")
        observed_case_ids.append(cid)
        cases_by_id[cid] = row_m

    if tuple(observed_case_ids) != REQUIRED_VALID_DOMAIN_CASE_IDS:
        raise ValueError(
            f"STAGE5_VALID_DOMAIN_CASE_IDS_MISMATCH: observed={observed_case_ids!r} != "
            f"required={list(REQUIRED_VALID_DOMAIN_CASE_IDS)!r}"
        )
    if list(inp.get("ordered_relationships") or []) != observed_case_ids:
        raise ValueError("STAGE5_ORDERED_RELATIONSHIPS_MISMATCH")
    if inp.get("multiplicity") != len(observed_case_ids) or type(inp.get("multiplicity")) is bool:
        raise ValueError("STAGE5_INPUT_MULTIPLICITY_MISMATCH")
    if cf.get("valid_domain_case_count") != len(observed_case_ids) or type(cf.get("valid_domain_case_count")) is bool:
        raise ValueError("STAGE5_CONSUMED_CASE_COUNT_MISMATCH")

    fvm_vs_spec_diffs: List[float] = []
    fvm_vs_bdf2_diffs: List[float] = []
    spec_vs_bdf2_t50_diffs: List[float] = []
    spec_vs_bdf2_t90_diffs: List[float] = []
    all_uniform_bdf2_present = True

    row_oi_ss: List[float] = []
    row_oi_step: List[float] = []
    row_oi_cum: List[float] = []
    row_bdf2_step: List[float] = []
    row_bdf2_cum: List[float] = []
    row_holdup_errs: List[float] = []
    row_indep_ss_mbes: List[float] = []

    for cid in REQUIRED_VALID_DOMAIN_CASE_IDS:
        row = cases_by_id[cid]
        fvm = _require_mapping(row.get("openislet_3d_fvm"), f"valid_domain[{cid}].openislet_3d_fvm")
        ind = _require_mapping(row.get("independent_reference"), f"valid_domain[{cid}].independent_reference")
        spec = _require_mapping(ind.get("spectral_exact_in_time"), f"valid_domain[{cid}].spectral_exact_in_time")
        bdf2 = _require_mapping(ind.get("bdf2_direct_thomas"), f"valid_domain[{cid}].bdf2_direct_thomas")

        # ASTRA-R06-03: Bind every declared case to its canonical geometry, mode, and grid
        exp_geom = STAGE5_CANONICAL_VALID_DOMAIN_GEOMETRY[cid]
        _require_close(_require_positive_num(fvm.get("h_um"), f"{cid}.fvm.h_um"), exp_geom["h_um"], 1e-6, f"{cid}.fvm.h_um")
        _require_close(
            _require_positive_num(fvm.get("pitch_um"), f"{cid}.fvm.pitch_um"), exp_geom["pitch_um"], 0.02, f"{cid}.fvm.pitch_um"
        )
        _require_close(
            _require_finite_num(fvm.get("fibrin_um"), f"{cid}.fvm.fibrin_um"), exp_geom["fibrin_um"], 1e-6, f"{cid}.fvm.fibrin_um"
        )
        if _require_bool(fvm.get("bilayer"), f"{cid}.fvm.bilayer") is not exp_geom["bilayer"]:
            raise ValueError(f"STAGE5_CASE_GEOMETRY_BILAYER_MISMATCH ({cid})")
        if _require_bool(fvm.get("top_adiabatic"), f"{cid}.fvm.top_adiabatic") is not exp_geom["top_adiabatic"]:
            raise ValueError(f"STAGE5_CASE_GEOMETRY_TOP_ADIABATIC_MISMATCH ({cid})")
        if fvm.get("grid") != exp_geom["grid"]:
            raise ValueError(f"STAGE5_CASE_GEOMETRY_GRID_MISMATCH ({cid}): {fvm.get('grid')!r} != {exp_geom['grid']!r}")

        fvm_t50 = _require_positive_num(fvm.get("t50_3d_fvm_min"), f"{cid}.fvm.t50_3d_fvm_min")
        fvm_passes = _require_bool(fvm.get("passes_lt_3p0_min"), f"{cid}.fvm.passes_lt_3p0_min")
        if fvm_passes is not (fvm_t50 < t50_target_consumed):
            raise ValueError(f"STAGE5_FVM_PASSES_SCREEN_MISMATCH ({cid}): t50={fvm_t50}, passes={fvm_passes}")
        margin_s = _require_finite_num(fvm.get("margin_below_3min_s"), f"{cid}.fvm.margin_below_3min_s", allow_negative=True)
        _require_close(margin_s, round((t50_target_consumed - fvm_t50) * 60.0, 2), 0.02, f"{cid}.fvm.margin_below_3min_s")

        row_oi_ss.append(_require_finite_num(fvm.get("ss_rel_mass_balance_error"), f"{cid}.fvm.ss_mbe"))
        row_oi_step.append(_require_finite_num(fvm.get("max_step_rel_mass_balance_error"), f"{cid}.fvm.step_mbe"))
        row_oi_cum.append(_require_finite_num(fvm.get("cumulative_rel_mass_balance_error"), f"{cid}.fvm.cum_mbe"))

        if _require_finite_num(ind.get("time_origin_min"), f"{cid}.ind.time_origin_min") != 0.0:
            raise ValueError(f"STAGE5_NONZERO_TIME_ORIGIN ({cid})")
        _require_positive_num(ind.get("amplitude_j0"), f"{cid}.ind.amplitude_j0")
        if _require_finite_num(ind.get("asymptotic_baseline"), f"{cid}.ind.asymptotic_baseline") != 0.0:
            raise ValueError(f"STAGE5_NONZERO_BASELINE ({cid})")
        right_censored = _require_bool(ind.get("right_censored"), f"{cid}.ind.right_censored")

        spec_t50 = _require_positive_num(spec.get("t50_min"), f"{cid}.spec.t50_min")
        spec_t90 = _require_positive_num(spec.get("t90_min"), f"{cid}.spec.t90_min")
        if spec_t90 <= spec_t50:
            raise ValueError(f"STAGE5_SPEC_T90_NOT_GT_T50 ({cid})")
        spec_mean = _require_positive_num(spec.get("mean_transit_min"), f"{cid}.spec.mean_transit_min")
        spec_quad = _require_positive_num(spec.get("quadrature_mean_transit_60min"), f"{cid}.spec.quad_mean_transit")
        spec_holdup = _require_finite_num(spec.get("holdup_identity_abs_error_min"), f"{cid}.spec.holdup_err")
        _require_close(spec_holdup, abs(spec_quad - spec_mean), diff_round_tol, f"{cid}.spec.holdup_err")
        row_indep_ss_mbes.append(_require_finite_num(spec.get("ss_rel_mass_balance_error"), f"{cid}.spec.ss_mbe"))
        _require_finite_num(spec.get("tail_s15_pct"), f"{cid}.spec.tail_s15_pct")
        _require_finite_num(spec.get("tail_s30_pct"), f"{cid}.spec.tail_s30_pct")
        row_holdup_errs.append(spec_holdup)

        row_indep_ss_mbes.append(_require_finite_num(bdf2.get("ss_rel_mass_balance_error"), f"{cid}.bdf2.ss_mbe"))
        row_bdf2_step.append(_require_finite_num(bdf2.get("max_step_bdf2_rel_mass_balance_error"), f"{cid}.bdf2.step_mbe"))
        row_bdf2_cum.append(_require_finite_num(bdf2.get("cumulative_bdf2_rel_mass_balance_error"), f"{cid}.bdf2.cum_mbe"))
        _require_finite_num(bdf2.get("observed_integral_30min"), f"{cid}.bdf2.obs_int")
        _require_finite_num(bdf2.get("tail_s15_pct"), f"{cid}.bdf2.tail_s15_pct")
        _require_finite_num(bdf2.get("tail_s30_pct"), f"{cid}.bdf2.tail_s30_pct")

        bdf2_t50 = _require_opt_positive_num(bdf2.get("t50_min"), f"{cid}.bdf2.t50_min")
        bdf2_t90 = _require_opt_positive_num(bdf2.get("t90_min"), f"{cid}.bdf2.t90_min")
        if right_censored is not (bdf2_t50 is None or bdf2_t90 is None):
            raise ValueError(f"STAGE5_RIGHT_CENSORED_FLAG_MISMATCH ({cid})")

        recomp_fvm_spec = abs(fvm_t50 - spec_t50)
        stored_fvm_spec = _require_finite_num(
            row.get("fvm_vs_spectral_t50_abs_diff_min"), f"{cid}.fvm_vs_spectral_t50_abs_diff_min"
        )
        _require_close(stored_fvm_spec, round(recomp_fvm_spec, 6), diff_round_tol, f"{cid}.fvm_vs_spectral_t50_abs_diff_min")
        fvm_vs_spec_diffs.append(recomp_fvm_spec)

        if bdf2_t50 is not None and bdf2_t90 is not None:
            recomp_fvm_bdf2 = abs(fvm_t50 - bdf2_t50)
            recomp_spec_bdf2_t50 = abs(spec_t50 - bdf2_t50)
            recomp_spec_bdf2_t90 = abs(spec_t90 - bdf2_t90)
            _require_close(
                _require_finite_num(row.get("fvm_vs_bdf2_t50_abs_diff_min"), f"{cid}.fvm_vs_bdf2_t50_abs_diff_min"),
                round(recomp_fvm_bdf2, 6),
                diff_round_tol,
                f"{cid}.fvm_vs_bdf2_t50_abs_diff_min",
            )
            _require_close(
                _require_finite_num(row.get("spectral_vs_bdf2_t50_abs_diff_min"), f"{cid}.spectral_vs_bdf2_t50_abs_diff_min"),
                round(recomp_spec_bdf2_t50, 6),
                diff_round_tol,
                f"{cid}.spectral_vs_bdf2_t50_abs_diff_min",
            )
            _require_close(
                _require_finite_num(row.get("spectral_vs_bdf2_t90_abs_diff_min"), f"{cid}.spectral_vs_bdf2_t90_abs_diff_min"),
                round(recomp_spec_bdf2_t90, 6),
                diff_round_tol,
                f"{cid}.spectral_vs_bdf2_t90_abs_diff_min",
            )
            fvm_vs_bdf2_diffs.append(recomp_fvm_bdf2)
            spec_vs_bdf2_t50_diffs.append(recomp_spec_bdf2_t50)
            spec_vs_bdf2_t90_diffs.append(recomp_spec_bdf2_t90)
        else:
            all_uniform_bdf2_present = False
            for d_key in (
                "fvm_vs_bdf2_t50_abs_diff_min",
                "spectral_vs_bdf2_t50_abs_diff_min",
                "spectral_vs_bdf2_t90_abs_diff_min",
            ):
                if row.get(d_key) is not None:
                    raise ValueError(f"STAGE5_NON_NULL_BDF2_DIFF_WHEN_CENSORED ({cid}.{d_key})")

        trace_adj = _require_mapping(
            row.get("checks_schema_full_trace_adjudication"), f"{cid}.checks_schema_full_trace_adjudication"
        )
        if trace_adj.get("trace_source") != "synthetic_model_spectral_reference":
            raise ValueError(f"STAGE5_TRACE_ADJ_SOURCE_MISMATCH ({cid}): {trace_adj.get('trace_source')!r}")
        ta_t50 = _require_positive_num(trace_adj.get("t50_min"), f"{cid}.trace_adj.t50_min")
        ta_t90 = _require_positive_num(trace_adj.get("t90_min"), f"{cid}.trace_adj.t90_min")
        ta_lo = _require_positive_num(
            trace_adj.get("observed_lower_bound_transit_min"), f"{cid}.trace_adj.observed_lower_bound_transit_min"
        )
        ta_trap = _require_positive_num(
            trace_adj.get("trapezoidal_interpolated_transit_estimate_min"),
            f"{cid}.trace_adj.trapezoidal_interpolated_transit_estimate_min",
        )
        ta_hi = _require_positive_num(
            trace_adj.get("mean_transit_upper_bound_min"), f"{cid}.trace_adj.mean_transit_upper_bound_min"
        )
        ta_res = _require_finite_num(trace_adj.get("residual_fraction_at_end"), f"{cid}.trace_adj.residual_fraction_at_end")
        ta_tail_ub = _require_finite_num(
            trace_adj.get("analytical_tail_upper_bound_min"), f"{cid}.trace_adj.analytical_tail_upper_bound_min"
        )
        t50_iv = trace_adj.get("t50_monotone_interval_min")
        t90_iv = trace_adj.get("t90_monotone_interval_min")
        if (
            not isinstance(t50_iv, list)
            or len(t50_iv) != 2
            or not isinstance(t90_iv, list)
            or len(t90_iv) != 2
        ):
            raise ValueError(f"STAGE5_TRACE_ADJ_MISSING_MONOTONE_INTERVALS ({cid})")
        t50_iv_lo = _require_positive_num(t50_iv[0], f"{cid}.trace_adj.t50_lo")
        t50_iv_hi = _require_positive_num(t50_iv[1], f"{cid}.trace_adj.t50_hi")
        t90_iv_lo = _require_positive_num(t90_iv[0], f"{cid}.trace_adj.t90_lo")
        t90_iv_hi = _require_positive_num(t90_iv[1], f"{cid}.trace_adj.t90_hi")
        if not (t50_iv_lo <= ta_t50 <= t50_iv_hi) or not (t90_iv_lo <= ta_t90 <= t90_iv_hi):
            raise ValueError(f"STAGE5_TRACE_ADJ_MONOTONE_INTERVAL_ORDER_INVALID ({cid})")
        if ta_t90 <= ta_t50:
            raise ValueError(f"STAGE5_TRACE_ADJ_T90_NOT_GT_T50 ({cid})")
        _require_close(ta_t50, spec_t50, 0.02, f"{cid}.trace_adj.t50_vs_spectral")
        _require_close(ta_t90, spec_t90, 0.06, f"{cid}.trace_adj.t90_vs_spectral")
        _require_close(ta_trap, spec_mean, 0.01, f"{cid}.trace_adj.trapezoid_vs_spectral")
        if not (ta_lo < ta_trap < ta_hi) or (ta_hi - ta_lo) > 0.75:
            raise ValueError(
                f"STAGE5_TRACE_ADJ_ENVELOPE_INCONSISTENT ({cid}): lo={ta_lo}, trap={ta_trap}, hi={ta_hi}"
            )
        if ta_res <= 0.0 or ta_res >= 1e-4:
            raise ValueError(f"STAGE5_TRACE_ADJ_RESIDUAL_OUT_OF_RANGE ({cid}): {ta_res}")
        exp_tail_ub = max(0.0, spec_mean - ta_trap) + ta_res * (t50_intrinsic_consumed / math.log(2.0))
        _require_close(ta_tail_ub, exp_tail_ub, 5e-6, f"{cid}.trace_adj.analytical_tail_ub")
        # Exact trapezoidal / Riemann upper-bound identity on the monotone 30-min cadence trace:
        expected_ta_hi = (2.0 * ta_trap - ta_lo) + ta_tail_ub
        _require_close(ta_hi, expected_ta_hi, 5e-6, f"{cid}.trace_adj.quadrature_upper_bound_identity")

        # ASTRA-R06-02 & ASTRA-R07-03: Verify exact rational endpoints match all rounded display
        # quantities and bind full-trace verdicts strictly via exact Fraction arithmetic!
        ta_exact = _require_mapping(
            trace_adj.get("exact_rational_endpoints"), f"{cid}.trace_adj.exact_rational_endpoints"
        )
        ex_t50_lo = _parse_exact_rational(ta_exact.get("t50_lo"), f"{cid}.trace_adj.exact.t50_lo")
        ex_t50_ub = _parse_exact_rational(ta_exact.get("t50_ub"), f"{cid}.trace_adj.exact.t50_ub")
        ex_t90_lo = _parse_exact_rational(ta_exact.get("t90_lo"), f"{cid}.trace_adj.exact.t90_lo")
        ex_t90_ub = _parse_exact_rational(ta_exact.get("t90_ub"), f"{cid}.trace_adj.exact.t90_ub")
        ex_area_lb = _parse_exact_rational(ta_exact.get("area_lb"), f"{cid}.trace_adj.exact.area_lb")
        ex_area_ub_obs = _parse_exact_rational(ta_exact.get("area_ub_obs"), f"{cid}.trace_adj.exact.area_ub_obs")
        ex_tail_ub = _parse_exact_rational(ta_exact.get("tail_ub_delta"), f"{cid}.trace_adj.exact.tail_ub_delta")
        ex_total_ub = _parse_exact_rational(ta_exact.get("total_area_ub"), f"{cid}.trace_adj.exact.total_area_ub")
        if (
            ex_t50_lo is None
            or ex_t50_ub is None
            or ex_t90_lo is None
            or ex_t90_ub is None
            or ex_area_lb is None
            or ex_area_ub_obs is None
            or ex_tail_ub is None
            or ex_total_ub is None
        ):
            raise ValueError(f"STAGE5_TRACE_ADJ_EXACT_ENDPOINT_NONE ({cid})")
        if not (ex_t50_lo <= ex_t50_ub) or not (ex_t90_lo <= ex_t90_ub) or not (ex_area_lb < ex_area_ub_obs):
            raise ValueError(f"STAGE5_TRACE_ADJ_EXACT_ORDER_INVALID ({cid})")
        if ex_total_ub != (ex_area_ub_obs + ex_tail_ub):
            raise ValueError(f"STAGE5_TRACE_ADJ_EXACT_TOTAL_UB_MISMATCH ({cid})")
        if t50_iv != [round(float(ex_t50_lo), 6), round(float(ex_t50_ub), 6)]:
            raise ValueError(f"STAGE5_TRACE_ADJ_T50_INTERVAL_VS_EXACT_MISMATCH ({cid})")
        if t90_iv != [round(float(ex_t90_lo), 6), round(float(ex_t90_ub), 6)]:
            raise ValueError(f"STAGE5_TRACE_ADJ_T90_INTERVAL_VS_EXACT_MISMATCH ({cid})")
        if ta_lo != round(float(ex_area_lb), 6):
            raise ValueError(f"STAGE5_TRACE_ADJ_LB_VS_EXACT_MISMATCH ({cid})")
        if ta_hi != round(float(ex_total_ub), 6):
            raise ValueError(f"STAGE5_TRACE_ADJ_UB_VS_EXACT_MISMATCH ({cid})")
        if ta_tail_ub != round(float(ex_tail_ub), 8):
            raise ValueError(f"STAGE5_TRACE_ADJ_TAIL_UB_VS_EXACT_MISMATCH ({cid})")
        _require_close(
            ta_trap,
            round(0.5 * float(ex_area_lb + ex_area_ub_obs), 6),
            1.5e-6,
            f"{cid}.trace_adj.trap_vs_exact_midpoint",
        )

        exp_ta_verdict = _recompute_monotone_trace_verdict(
            exact_rational_endpoints=ta_exact,
            has_analytical_tail_bound=True,
            trapezoidal_est=ta_trap,
            dec134_t50_max=dec134_t50_max,
            dec134_t90_max=dec134_t90_max,
            dec134_mean_max=dec134_mean_max,
        )
        if trace_adj.get("finding") != exp_ta_verdict["finding"]:
            raise ValueError(
                f"STAGE5_TRACE_ADJ_FINDING_MISMATCH ({cid}): stored={trace_adj.get('finding')!r} != "
                f"expected={exp_ta_verdict['finding']!r} under dec134 bounds ({dec134_t50_max}, {dec134_t90_max}, {dec134_mean_max})"
            )
        if trace_adj.get("reason_code") != exp_ta_verdict["reason_code"]:
            raise ValueError(
                f"STAGE5_TRACE_ADJ_REASON_MISMATCH ({cid}): stored={trace_adj.get('reason_code')!r} != "
                f"expected={exp_ta_verdict['reason_code']!r}"
            )
        if trace_adj.get("mean_transit_status") != exp_ta_verdict["mean_transit_status"]:
            raise ValueError(
                f"STAGE5_TRACE_ADJ_MEAN_STATUS_MISMATCH ({cid}): stored={trace_adj.get('mean_transit_status')!r} != "
                f"expected={exp_ta_verdict['mean_transit_status']!r}"
            )
        if exp_ta_verdict["mean_transit_min"] is None:
            if trace_adj.get("mean_transit_min") is not None:
                raise ValueError(
                    f"STAGE5_TRACE_ADJ_EXPECTED_NULL_MEAN ({cid}): got {trace_adj.get('mean_transit_min')!r}"
                )
        else:
            ta_mean_v = _require_positive_num(trace_adj.get("mean_transit_min"), f"{cid}.trace_adj.mean_transit_min")
            _require_close(ta_mean_v, float(exp_ta_verdict["mean_transit_min"]), 1e-6, f"{cid}.trace_adj.mean_vs_trapezoid")

        if not isinstance(row.get("dec134_finite_15min_verdict"), str) or not str(row.get("dec134_finite_15min_verdict")).strip():
            raise ValueError(f"STAGE5_MISSING_DEC134_VERDICT ({cid})")
        if row.get("dec134_finite_15min_policy_basis") != DEC134_FIXED_15MIN_POLICY_BASIS:
            raise ValueError(f"STAGE5_DEC134_15MIN_POLICY_BASIS_MISMATCH ({cid})")

    obs_h_tested = sorted({float(cases_by_id[c]["openislet_3d_fvm"]["h_um"]) for c in REQUIRED_VALID_DOMAIN_CASE_IDS})
    obs_fib_tested = sorted({float(cases_by_id[c]["openislet_3d_fvm"]["fibrin_um"]) for c in REQUIRED_VALID_DOMAIN_CASE_IDS})
    if vd_ep.get("h_um_tested") != obs_h_tested:
        raise ValueError(f"STAGE5_VALID_DOMAIN_H_UM_TESTED_MISMATCH: {vd_ep.get('h_um_tested')!r} != {obs_h_tested!r}")
    if vd_ep.get("fibrin_um_tested") != obs_fib_tested:
        raise ValueError(f"STAGE5_VALID_DOMAIN_FIBRIN_TESTED_MISMATCH: {vd_ep.get('fibrin_um_tested')!r} != {obs_fib_tested!r}")

    max_fvm_spec = max(fvm_vs_spec_diffs)
    finite_max_fvm_bdf2 = max(fvm_vs_bdf2_diffs) if fvm_vs_bdf2_diffs else 0.0
    finite_max_spec_bdf2_t50 = max(spec_vs_bdf2_t50_diffs) if spec_vs_bdf2_t50_diffs else 0.0
    finite_max_spec_bdf2_t90 = max(spec_vs_bdf2_t90_diffs) if spec_vs_bdf2_t90_diffs else 0.0

    for cq_k, exp_v in (
        ("max_fvm_vs_spectral_t50_diff_min", round(max_fvm_spec, 6)),
        ("max_uniform_spectral_diff_min", round(max_fvm_spec, 6)),
        ("max_fvm_vs_bdf2_t50_diff_min", round(finite_max_fvm_bdf2, 6)),
        ("max_uniform_bdf2_diff_min", round(finite_max_fvm_bdf2, 6)),
        ("max_uniform_spectral_vs_bdf2_t50_diff_min", round(finite_max_spec_bdf2_t50, 6)),
        ("max_uniform_spectral_vs_bdf2_t90_diff_min", round(finite_max_spec_bdf2_t90, 6)),
    ):
        _require_close(_require_finite_num(cq.get(cq_k), f"cq.{cq_k}"), exp_v, diff_round_tol, f"cq.{cq_k}")

    # Echo checks for representative valid-domain cases in computed_quantities
    t1_row = cases_by_id["tier1_bilayer_1200IEQ_H120_10um_max_admitted"]
    _require_close(
        _require_positive_num(cq.get("tier1_1200IEQ_H120_10um_t50_min"), "cq.tier1_t50"),
        float(t1_row["openislet_3d_fvm"]["t50_3d_fvm_min"]),
        1e-9,
        "cq.tier1_1200IEQ_H120_10um_t50_min",
    )
    _require_close(
        _require_positive_num(cq.get("tier1_1200IEQ_H120_10um_t90_min"), "cq.tier1_t90"),
        float(t1_row["independent_reference"]["spectral_exact_in_time"]["t90_min"]),
        1e-9,
        "cq.tier1_1200IEQ_H120_10um_t90_min",
    )
    _require_close(
        _require_positive_num(cq.get("tier1_1200IEQ_H120_10um_mean_transit_min"), "cq.tier1_mean"),
        float(t1_row["independent_reference"]["spectral_exact_in_time"]["mean_transit_min"]),
        1e-9,
        "cq.tier1_1200IEQ_H120_10um_mean_transit_min",
    )
    _require_close(
        _require_positive_num(cq.get("r3p_H180_10um_adverse_t50_min"), "cq.r3p_adv_t50"),
        float(cases_by_id["r3p_bilayer_H180_10um_adverse_fail"]["openislet_3d_fvm"]["t50_3d_fvm_min"]),
        1e-9,
        "cq.r3p_H180_10um_adverse_t50_min",
    )
    _require_close(
        _require_positive_num(cq.get("sars_unilateral_adverse_t50_min"), "cq.sars_adv_t50"),
        float(cases_by_id["sars_unilateral_2500IEQ_H120_adverse_fail"]["openislet_3d_fvm"]["t50_3d_fvm_min"]),
        1e-9,
        "cq.sars_unilateral_adverse_t50_min",
    )

    exp_unif_spec = max_fvm_spec < solver_tol
    exp_unif_bdf2_t50 = bool(
        all_uniform_bdf2_present and finite_max_fvm_bdf2 < solver_tol and finite_max_spec_bdf2_t50 < solver_tol
    )
    exp_unif_bdf2_t90 = bool(all_uniform_bdf2_present and finite_max_spec_bdf2_t90 < solver_tol)
    if vc["uniform_spectral_t50_agreement_passed"] is not exp_unif_spec:
        raise ValueError("STAGE5_UNIFORM_SPECTRAL_T50_FLAG_MISMATCH")
    if vc["uniform_bdf2_t50_agreement_passed"] is not exp_unif_bdf2_t50:
        raise ValueError("STAGE5_UNIFORM_BDF2_T50_FLAG_MISMATCH")
    if vc["uniform_bdf2_t90_agreement_passed"] is not exp_unif_bdf2_t90:
        raise ValueError("STAGE5_UNIFORM_BDF2_T90_FLAG_MISMATCH")

    # -------------------------------------------------------------------------
    # B. analytic_fourier_limiting_cases (exact 5 required keys, recomputed diffs)
    # -------------------------------------------------------------------------
    analytic = _require_mapping(stage5_doc.get("analytic_fourier_limiting_cases"), "analytic_fourier_limiting_cases")
    if set(analytic.keys()) != set(REQUIRED_ANALYTIC_LIMIT_KEYS):
        missing_a = sorted(set(REQUIRED_ANALYTIC_LIMIT_KEYS) - set(analytic.keys()))
        extra_a = sorted(set(analytic.keys()) - set(REQUIRED_ANALYTIC_LIMIT_KEYS))
        raise ValueError(f"STAGE5_ANALYTIC_KEYS_MISMATCH: missing={missing_a}, extra={extra_a}")

    dir_blk = _require_mapping(analytic["dirichlet_clean_uniform_slab_H120um"], "analytic.dirichlet")
    dir_ex = _require_mapping(dir_blk.get("exact_analytic"), "analytic.dirichlet.exact_analytic")
    dir_t50_an = _require_positive_num(dir_ex.get("t50_analytic_min"), "analytic.dirichlet.t50_analytic_min")
    dir_t90_an = _require_positive_num(dir_ex.get("t90_analytic_min"), "analytic.dirichlet.t90_analytic_min")
    if dir_t90_an <= dir_t50_an:
        raise ValueError("STAGE5_DIRICHLET_T90_NOT_GT_T50")
    dir_mean_an = _require_positive_num(dir_ex.get("mean_transit_analytic_min"), "analytic.dirichlet.mean_transit")
    dir_hold_an = _require_positive_num(dir_ex.get("diffusive_holdup_min"), "analytic.dirichlet.holdup")
    _require_close(
        dir_mean_an,
        (t50_intrinsic_consumed / math.log(2.0)) + dir_hold_an,
        2e-6,
        "analytic.dirichlet.mean_transit_vs_holdup",
    )
    if _require_finite_num(dir_ex.get("flux_at_0min"), "analytic.dirichlet.flux_at_0min") != 1.0:
        raise ValueError("STAGE5_DIRICHLET_FLUX0_MISMATCH")
    if _require_bool(dir_ex.get("top_adiabatic"), "analytic.dirichlet.top_adiabatic") is not False:
        raise ValueError("STAGE5_DIRICHLET_TOP_ADIABATIC_MISMATCH")
    if dir_ex.get("biot_number") is not None:
        raise ValueError("STAGE5_DIRICHLET_BIOT_MUST_BE_NULL")

    dir_ref = dir_blk.get("fvm_nz_refinement")
    if not isinstance(dir_ref, list) or len(dir_ref) != len(REQUIRED_DIRICHLET_NZ_LEVELS):
        raise ValueError("STAGE5_DIRICHLET_NZ_REFINEMENT_LENGTH_MISMATCH")
    dir_nzs: List[int] = []
    dir_recomp_errs: List[float] = []
    for r_idx, ref_row in enumerate(dir_ref):
        rm = _require_mapping(ref_row, f"analytic.dirichlet.refinement[{r_idx}]")
        nz_val = rm.get("nz")
        if type(nz_val) is not int:
            raise ValueError(f"STAGE5_DIRICHLET_INVALID_NZ: {nz_val!r}")
        dir_nzs.append(nz_val)
        fvm_v = _require_positive_num(rm.get("t50_3d_fvm_min"), f"analytic.dirichlet.ref[{r_idx}].t50_3d_fvm_min")
        stored_e = _require_finite_num(rm.get("abs_error_vs_analytic_min"), f"analytic.dirichlet.ref[{r_idx}].abs_err")
        recomp_e = abs(fvm_v - dir_t50_an)
        _require_close(stored_e, round(recomp_e, 6), diff_round_tol, f"analytic.dirichlet.ref[{r_idx}].abs_err")
        dir_recomp_errs.append(round(recomp_e, 6))
    if tuple(dir_nzs) != REQUIRED_DIRICHLET_NZ_LEVELS:
        raise ValueError(f"STAGE5_DIRICHLET_NZ_SEQUENCE_MISMATCH: {dir_nzs!r} != {list(REQUIRED_DIRICHLET_NZ_LEVELS)!r}")
    exp_dir_mono = dir_recomp_errs[0] > dir_recomp_errs[1] > dir_recomp_errs[2]
    if _require_bool(dir_blk.get("monotone_convergence_to_analytic"), "analytic.dirichlet.monotone") is not exp_dir_mono:
        raise ValueError("STAGE5_DIRICHLET_MONOTONE_FLAG_MISMATCH")
    exp_dir_ok = dir_recomp_errs[2] < analytic_tol
    if _require_bool(dir_blk.get("within_analytic_tol"), "analytic.dirichlet.within_analytic_tol") is not exp_dir_ok:
        raise ValueError("STAGE5_ANALYTIC_DIRICHLET_LOCAL_FLAG_MISMATCH")
    if vc["analytic_dirichlet_passed"] is not exp_dir_ok:
        raise ValueError("STAGE5_ANALYTIC_DIRICHLET_FLAG_MISMATCH")

    for blk_k, flag_k, exp_top_ad, exp_biot in (
        ("robin_10um_fibrin_uniform_slab_H120um", "analytic_robin_passed", False, 3.0),
        ("unilateral_top_adiabatic_uniform_slab_H120um", "analytic_adiabatic_passed", True, None),
        (
            "unilateral_top_adiabatic_robin_10um_fibrin_uniform_slab_H120um",
            "analytic_adiabatic_robin_passed",
            True,
            6.0,
        ),
    ):
        blk = _require_mapping(analytic[blk_k], f"analytic.{blk_k}")
        ex = _require_mapping(blk.get("exact_analytic"), f"analytic.{blk_k}.exact_analytic")
        t50_an = _require_positive_num(ex.get("t50_analytic_min"), f"analytic.{blk_k}.t50_analytic_min")
        t90_an = _require_positive_num(ex.get("t90_analytic_min"), f"analytic.{blk_k}.t90_analytic_min")
        if t90_an <= t50_an:
            raise ValueError(f"STAGE5_ANALYTIC_T90_NOT_GT_T50 ({blk_k})")
        an_mean = _require_positive_num(ex.get("mean_transit_analytic_min"), f"analytic.{blk_k}.mean_transit")
        an_hold = _require_positive_num(ex.get("diffusive_holdup_min"), f"analytic.{blk_k}.holdup")
        _require_close(
            an_mean,
            (t50_intrinsic_consumed / math.log(2.0)) + an_hold,
            2e-6,
            f"analytic.{blk_k}.mean_transit_vs_holdup",
        )
        if _require_finite_num(ex.get("flux_at_0min"), f"analytic.{blk_k}.flux_at_0min") != 1.0:
            raise ValueError(f"STAGE5_ANALYTIC_FLUX0_MISMATCH ({blk_k})")
        if _require_bool(ex.get("top_adiabatic"), f"analytic.{blk_k}.top_adiabatic") is not exp_top_ad:
            raise ValueError(f"STAGE5_ANALYTIC_TOP_ADIABATIC_MISMATCH ({blk_k})")
        if exp_biot is None:
            if ex.get("biot_number") is not None:
                raise ValueError(f"STAGE5_ANALYTIC_BIOT_MUST_BE_NULL ({blk_k})")
        else:
            _require_close(
                _require_positive_num(ex.get("biot_number"), f"analytic.{blk_k}.biot_number"),
                exp_biot,
                1e-6,
                f"analytic.{blk_k}.biot_number",
            )
        fvm_48 = _require_positive_num(blk.get("fvm_nz48_t50_min"), f"analytic.{blk_k}.fvm_nz48_t50_min")
        stored_err = _require_finite_num(blk.get("abs_error_vs_analytic_min"), f"analytic.{blk_k}.abs_error_vs_analytic_min")
        recomp_err = abs(fvm_48 - t50_an)
        _require_close(stored_err, round(recomp_err, 6), diff_round_tol, f"analytic.{blk_k}.abs_error_vs_analytic_min")
        exp_ok = recomp_err < analytic_tol
        if _require_bool(blk.get("within_analytic_tol"), f"analytic.{blk_k}.within_analytic_tol") is not exp_ok:
            raise ValueError(f"STAGE5_ANALYTIC_LOCAL_FLAG_MISMATCH:{blk_k}")
        if vc[flag_k] is not exp_ok:
            raise ValueError(f"STAGE5_ANALYTIC_FLAG_MISMATCH:{flag_k}")

    fast_blk = _require_mapping(analytic["reaction_limited_fast_diffusion_asymptote_1000xD"], "analytic.fast_diffusion")
    fast_ex = _require_positive_num(fast_blk.get("exact_asymptote_t50_min"), "analytic.fast_diffusion.exact_asymptote_t50_min")
    _require_close(fast_ex, t50_intrinsic_consumed, 1e-9, "analytic.fast_diffusion.vs_t50_intrinsic")
    fast_fvm = _require_positive_num(fast_blk.get("fvm_t50_min"), "analytic.fast_diffusion.fvm_t50_min")
    fast_stored_err = _require_finite_num(fast_blk.get("abs_error_min"), "analytic.fast_diffusion.abs_error_min")
    fast_recomp_err = abs(fast_fvm - fast_ex)
    _require_close(fast_stored_err, round(fast_recomp_err, 6), diff_round_tol, "analytic.fast_diffusion.abs_error_min")
    exp_fast_ok = fast_recomp_err < analytic_tol
    if _require_bool(fast_blk.get("within_analytic_tol"), "analytic.fast_diffusion.within_analytic_tol") is not exp_fast_ok:
        raise ValueError("STAGE5_FAST_DIFFUSION_LOCAL_FLAG_MISMATCH")
    if vc["analytic_reaction_limited_fast_diffusion_passed"] is not exp_fast_ok:
        raise ValueError("STAGE5_FAST_DIFFUSION_FLAG_MISMATCH")

    # -------------------------------------------------------------------------
    # C. heterogeneous_3d_direct_crosscheck (symmetric + asymmetric bilayer)
    # -------------------------------------------------------------------------
    het = _require_mapping(stage5_doc.get("heterogeneous_3d_direct_crosscheck"), "heterogeneous_3d_direct_crosscheck")
    asym = _require_mapping(
        het.get("asymmetric_bilayer_adiabatic_robin_crosscheck"),
        "heterogeneous_3d_direct_crosscheck.asymmetric_bilayer_adiabatic_robin_crosscheck",
    )

    def _validate_het_block(
        blk: Mapping[str, Any],
        label: str,
        *,
        exp_bilayer: bool,
        exp_top_ad: bool,
    ) -> Tuple[float, Optional[float], Optional[float]]:
        fvm_v = _require_positive_num(blk.get("openislet_fvm_t50_min"), f"{label}.openislet_fvm_t50_min")
        ind3 = _require_mapping(blk.get("independent_direct_3d"), f"{label}.independent_direct_3d")
        if _require_bool(ind3.get("bilayer"), f"{label}.bilayer") is not exp_bilayer:
            raise ValueError(f"STAGE5_HET3D_BILAYER_MISMATCH ({label})")
        if _require_bool(ind3.get("top_adiabatic"), f"{label}.top_adiabatic") is not exp_top_ad:
            raise ValueError(f"STAGE5_HET3D_TOP_ADIABATIC_MISMATCH ({label})")
        if ind3.get("grid") != [8, 8, 12]:
            raise ValueError(f"STAGE5_HET3D_GRID_MISMATCH ({label}): {ind3.get('grid')!r}")
        _require_positive_num(ind3.get("d_islet_cm2_s"), f"{label}.d_islet")
        _require_positive_num(ind3.get("d_matrix_cm2_s"), f"{label}.d_matrix")
        _require_finite_num(ind3.get("fibrin_um"), f"{label}.fibrin_um")
        _require_positive_num(ind3.get("mean_transit_3d_spectral_min"), f"{label}.mean_transit")
        _require_finite_num(ind3.get("tail_s15_pct"), f"{label}.tail_s15_pct")
        row_indep_ss_mbes.append(_require_finite_num(ind3.get("ss_rel_mass_balance_error"), f"{label}.ss_mbe"))

        spec_t50 = _require_positive_num(ind3.get("t50_independent_direct_3d_min"), f"{label}.spec_t50")
        spec_t90 = _require_positive_num(ind3.get("t90_independent_direct_3d_min"), f"{label}.spec_t90")
        if spec_t90 <= spec_t50:
            raise ValueError(f"STAGE5_HET3D_SPEC_T90_NOT_GT_T50 ({label})")
        bdf2_t50 = _require_opt_positive_num(ind3.get("t50_independent_3d_bdf2_min"), f"{label}.bdf2_t50")
        bdf2_t90 = _require_opt_positive_num(ind3.get("t90_independent_3d_bdf2_min"), f"{label}.bdf2_t90")

        recomp_spec_diff = abs(fvm_v - spec_t50)
        _require_close(
            _require_finite_num(blk.get("t50_abs_diff_min"), f"{label}.t50_abs_diff_min"),
            round(recomp_spec_diff, 6),
            diff_round_tol,
            f"{label}.t50_abs_diff_min",
        )
        if bdf2_t50 is not None:
            recomp_bdf2_t50_diff: Optional[float] = abs(fvm_v - bdf2_t50)
            _require_close(
                _require_finite_num(blk.get("bdf2_t50_abs_diff_min"), f"{label}.bdf2_t50_abs_diff_min"),
                round(recomp_bdf2_t50_diff, 6),
                diff_round_tol,
                f"{label}.bdf2_t50_abs_diff_min",
            )
        else:
            recomp_bdf2_t50_diff = None
            if blk.get("bdf2_t50_abs_diff_min") is not None:
                raise ValueError(f"STAGE5_HET3D_NON_NULL_BDF2_T50_DIFF ({label})")
        if bdf2_t90 is not None:
            recomp_bdf2_t90_diff: Optional[float] = abs(spec_t90 - bdf2_t90)
            _require_close(
                _require_finite_num(blk.get("bdf2_t90_abs_diff_min"), f"{label}.bdf2_t90_abs_diff_min"),
                round(recomp_bdf2_t90_diff, 6),
                diff_round_tol,
                f"{label}.bdf2_t90_abs_diff_min",
            )
        else:
            recomp_bdf2_t90_diff = None
            if blk.get("bdf2_t90_abs_diff_min") is not None:
                raise ValueError(f"STAGE5_HET3D_NON_NULL_BDF2_T90_DIFF ({label})")

        exp_within = bool(
            recomp_spec_diff < solver_tol
            and recomp_bdf2_t50_diff is not None
            and recomp_bdf2_t50_diff < solver_tol
            and recomp_bdf2_t90_diff is not None
            and recomp_bdf2_t90_diff < solver_tol
        )
        if _require_bool(blk.get("within_solver_tol"), f"{label}.within_solver_tol") is not exp_within:
            raise ValueError(f"STAGE5_HET3D_WITHIN_TOL_FLAG_MISMATCH ({label})")
        return recomp_spec_diff, recomp_bdf2_t50_diff, recomp_bdf2_t90_diff

    sym_spec_diff, sym_bdf2_t50_diff, sym_bdf2_t90_diff = _validate_het_block(
        het, "het_3d.symmetric", exp_bilayer=False, exp_top_ad=False
    )
    asym_spec_diff, asym_bdf2_t50_diff, asym_bdf2_t90_diff = _validate_het_block(
        asym, "het_3d.asymmetric", exp_bilayer=True, exp_top_ad=True
    )

    for cq_k, exp_opt in (
        ("heterogeneous_3d_t50_abs_diff_min", sym_spec_diff),
        ("heterogeneous_3d_bdf2_t50_abs_diff_min", sym_bdf2_t50_diff),
        ("heterogeneous_3d_bdf2_t90_abs_diff_min", sym_bdf2_t90_diff),
        ("heterogeneous_3d_asymmetric_bilayer_t50_abs_diff_min", asym_spec_diff),
        ("heterogeneous_3d_asymmetric_bilayer_bdf2_t50_abs_diff_min", asym_bdf2_t50_diff),
        ("heterogeneous_3d_asymmetric_bilayer_bdf2_t90_abs_diff_min", asym_bdf2_t90_diff),
    ):
        if exp_opt is None:
            if cq.get(cq_k) is not None:
                raise ValueError(f"STAGE5_CQ_EXPECTED_NULL ({cq_k})")
        else:
            _require_close(_require_finite_num(cq.get(cq_k), f"cq.{cq_k}"), round(exp_opt, 6), diff_round_tol, f"cq.{cq_k}")

    exp_het_spec = bool(sym_spec_diff < solver_tol and asym_spec_diff < solver_tol)
    exp_het_bdf2 = bool(
        sym_bdf2_t50_diff is not None
        and sym_bdf2_t50_diff < solver_tol
        and sym_bdf2_t90_diff is not None
        and sym_bdf2_t90_diff < solver_tol
        and asym_bdf2_t50_diff is not None
        and asym_bdf2_t50_diff < solver_tol
        and asym_bdf2_t90_diff is not None
        and asym_bdf2_t90_diff < solver_tol
    )
    if vc["het_3d_spectral_agreement_passed"] is not exp_het_spec:
        raise ValueError("STAGE5_HET3D_SPECTRAL_FLAG_MISMATCH")
    if vc["het_3d_bdf2_agreement_passed"] is not exp_het_bdf2:
        raise ValueError("STAGE5_HET3D_BDF2_FLAG_MISMATCH")

    # -------------------------------------------------------------------------
    # D. dimensional_and_conservation_verification
    # -------------------------------------------------------------------------
    dim = _require_mapping(
        stage5_doc.get("dimensional_and_conservation_verification"), "dimensional_and_conservation_verification"
    )
    buck = _require_mapping(
        dim.get("buckingham_pi_length_diffusivity_invariance"), "dimensional.buckingham_pi_length_diffusivity_invariance"
    )
    buck_fvm_base = _require_positive_num(buck.get("fvm_t50_base_min"), "buck.fvm_t50_base_min")
    buck_fvm_2x = _require_positive_num(buck.get("fvm_t50_2xL_4xD_min"), "buck.fvm_t50_2xL_4xD_min")
    buck_fvm_diff_recomp = abs(buck_fvm_2x - buck_fvm_base)
    _require_close(
        _require_finite_num(buck.get("fvm_t50_abs_diff_min"), "buck.fvm_t50_abs_diff_min"),
        round(buck_fvm_diff_recomp, 6),
        diff_round_tol,
        "buck.fvm_t50_abs_diff_min",
    )
    buck_spec_t90_base = _require_positive_num(buck.get("spectral_t90_base_min"), "buck.spectral_t90_base_min")
    buck_spec_t90_2x = _require_positive_num(buck.get("spectral_t90_2xL_4xD_min"), "buck.spectral_t90_2xL_4xD_min")
    buck_spec_diff_recomp = abs(buck_spec_t90_2x - buck_spec_t90_base)
    _require_close(
        _require_finite_num(buck.get("spectral_t90_abs_diff_min"), "buck.spectral_t90_abs_diff_min"),
        round(buck_spec_diff_recomp, 6),
        diff_round_tol,
        "buck.spectral_t90_abs_diff_min",
    )
    exp_dim_passed = bool(buck_fvm_diff_recomp < buckingham_fvm_tol and buck_spec_diff_recomp < buckingham_spec_tol)
    if _require_bool(buck.get("passed"), "buck.passed") is not exp_dim_passed:
        raise ValueError("STAGE5_BUCKINGHAM_LOCAL_FLAG_MISMATCH")
    if vc["dimensional_invariance_passed"] is not exp_dim_passed:
        raise ValueError("STAGE5_DIMENSIONAL_INVARIANCE_FLAG_MISMATCH")

    tscl = _require_mapping(dim.get("time_scale_scaling_law"), "dimensional.time_scale_scaling_law")
    tscl_fvm_base = _require_positive_num(tscl.get("fvm_t50_base_min"), "time_scale.fvm_t50_base_min")
    _require_close(tscl_fvm_base, buck_fvm_base, 1e-9, "time_scale.fvm_t50_base_vs_buckingham")
    tscl_exp_half = _require_positive_num(tscl.get("fvm_t50_expected_half_min"), "time_scale.fvm_t50_expected_half_min")
    _require_close(tscl_exp_half, round(0.5 * tscl_fvm_base, 6), diff_round_tol, "time_scale.fvm_t50_expected_half_min")
    tscl_obs_half = _require_positive_num(tscl.get("fvm_t50_observed_half_min"), "time_scale.fvm_t50_observed_half_min")
    tscl_fvm_err_recomp = abs(tscl_obs_half - 0.5 * tscl_fvm_base)
    _require_close(
        _require_finite_num(tscl.get("fvm_t50_abs_diff_min"), "time_scale.fvm_t50_abs_diff_min"),
        round(tscl_fvm_err_recomp, 6),
        diff_round_tol,
        "time_scale.fvm_t50_abs_diff_min",
    )
    tscl_spec_t50_base = _require_positive_num(tscl.get("spectral_t50_base_min"), "time_scale.spectral_t50_base_min")
    tscl_spec_t50_half = _require_positive_num(
        tscl.get("spectral_t50_observed_half_min"), "time_scale.spectral_t50_observed_half_min"
    )
    tscl_spec_t50_err = abs(tscl_spec_t50_half - 0.5 * tscl_spec_t50_base)
    _require_close(
        _require_finite_num(tscl.get("spectral_t50_abs_diff_min"), "time_scale.spectral_t50_abs_diff_min"),
        round(tscl_spec_t50_err, 6),
        diff_round_tol,
        "time_scale.spectral_t50_abs_diff_min",
    )
    tscl_spec_t90_base = _require_positive_num(tscl.get("spectral_t90_base_min"), "time_scale.spectral_t90_base_min")
    _require_close(tscl_spec_t90_base, buck_spec_t90_base, 1e-9, "time_scale.spectral_t90_base_vs_buckingham")
    tscl_spec_t90_half = _require_positive_num(
        tscl.get("spectral_t90_observed_half_min"), "time_scale.spectral_t90_observed_half_min"
    )
    tscl_spec_t90_err = abs(tscl_spec_t90_half - 0.5 * tscl_spec_t90_base)
    _require_close(
        _require_finite_num(tscl.get("spectral_t90_abs_diff_min"), "time_scale.spectral_t90_abs_diff_min"),
        round(tscl_spec_t90_err, 6),
        diff_round_tol,
        "time_scale.spectral_t90_abs_diff_min",
    )
    exp_time_passed = bool(
        tscl_fvm_err_recomp < time_scale_fvm_tol
        and tscl_spec_t50_err < time_scale_spec_tol
        and tscl_spec_t90_err < time_scale_spec_tol
    )
    if _require_bool(tscl.get("passed"), "time_scale.passed") is not exp_time_passed:
        raise ValueError("STAGE5_TIME_SCALE_LOCAL_FLAG_MISMATCH")
    if vc["time_scale_scaling_passed"] is not exp_time_passed:
        raise ValueError("STAGE5_TIME_SCALE_FLAG_MISMATCH")

    cons = _require_mapping(dim.get("mass_and_flux_conservation"), "dimensional.mass_and_flux_conservation")
    recomp_oi_ss = max(row_oi_ss)
    recomp_oi_step = max(row_oi_step)
    recomp_oi_cum = max(row_oi_cum)
    recomp_bdf2_step = max(row_bdf2_step)
    recomp_bdf2_cum = max(row_bdf2_cum)
    recomp_holdup = max(row_holdup_errs)
    for cons_k, exp_max in (
        ("max_openislet_ss_rel_mbe", recomp_oi_ss),
        ("max_openislet_step_rel_mbe", recomp_oi_step),
        ("max_openislet_cum_rel_mbe", recomp_oi_cum),
        ("max_independent_bdf2_step_rel_mbe", recomp_bdf2_step),
        ("max_independent_bdf2_cum_rel_mbe", recomp_bdf2_cum),
        ("max_holdup_identity_abs_error_min", recomp_holdup),
    ):
        stored_m = _require_finite_num(cons.get(cons_k), f"conservation.{cons_k}")
        _require_close(stored_m, exp_max, 1e-15, f"conservation.{cons_k}")
    exp_cons_passed = bool(
        recomp_oi_ss < conservation_tol
        and recomp_oi_step < conservation_tol
        and recomp_oi_cum < conservation_tol
        and recomp_bdf2_step < conservation_tol
        and recomp_bdf2_cum < conservation_tol
        and recomp_holdup < holdup_tol
    )
    if _require_bool(cons.get("all_conservation_bounds_passed"), "conservation.all_passed") is not exp_cons_passed:
        raise ValueError("STAGE5_CONSERVATION_LOCAL_FLAG_MISMATCH")
    if exp_cons_passed and max(row_indep_ss_mbes) >= conservation_tol:
        raise ValueError(
            f"STAGE5_INDEPENDENT_SS_MBE_EXCEEDS_CONSERVATION_TOL: max={max(row_indep_ss_mbes):.3e} >= {conservation_tol:.3e}"
        )
    if vc["mass_flux_conservation_passed"] is not exp_cons_passed:
        raise ValueError("STAGE5_CONSERVATION_FLAG_MISMATCH")

    # -------------------------------------------------------------------------
    # E. mesh_and_timestep_convergence_study (exact 3 meshes + 4 dt steps)
    # -------------------------------------------------------------------------
    conv = _require_mapping(stage5_doc.get("mesh_and_timestep_convergence_study"), "mesh_and_timestep_convergence_study")
    if conv.get("case") != "tier1_bilayer_1200IEQ_H120_10um_max_admitted":
        raise ValueError(f"STAGE5_CONVERGENCE_CASE_MISMATCH: {conv.get('case')!r}")
    _require_close(
        _require_positive_num(conv.get("uniform_spatial_refinement_ratio"), "convergence.ratio"),
        1.5,
        1e-9,
        "convergence.uniform_spatial_refinement_ratio",
    )
    sp_meshes = conv.get("spatial_meshes")
    if not isinstance(sp_meshes, list) or len(sp_meshes) != len(REQUIRED_SPATIAL_MESH_GRIDS):
        raise ValueError("STAGE5_SPATIAL_MESHES_LENGTH_MISMATCH")
    sp_grids: List[Tuple[int, int, int]] = []
    sp_t50s: List[float] = []
    sp_t90s: List[float] = []
    for m_idx, m_row in enumerate(sp_meshes):
        mm = _require_mapping(m_row, f"spatial_meshes[{m_idx}]")
        grid = mm.get("grid")
        if not isinstance(grid, list) or len(grid) != 3 or not all(type(x) is int for x in grid):
            raise ValueError(f"STAGE5_SPATIAL_INVALID_GRID at index {m_idx}: {grid!r}")
        sp_grids.append((grid[0], grid[1], grid[2]))
        fvm_m = _require_positive_num(mm.get("fvm_t50_min"), f"spatial_meshes[{m_idx}].fvm_t50_min")
        st50 = _require_positive_num(mm.get("spectral_t50_min"), f"spatial_meshes[{m_idx}].spectral_t50_min")
        m_diff = _require_finite_num(
            mm.get("fvm_vs_spectral_t50_abs_diff_min"), f"spatial_meshes[{m_idx}].fvm_vs_spectral_t50_abs_diff_min"
        )
        _require_close(m_diff, round(abs(fvm_m - st50), 6), diff_round_tol, f"spatial_meshes[{m_idx}].fvm_vs_spectral_t50_abs_diff_min")
        st90 = _require_positive_num(mm.get("spectral_t90_min"), f"spatial_meshes[{m_idx}].spectral_t90_min")
        if st90 <= st50:
            raise ValueError(f"STAGE5_SPATIAL_T90_NOT_GT_T50 at index {m_idx}")
        _require_positive_num(mm.get("mean_transit_min"), f"spatial_meshes[{m_idx}].mean_transit_min")
        _require_finite_num(mm.get("tail_s15_pct"), f"spatial_meshes[{m_idx}].tail_s15_pct")
        sp_t50s.append(st50)
        sp_t90s.append(st90)
    if tuple(sp_grids) != REQUIRED_SPATIAL_MESH_GRIDS:
        raise ValueError(f"STAGE5_SPATIAL_GRIDS_MISMATCH: {sp_grids!r} != {list(REQUIRED_SPATIAL_MESH_GRIDS)!r}")

    # Cross-check nominal [18, 18, 24] spatial mesh row against valid_domain[tier1_bilayer_1200IEQ_H120_10um_max_admitted]
    mid_mesh = sp_meshes[1]
    t1_spec = t1_row["independent_reference"]["spectral_exact_in_time"]
    _require_close(float(mid_mesh["fvm_t50_min"]), float(t1_row["openislet_3d_fvm"]["t50_3d_fvm_min"]), 1e-9, "mid_mesh.fvm_t50")
    _require_close(float(mid_mesh["spectral_t50_min"]), float(t1_spec["t50_min"]), 1e-9, "mid_mesh.spectral_t50")
    _require_close(float(mid_mesh["spectral_t90_min"]), float(t1_spec["t90_min"]), 1e-9, "mid_mesh.spectral_t90")
    _require_close(float(mid_mesh["mean_transit_min"]), float(t1_spec["mean_transit_min"]), 1e-9, "mid_mesh.mean_transit")
    _require_close(float(mid_mesh["tail_s15_pct"]), float(t1_spec["tail_s15_pct"]), 1e-9, "mid_mesh.tail_s15_pct")

    _require_close(
        _require_finite_num(conv.get("spatial_t50_spread_min"), "conv.spatial_t50_spread_min"),
        round(max(sp_t50s) - min(sp_t50s), 6),
        diff_round_tol,
        "conv.spatial_t50_spread_min",
    )
    _require_close(
        _require_finite_num(conv.get("spatial_t90_spread_min"), "conv.spatial_t90_spread_min"),
        round(max(sp_t90s) - min(sp_t90s), 6),
        diff_round_tol,
        "conv.spatial_t90_spread_min",
    )

    dt_rows = conv.get("temporal_bdf2_dt_convergence")
    if not isinstance(dt_rows, list) or len(dt_rows) != len(REQUIRED_TEMPORAL_DT_STEPS):
        raise ValueError("STAGE5_DT_CONVERGENCE_LENGTH_MISMATCH")
    ref_dt0_t50 = float(mid_mesh["spectral_t50_min"])
    ref_dt0_t90 = float(mid_mesh["spectral_t90_min"])
    dt_vals: List[float] = []
    dt_t50_errs_recomp: List[float] = []
    dt_t90_errs_recomp: List[float] = []
    all_dt_bdf2_finite = True

    for d_idx, dt_row in enumerate(dt_rows):
        dm = _require_mapping(dt_row, f"dt_convergence[{d_idx}]")
        dt_s = _require_positive_num(dm.get("dt_s"), f"dt_convergence[{d_idx}].dt_s")
        dt_vals.append(dt_s)
        b_t50 = _require_opt_positive_num(dm.get("bdf2_t50_min"), f"dt_convergence[{d_idx}].bdf2_t50_min")
        b_t90 = _require_opt_positive_num(dm.get("bdf2_t90_min"), f"dt_convergence[{d_idx}].bdf2_t90_min")
        if b_t50 is not None and b_t90 is not None:
            recomp_e50 = round(abs(b_t50 - ref_dt0_t50), 6)
            recomp_e90 = round(abs(b_t90 - ref_dt0_t90), 6)
            _require_close(
                _require_finite_num(dm.get("abs_err_t50_vs_exact_dt0_min"), f"dt_convergence[{d_idx}].err_t50"),
                recomp_e50,
                diff_round_tol,
                f"dt_convergence[{d_idx}].abs_err_t50_vs_exact_dt0_min",
            )
            _require_close(
                _require_finite_num(dm.get("abs_err_t90_vs_exact_dt0_min"), f"dt_convergence[{d_idx}].err_t90"),
                recomp_e90,
                diff_round_tol,
                f"dt_convergence[{d_idx}].abs_err_t90_vs_exact_dt0_min",
            )
            dt_t50_errs_recomp.append(recomp_e50)
            dt_t90_errs_recomp.append(recomp_e90)
            if abs(dt_s - 2.0) < 1e-9:
                t1_bdf2 = t1_row["independent_reference"]["bdf2_direct_thomas"]
                if t1_bdf2.get("t50_min") is None or t1_bdf2.get("t90_min") is None:
                    raise ValueError("STAGE5_DT2_VS_VALID_DOMAIN_BDF2_PRESENCE_MISMATCH")
                _require_close(b_t50, float(t1_bdf2["t50_min"]), 1e-9, "dt_convergence[dt=2].bdf2_t50_vs_valid_domain")
                _require_close(b_t90, float(t1_bdf2["t90_min"]), 1e-9, "dt_convergence[dt=2].bdf2_t90_vs_valid_domain")
        elif b_t50 is None and b_t90 is None:
            all_dt_bdf2_finite = False
            if dm.get("abs_err_t50_vs_exact_dt0_min") is not None or dm.get("abs_err_t90_vs_exact_dt0_min") is not None:
                raise ValueError(f"STAGE5_DT_NON_NULL_ERR_WHEN_CENSORED at index {d_idx}")
        else:
            raise ValueError(f"STAGE5_DT_PARTIAL_NULL_BDF2 at index {d_idx}")

    if tuple(dt_vals) != REQUIRED_TEMPORAL_DT_STEPS:
        raise ValueError(f"STAGE5_DT_STEPS_MISMATCH: {dt_vals!r} != {list(REQUIRED_TEMPORAL_DT_STEPS)!r}")

    dt_interp_floor = 1e-5
    exp_dt_conv = bool(
        all_dt_bdf2_finite
        and len(dt_t50_errs_recomp) == len(REQUIRED_TEMPORAL_DT_STEPS)
        and all(e < solver_tol for e in dt_t50_errs_recomp)
        and all(e < solver_tol for e in dt_t90_errs_recomp)
        and dt_t50_errs_recomp[-1] < dt_t50_errs_recomp[0]
        and dt_t90_errs_recomp[-1] < dt_t90_errs_recomp[0]
        and all(
            dt_t50_errs_recomp[i + 1] <= dt_t50_errs_recomp[i] + dt_interp_floor
            for i in range(len(dt_t50_errs_recomp) - 1)
        )
        and all(
            dt_t90_errs_recomp[i + 1] <= dt_t90_errs_recomp[i] + dt_interp_floor
            for i in range(len(dt_t90_errs_recomp) - 1)
        )
        and dt_t50_errs_recomp[-1] < dt_finest_tol
        and dt_t90_errs_recomp[-1] < dt_finest_tol
    )
    if vc["dt_convergence_bdf2_passed"] is not exp_dt_conv:
        raise ValueError("STAGE5_DT_CONVERGENCE_FLAG_MISMATCH")

    # -------------------------------------------------------------------------
    # F. bpr15_equal_half_time_counterexample (exact 3 curves, shared t50, nadirs)
    # -------------------------------------------------------------------------
    bpr = _require_mapping(stage5_doc.get("bpr15_equal_half_time_counterexample"), "bpr15_equal_half_time_counterexample")
    bpr_ind = _require_mapping(bpr.get("independent_reproduction"), "bpr15.independent_reproduction")
    bpr_curves = bpr_ind.get("curves")
    bpr_cc = bpr.get("cross_check_vs_openislet_layer4")
    if not isinstance(bpr_curves, list) or len(bpr_curves) != len(REQUIRED_BPR15_CURVE_IDS):
        raise ValueError("STAGE5_BPR15_CURVES_LENGTH_MISMATCH")
    if not isinstance(bpr_cc, list) or len(bpr_cc) != len(REQUIRED_BPR15_CURVE_IDS):
        raise ValueError("STAGE5_BPR15_CROSSCHECK_LENGTH_MISMATCH")

    shared_t50 = _require_positive_num(bpr_ind.get("shared_t50_min"), "bpr15.shared_t50_min")
    _require_close(
        _require_positive_num(bpr_ind.get("nadir_threshold_mM"), "bpr15.nadir_threshold_mM"),
        bpr15_nadir_min,
        1e-12,
        "bpr15.nadir_threshold_mM",
    )
    _require_close(
        _require_positive_num(cf.get("bpr15_shared_t50_min"), "consumed_fields.bpr15_shared_t50_min"),
        shared_t50,
        1e-9,
        "consumed_fields.bpr15_shared_t50_min",
    )

    ind_curves_by_id: Dict[str, Mapping[str, Any]] = {}
    ind_curve_ids: List[str] = []
    ind_t50s: List[float] = []
    ind_t90s: List[float] = []
    ind_passes: List[bool] = []
    for c_idx, crow in enumerate(bpr_curves):
        cm = _require_mapping(crow, f"bpr15.curves[{c_idx}]")
        cid = cm.get("curve_id")
        if not isinstance(cid, str) or cid in ind_curves_by_id:
            raise ValueError(f"STAGE5_BPR15_INVALID_OR_DUP_CURVE_ID: {cid!r}")
        ind_curve_ids.append(cid)
        ind_curves_by_id[cid] = cm

        ct50 = _require_positive_num(cm.get("t50_min"), f"bpr15.{cid}.t50_min")
        ct90 = _require_positive_num(cm.get("t90_min"), f"bpr15.{cid}.t90_min")
        if ct90 <= ct50:
            raise ValueError(f"STAGE5_BPR15_T90_NOT_GT_T50 ({cid})")
        _require_positive_num(cm.get("mean_transit_min"), f"bpr15.{cid}.mean_transit_min")
        _require_finite_num(cm.get("tail_s15_pct"), f"bpr15.{cid}.tail_s15_pct")
        n025 = _require_positive_num(cm.get("independent_rk4_nadir_dt0p25_mM"), f"bpr15.{cid}.nadir_025")
        n010 = _require_positive_num(cm.get("independent_rk4_nadir_dt0p10_mM"), f"bpr15.{cid}.nadir_010")
        rk4_diff = _require_finite_num(cm.get("rk4_step_convergence_diff_mM"), f"bpr15.{cid}.rk4_diff")
        _require_close(rk4_diff, abs(n025 - n010), diff_round_tol, f"bpr15.{cid}.rk4_step_convergence_diff_mM")
        c_pass = _require_bool(cm.get("passes_nadir_screen"), f"bpr15.{cid}.passes_nadir_screen")
        if c_pass is not (n010 >= bpr15_nadir_min):
            raise ValueError(f"STAGE5_BPR15_PASSES_SCREEN_MISMATCH ({cid})")
        _require_close(ct50, shared_t50, 1e-5, f"bpr15.{cid}.t50_vs_shared")
        kin_adj = _require_mapping(
            cm.get("checks_schema_kinetic_adjudication"), f"bpr15.{cid}.checks_schema_kinetic_adjudication"
        )
        ka_t50 = _require_positive_num(kin_adj.get("t50_min"), f"bpr15.{cid}.kin_adj.t50_min")
        ka_t90 = _require_positive_num(kin_adj.get("t90_min"), f"bpr15.{cid}.kin_adj.t90_min")
        ka_lb = _require_positive_num(
            kin_adj.get("observed_lower_bound_transit_min"), f"bpr15.{cid}.kin_adj.observed_lower_bound_transit_min"
        )
        ka_t50_iv = kin_adj.get("t50_monotone_interval_min")
        ka_t90_iv = kin_adj.get("t90_monotone_interval_min")
        if (
            not isinstance(ka_t50_iv, list)
            or len(ka_t50_iv) != 2
            or not isinstance(ka_t90_iv, list)
            or len(ka_t90_iv) != 2
        ):
            raise ValueError(f"STAGE5_BPR15_KIN_ADJ_MISSING_MONOTONE_INTERVALS ({cid})")
        ka_t50_lo = _require_positive_num(ka_t50_iv[0], f"bpr15.{cid}.kin_adj.t50_lo")
        ka_t50_hi = _require_positive_num(ka_t50_iv[1], f"bpr15.{cid}.kin_adj.t50_hi")
        ka_t90_lo = _require_positive_num(ka_t90_iv[0], f"bpr15.{cid}.kin_adj.t90_lo")
        ka_t90_hi = _require_positive_num(ka_t90_iv[1], f"bpr15.{cid}.kin_adj.t90_hi")
        if not (ka_t50_lo <= ka_t50 <= ka_t50_hi) or not (ka_t90_lo <= ka_t90 <= ka_t90_hi):
            raise ValueError(f"STAGE5_BPR15_KIN_ADJ_INTERVAL_ORDER_INVALID ({cid})")
        if ka_t90 <= ka_t50:
            raise ValueError(f"STAGE5_BPR15_KIN_ADJ_T90_NOT_GT_T50 ({cid})")
        _require_close(ka_t50, ct50, 0.005, f"bpr15.{cid}.kin_adj.t50_vs_curve")
        _require_close(ka_t90, ct90, 0.005, f"bpr15.{cid}.kin_adj.t90_vs_curve")
        if kin_adj.get("mean_transit_min") is not None:
            raise ValueError(f"STAGE5_BPR15_KIN_ADJ_EXPECTED_NULL_MEAN ({cid})")
        ka_exact = _require_mapping(
            kin_adj.get("exact_rational_endpoints"), f"bpr15.{cid}.kin_adj.exact_rational_endpoints"
        )
        k_t50_lo = _parse_exact_rational(ka_exact.get("t50_lo"), f"bpr15.{cid}.kin_adj.exact.t50_lo")
        k_t50_ub = _parse_exact_rational(ka_exact.get("t50_ub"), f"bpr15.{cid}.kin_adj.exact.t50_ub")
        k_t90_lo = _parse_exact_rational(ka_exact.get("t90_lo"), f"bpr15.{cid}.kin_adj.exact.t90_lo")
        k_t90_ub = _parse_exact_rational(ka_exact.get("t90_ub"), f"bpr15.{cid}.kin_adj.exact.t90_ub")
        k_area_lb = _parse_exact_rational(ka_exact.get("area_lb"), f"bpr15.{cid}.kin_adj.exact.area_lb")
        k_area_ub = _parse_exact_rational(ka_exact.get("area_ub_obs"), f"bpr15.{cid}.kin_adj.exact.area_ub_obs")
        if (
            k_t50_lo is None
            or k_t50_ub is None
            or k_t90_lo is None
            or k_t90_ub is None
            or k_area_lb is None
            or k_area_ub is None
        ):
            raise ValueError(f"STAGE5_BPR15_KIN_ADJ_EXACT_ENDPOINT_NONE ({cid})")
        if not (k_t50_lo <= k_t50_ub) or not (k_t90_lo <= k_t90_ub) or not (k_area_lb < k_area_ub):
            raise ValueError(f"STAGE5_BPR15_KIN_ADJ_EXACT_ORDER_INVALID ({cid})")
        if ka_t50_iv != [round(float(k_t50_lo), 6), round(float(k_t50_ub), 6)]:
            raise ValueError(f"STAGE5_BPR15_KIN_ADJ_T50_VS_EXACT_MISMATCH ({cid})")
        if ka_t90_iv != [round(float(k_t90_lo), 6), round(float(k_t90_ub), 6)]:
            raise ValueError(f"STAGE5_BPR15_KIN_ADJ_T90_VS_EXACT_MISMATCH ({cid})")
        if ka_lb != round(float(k_area_lb), 6):
            raise ValueError(f"STAGE5_BPR15_KIN_ADJ_LB_VS_EXACT_MISMATCH ({cid})")
        exp_ka_verdict = _recompute_monotone_trace_verdict(
            exact_rational_endpoints=ka_exact,
            has_analytical_tail_bound=False,
            trapezoidal_est=None,
            dec134_t50_max=dec134_t50_max,
            dec134_t90_max=dec134_t90_max,
            dec134_mean_max=dec134_mean_max,
        )
        if kin_adj.get("finding") != exp_ka_verdict["finding"]:
            raise ValueError(
                f"STAGE5_BPR15_KIN_ADJ_FINDING_MISMATCH ({cid}): stored={kin_adj.get('finding')!r} != "
                f"expected={exp_ka_verdict['finding']!r}"
            )
        if kin_adj.get("reason_code") != exp_ka_verdict["reason_code"]:
            raise ValueError(
                f"STAGE5_BPR15_KIN_ADJ_REASON_MISMATCH ({cid}): stored={kin_adj.get('reason_code')!r} != "
                f"expected={exp_ka_verdict['reason_code']!r}"
            )
        ind_t50s.append(ct50)
        ind_t90s.append(ct90)
        ind_passes.append(c_pass)

    if tuple(ind_curve_ids) != REQUIRED_BPR15_CURVE_IDS:
        raise ValueError(f"STAGE5_BPR15_CURVE_IDS_MISMATCH: {ind_curve_ids!r}")
    if (max(ind_t50s) - min(ind_t50s)) > 1e-5:
        raise ValueError("STAGE5_BPR15_SHARED_T50_SPREAD_EXCEEDED")
    t90_span = bpr_ind.get("t90_span_min")
    if not isinstance(t90_span, list) or len(t90_span) != 2:
        raise ValueError("STAGE5_BPR15_INVALID_T90_SPAN")
    _require_close(_require_positive_num(t90_span[0], "bpr15.t90_span[0]"), min(ind_t90s), 1e-9, "bpr15.t90_span[0]")
    _require_close(_require_positive_num(t90_span[1], "bpr15.t90_span[1]"), max(ind_t90s), 1e-9, "bpr15.t90_span[1]")
    exp_bpr_rev = bool(any(ind_passes) and any(not p for p in ind_passes))
    if _require_bool(bpr_ind.get("decisions_reverse_across_nadir_screen"), "bpr15.decisions_reverse") is not exp_bpr_rev:
        raise ValueError("STAGE5_BPR15_DECISIONS_REVERSE_LOCAL_MISMATCH")
    if vc["bpr15_equal_t50_counterexample_reproduced"] is not exp_bpr_rev:
        raise ValueError("STAGE5_BPR15_REPRO_FLAG_MISMATCH")

    cc_curve_ids: List[str] = []
    cc_nadir_diffs: List[float] = []
    for c_idx, cc_row in enumerate(bpr_cc):
        ccm = _require_mapping(cc_row, f"bpr15.cross_check[{c_idx}]")
        cid = ccm.get("curve_id")
        if not isinstance(cid, str) or cid not in ind_curves_by_id:
            raise ValueError(f"STAGE5_BPR15_CC_UNKNOWN_CURVE_ID: {cid!r}")
        cc_curve_ids.append(cid)
        ind_cm = ind_curves_by_id[cid]

        cc_ind_t50 = _require_positive_num(ccm.get("independent_t50_min"), f"bpr15.cc.{cid}.independent_t50_min")
        cc_oi_t50 = _require_positive_num(ccm.get("openislet_t50_min"), f"bpr15.cc.{cid}.openislet_t50_min")
        cc_ind_t90 = _require_positive_num(ccm.get("independent_t90_min"), f"bpr15.cc.{cid}.independent_t90_min")
        cc_oi_t90 = _require_positive_num(ccm.get("openislet_t90_min"), f"bpr15.cc.{cid}.openislet_t90_min")
        _require_close(cc_ind_t50, float(ind_cm["t50_min"]), 1e-9, f"bpr15.cc.{cid}.ind_t50_vs_repro")
        _require_close(cc_ind_t50, shared_t50, 1e-5, f"bpr15.cc.{cid}.ind_t50_vs_shared")
        _require_close(cc_oi_t50, shared_t50, 1e-5, f"bpr15.cc.{cid}.oi_t50_vs_shared")
        _require_close(cc_ind_t90, float(ind_cm["t90_min"]), 1e-9, f"bpr15.cc.{cid}.ind_t90_vs_repro")
        _require_close(cc_oi_t90, cc_ind_t90, 1e-4, f"bpr15.cc.{cid}.oi_t90_vs_ind")
        if cc_oi_t90 <= cc_oi_t50:
            raise ValueError(f"STAGE5_BPR15_CC_OI_T90_NOT_GT_T50 ({cid})")

        cc_oi_nadir = _require_positive_num(ccm.get("openislet_nadir_mM"), f"bpr15.cc.{cid}.openislet_nadir_mM")
        cc_ind_n025 = _require_positive_num(ccm.get("independent_nadir_dt0p25_mM"), f"bpr15.cc.{cid}.ind_nadir_025")
        cc_ind_n010 = _require_positive_num(ccm.get("independent_nadir_dt0p10_mM"), f"bpr15.cc.{cid}.ind_nadir_010")
        _require_close(cc_ind_n025, float(ind_cm["independent_rk4_nadir_dt0p25_mM"]), 1e-9, f"bpr15.cc.{cid}.n025_vs_repro")
        _require_close(cc_ind_n010, float(ind_cm["independent_rk4_nadir_dt0p10_mM"]), 1e-9, f"bpr15.cc.{cid}.n010_vs_repro")

        recomp_nadir_diff = round(abs(cc_oi_nadir - cc_ind_n025), 8)
        stored_nadir_diff = _require_finite_num(ccm.get("nadir_abs_diff_dt0p25_mM"), f"bpr15.cc.{cid}.nadir_abs_diff")
        _require_close(stored_nadir_diff, recomp_nadir_diff, diff_round_tol, f"bpr15.cc.{cid}.nadir_abs_diff")
        cc_nadir_diffs.append(recomp_nadir_diff)

        oi_p = _require_bool(ccm.get("openislet_passes_nadir_screen"), f"bpr15.cc.{cid}.openislet_passes_nadir_screen")
        ind_p = _require_bool(ccm.get("independent_passes_nadir_screen"), f"bpr15.cc.{cid}.independent_passes_nadir_screen")
        if oi_p is not (cc_oi_nadir >= bpr15_nadir_min):
            raise ValueError(f"STAGE5_BPR15_CC_OI_PASS_MISMATCH ({cid})")
        if ind_p is not bool(ind_cm["passes_nadir_screen"]):
            raise ValueError(f"STAGE5_BPR15_CC_IND_PASS_MISMATCH ({cid})")

    if tuple(cc_curve_ids) != REQUIRED_BPR15_CURVE_IDS:
        raise ValueError(f"STAGE5_BPR15_CC_CURVE_IDS_MISMATCH: {cc_curve_ids!r}")

    exp_max_nadir_diff = max(cc_nadir_diffs)
    _require_close(
        _require_finite_num(bpr.get("max_nadir_diff_at_dt0p25_mM"), "bpr15.max_nadir_diff_at_dt0p25_mM"),
        exp_max_nadir_diff,
        diff_round_tol,
        "bpr15.max_nadir_diff_at_dt0p25_mM",
    )
    exp_bpr_nadir_ok = exp_max_nadir_diff < bpr15_nadir_diff_tol
    if vc["bpr15_nadir_agreement_passed"] is not exp_bpr_nadir_ok:
        raise ValueError("STAGE5_BPR15_NADIR_FLAG_MISMATCH")

    cx_sum = _require_mapping(ep.get("counterexample_summary"), "ep.counterexample_summary")
    _require_close(_require_positive_num(cx_sum.get("shared_t50_min"), "ep.cx.shared_t50"), shared_t50, 1e-9, "ep.cx.shared_t50")
    _require_close(
        _require_positive_num(cx_sum.get("nadir_threshold_mM"), "ep.cx.nadir_threshold_mM"),
        bpr15_nadir_min,
        1e-12,
        "ep.cx.nadir_threshold_mM",
    )
    if cx_sum.get("t90_span_min") != t90_span:
        raise ValueError("STAGE5_EP_COUNTEREXAMPLE_T90_SPAN_MISMATCH")
    if _require_bool(cx_sum.get("decisions_reverse_across_nadir_screen"), "ep.cx.decisions_reverse") is not exp_bpr_rev:
        raise ValueError("STAGE5_EP_COUNTEREXAMPLE_REVERSAL_MISMATCH")

    # -------------------------------------------------------------------------
    # G. tracer_step_origin_anti_rebasing_check
    # -------------------------------------------------------------------------
    tr = _require_mapping(stage5_doc.get("tracer_step_origin_anti_rebasing_check"), "tracer_step_origin_anti_rebasing_check")
    tr_ok = _require_bool(tr.get("valid_origin_zero_accepted"), "tracer.valid_origin_zero_accepted")
    tr_rej = _require_bool(tr.get("late_first_observation_rejected_by_iip0070"), "tracer.late_rejected")
    tr_reb = _require_bool(tr.get("checks_schema_rebasing_applied"), "tracer.checks_schema_rebasing_applied")
    tr_hold_tok = tr.get("iip0070_late_origin_hold_token")
    tr_cs_code = tr.get("checks_schema_late_origin_reason_code")
    if tr_rej is not (tr_hold_tok == "HOLD_HARVEST1_TRACER_ORIGIN_MISSING_OR_CENSORED"):
        raise ValueError(f"STAGE5_TRACER_HOLD_TOKEN_MISMATCH: rejected={tr_rej}, token={tr_hold_tok!r}")
    if (not tr_reb) and tr_cs_code != "MISSING_TIME_ORIGIN_NO_REBASING_ALLOWED":
        raise ValueError(f"STAGE5_TRACER_REASON_CODE_MISMATCH: rebasing={tr_reb}, code={tr_cs_code!r}")
    exp_tr = bool(tr_ok and tr_rej and (not tr_reb))
    if vc["tracer_anti_rebasing_verified"] is not exp_tr:
        raise ValueError("STAGE5_TRACER_ANTI_REBASING_FLAG_MISMATCH")

    # -------------------------------------------------------------------------
    # H. diffusivity_pm20pct_sensitivity & openislet_solver_limitations_observed
    # -------------------------------------------------------------------------
    dsens = _require_mapping(stage5_doc.get("diffusivity_pm20pct_sensitivity"), "diffusivity_pm20pct_sensitivity")
    if set(dsens.keys()) != set(REQUIRED_DIFFUSIVITY_CASES):
        raise ValueError(f"STAGE5_DIFFUSIVITY_CASES_MISMATCH: {sorted(dsens.keys())!r}")
    r3p_crosses = False
    r3p_range: List[float] = []
    for dc_key in REQUIRED_DIFFUSIVITY_CASES:
        dc_blk = _require_mapping(dsens[dc_key], f"diffusivity.{dc_key}")
        _require_close(
            _require_positive_num(dc_blk.get("t50_screen_max_min"), f"diffusivity.{dc_key}.t50_screen_max_min"),
            t50_screen_max,
            1e-12,
            f"diffusivity.{dc_key}.t50_screen_max_min",
        )
        sws = dc_blk.get("sweeps")
        if not isinstance(sws, list) or len(sws) != len(REQUIRED_DIFFUSIVITY_MULTIPLIERS):
            raise ValueError(f"STAGE5_DIFFUSIVITY_SWEEPS_LENGTH_MISMATCH ({dc_key})")
        mults: List[float] = []
        sw_passes: List[bool] = []
        sw_t50s: List[float] = []
        sw_t90s: List[float] = []
        for s_idx, sw in enumerate(sws):
            swm = _require_mapping(sw, f"diffusivity.{dc_key}.sweeps[{s_idx}]")
            mult = _require_positive_num(swm.get("d_multiplier"), f"diffusivity.{dc_key}[{s_idx}].d_multiplier")
            sw_d_ins = _require_positive_num(swm.get("d_ins_cm2_s"), f"diffusivity.{dc_key}[{s_idx}].d_ins_cm2_s")
            _require_close(sw_d_ins, mult * d_ins_nominal_ep, 1e-13, f"diffusivity.{dc_key}[{s_idx}].d_ins_vs_mult")
            st50 = _require_positive_num(swm.get("t50_3d_fvm_min"), f"diffusivity.{dc_key}[{s_idx}].t50_3d_fvm_min")
            st90 = _require_positive_num(swm.get("t90_spectral_min"), f"diffusivity.{dc_key}[{s_idx}].t90_spectral_min")
            if st90 <= st50:
                raise ValueError(f"STAGE5_DIFFUSIVITY_T90_NOT_GT_T50 ({dc_key}[{s_idx}])")
            sp = _require_bool(swm.get("passes_t50_screen"), f"diffusivity.{dc_key}[{s_idx}].passes_t50_screen")
            if sp is not (st50 < t50_screen_max):
                raise ValueError(f"STAGE5_DIFFUSIVITY_PASS_MISMATCH ({dc_key}[{s_idx}])")
            mults.append(mult)
            sw_passes.append(sp)
            sw_t50s.append(st50)
            sw_t90s.append(st90)
        if tuple(mults) != REQUIRED_DIFFUSIVITY_MULTIPLIERS:
            raise ValueError(f"STAGE5_DIFFUSIVITY_MULTIPLIERS_MISMATCH ({dc_key}): {mults!r}")
        if not (sw_t50s[0] > sw_t50s[1] > sw_t50s[2]) or not (sw_t90s[0] > sw_t90s[1] > sw_t90s[2]):
            raise ValueError(f"STAGE5_DIFFUSIVITY_MONOTONICITY_VIOLATION ({dc_key}): t50={sw_t50s}, t90={sw_t90s}")
        exp_cross = bool(any(sw_passes) and any(not p for p in sw_passes))
        exp_all_pass_sw = all(sw_passes)
        if _require_bool(dc_blk.get("crosses_t50_decision_boundary"), f"diffusivity.{dc_key}.crosses") is not exp_cross:
            raise ValueError(f"STAGE5_DIFFUSIVITY_CROSSES_MISMATCH ({dc_key})")
        exp_adj_lbl = (
            "unresolved"
            if exp_cross
            else ("inside_bound_within_pm20pct_d" if exp_all_pass_sw else "outside_bound_within_pm20pct_d")
        )
        if dc_blk.get("adjudication") != exp_adj_lbl:
            raise ValueError(f"STAGE5_DIFFUSIVITY_ADJUDICATION_MISMATCH ({dc_key})")
        # Cross-check nominal 1.0x multiplier against valid_domain
        nom_case_id = (
            "tier1_bilayer_1200IEQ_H120_10um_max_admitted"
            if dc_key == "tier1_bilayer_1200IEQ_H120_10um"
            else "r3p_bilayer_H180_clean"
        )
        _require_close(
            sw_t50s[1],
            float(cases_by_id[nom_case_id]["openislet_3d_fvm"]["t50_3d_fvm_min"]),
            1e-9,
            f"diffusivity.{dc_key}.nominal_vs_valid_domain",
        )
        _require_close(
            sw_t90s[1],
            float(cases_by_id[nom_case_id]["independent_reference"]["spectral_exact_in_time"]["t90_min"]),
            1e-9,
            f"diffusivity.{dc_key}.nominal_t90_vs_valid_domain",
        )
        if dc_key == "r3p_bilayer_H180_clean":
            r3p_crosses = exp_cross
            r3p_range = [sw_t50s[2], sw_t50s[0]]

    if _require_bool(ep.get("uncertainty_crosses_decision_boundary"), "ep.uncertainty_crosses") is not r3p_crosses:
        raise ValueError("STAGE5_EP_UNCERTAINTY_CROSSES_MISMATCH")
    cq_r3p_rng = cq.get("r3p_H180_clean_pm20pct_D_t50_range_min")
    if not isinstance(cq_r3p_rng, list) or len(cq_r3p_rng) != 2:
        raise ValueError("STAGE5_CQ_R3P_RANGE_INVALID")
    _require_close(_require_positive_num(cq_r3p_rng[0], "cq.r3p_rng[0]"), r3p_range[0], 1e-9, "cq.r3p_rng[0]")
    _require_close(_require_positive_num(cq_r3p_rng[1], "cq.r3p_rng[1]"), r3p_range[1], 1e-9, "cq.r3p_rng[1]")

    lim = _require_mapping(stage5_doc.get("openislet_solver_limitations_observed"), "openislet_solver_limitations_observed")
    if _require_bool(lim.get("stops_at_t50_omits_t90_and_tail"), "lim.stops_at_t50") is not True:
        raise ValueError("STAGE5_SOLVER_LIMITATION_STOPS_AT_T50_MUST_BE_TRUE")
    cap_trig = _require_bool(lim.get("hardcoded_240_step_cap_triggered_at_dt_0p5s"), "lim.step_cap_triggered")
    cap_msg = lim.get("step_cap_error_message")
    if not isinstance(cap_msg, str):
        raise ValueError("STAGE5_STEP_CAP_MESSAGE_INVALID_TYPE")
    if cap_trig is not bool(cap_msg.strip()):
        raise ValueError(
            f"STAGE5_STEP_CAP_FLAG_MESSAGE_CONTRADICTION: triggered={cap_trig!r} vs non_empty_message={bool(cap_msg.strip())!r}"
        )
    exp_cap_note = format_step_cap_limitation_note(cap_trig)
    if vd_ep.get("openislet_solver_step_cap_limitation") != exp_cap_note:
        raise ValueError(
            "STAGE5_STEP_CAP_DISCLOSURE_CONFLICT: valid_domain.openislet_solver_step_cap_limitation disagrees "
            f"with structured hardcoded_240_step_cap_triggered_at_dt_0p5s={cap_trig!r}"
        )
    disc = _require_mapping(lim.get("piecewise_zc_default_discontinuity_at_170um"), "lim.zc_discontinuity")
    h169 = _require_positive_num(disc.get("h_169p9_um_t50_min"), "lim.h_169p9_um_t50_min")
    h170 = _require_positive_num(disc.get("h_170p0_um_t50_min"), "lim.h_170p0_um_t50_min")
    jump = _require_finite_num(disc.get("jump_min"), "lim.jump_min", allow_negative=True)
    _require_close(jump, round(h170 - h169, 4), 1.5e-4, "lim.jump_min")
    if not isinstance(disc.get("note"), str) or not str(disc.get("note")).strip():
        raise ValueError("STAGE5_ZC_DISCONTINUITY_NOTE_MISSING")

    # -------------------------------------------------------------------------
    # I. Composite check, aggregate pass/fail, and claim state reconciliation
    # -------------------------------------------------------------------------
    exp_indep_solver = bool(
        vc["uniform_spectral_t50_agreement_passed"]
        and vc["uniform_bdf2_t50_agreement_passed"]
        and vc["uniform_bdf2_t90_agreement_passed"]
        and vc["het_3d_spectral_agreement_passed"]
        and vc["het_3d_bdf2_agreement_passed"]
        and vc["dt_convergence_bdf2_passed"]
    )
    if vc["independent_solver_agreement_passed"] is not exp_indep_solver:
        raise ValueError("STAGE5_INDEPENDENT_SOLVER_AGGREGATE_MISMATCH")

    expected_failed = sorted(k for k, v in vc.items() if v is not True)
    expected_all_passed = len(expected_failed) == 0

    if _require_bool(stage5_doc.get("all_verification_checks_passed"), "all_verification_checks_passed") is not expected_all_passed:
        raise ValueError(
            f"STAGE5_ALL_PASSED_VS_CHECKS_MISMATCH: top_level={stage5_doc['all_verification_checks_passed']!r} "
            f"!= expected={expected_all_passed!r} (failed={expected_failed})"
        )
    if _require_bool(cq.get("all_verification_checks_passed"), "cq.all_verification_checks_passed") is not expected_all_passed:
        raise ValueError("STAGE5_CQ_ALL_PASSED_MISMATCH")

    top_failed = stage5_doc.get("failed_verification_checks")
    cq_failed = cq.get("failed_verification_checks")
    if not isinstance(top_failed, list) or top_failed != expected_failed:
        raise ValueError(f"STAGE5_FAILED_LIST_MISMATCH: top_level={top_failed!r} != {expected_failed!r}")
    if not isinstance(cq_failed, list) or cq_failed != expected_failed:
        raise ValueError(f"STAGE5_CQ_FAILED_LIST_MISMATCH: cq={cq_failed!r} != {expected_failed!r}")

    open_adv = [
        item for item in (claim.get("open_adverse_findings") or []) if isinstance(item, Mapping) and item.get("status") == "OPEN"
    ]
    current_open_adv = [
        item
        for item in open_adv
        if item.get("origin_assessment_key") == recomp_assess_key and item.get("origin_run_key") == recomp_run_key
    ]
    if not expected_all_passed:
        if st.get("finding") not in ("adverse_concern", "outside_bound"):
            raise ValueError(
                f"STAGE5_FAILED_VERIFICATION_MUST_BE_ADVERSE: finding={st.get('finding')!r}, failed={expected_failed}"
            )
        if len(current_open_adv) == 0:
            raise ValueError(
                "STAGE5_FAILED_VERIFICATION_MISSING_CURRENT_OPEN_ADVERSE_FINDING: current failing assessment must record an OPEN finding."
            )
    else:
        if len(current_open_adv) > 0:
            raise ValueError(
                "STAGE5_PASSED_VERIFICATION_UNEXPECTED_CURRENT_OPEN_FINDING: passing current assessment cannot originate an OPEN adverse finding."
            )
        if st.get("finding") != "unresolved":
            raise ValueError(
                f"STAGE5_PASSED_VERIFICATION_FINDING_MISMATCH: uncalibrated Stage-5 model finding={st.get('finding')!r} != 'unresolved'"
            )

    # ASTRA-R07-02: Verify claim_statement and display_prose match the shared deterministic
    # renderer for the current comparison & open-concern state (preventing stale pass/fail prose swaps).
    exp_claim_stmt, exp_display_prose = render_stage5_claim_prose(stage5_doc)
    if claim.get("claim_statement") != exp_claim_stmt:
        raise ValueError(
            "STAGE5_CLAIM_STATEMENT_MISMATCH: claim_statement disagrees with deterministic Stage-5 comparison state."
        )
    if claim.get("display_prose") != exp_display_prose:
        raise ValueError(
            "STAGE5_DISPLAY_PROSE_MISMATCH: display_prose disagrees with deterministic Stage-5 comparison state."
        )


def reassess_stage5_transport_report(
    stage5_doc: Mapping[str, Any],
    threshold_overrides: Mapping[str, Any],
    *,
    public_allowlist: Optional[Sequence[str]] = None,
    explicit_dispositions: Optional[Sequence[Mapping[str, Any]]] = None,
    explicit_disposition: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    """Reassess an existing Stage-5 transport run under a revised versioned threshold contract
    WITHOUT re-running the PDE solvers (ASTRA-R05-01, ASTRA-R06-01, ASTRA-R06-02).

    - Preserves `measurement_run_integrity_sha256` and `run_key` identically.
    - Updates `assessment_key` and `superseded_assessment`, synchronizes all 3 contract surfaces,
      and recomputes EVERY affected numerical check across all 18 verification checks PLUS all
      6 valid-domain full-trace and 3 BPR-15 kinetic adjudications under active DEC-134 bounds.
    - Carries forward EVERY prior OPEN adverse finding by origin & finding_id, deduplicates repeated
      identical assessments, and discharges prior OPEN findings ONLY via strict 1-to-1 verified
      `LinkedDisposition` records (matching `checks_schema_v1.reconcile_claim_lifecycle`).
    """
    validate_stage5_transport_receipt(stage5_doc)
    updated = json.loads(json.dumps(stage5_doc))
    prior_claim = stage5_doc["stage5_conditional_model_claim_record"]
    prior_run_key = str(prior_claim["run_key"])
    prior_assess_key = str(prior_claim["assessment_key"])
    prior_finding = str(prior_claim["state"]["finding"])

    base_tc = dict(updated["threshold_contract"])
    merged_overrides = {**base_tc, **dict(threshold_overrides)}
    tc = build_stage5_threshold_contract(merged_overrides)

    solver_tol = float(tc["solver_agreement_tol_min"])
    analytic_tol = float(tc["analytic_tol_min"])
    dt_finest_tol = float(tc["dt_finest_tol_min"])
    conservation_tol = float(tc["conservation_tol"])
    holdup_tol = float(tc["holdup_identity_tol_min"])
    bpr15_nadir_min = float(tc["bpr15_glucose_nadir_min_mM"])
    bpr15_nadir_diff_tol = float(tc["bpr15_nadir_agreement_tol_mM"])
    t50_screen_max = float(tc["t50_screen_max_min"])
    dec134_t50_max = float(tc["dec134_t50_max_min"])
    dec134_t90_max = float(tc["dec134_t90_max_min"])
    dec134_mean_max = float(tc["dec134_mean_transit_max_min"])
    buckingham_fvm_tol = float(tc["buckingham_fvm_tol_min"])
    buckingham_spec_tol = float(tc["buckingham_spectral_tol_min"])
    time_scale_fvm_tol = float(tc["time_scale_fvm_tol_min"])
    time_scale_spec_tol = float(tc["time_scale_spectral_tol_min"])

    # 1. Recompute analytic limit flags under new analytic_tol
    analytic = updated["analytic_fourier_limiting_cases"]
    dir_blk = analytic["dirichlet_clean_uniform_slab_H120um"]
    dir_err = abs(
        float(dir_blk["fvm_nz_refinement"][-1]["t50_3d_fvm_min"])
        - float(dir_blk["exact_analytic"]["t50_analytic_min"])
    )
    dir_blk["within_analytic_tol"] = bool(round(dir_err, 6) < analytic_tol)

    for blk_k in (
        "robin_10um_fibrin_uniform_slab_H120um",
        "unilateral_top_adiabatic_uniform_slab_H120um",
        "unilateral_top_adiabatic_robin_10um_fibrin_uniform_slab_H120um",
    ):
        blk = analytic[blk_k]
        err = abs(float(blk["fvm_nz48_t50_min"]) - float(blk["exact_analytic"]["t50_analytic_min"]))
        blk["within_analytic_tol"] = bool(err < analytic_tol)

    fast_blk = analytic["reaction_limited_fast_diffusion_asymptote_1000xD"]
    fast_err = abs(float(fast_blk["fvm_t50_min"]) - float(fast_blk["exact_asymptote_t50_min"]))
    fast_blk["within_analytic_tol"] = bool(fast_err < analytic_tol)

    # 2. Recompute dimensional & conservation flags under new tolerances
    dim = updated["dimensional_and_conservation_verification"]
    buck = dim["buckingham_pi_length_diffusivity_invariance"]
    buck["passed"] = bool(
        abs(float(buck["fvm_t50_2xL_4xD_min"]) - float(buck["fvm_t50_base_min"])) < buckingham_fvm_tol
        and abs(float(buck["spectral_t90_2xL_4xD_min"]) - float(buck["spectral_t90_base_min"])) < buckingham_spec_tol
    )
    tscl = dim["time_scale_scaling_law"]
    tscl["passed"] = bool(
        abs(float(tscl["fvm_t50_observed_half_min"]) - 0.5 * float(tscl["fvm_t50_base_min"])) < time_scale_fvm_tol
        and abs(float(tscl["spectral_t50_observed_half_min"]) - 0.5 * float(tscl["spectral_t50_base_min"])) < time_scale_spec_tol
        and abs(float(tscl["spectral_t90_observed_half_min"]) - 0.5 * float(tscl["spectral_t90_base_min"])) < time_scale_spec_tol
    )
    cons = dim["mass_and_flux_conservation"]
    cons["all_conservation_bounds_passed"] = bool(
        float(cons["max_openislet_ss_rel_mbe"]) < conservation_tol
        and float(cons["max_openislet_step_rel_mbe"]) < conservation_tol
        and float(cons["max_openislet_cum_rel_mbe"]) < conservation_tol
        and float(cons["max_independent_bdf2_step_rel_mbe"]) < conservation_tol
        and float(cons["max_independent_bdf2_cum_rel_mbe"]) < conservation_tol
        and float(cons["max_holdup_identity_abs_error_min"]) < holdup_tol
    )

    # 3. Recompute valid-domain uniform solver agreement & het-3D flags under new solver_tol
    valid_cases = updated["valid_domain_fvm_and_independent_crosschecks"]
    fvm_spec_diffs = [
        abs(float(r["openislet_3d_fvm"]["t50_3d_fvm_min"]) - float(r["independent_reference"]["spectral_exact_in_time"]["t50_min"]))
        for r in valid_cases
    ]
    all_bdf2_present = all(
        r["independent_reference"]["bdf2_direct_thomas"].get("t50_min") is not None
        and r["independent_reference"]["bdf2_direct_thomas"].get("t90_min") is not None
        for r in valid_cases
    )
    fvm_bdf2_diffs = [
        abs(float(r["openislet_3d_fvm"]["t50_3d_fvm_min"]) - float(r["independent_reference"]["bdf2_direct_thomas"]["t50_min"]))
        for r in valid_cases
        if r["independent_reference"]["bdf2_direct_thomas"].get("t50_min") is not None
    ]
    spec_bdf2_t50_diffs = [
        abs(
            float(r["independent_reference"]["spectral_exact_in_time"]["t50_min"])
            - float(r["independent_reference"]["bdf2_direct_thomas"]["t50_min"])
        )
        for r in valid_cases
        if r["independent_reference"]["bdf2_direct_thomas"].get("t50_min") is not None
    ]
    spec_bdf2_t90_diffs = [
        abs(
            float(r["independent_reference"]["spectral_exact_in_time"]["t90_min"])
            - float(r["independent_reference"]["bdf2_direct_thomas"]["t90_min"])
        )
        for r in valid_cases
        if r["independent_reference"]["bdf2_direct_thomas"].get("t90_min") is not None
    ]
    unif_spec_ok = max(fvm_spec_diffs) < solver_tol
    unif_bdf2_t50_ok = bool(
        all_bdf2_present
        and (max(fvm_bdf2_diffs) if fvm_bdf2_diffs else float("inf")) < solver_tol
        and (max(spec_bdf2_t50_diffs) if spec_bdf2_t50_diffs else float("inf")) < solver_tol
    )
    unif_bdf2_t90_ok = bool(
        all_bdf2_present and (max(spec_bdf2_t90_diffs) if spec_bdf2_t90_diffs else float("inf")) < solver_tol
    )

    het = updated["heterogeneous_3d_direct_crosscheck"]
    asym = het["asymmetric_bilayer_adiabatic_robin_crosscheck"]
    het_specs: List[float] = []
    het_bdf2_ok_all = True
    for blk in (het, asym):
        fvm_v = float(blk["openislet_fvm_t50_min"])
        ind3 = blk["independent_direct_3d"]
        s50 = float(ind3["t50_independent_direct_3d_min"])
        s90 = float(ind3["t90_independent_direct_3d_min"])
        b50 = ind3.get("t50_independent_3d_bdf2_min")
        b90 = ind3.get("t90_independent_3d_bdf2_min")
        sd = abs(fvm_v - s50)
        het_specs.append(sd)
        b_ok = (
            b50 is not None
            and b90 is not None
            and abs(fvm_v - float(b50)) < solver_tol
            and abs(s90 - float(b90)) < solver_tol
        )
        blk["within_solver_tol"] = bool(sd < solver_tol and b_ok)
        if not b_ok:
            het_bdf2_ok_all = False
    het_spec_ok = all(d < solver_tol for d in het_specs)

    # 4. Recompute temporal BDF2 dt convergence under new solver_tol & dt_finest_tol
    conv = updated["mesh_and_timestep_convergence_study"]
    dt_rows = conv["temporal_bdf2_dt_convergence"]
    ref_t50 = float(conv["spatial_meshes"][1]["spectral_t50_min"])
    ref_t90 = float(conv["spatial_meshes"][1]["spectral_t90_min"])
    dt_finite = all(r.get("bdf2_t50_min") is not None and r.get("bdf2_t90_min") is not None for r in dt_rows)
    dt_e50 = [round(abs(float(r["bdf2_t50_min"]) - ref_t50), 6) for r in dt_rows] if dt_finite else []
    dt_e90 = [round(abs(float(r["bdf2_t90_min"]) - ref_t90), 6) for r in dt_rows] if dt_finite else []
    dt_conv_ok = bool(
        dt_finite
        and len(dt_e50) == len(REQUIRED_TEMPORAL_DT_STEPS)
        and all(e < solver_tol for e in dt_e50)
        and all(e < solver_tol for e in dt_e90)
        and dt_e50[-1] < dt_e50[0]
        and dt_e90[-1] < dt_e90[0]
        and all(dt_e50[i + 1] <= dt_e50[i] + 1e-5 for i in range(len(dt_e50) - 1))
        and all(dt_e90[i + 1] <= dt_e90[i] + 1e-5 for i in range(len(dt_e90) - 1))
        and dt_e50[-1] < dt_finest_tol
        and dt_e90[-1] < dt_finest_tol
    )

    # 5. Recompute BPR-15 nadir screen, reversal, AND DEC-134 full-trace / kinetic curve verdicts
    #    using exact Fraction interval endpoints (ASTRA-R06-02, ASTRA-R07-03)
    for vrow in valid_cases:
        ta = vrow["checks_schema_full_trace_adjudication"]
        re_ta = _recompute_monotone_trace_verdict(
            exact_rational_endpoints=ta["exact_rational_endpoints"],
            has_analytical_tail_bound=True,
            trapezoidal_est=float(ta["trapezoidal_interpolated_transit_estimate_min"]),
            dec134_t50_max=dec134_t50_max,
            dec134_t90_max=dec134_t90_max,
            dec134_mean_max=dec134_mean_max,
        )
        ta["finding"] = re_ta["finding"]
        ta["reason_code"] = re_ta["reason_code"]
        ta["mean_transit_status"] = re_ta["mean_transit_status"]
        ta["mean_transit_min"] = re_ta["mean_transit_min"]

    bpr = updated["bpr15_equal_half_time_counterexample"]
    bpr_ind = bpr["independent_reproduction"]
    bpr_ind["nadir_threshold_mM"] = bpr15_nadir_min
    for cm in bpr_ind["curves"]:
        cm["passes_nadir_screen"] = bool(float(cm["independent_rk4_nadir_dt0p10_mM"]) >= bpr15_nadir_min)
        ka = cm["checks_schema_kinetic_adjudication"]
        re_ka = _recompute_monotone_trace_verdict(
            exact_rational_endpoints=ka["exact_rational_endpoints"],
            has_analytical_tail_bound=False,
            trapezoidal_est=None,
            dec134_t50_max=dec134_t50_max,
            dec134_t90_max=dec134_t90_max,
            dec134_mean_max=dec134_mean_max,
        )
        ka["finding"] = re_ka["finding"]
        ka["reason_code"] = re_ka["reason_code"]
        ka["mean_transit_min"] = re_ka["mean_transit_min"]
    bpr_rev = bool(
        any(cm["passes_nadir_screen"] for cm in bpr_ind["curves"])
        and any(not cm["passes_nadir_screen"] for cm in bpr_ind["curves"])
    )
    bpr_ind["decisions_reverse_across_nadir_screen"] = bpr_rev
    ind_by_id = {cm["curve_id"]: cm for cm in bpr_ind["curves"]}
    for ccm in bpr["cross_check_vs_openislet_layer4"]:
        ccm["openislet_passes_nadir_screen"] = bool(float(ccm["openislet_nadir_mM"]) >= bpr15_nadir_min)
        ccm["independent_passes_nadir_screen"] = bool(ind_by_id[ccm["curve_id"]]["passes_nadir_screen"])
    bpr_nadir_ok = float(bpr["max_nadir_diff_at_dt0p25_mM"]) < bpr15_nadir_diff_tol

    # 6. Recompute diffusivity ±20% screen crossing under new t50_screen_max
    dsens = updated["diffusivity_pm20pct_sensitivity"]
    for dc_key in REQUIRED_DIFFUSIVITY_CASES:
        dc_blk = dsens[dc_key]
        dc_blk["t50_screen_max_min"] = t50_screen_max
        for sw in dc_blk["sweeps"]:
            sw["passes_t50_screen"] = bool(float(sw["t50_3d_fvm_min"]) < t50_screen_max)
        crosses = bool(
            any(sw["passes_t50_screen"] for sw in dc_blk["sweeps"])
            and any(not sw["passes_t50_screen"] for sw in dc_blk["sweeps"])
        )
        all_pass_sw = all(sw["passes_t50_screen"] for sw in dc_blk["sweeps"])
        dc_blk["crosses_t50_decision_boundary"] = crosses
        dc_blk["adjudication"] = (
            "unresolved"
            if crosses
            else ("inside_bound_within_pm20pct_d" if all_pass_sw else "outside_bound_within_pm20pct_d")
        )
    r3p_crosses = bool(dsens["r3p_bilayer_H180_clean"]["crosses_t50_decision_boundary"])

    # 7. Assemble updated verification_checks, claim_record, assessment_key & superseded_assessment
    indep_solver_ok = bool(
        unif_spec_ok and unif_bdf2_t50_ok and unif_bdf2_t90_ok and het_spec_ok and het_bdf2_ok_all and dt_conv_ok
    )
    tr = updated["tracer_step_origin_anti_rebasing_check"]
    tr_ok = bool(
        tr["valid_origin_zero_accepted"]
        and tr["late_first_observation_rejected_by_iip0070"]
        and not tr["checks_schema_rebasing_applied"]
    )
    new_vc = {
        "dimensional_invariance_passed": bool(buck["passed"]),
        "time_scale_scaling_passed": bool(tscl["passed"]),
        "mass_flux_conservation_passed": bool(cons["all_conservation_bounds_passed"]),
        "analytic_dirichlet_passed": bool(dir_blk["within_analytic_tol"]),
        "analytic_robin_passed": bool(analytic["robin_10um_fibrin_uniform_slab_H120um"]["within_analytic_tol"]),
        "analytic_adiabatic_passed": bool(analytic["unilateral_top_adiabatic_uniform_slab_H120um"]["within_analytic_tol"]),
        "analytic_adiabatic_robin_passed": bool(
            analytic["unilateral_top_adiabatic_robin_10um_fibrin_uniform_slab_H120um"]["within_analytic_tol"]
        ),
        "analytic_reaction_limited_fast_diffusion_passed": bool(fast_blk["within_analytic_tol"]),
        "uniform_spectral_t50_agreement_passed": unif_spec_ok,
        "uniform_bdf2_t50_agreement_passed": unif_bdf2_t50_ok,
        "uniform_bdf2_t90_agreement_passed": unif_bdf2_t90_ok,
        "het_3d_spectral_agreement_passed": het_spec_ok,
        "het_3d_bdf2_agreement_passed": het_bdf2_ok_all,
        "dt_convergence_bdf2_passed": dt_conv_ok,
        "independent_solver_agreement_passed": indep_solver_ok,
        "tracer_anti_rebasing_verified": tr_ok,
        "bpr15_equal_t50_counterexample_reproduced": bpr_rev,
        "bpr15_nadir_agreement_passed": bpr_nadir_ok,
    }
    new_failed = sorted(k for k, v in new_vc.items() if v is not True)
    new_all_passed = len(new_failed) == 0

    updated["threshold_contract"] = dict(tc)
    updated["all_verification_checks_passed"] = new_all_passed
    updated["failed_verification_checks"] = new_failed

    claim = updated["stage5_conditional_model_claim_record"]
    claim["assessment_spec"]["threshold_spec"] = dict(tc)
    new_assess_key = cs.compute_assessment_key(prior_run_key, str(claim["claim_id"]), claim["assessment_spec"])
    claim["assessment_key"] = new_assess_key
    if new_assess_key != prior_assess_key:
        claim["superseded_assessment"] = {
            "prior_run_key": prior_run_key,
            "prior_assessment_key": prior_assess_key,
            "prior_finding": prior_finding,
            "prior_freshness": "stale_threshold_changed",
            "reassessment_required": True,
        }

    ep = claim["evidence_payload"]
    ep["bound_spec"] = build_stage5_bound_spec(tc)
    ep["verification_checks"] = new_vc
    ep["computed_quantities"]["all_verification_checks_passed"] = new_all_passed
    ep["computed_quantities"]["failed_verification_checks"] = new_failed
    ep["uncertainty_crosses_decision_boundary"] = r3p_crosses
    ep["counterexample_summary"]["nadir_threshold_mM"] = bpr15_nadir_min
    ep["counterexample_summary"]["decisions_reverse_across_nadir_screen"] = bpr_rev

    # 8. Sticky open adverse findings carryover, deduplication, and strict LinkedDisposition discharge (ASTRA-R06-01)
    open_concerns: List[Dict[str, Any]] = json.loads(json.dumps(list(prior_claim.get("open_adverse_findings") or [])))
    dispositions: List[Dict[str, Any]] = json.loads(json.dumps(list(prior_claim.get("linked_dispositions") or [])))

    if prior_finding in cs.ADVERSE_OR_OPEN_FINDINGS:
        prior_fid_def = f"{claim['claim_id']}:{prior_assess_key[:12]}"
        has_prior_tracked = any(
            c.get("finding_id") == prior_fid_def
            or (
                c.get("status") == "OPEN"
                and c.get("origin_assessment_key") == prior_assess_key
                and c.get("origin_run_key") == prior_run_key
            )
            for c in open_concerns
        )
        if not has_prior_tracked:
            open_concerns.append(
                {
                    "finding_id": prior_fid_def,
                    "finding": prior_finding,
                    "origin_run_key": prior_run_key,
                    "origin_assessment_key": prior_assess_key,
                    "status": "OPEN",
                    "display_note": str(prior_claim.get("display_prose") or "Earlier adverse concern still open."),
                }
            )

    if new_assess_key != prior_assess_key:
        for c in open_concerns:
            if c.get("status") == "OPEN" and c.get("origin_assessment_key") != new_assess_key:
                c["stale_since_threshold_change"] = True
                c["carried_over_assessment_key"] = new_assess_key
                base_note = str(c.get("display_note") or "Earlier concern still open.")
                prefix = "Earlier concern still open. The decision threshold has changed since this check."
                if not base_note.startswith(prefix):
                    c["display_note"] = f"{prefix} Original finding: {base_note}"

    # Apply any explicitly supplied LinkedDispositions using the exact same schema verification rules
    pending_disps: List[Mapping[str, Any]] = []
    if explicit_disposition is not None:
        pending_disps.append(explicit_disposition)
    if explicit_dispositions is not None:
        pending_disps.extend(explicit_dispositions)

    req_disp_fields = (
        "disposition_id",
        "target_finding_id",
        "reviewer",
        "decision_id",
        "rationale",
        "supporting_evidence_ref",
        "disposition_action",
    )
    existing_disp_ids = {str(d.get("disposition_id", "")).strip() for d in dispositions}
    existing_disp_targets = {str(d.get("target_finding_id", "")).strip() for d in dispositions}
    for raw_disp in pending_disps:
        if not isinstance(raw_disp, Mapping):
            raise ValueError("STAGE5_INVALID_LINKED_DISPOSITION: must be a mapping.")
        missing_df = [f for f in req_disp_fields if not isinstance(raw_disp.get(f), str) or not str(raw_disp.get(f)).strip()]
        if missing_df:
            raise ValueError(f"STAGE5_INCOMPLETE_LINKED_DISPOSITION: missing fields {missing_df}")
        if raw_disp["disposition_action"] not in cs.VALID_DISPOSITION_ACTIONS:
            raise ValueError(f"STAGE5_INVALID_DISPOSITION_ACTION: {raw_disp['disposition_action']!r}")
        did = str(raw_disp["disposition_id"]).strip()
        tfid = str(raw_disp["target_finding_id"]).strip()
        if did in existing_disp_ids:
            raise ValueError(f"STAGE5_DUPLICATE_LINKED_DISPOSITION_ID: {did!r}")
        if tfid in existing_disp_targets:
            raise ValueError(f"STAGE5_CONFLICTING_LINKED_DISPOSITION_TARGET: {tfid!r}")
        matched_open = [c for c in open_concerns if c.get("finding_id") == tfid and c.get("status") == "OPEN"]
        if not matched_open:
            raise ValueError(
                f"STAGE5_LINKED_DISPOSITION_NO_MATCHING_OPEN_FINDING: target_finding_id={tfid!r} does not match any OPEN finding."
            )
        target_item = matched_open[0]
        disp_copy = dict(raw_disp)
        if disp_copy.get("target_origin_run_key") is None:
            disp_copy["target_origin_run_key"] = target_item["origin_run_key"]
        elif disp_copy["target_origin_run_key"] != target_item["origin_run_key"]:
            raise ValueError("STAGE5_LINKED_DISPOSITION_ORIGIN_RUN_KEY_MISMATCH")
        if disp_copy.get("target_origin_assessment_key") is None:
            disp_copy["target_origin_assessment_key"] = target_item["origin_assessment_key"]
        elif disp_copy["target_origin_assessment_key"] != target_item["origin_assessment_key"]:
            raise ValueError("STAGE5_LINKED_DISPOSITION_ORIGIN_ASSESSMENT_KEY_MISMATCH")
        dispositions.append(disp_copy)
        existing_disp_ids.add(did)
        existing_disp_targets.add(tfid)
        for c in matched_open:
            c["status"] = "DISCHARGED_BY_LINKED_DISPOSITION"
            c["disposition_id"] = did

    claim["state"]["freshness"] = "current"
    claim["linked_dispositions"] = dispositions
    if new_all_passed:
        # Uncalibrated synthetic model NEVER promotes to favourable 'inside_bound'; remains 'unresolved'
        claim["state"]["finding"] = "unresolved"
        claim["open_adverse_findings"] = open_concerns
        new_stmt, new_prose = render_stage5_claim_prose(updated)
        claim["claim_statement"] = new_stmt
        claim["display_prose"] = new_prose
    else:
        claim["state"]["finding"] = "adverse_concern"
        new_stmt, new_prose = render_stage5_claim_prose(updated)
        claim["claim_statement"] = new_stmt
        claim["display_prose"] = new_prose
        base_cur_fid = f"{claim['claim_id']}:{new_assess_key[:12]}"
        # Deduplicate repeated identical failing assessments; never overwrite prior findings!
        existing_cur_open = [
            c
            for c in open_concerns
            if c.get("status") == "OPEN"
            and c.get("origin_assessment_key") == new_assess_key
            and c.get("origin_run_key") == prior_run_key
        ]
        if existing_cur_open:
            existing_cur_open[0]["display_note"] = new_prose
            existing_cur_open[0].pop("stale_since_threshold_change", None)
            existing_cur_open[0].pop("carried_over_assessment_key", None)
        else:
            existing_fids = {str(c.get("finding_id") or "") for c in open_concerns}
            cur_fid = base_cur_fid
            reopen_idx = 1
            while cur_fid in existing_fids:
                cur_fid = f"{base_cur_fid}:reopen-{reopen_idx}"
                reopen_idx += 1
            open_concerns.append(
                {
                    "finding_id": cur_fid,
                    "finding": "adverse_concern",
                    "origin_run_key": prior_run_key,
                    "origin_assessment_key": new_assess_key,
                    "status": "OPEN",
                    "display_note": new_prose,
                }
            )
        claim["open_adverse_findings"] = open_concerns

    claim["publication_permission"] = cs.evaluate_publication_permission(
        claim["provenance"],
        public_text_fields=cs._extract_public_text_fields(claim),
        raw_source_digests=claim["inputs"]["raw_source_digests"],
        public_allowlist=public_allowlist,
    )
    val = cs.validate_claim_record(claim, require_evidence_payload=True, public_allowlist=public_allowlist)
    if not val["valid"]:
        raise ValueError(f"STAGE5_REASSESSED_CLAIM_INVALID: {val['errors']}")
    updated["portable_payload_sha256"] = r1.canonical_payload_sha256(updated)
    validate_stage5_transport_receipt(updated)
    return updated


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Stage 5 independent verification of OpenIslet's 3D FVM insulin shut-off calculation."
    )
    parser.add_argument("--openislet-root", type=Path, default=DEFAULT_OPENISLET_ROOT)
    parser.add_argument("--website-root", type=Path, default=DEFAULT_WEBSITE_ROOT)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT_PATH)
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify on-disk Stage 5 JSON matches deterministic recomputation byte-for-byte.",
    )
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    # A default read may point inside a protected checkout. Every write
    # still goes through the same protection before building any report.
    if not args.check:
        _refuse_repo_write(args.output, args.openislet_root, args.website_root)

    report = build_stage5_transport_verification(openislet_root=args.openislet_root)
    rendered = canonical_json_bytes(report)

    if args.check:
        if not args.output.is_file():
            sys.stderr.write(f"FAIL: Stage 5 output missing at {args.output}\n")
            return 1
        if args.output.read_bytes() != rendered:
            sys.stderr.write(f"FAIL: Byte-for-byte drift detected in {args.output}\n")
            return 1
        print(
            f"OK (--check): {args.output} matches deterministic recomputation "
            f"(portable_payload_sha256={report['portable_payload_sha256']})"
        )
        return 0

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_bytes(rendered)
    print(
        f"WROTE {args.output} ({len(rendered)} bytes, "
        f"portable_payload_sha256={report['portable_payload_sha256']})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
