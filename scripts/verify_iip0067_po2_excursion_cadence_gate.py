#!/usr/bin/env python3
"""
Standalone Zero-LIMS-Touch Executable Verifier for IIP-0067 / DEC-148 / GATE-44:
Gate 31 (DEC-134 / BPR-14) Time-Resolved pO2 Excursion Cadence, Conservative
Integration, Trace Source Provenance, and Worst-Face Coordinate Gate.

Closes the temporal undersampling loophole on CaO2-bearing Route 1 assemblies
(Designs A and X) without modifying frozen scripts/wetlab_contract.py,
scripts/ingest_wetlab_results.py, wetlab_endpoint_contract_v0.8.0/v0.9.0.json,
scripts/verify_iip0045_cao2_coupled_gate31.py, FASTAs, or live odds (+0.00 pp).

Deterministic under -B and -O -B. Zero wetlab_contract.py imports.
"""

from __future__ import annotations

import argparse
import hashlib
from functools import lru_cache
import importlib.util
import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

ROOT = Path(__file__).resolve().parent.parent
SIDE_CONTRACT_PATH = (
    ROOT / "data" / "protocols" / "iip0067_po2_excursion_cadence_side_contract_v0.9.0.json"
)
DEFAULT_RECEIPT_PATH = (
    ROOT / "data" / "extracted" / "iip0067_po2_excursion_cadence_verification_v0.9.0.json"
)

CONTRIBUTION_ID = "IIP-0067"
DECISION_ID = "DEC-148"
GATE_ID = "GATE-44"
Z_95_TWO_SIDED = 1.96
FLOAT_EPS = 1e-9


MAX_PHYSICAL_PO2_MMHG = 200.0
MIN_MEASURED_OPTODE_U95_MMHG = 0.05
MAX_MEASURED_OPTODE_U95_MMHG = 50.0


def _is_finite_real(val: Any) -> bool:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        return False
    if isinstance(val, int) and abs(val) > 10 ** 300:
        return False
    try:
        return math.isfinite(float(val))
    except (OverflowError, ValueError, TypeError):
        return False


def _validate_strict_finite_json(obj: Any, path: str = "payload") -> None:
    if obj is None or isinstance(obj, (bool, str)):
        return
    if isinstance(obj, int):
        if abs(obj) > 10 ** 300:
            raise ValueError(f"{path}: integer magnitude exceeds safe finite JSON range")
        return
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"{path}: non-finite float ({obj!r}) rejected")
        return
    if isinstance(obj, (list, tuple)):
        for idx, item in enumerate(obj):
            _validate_strict_finite_json(item, f"{path}[{idx}]")
        return
    if isinstance(obj, dict):
        for k, v in obj.items():
            if not isinstance(k, str):
                raise ValueError(f"{path}: non-string dict key {k!r}")
            _validate_strict_finite_json(v, f"{path}.{k}")
        return
    raise ValueError(f"{path}: unsupported JSON value type {type(obj).__name__}")


def _ceil_4(val: float) -> float:
    """Conservative upward rounding to 4 decimal places (never under-reports exposure)."""
    if val <= 0.0:
        return 0.0
    return math.ceil(val * 10000.0 - 1e-12) / 10000.0


def _floor_4(val: float) -> float:
    """Conservative downward rounding to 4 decimal places (never over-reports min pO2)."""
    return math.floor(val * 10000.0 + 1e-12) / 10000.0


def _strict_parse_json(raw: str) -> Any:
    """Strict JSON loader rejecting duplicate keys and non-finite constants (NaN/Infinity)."""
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


@lru_cache(maxsize=1)
def _load_gate31_module():
    spec = importlib.util.spec_from_file_location(
        "openislet_gate31_co_check",
        ROOT / "scripts" / "verify_iip0045_cao2_coupled_gate31.py",
    )
    if spec is None or spec.loader is None:
        raise RuntimeError("Unable to load scripts/verify_iip0045_cao2_coupled_gate31.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def compute_po2_trace_excursion_metrics(
    times_h: Any,
    po2_mmhg: Any,
    *,
    threshold_mmhg: float = 15.0,
    sensor_po2_u95_mmhg: Any = None,
    po2_se_mmhg: Any = None,
    source_trace: Any = None,
) -> Dict[str, Any]:
    """
    Compute crossing durations and sampled nominal and L95 minima. The interval
    union bounds exposure under piecewise-linear interpolation only. Sensor
    uncertainty cannot bound cumulative excursions between observations.

    Returns dict with `valid: bool`, `error: Optional[str]`, and metrics when valid.
    """
    if not _is_finite_real(threshold_mmhg):
        return {"valid": False, "error": "Invalid threshold"}
    if not isinstance(times_h, list) or not isinstance(po2_mmhg, list):
        return {"valid": False, "error": "times_h and po2_mmhg must both be lists"}
    if len(times_h) < 2 or len(times_h) != len(po2_mmhg):
        return {
            "valid": False,
            "error": f"times_h (len={len(times_h)}) and po2_mmhg (len={len(po2_mmhg)}) must have equal length >= 2",
        }

    ts: List[float] = []
    ps: List[float] = []
    for idx, (t_raw, p_raw) in enumerate(zip(times_h, po2_mmhg)):
        if not _is_finite_real(t_raw):
            return {"valid": False, "error": f"Non-finite or boolean timestamp at index {idx}: {t_raw!r}"}
        if not _is_finite_real(p_raw) or float(p_raw) < 0.0 or float(p_raw) > MAX_PHYSICAL_PO2_MMHG:
            return {
                "valid": False,
                "error": f"Invalid, negative, or unphysical pO2 (> {MAX_PHYSICAL_PO2_MMHG:.1f} mmHg) at index {idx}: {p_raw!r}",
            }
        t_f = float(t_raw)
        if t_f < 0.0:
            return {"valid": False, "error": f"Negative post-implant timestamp at index {idx}: {t_f}"}
        if ts and t_f <= ts[-1]:
            return {
                "valid": False,
                "error": f"times_h must be strictly increasing (index {idx}: {t_f} <= {ts[-1]})",
            }
        ts.append(t_f)
        ps.append(float(p_raw))

    # Resolve lower-95% uncertainty half-width per sample (no silent zero default!)
    u95_per_pt: List[float] = []
    uncertainty_mode = ""
    if po2_se_mmhg is not None:
        if not isinstance(po2_se_mmhg, list) or len(po2_se_mmhg) != len(ps):
            return {"valid": False, "error": "po2_se_mmhg must be a list matching po2_mmhg length"}
        for idx, se_raw in enumerate(po2_se_mmhg):
            if not _is_finite_real(se_raw) or float(se_raw) < 0.0:
                return {"valid": False, "error": f"Invalid po2_se_mmhg at index {idx}: {se_raw!r}"}
            u95_per_pt.append(Z_95_TWO_SIDED * float(se_raw))
        if sensor_po2_u95_mmhg is not None:
            if not _is_finite_real(sensor_po2_u95_mmhg) or float(sensor_po2_u95_mmhg) < 0.0:
                return {"valid": False, "error": f"Invalid sensor_po2_u95_mmhg: {sensor_po2_u95_mmhg!r}"}
            u_sens = float(sensor_po2_u95_mmhg)
            # Combine in quadrature (RSS) when both replicate SE and sensor calibration U95 are declared
            u95_per_pt = [math.hypot(u_se, u_sens) for u_se in u95_per_pt]
            uncertainty_mode = "COMBINED_SE_AND_SENSOR_U95_RSS"
        else:
            uncertainty_mode = "PER_SAMPLE_SE_1P96X"
    elif sensor_po2_u95_mmhg is not None:
        if not _is_finite_real(sensor_po2_u95_mmhg) or float(sensor_po2_u95_mmhg) < 0.0:
            return {"valid": False, "error": f"Invalid sensor_po2_u95_mmhg: {sensor_po2_u95_mmhg!r}"}
        u95_per_pt = [float(sensor_po2_u95_mmhg)] * len(ps)
        uncertainty_mode = "UNIFORM_SENSOR_U95_MMHG"
    else:
        return {
            "valid": False,
            "error": "Explicit uncertainty required: supply nonnegative sensor_po2_u95_mmhg and/or po2_se_mmhg",
        }

    p_low = [max(0.0, p - u) for p, u in zip(ps, u95_per_pt)]

    def _piecewise_linear_sub(t_vec: List[float], p_vec: List[float], tau: float) -> float:
        total = 0.0
        for i in range(len(t_vec) - 1):
            dt = t_vec[i + 1] - t_vec[i]
            p0, p1 = p_vec[i], p_vec[i + 1]
            if p0 < tau and p1 < tau:
                total += dt
            elif p0 < tau and p1 >= tau:
                total += dt * (tau - p0) / (p1 - p0)
            elif p0 >= tau and p1 < tau:
                total += dt * (tau - p1) / (p0 - p1)
        return total

    def _conservative_interval_union_sub(t_vec: List[float], p_vec: List[float], tau: float) -> float:
        """
        Bound the interpolated duration by counting the full width of every
        interval with either endpoint strictly below tau.
        """
        total = 0.0
        for i in range(len(t_vec) - 1):
            if p_vec[i] < tau or p_vec[i + 1] < tau:
                total += t_vec[i + 1] - t_vec[i]
        return total

    dts = [ts[i + 1] - ts[i] for i in range(len(ts) - 1)]
    lin_nom = _piecewise_linear_sub(ts, ps, threshold_mmhg)
    lin_l95 = _piecewise_linear_sub(ts, p_low, threshold_mmhg)
    cons_upper_raw = _conservative_interval_union_sub(ts, p_low, threshold_mmhg)

    # V1 bound only rounded derived uncertainties. V2 binds the original
    # components, sensor traces, selected vector and the decision threshold.
    if not all(math.isfinite(u) for u in u95_per_pt):
        return {"valid": False, "error": "Non-finite derived uncertainty"}
    version = "GATE44_TRACE_V2"
    canonical_bytes = json.dumps({
        "version": version, "threshold_mmhg": threshold_mmhg,
        "times_h": times_h, "po2_mmhg": po2_mmhg,
        "uncertainty_mode": uncertainty_mode, "sensor_po2_u95_mmhg": sensor_po2_u95_mmhg,
        "po2_se_mmhg": po2_se_mmhg, "u95_per_pt": u95_per_pt, "source_trace": source_trace,
    }, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")

    return {
        "valid": True,
        "error": None,
        "n_samples": len(ts),
        "trace_start_h": ts[0],
        "trace_end_h": ts[-1],
        "trace_span_h": ts[-1] - ts[0],
        "max_intersample_gap_h": max(dts),
        "min_intersample_gap_h": min(dts),
        "uncertainty_mode": uncertainty_mode,
        "linear_crossing_nominal_h": round(lin_nom, 6),
        "linear_crossing_l95_h": round(lin_l95, 6),
        "conservative_upper_bound_raw_h": round(cons_upper_raw, 6),
        "conservative_upper_bound_h": _ceil_4(cons_upper_raw),
        "min_po2_nominal_mmhg": round(min(ps), 4),
        "min_po2_l95_raw_mmhg": round(min(p_low), 6),
        "min_po2_l95_mmhg": _floor_4(min(p_low)),
        "min_u95_mmhg": round(min(u95_per_pt), 6),
        "max_u95_mmhg": round(max(u95_per_pt), 6),
        "samples_below_15_nominal_count": sum(1 for p in ps if p < threshold_mmhg),
        "samples_below_15_l95_count": sum(1 for p in p_low if p < threshold_mmhg),
        "trace_digest_version": version,
        "trace_sha256": hashlib.sha256(canonical_bytes).hexdigest(),
    }


def evaluate_gate44_po2_excursion_cadence(
    payload: Any,
    side_contract: Optional[Dict[str, Any]] = None,
    *,
    run_gate31_co_check: bool = True,
) -> Dict[str, Any]:
    """
    Fail-closed adjudication of GATE-44 (DEC-148 / IIP-0067) for Route 1 CaO2 lots
    (Designs A and X), optionally co-enforcing GATE-31 (DEC-134) in the same pass.

    Exit codes:
      0 -> PASS_GATE_44_PO2_EXCURSION_CADENCE (or NOT_APPLICABLE_NON_CAO2_ROUTE)
      2 -> HOLD_GATE_44_CADENCE_PROVENANCE_OR_CO_GATE
      3 -> FAIL_HARD_STOP_GATE_44_PO2_EXCURSION_OR_FLOOR
    """
    if side_contract is None:
        side_contract = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))

    if not isinstance(payload, dict):
        return {
            "gate_id": GATE_ID,
            "contribution_id": CONTRIBUTION_ID,
            "decision_id": DECISION_ID,
            "verdict": "HOLD_DEC148_PO2_TRACE_MISSING_OR_MALFORMED",
            "exit_code": 2,
            "applicable": True,
            "release_authorizing": False,
            "hard_stops": [],
            "holds": ["HOLD_DEC148_PO2_TRACE_MISSING_OR_MALFORMED: payload must be a JSON object"],
            "diagnostics": {},
        }

    # Unconditionally reject non-finite (NaN/±Inf), oversized ints (>10**300), non-string dict keys, or unserializable payload values (incl. non-CaO2 routes & extra keys)
    try:
        _validate_strict_finite_json(payload, "payload")
        json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False)
    except (TypeError, ValueError) as exc:
        return {
            "gate_id": GATE_ID,
            "contribution_id": CONTRIBUTION_ID,
            "decision_id": DECISION_ID,
            "verdict": "HOLD_DEC148_NONFINITE_OR_UNSERIALIZABLE_PAYLOAD",
            "exit_code": 2,
            "applicable": True,
            "component_scope": "REJECTED_OR_HELD",
            "gate31_co_check_executed": False,
            "release_authorizing": False,
            "hard_stops": [],
            "holds": [f"HOLD_DEC148_NONFINITE_OR_UNSERIALIZABLE_PAYLOAD:{exc}"],
            "diagnostics": {},
        }

    scope = side_contract["applicable_product_scope"]
    applicable_designs = set(scope["applicable_designs"])
    applicable_routes = set(scope["applicable_routes"])
    excluded_designs = set(scope["excluded_non_cao2_designs"])
    canonical_non_cao2_ax_routes = set(
        scope.get(
            "canonical_non_cao2_routes_for_applicable_designs",
            [
                "ROUTE2_ZERO_CAO2_PASSIVE",
                "ROUTE_2_ZERO_CAO2_PASSIVE",
                "ROUTE2_ZERO_CAO2_DESIGN_A",
                "ROUTE2_ZERO_CAO2_DESIGN_X",
            ],
        )
    )

    # S3-LOW-06: Reject leading/trailing whitespace on design_family and product_route_id unconditionally (even under run_gate31_co_check=False)
    raw_design = payload.get("design_family")
    raw_route = payload.get("product_route_id")
    ws_errors: List[str] = []
    if isinstance(raw_design, str) and raw_design != raw_design.strip():
        ws_errors.append(f"HOLD_DEC148_WHITESPACE_PADDED_DESIGN_FAMILY: design_family={raw_design!r}")
    if isinstance(raw_route, str) and raw_route != raw_route.strip():
        ws_errors.append(f"HOLD_DEC148_WHITESPACE_PADDED_PRODUCT_ROUTE_ID: product_route_id={raw_route!r}")
    if ws_errors:
        return {
            "gate_id": GATE_ID,
            "contribution_id": CONTRIBUTION_ID,
            "decision_id": DECISION_ID,
            "verdict": ws_errors[0].split(":")[0],
            "exit_code": 2,
            "applicable": True,
            "component_scope": "REJECTED_OR_HELD",
            "gate31_co_check_executed": False,
            "release_authorizing": False,
            "hard_stops": [],
            "holds": ws_errors,
            "diagnostics": {"design_family": raw_design, "product_route_id": raw_route},
        }
    design = raw_design.upper() if isinstance(raw_design, str) else ""
    route = raw_route.upper() if isinstance(raw_route, str) else ""

    # REM-18: Canonical non-CaO2 route allowlist only (never accept spoofed ROUTE4_FAKE_BYPASS on Design A!)
    is_explicit_non_cao2_route = route in canonical_non_cao2_ax_routes
    if design in excluded_designs and route not in applicable_routes and not (
        "CAO2" in route and "ZERO_CAO2" not in route and "NON_CAO2" not in route
    ):
        return {
            "gate_id": GATE_ID,
            "contribution_id": CONTRIBUTION_ID,
            "decision_id": DECISION_ID,
            "verdict": "NOT_APPLICABLE_NON_CAO2_ROUTE",
            "exit_code": 0,
            "applicable": False,
            "component_scope": "NOT_APPLICABLE_NON_CAO2_ROUTE",
            "gate31_co_check_executed": False,
            "release_authorizing": None,
            "hard_stops": [],
            "holds": [],
            "diagnostics": {
                "design_family": design,
                "product_route_id": route,
                "note": "GATE-44 applies strictly to CaO2-bearing Route 1 assemblies in Designs A and X.",
            },
        }
    if design in applicable_designs and is_explicit_non_cao2_route:
        return {
            "gate_id": GATE_ID,
            "contribution_id": CONTRIBUTION_ID,
            "decision_id": DECISION_ID,
            "verdict": "NOT_APPLICABLE_NON_CAO2_ROUTE",
            "exit_code": 0,
            "applicable": False,
            "component_scope": "NOT_APPLICABLE_NON_CAO2_ROUTE",
            "gate31_co_check_executed": False,
            "release_authorizing": None,
            "hard_stops": [],
            "holds": [],
            "diagnostics": {
                "design_family": design,
                "product_route_id": route,
                "note": "GATE-44 applies strictly to CaO2-bearing Route 1 assemblies in Designs A and X.",
            },
        }

    if design not in applicable_designs or route not in applicable_routes:
        return {
            "gate_id": GATE_ID,
            "contribution_id": CONTRIBUTION_ID,
            "decision_id": DECISION_ID,
            "verdict": "HOLD_DEC148_UNDECLARED_DESIGN_OR_ROUTE",
            "exit_code": 2,
            "applicable": True,
            "component_scope": "REJECTED_OR_HELD",
            "gate31_co_check_executed": False,
            "release_authorizing": False,
            "hard_stops": [],
            "holds": [f"HOLD_DEC148_UNDECLARED_DESIGN_OR_ROUTE: design_family={design!r}, product_route_id={route!r}"],
            "diagnostics": {"design_family": design, "product_route_id": route},
        }

    req = side_contract["bpr14_trace_and_cadence_requirements"]
    hard_stops: List[str] = []
    holds: List[str] = []
    diag: Dict[str, Any] = {
        "design_family": design,
        "product_route_id": route,
        "lot_id": payload.get("lot_id"),
    }

    # Optional co-enforcement of Gate 31 (DEC-134) so one command checks both
    gate31_co_check_passed = False
    if run_gate31_co_check:
        g31_mod = _load_gate31_module()
        g31_res = g31_mod.evaluate_gate31_stage0_release_dec134(payload)
        # DEC-166: the DEC-134 component result never grants standalone release.
        gate31_co_check_passed = (
            g31_res.get("exit_code") == 0
            and g31_res.get("verdict") == "PASS_GATE_31_COUPLED_CAO2_LOT"
            and g31_res.get("policy_decision_id") == "DEC-134"
            and g31_res.get("authority_decision_id") == "DEC-166"
            and g31_res.get("authority_scope") == "COMPONENT_QUALIFICATION_ONLY"
            and g31_res.get("component_qualification_passed") is True
            and g31_res.get("release_authorizing") is False
        )
        diag["gate31_dec134_co_check"] = {
            "executed": True,
            "lot_id": payload.get("lot_id"),
            **{key: g31_res.get(key) for key in (
                "verdict", "exit_code", "policy_decision_id", "authority_decision_id",
                "authority_scope", "component_qualification_passed", "release_authorizing",
                "hard_stops", "holds",
            )},
        }
        if not gate31_co_check_passed and not (g31_res.get("hard_stops") or g31_res.get("holds")):
            holds.append("HOLD_GATE31_COMPONENT_QUALIFICATION_NOT_CONFIRMED")
        hard_stops.extend(g31_res.get("hard_stops", []))
        holds.extend(g31_res.get("holds", []))
    else:
        diag["gate31_dec134_co_check"] = {
            "executed": False,
            "note": "Gate 31 DEC-134 co-check skipped; result is strictly DIAGNOSTIC_TRACE_ONLY (release_authorizing=False).",
        }

    # REM-05 / ASTRA-02 / LOW-08 / S2-LOW-05 / S2-LOW-03: Bind lot/product/P05/observation provenance strictly (no silent strip or None bypass)
    obs_sha256: Optional[str] = None
    try:
        obs_sha256 = hashlib.sha256(
            json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode("utf-8")
        ).hexdigest()
    except (TypeError, ValueError) as exc:
        obs_sha256 = None
        holds.append(f"HOLD_DEC148_NONFINITE_OR_UNSERIALIZABLE_PAYLOAD:{exc}")

    raw_parent_lot = payload.get("lot_id")
    if isinstance(raw_parent_lot, str) and raw_parent_lot != raw_parent_lot.strip():
        hard_stops.append(f"FAIL_DEC148_LOT_ID_WHITESPACE_PADDED:lot_id={raw_parent_lot!r}")
    parent_lot_norm = raw_parent_lot.strip() if isinstance(raw_parent_lot, str) else ""

    default_pid_by_design = {"A": "ISLET1_DESIGN_A_V080_REF", "X": "ISLET1_DESIGN_X_V090"}
    allowed_pids_by_design = {
        "A": frozenset({"ISLET1_DESIGN_A_V080_REF", "ISLET1_DESIGN_A_V090_TBP_CANDIDATE"}),
        "X": frozenset({"ISLET1_DESIGN_X_V090", "ISLET1_DESIGN_X_V080_REF"}),
    }
    if "product_id" in payload:
        raw_pid = payload["product_id"]
        if not isinstance(raw_pid, str) or not raw_pid.strip():
            hard_stops.append(f"FAIL_DEC148_INVALID_PRODUCT_ID:product_id={raw_pid!r}")
            resolved_product_id = default_pid_by_design.get(str(design), "")
        elif raw_pid != raw_pid.strip():
            hard_stops.append(f"FAIL_DEC148_PRODUCT_ID_WHITESPACE_PADDED:product_id={raw_pid!r}")
            resolved_product_id = raw_pid.strip()
        elif str(design) in allowed_pids_by_design and raw_pid not in allowed_pids_by_design[str(design)]:
            hard_stops.append(f"FAIL_DEC148_DESIGN_PRODUCT_MISMATCH:design={design!r},product_id={raw_pid!r}")
            resolved_product_id = raw_pid
        else:
            resolved_product_id = raw_pid
    else:
        resolved_product_id = default_pid_by_design.get(str(design), "")

    p05_lot_bound = None
    p05_provenance = "INVALID"
    if "p05_lot_id" in payload:
        raw_p05_lot = payload["p05_lot_id"]
        if not isinstance(raw_p05_lot, str) or not raw_p05_lot.strip():
            hard_stops.append(f"FAIL_DEC148_P05_LOT_ID_MISMATCH:p05={raw_p05_lot!r},parent={parent_lot_norm!r}")
        elif raw_p05_lot != raw_p05_lot.strip():
            hard_stops.append(f"FAIL_DEC148_P05_LOT_ID_WHITESPACE_PADDED:p05={raw_p05_lot!r}")
        elif parent_lot_norm and raw_p05_lot != parent_lot_norm:
            hard_stops.append(f"FAIL_DEC148_P05_LOT_ID_MISMATCH:p05={raw_p05_lot!r},parent={parent_lot_norm!r}")
        else:
            p05_lot_bound = raw_p05_lot
            p05_provenance = "EXPLICIT"
    elif run_gate31_co_check:
        holds.insert(0, "HOLD_MISSING_P05_LOT_ID")
        p05_provenance = "MISSING"
    else:
        p05_lot_bound = parent_lot_norm
        p05_provenance = "INFERRED_DIAGNOSTIC_ONLY"
    if "obs_p05_microbead_volume_d99_um" in payload:
        p05_d99 = payload["obs_p05_microbead_volume_d99_um"]
        g31_d99 = payload.get("obs_microbead_volume_d99_um")
        if not _is_finite_real(p05_d99) or float(p05_d99) <= 0.0 or float(p05_d99) > 50.0:
            hard_stops.append(f"FAIL_DEC148_INVALID_OR_EXCEEDED_P05_MICROBEAD_D99:{p05_d99!r}")
        elif _is_finite_real(g31_d99) and abs(float(p05_d99) - float(g31_d99)) > 1e-3:
            hard_stops.append(
                f"FAIL_DEC148_P05_G31_D99_MISMATCH:p05={float(p05_d99):.4f},g31={float(g31_d99):.4f}"
            )

    # 1. Require po2_trace object
    trace = payload.get("po2_trace")
    if not isinstance(trace, dict):
        holds.append("HOLD_DEC148_PO2_TRACE_MISSING_OR_MALFORMED: missing required po2_trace object")
    else:
        # 2. Same-lot binding (reject whitespace padding on lot_id and po2_trace.lot_id)
        raw_trace_lot = trace.get("lot_id")
        if isinstance(raw_trace_lot, str) and raw_trace_lot != raw_trace_lot.strip():
            hard_stops.append(f"FAIL_DEC148_TRACE_LOT_ID_WHITESPACE_PADDED:trace_lot_id={raw_trace_lot!r}")
        parent_lot = raw_parent_lot.strip() if isinstance(raw_parent_lot, str) else ""
        trace_lot = raw_trace_lot.strip() if isinstance(raw_trace_lot, str) else ""
        if not parent_lot or not trace_lot:
            holds.append("HOLD_DEC148_PO2_TRACE_MISSING_LOT_ID: both lot_id and po2_trace.lot_id are required")
        elif parent_lot != trace_lot:
            hard_stops.append(f"FAIL_DEC148_TRACE_LOT_ID_MISMATCH:parent={parent_lot!r},trace={trace_lot!r}")

        # 3. Vascular midpoint branch parity (60.0 h authoritative per DEC-134)
        t50_trace = trace.get("vascular_midpoint_horizon_h")
        req_t50 = float(req["authoritative_vascular_midpoint_h"])
        if not _is_finite_real(t50_trace) or not math.isclose(float(t50_trace), req_t50, abs_tol=1e-6):
            holds.append(
                f"HOLD_DEC134_36H_IS_SENSITIVITY_ONLY_60H_PRIMARY_REQUIRED:trace_vascular_midpoint_h={t50_trace!r}"
            )

        # 4. Integration method & conservative rounding direction
        integ_method = trace.get("integration_method")
        if not isinstance(integ_method, str) or integ_method not in set(req["allowed_integration_methods"]):
            holds.append(f"HOLD_DEC148_INTEGRATION_OR_ROUNDING_POLICY_INVALID:integration_method={integ_method!r}")
        round_dir = trace.get("rounding_direction")
        if not isinstance(round_dir, str) or round_dir not in set(req["allowed_rounding_directions"]):
            holds.append(f"HOLD_DEC148_INTEGRATION_OR_ROUNDING_POLICY_INVALID:rounding_direction={round_dir!r}")

        # 5. Trace source declaration (measured required for release; model-derived allowed non-releasing with branch parity)
        src_cls = trace.get("trace_source_class")
        if not isinstance(src_cls, str) or src_cls not in set(req["allowed_trace_source_classes"]):
            holds.append(f"HOLD_DEC148_TRACE_SOURCE_UNDECLARED_OR_INVALID:trace_source_class={src_cls!r}")
        elif not isinstance(src_cls, str) or src_cls not in set(req["release_authorizing_trace_source_classes"]):
            holds.append(
                f"HOLD_DEC148_MODEL_DERIVED_TRACE_NON_RELEASING:trace_source_class={src_cls!r} "
                "(measured whole-assembly optode trace required for Stage-0 lot release)"
            )
            # Model-derived replays must still match the lot's declared t_half, delivery ratio, and 60 h branch
            btol = req["model_derived_branch_parity_tolerances"]
            m_th = trace.get("model_t_half_h")
            m_att = trace.get("model_o2_delivery_ratio")
            lot_th = payload.get("obs_cao2_release_half_life_h")
            lot_att = payload.get("obs_hour0_to_24h_o2_delivery_ratio")
            if not (_is_finite_real(m_th) and _is_finite_real(lot_th) and abs(float(m_th) - float(lot_th)) <= float(btol["t_half_h_abs_tol"])):
                holds.append(f"HOLD_DEC148_MODEL_TRACE_BRANCH_MISMATCH:model_t_half_h={m_th!r},lot_t_half_h={lot_th!r}")
            if not (_is_finite_real(m_att) and _is_finite_real(lot_att) and abs(float(m_att) - float(lot_att)) <= float(btol["o2_delivery_ratio_abs_tol"])):
                holds.append(
                    f"HOLD_DEC148_MODEL_TRACE_BRANCH_MISMATCH:model_o2_delivery_ratio={m_att!r},lot_o2_delivery_ratio={lot_att!r}"
                )

        # 6. Authoritative worst-face pO2 measurement site & coordinate (zero silent slab-mode default)
        coord_pol = req["authoritative_worst_face_po2_coordinate_policy"]
        site_cls = trace.get("measurement_site_class")
        z_coord = trace.get("measurement_coordinate_z_um")
        slab_mode = payload.get("reconciled_slab_geometry_mode")
        trace_slab_mode = trace.get("reconciled_slab_geometry_mode")
        if trace_slab_mode is not None and trace_slab_mode != slab_mode:
            holds.append(
                f"HOLD_DEC148_PO2_MEASUREMENT_SITE_NON_WORST_FACE:slab_mode_mismatch:"
                f"parent={slab_mode!r},trace={trace_slab_mode!r}"
            )
        z_bounds = (
            coord_pol["allowed_abs_z_um_by_slab_mode"].get(slab_mode)
            if isinstance(slab_mode, str)
            else None
        )
        adjudication_po2_vec = trace.get("po2_mmhg")
        diag["multisite_recomputed_min_used"] = False
        if not isinstance(site_cls, str) or site_cls not in set(coord_pol["allowed_site_classes"]):
            holds.append(f"HOLD_DEC148_PO2_MEASUREMENT_SITE_NON_WORST_FACE:site={site_cls!r}")
        else:
            if site_cls == "MULTI_SITE_TISSUE_BAND_WORST_FACE_MIN_TRACE":
                n_sens = trace.get("multi_site_sensor_count")
                min_sens = int(coord_pol["multi_site_min_sensor_count"])
                if not isinstance(n_sens, int) or isinstance(n_sens, bool) or n_sens < min_sens:
                    holds.append(
                        f"HOLD_DEC148_PO2_MEASUREMENT_SITE_NON_WORST_FACE:multi_site_sensor_count={n_sens!r} "
                        f"< {min_sens}"
                    )
                if trace.get("multi_site_aggregation") != "POINTWISE_MIN_ACROSS_SENSORS":
                    holds.append(
                        f"HOLD_DEC148_PO2_MEASUREMENT_SITE_NON_WORST_FACE:multi_site_aggregation="
                        f"{trace.get('multi_site_aggregation')!r} (GY-020 prohibits spatial averaging)"
                    )
                # REM-18: Reject pre-aggregated multi-site traces without individual sensor trace provenance
                raw_sens = trace.get("multi_site_sensor_traces")
                raw_times = trace.get("times_h")
                raw_po2 = trace.get("po2_mmhg")
                if (
                    not isinstance(raw_sens, list)
                    or not isinstance(n_sens, int)
                    or isinstance(n_sens, bool)
                    or len(raw_sens) != n_sens
                    or len(raw_sens) < min_sens
                ):
                    holds.append(
                        "HOLD_DEC148_MULTISITE_RAW_SENSOR_TRACES_MISSING:MULTI_SITE_TISSUE_BAND_WORST_FACE_MIN_TRACE "
                        "requires raw per-sensor multi_site_sensor_traces matching multi_site_sensor_count (pre-aggregated traces prohibited)."
                    )
                elif isinstance(raw_times, list) and isinstance(raw_po2, list) and len(raw_times) == len(raw_po2) and len(raw_times) >= 2:
                    seen_sids: set[str] = set()
                    sens_vecs: List[List[float]] = []
                    sens_ok = True
                    for s_idx, srow in enumerate(raw_sens):
                        if not isinstance(srow, dict):
                            sens_ok = False
                            break
                        sid = srow.get("sensor_id")
                        sz = srow.get("z_um")
                        sp = srow.get("po2_mmhg")
                        if (
                            not isinstance(sid, str)
                            or not sid.strip()
                            or sid != sid.strip()
                            or sid in seen_sids
                            or not _is_finite_real(sz)
                            or (z_bounds is not None and not (float(z_bounds[0]) - FLOAT_EPS <= abs(float(sz)) <= float(z_bounds[1]) + FLOAT_EPS))
                            or not isinstance(sp, list)
                            or len(sp) != len(raw_times)
                            or not all(_is_finite_real(v) and 0.0 <= float(v) <= MAX_PHYSICAL_PO2_MMHG for v in sp)
                        ):
                            sens_ok = False
                            break
                        seen_sids.add(sid)
                        sens_vecs.append([float(v) for v in sp])
                    if not sens_ok:
                        holds.append(
                            "HOLD_DEC148_MULTISITE_RAW_SENSOR_TRACES_INVALID:each sensor requires unique sensor_id, in-envelope z_um, and valid po2_mmhg vector."
                        )
                    else:
                        recomputed_min_vec = [
                            min(vec[t_i] for vec in sens_vecs) for t_i in range(len(raw_times))
                        ]
                        for t_i in range(len(raw_po2)):
                            if not _is_finite_real(raw_po2[t_i]):
                                holds.append(
                                    f"HOLD_DEC148_MULTISITE_RAW_SENSOR_TRACES_INVALID:non-finite submitted po2_mmhg at idx={t_i}"
                                )
                                sens_ok = False
                                break
                            expected_min = recomputed_min_vec[t_i]
                            if abs(float(raw_po2[t_i]) - expected_min) > 1e-4:
                                holds.append(
                                    f"HOLD_DEC148_MULTISITE_POINTWISE_MIN_MISMATCH:idx={t_i},submitted={float(raw_po2[t_i]):.4f},recomputed_min={expected_min:.4f}"
                                )
                                break
                        # R2-OXY-01: Adjudicate excursion & hard-floor metrics on the exact
                        # recomputed pointwise minimum from raw sensor traces so <= 1e-4 display
                        # rounding on submitted po2_mmhg can never mask a 15.0 or 10.0 mmHg crossing
                        # (nor induce a false hard stop when raw sensors stay above threshold).
                        adjudication_po2_vec = recomputed_min_vec
                        diag["multisite_recomputed_min_used"] = True
            if z_bounds is None or not _is_finite_real(z_coord):
                holds.append(
                    f"HOLD_DEC148_PO2_MEASUREMENT_SITE_NON_WORST_FACE:slab_mode={slab_mode!r},z_um={z_coord!r}"
                )
            else:
                abs_z = abs(float(z_coord))
                if not (float(z_bounds[0]) - FLOAT_EPS <= abs_z <= float(z_bounds[1]) + FLOAT_EPS):
                    holds.append(
                        f"HOLD_DEC148_PO2_MEASUREMENT_SITE_NON_WORST_FACE:abs_z_um={abs_z:.3f} "
                        f"outside [{z_bounds[0]}, {z_bounds[1]}] for {slab_mode}"
                    )

        # 7. Recompute trace metrics directly from (times_h, adjudication_po2_vec) + uncertainty
        metrics = compute_po2_trace_excursion_metrics(
            trace.get("times_h"),
            adjudication_po2_vec,
            threshold_mmhg=float(req["sub_15mmhg_threshold_mmhg"]),
            sensor_po2_u95_mmhg=trace.get("sensor_po2_u95_mmhg"),
            po2_se_mmhg=trace.get("po2_se_mmhg"),
            source_trace=trace,
        )
        diag["trace_metrics"] = metrics
        # Preserve the exact inputs required for the consumer's independent
        # diagnostic replay. Snapshot them so later edits cannot mutate a receipt.
        diag["trace_replay"] = json.loads(json.dumps({
            key: payload[key] for key in (
                "lot_id", "design_family", "product_route_id", "reconciled_slab_geometry_mode",
                "obs_po2_below_15mmhg_cumulative_h", "obs_po2_min_mmhg", "po2_trace",
                "obs_cao2_release_half_life_h", "obs_hour0_to_24h_o2_delivery_ratio",
                "p05_lot_id",
            ) if key in payload
        }, allow_nan=False))
        if not metrics.get("valid"):
            holds.append(f"HOLD_DEC148_PO2_TRACE_MISSING_OR_MALFORMED:{metrics.get('error')}")
        else:
            # Span check: must start at 0.0 h and cover at minimum [0.0, 72.0] h
            min_start = float(req.get("min_trace_start_h_min", 0.0))
            max_start = float(req["min_trace_start_h_max"])
            if (
                metrics["trace_start_h"] < min_start - FLOAT_EPS
                or metrics["trace_start_h"] > max_start + FLOAT_EPS
                or metrics["trace_end_h"] < float(req["min_trace_end_h"]) - FLOAT_EPS
            ):
                holds.append(
                    f"HOLD_DEC148_PO2_TRACE_SPAN_LT_72H:start={metrics['trace_start_h']:.3f},end={metrics['trace_end_h']:.3f}"
                )

            # Prevent zero- or sub-instrument-floor uncertainty gaming (e.g. u95=1e-5) on measured physical optode traces
            min_optode_u95 = float(req.get("min_measured_optode_u95_mmhg", MIN_MEASURED_OPTODE_U95_MMHG))
            max_optode_u95 = float(req.get("max_measured_optode_u95_mmhg", MAX_MEASURED_OPTODE_U95_MMHG))
            if (
                req.get("require_strictly_positive_uncertainty_on_measured_release", True)
                and src_cls in set(req["release_authorizing_trace_source_classes"])
            ):
                if metrics["min_u95_mmhg"] <= 0.0:
                    holds.append(
                        "HOLD_DEC148_MEASURED_TRACE_ZERO_UNCERTAINTY:"
                        "MEASURED_WHOLE_ASSEMBLY_OPTODE_TRACE requires strictly positive sensor_po2_u95_mmhg or per-sample po2_se_mmhg > 0"
                    )
                elif metrics["min_u95_mmhg"] < min_optode_u95 - FLOAT_EPS or metrics["max_u95_mmhg"] > max_optode_u95 + FLOAT_EPS:
                    holds.append(
                        f"HOLD_DEC148_MEASURED_TRACE_UNREALISTIC_UNCERTAINTY:"
                        f"min_u95={metrics['min_u95_mmhg']:.6f},max_u95={metrics['max_u95_mmhg']:.6f} "
                        f"outside physical optode calibration envelope [{min_optode_u95:.2f}, {max_optode_u95:.1f}] mmHg"
                    )

            # Uniform cadence check: max inter-sample gap <= 1.0 h
            max_gap = float(metrics["max_intersample_gap_h"])
            if max_gap > float(req["max_intersample_gap_h"]) + FLOAT_EPS:
                holds.append(
                    f"HOLD_DEC134_EXCURSION_CADENCE_UNSPECIFIED_OR_TOO_COARSE:max_gap_h={max_gap:.4f} > {req['max_intersample_gap_h']}"
                )

            # Mandatory provenance summary fields (Ask 5: reject omission OR mismatch)
            if "declared_n_samples" not in trace or trace["declared_n_samples"] is None:
                holds.append("HOLD_DEC148_TRACE_PROVENANCE_METADATA_MISSING:declared_n_samples")
            else:
                dn = trace["declared_n_samples"]
                if not isinstance(dn, int) or isinstance(dn, bool) or dn != metrics["n_samples"]:
                    holds.append(f"HOLD_DEC148_TRACE_PROVENANCE_METADATA_MISMATCH:declared_n_samples={dn!r},actual={metrics['n_samples']}")

            if "declared_max_intersample_gap_h" not in trace or trace["declared_max_intersample_gap_h"] is None:
                holds.append("HOLD_DEC148_TRACE_PROVENANCE_METADATA_MISSING:declared_max_intersample_gap_h")
            else:
                dg = trace["declared_max_intersample_gap_h"]
                if not _is_finite_real(dg) or abs(float(dg) - max_gap) > 1e-4:
                    holds.append(f"HOLD_DEC148_TRACE_PROVENANCE_METADATA_MISMATCH:declared_max_gap={dg!r},actual={max_gap:.4f}")

            if "declared_start_h" not in trace or trace["declared_start_h"] is None:
                holds.append("HOLD_DEC148_TRACE_PROVENANCE_METADATA_MISSING:declared_start_h")
            else:
                ds = trace["declared_start_h"]
                if not _is_finite_real(ds) or abs(float(ds) - metrics["trace_start_h"]) > 1e-4:
                    holds.append(f"HOLD_DEC148_TRACE_PROVENANCE_METADATA_MISMATCH:declared_start_h={ds!r},actual={metrics['trace_start_h']:.4f}")

            if "declared_end_h" not in trace or trace["declared_end_h"] is None:
                holds.append("HOLD_DEC148_TRACE_PROVENANCE_METADATA_MISSING:declared_end_h")
            else:
                de = trace["declared_end_h"]
                if not _is_finite_real(de) or abs(float(de) - metrics["trace_end_h"]) > 1e-4:
                    holds.append(f"HOLD_DEC148_TRACE_PROVENANCE_METADATA_MISMATCH:declared_end_h={de!r},actual={metrics['trace_end_h']:.4f}")

            # Adjudicate BOTH BPR-14 hard stops directly from the recomputed conservative bounds
            cap_h = float(req["sub_15mmhg_cumulative_excursion_cap_h"])
            floor_mmhg = float(req["hard_hypoxia_floor_mmhg"])
            if metrics["conservative_upper_bound_h"] > cap_h + FLOAT_EPS:
                hard_stops.append(
                    f"FAIL_DEC134_PO2_BELOW_15MMHG_EXCURSION_EXCEEDS_4H_CAP:"
                    f"conservative_upper_h={metrics['conservative_upper_bound_h']:.4f},"
                    f"linear_l95_h={metrics['linear_crossing_l95_h']:.4f},"
                    f"linear_nominal_h={metrics['linear_crossing_nominal_h']:.4f}"
                )
            if metrics["min_po2_l95_mmhg"] < floor_mmhg - FLOAT_EPS:
                hard_stops.append(
                    f"FAIL_DEC134_PO2_MIN_BREACHES_10MMHG_HARD_FLOOR:"
                    f"min_po2_l95_mmhg={metrics['min_po2_l95_mmhg']:.4f},"
                    f"min_po2_nominal_mmhg={metrics['min_po2_nominal_mmhg']:.4f}"
                )

            # Bind parent payload scalars to trace-recomputed conservative values
            tol_h = float(req["adjudication_basis"]["scalar_parity_tolerance_h"])
            tol_p = float(req["adjudication_basis"]["scalar_parity_tolerance_mmhg"])
            sub_h = payload.get("obs_po2_below_15mmhg_cumulative_h")
            sub_min = payload.get("obs_po2_min_mmhg")
            if not _is_finite_real(sub_h) or abs(float(sub_h) - metrics["conservative_upper_bound_h"]) > tol_h:
                holds.append(
                    f"HOLD_DEC148_TRACE_SCALAR_MISMATCH:submitted_sub15_h={sub_h!r},"
                    f"recomputed_conservative_upper_h={metrics['conservative_upper_bound_h']:.4f}"
                )
            if not _is_finite_real(sub_min) or abs(float(sub_min) - metrics["min_po2_l95_mmhg"]) > tol_p:
                holds.append(
                    f"HOLD_DEC148_TRACE_SCALAR_MISMATCH:submitted_po2_min={sub_min!r},"
                    f"recomputed_min_po2_l95={metrics['min_po2_l95_mmhg']:.4f}"
                )

    # Deduplicate preserving order
    hard_stops = list(dict.fromkeys(hard_stops))
    holds = list(dict.fromkeys(holds))

    common_meta: Dict[str, Any] = {
        "p05_lot_id": p05_lot_bound, "p05_lot_id_provenance": p05_provenance,
    }
    if parent_lot_norm:
        common_meta["lot_id"] = parent_lot_norm
    if resolved_product_id:
        common_meta["product_id"] = resolved_product_id
    if obs_sha256 is not None:
        common_meta["observation_sha256"] = obs_sha256

    if hard_stops:
        return {
            "gate_id": GATE_ID,
            "contribution_id": CONTRIBUTION_ID,
            "decision_id": DECISION_ID,
            **common_meta,
            "verdict": "FAIL_HARD_STOP_GATE_44_PO2_EXCURSION_OR_FLOOR",
            "exit_code": 3,
            "applicable": True,
            "component_scope": "COUPLED_GATE31_AND_GATE44_RELEASE" if run_gate31_co_check else "DIAGNOSTIC_TRACE_ONLY",
            "gate31_co_check_executed": bool(run_gate31_co_check),
            "release_authorizing": False,
            "hard_stops": hard_stops,
            "holds": holds,
            "diagnostics": diag,
        }
    if holds:
        return {
            "gate_id": GATE_ID,
            "contribution_id": CONTRIBUTION_ID,
            "decision_id": DECISION_ID,
            **common_meta,
            "verdict": holds[0].split(":")[0],
            "exit_code": 2,
            "applicable": True,
            "component_scope": "COUPLED_GATE31_AND_GATE44_RELEASE" if run_gate31_co_check else "DIAGNOSTIC_TRACE_ONLY",
            "gate31_co_check_executed": bool(run_gate31_co_check),
            "release_authorizing": False,
            "hard_stops": [],
            "holds": holds,
            "diagnostics": diag,
        }
    # REM-05 / ASTRA-02: Skipping Gate-31 co-check MUST NEVER return release_authorizing=True!
    if not run_gate31_co_check:
        return {
            "gate_id": GATE_ID,
            "contribution_id": CONTRIBUTION_ID,
            "decision_id": DECISION_ID,
            **common_meta,
            "verdict": "PASS_GATE_44_DIAGNOSTIC_TRACE_ONLY",
            "exit_code": 0,
            "applicable": True,
            "component_scope": "DIAGNOSTIC_TRACE_ONLY",
            "gate31_co_check_executed": False,
            "release_authorizing": False,
            "hard_stops": [],
            "holds": [],
            "diagnostics": diag,
        }
    return {
        "gate_id": GATE_ID,
        "contribution_id": CONTRIBUTION_ID,
        "decision_id": DECISION_ID,
        **common_meta,
        "verdict": "PASS_GATE_44_PO2_EXCURSION_CADENCE",
        "exit_code": 0,
        "applicable": True,
        "component_scope": "COUPLED_GATE31_AND_GATE44_RELEASE",
        "gate31_co_check_executed": True,
        "gate31_co_check_passed": gate31_co_check_passed,
        "release_authorizing": bool(gate31_co_check_passed),
        "gate31_lot_id": parent_lot_norm,
        "hard_stops": [],
        "holds": [],
        "diagnostics": diag,
    }


def build_reference_passing_gate44_lot() -> Dict[str, Any]:
    """Historical synthetic control. Trace passes in isolation, measured geometry remains held."""
    g31 = _load_gate31_module()
    base = dict(g31._reference_dec134_stage0_release_lot_fixture())
    # Hourly measured worst-face trace modeled on the passing 68 h / 1.00x 60 h control
    # (nominal min = 16.65 mmHg, sensor_po2_u95 = 0.50 mmHg -> min L95 = 16.15 mmHg, 0.0 h < 15.0)
    ts = [float(h) for h in range(73)]
    ps = [
        round(19.36 - 2.71 * math.sin(math.pi * min(h, 60.0) / 72.0) if h <= 60 else 17.80 + 0.04 * (h - 60), 4)
        for h in range(73)
    ]
    # Shift exact minimum to 16.65 so with u95=0.50, min_po2_l95 == 16.15 matches DEC-134 fixture
    min_raw = min(ps)
    ps = [round(p - min_raw + 16.65, 4) for p in ps]
    base["p05_lot_id"] = base["lot_id"]
    base["obs_po2_below_15mmhg_cumulative_h"] = 0.0
    base["obs_po2_min_mmhg"] = 16.15
    base["po2_trace"] = {
        "lot_id": base["lot_id"],
        "vascular_midpoint_horizon_h": 60.0,
        "trace_source_class": "MEASURED_WHOLE_ASSEMBLY_OPTODE_TRACE",
        "integration_method": "PIECEWISE_LINEAR_CROSSING_WITH_CONSERVATIVE_INTERVAL_UNION_UPPER_BOUND",
        "rounding_direction": "CONSERVATIVE_CEIL_UPPER_BOUND",
        "measurement_site_class": "WORST_FACE_INNER_CLUSTER_POLE_NON_BEAD_HEMISPHERE",
        "measurement_coordinate_z_um": -97.5,
        "sensor_po2_u95_mmhg": 0.50,
        "declared_n_samples": len(ts),
        "declared_start_h": 0.0,
        "declared_end_h": 72.0,
        "declared_max_intersample_gap_h": 1.0,
        "times_h": ts,
        "po2_mmhg": ps,
    }
    return base


def run_self_tests(side_contract: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Run 25 deterministic adversarial self-tests covering all IIP-0067 asks & red-team edge cases."""
    results: List[Dict[str, Any]] = []
    g31 = _load_gate31_module()

    def _rec(name: str, ok: bool, detail: str) -> None:
        results.append({"test": name, "passed": bool(ok), "detail": detail})

    base = build_reference_passing_gate44_lot()

    def geometry_only(result: Dict[str, Any]) -> bool:
        return (result["exit_code"] == 2 and result["holds"] == [g31.GEOMETRY_HOLD]
                and result["release_authorizing"] is False and result["hard_stops"] == [])

    # The trace control clears cadence independently of the standing geometry hold.
    r1 = evaluate_gate44_po2_excursion_cadence(base, side_contract)
    _rec("T01_reference_route1_design_x_passes", geometry_only(r1), r1["verdict"])

    # T02: Reference Route 1 Design A trace clears cadence only
    r2 = evaluate_gate44_po2_excursion_cadence({**base, "design_family": "A"}, side_contract)
    _rec("T02_reference_route1_design_a_passes", geometry_only(r2), r2["verdict"])

    # T03: Non-CaO2 Design B/Z and Design X Route 2 cleanly return NOT_APPLICABLE_NON_CAO2_ROUTE
    r3b = evaluate_gate44_po2_excursion_cadence({"design_family": "B", "product_route_id": "ROUTE2_ZERO_CAO2_DESIGN_B"}, side_contract)
    r3z = evaluate_gate44_po2_excursion_cadence({"design_family": "Z", "product_route_id": "ROUTE2_ZERO_CAO2_DESIGN_Z"}, side_contract)
    r3x2 = evaluate_gate44_po2_excursion_cadence({"design_family": "X", "product_route_id": "ROUTE2_ZERO_CAO2_PASSIVE"}, side_contract)
    _rec(
        "T03_non_cao2_designs_not_applicable",
        r3b["verdict"] == "NOT_APPLICABLE_NON_CAO2_ROUTE"
        and r3z["verdict"] == "NOT_APPLICABLE_NON_CAO2_ROUTE"
        and r3x2["verdict"] == "NOT_APPLICABLE_NON_CAO2_ROUTE"
        and r3b["applicable"] is False,
        f"B={r3b['verdict']}, Z={r3z['verdict']}, X_R2={r3x2['verdict']}",
    )

    # T04: Bare DEC-134 scalar lot WITHOUT po2_trace passes legacy GATE-31 but is BLOCKED by GATE-44
    legacy_bare = dict(g31._reference_dec134_stage0_release_lot_fixture())
    legacy_g31 = g31.evaluate_gate31_stage0_release_dec134(legacy_bare)
    r4 = evaluate_gate44_po2_excursion_cadence(legacy_bare, side_contract)
    _rec(
        "T04_legacy_bare_scalar_blocked_by_gate44",
        legacy_g31["component_qualification_passed"] is False and geometry_only(legacy_g31)
        and legacy_g31["release_authorizing"] is False
        and r4["exit_code"] == 2
        and r4["release_authorizing"] is False
        and any("HOLD_DEC148_PO2_TRACE_MISSING_OR_MALFORMED" in h for h in r4["holds"]),
        f"legacy_g31={legacy_g31['verdict']} -> gate44={r4['verdict']}",
    )

    # T05: Live FVM decimation proof (interior 64 h / 0.80x on 60 h branch):
    # Daily 0/24/48/72 h schedule with realistic 0.05 mmHg optode U95 reports 0.0 h (15.0156 min L95 > 15.0)
    # -> legacy GATE-31 passes, GATE-44 blocks!
    daily_64_80 = dict(base)
    daily_64_80["obs_cao2_release_half_life_h"] = 64.0
    daily_64_80["obs_hour0_to_24h_o2_delivery_ratio"] = 0.80
    daily_64_80["o2_delivery_basis"] = {
        **base["o2_delivery_basis"],
        "cumulative_mmol": [0.0, 0.80 * g31.NOMINAL_24H_MMOL, 0.31 * g31.GROSS_72H_MMOL],
    }
    daily_64_80["obs_paired_blocks"] = [
        {"limited_h": 62.0, "open_sink_h": 44.5},
        {"limited_h": 63.2, "open_sink_h": 45.8},
        {"limited_h": 64.0, "open_sink_h": 46.4},
        {"limited_h": 64.5, "open_sink_h": 47.0},
        {"limited_h": 65.1, "open_sink_h": 47.4},
        {"limited_h": 65.2, "open_sink_h": 47.9},
    ]
    daily_64_80["obs_po2_below_15mmhg_cumulative_h"] = 0.0
    daily_64_80["obs_po2_min_mmhg"] = 15.0156
    daily_64_80["po2_trace"] = {
        **base["po2_trace"],
        "sensor_po2_u95_mmhg": 0.05,
        "times_h": [0.0, 24.0, 48.0, 72.0],
        "po2_mmhg": [17.6768, 15.4066, 15.0656, 18.6705],
        "declared_n_samples": 4,
        "declared_max_intersample_gap_h": 24.0,
    }
    legacy_daily = g31.evaluate_gate31_stage0_release_dec134(daily_64_80)
    r5 = evaluate_gate44_po2_excursion_cadence(daily_64_80, side_contract)
    _rec(
        "T05_fvm_interior_64h_0p80_daily_decimation_blocked",
        legacy_daily["component_qualification_passed"] is False and geometry_only(legacy_daily)
        and legacy_daily["release_authorizing"] is False
        and r5["exit_code"] == 2
        and r5["release_authorizing"] is False
        and any("HOLD_DEC134_EXCURSION_CADENCE_UNSPECIFIED_OR_TOO_COARSE" in h for h in r5["holds"]),
        f"legacy_g31={legacy_daily['verdict']} -> gate44={r5['verdict']}",
    )

    # T06: Same interior 64 h / 0.80x lot at 1.0 h resolution triggers HARD STOP (> 4.0 h cap)
    anchor_64 = {0: 17.6768, 12: 16.4029, 24: 15.4066, 29: 15.0658, 30: 15.0073, 31: 14.9525, 36: 14.7499, 40: 14.7017, 46: 14.9062, 47: 14.9798, 48: 15.0656, 60: 16.8886, 72: 18.6705}
    ak = sorted(anchor_64.keys())
    ps_64_1h: List[float] = []
    for h in range(73):
        if h in anchor_64:
            ps_64_1h.append(anchor_64[h])
        else:
            hi_i = next(i for i in range(len(ak)) if ak[i] > h)
            t0, t1 = ak[hi_i - 1], ak[hi_i]
            p0, p1 = anchor_64[t0], anchor_64[t1]
            ps_64_1h.append(round(p0 + (p1 - p0) * (h - t0) / (t1 - t0), 4))
    full_64_80 = dict(daily_64_80)
    full_64_80["po2_trace"] = {
        **base["po2_trace"],
        "sensor_po2_u95_mmhg": 0.05,
        "times_h": [float(h) for h in range(73)],
        "po2_mmhg": ps_64_1h,
        "declared_n_samples": 73,
        "declared_max_intersample_gap_h": 1.0,
    }
    r6 = evaluate_gate44_po2_excursion_cadence(full_64_80, side_contract)
    tm6 = r6["diagnostics"]["trace_metrics"]
    _rec(
        "T06_fvm_interior_64h_0p80_hourly_hard_stop",
        r6["exit_code"] == 3
        and r6["release_authorizing"] is False
        and 17.0 <= tm6["linear_crossing_nominal_h"] <= 17.3
        and tm6["conservative_upper_bound_h"] >= 18.0
        and any("FAIL_DEC134_PO2_BELOW_15MMHG_EXCURSION_EXCEEDS_4H_CAP" in x for x in r6["hard_stops"]),
        f"lin_nom={tm6['linear_crossing_nominal_h']:.3f}h, cons_l95={tm6['conservative_upper_bound_h']:.3f}h -> {r6['verdict']}",
    )

    # T07: Boundary cadence test: max_gap = 1.000 h passes vs max_gap = 1.001 h fails closed
    ts_bad_gap = [float(h) for h in range(73)]
    ts_bad_gap[20] = 20.001
    bad_gap_lot = dict(base, po2_trace={**base["po2_trace"], "times_h": ts_bad_gap, "declared_max_intersample_gap_h": 1.001})
    r7 = evaluate_gate44_po2_excursion_cadence(bad_gap_lot, side_contract)
    _rec(
        "T07_cadence_boundary_1p001h_blocked",
        r7["exit_code"] == 2 and any("HOLD_DEC134_EXCURSION_CADENCE_UNSPECIFIED_OR_TOO_COARSE" in h for h in r7["holds"]),
        r7["verdict"],
    )

    # T08: Under-spanning trace (0..71.5 h) fails closed
    short_lot = dict(
        base,
        po2_trace={
            **base["po2_trace"],
            "times_h": [float(h) for h in range(72)],
            "po2_mmhg": base["po2_trace"]["po2_mmhg"][:72],
            "declared_n_samples": 72,
            "declared_end_h": 71.0,
        },
    )
    r8 = evaluate_gate44_po2_excursion_cadence(short_lot, side_contract)
    _rec("T08_under_span_71h_blocked", r8["exit_code"] == 2 and any("HOLD_DEC148_PO2_TRACE_SPAN_LT_72H" in h for h in r8["holds"]), r8["verdict"])

    # T09: Post-72h dip in an extended 96-h trace is still caught (cumulative over full trace!)
    ext_ts = [float(h) for h in range(97)]
    ext_ps = list(base["po2_trace"]["po2_mmhg"]) + [14.0] * 6 + [17.0] * 18
    ext_lot = dict(
        base,
        po2_trace={
            **base["po2_trace"],
            "times_h": ext_ts,
            "po2_mmhg": ext_ps,
            "declared_n_samples": 97,
            "declared_end_h": 96.0,
        },
    )
    r9 = evaluate_gate44_po2_excursion_cadence(ext_lot, side_contract)
    _rec(
        "T09_extended_96h_post72h_dip_caught_hard_stop",
        r9["exit_code"] == 3 and any("FAIL_DEC134_PO2_BELOW_15MMHG_EXCURSION_EXCEEDS_4H_CAP" in x for x in r9["hard_stops"]),
        f"cons={r9['diagnostics']['trace_metrics']['conservative_upper_bound_h']}h -> {r9['verdict']}",
    )

    # T10: Conservative upper bound catches convex/uncertainty breach when nominal passes
    # Nominal dips to 15.2 mmHg for 6 h, sensor_po2_u95 = 0.50 -> L95 dips to 14.7 mmHg for 6 h -> HARD STOP!
    unc_ps = list(base["po2_trace"]["po2_mmhg"])
    for h in range(20, 26):
        unc_ps[h] = 15.20
    unc_lot = dict(base, po2_trace={**base["po2_trace"], "po2_mmhg": unc_ps, "sensor_po2_u95_mmhg": 0.50})
    r10 = evaluate_gate44_po2_excursion_cadence(unc_lot, side_contract)
    tm10 = r10["diagnostics"]["trace_metrics"]
    _rec(
        "T10_l95_uncertainty_envelope_hard_stop",
        r10["exit_code"] == 3 and tm10["linear_crossing_nominal_h"] == 0.0 and tm10["conservative_upper_bound_h"] > 4.0,
        f"nom={tm10['linear_crossing_nominal_h']}h, cons_l95={tm10['conservative_upper_bound_h']}h -> {r10['verdict']}",
    )

    # T11: L95 hard hypoxia floor catches nominal 10.20 mmHg with u95 = 0.50 -> L95 = 9.70 < 10.0 HARD STOP!
    floor_ps = list(base["po2_trace"]["po2_mmhg"])
    floor_ps[30] = 10.20
    floor_lot = dict(base, obs_po2_min_mmhg=10.20, po2_trace={**base["po2_trace"], "po2_mmhg": floor_ps, "sensor_po2_u95_mmhg": 0.50})
    r11 = evaluate_gate44_po2_excursion_cadence(floor_lot, side_contract)
    _rec(
        "T11_l95_hypoxia_floor_lt_10mmhg_hard_stop",
        r11["exit_code"] == 3 and any("FAIL_DEC134_PO2_MIN_BREACHES_10MMHG_HARD_FLOOR" in x for x in r11["hard_stops"]),
        f"min_l95={r11['diagnostics']['trace_metrics']['min_po2_l95_mmhg']} -> {r11['verdict']}",
    )

    # T12: Model-derived trace is non-releasing AND enforces branch parity
    mod_lot = dict(
        base,
        po2_trace={
            **base["po2_trace"],
            "trace_source_class": "MODEL_DERIVED_3D_FVM_REPLAY",
            "model_t_half_h": 68.0,  # mismatch vs lot 52.0 h!
            "model_o2_delivery_ratio": 0.90,
        },
    )
    r12 = evaluate_gate44_po2_excursion_cadence(mod_lot, side_contract)
    _rec(
        "T12_model_derived_non_releasing_and_branch_parity",
        r12["exit_code"] == 2
        and any("HOLD_DEC148_MODEL_DERIVED_TRACE_NON_RELEASING" in h for h in r12["holds"])
        and any("HOLD_DEC148_MODEL_TRACE_BRANCH_MISMATCH" in h for h in r12["holds"]),
        f"holds={len(r12['holds'])}",
    )

    # T13: Benign outer pouch wall coordinate (z = 192.5 um) rejected
    benign_lot = dict(
        base,
        po2_trace={
            **base["po2_trace"],
            "measurement_site_class": "POUCH_OUTER_WALL_BOUNDARY",
            "measurement_coordinate_z_um": 192.5,
        },
    )
    r13 = evaluate_gate44_po2_excursion_cadence(benign_lot, side_contract)
    _rec(
        "T13_benign_outer_wall_site_blocked",
        r13["exit_code"] == 2 and any("HOLD_DEC148_PO2_MEASUREMENT_SITE_NON_WORST_FACE" in h for h in r13["holds"]),
        r13["verdict"],
    )

    # T14: Out-of-envelope z coordinate (z = 150 um) on allowed site class rejected
    bad_z_lot = dict(base, po2_trace={**base["po2_trace"], "measurement_coordinate_z_um": 150.0})
    r14 = evaluate_gate44_po2_excursion_cadence(bad_z_lot, side_contract)
    _rec(
        "T14_out_of_envelope_z_coord_blocked",
        r14["exit_code"] == 2 and any("HOLD_DEC148_PO2_MEASUREMENT_SITE_NON_WORST_FACE" in h for h in r14["holds"]),
        r14["verdict"],
    )

    # T15: Multi-site sensor mode passes with >= 3 raw per-sensor traces & pointwise min, fails on spatial mean
    ms_ps = list(base["po2_trace"]["po2_mmhg"])
    ms_pass_lot = dict(
        base,
        po2_trace={
            **base["po2_trace"],
            "measurement_site_class": "MULTI_SITE_TISSUE_BAND_WORST_FACE_MIN_TRACE",
            "multi_site_sensor_count": 3,
            "multi_site_aggregation": "POINTWISE_MIN_ACROSS_SENSORS",
            "measurement_coordinate_z_um": 92.5,
            "multi_site_sensor_traces": [
                {"sensor_id": "OPT-S1", "z_um": -92.5, "po2_mmhg": ms_ps},
                {"sensor_id": "OPT-S2", "z_um": 92.5, "po2_mmhg": [round(p + 0.4, 4) for p in ms_ps]},
                {"sensor_id": "OPT-S3", "z_um": -95.0, "po2_mmhg": [round(p + 0.8, 4) for p in ms_ps]},
            ],
        },
    )
    ms_mean_lot = dict(ms_pass_lot, po2_trace={**ms_pass_lot["po2_trace"], "multi_site_aggregation": "SPATIAL_MEAN"})
    r15p = evaluate_gate44_po2_excursion_cadence(ms_pass_lot, side_contract)
    r15f = evaluate_gate44_po2_excursion_cadence(ms_mean_lot, side_contract)
    _rec(
        "T15_multisite_pointwise_min_passes_spatial_mean_blocked",
        geometry_only(r15p) and r15f["exit_code"] == 2 and len(r15f["holds"]) > 1,
        f"min={r15p['verdict']}, mean={r15f['verdict']}",
    )

    # T16: Tampered / inconsistent parent scalar vs trace blocked
    tamper_lot = dict(base, obs_po2_min_mmhg=18.50)
    r16 = evaluate_gate44_po2_excursion_cadence(tamper_lot, side_contract)
    _rec(
        "T16_scalar_vs_trace_mismatch_blocked",
        r16["exit_code"] == 2 and any("HOLD_DEC148_TRACE_SCALAR_MISMATCH" in h for h in r16["holds"]),
        r16["verdict"],
    )

    # T17: Non-monotonic timestamps, boolean masquerading as float, and missing uncertainty all rejected
    dup_ts = list(base["po2_trace"]["times_h"])
    dup_ts[10] = dup_ts[9]
    r17a = compute_po2_trace_excursion_metrics(dup_ts, base["po2_trace"]["po2_mmhg"], sensor_po2_u95_mmhg=0.5)
    bool_ps = list(base["po2_trace"]["po2_mmhg"])
    bool_ps[5] = True  # type: ignore[assignment]
    r17b = compute_po2_trace_excursion_metrics(base["po2_trace"]["times_h"], bool_ps, sensor_po2_u95_mmhg=0.5)
    r17c = compute_po2_trace_excursion_metrics(base["po2_trace"]["times_h"], base["po2_trace"]["po2_mmhg"])
    _rec(
        "T17_duplicate_ts_bool_and_missing_uncertainty_rejected",
        (not r17a["valid"]) and (not r17b["valid"]) and (not r17c["valid"]),
        f"dup={r17a['valid']}, bool={r17b['valid']}, no_unc={r17c['valid']}",
    )

    # T18: Cross-lot trace_id mismatch triggers hard stop (exit 3)
    cross_lot = dict(base, po2_trace={**base["po2_trace"], "lot_id": "LOT-OTHER-999"})
    r18 = evaluate_gate44_po2_excursion_cadence(cross_lot, side_contract)
    _rec(
        "T18_cross_lot_trace_id_hard_stop",
        r18["exit_code"] == 3 and any("FAIL_DEC148_TRACE_LOT_ID_MISMATCH" in x for x in r18["hard_stops"]),
        r18["verdict"],
    )

    # T19: Omitting mandatory provenance metadata (Ask 5) fails closed
    omit_prov_trace = dict(base["po2_trace"])
    omit_prov_trace.pop("declared_max_intersample_gap_h")
    r19 = evaluate_gate44_po2_excursion_cadence({**base, "po2_trace": omit_prov_trace}, side_contract)
    _rec(
        "T19_missing_provenance_metadata_blocked",
        r19["exit_code"] == 2 and any("HOLD_DEC148_TRACE_PROVENANCE_METADATA_MISSING" in h for h in r19["holds"]),
        r19["verdict"],
    )

    # T20: Zero-uncertainty gaming on MEASURED release trace is blocked
    zero_unc_lot = dict(base, obs_po2_min_mmhg=16.65, po2_trace={**base["po2_trace"], "sensor_po2_u95_mmhg": 0.0})
    r20 = evaluate_gate44_po2_excursion_cadence(zero_unc_lot, side_contract)
    _rec(
        "T20_zero_uncertainty_on_measured_release_blocked",
        r20["exit_code"] == 2 and any("HOLD_DEC148_MEASURED_TRACE_ZERO_UNCERTAINTY" in h for h in r20["holds"]),
        r20["verdict"],
    )

    # T21: Negative pre-implant timestamp rejected cleanly
    neg_ts = [-1.0] + [float(h) for h in range(73)]
    neg_ps = [17.0] + list(base["po2_trace"]["po2_mmhg"])
    r21 = compute_po2_trace_excursion_metrics(neg_ts, neg_ps, sensor_po2_u95_mmhg=0.5)
    _rec(
        "T21_negative_preimplant_timestamp_rejected",
        (not r21["valid"]) and ("Negative" in str(r21["error"])),
        str(r21["error"]),
    )

    # T22: Canonical FIXED_350UM_2X105UM_BANDS mode accepts |z|=85 um and rejects |z|=105 um; missing slab mode fails closed
    lot_350_ok = dict(
        base,
        product_route_id="ROUTE_1_CAO2_350UM_COMPRESSED_PLANAR_BARRIER",
        reconciled_slab_geometry_mode="FIXED_350UM_2X105UM_BANDS",
        po2_trace={**base["po2_trace"], "measurement_coordinate_z_um": -85.0},
    )
    lot_350_bad_z = dict(
        base,
        product_route_id="ROUTE_1_CAO2_350UM_COMPRESSED_PLANAR_BARRIER",
        reconciled_slab_geometry_mode="FIXED_350UM_2X105UM_BANDS",
        po2_trace={**base["po2_trace"], "measurement_coordinate_z_um": 105.0},
    )
    lot_no_slab = dict(base)
    lot_no_slab.pop("reconciled_slab_geometry_mode", None)
    r22_ok = evaluate_gate44_po2_excursion_cadence(lot_350_ok, side_contract)
    r22_bad = evaluate_gate44_po2_excursion_cadence(lot_350_bad_z, side_contract)
    r22_miss = evaluate_gate44_po2_excursion_cadence(lot_no_slab, side_contract, run_gate31_co_check=False)
    _rec(
        "T22_fixed_350um_slab_mode_and_no_silent_default",
        geometry_only(r22_ok) and r22_bad["exit_code"] == 2 and any("NON_WORST_FACE" in h for h in r22_bad["holds"]) and r22_miss["exit_code"] == 2,
        f"350_ok={r22_ok['exit_code']}, 350_bad_z={r22_bad['exit_code']}, missing={r22_miss['exit_code']}",
    )

    # T23: Hard stop precedence over MODEL_DERIVED hold + combined RSS (po2_se_mmhg + sensor_po2_u95_mmhg)
    mod_breach_lot = dict(
        full_64_80,
        po2_trace={
            **full_64_80["po2_trace"],
            "trace_source_class": "MODEL_DERIVED_3D_FVM_REPLAY",
            "model_t_half_h": 64.0,
            "model_o2_delivery_ratio": 0.80,
            "sensor_po2_u95_mmhg": 0.0,
        },
    )
    r23a = evaluate_gate44_po2_excursion_cadence(mod_breach_lot, side_contract)
    se_vec = [0.20] * len(base["po2_trace"]["times_h"])
    rss_m = compute_po2_trace_excursion_metrics(
        base["po2_trace"]["times_h"],
        base["po2_trace"]["po2_mmhg"],
        sensor_po2_u95_mmhg=0.30,
        po2_se_mmhg=se_vec,
    )
    expected_rss = round(math.hypot(1.96 * 0.20, 0.30), 6)
    _rec(
        "T23_model_hard_stop_precedence_and_rss_uncertainty",
        r23a["exit_code"] == 3
        and any("HOLD_DEC148_MODEL_DERIVED_TRACE_NON_RELEASING" in h for h in r23a["holds"])
        and rss_m["valid"]
        and rss_m["uncertainty_mode"] == "COMBINED_SE_AND_SENSOR_U95_RSS"
        and math.isclose(rss_m["min_u95_mmhg"], expected_rss, abs_tol=1e-5),
        f"mod_exit={r23a['exit_code']}, rss_u95={rss_m['min_u95_mmhg']}",
    )

    # T24: Exact cap boundary: conservative_upper_bound_h == 4.0000 h passes vs 4.5000 h triggers hard stop
    # Dip at h=30,31,32 (3 consecutive points on 1-h grid -> intervals [29,30],[30,31],[31,32],[32,33] = 4.0 h exact!)
    ps_4h = list(base["po2_trace"]["po2_mmhg"])
    for h in (30, 31, 32):
        ps_4h[h] = 15.10  # with u95=0.50 -> p_low=14.60 < 15.0
    lot_exact_4h = dict(
        base,
        obs_po2_below_15mmhg_cumulative_h=4.0,
        obs_po2_min_mmhg=14.60,
        po2_trace={**base["po2_trace"], "po2_mmhg": ps_4h},
    )
    ps_5h = list(ps_4h)
    ps_5h[33] = 15.10  # 4 points -> 5 intervals = 5.0 h > 4.0 h -> HARD STOP!
    lot_over_4h = dict(
        base,
        obs_po2_below_15mmhg_cumulative_h=5.0,
        obs_po2_min_mmhg=14.60,
        po2_trace={**base["po2_trace"], "po2_mmhg": ps_5h},
    )
    r24_pass = evaluate_gate44_po2_excursion_cadence(lot_exact_4h, side_contract)
    r24_fail = evaluate_gate44_po2_excursion_cadence(lot_over_4h, side_contract)
    _rec(
        "T24_exact_4p0h_cap_boundary_pass_vs_5p0h_hard_stop",
        geometry_only(r24_pass)
        and r24_pass["diagnostics"]["trace_metrics"]["conservative_upper_bound_h"] == 4.0
        and r24_fail["exit_code"] == 3
        and r24_fail["diagnostics"]["trace_metrics"]["conservative_upper_bound_h"] == 5.0,
        f"4h={r24_pass['verdict']}, 5h={r24_fail['verdict']}",
    )

    # T25: Contradictory design/route scope (B + Route 1 CaO2, or spoofed ROUTE_1_ZERO_CAO2) fails closed
    r25a = evaluate_gate44_po2_excursion_cadence(
        {"design_family": "X", "product_route_id": "ROUTE_1_ZERO_CAO2_SPOOF"}, side_contract
    )
    r25b = evaluate_gate44_po2_excursion_cadence(
        {"design_family": "B", "product_route_id": "ROUTE_1_CAO2_390UM_EXPANDED_PLANAR_BARRIER"}, side_contract
    )
    _rec(
        "T25_contradictory_route_and_spoof_scope_blocked",
        r25a["exit_code"] == 2
        and r25a["verdict"] == "HOLD_DEC148_UNDECLARED_DESIGN_OR_ROUTE"
        and r25b["exit_code"] == 2
        and r25b["verdict"] == "HOLD_DEC148_UNDECLARED_DESIGN_OR_ROUTE",
        f"spoof={r25a['verdict']}, contra={r25b['verdict']}",
    )

    # T26 (REM-05 / ASTRA-02): Skipping Gate-31 co-check forces release_authorizing=False & DIAGNOSTIC_TRACE_ONLY even on lethal lot
    lethal_lot = dict(base, catalase_uniprot_accession="BOVINE_P00432", obs_islet_plane_h2o2_max_uM=50.0)
    r26_co = evaluate_gate44_po2_excursion_cadence(lethal_lot, side_contract, run_gate31_co_check=True)
    r26_skip = evaluate_gate44_po2_excursion_cadence(lethal_lot, side_contract, run_gate31_co_check=False)
    _rec(
        "T26_skip_gate31_co_check_never_release_authorizing",
        r26_co["exit_code"] == 3
        and r26_co["release_authorizing"] is False
        and r26_skip["release_authorizing"] is False
        and r26_skip["component_scope"] == "DIAGNOSTIC_TRACE_ONLY"
        and r26_skip["verdict"] == "PASS_GATE_44_DIAGNOSTIC_TRACE_ONLY",
        f"co={r26_co['verdict']}, skip={r26_skip['verdict']} auth={r26_skip['release_authorizing']}",
    )

    # T27 (REM-18): Wave-6 Design D returns NOT_APPLICABLE, while Design A + spoofed ROUTE4_FAKE_BYPASS is HELD
    r27_d = evaluate_gate44_po2_excursion_cadence({"design_family": "D", "product_route_id": "ROUTE4_OMENTAL_FOLD_BACK"}, side_contract)
    r27_a_spoof = evaluate_gate44_po2_excursion_cadence({"design_family": "A", "product_route_id": "ROUTE4_FAKE_BYPASS"}, side_contract)
    _rec(
        "T27_wave6_design_d_excluded_and_design_a_route4_spoof_blocked",
        r27_d["verdict"] == "NOT_APPLICABLE_NON_CAO2_ROUTE"
        and r27_a_spoof["exit_code"] == 2
        and r27_a_spoof["verdict"] == "HOLD_DEC148_UNDECLARED_DESIGN_OR_ROUTE",
        f"D={r27_d['verdict']}, A_spoof={r27_a_spoof['verdict']}",
    )

    # T28 (REM-18): Unphysical pO2=5000 mmHg and sub-instrument optode u95=1e-5 both blocked
    hi_ps = list(base["po2_trace"]["po2_mmhg"])
    hi_ps[10] = 5000.0
    r28_po2 = evaluate_gate44_po2_excursion_cadence({**base, "po2_trace": {**base["po2_trace"], "po2_mmhg": hi_ps}}, side_contract)
    r28_u95 = evaluate_gate44_po2_excursion_cadence(
        {**base, "obs_po2_min_mmhg": 16.65, "po2_trace": {**base["po2_trace"], "sensor_po2_u95_mmhg": 1e-5}}, side_contract
    )
    _rec(
        "T28_unphysical_po2_5000_and_u95_1e_5_blocked",
        r28_po2["exit_code"] == 2
        and r28_u95["exit_code"] == 2
        and any("UNREALISTIC_UNCERTAINTY" in h for h in r28_u95["holds"]),
        f"po2={r28_po2['verdict']}, u95={r28_u95['verdict']}",
    )

    # T29 (REM-18): Pre-aggregated MULTI_SITE trace lacking raw per-sensor traces is blocked
    ms_preagg = dict(ms_pass_lot, po2_trace={k: v for k, v in ms_pass_lot["po2_trace"].items() if k != "multi_site_sensor_traces"})
    r29 = evaluate_gate44_po2_excursion_cadence(ms_preagg, side_contract)
    _rec(
        "T29_preaggregated_multisite_trace_blocked",
        r29["exit_code"] == 2 and any("MULTISITE_RAW_SENSOR_TRACES_MISSING" in h for h in r29["holds"]),
        r29["verdict"],
    )

    # T30 (REM-05): P05 / G31 / G44 lot or d99 mismatch triggers hard stop
    r30_lot = evaluate_gate44_po2_excursion_cadence({**base, "p05_lot_id": "LOT-OTHER-P05"}, side_contract)
    r30_d99 = evaluate_gate44_po2_excursion_cadence({**base, "obs_p05_microbead_volume_d99_um": 49.0}, side_contract)
    _rec(
        "T30_p05_g31_g44_binding_mismatch_hard_stop",
        r30_lot["exit_code"] == 3 and r30_d99["exit_code"] == 3,
        f"lot={r30_lot['verdict']}, d99={r30_d99['verdict']}",
    )

    # T31 (R2-OXY-01): Multi-site rounding within 1e-4 cannot mask 15.0 or 10.0 mmHg crossings
    # nor trigger false hard stops when raw sensors stay above threshold
    n_pts = len(base["po2_trace"]["times_h"])
    raw_15_breach = [15.49996] * n_pts
    sub_15_rounded_up = [15.5000] * n_pts
    lot_15_up = {
        **base,
        "obs_po2_below_15mmhg_cumulative_h": 0.0,
        "obs_po2_min_mmhg": 15.0,
        "po2_trace": {
            **ms_pass_lot["po2_trace"],
            "po2_mmhg": sub_15_rounded_up,
            "multi_site_sensor_traces": [
                {"sensor_id": "S1", "z_um": -97.5, "po2_mmhg": list(raw_15_breach)},
                {"sensor_id": "S2", "z_um": -95.0, "po2_mmhg": [v + 0.5 for v in raw_15_breach]},
                {"sensor_id": "S3", "z_um": 96.0, "po2_mmhg": [v + 1.0 for v in raw_15_breach]},
            ],
        },
    }
    r31_15_up = evaluate_gate44_po2_excursion_cadence(lot_15_up, side_contract)

    raw_10_breach = [17.0] * n_pts
    raw_10_breach[36] = 10.49996
    sub_10_rounded_up = [17.0] * n_pts
    sub_10_rounded_up[36] = 10.5000
    lot_10_up = {
        **base,
        "obs_po2_below_15mmhg_cumulative_h": 2.0,
        "obs_po2_min_mmhg": 10.0,
        "po2_trace": {
            **ms_pass_lot["po2_trace"],
            "po2_mmhg": sub_10_rounded_up,
            "multi_site_sensor_traces": [
                {"sensor_id": "S1", "z_um": -97.5, "po2_mmhg": list(raw_10_breach)},
                {"sensor_id": "S2", "z_um": -95.0, "po2_mmhg": [v + 0.5 for v in raw_10_breach]},
                {"sensor_id": "S3", "z_um": 96.0, "po2_mmhg": [v + 1.0 for v in raw_10_breach]},
            ],
        },
    }
    r31_10_up = evaluate_gate44_po2_excursion_cadence(lot_10_up, side_contract)

    raw_15_safe = [15.50004] * n_pts
    sub_15_rounded_dn = [15.49996] * n_pts
    lot_15_dn = {
        **base,
        "obs_po2_below_15mmhg_cumulative_h": 0.0,
        "obs_po2_min_mmhg": 15.0,
        "po2_trace": {
            **ms_pass_lot["po2_trace"],
            "po2_mmhg": sub_15_rounded_dn,
            "multi_site_sensor_traces": [
                {"sensor_id": "S1", "z_um": -97.5, "po2_mmhg": list(raw_15_safe)},
                {"sensor_id": "S2", "z_um": -95.0, "po2_mmhg": [v + 0.5 for v in raw_15_safe]},
                {"sensor_id": "S3", "z_um": 96.0, "po2_mmhg": [v + 1.0 for v in raw_15_safe]},
            ],
        },
    }
    r31_15_dn = evaluate_gate44_po2_excursion_cadence(lot_15_dn, side_contract)

    raw_10_safe = [17.0] * n_pts
    raw_10_safe[36] = 10.50004
    sub_10_rounded_dn = [17.0] * n_pts
    sub_10_rounded_dn[36] = 10.49996
    lot_10_dn = {
        **base,
        "obs_po2_below_15mmhg_cumulative_h": 2.0,
        "obs_po2_min_mmhg": 10.0,
        "po2_trace": {
            **ms_pass_lot["po2_trace"],
            "po2_mmhg": sub_10_rounded_dn,
            "multi_site_sensor_traces": [
                {"sensor_id": "S1", "z_um": -97.5, "po2_mmhg": list(raw_10_safe)},
                {"sensor_id": "S2", "z_um": -95.0, "po2_mmhg": [v + 0.5 for v in raw_10_safe]},
                {"sensor_id": "S3", "z_um": 96.0, "po2_mmhg": [v + 1.0 for v in raw_10_safe]},
            ],
        },
    }
    r31_10_dn = evaluate_gate44_po2_excursion_cadence(lot_10_dn, side_contract)

    _rec(
        "T31_multisite_raw_min_used_for_15mmhg_and_10mmhg_both_directions",
        r31_15_up["exit_code"] == 3
        and r31_15_up["release_authorizing"] is False
        and r31_15_up["diagnostics"]["trace_metrics"]["conservative_upper_bound_h"] == 72.0
        and r31_10_up["exit_code"] == 3
        and r31_10_up["release_authorizing"] is False
        and any("BREACHES_10MMHG_HARD_FLOOR" in h for h in r31_10_up["hard_stops"])
        and geometry_only(r31_15_dn)
        and geometry_only(r31_10_dn),
        f"15_up={r31_15_up['exit_code']}, 10_up={r31_10_up['exit_code']}, 15_dn={r31_15_dn['exit_code']}, 10_dn={r31_10_dn['exit_code']}",
    )

    return results


def build_receipt(side_contract: Dict[str, Any]) -> Dict[str, Any]:
    if "wetlab_contract" in sys.modules:
        raise RuntimeError("Zero-LIMS-Touch violation: wetlab_contract imported")
    tests = run_self_tests(side_contract)
    passed = sum(1 for t in tests if t["passed"])
    return {
        "schema_version": "iip0067_po2_excursion_cadence_verification_v0.9.0",
        "gate_id": GATE_ID,
        "contribution_id": CONTRIBUTION_ID,
        "decision_id": DECISION_ID,
        "overall_status": "PASSED" if passed == len(tests) else "FAILED",
        "self_tests_passed": passed,
        "self_tests_total": len(tests),
        "live_odds_delta_pp": 0.0,
        "zero_lims_touch_wetlab_contract_not_imported": "wetlab_contract" not in sys.modules,
        "side_contract_sha256": _sha256_file(SIDE_CONTRACT_PATH),
        "fvm_decimation_summary": side_contract["verified_audit_and_fvm_decimation_record"]["first_party_3d_fvm_precision_refinements"],
        "self_tests": tests,
    }


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="GATE-44 (IIP-0067 / DEC-148) pO2 Excursion Cadence Verifier")
    parser.add_argument("--evaluate-lot", type=Path, default=None, help="Evaluate a JSON lot payload (exit 0/2/3)")
    parser.add_argument("--no-gate31-co-check", action="store_true", help="Skip co-invoking Gate 31 DEC-134 adjudicator (diagnostic trace only; release_authorizing=False)")
    parser.add_argument("--write-receipt", action="store_true", help="Write pinned verification receipt JSON")
    parser.add_argument("--check", action="store_true", help="Verify committed receipt matches live self-tests and side contract SHA")
    args = parser.parse_args(argv)

    side_contract = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))

    if args.evaluate_lot is not None:
        try:
            raw = args.evaluate_lot.read_text(encoding="utf-8")
            parsed = _strict_parse_json(raw)
        except Exception as exc:
            out = {
                "gate_id": GATE_ID,
                "contribution_id": CONTRIBUTION_ID,
                "decision_id": DECISION_ID,
                "verdict": "HOLD_DEC148_PO2_TRACE_MISSING_OR_MALFORMED",
                "exit_code": 2,
                "applicable": True,
                "release_authorizing": False,
                "hard_stops": [],
                "holds": [f"HOLD_DEC148_PO2_TRACE_MISSING_OR_MALFORMED: {exc}"],
                "diagnostics": {},
            }
            print(json.dumps(out, indent=2))
            return 2
        res = evaluate_gate44_po2_excursion_cadence(
            parsed, side_contract, run_gate31_co_check=not args.no_gate31_co_check
        )
        print(json.dumps(res, indent=2))
        return int(res["exit_code"])

    receipt = build_receipt(side_contract)
    if args.write_receipt:
        DEFAULT_RECEIPT_PATH.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    if args.check:
        if not DEFAULT_RECEIPT_PATH.exists():
            print(f"FAIL: missing receipt {DEFAULT_RECEIPT_PATH}", file=sys.stderr)
            return 1
        committed = json.loads(DEFAULT_RECEIPT_PATH.read_text(encoding="utf-8"))
        if committed != receipt:
            print("FAIL: committed GATE-44 receipt drifts from live verifier output.", file=sys.stderr)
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
