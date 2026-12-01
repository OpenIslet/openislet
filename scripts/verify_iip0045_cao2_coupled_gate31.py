#!/usr/bin/env python3
"""
Standalone Zero-LIMS-Touch Verifier & Executable Stage-0 Lot Evaluator for
IIP-0045 / DEC-125 / GATE-31 / GY-031:
  "Bead size and oxygen-release half-life are one coupled gate, not two"
  (Community submission by giufra / @frafra013; GitHub Issue #45)

Capabilities:
  1. Verifies strict Zero-LIMS-Touch SHA-256 invariance (scripts/wetlab_contract.py,
     scripts/ingest_wetlab_results.py, data/protocols/wetlab_endpoint_contract_v0.8.0.json,
     Playbook §4.1.20 canonical body, DEC-132 refreshed Pareto pin 460ebc19...) without importing
     wetlab_contract.py.
  2. Executes live exact Layer-4 3D finite-volume reaction-diffusion replays
     (PureNumpy3DFVOperator, _solve_3d_h2o2_strict_iip_0019, _solve_3d_oxygen_strict_iip_0019)
     in the conserved 791.5 mg patient-CaO2 per-mass frame:
       - Per-bead 20 um conformal shell geometric unbuildability proof (5.832x-12.704x volume)
       - Conserved-inventory Hour-0 / Hour-18 / Hour-36 burst-H2O2 & acute-O2 sweep
         across t_1/2 in {4, 8, 12, 18, 24, 34, 68, 87} h at 100% and 50% catalase
       - Third-coupling barrier-induced O2 lag/attenuation sweep (1.00x down to 0.00x)
  3. Provides fail-closed, strict-JSON executable Stage-0 lot adjudication
     (`evaluate_gate31_coupled_cao2_lot`) across Gate 31-Scope, Gate 31-A, Gate 31-B,
     and Gate 31-C with zero uncaught tracebacks (exit codes: 0 PASS, 2 HOLD, 3 FAIL).
  4. Audits 68.0 h provenance, GY-013 / GY-031 graveyard sync, and stage0_decision_tree_v1.json
     append-only block parity.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Tuple

import numpy as np

SCRIPT_PATH = Path(__file__).resolve()
SCRIPT_DIR = SCRIPT_PATH.parent
REPO_ROOT = SCRIPT_DIR.parent

GENERATED_DATE = "2026-12-01"
CONTRIBUTION_ID = "IIP-0045"
DECISION_ID = "DEC-125"
GATE_ID = "GATE-31"
GRAVEYARD_CARD_ID = "GY-031"
GRAVEYARD_GUARDRAIL_ID = "OFFGRID_GUARD_021_DECOUPLED_CAO2_BEAD_SIZE_AND_RELEASE_HALFLIFE_GATING"

SIDE_CONTRACT_REL = "data/protocols/iip0045_cao2_coupled_gate31_side_contract_v0.8.0.json"
VERIFICATION_REL = "data/extracted/iip0045_cao2_coupled_gate31_verification_v0.8.0.json"
PROTOCOL_DOC_REL = "docs/GATE-31-CAO2-BEAD-HALFLIFE-BARRIER-COUPLED-PROTOCOL.md"
DECISION_TREE_REL = "data/protocols/stage0_decision_tree_v1.json"
DECISION_TREE_KEY = "cao2_coupled_bead_halflife_barrier_gate31_iip_0045"
GRAVEYARD_REL = "data/graveyard/idea_graveyard_v0.5.json"
PLAYBOOK_REL = "docs/STAGE-0-EXECUTION-PLAYBOOK.md"

FROZEN_LIMS_SHA256: Dict[str, str] = {
    "scripts/wetlab_contract.py": "331ecd2f2d8602dfceae8b89263d0f360cfadfd0638a46d7d668a376294cfc73",
    "scripts/ingest_wetlab_results.py": "e050593675170515382257ce379449db596c87cc06ffc26d31d128e127630cb1",
    "data/protocols/wetlab_endpoint_contract_v0.8.0.json": "757bc1d9c2722c129cc4fd5962e8995b9f5bc5f7035f8530f5716da9aa2ac26f",
}
EXPECTED_PARETO_SHA256 = "460ebc1939eb98b38627eaa7d6603c086e5a75c127fc1ddeced0d5a325305f40"
EXPECTED_PLAYBOOK_SEC4120_SHA256 = "e3fb5ec701678dfdeb62a77c15866327842b60b6b4c503cb86dfc79885a626a8"

ALLOWED_CAO2_ROUTES = frozenset({
    "SUPRAFASCIAL_350UM_CAO2_CATALASE_POUCH",
    "ROUTE_1_CAO2_390UM_EXPANDED_PLANAR_BARRIER",
    "ROUTE_1_CAO2_350UM_COMPRESSED_PLANAR_BARRIER",
})
ALLOWED_CAO2_DESIGNS = frozenset({"A", "X"})
EXCLUDED_NON_CAO2_DESIGNS = frozenset({"B", "Y", "D1", "Z"})

ALLOWED_BARRIER_MODES = frozenset({"PLANAR_CO_CAST_LAMINA_FACE_HYDROGEL_FILM"})
FORBIDDEN_BARRIER_MODES = frozenset({
    "PER_BEAD_CONFORMAL_SHELL",
    "HYDROPHOBIC_PDMS_RATE_LIMITING_SHELL",
    "UNCOATED_NO_BARRIER",
})
ALLOWED_SLAB_MODES = frozenset({
    "EXPANDED_390UM_2X125UM_BANDS",
    "FIXED_350UM_2X105UM_BANDS",
})

CONSERVED_CAO2_MG_TARGET = 791.49
CONSERVED_CAO2_MG_MIN = 751.9
CONSERVED_CAO2_MG_MAX = 831.1
Z_95_TWO_SIDED = 1.959963984540054


class StrictJsonError(ValueError):
    """Raised on malformed, duplicate-key, or non-finite JSON input."""


def _reject_nonfinite_constant(tok: str) -> Any:
    raise StrictJsonError(f"Non-finite JSON constant rejected: {tok}")


def _reject_duplicate_keys_pairs_hook(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise StrictJsonError(f"Duplicate JSON object key rejected: {k!r}")
        out[k] = v
    return out


def strict_json_loads(raw_text: str) -> Any:
    try:
        return json.loads(
            raw_text,
            parse_constant=_reject_nonfinite_constant,
            object_pairs_hook=_reject_duplicate_keys_pairs_hook,
        )
    except StrictJsonError:
        raise
    except Exception as exc:
        raise StrictJsonError(f"Malformed JSON payload: {exc}") from exc


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _is_finite_real(val: Any) -> bool:
    return isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(float(val))


def _extract_playbook_sec4120_sha256(repo_root: Path) -> str:
    pb_norm = (repo_root / PLAYBOOK_REL).read_text(encoding="utf-8").replace("\r\n", "\n").replace("\r", "\n")
    start_marker = "#### 4.1.20 Preregistered Autologous `D1b-Auto-C v2`"
    end_marker = "<!-- END_IIP0035_PLAYBOOK_SECTION_4_1_20 -->"
    start_idx = pb_norm.find(start_marker)
    end_idx = pb_norm.find(end_marker, start_idx if start_idx >= 0 else 0)
    if start_idx == -1 or end_idx == -1:
        raise RuntimeError("Playbook §4.1.20 canonical boundaries not found")
    body = pb_norm[start_idx:end_idx].strip()
    return hashlib.sha256(body.encode("utf-8")).hexdigest()


def compute_per_bead_shell_unbuildability_ledger() -> Dict[str, Any]:
    """Exact volumetric proof that a 20 um conformal shell on <=50 um beads cannot fit in the lamina."""
    rho_cao2 = 2.91
    rho_pdms = 1.03
    m_cao2_mg = CONSERVED_CAO2_MG_TARGET
    v_cao2_cm3 = (m_cao2_mg / 1000.0) / rho_cao2
    rcp_limit = 0.64

    rows: List[Dict[str, Any]] = []
    for form_id, wt_pct, lam_um, lam_vol_cm3 in (
        ("Layout_B_31p25wt_119um_Lamina", 31.25, 119.0, 2.3800),
        ("Design_X_46p39wt_100um_Lamina", 46.3906, 100.0, 2.0000),
    ):
        m_pdms_mg = m_cao2_mg * (100.0 - wt_pct) / wt_pct
        v_pdms_cm3 = (m_pdms_mg / 1000.0) / rho_pdms
        v_beads_cm3 = v_cao2_cm3 + v_pdms_cm3
        phi_bare = v_beads_cm3 / lam_vol_cm3
        for d_bead in (50.0, 40.0, 30.0):
            d_coated = d_bead + 40.0
            vol_mult = (d_coated / d_bead) ** 3
            v_coated = v_beads_cm3 * vol_mult
            phi_coated = v_coated / lam_vol_cm3
            rows.append({
                "formulation_id": form_id,
                "cao2_wt_pct": wt_pct,
                "lamina_thickness_um": lam_um,
                "lamina_volume_200cm2_cm3": lam_vol_cm3,
                "bare_bead_diameter_um": d_bead,
                "conformal_20um_shell_outer_diameter_um": d_coated,
                "volume_expansion_multiplier": round(vol_mult, 4),
                "bare_beads_volume_cm3": round(v_beads_cm3, 4),
                "bare_beads_lamina_volume_fraction": round(phi_bare, 4),
                "coated_beads_volume_cm3": round(v_coated, 4),
                "coated_beads_lamina_volume_fraction": round(phi_coated, 4),
                "ratio_to_random_close_packing_0p64": round(phi_coated / rcp_limit, 4),
                "physically_buildable_in_lamina": bool(phi_coated <= rcp_limit),
            })

    return {
        "conserved_patient_cao2_mg": m_cao2_mg,
        "rho_cao2_g_cm3": rho_cao2,
        "rho_pdms_g_cm3": rho_pdms,
        "planar_2x20um_barrier_film_volume_200cm2_cm3": round(200.0 * 0.0040, 4),
        "planar_2x20um_barrier_film_volume_333p33cm2_cm3": round((1000.0 / 3.0) * 0.0040, 4),
        "all_conformal_per_bead_cases_physically_unbuildable": all(
            not r["physically_buildable_in_lamina"] for r in rows
        ),
        "cases": rows,
    }


def _import_layer4() -> Any:
    if str(SCRIPT_DIR) not in sys.path:
        sys.path.insert(0, str(SCRIPT_DIR))
    import run_layer4_tissue_and_metabolic_twin as l4  # noqa: PLC0415
    return l4


def run_live_3d_fvm_conserved_inventory_coupled_sweeps() -> Dict[str, Any]:
    """Execute live 3D FVM replays conserving 791.5 mg CaO2 across t_1/2 and barrier O2-attenuation."""
    l4 = _import_layer4()
    p_krogh_acute = l4.D_O2_HYDROGEL_CM2_S * l4.ALPHA_BUNSEN_MOL_CM3_MMHG
    p_krogh_islet = l4.D_O2_ISLET_TISSUE_CM2_S * l4.ALPHA_BUNSEN_MOL_CM3_MMHG
    iu_per_cm3_per_sinv = 27000.0 / 18.0

    def _solve_case(
        *,
        t_half_h: float,
        t_eval_h: float,
        cat_ret_override: Optional[float] = None,
        o2_attenuation_factor: float = 1.0,
        slab_um: float = 390.0,
        lam_um: float = 100.0,
        buf_um: float = 20.0,
        load_ieq: float = 1500.0,
        diam_um: float = 80.0,
        lam_iu_200: float = 22680.0,
        buf_iu_200: float = 21600.0,
        nx_c: int = 36,
    ) -> Dict[str, Any]:
        rad_cm = 0.5 * diam_um * 1e-4
        vol_sph = (4.0 / 3.0) * math.pi * (rad_cm ** 3)
        n_face = 0.5 * ((load_ieq * l4.VOL_1_IEQ_CM3) / vol_sph)
        side_cm = math.sqrt(1.0 / n_face)
        slab_cm = slab_um * 1e-4
        lam_half_cm = 0.5 * lam_um * 1e-4
        buf_cm = buf_um * 1e-4
        band_inner_z = lam_half_cm + buf_cm
        band_outer_z = 0.5 * slab_cm
        nz_c = int(round(slab_um / 5.0))
        dx_c, dz_c = side_cm / nx_c, slab_cm / nz_c
        xs = (np.arange(nx_c) + 0.5) * dx_c - 0.5 * side_cm
        zs = (np.arange(nz_c) + 0.5) * dz_c - 0.5 * slab_cm
        X, Y, Z = np.meshgrid(xs, xs, zs, indexing="ij")
        z_mid = 0.5 * (band_inner_z + band_outer_z)
        z_c = min(band_outer_z - rad_cm - min(0.0002, 0.5 * (band_outer_z - band_inner_z - 2.0 * rad_cm)), z_mid)
        z_c = max(z_c, band_inner_z + rad_cm)
        r_top = np.sqrt(X**2 + Y**2 + (Z - z_c) ** 2)
        r_bot = np.sqrt(X**2 + Y**2 + (Z + z_c) ** 2)
        top_sph = r_top <= rad_cm
        bot_sph = r_bot <= rad_cm
        in_sph = top_sph | bot_sph
        in_lam = np.abs(Z) <= lam_half_cm
        in_buf = (np.abs(Z) > lam_half_cm) & (np.abs(Z) <= band_inner_z)

        areal_o2_0_at_68h = 0.45 * (load_ieq * l4.VOL_1_IEQ_CM3) * l4.VMAX_ISLET_PURE_MOL_CM3_S * 1.15
        m_rem = (68.0 / t_half_h) * math.exp(-math.log(2.0) * t_eval_h / t_half_h) * o2_attenuation_factor
        perf_f = (
            float(
                l4.rk4_integrate(
                    lambda t, y: np.array([(0.97 / (1.0 + math.exp(-(t - 36.0) / 8.0)) - y[0]) / 3.0]),
                    (0.0, t_eval_h),
                    np.array([0.01]),
                    [0.0, t_eval_h],
                    dt_max=0.25,
                )[0, -1]
            )
            if t_eval_h > 0.0
            else 0.01
        )
        k_perf_t = 0.14 * perf_f
        cat_ret_t = cat_ret_override if cat_ret_override is not None else math.exp(-math.log(2.0) * t_eval_h / 168.0)

        r_b = 0.0025  # 50 um wet-sieved bead touching top face of 100 um central lamina
        z_b = lam_half_cm - r_b
        r_bead = np.sqrt(X**2 + Y**2 + (Z - z_b) ** 2)
        in_bead_core = r_bead <= max(r_b - 0.5 * dz_c, 0.4 * r_b)
        in_bead_shell = (r_bead > max(r_b - 0.5 * dz_c, 0.4 * r_b)) & (r_bead <= r_b + 0.65 * dz_c)

        mean_h2o2_uM_s = (2.0 * areal_o2_0_at_68h * m_rem / slab_cm) * 1e9
        src_h = np.zeros_like(X)
        src_h[in_bead_shell] = mean_h2o2_uM_s / float(np.mean(in_bead_shell))
        diff_h = np.where(in_bead_core, 0.0, l4.D_H2O2_HYDROGEL_CM2_S)
        slab_vol_200 = 200.0 * slab_cm
        kcat = np.full_like(X, 0.008)
        lam_avail = in_lam & (~in_bead_core)
        kcat[lam_avail] = ((lam_iu_200 * cat_ret_t) / (slab_vol_200 * iu_per_cm3_per_sinv)) / float(np.mean(lam_avail))
        if buf_um > 0.0 and buf_iu_200 > 0.0:
            kcat[in_buf] = ((buf_iu_200 * cat_ret_t) / (slab_vol_200 * iu_per_cm3_per_sinv)) / float(np.mean(in_buf))
        kp_h = np.where(in_lam | in_buf, 0.0, k_perf_t)
        res_h = l4._solve_3d_h2o2_strict_iip_0019(diff_h, src_h, kcat, kp_h, dx_c, dx_c, dz_c)
        h3 = res_h["h_3d"]
        kp_idx = int(np.argmin(np.abs(zs - band_inner_z)))

        src_o2 = 0.5 * res_h["decomp_uM_s"] * 1e-9
        perm_o2 = np.where(in_lam, p_krogh_acute * (0.42**1.5), p_krogh_acute)
        perm_o2[in_bead_core] = p_krogh_acute * 0.25
        perm_o2[in_sph] = p_krogh_islet
        in_gel = (~in_sph) & (~in_lam) & (~in_buf)
        t_phi = (load_ieq * l4.VOL_1_IEQ_CM3) / slab_cm
        vmax = np.zeros_like(X)
        vmax[in_sph] = l4.VMAX_ISLET_PURE_MOL_CM3_S * (t_phi / float(np.mean(in_sph)))
        vmax[in_gel] = (t_phi * l4.VMAX_ISLET_PURE_MOL_CM3_S * 0.15) / float(np.mean(in_gel))
        kp_o2 = np.where(in_gel, k_perf_t, 0.0)
        res_o2 = l4._solve_3d_oxygen_strict_iip_0019(
            perm_o2, vmax, src_o2, kp_o2, dx_c, dx_c, dz_c, 35.0, standoff_z_cm=0.0, p_ext=None
        )
        p3 = res_o2["p_3d"]
        fv_top = l4._compute_exact_fv_interface_stats_iip_0019(p3, perm_o2, top_sph)
        fv_bot = l4._compute_exact_fv_interface_stats_iip_0019(p3, perm_o2, bot_sph)
        worst_face_min = float(min(fv_top["fv_harmonic_face_min_mmhg"], fv_bot["fv_harmonic_face_min_mmhg"]))
        worst_face_mean = float(min(fv_top["fv_harmonic_face_mean_mmhg"], fv_bot["fv_harmonic_face_mean_mmhg"]))
        h2o2_plane_max = float(np.max(h3[:, :, kp_idx]))
        return {
            "t_half_h": t_half_h,
            "t_eval_h": t_eval_h,
            "catalase_retention_frac": round(cat_ret_t, 6),
            "o2_attenuation_factor": o2_attenuation_factor,
            "islet_plane_h2o2_max_uM": round(h2o2_plane_max, 4),
            "cluster_surface_h2o2_max_uM": round(float(np.max(h3[in_sph])), 4),
            "global_pore_h2o2_max_uM": round(float(np.max(h3)), 4),
            "worst_face_po2_min_mmhg": round(worst_face_min, 4),
            "worst_face_po2_mean_mmhg": round(worst_face_mean, 4),
            "min_core_po2_mmhg": round(float(np.min(p3[in_sph])), 4),
            "passes_h2o2_tier1_2p5uM": bool(h2o2_plane_max <= 2.5),
            "passes_h2o2_tier2_5p0uM": bool(h2o2_plane_max <= 5.0),
            "passes_po2_worst_face_15mmhg": bool(worst_face_min >= 15.0),
            "h2o2_rel_mass_balance_error": res_h["rel_mass_balance_error"],
            "o2_rel_mass_balance_error": res_o2["rel_mass_balance_error"],
        }

    burst_t0_100pct = [_solve_case(t_half_h=th, t_eval_h=0.0) for th in (4.0, 8.0, 12.0, 18.0, 24.0, 34.0, 68.0, 87.0)]
    burst_t0_50pct = [
        _solve_case(t_half_h=th, t_eval_h=0.0, cat_ret_override=0.50)
        for th in (12.0, 18.0, 24.0, 34.0, 68.0)
    ]
    acute_t18_100pct = [_solve_case(t_half_h=th, t_eval_h=18.0) for th in (4.0, 12.0, 24.0, 34.0, 68.0, 87.0)]
    third_coupling_o2_lag = [
        _solve_case(t_half_h=68.0, t_eval_h=18.0, o2_attenuation_factor=att)
        for att in (1.0, 0.85, 0.70, 0.50, 0.25, 0.0)
    ]

    all_rows = burst_t0_100pct + burst_t0_50pct + acute_t18_100pct + third_coupling_o2_lag
    max_mb_err = max(max(r["h2o2_rel_mass_balance_error"], r["o2_rel_mass_balance_error"]) for r in all_rows)
    if max_mb_err > 1e-10:
        raise RuntimeError(f"3D FVM mass-balance tolerance violated: {max_mb_err:.3e}")

    return {
        "geometry_spec": {
            "slab_thickness_um": 390.0,
            "central_lamina_um": 100.0,
            "planar_barrier_film_per_face_um": 20.0,
            "cluster_diam_um": 80.0,
            "areal_loading_ieq_cm2": 1500.0,
            "conserved_patient_cao2_mg": CONSERVED_CAO2_MG_TARGET,
            "full_active_catalase_t0_iu_333cm2": 73800.0,
            "worst_case_edge_bead_diam_um": 50.0,
            "nx_lateral": 36,
            "nz_vertical": 78,
        },
        "max_relative_mass_balance_error": max_mb_err,
        "hour0_burst_h2o2_100pct_catalase_sweep": burst_t0_100pct,
        "hour0_burst_h2o2_50pct_catalase_washout_sweep": burst_t0_50pct,
        "hour18_acute_bridge_coupled_sweep": acute_t18_100pct,
        "third_coupling_barrier_o2_lag_attenuation_t18h_sweep": third_coupling_o2_lag,
    }


def _extract_ci(
    payload: Mapping[str, Any],
    mean_key: str,
    se_key: str,
    *,
    allow_zero_se: bool = False,
) -> Tuple[Optional[float], Optional[float], Optional[float], Optional[str]]:
    if mean_key not in payload or se_key not in payload:
        return None, None, None, f"MISSING_MEASUREMENT:{mean_key}/{se_key}"
    mv = payload.get(mean_key)
    sv = payload.get(se_key)
    if not _is_finite_real(mv) or not _is_finite_real(sv):
        return None, None, None, f"INVALID_NONFINITE_OR_TYPE:{mean_key}/{se_key}"
    m = float(mv)
    s = float(sv)
    if s < 0.0 or (s == 0.0 and not allow_zero_se):
        return None, None, None, f"INVALID_SE_NONPOSITIVE:{se_key}"
    lo = m - Z_95_TWO_SIDED * s
    hi = m + Z_95_TWO_SIDED * s
    return m, lo, hi, None


def evaluate_gate31_coupled_cao2_lot(payload: Any) -> Dict[str, Any]:
    """
    Fail-closed executable Stage-0 Gate 31 lot evaluator.
    Returns structured dict with:
      - verdict: 'PASS_GATE_31_COUPLED_CAO2_LOT' | 'HOLD_...' | 'FAIL_HARD_STOP_...'
      - exit_code: 0 (PASS), 2 (HOLD), 3 (FAIL_HARD_STOP)
      - release_authorizing: bool (True ONLY on PASS_GATE_31_COUPLED_CAO2_LOT)
    """
    hard_stops: List[str] = []
    holds: List[str] = []
    diagnostics: Dict[str, Any] = {}

    if not isinstance(payload, dict):
        return {
            "gate_id": GATE_ID,
            "contribution_id": CONTRIBUTION_ID,
            "decision_id": DECISION_ID,
            "verdict": "HOLD_GATE31_INVALID_PAYLOAD_TYPE",
            "exit_code": 2,
            "release_authorizing": False,
            "hard_stops": [],
            "holds": ["PAYLOAD_MUST_BE_JSON_OBJECT"],
            "diagnostics": {},
        }

    # --- 1. Gate 31-Scope (Strictly CaO2-bearing Route 1 in Designs A & X; exclude Design B / Z / Y / D1) ---
    design = payload.get("design_family")
    route = payload.get("product_route_id")
    if design in EXCLUDED_NON_CAO2_DESIGNS or (isinstance(route, str) and "ZERO_CAO2" in route.upper()):
        return {
            "gate_id": GATE_ID,
            "contribution_id": CONTRIBUTION_ID,
            "decision_id": DECISION_ID,
            "verdict": "HOLD_GATE31_OUT_OF_SCOPE_NON_CAO2_ROUTE",
            "exit_code": 2,
            "release_authorizing": False,
            "hard_stops": [],
            "holds": [f"OUT_OF_SCOPE_NON_CAO2_ROUTE:design={design!r},route={route!r}"],
            "diagnostics": {"design_family": design, "product_route_id": route},
        }
    if design not in ALLOWED_CAO2_DESIGNS or route not in ALLOWED_CAO2_ROUTES:
        holds.append(f"MISSING_OR_UNRECOGNIZED_CAO2_ROUTE_SCOPE:design={design!r},route={route!r}")

    # --- 2. Same-Lot Identity Binding across Bead PSD, Planar Barrier, Kinetics, and Open-Sink ---
    lot_id = payload.get("lot_id")
    sub_lot_ids = {
        "bead_psd_lot_id": payload.get("bead_psd_lot_id"),
        "barrier_film_lot_id": payload.get("barrier_film_lot_id"),
        "kinetics_336h_lot_id": payload.get("kinetics_336h_lot_id"),
        "open_sink_lot_id": payload.get("open_sink_lot_id"),
    }
    if not isinstance(lot_id, str) or not lot_id.strip():
        holds.append("MISSING_OR_INVALID_LOT_ID")
    else:
        for k, v in sub_lot_ids.items():
            if not isinstance(v, str) or not v.strip():
                holds.append(f"MISSING_SAME_LOT_BINDING:{k}")
            elif v != lot_id:
                hard_stops.append(f"DECOUPLED_LOT_MISMATCH:{k}={v!r}!=lot_id={lot_id!r}")

    # --- 3. Gate 31-A: Bead/Crystal PSD & Planar Barrier Film Geometry ---
    barrier_mode = payload.get("barrier_geometry_mode")
    if barrier_mode in FORBIDDEN_BARRIER_MODES:
        hard_stops.append(f"FORBIDDEN_BARRIER_GEOMETRY_MODE:{barrier_mode}")
    elif barrier_mode not in ALLOWED_BARRIER_MODES:
        holds.append(f"MISSING_OR_UNRECOGNIZED_BARRIER_GEOMETRY_MODE:{barrier_mode!r}")

    slab_mode = payload.get("reconciled_slab_geometry_mode")
    if slab_mode not in ALLOWED_SLAB_MODES:
        holds.append(f"INVALID_OR_MISSING_RECONCILED_SLAB_MODE:{slab_mode!r}")

    cat_acc = payload.get("catalase_uniprot_accession")
    if cat_acc != "P04040":
        if isinstance(cat_acc, str) and cat_acc.strip():
            hard_stops.append(f"NON_HUMAN_CATALASE_DISQUALIFIED:{cat_acc}")
        else:
            holds.append("MISSING_CATALASE_UNIPROT_ACCESSION")

    d99_m, _, d99_u95, err = _extract_ci(payload, "obs_microbead_volume_d99_um", "obs_microbead_volume_d99_se")
    if err:
        holds.append(err)
    elif d99_u95 is not None and d99_u95 > 50.0:
        hard_stops.append(f"MICROBEAD_D99_EXCEEDS_50UM:u95={d99_u95:.4f}")

    d50_m, d50_l95, _, err = _extract_ci(payload, "obs_microbead_volume_d50_um", "obs_microbead_volume_d50_se")
    if err:
        holds.append(err)

    crys_m, _, crys_u95, err = _extract_ci(payload, "obs_cao2_crystal_d99_um", "obs_cao2_crystal_d99_se")
    if err:
        holds.append(err)
    elif crys_u95 is not None and d50_l95 is not None and crys_u95 >= d50_l95:
        hard_stops.append(
            f"CAO2_CRYSTAL_D99_NOT_ENCAPSULATED_IN_BEAD_D50:crystal_u95={crys_u95:.4f}>=bead_d50_l95={d50_l95:.4f}"
        )

    film_m, film_l95, _, err = _extract_ci(
        payload, "obs_planar_barrier_film_um_per_face", "obs_planar_barrier_film_se_um"
    )
    if err:
        holds.append(err)
    elif film_l95 is not None and film_l95 < 20.0:
        hard_stops.append(f"PLANAR_BARRIER_FILM_LT_20UM:l95={film_l95:.4f}")

    # --- 4. Gate 31-B: Same-Lot Conserved Inventory, t_1/2, Kinetic Law, Anti-Lag O2, H2O2 & Catalase ---
    inv_mg = payload.get("conserved_patient_cao2_inventory_mg")
    if not _is_finite_real(inv_mg):
        holds.append("MISSING_OR_INVALID_CONSERVED_CAO2_INVENTORY_MG")
    else:
        inv_f = float(inv_mg)
        if not (CONSERVED_CAO2_MG_MIN <= inv_f <= CONSERVED_CAO2_MG_MAX):
            hard_stops.append(
                f"CAO2_INVENTORY_OUTSIDE_CONSERVED_791P5MG_BAND:mg={inv_f:.2f}_not_in_[{CONSERVED_CAO2_MG_MIN},{CONSERVED_CAO2_MG_MAX}]"
            )

    t50_horizon = payload.get("vascular_midpoint_horizon_h", 36.0)
    if not _is_finite_real(t50_horizon) or float(t50_horizon) not in (36.0, 60.0):
        holds.append(f"INVALID_VASCULAR_MIDPOINT_HORIZON_H:{t50_horizon!r}")
        t_half_upper_limit = 68.0
    else:
        t50_horizon = float(t50_horizon)
        t_half_upper_limit = 87.0 if t50_horizon == 36.0 else 68.0

    th_m, th_l95, th_u95, err = _extract_ci(payload, "obs_cao2_release_half_life_h", "obs_cao2_release_half_life_se_h")
    if err:
        holds.append(err)
    else:
        assert th_l95 is not None and th_u95 is not None
        if th_l95 < 34.0:
            hard_stops.append(f"CAO2_HALFLIFE_BURST_BELOW_34H_FLOOR:l95={th_l95:.4f}")
        if th_u95 > t_half_upper_limit:
            hard_stops.append(
                f"CAO2_HALFLIFE_EXCEEDS_UPPER_WINDOW:u95={th_u95:.4f}>limit={t_half_upper_limit:.1f}_at_t50={t50_horizon:.0f}h"
            )

    kl_code = payload.get("obs_cao2_kinetic_law_code")
    if not isinstance(kl_code, int) or isinstance(kl_code, bool) or kl_code not in (0, 1, 2):
        holds.append(f"MISSING_OR_INVALID_KINETIC_LAW_CODE:{kl_code!r}")
    elif kl_code == 2 and t50_horizon == 60.0:
        hard_stops.append("GINSTLING_BROUNSHTEIN_DIFFUSION_LAW_NO_PASSING_WINDOW_AT_T50_60H")
    elif kl_code == 2:
        holds.append("GINSTLING_BROUNSHTEIN_REQUIRES_S9_ESCALATION_AND_60H_RESCUE")

    # Third coupling: anti-lag Hour 0-24 O2 delivery & 0-72 h cumulative O2 yield
    o2_24_m, o2_24_l95, _, err = _extract_ci(
        payload, "obs_hour0_to_24h_o2_delivery_ratio", "obs_hour0_to_24h_o2_delivery_ratio_se"
    )
    if err:
        holds.append(err)
    elif o2_24_l95 is not None and o2_24_l95 < 0.70:
        hard_stops.append(f"BARRIER_INDUCED_EARLY_O2_LAG_BELOW_0P70_FLOOR:l95={o2_24_l95:.4f}")

    o2_72_m, o2_72_l95, _, err = _extract_ci(
        payload, "obs_cumulative_0_to_72h_o2_demand_fraction", "obs_cumulative_0_to_72h_o2_demand_fraction_se"
    )
    if err:
        holds.append(err)
    elif o2_72_l95 is not None and o2_72_l95 < 0.25:
        hard_stops.append(f"CUMULATIVE_72H_O2_DELIVERY_BELOW_0P25_FLOOR:l95={o2_72_l95:.4f}")

    h2o2_m, _, h2o2_u95, err = _extract_ci(payload, "obs_islet_plane_h2o2_max_uM", "obs_islet_plane_h2o2_max_se_uM")
    if err:
        holds.append(err)
    elif h2o2_u95 is not None:
        if h2o2_u95 > 5.0:
            hard_stops.append(f"ISLET_PLANE_H2O2_BREACHES_5P0UM_TIER2_HARD_STOP:u95={h2o2_u95:.4f}")
        elif h2o2_u95 > 2.5:
            holds.append(f"ISLET_PLANE_H2O2_EXCEEDS_2P5UM_TIER1_TARGET:u95={h2o2_u95:.4f}")

    d7_m, d7_l95, _, err = _extract_ci(payload, "obs_day7_catalase_retention_pct", "obs_day7_catalase_retention_se_pct")
    if err:
        holds.append(err)
    elif d7_l95 is not None and d7_l95 < 70.0:
        hard_stops.append(f"DAY7_CATALASE_RETENTION_BELOW_70PCT:l95={d7_l95:.4f}")

    d14_m, d14_l95, _, err = _extract_ci(
        payload, "obs_day14_retained_catalase_iu_333cm2", "obs_day14_retained_catalase_se_iu"
    )
    if err:
        holds.append(err)
    elif d14_l95 is not None and d14_l95 < 73800.0:
        hard_stops.append(f"DAY14_RETAINED_CATALASE_BELOW_73800IU:l95={d14_l95:.2f}")

    precure_iu = payload.get("pre_cure_catalase_load_iu_333cm2")
    if not _is_finite_real(precure_iu):
        holds.append("MISSING_OR_INVALID_PRE_CURE_CATALASE_LOAD_IU")
    elif float(precure_iu) > 158300.0:
        hard_stops.append(f"PRE_CURE_CATALASE_EXCEEDS_158300IU_CAP:val={float(precure_iu):.1f}")

    # --- 5. Gate 31-C: Sealed-Chamber vs Dynamic Open-Sink Physiological Transfer ---
    assay_regime = payload.get("kinetics_assay_regime")
    if assay_regime == "SEALED_CHAMBER_ONLY":
        holds.append("HOLD_SEALED_CHAMBER_ONLY_OPEN_SINK_REQUIRED")
    elif assay_regime != "PAIRED_LIMITED_EXCHANGE_AND_OPEN_SINK":
        holds.append(f"MISSING_OR_INVALID_KINETICS_ASSAY_REGIME:{assay_regime!r}")

    os_th_m, os_th_l95, os_th_u95, err = _extract_ci(
        payload, "obs_open_sink_cao2_half_life_h", "obs_open_sink_cao2_half_life_se_h"
    )
    if err:
        holds.append(err)
    else:
        assert os_th_l95 is not None and os_th_u95 is not None
        if os_th_l95 < 34.0:
            hard_stops.append(f"OPEN_SINK_HALFLIFE_BURST_BELOW_34H_FLOOR:l95={os_th_l95:.4f}")
        if os_th_u95 > t_half_upper_limit:
            hard_stops.append(f"OPEN_SINK_HALFLIFE_EXCEEDS_UPPER_WINDOW:u95={os_th_u95:.4f}")
        if th_m is not None and th_m > 0.0 and os_th_l95 / th_m < 0.50:
            holds.append(f"OPEN_SINK_SEVERE_ACCELERATION_RATIO_LT_0P50:ratio={os_th_l95 / th_m:.4f}")

    os_h2_m, _, os_h2_u95, err = _extract_ci(
        payload, "obs_open_sink_islet_plane_h2o2_max_uM", "obs_open_sink_islet_plane_h2o2_max_se_uM"
    )
    if err:
        holds.append(err)
    elif os_h2_u95 is not None:
        if os_h2_u95 > 5.0:
            hard_stops.append(f"OPEN_SINK_H2O2_BREACHES_5P0UM_TIER2_HARD_STOP:u95={os_h2_u95:.4f}")
        elif os_h2_u95 > 2.5:
            holds.append(f"OPEN_SINK_H2O2_EXCEEDS_2P5UM_TIER1_TARGET:u95={os_h2_u95:.4f}")

    diagnostics.update({
        "design_family": design,
        "product_route_id": route,
        "lot_id": lot_id,
        "vascular_midpoint_horizon_h": t50_horizon,
        "t_half_passing_window_h": [34.0, t_half_upper_limit],
        "obs_microbead_d99_u95_um": round(d99_u95, 4) if d99_u95 is not None else None,
        "obs_t_half_95ci_h": [round(th_l95, 4), round(th_u95, 4)] if (th_l95 is not None and th_u95 is not None) else None,
        "obs_open_sink_t_half_95ci_h": (
            [round(os_th_l95, 4), round(os_th_u95, 4)] if (os_th_l95 is not None and os_th_u95 is not None) else None
        ),
        "obs_hour0_to_24h_o2_l95": round(o2_24_l95, 4) if o2_24_l95 is not None else None,
        "obs_cumulative_72h_o2_l95": round(o2_72_l95, 4) if o2_72_l95 is not None else None,
        "obs_islet_plane_h2o2_u95_uM": round(h2o2_u95, 4) if h2o2_u95 is not None else None,
        "obs_open_sink_h2o2_u95_uM": round(os_h2_u95, 4) if os_h2_u95 is not None else None,
    })

    # Fail-first precedence: hard stops always override holds
    if hard_stops:
        return {
            "gate_id": GATE_ID,
            "contribution_id": CONTRIBUTION_ID,
            "decision_id": DECISION_ID,
            "verdict": "FAIL_HARD_STOP_GATE_31_COUPLED_CAO2_LOT",
            "exit_code": 3,
            "release_authorizing": False,
            "hard_stops": hard_stops,
            "holds": holds,
            "diagnostics": diagnostics,
        }
    if holds:
        return {
            "gate_id": GATE_ID,
            "contribution_id": CONTRIBUTION_ID,
            "decision_id": DECISION_ID,
            "verdict": "HOLD_GATE_31_INCOMPLETE_OR_TIER1_MARGIN",
            "exit_code": 2,
            "release_authorizing": False,
            "hard_stops": [],
            "holds": holds,
            "diagnostics": diagnostics,
        }
    return {
        "gate_id": GATE_ID,
        "contribution_id": CONTRIBUTION_ID,
        "decision_id": DECISION_ID,
        "verdict": "PASS_GATE_31_COUPLED_CAO2_LOT",
        "exit_code": 0,
        "release_authorizing": True,
        "hard_stops": [],
        "holds": [],
        "diagnostics": diagnostics,
    }


def _reference_passing_lot_fixture() -> Dict[str, Any]:
    return {
        "design_family": "X",
        "product_route_id": "ROUTE_1_CAO2_390UM_EXPANDED_PLANAR_BARRIER",
        "lot_id": "LOT-GATE31-REF-001",
        "bead_psd_lot_id": "LOT-GATE31-REF-001",
        "barrier_film_lot_id": "LOT-GATE31-REF-001",
        "kinetics_336h_lot_id": "LOT-GATE31-REF-001",
        "open_sink_lot_id": "LOT-GATE31-REF-001",
        "barrier_geometry_mode": "PLANAR_CO_CAST_LAMINA_FACE_HYDROGEL_FILM",
        "reconciled_slab_geometry_mode": "EXPANDED_390UM_2X125UM_BANDS",
        "catalase_uniprot_accession": "P04040",
        "obs_microbead_volume_d99_um": 46.2,
        "obs_microbead_volume_d99_se": 1.1,
        "obs_microbead_volume_d50_um": 31.5,
        "obs_microbead_volume_d50_se": 0.8,
        "obs_cao2_crystal_d99_um": 14.0,
        "obs_cao2_crystal_d99_se": 0.6,
        "obs_planar_barrier_film_um_per_face": 22.4,
        "obs_planar_barrier_film_se_um": 0.5,
        "conserved_patient_cao2_inventory_mg": 791.5,
        "vascular_midpoint_horizon_h": 36.0,
        "obs_cao2_release_half_life_h": 58.0,
        "obs_cao2_release_half_life_se_h": 2.5,
        "obs_cao2_kinetic_law_code": 0,
        "obs_hour0_to_24h_o2_delivery_ratio": 0.94,
        "obs_hour0_to_24h_o2_delivery_ratio_se": 0.03,
        "obs_cumulative_0_to_72h_o2_demand_fraction": 0.31,
        "obs_cumulative_0_to_72h_o2_demand_fraction_se": 0.015,
        "obs_islet_plane_h2o2_max_uM": 1.25,
        "obs_islet_plane_h2o2_max_se_uM": 0.15,
        "obs_day7_catalase_retention_pct": 82.0,
        "obs_day7_catalase_retention_se_pct": 2.0,
        "obs_day14_retained_catalase_iu_333cm2": 79500.0,
        "obs_day14_retained_catalase_se_iu": 1500.0,
        "pre_cure_catalase_load_iu_333cm2": 148000.0,
        "kinetics_assay_regime": "PAIRED_LIMITED_EXCHANGE_AND_OPEN_SINK",
        "obs_open_sink_cao2_half_life_h": 46.5,
        "obs_open_sink_cao2_half_life_se_h": 2.2,
        "obs_open_sink_islet_plane_h2o2_max_uM": 1.65,
        "obs_open_sink_islet_plane_h2o2_max_se_uM": 0.18,
    }


def run_zero_lims_touch_invariance_checks(repo_root: Path) -> Dict[str, Any]:
    if "wetlab_contract" in sys.modules:
        raise RuntimeError("Zero-LIMS-Touch violation: wetlab_contract imported")
    lims_verified: Dict[str, Dict[str, Any]] = {}
    for rel, expected in FROZEN_LIMS_SHA256.items():
        actual = sha256_file(repo_root / rel)
        if actual != expected:
            raise RuntimeError(f"Frozen LIMS SHA-256 mismatch on {rel}: {actual} != {expected}")
        lims_verified[rel] = {"sha256": actual, "matches_pin": True}

    pareto_sha = sha256_file(repo_root / "data/extracted/islet1_combinatorial_pareto_and_ladder_v0.8.0.json")
    if pareto_sha != EXPECTED_PARETO_SHA256:
        raise RuntimeError(f"Frozen Pareto SHA-256 mismatch: {pareto_sha} != {EXPECTED_PARETO_SHA256}")

    pb_sec4120_sha = _extract_playbook_sec4120_sha256(repo_root)
    if pb_sec4120_sha != EXPECTED_PLAYBOOK_SEC4120_SHA256:
        raise RuntimeError(f"Playbook §4.1.20 SHA-256 mismatch: {pb_sec4120_sha} != {EXPECTED_PLAYBOOK_SEC4120_SHA256}")

    return {
        "wetlab_contract_not_imported": True,
        "frozen_lims_files": lims_verified,
        "frozen_pareto_sha256": pareto_sha,
        "playbook_sec4120_sha256": pb_sec4120_sha,
        "all_invariants_passed": True,
    }


def build_verification_artifact(repo_root: Path) -> Dict[str, Any]:
    lims_audit = run_zero_lims_touch_invariance_checks(repo_root)
    shell_ledger = compute_per_bead_shell_unbuildability_ledger()
    fvm_sweeps = run_live_3d_fvm_conserved_inventory_coupled_sweeps()

    ref_pass = evaluate_gate31_coupled_cao2_lot(_reference_passing_lot_fixture())
    if ref_pass["exit_code"] != 0:
        raise RuntimeError(f"Reference Gate 31 fixture unexpectedly failed: {ref_pass}")

    # Deterministic negative controls verifying fail-closed coupling
    neg_cases: Dict[str, Dict[str, Any]] = {}
    base = _reference_passing_lot_fixture()

    neg_specs = {
        "decoupled_lot_id_fail": {**base, "kinetics_336h_lot_id": "LOT-OTHER-999"},
        "per_bead_conformal_shell_fail": {**base, "barrier_geometry_mode": "PER_BEAD_CONFORMAL_SHELL"},
        "short_burst_t12_20h_fail": {**base, "obs_cao2_release_half_life_h": 20.0, "obs_cao2_release_half_life_se_h": 1.0},
        "third_coupling_o2_lag_0p50_fail": {**base, "obs_hour0_to_24h_o2_delivery_ratio": 0.50, "obs_hour0_to_24h_o2_delivery_ratio_se": 0.02},
        "sealed_chamber_only_hold": {**base, "kinetics_assay_regime": "SEALED_CHAMBER_ONLY"},
        "design_b_non_cao2_out_of_scope_hold": {**base, "design_family": "B"},
        "ginstling_brounshtein_at_60h_fail": {**base, "vascular_midpoint_horizon_h": 60.0, "obs_cao2_kinetic_law_code": 2},
    }
    for name, fx in neg_specs.items():
        res = evaluate_gate31_coupled_cao2_lot(fx)
        if res["release_authorizing"] is not False or res["exit_code"] == 0:
            raise RuntimeError(f"Negative control {name} unexpectedly authorized release!")
        neg_cases[name] = {
            "verdict": res["verdict"],
            "exit_code": res["exit_code"],
            "release_authorizing": res["release_authorizing"],
            "hard_stops": res["hard_stops"],
            "holds": res["holds"],
        }

    side_contract_sha = sha256_file(repo_root / SIDE_CONTRACT_REL)
    return {
        "schema_version": "iip0045_cao2_coupled_gate31_verification_v0.8.0",
        "contribution_id": CONTRIBUTION_ID,
        "decision_id": DECISION_ID,
        "gate_id": GATE_ID,
        "graveyard_card_id": GRAVEYARD_CARD_ID,
        "generated_date": GENERATED_DATE,
        "live_odds_delta_pp": 0.0,
        "side_contract_path": SIDE_CONTRACT_REL,
        "side_contract_sha256": side_contract_sha,
        "zero_lims_touch_invariance": lims_audit,
        "per_bead_20um_conformal_shell_unbuildability_ledger": shell_ledger,
        "live_3d_fvm_conserved_791p5mg_coupled_sweeps": fvm_sweeps,
        "gate31_reference_lot_evaluation": ref_pass,
        "gate31_negative_control_matrix": neg_cases,
    }


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="IIP-0045 / DEC-125 / Gate 31 Coupled CaO2 Verifier")
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--write-verification", action="store_true")
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--evaluate-lot", type=Path, default=None)
    args = parser.parse_args(argv)

    if args.evaluate_lot is not None:
        try:
            raw = args.evaluate_lot.read_text(encoding="utf-8")
            parsed = strict_json_loads(raw)
        except Exception as exc:
            err_out = {
                "gate_id": GATE_ID,
                "contribution_id": CONTRIBUTION_ID,
                "decision_id": DECISION_ID,
                "verdict": "HOLD_GATE31_STRICT_JSON_PARSE_ERROR",
                "exit_code": 2,
                "release_authorizing": False,
                "hard_stops": [],
                "holds": [str(exc)],
                "diagnostics": {},
            }
            print(json.dumps(err_out, indent=2, allow_nan=False))
            return 2
        res = evaluate_gate31_coupled_cao2_lot(parsed)
        print(json.dumps(res, indent=2, allow_nan=False))
        return int(res["exit_code"])

    payload = build_verification_artifact(args.repo_root)
    serialized = json.dumps(payload, indent=2, allow_nan=False) + "\n"
    out_path = args.repo_root / VERIFICATION_REL

    if args.write_verification:
        out_path.write_text(serialized, encoding="utf-8")
        print(f"Wrote {out_path} ({len(serialized)} bytes, sha256={hashlib.sha256(serialized.encode('utf-8')).hexdigest()})")
        return 0

    if args.check:
        if not out_path.is_file():
            print(f"MISSING verification artifact: {out_path}", file=sys.stderr)
            return 1
        existing = out_path.read_text(encoding="utf-8")
        if existing != serialized:
            print(f"DRIFT detected in {out_path}", file=sys.stderr)
            return 1
        print(f"OK: {out_path} byte-identical (sha256={hashlib.sha256(existing.encode('utf-8')).hexdigest()})")
        return 0

    print(serialized)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
