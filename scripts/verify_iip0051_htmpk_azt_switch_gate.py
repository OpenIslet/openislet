#!/usr/bin/env python3
"""
Standalone Zero-LIMS-Touch Verifier & Executable Stage-0 Switch Evaluator for
IIP-0051 / DEC-131 / GATE-33 (`Gate 33-HTMPK-AZT-PK`) / GY-002 Amendment:
  "Bind Designs Y and D hTMPK-F105Y/AZT gates (Y-09 / D1-04) to clinical AZT
   exposure, intracellular AZT-MP/TP PK, >= 10^6-cell clonogenic dynamic range,
   Marin 2012 counter-evidence, and post-mitotic scope boundaries"
  (Community submission by Hayley / @hsmosshs; GitHub Issue #51)

Capabilities:
  1. Verifies strict Zero-LIMS-Touch & Frozen SHA-256 invariance across
     wetlab_contract.py, ingest_wetlab_results.py, wetlab_endpoint_contract_v0.8.0.json,
     iip0044_foundry_v1_3_biologics_side_contract_v0.8.0.json,
     islet1_combinatorial_pareto_and_ladder_v0.8.0.json, and Playbook sec 4.1.20.
  2. Re-derives exact clinical human AZT exposure anchors (Wang et al. 1999
     PMID:10390227: 1.5 ug/mL = 5.6129 uM alone, 1.2 ug/mL = 4.4903 uM with
     abacavir at MW 267.24 g/mol; 100-200 uM static in vitro = 17.82x-44.54x Cmax),
     rat mitochondrial TK2 IC50 context (7.0 uM, McKee et al. 2004 PMID:15371631),
     and clonogenic dynamic-range bounds (proving why 70% flow-cytometry death =
     0.5229 log10 is incommensurable with >= 4.0-log10 clonogenic clearance and
     why >= 10^6 plated clonogenic cells/arm are required).
  3. Provides fail-closed, strict-JSON executable Stage-0 Gate 33 adjudication
     (`evaluate_gate33_htmpk_azt_switch`, `--evaluate-azt-switch <json>`) with:
       - Separate promoter qualification (`CDK1p` Y-09 vs 404-bp `CDK1_300` D1-04)
       - Hard GY-002 rejection (`FAIL_GY002_POSTMITOTIC_SCOPE_VIOLATION`, exit 3)
         if claimed as a post-mitotic whole-graft erasability substitute
       - Rejection of supraphysiologic >= 50 uM-only AZT certification
       - Mandatory intracellular AZT-MP/TP LC-MS + >= 10^6 clonogenic arm +
         matched 10 nM AP1903 iCasp9 comparator + 1:100 mature Stage-7 beta-cell
         bystander viability/GSIS & mitochondrial safety check
       - Hard firewall preserving primary AAVS1 iCasp9 (`primary_aavs1_icasp9_gate_unaffected = True`)
  4. Audits Playbook Y-09/D1-04/R3P-05 unpinned AZT gap, GY-002 sync,
     ISLET-1-BLUEPRINT.md Design Y/D namespace disambiguation, and
     stage0_decision_tree_v1.json append-only block parity.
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

sys.dont_write_bytecode = True

SCRIPT_PATH = Path(__file__).resolve()
SCRIPT_DIR = SCRIPT_PATH.parent
REPO_ROOT = SCRIPT_DIR.parent

GENERATED_DATE = "2026-12-01"
CONTRIBUTION_ID = "IIP-0051"
DECISION_ID = "DEC-131"
GATE_ID = "GATE-33"
GATE_ALIAS = "Gate 33-HTMPK-AZT-PK"

SIDE_CONTRACT_REL = "data/protocols/iip0051_htmpk_azt_switch_gate33_side_contract_v0.8.0.json"
VERIFICATION_REL = "data/extracted/iip0051_htmpk_azt_switch_verification_v0.8.0.json"
PROTOCOL_DOC_REL = "docs/GATE-33-HTMPK-AZT-CLINICAL-PK-AND-CLONOGENIC-PROTOCOL.md"
DECISION_TREE_REL = "data/protocols/stage0_decision_tree_v1.json"
DECISION_TREE_KEY = "htmpk_f105y_azt_clinical_pk_and_clonogenic_gate33_iip_0051"
GRAVEYARD_REL = "data/graveyard/idea_graveyard_v0.5.json"
PLAYBOOK_REL = "docs/STAGE-0-EXECUTION-PLAYBOOK.md"
BLUEPRINT_REL = "ISLET-1-BLUEPRINT.md"
GATE0V_REL = "docs/GATE-0V-WHOLEGRAFT-PROTOCOL.md"

FROZEN_SHA256_PINS: Dict[str, str] = {
    "scripts/wetlab_contract.py": "6bb3955530f8f05d3b2e88f7a36c507804ddae2476dd1ebd685e39a945666de2",
    "scripts/ingest_wetlab_results.py": "e050593675170515382257ce379449db596c87cc06ffc26d31d128e127630cb1",
    "data/protocols/wetlab_endpoint_contract_v0.8.0.json": "757bc1d9c2722c129cc4fd5962e8995b9f5bc5f7035f8530f5716da9aa2ac26f",
    "data/protocols/iip0044_foundry_v1_3_biologics_side_contract_v0.8.0.json": "2003eab3e9e41e7752498029e781ea21f39b257a2d9cfcb809bfe6f7f794ad1c",
    "data/extracted/islet1_combinatorial_pareto_and_ladder_v0.8.0.json": "75025051bfef79dc3b9930e359b2b76d66da730f2e6b0afab06ca951c2875bea",
}
EXPECTED_PLAYBOOK_SEC4120_SHA256 = "e3fb5ec701678dfdeb62a77c15866327842b60b6b4c503cb86dfc79885a626a8"

GATE_STATUS = "LEGACY_V080_COMPARATOR_ONLY"
CANONICAL_WAVE6_SAFETY_SWITCH = "TBP::iCasp9 + B2M-/- CDK1::HSV-TK"
SUPERSEDED_BY_GATE_ID = "GATE-34"

ALLOWED_PROMOTER_CONSTRUCTS = frozenset({
    "DESIGN_Y_CLYBL_CDK1P_HTMPK_F105Y",
    "DESIGN_D_CLYBL_404BP_CDK1_300_HTMPK_F105Y",
})
FORBIDDEN_WAVE6_PLUS_PRODUCTS = frozenset({
    "ISLET1_DESIGN_A_V090_TBP_CANDIDATE",
    "ISLET1_DESIGN_B_V090",
    "ISLET1_DESIGN_X_V090",
    "ISLET1_DESIGN_Y_V3",
    "ISLET1_DESIGN_D1B_LEAN_K2",
    "ISLET1_ARM_Z_ENSC_V090",
})
AZT_MW_G_MOL = 267.24
HUMAN_CMAX_ALONE_UG_ML = 1.5
HUMAN_CMAX_WITH_ABC_UG_ML = 1.2
MIN_CERTIFYING_CLINICAL_AZT_PEAK_UM = 0.5
MAX_CERTIFYING_CLINICAL_AZT_PEAK_UM = 10.0
MIN_CLINICAL_AZT_DAYS = 5.0
MIN_CLINICAL_AZT_DAILY_AUC_UM_H = 20.0
MIN_CLONOGENIC_PLATED = 1_000_000
MIN_CLONOGENIC_L95_LOG10 = 4.0
MIN_PLATING_EFFICIENCY_ETA = 0.05
MIN_POST_WASHOUT_DAYS = 14.0
MIN_BYSTANDER_BETA_VIAB_L95_PCT = 85.0
MAX_BYSTANDER_BETA_VIAB_L95_PCT = 100.0
MIN_BYSTANDER_BETA_GSIS_L95_PCT = 85.0
MAX_BYSTANDER_BETA_GSIS_L95_PCT = 120.0
MIN_MTDNA_COPY_PCT_L95 = 80.0
MIN_MITO_DTTP_PCT_L95 = 75.0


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


def load_strict_json_text(text: str, label: str = "input") -> Any:
    try:
        return json.loads(
            text,
            parse_constant=_reject_nonfinite_constant,
            object_pairs_hook=_reject_duplicate_keys_pairs_hook,
        )
    except StrictJsonError:
        raise
    except Exception as exc:
        raise StrictJsonError(f"Invalid JSON in {label}: {exc}") from exc


def load_strict_json_file(path: Path) -> Any:
    return load_strict_json_text(path.read_text(encoding="utf-8"), label=str(path))


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _extract_playbook_sec4120_sha256(playbook_path: Path) -> str:
    pb_norm = playbook_path.read_text(encoding="utf-8").replace("\r\n", "\n")
    start_marker = "#### 4.1.20 Preregistered Autologous `D1b-Auto-C v2`"
    end_marker = "<!-- END_IIP0035_PLAYBOOK_SECTION_4_1_20 -->"
    start_idx = pb_norm.find(start_marker)
    end_idx = pb_norm.find(end_marker, start_idx if start_idx >= 0 else 0)
    if start_idx == -1 or end_idx == -1:
        raise RuntimeError("Could not locate Playbook section 4.1.20 canonical boundaries")
    body = pb_norm[start_idx:end_idx].strip()
    return hashlib.sha256(body.encode("utf-8")).hexdigest()


def _is_real_number(val: Any) -> bool:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        return False
    if isinstance(val, int) and abs(val) > 10 ** 300:
        return False
    try:
        return math.isfinite(float(val))
    except (OverflowError, ValueError, TypeError):
        return False


def _is_strict_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def _is_valid_hex64(val: Any) -> bool:
    return (
        isinstance(val, str)
        and len(val) == 64
        and all(c in "0123456789abcdef" for c in val)
        and val != ("0" * 64)
    )


def _poisson_upper_95(k: int) -> float:
    """Exact one-sided 95% upper Poisson mean bound (chi2_{2(k+1), 0.95}/2), O(1)-safe for large k."""
    if k == 0:
        return -math.log(0.05)  # 2.995732273553991
    if k > 5000:
        # Wilson-Hilferty approximation (rel error < 2e-8 for k > 5000, well below the 1e-4 gate tolerance)
        z = 1.6448536269514722
        kp1 = float(k + 1)
        return kp1 * ((1.0 - 1.0 / (9.0 * kp1) + z / (3.0 * math.sqrt(kp1))) ** 3)
    lo, hi = float(k), float(k) + 10.0 * math.sqrt(float(k)) + 20.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        log_terms = [i * math.log(mid) - mid - math.lgamma(i + 1) for i in range(0, k + 1)]
        m = max(log_terms)
        cdf = math.exp(m) * sum(math.exp(lt - m) for lt in log_terms)
        if cdf > 0.05:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def compute_azt_pk_and_clonogenic_anchors() -> Dict[str, Any]:
    """Re-derive exact human AZT Cmax micromolar conversions and clonogenic bounds."""
    cmax_alone_uM = (HUMAN_CMAX_ALONE_UG_ML / AZT_MW_G_MOL) * 1000.0
    cmax_abc_uM = (HUMAN_CMAX_WITH_ABC_UG_ML / AZT_MW_G_MOL) * 1000.0
    fold_100_lo = 100.0 / cmax_alone_uM
    fold_100_hi = 100.0 / cmax_abc_uM
    fold_200_lo = 200.0 / cmax_alone_uM
    fold_200_hi = 200.0 / cmax_abc_uM
    marin_70pct_log10 = -math.log10(1.0 - 0.70)
    # Exact 1-sided 95% binomial zero-survivor sample size for U95 <= 1e-4 (4-log10 kill):
    n_zero_surv_4log = math.ceil(math.log(0.05) / math.log(1.0 - 1e-4))
    return {
        "azt_mw_g_mol": AZT_MW_G_MOL,
        "human_300mg_cmax_alone_uM": round(cmax_alone_uM, 4),
        "human_300mg_cmax_with_abacavir_uM": round(cmax_abc_uM, 4),
        "static_100uM_vs_cmax_fold_range": [round(fold_100_lo, 2), round(fold_100_hi, 2)],
        "static_200uM_vs_cmax_fold_range": [round(fold_200_lo, 2), round(fold_200_hi, 2)],
        "rat_mitochondrial_tk2_ic50_uM": 7.0,
        "marin_2012_70pct_flow_death_nominal_log10": round(marin_70pct_log10, 4),
        "exact_zero_survivor_clonogenic_trials_for_u95_le_1e_4": n_zero_surv_4log,
        "min_required_clonogenic_cells_plated_per_arm": MIN_CLONOGENIC_PLATED,
    }


def evaluate_gate33_htmpk_azt_switch(observation: Mapping[str, Any]) -> Dict[str, Any]:
    """
    Fail-closed executable Stage-0 evaluator for Gate 33 (`Gate 33-HTMPK-AZT-PK`).

    HARD INVARIANTS:
      - `postmitotic_whole_graft_substitute_authorized` is ALWAYS False.
      - `primary_aavs1_icasp9_gate_unaffected` is ALWAYS True on chr13 backup HOLDs.
      - Claiming post-mitotic whole-graft substitution emits FAIL_GY002_POSTMITOTIC_SCOPE_VIOLATION (exit 3).
    """
    reasons: List[str] = []

    def _res(
        verdict: str,
        exit_code: int,
        chr13_qualified: bool,
        derived: Dict[str, Any],
    ) -> Dict[str, Any]:
        return {
            "gate_id": GATE_ID,
            "gate_alias": GATE_ALIAS,
            "gate_status": GATE_STATUS,
            "superseded_by_gate_id": SUPERSEDED_BY_GATE_ID,
            "canonical_wave6_safety_switch": CANONICAL_WAVE6_SAFETY_SWITCH,
            "wave6_plus_release_authorized": False,
            "verdict": verdict,
            "exit_code": exit_code,
            "chr13_backup_switch_qualified": bool(chr13_qualified),
            "postmitotic_whole_graft_substitute_authorized": False,
            "primary_aavs1_icasp9_gate_unaffected": True,
            "reasons": reasons,
            "derived_summary": derived,
        }

    if not isinstance(observation, Mapping):
        reasons.append("Observation payload must be a JSON object.")
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, {})

    # 0. REM-12 + MEDIUM-08: GATE-33 is LEGACY_V080_COMPARATOR_ONLY and strictly forbidden on ALL Wave-6+ arms AND Design A
    prod_id_raw = observation.get("product_id")
    arm_id_raw = observation.get("target_arm_id")
    for id_lbl, id_val in (("product_id", prod_id_raw), ("target_arm_id", arm_id_raw)):
        if id_val is not None:
            if not isinstance(id_val, str) or not id_val.strip():
                reasons.append(f"Invalid {id_lbl}={id_val!r}.")
                return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, {})
            u_id = id_val.strip().upper()
            u_compact = re.sub(r"[\s\-_.]+", "_", u_id)
            if (
                u_id in FORBIDDEN_WAVE6_PLUS_PRODUCTS
                or u_id in ("A", "B", "X", "Y", "D", "D1", "D1B", "Z")
                or u_compact in ("D1_B",)
                or u_id == "ISLET1_DESIGN_A_V080_REF"
                or "V090" in u_id
                or "V3" in u_id
                or "LEAN_K2" in u_id
                or bool(re.search(r"(?:^|_)(?:ARM|DESIGN)_?(?:A|B|X|Y|D1_?B|D1|D|Z)(?:$|_)", u_compact))
            ):
                reasons.append(
                    f"REM-12 HARD BLOCK: GATE-33 (hTMPK-F105Y / AZT) is {GATE_STATUS} and FORBIDDEN on "
                    f"canonical arm/product {id_val!r}; Wave-6 (IIP-0055 / DEC-136) retired hTMPK-F105Y "
                    f"(RYAFSGVAY HLA-A*24:02 neoepitope) in favor of {CANONICAL_WAVE6_SAFETY_SWITCH} ({SUPERSEDED_BY_GATE_ID}) "
                    "and Design A carries no hTMPK/AZT switch."
                )
                return _res("FAIL_GATE33_RETIRED_ON_WAVE6_PLUS_ARMS", 3, False, {id_lbl: id_val})

    # 1. Hard GY-002 post-mitotic scope boundary check
    claimed_pm = observation.get("claimed_as_postmitotic_whole_graft_substitute")
    if not isinstance(claimed_pm, bool):
        reasons.append("Missing boolean claimed_as_postmitotic_whole_graft_substitute declaration.")
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, {})
    if claimed_pm is True:
        reasons.append(
            "GY-002 HARD BLOCK: CDK1p/CDK1_300::hTMPK-F105Y is dividing-escape containment only "
            "and is NEVER a post-mitotic whole-graft erasability substitute for pan-lineage AAVS1 iCasp9/AP1903."
        )
        return _res("FAIL_GY002_POSTMITOTIC_SCOPE_VIOLATION", 3, False, {"claimed_postmitotic_substitute": True})

    # 2. Separate promoter architecture check (Y-09 CDK1p vs D1-04 404-bp CDK1_300)
    construct_id = observation.get("promoter_construct_id")
    if construct_id not in ALLOWED_PROMOTER_CONSTRUCTS:
        reasons.append(
            f"promoter_construct_id={construct_id!r} must be explicitly declared in {sorted(ALLOWED_PROMOTER_CONSTRUCTS)} "
            "(Y-09 CDK1p and D1-04 404-bp CDK1_300 must be qualified separately)."
        )
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, {})

    # 3. Validate clinical AZT PK, time-resolved exposure AUC, & quantitative intracellular AZT-MP/TP LC-MS (REM-12 / ASTRA-06)
    pk_arm = observation.get("clinical_azt_pk_arm")
    if not isinstance(pk_arm, Mapping):
        reasons.append("Missing clinical_azt_pk_arm object.")
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, {})

    peak_uM = pk_arm.get("certifying_azt_peak_uM")
    days = pk_arm.get("exposure_duration_days")
    exp_series = pk_arm.get("exposure_time_series_h_uM")
    azt_mp = pk_arm.get("intracellular_azt_mp_pmol_per_1e6")
    azt_tp = pk_arm.get("intracellular_azt_tp_pmol_per_1e6")
    lcms_sha = pk_arm.get("lcms_assay_receipt_sha256")
    if not _is_real_number(peak_uM) or float(peak_uM) <= 0.0:
        reasons.append(f"Invalid certifying_azt_peak_uM={peak_uM!r}.")
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, {})
    if not _is_real_number(days) or float(days) <= 0.0 or float(days) > 60.0:
        reasons.append(f"Invalid exposure_duration_days={days!r}.")
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, {})

    derived: Dict[str, Any] = {
        "promoter_construct_id": construct_id,
        "certifying_azt_peak_uM": float(peak_uM),
        "exposure_duration_days": float(days),
    }

    if float(peak_uM) > MAX_CERTIFYING_CLINICAL_AZT_PEAK_UM:
        reasons.append(
            f"Certifying AZT peak {float(peak_uM):.2f} uM exceeds clinical rescue ceiling "
            f"<= {MAX_CERTIFYING_CLINICAL_AZT_PEAK_UM:.1f} uM (human 300 mg oral Cmax ~4.49-5.61 uM; "
            "static 50-200 uM AZT may serve only as a non-certifying mechanistic positive control)."
        )
        return _res("HOLD_SUPRAPHYSIOLOGIC_AZT_ONLY_NOT_CLINICAL_PK", 2, False, derived)

    if float(peak_uM) < MIN_CERTIFYING_CLINICAL_AZT_PEAK_UM:
        reasons.append(
            f"Certifying AZT peak {float(peak_uM):.4f} uM is below pharmacologic lower bound "
            f"{MIN_CERTIFYING_CLINICAL_AZT_PEAK_UM:.2f} uM (rejects sub-pharmacologic exposure spoofing)."
        )
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)

    if float(days) < MIN_CLINICAL_AZT_DAYS:
        reasons.append(
            f"Clinical AZT rescue arm requires >= {MIN_CLINICAL_AZT_DAYS:.0f}-day exposure "
            "(avoiding false-failing 1-2 h single-pulse shortcuts)."
        )
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)

    # Mandatory time-resolved exposure series + trapezoidal AUC integral check (closes ASTRA-06 peak+duration loophole!)
    if not isinstance(exp_series, list) or len(exp_series) < 6:
        reasons.append("Missing mandatory exposure_time_series_h_uM (>= 6 time-resolved concentration points required for AUC verification).")
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)
    t_pts: List[float] = []
    c_pts: List[float] = []
    for idx, pt in enumerate(exp_series):
        if not isinstance(pt, Mapping) or not _is_real_number(pt.get("time_h")) or not _is_real_number(pt.get("azt_uM")):
            reasons.append(f"Malformed exposure_time_series_h_uM[{idx}].")
            return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)
        t_v = float(pt["time_h"])
        c_v = float(pt["azt_uM"])
        if t_v < 0.0 or c_v < 0.0 or c_v > MAX_CERTIFYING_CLINICAL_AZT_PEAK_UM + 1e-9:
            reasons.append(f"exposure_time_series_h_uM[{idx}] out of physical clinical bounds (t={t_v}, c={c_v} uM).")
            return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)
        if t_pts and t_v <= t_pts[-1]:
            reasons.append("exposure_time_series_h_uM times must be strictly increasing.")
            return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)
        t_pts.append(t_v)
        c_pts.append(c_v)
    expected_span_h = float(days) * 24.0
    actual_span_h = t_pts[-1] - t_pts[0]
    if t_pts[0] > 1e-6 or actual_span_h < expected_span_h - 1e-6 or actual_span_h > expected_span_h + 2.0:
        reasons.append(
            f"exposure_time_series_h_uM span [{t_pts[0]:.2f}, {t_pts[-1]:.2f}] h (len={actual_span_h:.2f} h) "
            f"must match declared exposure_duration_days={float(days):.2f} d ({expected_span_h:.1f} h, tol +2.0 h)."
        )
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)
    series_peak = max(c_pts)
    if abs(series_peak - float(peak_uM)) > max(0.10, 0.05 * float(peak_uM)):
        reasons.append(f"Declared certifying_azt_peak_uM={float(peak_uM):.3f} contradicts series peak {series_peak:.3f} uM.")
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)
    auc_uM_h = sum(0.5 * (c_pts[i] + c_pts[i + 1]) * (t_pts[i + 1] - t_pts[i]) for i in range(len(t_pts) - 1))
    min_auc = MIN_CLINICAL_AZT_DAILY_AUC_UM_H * float(days)
    max_auc = MAX_CERTIFYING_CLINICAL_AZT_PEAK_UM * actual_span_h + 1e-6
    derived["exposure_auc_uM_h"] = round(auc_uM_h, 4)
    if auc_uM_h < min_auc or auc_uM_h > max_auc:
        reasons.append(
            f"Time-resolved AZT exposure AUC={auc_uM_h:.2f} uM*h outside required multi-day clinical envelope "
            f"[{min_auc:.1f}, {max_auc:.1f}] uM*h (rejects brief spike-and-washout exposure spoofing)."
        )
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)

    # Verify sustained multi-day exposure across every 24-h window (blocks day-1-only spike + washout)
    def _interp_c(t_q: float) -> float:
        for i in range(len(t_pts) - 1):
            if t_pts[i] <= t_q <= t_pts[i + 1]:
                frac = (t_q - t_pts[i]) / (t_pts[i + 1] - t_pts[i])
                return c_pts[i] + frac * (c_pts[i + 1] - c_pts[i])
        return c_pts[-1]

    # MEDIUM-05: Enforce max consecutive sampling gap <= 24.0 h and per-day measured coverage (closes 167.6-h blind gap!)
    max_gap_h = max(t_pts[i + 1] - t_pts[i] for i in range(len(t_pts) - 1))
    derived["max_exposure_sampling_gap_h"] = round(max_gap_h, 4)
    if max_gap_h > 24.0 + 1e-6:
        reasons.append(
            f"exposure_time_series_h_uM has consecutive sampling gap {max_gap_h:.2f} h > 24.0 h "
            "(rejects blind interpolation across multi-day unmeasured gaps)."
        )
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)

    n_full_days = int(math.floor(float(days)))
    for d_idx in range(n_full_days):
        w0, w1 = 24.0 * d_idx, 24.0 * (d_idx + 1)
        if not any(w0 < t <= w1 + 1e-6 for t in t_pts):
            reasons.append(
                f"Day {d_idx + 1} ({w0:.0f}-{w1:.0f} h) lacks any measured time point in exposure_time_series_h_uM."
            )
            return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)
        knots = [w0] + [t for t in t_pts if w0 < t < w1] + [w1]
        day_auc = sum(
            0.5 * (_interp_c(knots[j]) + _interp_c(knots[j + 1])) * (knots[j + 1] - knots[j])
            for j in range(len(knots) - 1)
        )
        if day_auc < 5.0:
            reasons.append(
                f"Day {d_idx + 1} AZT exposure AUC={day_auc:.2f} uM*h < 5.0 uM*h floor "
                "(rejects single-day spike followed by multi-day washout)."
            )
            return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)

    # Quantitative LC-MS intracellular AZT-MP / AZT-TP verification (replaces bare boolean!)
    if (
        not _is_real_number(azt_mp) or not (0.0 < float(azt_mp) <= 1e6)
        or not _is_real_number(azt_tp) or not (1.0 <= float(azt_tp) <= 1e6)
        or not _is_valid_hex64(lcms_sha)
    ):
        reasons.append(
            "Missing or invalid quantitative intracellular LC-MS proof "
            "(requires intracellular_azt_mp_pmol_per_1e6 > 0, intracellular_azt_tp_pmol_per_1e6 >= 1.0, and 64-hex lcms_assay_receipt_sha256)."
        )
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)
    if "intracellular_azt_mp_tp_lcms_verified" in pk_arm:
        lcms_flag = pk_arm["intracellular_azt_mp_tp_lcms_verified"]
        if not isinstance(lcms_flag, bool) or lcms_flag is False:
            reasons.append(f"intracellular_azt_mp_tp_lcms_verified must be strict True when declared (got {lcms_flag!r}).")
            return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)
    derived.update({
        "intracellular_azt_mp_pmol_per_1e6": float(azt_mp),
        "intracellular_azt_tp_pmol_per_1e6": float(azt_tp),
        "lcms_assay_receipt_sha256": lcms_sha,
        "intracellular_azt_mp_tp_lcms_verified": True,
    })

    # 4. Validate clonogenic assay dynamic range, plating recovery proof, & quantitative 10 nM AP1903 comparator (REM-12)
    clono = observation.get("clonogenic_kill_assay")
    if not isinstance(clono, Mapping):
        reasons.append("Missing clonogenic_kill_assay object.")
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)

    assay_type = clono.get("assay_modality")
    n_plated = clono.get("n_clonogenic_cells_plated_per_arm")
    eta = clono.get("untreated_plating_efficiency_eta")
    spike_rec = clono.get("spike_in_recovery_verified_pct")
    obs_surv = clono.get("observed_surviving_colonies")
    l95_log10 = clono.get("l95_log10_dividing_kill")
    wash_days = clono.get("post_washout_observation_days")
    rebound_cols = clono.get("post_washout_rebound_colonies")
    ap_l95 = clono.get("ap1903_comparator_l95_log10_kill")
    ap_lot = clono.get("ap1903_comparator_lot_id")

    if assay_type != "CLONOGENIC_LIMITING_DILUTION_OUTGROWTH":
        reasons.append(
            f"assay_modality={assay_type!r} rejected: flow-cytometry-only readouts cannot resolve >= 4.0-log10 kill; "
            "CLONOGENIC_LIMITING_DILUTION_OUTGROWTH is required."
        )
        return _res("HOLD_INSUFFICIENT_CLONOGENIC_DYNAMIC_RANGE", 2, False, derived)

    if not _is_strict_int(n_plated) or n_plated < MIN_CLONOGENIC_PLATED or n_plated > 10**12:
        reasons.append(
            f"n_clonogenic_cells_plated_per_arm={n_plated!r} < {MIN_CLONOGENIC_PLATED:,} required for >= 4.0-log10 dynamic range."
        )
        return _res("HOLD_INSUFFICIENT_CLONOGENIC_DYNAMIC_RANGE", 2, False, derived)

    if (
        not _is_real_number(eta) or not (MIN_PLATING_EFFICIENCY_ETA <= float(eta) <= 1.0)
        or not _is_real_number(spike_rec) or not (50.0 <= float(spike_rec) <= 110.0)
    ):
        reasons.append(
            f"Missing or invalid plating recovery proof (untreated_plating_efficiency_eta={eta!r} in [0.05, 1.0], "
            f"spike_in_recovery_verified_pct={spike_rec!r} in [50, 110])."
        )
        return _res("HOLD_INSUFFICIENT_CLONOGENIC_DYNAMIC_RANGE", 2, False, derived)

    if (
        not _is_strict_int(obs_surv) or obs_surv < 0 or obs_surv > n_plated
        or not _is_real_number(l95_log10) or float(l95_log10) < 0.0
        or not _is_real_number(wash_days) or float(wash_days) < MIN_POST_WASHOUT_DAYS
        or not _is_strict_int(rebound_cols) or rebound_cols < 0
    ):
        reasons.append(
            "Missing or invalid quantitative clonogenic survival/rebound fields "
            "(observed_surviving_colonies, l95_log10_dividing_kill, post_washout_observation_days >= 14, post_washout_rebound_colonies)."
        )
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)

    n_eff = float(n_plated) * float(eta)
    u95_surv_count = _poisson_upper_95(obs_surv)
    max_zero_surv_l95_log10 = math.log10(max(1.0, n_eff / _poisson_upper_95(0)))
    max_resolvable_l95_log10 = math.log10(max(1.0, n_eff / u95_surv_count))
    if n_eff < 30_000.0:
        reasons.append(
            f"Effective clonogenic denominator n_eff = n_plated * eta = {n_eff:.1f} < 30,000 "
            "(insufficient plating recovery to prove >= 4.0-log10 kill)."
        )
        return _res("HOLD_INSUFFICIENT_CLONOGENIC_DYNAMIC_RANGE", 2, False, derived)

    # Reject physically impossible log10 kill claims (LOW-09: tightened tolerance 1e-4)
    if float(l95_log10) > max_resolvable_l95_log10 + 1e-4:
        reasons.append(
            f"Declared l95_log10_dividing_kill={float(l95_log10):.3f} exceeds physically resolvable 95% bound "
            f"{max_resolvable_l95_log10:.3f} log10 for n_eff={n_eff:.0f} and observed_surviving_colonies={obs_surv}."
        )
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)

    ap_comp_flag = clono.get("matched_10nM_ap1903_icasp9_comparator_included")
    if "matched_10nM_ap1903_icasp9_comparator_included" in clono:
        if not isinstance(ap_comp_flag, bool) or ap_comp_flag is False:
            reasons.append(f"matched_10nM_ap1903_icasp9_comparator_included must be strict True when declared (got {ap_comp_flag!r}).")
            return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)
    comp_max_l95_log10 = max_zero_surv_l95_log10
    if any(k in clono for k in ("comparator_n_plated", "comparator_eta", "comparator_observed_surviving_colonies")):
        c_n = clono.get("comparator_n_plated")
        c_eta = clono.get("comparator_eta")
        c_obs = clono.get("comparator_observed_surviving_colonies")
        if (
            not _is_strict_int(c_n) or c_n < 10_000
            or not _is_real_number(c_eta) or not (0.0 < float(c_eta) <= 1.0)
            or not _is_strict_int(c_obs) or c_obs < 0 or c_obs > c_n
        ):
            reasons.append(
                "Invalid comparator_n_plated, comparator_eta, or comparator_observed_surviving_colonies for AP1903 comparator arm."
            )
            return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)
        comp_n_eff = float(c_n) * float(c_eta)
        comp_max_l95_log10 = math.log10(max(1.0, comp_n_eff / _poisson_upper_95(c_obs)))
    if (
        not _is_real_number(ap_l95) or not (0.0 <= float(ap_l95) <= comp_max_l95_log10 + 1e-4)
        or not isinstance(ap_lot, str) or not ap_lot.strip()
    ):
        reasons.append(
            f"Matched 10 nM AP1903 iCasp9 comparator arm requires quantitative ap1903_comparator_l95_log10_kill "
            f"within physically resolvable ceiling ({comp_max_l95_log10:.4f} log10) and ap1903_comparator_lot_id."
        )
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)
    if float(ap_l95) < MIN_CLONOGENIC_L95_LOG10:
        reasons.append(
            f"Matched 10 nM AP1903 iCasp9 positive comparator failed dynamic-range check (l95={float(ap_l95):.2f} < 4.0 log10)."
        )
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)

    reb_flag = clono.get("zero_post_washout_colony_rebound")
    if "zero_post_washout_colony_rebound" in clono:
        if not isinstance(reb_flag, bool):
            reasons.append(f"zero_post_washout_colony_rebound must be strict bool when declared (got {reb_flag!r}).")
            return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)
    zero_rebound = (rebound_cols == 0) and (reb_flag is not False)

    # 5. Validate 1:100 spike-in mature Stage-7 beta-cell bystander & quantitative mitochondrial dTTP safety
    byst = observation.get("mature_beta_bystander_and_mito_safety")
    if not isinstance(byst, Mapping):
        reasons.append("Missing mature_beta_bystander_and_mito_safety object.")
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)

    viab_l95 = byst.get("mature_beta_viability_l95_pct")
    gsis_l95 = byst.get("mature_beta_gsis_retention_l95_pct")
    mtdna_l95 = byst.get("mtdna_copy_number_pct_of_vehicle_l95")
    dttp_l95 = byst.get("mitochondrial_dttp_pool_pct_of_vehicle_l95")
    if (
        not _is_real_number(viab_l95) or not (0.0 <= float(viab_l95) <= MAX_BYSTANDER_BETA_VIAB_L95_PCT)
        or not _is_real_number(gsis_l95) or not (0.0 <= float(gsis_l95) <= MAX_BYSTANDER_BETA_GSIS_L95_PCT)
        or not _is_real_number(mtdna_l95) or not (0.0 <= float(mtdna_l95) <= 150.0)
        or not _is_real_number(dttp_l95) or not (0.0 <= float(dttp_l95) <= 150.0)
    ):
        reasons.append(
            "Invalid or out-of-physical-bounds mature_beta_bystander_and_mito_safety fields "
            "(viab in [0,100]%, GSIS in [0,120]%, mtdna_copy_number_pct_of_vehicle_l95 & mitochondrial_dttp_pool_pct_of_vehicle_l95 in [0,150]%)."
        )
        return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)

    mito_flag = byst.get("mitochondrial_dttp_safety_check_passed")
    if "mitochondrial_dttp_safety_check_passed" in byst:
        if not isinstance(mito_flag, bool):
            reasons.append(f"mitochondrial_dttp_safety_check_passed must be strict bool when declared (got {mito_flag!r}).")
            return _res("HOLD_INVALID_OR_MISSING_INPUT", 2, False, derived)
    mito_ok = (
        float(mtdna_l95) >= MIN_MTDNA_COPY_PCT_L95
        and float(dttp_l95) >= MIN_MITO_DTTP_PCT_L95
        and (mito_flag is not False)
    )

    derived.update({
        "n_clonogenic_cells_plated_per_arm": n_plated,
        "untreated_plating_efficiency_eta": float(eta),
        "effective_clonogenic_n_eff": round(n_eff, 1),
        "max_resolvable_l95_log10": round(max_resolvable_l95_log10, 4),
        "observed_surviving_colonies": obs_surv,
        "l95_log10_dividing_kill": float(l95_log10),
        "post_washout_rebound_colonies": rebound_cols,
        "zero_post_washout_colony_rebound": zero_rebound,
        "ap1903_comparator_l95_log10_kill": float(ap_l95),
        "mature_beta_viability_l95_pct": float(viab_l95),
        "mature_beta_gsis_retention_l95_pct": float(gsis_l95),
        "mtdna_copy_number_pct_of_vehicle_l95": float(mtdna_l95),
        "mitochondrial_dttp_pool_pct_of_vehicle_l95": float(dttp_l95),
        "mitochondrial_dttp_safety_check_passed": mito_ok,
    })

    if float(viab_l95) < MIN_BYSTANDER_BETA_VIAB_L95_PCT or float(gsis_l95) < MIN_BYSTANDER_BETA_GSIS_L95_PCT or not mito_ok:
        reasons.append(
            f"Mature Stage-7 beta-cell sparing / mitochondrial safety failed "
            f"(viab L95={float(viab_l95):.1f}% [>=85%], GSIS L95={float(gsis_l95):.1f}% [>=85%], "
            f"mtDNA={float(mtdna_l95):.1f}% [>=80%], dTTP={float(dttp_l95):.1f}% [>=75%]; "
            "Sato 2013 bystander / McKee 2004 mitochondrial IC50 ~7 uM risk)."
        )
        return _res("HOLD_BYSTANDER_OR_MITOCHONDRIAL_BETA_TOXICITY", 2, False, derived)

    if float(l95_log10) < MIN_CLONOGENIC_L95_LOG10 or not zero_rebound:
        reasons.append(
            f"Clinical-exposure AZT dividing-cell clonogenic kill L95={float(l95_log10):.2f} log10 (< 4.0) "
            f"or post-washout colony rebound observed (rebound={rebound_cols}, zero_rebound={zero_rebound}). "
            "Holding chr13 hTMPK-F105Y switch credit while leaving primary AAVS1 iCasp9 gate unaffected."
        )
        return _res("HOLD_HTMPK_SWITCH_UNQUALIFIED", 2, False, derived)

    reasons.append(
        f"Qualified LEGACY_V080_COMPARATOR_ONLY {construct_id} dividing-cell containment switch under clinical AZT PK "
        f"({float(peak_uM):.2f} uM x {float(days):.0f} d, AUC={auc_uM_h:.1f} uM*h, L95={float(l95_log10):.2f} log10 across "
        f"n_eff={n_eff:,.0f}, mature beta spared). Forbidden on Wave-6+ arms; never a post-mitotic whole-graft substitute."
    )
    return _res("PASS_GATE33_HTMPK_DIVIDING_SWITCH_QUALIFIED", 0, True, derived)


def _build_valid_obs(construct_id: str = "DESIGN_Y_CLYBL_CDK1P_HTMPK_F105Y") -> Dict[str, Any]:
    return {
        "promoter_construct_id": construct_id,
        "claimed_as_postmitotic_whole_graft_substitute": False,
        "clinical_azt_pk_arm": {
            "certifying_azt_peak_uM": 5.0,
            "exposure_duration_days": 7.0,
            "exposure_time_series_h_uM": [
                {"time_h": 0.0, "azt_uM": 0.0},
                {"time_h": 2.0, "azt_uM": 5.0},
                {"time_h": 24.0, "azt_uM": 2.2},
                {"time_h": 48.0, "azt_uM": 2.4},
                {"time_h": 72.0, "azt_uM": 2.3},
                {"time_h": 96.0, "azt_uM": 2.2},
                {"time_h": 120.0, "azt_uM": 2.1},
                {"time_h": 144.0, "azt_uM": 1.95},
                {"time_h": 168.0, "azt_uM": 1.8},
            ],
            "intracellular_azt_mp_pmol_per_1e6": 18.5,
            "intracellular_azt_tp_pmol_per_1e6": 6.4,
            "lcms_assay_receipt_sha256": hashlib.sha256(b"gate33_lcms_azt_mp_tp_ref_v080").hexdigest(),
            "intracellular_azt_mp_tp_lcms_verified": True,
        },
        "clonogenic_kill_assay": {
            "assay_modality": "CLONOGENIC_LIMITING_DILUTION_OUTGROWTH",
            "n_clonogenic_cells_plated_per_arm": 1_000_000,
            "untreated_plating_efficiency_eta": 0.35,
            "spike_in_recovery_verified_pct": 92.0,
            "observed_surviving_colonies": 0,
            "l95_log10_dividing_kill": 4.35,
            "post_washout_observation_days": 21.0,
            "post_washout_rebound_colonies": 0,
            "zero_post_washout_colony_rebound": True,
            "ap1903_comparator_l95_log10_kill": 4.85,
            "ap1903_comparator_lot_id": "AP1903-COMP-LOT-01",
            "matched_10nM_ap1903_icasp9_comparator_included": True,
        },
        "mature_beta_bystander_and_mito_safety": {
            "mature_beta_viability_l95_pct": 93.5,
            "mature_beta_gsis_retention_l95_pct": 91.2,
            "mtdna_copy_number_pct_of_vehicle_l95": 95.0,
            "mitochondrial_dttp_pool_pct_of_vehicle_l95": 91.0,
            "mitochondrial_dttp_safety_check_passed": True,
        },
    }


def run_gate33_decision_table_self_tests() -> Dict[str, Any]:
    """Run 14 deterministic fail-closed self-tests on evaluate_gate33_htmpk_azt_switch."""
    r_pass_y = evaluate_gate33_htmpk_azt_switch(_build_valid_obs("DESIGN_Y_CLYBL_CDK1P_HTMPK_F105Y"))
    r_pass_d = evaluate_gate33_htmpk_azt_switch(_build_valid_obs("DESIGN_D_CLYBL_404BP_CDK1_300_HTMPK_F105Y"))

    # 3. Claiming post-mitotic whole-graft substitution -> FAIL_GY002 (exit 3)
    o_pm = _build_valid_obs()
    o_pm["claimed_as_postmitotic_whole_graft_substitute"] = True
    r_pm = evaluate_gate33_htmpk_azt_switch(o_pm)

    # 4. Supraphysiologic 100 uM static AZT only -> HOLD_SUPRAPHYSIOLOGIC
    o_hi = _build_valid_obs()
    o_hi["clinical_azt_pk_arm"]["certifying_azt_peak_uM"] = 100.0
    r_hi = evaluate_gate33_htmpk_azt_switch(o_hi)

    # 5. Flow cytometry only -> HOLD_INSUFFICIENT_CLONOGENIC_DYNAMIC_RANGE
    o_flow = _build_valid_obs()
    o_flow["clonogenic_kill_assay"]["assay_modality"] = "ANNEXIN_V_FLOW_CYTOMETRY"
    r_flow = evaluate_gate33_htmpk_azt_switch(o_flow)

    # 6. Underpowered clonogenic count (< 10^6) -> HOLD_INSUFFICIENT_CLONOGENIC_DYNAMIC_RANGE
    o_small = _build_valid_obs()
    o_small["clonogenic_kill_assay"]["n_clonogenic_cells_plated_per_arm"] = 50_000
    r_small = evaluate_gate33_htmpk_azt_switch(o_small)

    # 7. Sub-4-log10 kill (reproducing Marin-like incomplete clearance) -> HOLD_HTMPK_SWITCH_UNQUALIFIED, primary iCasp9 unaffected!
    o_low = _build_valid_obs()
    o_low["clonogenic_kill_assay"]["observed_surviving_colonies"] = 5000
    o_low["clonogenic_kill_assay"]["l95_log10_dividing_kill"] = 1.8
    r_low = evaluate_gate33_htmpk_azt_switch(o_low)

    # 8. Mature beta-cell bystander / mitochondrial toxicity -> HOLD_BYSTANDER_OR_MITOCHONDRIAL_BETA_TOXICITY
    o_byst = _build_valid_obs()
    o_byst["mature_beta_bystander_and_mito_safety"]["mature_beta_gsis_retention_l95_pct"] = 72.0
    r_byst = evaluate_gate33_htmpk_azt_switch(o_byst)

    # 9. Unrecognized / conflated promoter construct ID -> HOLD_INVALID_OR_MISSING_INPUT
    o_bad_p = _build_valid_obs("GENERIC_HTMPK_POOLED")
    r_bad_p = evaluate_gate33_htmpk_azt_switch(o_bad_p)

    # 10. Strict JSON NaN & duplicate-key rejection + universal invariants
    nan_rej = False
    try:
        load_strict_json_text('{"x": NaN}', "nan_probe")
    except StrictJsonError:
        nan_rej = True
    dup_rej = False
    try:
        load_strict_json_text('{"a": 1, "a": 2}', "dup_probe")
    except StrictJsonError:
        dup_rej = True

    # 11. REM-12: Wave-6+ arm/product rejected with FAIL_GATE33_RETIRED_ON_WAVE6_PLUS_ARMS (exit 3)
    o_w6 = _build_valid_obs()
    o_w6["product_id"] = "ISLET1_DESIGN_Y_V3"
    r_w6 = evaluate_gate33_htmpk_azt_switch(o_w6)

    # 12. REM-12 / ASTRA-06: Sub-pharmacologic 0.0001 uM peak OR 1-min spike + washout AUC rejected!
    o_tiny = _build_valid_obs()
    o_tiny["clinical_azt_pk_arm"]["certifying_azt_peak_uM"] = 0.0001
    r_tiny = evaluate_gate33_htmpk_azt_switch(o_tiny)
    o_spike = _build_valid_obs()
    o_spike["clinical_azt_pk_arm"]["exposure_time_series_h_uM"] = [
        {"time_h": 0.0, "azt_uM": 0.0},
        {"time_h": 0.05, "azt_uM": 5.0},
        {"time_h": 0.10, "azt_uM": 0.0},
        {"time_h": 48.0, "azt_uM": 0.0},
        {"time_h": 96.0, "azt_uM": 0.0},
        {"time_h": 168.0, "azt_uM": 0.0},
    ]
    r_spike = evaluate_gate33_htmpk_azt_switch(o_spike)

    # 13. REM-12: Impossible l95=999.0 log10 kill OR viability=999% rejected!
    o_k999 = _build_valid_obs()
    o_k999["clonogenic_kill_assay"]["l95_log10_dividing_kill"] = 999.0
    r_k999 = evaluate_gate33_htmpk_azt_switch(o_k999)
    o_v999 = _build_valid_obs()
    o_v999["mature_beta_bystander_and_mito_safety"]["mature_beta_viability_l95_pct"] = 999.0
    r_v999 = evaluate_gate33_htmpk_azt_switch(o_v999)

    # 14. REM-12: Unverified plating efficiency (eta=0.01 -> n_eff=10,000) rejected!
    o_eta = _build_valid_obs()
    o_eta["clonogenic_kill_assay"]["untreated_plating_efficiency_eta"] = 0.01
    r_eta = evaluate_gate33_htmpk_azt_switch(o_eta)

    all_res = [r_pass_y, r_pass_d, r_pm, r_hi, r_flow, r_small, r_low, r_byst, r_bad_p, r_w6, r_tiny, r_spike, r_k999, r_v999, r_eta]
    cases = {
        "01_design_y_cdk1p_clinical_pk_clonogenic_pass": (
            r_pass_y["verdict"] == "PASS_GATE33_HTMPK_DIVIDING_SWITCH_QUALIFIED"
            and r_pass_y["exit_code"] == 0
            and r_pass_y["chr13_backup_switch_qualified"] is True
            and r_pass_y["postmitotic_whole_graft_substitute_authorized"] is False
            and r_pass_y["gate_status"] == "LEGACY_V080_COMPARATOR_ONLY"
            and r_pass_y["wave6_plus_release_authorized"] is False
        ),
        "02_design_d_cdk1_300_separate_promoter_pass": (
            r_pass_d["verdict"] == "PASS_GATE33_HTMPK_DIVIDING_SWITCH_QUALIFIED"
            and r_pass_d["exit_code"] == 0
            and r_pass_d["chr13_backup_switch_qualified"] is True
        ),
        "03_postmitotic_substitute_claim_hard_blocks_gy002": (
            r_pm["verdict"] == "FAIL_GY002_POSTMITOTIC_SCOPE_VIOLATION"
            and r_pm["exit_code"] == 3
            and r_pm["chr13_backup_switch_qualified"] is False
        ),
        "04_supraphysiologic_100uM_azt_only_emits_hold": (
            r_hi["verdict"] == "HOLD_SUPRAPHYSIOLOGIC_AZT_ONLY_NOT_CLINICAL_PK"
            and r_hi["exit_code"] == 2
        ),
        "05_flow_cytometry_only_rejected_insufficient_dynamic_range": (
            r_flow["verdict"] == "HOLD_INSUFFICIENT_CLONOGENIC_DYNAMIC_RANGE"
            and r_flow["exit_code"] == 2
        ),
        "06_underpowered_50k_clonogenic_arm_rejected": (
            r_small["verdict"] == "HOLD_INSUFFICIENT_CLONOGENIC_DYNAMIC_RANGE"
            and r_small["exit_code"] == 2
        ),
        "07_sub_4log_kill_holds_chr13_preserving_primary_aavs1_icasp9": (
            r_low["verdict"] == "HOLD_HTMPK_SWITCH_UNQUALIFIED"
            and r_low["exit_code"] == 2
            and r_low["chr13_backup_switch_qualified"] is False
            and r_low["primary_aavs1_icasp9_gate_unaffected"] is True
        ),
        "08_mature_beta_bystander_or_mito_toxicity_emits_hold": (
            r_byst["verdict"] == "HOLD_BYSTANDER_OR_MITOCHONDRIAL_BETA_TOXICITY"
            and r_byst["exit_code"] == 2
        ),
        "09_conflated_generic_promoter_id_rejected": (
            r_bad_p["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
            and r_bad_p["exit_code"] == 2
        ),
        "10_strict_json_and_universal_scope_and_primary_switch_invariants": (
            nan_rej
            and dup_rej
            and all(r["postmitotic_whole_graft_substitute_authorized"] is False for r in all_res)
            and all(r["primary_aavs1_icasp9_gate_unaffected"] is True for r in all_res)
            and all(r["wave6_plus_release_authorized"] is False for r in all_res)
        ),
        "11_rem12_wave6_plus_arm_rejected_legacy_comparator_only": (
            r_w6["verdict"] == "FAIL_GATE33_RETIRED_ON_WAVE6_PLUS_ARMS"
            and r_w6["exit_code"] == 3
        ),
        "12_rem12_subpharmacologic_peak_and_spike_only_auc_rejected": (
            r_tiny["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
            and r_spike["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        ),
        "13_rem12_impossible_l95_999_and_viab_999_rejected": (
            r_k999["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
            and r_v999["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        ),
        "14_rem12_insufficient_plating_efficiency_eta_rejected": (
            r_eta["verdict"] == "HOLD_INSUFFICIENT_CLONOGENIC_DYNAMIC_RANGE"
        ),
    }
    if not all(cases.values()):
        failed = [k for k, v in cases.items() if not v]
        raise RuntimeError(f"Gate 33 self-tests failed: {failed}")
    return {
        "total_cases": len(cases),
        "all_passed": True,
        "universal_never_postmitotic_substitute_invariant": True,
        "universal_primary_icasp9_unaffected_invariant": True,
        "cases": cases,
    }


def audit_playbook_gy002_and_blueprint_sync(repo_root: Path) -> Dict[str, Any]:
    pb = (repo_root / PLAYBOOK_REL).read_text(encoding="utf-8")
    bp = (repo_root / BLUEPRINT_REL).read_text(encoding="utf-8")
    g0v = (repo_root / GATE0V_REL).read_text(encoding="utf-8")
    gy = load_strict_json_file(repo_root / GRAVEYARD_REL)
    dt = load_strict_json_file(repo_root / DECISION_TREE_REL)

    gy2 = next(
        (e for e in gy.get("graveyard_entries", []) if e.get("graveyard_id") == "GRAVEYARD_002_LINEAGE_RESTRICTED_G6PC2_OR_INS_ICASP9_SUICIDE_SWITCH"),
        None,
    )
    if gy2 is None:
        raise RuntimeError("GRAVEYARD_002 entry missing")
    gy2_blob = json.dumps(gy2, ensure_ascii=False)
    gy2_synced = all(
        tok in gy2_blob
        for tok in ("IIP-0051", "GATE-33", "hTMPK-F105Y", "never a post-mitotic whole-graft erasability substitute", "23186165", "10390227", "15371631")
    )
    bp_synced = all(
        tok in bp
        for tok in ("IIP-0051", "GATE-33", "hTMPK-F105Y", "Design Y-FullStack v2", "D1b-Auto-C v2", "23186165")
    )
    dt_blk = dt.get(DECISION_TREE_KEY)
    dt_synced = isinstance(dt_blk, dict) and dt_blk.get("gate_id") == GATE_ID and dt_blk.get("contribution_id") == CONTRIBUTION_ID

    return {
        "playbook_has_tyms_postmitotic_caveat": "never a post-mitotic whole-graft erasability substitute" in pb,
        "gate0v_is_ap1903_panlineage_only_confirmed": ("AZT" not in g0v and "hTMPK" not in g0v),
        "gy002_severity_preserved": gy2.get("severity_level") == "BLOCK",
        "gy002_grid_entry_count": len(gy.get("graveyard_entries", [])),
        "offgrid_guardrail_count": len(gy.get("off_grid_molecular_dead_end_guardrails", {}).get("guardrails", [])),
        "gy002_iip0051_addendum_synced": gy2_synced,
        "blueprint_design_y_d_and_htmpk_synced": bp_synced,
        "decision_tree_gate33_block_synced": dt_synced,
    }


def build_verification_report(repo_root: Path) -> Dict[str, Any]:
    pin_checks: Dict[str, Dict[str, Any]] = {}
    for rel, expected in FROZEN_SHA256_PINS.items():
        actual = sha256_file(repo_root / rel)
        pin_checks[rel] = {
            "expected_sha256": expected,
            "actual_sha256": actual,
            "matched": actual == expected,
        }
        if actual != expected:
            raise RuntimeError(f"Frozen SHA-256 pin mismatch for {rel}: {actual} != {expected}")

    pb_sha = _extract_playbook_sec4120_sha256(repo_root / PLAYBOOK_REL)
    if pb_sha != EXPECTED_PLAYBOOK_SEC4120_SHA256:
        raise RuntimeError(f"Playbook sec 4.1.20 SHA-256 mismatch: {pb_sha} != {EXPECTED_PLAYBOOK_SEC4120_SHA256}")

    sc = load_strict_json_file(repo_root / SIDE_CONTRACT_REL)
    if sc.get("gate_id") != GATE_ID or sc.get("contribution_id") != CONTRIBUTION_ID:
        raise RuntimeError("Side contract gate_id/contribution_id mismatch")

    pk_anchors = compute_azt_pk_and_clonogenic_anchors()
    self_tests = run_gate33_decision_table_self_tests()
    audit = audit_playbook_gy002_and_blueprint_sync(repo_root)

    if not (
        audit["playbook_has_tyms_postmitotic_caveat"]
        and audit["gate0v_is_ap1903_panlineage_only_confirmed"]
        and audit["gy002_severity_preserved"]
        and audit["gy002_iip0051_addendum_synced"]
        and audit["blueprint_design_y_d_and_htmpk_synced"]
        and audit["decision_tree_gate33_block_synced"]
    ):
        raise RuntimeError(f"Audit check failed: {audit}")

    return {
        "schema_version": "iip0051_htmpk_azt_switch_verification_v0.8.0",
        "contribution_id": CONTRIBUTION_ID,
        "decision_id": DECISION_ID,
        "gate_id": GATE_ID,
        "gate_alias": GATE_ALIAS,
        "generated_date": GENERATED_DATE,
        "live_headline_delta_pp_today": 0.0,
        "zero_lims_touch_and_frozen_pins": {
            "all_pins_matched": True,
            "playbook_sec4120_sha256_matched": True,
            "pins": pin_checks,
        },
        "clinical_azt_pk_and_clonogenic_anchors": pk_anchors,
        "gate33_decision_table_self_tests": self_tests,
        "cross_document_and_graveyard_audit": audit,
        "all_checks_passed": True,
    }


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="IIP-0051 / Gate 33 hTMPK-F105Y/AZT switch verifier and evaluator")
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--output", type=Path, default=None, help="Write deterministic verification JSON receipt")
    parser.add_argument("--check", action="store_true", help="Verify on-disk receipt matches recomputed output")
    parser.add_argument("--evaluate-azt-switch", type=Path, default=None, help="Evaluate a Stage-0 Gate 33 JSON payload")
    args = parser.parse_args(argv)

    if args.evaluate_azt_switch is not None:
        try:
            obs = load_strict_json_file(args.evaluate_azt_switch)
        except Exception as exc:
            err_out = {
                "gate_id": GATE_ID,
                "gate_alias": GATE_ALIAS,
                "verdict": "HOLD_INVALID_OR_MISSING_INPUT",
                "exit_code": 2,
                "chr13_backup_switch_qualified": False,
                "postmitotic_whole_graft_substitute_authorized": False,
                "primary_aavs1_icasp9_gate_unaffected": True,
                "reasons": [f"Strict JSON parse failure: {exc}"],
                "derived_summary": {},
            }
            print(json.dumps(err_out, indent=2, ensure_ascii=False))
            return 2
        res = evaluate_gate33_htmpk_azt_switch(obs)
        print(json.dumps(res, indent=2, ensure_ascii=False))
        return int(res["exit_code"])

    report = build_verification_report(args.repo_root)
    rendered = json.dumps(report, indent=2, ensure_ascii=False) + "\n"

    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered, encoding="utf-8")
        print(f"Wrote {args.output} (all_checks_passed={report['all_checks_passed']})")
        return 0

    if args.check:
        target = args.repo_root / VERIFICATION_REL
        if not target.is_file():
            print(f"ERROR: Missing receipt {target}", file=sys.stderr)
            return 1
        actual = target.read_text(encoding="utf-8")
        if actual != rendered:
            print(f"ERROR: On-disk receipt {target} drifts from recomputed output", file=sys.stderr)
            return 1
        print(
            f"PASS: {target.name} byte-exact | cmax={report['clinical_azt_pk_and_clonogenic_anchors']['human_300mg_cmax_alone_uM']} uM "
            f"| self_tests={report['gate33_decision_table_self_tests']['total_cases']}/{report['gate33_decision_table_self_tests']['total_cases']}"
        )
        return 0

    print(rendered)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
