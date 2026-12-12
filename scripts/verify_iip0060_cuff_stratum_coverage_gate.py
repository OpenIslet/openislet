#!/usr/bin/env python3
"""
Standalone Zero-LIMS-Touch Executable Verifier for IIP-0060 / DEC-141 / GATE-39:
Cuff Humoral Multi-Stratum Coverage Reconciliation, Product-Bound Omission Guard,
Anti-PEG Upper-Tail Titre Characterization, and DAY28 Primed-Serum Disambiguation.

Hardened under REM-01 / REM-02 / REM-35:
- Fail-closed duplicate-stratum detection (order-independent; never overwrites failures)
- Strict non-bool exact integer donor/failure counts & finite real titre/fold distributions
- Blocks cuff_present=False contradictions on cuff-declaring payloads
- Enforces Design-A strict zero-additional-biologics firewall across ALL protein cuffs
  (including SA-FasL, Cuff v2.0, retired ADIPOQ-HexaFasL, and whitespace-padded IDs)
- Permanently rejects retired ADIPOQ-HexaFasL arm (GY-013 / R4O-02)
- Canonical wetlab_contract.py <-> GATE-39 arm-ID & status adapter + Zero-LIMS-Touch
  DAY28 n=6..11 companion adjudication path
- CLI modes: default self-tests, --write-receipt, --check, --evaluate-lot <json>

Zero wetlab_contract.py imports; zero mutations to frozen LIMS contracts,
ingest_wetlab_results.py, FASTAs, or live odds (+0.00 pp).
Deterministic under -B and -O -B.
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
    ROOT / "data" / "protocols" / "iip0060_cuff_stratum_coverage_side_contract_v0.9.0.json"
)
DEFAULT_RECEIPT_PATH = (
    ROOT / "data" / "extracted" / "iip0060_cuff_stratum_coverage_verification_v0.9.0.json"
)

CLEARED_STATUS = "CLEARED_CUFF_HUMORAL_HYDROLYSIS_AND_HEPATOCYTE_SAFETY_GATE"
WETLAB_DAY28_N_HOLD_STATUS = "HOLD_CUFF_ANTI_PEG_OR_DAY28_ANTI_SA_HUMORAL_COMPLEMENT_OR_COFACTOR_FAILED"
STATUS_KEYS = (
    "single_stratum_status",
    "cuff_humoral_and_safety_status",
    "cuff_humoral_and_hepatocyte_gate_status",
)
CRIT_95_MULT = 1.644854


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


def _quantile_linear(sorted_vals: list[float], q: float) -> float:
    if not sorted_vals:
        return 0.0
    if len(sorted_vals) == 1:
        return sorted_vals[0]
    pos = q * (len(sorted_vals) - 1)
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return sorted_vals[lo]
    frac = pos - lo
    return sorted_vals[lo] * (1.0 - frac) + sorted_vals[hi] * frac


def clopper_pearson_u95_zero_failures(n: int, eta: float = 1.0) -> float:
    if not _is_strict_int(n) or n <= 0 or not _is_strict_finite_real(eta) or float(eta) <= 0.0:
        return 1.0
    if n > 10 ** 300:
        return 0.0
    try:
        inv_n = 1.0 / float(n)
    except OverflowError:
        return 0.0
    return min(1.0, (1.0 - (0.05 ** inv_n)) / float(eta))


def _extract_batch_status(batch: dict[str, Any]) -> tuple[str | None, str | None]:
    found: dict[str, str] = {}
    for k in STATUS_KEYS:
        val = batch.get(k)
        if val is not None:
            if not isinstance(val, str) or not val.strip() or val != val.strip():
                return None, f"FAIL_CUFF_MALFORMED_STATUS_FIELD: {k} must be an unpadded non-empty string."
            found[k] = val
    if not found:
        return None, None
    unique_vals = set(found.values())
    if len(unique_vals) > 1:
        return None, f"FAIL_CUFF_CONTRADICTORY_STATUS_FIELDS: conflicting statuses {found!r}."
    return next(iter(unique_vals)), None


def _validate_day28_companion_safety_panel(
    batch: dict[str, Any],
    cuff_arm: str,
) -> tuple[bool, list[str]]:
    """Verify every quantitative safety threshold in wetlab_contract.py:5289-5320 for DAY28 n=6..11."""
    panel = batch.get("day28_companion_safety_panel")
    if not isinstance(panel, dict):
        return False, ["missing day28_companion_safety_panel dict required for DAY28 n=6..11 companion adjudication"]

    errs: list[str] = []
    # Core upper/lower 95% thresholds mirroring wetlab_contract.py:5289-5320 verbatim
    upper_checks = [
        ("surface_c3b_deposition_pct_u95", 5.0),
        ("soluble_sc5b9_pct_u95", 5.0),
        ("macrophage_fcgammar_cytokine_fold_u95", 1.5),
        ("hepatocyte_72h_caspase37_fold_u95", 1.20),
        ("hepatocyte_72h_alt_ldh_fold_u95", 1.20),
    ]
    lower_checks = [
        ("primed_serum_thbd_apc_retention_pct_l95", 80.0, 150.0),
        ("primed_serum_cfh_c3b_cleavage_retention_pct_l95", 80.0, 150.0),
        ("dpr_ring_hydrolysis_pct_l95", 98.0, 100.0),
    ]
    if panel.get("dpr_ring_hydrolysis_lcms_verified") is not True:
        errs.append("dpr_ring_hydrolysis_lcms_verified must be True")

    is_dpr_covalent = cuff_arm in (
        "DPR_HYDROLYZED_CFH_THBD_T0_TNC_FASL",
        "DPR_HYDROLYZED_CFH_THBD_FASL_FREE",
    )
    if is_dpr_covalent:
        if panel.get("conjugate_disulfide_and_site_occupancy_lcms_verified") is not True:
            errs.append("conjugate_disulfide_and_site_occupancy_lcms_verified must be True for DPR covalent arm")
        upper_checks.append(("unreacted_free_thiol_pct_u95", 5.0))

    is_fasl_free = cuff_arm in (
        "DPR_HYDROLYZED_CFH_THBD_FASL_FREE",
        "CUFF_V2_ACELLULAR_SCR1_THBD_CD200",
        "ZWITTERIONIC_ALGINATE_PEG_FREE_CUFF",
    )
    if not is_fasl_free:
        upper_checks.extend([
            ("shed_14d_hsa_bioactive_fasl_pct_u95", 5.0),
            ("primed_serum_fasl_ec50_fold_shift_u95", 2.0),
        ])
        lower_checks.extend([
            ("primed_serum_fasl_ec50_fold_shift_l95", 0.50, 2.0),
            ("primed_serum_fasl_emax_apoptosis_pct_l95", 80.0, 120.0),
        ])
        if panel.get("hexafasl_inventory_within_provisional_cap_verified") is not True:
            errs.append("hexafasl_inventory_within_provisional_cap_verified must be True")

    for key, max_val in upper_checks:
        v = panel.get(key)
        if not _is_strict_finite_real(v) or float(v) < 0.0 or float(v) > max_val:
            errs.append(f"{key}={v!r} failed [0, {max_val}]")
    for key, min_val, phys_max in lower_checks:
        v = panel.get(key)
        if not _is_strict_finite_real(v) or float(v) < min_val or float(v) > phys_max:
            errs.append(f"{key}={v!r} failed [{min_val}, {phys_max}]")
    if not is_fasl_free:
        ec_l = panel.get("primed_serum_fasl_ec50_fold_shift_l95")
        ec_u = panel.get("primed_serum_fasl_ec50_fold_shift_u95")
        if _is_strict_finite_real(ec_l) and _is_strict_finite_real(ec_u) and float(ec_l) > float(ec_u):
            errs.append(f"primed_serum_fasl_ec50_fold_shift_l95={ec_l} > u95={ec_u}")

    return len(errs) == 0, errs


def adapt_wetlab_contract_cuff_batch(
    wetlab_result: dict[str, Any],
    *,
    lot_id: str,
    assembled_device_lot_scope: str,
    raw_observations: dict[str, Any] | None = None,
    donor_anti_peg_igg_ng_ml: list[float] | None = None,
    paired_pre_vs_day28_anti_sa_fold_values: list[float] | None = None,
    donor_ids: list[str] | None = None,
    receipt_id: str | None = None,
) -> dict[str, Any]:
    """Lossless adapter translating scripts/wetlab_contract.py output into a GATE-39 batch receipt."""
    ra = wetlab_result.get("resolved_architecture_assignments", wetlab_result)
    ev = ra.get("biomaterial_antigen_humoral_and_human_cuff_evaluation") or {}
    status = (
        ev.get("cuff_humoral_and_safety_status")
        or ra.get("cuff_humoral_and_hepatocyte_gate_status")
    )
    stratum = ev.get("cuff_serum_challenge_stratum")
    if stratum is None and raw_observations is not None:
        stratum = raw_observations.get("cuff_serum_challenge_stratum")

    obs = raw_observations or {}

    def _to_exact_int(val: Any) -> Any:
        if _is_strict_int(val):
            return val
        if _is_strict_finite_real(val):
            fv = float(val)
            if abs(fv) <= 1e15 and fv.is_integer():
                return int(round(fv))
        return val

    batch: dict[str, Any] = {
        "cuff_serum_challenge_stratum": stratum,
        "lot_id": lot_id,
        "assembled_device_lot_scope": assembled_device_lot_scope,
        "single_stratum_status": status,
        "cuff_humoral_and_safety_status": ev.get("cuff_humoral_and_safety_status"),
        "cuff_humoral_and_hepatocyte_gate_status": ra.get("cuff_humoral_and_hepatocyte_gate_status"),
        "cuff_bioconjugation_arm_from_wetlab": ev.get("cuff_bioconjugation_arm"),
        "obs_cuff_serum_donor_count": _to_exact_int(obs.get("obs_cuff_serum_donor_count")),
        "obs_cuff_serum_failing_donor_count": _to_exact_int(obs.get("obs_cuff_serum_failing_donor_count")),
    }
    if receipt_id is not None:
        batch["receipt_id"] = receipt_id
    if donor_ids is not None:
        batch["donor_ids"] = list(donor_ids)
    if donor_anti_peg_igg_ng_ml is not None:
        batch["donor_anti_peg_igg_ng_ml"] = list(donor_anti_peg_igg_ng_ml)
        batch["anti_peg_donors_ge_1000ng_ml"] = sum(
            1 for v in donor_anti_peg_igg_ng_ml if _is_strict_finite_real(v) and float(v) >= 1000.0
        )
    if paired_pre_vs_day28_anti_sa_fold_values is not None:
        batch["paired_pre_vs_day28_anti_sa_fold_values"] = list(paired_pre_vs_day28_anti_sa_fold_values)
        batch["paired_pre_vs_day28_anti_sa_fold_documented"] = True

    # Populate DAY28 n=6..11 companion panel directly from explicit raw_observations (mean + SE) when available
    if stratum == "DAY28_SA_FASL_PRIMED_SERA" and obs:
        def _u95(mean_k: str, se_k: str) -> float | None:
            m, s = obs.get(mean_k), obs.get(se_k)
            if _is_strict_finite_real(m) and _is_strict_finite_real(s) and float(s) >= 0.0:
                return float(m) + CRIT_95_MULT * float(s)
            return None

        def _l95(mean_k: str, se_k: str) -> float | None:
            m, s = obs.get(mean_k), obs.get(se_k)
            if _is_strict_finite_real(m) and _is_strict_finite_real(s) and float(s) >= 0.0:
                return float(m) - CRIT_95_MULT * float(s)
            return None

        batch["day28_companion_safety_panel"] = {
            "dpr_ring_hydrolysis_lcms_verified": obs.get("cuff_dpr_ring_hydrolysis_lcms_verified") is True,
            "dpr_ring_hydrolysis_pct_l95": _l95("obs_cuff_dpr_ring_hydrolysis_pct", "obs_cuff_dpr_ring_hydrolysis_se"),
            "conjugate_disulfide_and_site_occupancy_lcms_verified": obs.get("cuff_conjugate_disulfide_and_site_occupancy_lcms_verified") is True,
            "unreacted_free_thiol_pct_u95": _u95("obs_cuff_unreacted_free_thiol_pct", "obs_cuff_unreacted_free_thiol_se"),
            "surface_c3b_deposition_pct_u95": _u95("obs_cuff_surface_c3b_deposition_pct_pos_ctrl", "obs_cuff_surface_c3b_deposition_se"),
            "soluble_sc5b9_pct_u95": _u95("obs_cuff_soluble_sc5b9_pct_pos_ctrl", "obs_cuff_soluble_sc5b9_se"),
            "macrophage_fcgammar_cytokine_fold_u95": _u95("obs_cuff_macrophage_fcgammar_cytokine_fold", "obs_cuff_macrophage_fcgammar_cytokine_se"),
            "primed_serum_thbd_apc_retention_pct_l95": _l95("obs_cuff_primed_serum_thbd_apc_retention_pct", "obs_cuff_primed_serum_thbd_apc_retention_se"),
            "primed_serum_cfh_c3b_cleavage_retention_pct_l95": _l95("obs_cuff_primed_serum_cfh_c3b_cleavage_retention_pct", "obs_cuff_primed_serum_cfh_c3b_cleavage_retention_se"),
            "hepatocyte_72h_caspase37_fold_u95": _u95("obs_cuff_hepatocyte_72h_caspase37_fold", "obs_cuff_hepatocyte_72h_caspase37_se"),
            "hepatocyte_72h_alt_ldh_fold_u95": _u95("obs_cuff_hepatocyte_72h_alt_ldh_fold", "obs_cuff_hepatocyte_72h_alt_ldh_se"),
            "hexafasl_inventory_within_provisional_cap_verified": obs.get("cuff_hexafasl_inventory_within_provisional_cap_verified") is True,
            "shed_14d_hsa_bioactive_fasl_pct_u95": _u95("obs_cuff_14d_hsa_shed_bioactive_fasl_pct", "obs_cuff_14d_hsa_shed_bioactive_fasl_se"),
            "primed_serum_fasl_ec50_fold_shift_u95": _u95("obs_cuff_primed_serum_fasl_ec50_fold_shift", "obs_cuff_primed_serum_fasl_ec50_fold_se"),
            "primed_serum_fasl_ec50_fold_shift_l95": _l95("obs_cuff_primed_serum_fasl_ec50_fold_shift", "obs_cuff_primed_serum_fasl_ec50_fold_se"),
            "primed_serum_fasl_emax_apoptosis_pct_l95": _l95("obs_cuff_primed_serum_fasl_emax_apoptosis_pct", "obs_cuff_primed_serum_fasl_emax_apoptosis_se"),
        }
    return batch


def evaluate_gate39_cuff_coverage(lot_manifest: dict[str, Any], side_contract: dict[str, Any]) -> dict[str, Any]:
    """Fail-closed evaluation of cross-stratum cuff humoral coverage on a Stage-0 lot manifest."""
    reasons: list[str] = []
    warnings: list[str] = []

    def _gate39_out(payload: dict[str, Any], *, pid: Any = None, lid: Any = None) -> dict[str, Any]:
        out = {
            "gate_id": "GATE-39",
            "producer_gate_id": "GATE-39",
        }
        if isinstance(lid, str) and lid.strip() and lid == lid.strip():
            out["lot_id"] = lid
        if isinstance(pid, str) and pid.strip() and pid == pid.strip():
            out["product_id"] = pid
        out.update(payload)
        return out

    if not isinstance(lot_manifest, dict):
        return _gate39_out({
            "verdict": "HOLD_MALFORMED_LOT_MANIFEST",
            "pass": False,
            "release_authorizing": False,
            "authority_scope": "COMPANION_CUFF_STRATUM_COVERAGE",
            "reasons": ["HOLD_MALFORMED_LOT_MANIFEST: lot_manifest must be a JSON object."],
            "warnings": [],
            "diagnostics": {},
        })

    rules = side_contract["cuff_arm_and_product_binding_rules"]
    design_a_ids = set(rules["design_a_product_ids"])
    allowed_products = set(rules.get("allowed_canonical_product_ids", []))
    retired_arms = set(rules.get("permanently_retired_cuff_arms", []))
    arm_aliases = dict(rules.get("cuff_arm_canonical_aliases", {}))

    raw_product_id = lot_manifest.get("product_id")
    raw_lot_id = lot_manifest.get("lot_id")
    if not isinstance(raw_product_id, str) or not raw_product_id.strip():
        return _gate39_out({
            "verdict": "HOLD_UNDECLARED_PRODUCT_ID",
            "pass": False,
            "release_authorizing": False,
            "authority_scope": "COMPANION_CUFF_STRATUM_COVERAGE",
            "reasons": ["HOLD_UNDECLARED_PRODUCT_ID: product_id must be a non-empty canonical string."],
            "warnings": [],
            "diagnostics": {"product_id": raw_product_id},
        }, lid=raw_lot_id)
    product_id = raw_product_id.strip()
    cuff_present = lot_manifest.get("cuff_present")
    raw_cuff_arm = lot_manifest.get("cuff_bioconjugation_arm")
    cuff_arm = raw_cuff_arm.strip() if isinstance(raw_cuff_arm, str) else raw_cuff_arm
    batches = lot_manifest.get("stratum_batch_receipts")

    # 1. Enforce Wave-6 Design A strict zero-additional-biologics firewall FIRST (across ALL protein cuffs & whitespace variants)
    sa_flag_present = "streptavidin_free_cuff_verified" in lot_manifest
    peg_flag_present = "peg_free_cuff_verified" in lot_manifest
    sa_flag_raw = lot_manifest.get("streptavidin_free_cuff_verified")
    peg_flag_raw = lot_manifest.get("peg_free_cuff_verified")
    has_any_cuff_evidence = bool(
        cuff_present is True
        or (isinstance(cuff_arm, str) and cuff_arm != "")
        or (isinstance(batches, list) and len(batches) > 0)
        or (sa_flag_present and sa_flag_raw is not False)
        or (peg_flag_present and peg_flag_raw is not False)
        or lot_manifest.get("streptavidin_free_verification_evidence") is not None
        or lot_manifest.get("peg_free_verification_evidence") is not None
    )
    if product_id in design_a_ids and has_any_cuff_evidence:
        return _gate39_out({
            "verdict": "BLOCK_DESIGN_A_ZERO_ADDITIONAL_BIOLOGIC_BOUNDARY",
            "pass": False,
            "release_authorizing": False,
            "authority_scope": "COMPANION_CUFF_STRATUM_COVERAGE",
            "reasons": [
                "BLOCK_DESIGN_A_ZERO_ADDITIONAL_BIOLOGIC_BOUNDARY: Design A forbids ALL additional protein/bioconjugation cuffs "
                "(including Cuff v2.0, SA-FasL, retired ADIPOQ-HexaFasL, and whitespace variants) beyond its pre-existing passive P04040 catalase hydrogel."
            ],
            "warnings": [],
            "diagnostics": {"product_id": product_id, "raw_product_id": raw_product_id, "cuff_bioconjugation_arm": cuff_arm},
        }, pid=product_id, lid=raw_lot_id)

    if raw_product_id != product_id:
        return _gate39_out({
            "verdict": "HOLD_MALFORMED_PRODUCT_ID_WHITESPACE",
            "pass": False,
            "release_authorizing": False,
            "authority_scope": "COMPANION_CUFF_STRATUM_COVERAGE",
            "reasons": [f"HOLD_MALFORMED_PRODUCT_ID_WHITESPACE: product_id {raw_product_id!r} contains leading/trailing whitespace."],
            "warnings": [],
            "diagnostics": {"product_id": product_id, "raw_product_id": raw_product_id},
        }, lid=raw_lot_id)

    if allowed_products and product_id not in allowed_products:
        return _gate39_out({
            "verdict": "HOLD_UNDECLARED_PRODUCT_ID",
            "pass": False,
            "release_authorizing": False,
            "authority_scope": "COMPANION_CUFF_STRATUM_COVERAGE",
            "reasons": [f"HOLD_UNDECLARED_PRODUCT_ID: {product_id!r} not in canonical OpenIslet product registry."],
            "warnings": [],
            "diagnostics": {"product_id": product_id},
        }, pid=product_id, lid=raw_lot_id)

    # S2-MEDIUM-04: Require strict bool whenever streptavidin_free_cuff_verified or peg_free_cuff_verified is present (BOTH cuff_present=False and cuff_present=True)
    for flag_k in ("streptavidin_free_cuff_verified", "peg_free_cuff_verified"):
        if flag_k in lot_manifest and not isinstance(lot_manifest[flag_k], bool):
            return _gate39_out({
                "verdict": "FAIL_CUFF_INVALID_BOOLEAN_FLAG",
                "pass": False,
                "release_authorizing": False,
                "authority_scope": "COMPANION_CUFF_STRATUM_COVERAGE",
                "reasons": [
                    f"FAIL_CUFF_INVALID_BOOLEAN_FLAG: {flag_k} must be strict bool when present, got {lot_manifest[flag_k]!r}."
                ],
                "warnings": [],
                "diagnostics": {"product_id": product_id, "cuff_present": cuff_present, flag_k: lot_manifest[flag_k]},
            }, pid=product_id, lid=raw_lot_id)

    # 2. Explicit non-cuff protection (never bypass when cuff fields, receipts, or malformed non-list batches are present)
    if cuff_present is False:
        malformed_batches = batches is not None and not isinstance(batches, list)
        if malformed_batches or has_any_cuff_evidence or (cuff_arm is not None and cuff_arm != ""):
            return _gate39_out({
                "verdict": "FAIL_CUFF_CONTRADICTORY_NON_CUFF_DECLARATION",
                "pass": False,
                "release_authorizing": False,
                "authority_scope": "COMPANION_CUFF_STRATUM_COVERAGE",
                "reasons": [
                    "FAIL_CUFF_CONTRADICTORY_NON_CUFF_DECLARATION: cuff_present=False contradicts declared cuff_bioconjugation_arm, stratum_batch_receipts (or malformed non-list batches), or cuff verification flags."
                ],
                "warnings": [],
                "diagnostics": {"product_id": product_id, "cuff_present": False, "cuff_bioconjugation_arm": cuff_arm},
            }, pid=product_id, lid=raw_lot_id)
        return _gate39_out({
            "verdict": "NOT_APPLICABLE_NON_CUFF_LOT",
            "pass": True,
            "release_authorizing": False,
            "authority_scope": "COMPANION_CUFF_STRATUM_COVERAGE",
            "reasons": [],
            "warnings": [],
            "diagnostics": {"product_id": product_id, "cuff_present": False},
        }, pid=product_id, lid=raw_lot_id)

    if cuff_present is not True:
        return _gate39_out({
            "verdict": "HOLD_UNDECLARED_CUFF_PRESENCE",
            "pass": False,
            "release_authorizing": False,
            "authority_scope": "COMPANION_CUFF_STRATUM_COVERAGE",
            "reasons": ["HOLD_UNDECLARED_CUFF_PRESENCE: lot manifest must explicitly declare boolean cuff_present."],
            "warnings": [],
            "diagnostics": {"product_id": product_id},
        }, pid=product_id, lid=raw_lot_id)

    if isinstance(raw_cuff_arm, str) and raw_cuff_arm != cuff_arm:
        reasons.append(f"HOLD_MALFORMED_CUFF_ARM_WHITESPACE: cuff_bioconjugation_arm {raw_cuff_arm!r} contains leading/trailing whitespace.")

    # 3. Permanently retired cuff arm check (GY-013 / R4O-02)
    if cuff_arm in retired_arms:
        return _gate39_out({
            "verdict": "FAIL_CUFF_PERMANENTLY_RETIRED_ARM",
            "pass": False,
            "release_authorizing": False,
            "authority_scope": "COMPANION_CUFF_STRATUM_COVERAGE",
            "reasons": [
                f"FAIL_CUFF_PERMANENTLY_RETIRED_ARM: cuff arm {cuff_arm!r} is permanently retired under GY-013 / wave6_canonical_arm_manifest.json."
            ],
            "warnings": [],
            "diagnostics": {"product_id": product_id, "cuff_bioconjugation_arm": cuff_arm},
        }, pid=product_id, lid=raw_lot_id)

    canonical_cuff_arm = arm_aliases.get(cuff_arm, cuff_arm) if isinstance(cuff_arm, str) else cuff_arm

    lot_id = lot_manifest.get("lot_id")
    device_scope = lot_manifest.get("assembled_device_lot_scope")
    if not isinstance(lot_id, str) or not lot_id.strip() or not isinstance(device_scope, str) or not device_scope.strip():
        reasons.append("HOLD_MISSING_LOT_OR_DEVICE_SCOPE: non-empty string lot_id and assembled_device_lot_scope required for cross-stratum reconciliation.")
    elif lot_id != lot_id.strip() or device_scope != device_scope.strip():
        reasons.append(
            f"HOLD_MALFORMED_LOT_OR_DEVICE_SCOPE_WHITESPACE: lot_id={lot_id!r}, assembled_device_lot_scope={device_scope!r} cannot have leading/trailing whitespace."
        )

    if not isinstance(batches, list) or len(batches) == 0:
        return _gate39_out({
            "verdict": "HOLD_CUFF_OMISSION_BYPASS_BLOCKED",
            "pass": False,
            "release_authorizing": False,
            "authority_scope": "COMPANION_CUFF_STRATUM_COVERAGE",
            "reasons": [
                "HOLD_CUFF_OMISSION_BYPASS_BLOCKED: cuff_present=True lot submitted zero cuff stratum batch receipts (omission bypass blocked regardless of opt-in boolean)."
            ],
            "warnings": [],
            "diagnostics": {"product_id": product_id, "cuff_present": True, "submitted_strata": []},
        }, pid=product_id, lid=lot_id)

    allowed_strata = set(side_contract["allowed_cuff_serum_challenge_strata"])
    sa_bearing_set = set(rules["streptavidin_bearing_cuff_arms"])
    sa_free_set = set(rules["streptavidin_free_cuff_arms"])
    sa_bearing = cuff_arm in sa_bearing_set or canonical_cuff_arm in sa_bearing_set
    sa_free_arm = cuff_arm in sa_free_set or canonical_cuff_arm in sa_free_set

    if not sa_bearing and not sa_free_arm:
        reasons.append(f"HOLD_UNRECOGNIZED_CUFF_ARM: {cuff_arm!r} not in Gate 39 allowed cuff arms.")

    # Evidence-backed SA-free and PEG-free verification (no bare booleans waiving mandatory strata)
    sa_free_verified = False
    if lot_manifest.get("streptavidin_free_cuff_verified") is True:
        if sa_bearing:
            reasons.append("FAIL_CUFF_CONTRADICTORY_SA_FREE_CLAIM: streptavidin_free_cuff_verified=True forbidden on streptavidin-bearing cuff arm.")
        elif sa_free_arm:
            ev_sa = lot_manifest.get("streptavidin_free_verification_evidence")
            if (
                isinstance(ev_sa, dict)
                and _is_strict_finite_real(ev_sa.get("residual_sa_ng_per_cm2"))
                and 0.0 <= float(ev_sa["residual_sa_ng_per_cm2"]) <= 0.1
                and _is_sha256_hex(ev_sa.get("assay_receipt_sha256"))
            ):
                sa_free_verified = True
            else:
                reasons.append(
                    "HOLD_CUFF_SA_FREE_EVIDENCE_MISSING: streptavidin_free_cuff_verified=True requires quantitative "
                    "streptavidin_free_verification_evidence (0 <= residual_sa_ng_per_cm2 <= 0.1 and 64-hex assay_receipt_sha256)."
                )

    peg_free_verified = False
    if lot_manifest.get("peg_free_cuff_verified") is True:
        if canonical_cuff_arm != "ZWITTERIONIC_ALGINATE_PEG_FREE_CUFF":
            reasons.append(
                f"FAIL_CUFF_CONTRADICTORY_PEG_FREE_CLAIM: peg_free_cuff_verified=True forbidden on PEG-bearing arm {cuff_arm!r}."
            )
        else:
            ev_peg = lot_manifest.get("peg_free_verification_evidence")
            if (
                isinstance(ev_peg, dict)
                and _is_strict_finite_real(ev_peg.get("residual_peg_ppm"))
                and 0.0 <= float(ev_peg["residual_peg_ppm"]) <= 1.0
                and _is_sha256_hex(ev_peg.get("assay_receipt_sha256"))
            ):
                peg_free_verified = True
            else:
                reasons.append(
                    "HOLD_CUFF_PEG_FREE_EVIDENCE_MISSING: peg_free_cuff_verified=True requires quantitative "
                    "peg_free_verification_evidence (0 <= residual_peg_ppm <= 1.0 and 64-hex assay_receipt_sha256)."
                )

    # Required strata by cuff chemistry
    required_baseline = ["NORMAL_DONOR_SERA"]
    if not peg_free_verified:
        required_baseline.append("HIGH_ANTI_PEG_IGG_GT_500NG_ML")
    if sa_bearing or not (sa_free_arm and sa_free_verified):
        required_baseline.append("ANTI_SA_POSITIVE_HUMAN_SERA")
    require_day28_primed = bool(sa_bearing or not (sa_free_arm and sa_free_verified))

    req_cfg = side_contract["stratum_requirements"]
    min_base_n = int(req_cfg["baseline_prevalence_strata_min_donors"])
    min_day28_n = int(req_cfg["day28_primed_sera_policy"]["min_independent_primed_donors"])
    upper_tail_cfg = req_cfg["high_anti_peg_upper_tail_policy"]
    min_upper_tail = int(upper_tail_cfg["min_upper_tail_donors"])

    # Collect ALL receipts without ever overwriting duplicates (order-independent)
    receipts_by_stratum: dict[str, list[tuple[int, dict[str, Any]]]] = {}
    seen_receipt_ids: set[str] = set()
    for idx, b in enumerate(batches):
        if not isinstance(b, dict):
            reasons.append(f"HOLD_MALFORMED_BATCH_RECEIPT: index {idx} not a dict.")
            continue
        rid = b.get("receipt_id")
        if rid is not None:
            if not isinstance(rid, str) or not rid.strip() or rid != rid.strip():
                reasons.append(f"HOLD_MALFORMED_RECEIPT_ID: batch index {idx} has invalid or whitespace-padded receipt_id={rid!r}.")
            elif rid in seen_receipt_ids:
                reasons.append(f"FAIL_CUFF_DUPLICATE_RECEIPT_ID: duplicate receipt_id {rid!r} across batches.")
            else:
                seen_receipt_ids.add(rid)
        if b.get("pooled_across_strata") is True or isinstance(b.get("cuff_serum_challenge_stratum"), list):
            reasons.append("FAIL_CUFF_ILLEGAL_STRATUM_POOLING: pooling across donor strata is prohibited (IIP-0020 / DEC-099).")
            continue
        st = b.get("cuff_serum_challenge_stratum")
        if st not in allowed_strata:
            reasons.append(f"FAIL_CUFF_ILLEGAL_STRATUM_POOLING: invalid stratum {st!r}.")
            continue
        if b.get("lot_id") != lot_id or b.get("assembled_device_lot_scope") != device_scope:
            reasons.append(
                f"HOLD_CUFF_CROSS_LOT_PROVENANCE_MISMATCH: stratum {st} lot/scope ({b.get('lot_id')}/{b.get('assembled_device_lot_scope')}) != ({lot_id}/{device_scope})."
            )
            continue
        batch_arm = b.get("cuff_bioconjugation_arm_from_wetlab")
        if batch_arm is not None:
            if not isinstance(batch_arm, str) or not batch_arm.strip():
                reasons.append(f"FAIL_CUFF_CROSS_ARM_RECEIPT_MISMATCH: stratum {st} has invalid cuff_bioconjugation_arm_from_wetlab={batch_arm!r}.")
                continue
            norm_batch_arm = arm_aliases.get(batch_arm.strip(), batch_arm.strip())
            if norm_batch_arm != canonical_cuff_arm:
                reasons.append(
                    f"FAIL_CUFF_CROSS_ARM_RECEIPT_MISMATCH: stratum {st} wetlab arm {batch_arm!r} (canonical {norm_batch_arm!r}) "
                    f"!= lot arm {cuff_arm!r} (canonical {canonical_cuff_arm!r})."
                )
                continue
        receipts_by_stratum.setdefault(st, []).append((idx, b))

    # Fail closed on ANY duplicate stratum (never overwrite!)
    for st in sorted(receipts_by_stratum.keys()):
        if len(receipts_by_stratum[st]) > 1:
            reasons.append(
                f"FAIL_CUFF_DUPLICATE_STRATUM_RECEIPT: stratum {st} submitted {len(receipts_by_stratum[st])} receipts; "
                "silent duplicate overwrite is forbidden."
            )

    # Check completeness
    missing: list[str] = [s for s in required_baseline if s not in receipts_by_stratum]
    if require_day28_primed and "DAY28_SA_FASL_PRIMED_SERA" not in receipts_by_stratum:
        missing.append("DAY28_SA_FASL_PRIMED_SERA")
    if missing:
        reasons.append(f"HOLD_CUFF_SERUM_STRATUM_COVERAGE_INCOMPLETE: missing required strata {missing}.")

    # Validate EVERY submitted receipt across all strata in deterministic stratum order
    u95_by_stratum: dict[str, float] = {}
    titer_summary_by_stratum: dict[str, dict[str, float | int]] = {}
    day28_adjudication_mode: str | None = None

    for st in sorted(receipts_by_stratum.keys()):
        for idx, b in receipts_by_stratum[st]:
            n_donors = b.get("obs_cuff_serum_donor_count")
            n_fail = b.get("obs_cuff_serum_failing_donor_count")
            if not _is_strict_int(n_donors) or not _is_strict_int(n_fail):
                reasons.append(
                    f"FAIL_CUFF_INVALID_DONOR_COUNTS: {st} (batch {idx}) requires exact non-bool integer donor and failing counts "
                    f"(got n={n_donors!r}, fail={n_fail!r})."
                )
                continue
            if n_donors <= 0 or n_donors > 10 ** 6 or n_fail < 0 or n_fail > n_donors:
                reasons.append(
                    f"FAIL_CUFF_INVALID_DONOR_COUNTS: {st} (batch {idx}) invalid counts n={n_donors}, fail={n_fail} (require 1 <= n <= 1,000,000 and 0 <= fail <= n)."
                )
                continue

            if "donor_ids" in b and b["donor_ids"] is not None:
                dids = b["donor_ids"]
                if (
                    not isinstance(dids, list)
                    or len(dids) != n_donors
                    or any(not isinstance(d, str) or not d.strip() or d != d.strip() for d in dids)
                    or len(set(dids)) != n_donors
                ):
                    reasons.append(
                        f"FAIL_CUFF_INVALID_DONOR_REGISTRY: {st} (batch {idx}) donor_ids must list {n_donors} unique unpadded non-empty donor IDs."
                    )

            status_val, status_err = _extract_batch_status(b)
            if status_err is not None:
                reasons.append(status_err)
            elif status_val == CLEARED_STATUS:
                if n_donors < min_base_n:
                    # R2-MATH-01: Frozen wetlab_contract.py (L5307) unconditionally holds whenever
                    # n_donors < min_base_n (12), so CLEARED_STATUS with n < 12 is impossible and
                    # cannot be allowed to bypass the 14-field DAY28 companion safety panel.
                    reasons.append(
                        f"FAIL_CUFF_INCONSISTENT_DIRECT_CLEARED_BELOW_PRODUCER_FLOOR: {st} reported {CLEARED_STATUS!r} "
                        f"with n={n_donors} < producer floor {min_base_n} (frozen wetlab_contract.py holds n < {min_base_n}; "
                        f"DAY28 n in [{min_day28_n}, {min_base_n - 1}] requires {WETLAB_DAY28_N_HOLD_STATUS!r} + 14-field companion safety panel)."
                    )
                elif st == "DAY28_SA_FASL_PRIMED_SERA":
                    day28_adjudication_mode = "DIRECT_CLEARED"
            elif (
                st == "DAY28_SA_FASL_PRIMED_SERA"
                and status_val == WETLAB_DAY28_N_HOLD_STATUS
                and min_day28_n <= n_donors < min_base_n
                and n_fail == 0
            ):
                panel_ok, panel_errs = _validate_day28_companion_safety_panel(b, str(canonical_cuff_arm or ""))
                if panel_ok:
                    day28_adjudication_mode = "DAY28_COMPANION_ADJUDICATED_N_6_TO_11"
                else:
                    reasons.append(
                        f"FAIL_CUFF_STRATUM_BATCH_NOT_CLEARED: {st} DAY28 n={n_donors} companion safety panel failed ({'; '.join(panel_errs)})."
                    )
            else:
                reasons.append(f"FAIL_CUFF_STRATUM_BATCH_NOT_CLEARED: {st} status={status_val!r}.")

            if n_fail > 0:
                reasons.append(f"FAIL_CUFF_STRATUM_DONOR_FAILURE: {st} recorded {n_fail} failing donors (max allowed = 0).")

            if st == "DAY28_SA_FASL_PRIMED_SERA":
                if n_donors < min_day28_n:
                    reasons.append(f"HOLD_CUFF_DAY28_PRIMED_UNDERPOWERED: {st} n={n_donors} < {min_day28_n}.")
                elif n_donors < min_base_n:
                    warnings.append(
                        f"DAY28_PRIMED_SERA_POST_EXPOSURE_N_LT_12: n={n_donors} (U95={clopper_pearson_u95_zero_failures(n_donors):.4f}); n>=12 recommended where available."
                    )
                folds = b.get("paired_pre_vs_day28_anti_sa_fold_values")
                if (
                    not isinstance(folds, list)
                    or len(folds) != n_donors
                    or not all(_is_strict_finite_real(v) and 1.0 < float(v) <= 1e6 for v in folds)
                ):
                    reasons.append(
                        "HOLD_CUFF_DAY28_PRIMED_FOLD_UNDOCUMENTED: paired_pre_vs_day28_anti_sa_fold_values must supply "
                        f"{n_donors} finite >1.0 paired fold-induction values (bare booleans insufficient)."
                    )
                else:
                    s_folds = sorted(float(v) for v in folds)
                    med_fold = _quantile_linear(s_folds, 0.5)
                    titer_summary_by_stratum[st] = {
                        "n_donors": n_donors,
                        "min_fold": round(s_folds[0], 4),
                        "median_fold": round(med_fold, 4),
                        "max_fold": round(s_folds[-1], 4),
                    }
                    if med_fold < 2.0:
                        reasons.append(
                            f"HOLD_CUFF_DAY28_PRIMED_FOLD_BELOW_2X: median paired Day-28 anti-SA fold={med_fold:.3f} < 2.0."
                        )
            else:
                if n_donors < min_base_n:
                    reasons.append(
                        f"HOLD_CUFF_STRATUM_UNDERPOWERED_N_LT_12: {st} n={n_donors} < {min_base_n} "
                        f"(U95={clopper_pearson_u95_zero_failures(n_donors):.4f} > 0.2209)."
                    )

            if st == "HIGH_ANTI_PEG_IGG_GT_500NG_ML":
                titers = b.get("donor_anti_peg_igg_ng_ml")
                if (
                    not isinstance(titers, list)
                    or len(titers) != n_donors
                    or not all(_is_strict_finite_real(v) and 500.0 < float(v) <= 1e7 for v in titers)
                ):
                    reasons.append(
                        f"HOLD_CUFF_ANTI_PEG_TITER_VECTOR_MISSING_OR_INVALID: HIGH_ANTI_PEG_IGG_GT_500NG_ML requires "
                        f"{n_donors} donor anti-PEG IgG titres > 500.0 ng/mL."
                    )
                else:
                    s_titers = sorted(float(v) for v in titers)
                    recomputed_n_hi = sum(1 for v in s_titers if v >= 1000.0)
                    titer_summary_by_stratum[st] = {
                        "n_donors": n_donors,
                        "recomputed_donors_ge_1000ng_ml": recomputed_n_hi,
                        "q25_ng_ml": round(_quantile_linear(s_titers, 0.25), 2),
                        "median_ng_ml": round(_quantile_linear(s_titers, 0.50), 2),
                        "q75_ng_ml": round(_quantile_linear(s_titers, 0.75), 2),
                        "p90_ng_ml": round(_quantile_linear(s_titers, 0.90), 2),
                        "max_ng_ml": round(s_titers[-1], 2),
                    }
                    declared_n_hi = b.get("anti_peg_donors_ge_1000ng_ml")
                    if declared_n_hi is not None:
                        if not _is_strict_int(declared_n_hi) or declared_n_hi < 0 or declared_n_hi > n_donors:
                            reasons.append(
                                f"FAIL_CUFF_INVALID_UPPER_TAIL_COUNT: anti_peg_donors_ge_1000ng_ml={declared_n_hi!r} invalid for n={n_donors}."
                            )
                        elif declared_n_hi != recomputed_n_hi:
                            reasons.append(
                                f"FAIL_CUFF_UPPER_TAIL_COUNT_MISMATCH: declared anti_peg_donors_ge_1000ng_ml={declared_n_hi} "
                                f"!= recomputed {recomputed_n_hi} from donor_anti_peg_igg_ng_ml."
                            )
                    if recomputed_n_hi < min_upper_tail:
                        waiver_flag = b.get("anti_peg_cohort_ceiling_documented") is True
                        waiver_ev = b.get("anti_peg_cohort_ceiling_evidence")
                        waiver_valid = (
                            waiver_flag
                            and isinstance(waiver_ev, dict)
                            and _is_strict_int(waiver_ev.get("cohort_screened_n"))
                            and max(50, n_donors) <= int(waiver_ev["cohort_screened_n"]) <= 10 ** 7
                            and _is_strict_finite_real(waiver_ev.get("max_observed_titer_ng_ml"))
                            and abs(float(waiver_ev["max_observed_titer_ng_ml"]) - s_titers[-1]) <= 1e-6
                            and _is_sha256_hex(waiver_ev.get("screening_ledger_sha256"))
                        )
                        if not waiver_valid:
                            reasons.append(
                                f"HOLD_CUFF_ANTI_PEG_UPPER_TAIL_UNCHARACTERIZED: requires >= {min_upper_tail} donors >= 1000 ng/mL "
                                "(or verified cohort-ceiling evidence with cohort_screened_n >= 50 and 64-hex screening_ledger_sha256)."
                            )

            # Reserve zero-failure Clopper-Pearson U95 strictly for valid zero-failure batches
            if n_fail == 0 and len(receipts_by_stratum[st]) == 1:
                u95_by_stratum[st] = round(clopper_pearson_u95_zero_failures(n_donors), 6)

    passed = len(reasons) == 0
    return _gate39_out({
        "verdict": "PASS_GATE39_CUFF_STRATUM_COVERAGE" if passed else reasons[0].split(":")[0],
        "pass": passed,
        "release_authorizing": False,
        "authority_scope": "COMPANION_CUFF_STRATUM_COVERAGE",
        "reasons": reasons,
        "warnings": warnings,
        "diagnostics": {
            "product_id": product_id,
            "cuff_bioconjugation_arm": cuff_arm,
            "canonical_cuff_bioconjugation_arm": canonical_cuff_arm,
            "required_baseline_strata": required_baseline,
            "require_day28_primed_sera": require_day28_primed,
            "day28_adjudication_mode": day28_adjudication_mode,
            "submitted_strata": sorted(receipts_by_stratum.keys()),
            "missing_strata": missing,
            "u95_zero_failure_by_stratum": u95_by_stratum,
            "distribution_summaries_by_stratum": titer_summary_by_stratum,
        },
    }, pid=product_id, lid=lot_id)


def run_self_tests(side_contract: dict[str, Any]) -> list[dict[str, Any]]:
    """Run 22 deterministic adversarial self-tests for hardened GATE-39."""
    results: list[dict[str, Any]] = []
    valid_sha = "a" * 64

    def _rec(name: str, ok: bool, detail: str) -> None:
        results.append({"test": name, "passed": bool(ok), "detail": detail})

    # T01: Exact U95 and Yang 2016 prevalence math
    u12 = clopper_pearson_u95_zero_failures(12)
    u6 = clopper_pearson_u95_zero_failures(6)
    _rec(
        "T01_exact_u95_and_yang2016_expected_draw",
        math.isclose(u12, 1 - 0.05 ** (1 / 12), rel_tol=0, abs_tol=1e-15)
        and math.isclose(u6, 1 - 0.05 ** (1 / 6), rel_tol=0, abs_tol=1e-15)
        and side_contract["stratum_requirements"]["u95_at_n12_k0_eta1"] == round(u12, 8)
        and side_contract["stratum_requirements"]["u95_at_n6_k0_eta1"] == round(u6, 8)
        and math.isclose(12 * 0.07, 0.84, abs_tol=1e-9),
        f"U95(12)={u12:.8f}, U95(6)={u6:.8f}, E[hi_PEG]=0.84",
    )

    _default_day28_panel = {
        "dpr_ring_hydrolysis_lcms_verified": True,
        "dpr_ring_hydrolysis_pct_l95": 98.7,
        "surface_c3b_deposition_pct_u95": 2.8,
        "soluble_sc5b9_pct_u95": 3.1,
        "macrophage_fcgammar_cytokine_fold_u95": 1.25,
        "primed_serum_thbd_apc_retention_pct_l95": 86.5,
        "primed_serum_cfh_c3b_cleavage_retention_pct_l95": 87.0,
        "hepatocyte_72h_caspase37_fold_u95": 1.09,
        "hepatocyte_72h_alt_ldh_fold_u95": 1.10,
        "hexafasl_inventory_within_provisional_cap_verified": True,
        "shed_14d_hsa_bioactive_fasl_pct_u95": 2.3,
        "primed_serum_fasl_ec50_fold_shift_u95": 1.42,
        "primed_serum_fasl_ec50_fold_shift_l95": 1.08,
        "primed_serum_fasl_emax_apoptosis_pct_l95": 85.5,
    }

    def _mk_batch(st: str, n: int = 12, fail: int = 0, lot: str = "LOT-001", scope: str = "DEV-SCOPE-001", **kw: Any) -> dict[str, Any]:
        default_status = (
            WETLAB_DAY28_N_HOLD_STATUS
            if (st == "DAY28_SA_FASL_PRIMED_SERA" and isinstance(n, int) and not isinstance(n, bool) and 6 <= n < 12)
            else CLEARED_STATUS
        )
        rec: dict[str, Any] = {
            "cuff_serum_challenge_stratum": st,
            "lot_id": lot,
            "assembled_device_lot_scope": scope,
            "single_stratum_status": default_status,
            "obs_cuff_serum_donor_count": n,
            "obs_cuff_serum_failing_donor_count": fail,
        }
        if st == "HIGH_ANTI_PEG_IGG_GT_500NG_ML":
            titers = [540.0 + 30.0 * i for i in range(max(0, n - 4))] + [1050.0, 1250.0, 1600.0, 2400.0][: min(4, n)]
            rec.setdefault("donor_anti_peg_igg_ng_ml", titers)
            rec.setdefault("anti_peg_donors_ge_1000ng_ml", sum(1 for v in titers if v >= 1000.0))
        if st == "DAY28_SA_FASL_PRIMED_SERA":
            rec.setdefault("paired_pre_vs_day28_anti_sa_fold_values", [3.2 + 0.4 * i for i in range(max(0, n))])
            rec.setdefault("paired_pre_vs_day28_anti_sa_fold_documented", True)
            if isinstance(n, int) and not isinstance(n, bool) and 6 <= n < 12:
                rec.setdefault("day28_companion_safety_panel", dict(_default_day28_panel))
        rec.update(kw)
        return rec

    full_sa_lot = {
        "product_id": "ISLET1_DESIGN_X_V090",
        "lot_id": "LOT-001",
        "assembled_device_lot_scope": "DEV-SCOPE-001",
        "cuff_present": True,
        "cuff_bioconjugation_arm": "SA_FASL_SA_THBD_PEG_MICROGEL_CUFF",
        "stratum_batch_receipts": [
            _mk_batch("NORMAL_DONOR_SERA", 12),
            _mk_batch("HIGH_ANTI_PEG_IGG_GT_500NG_ML", 12),
            _mk_batch("ANTI_SA_POSITIVE_HUMAN_SERA", 12),
            _mk_batch("DAY28_SA_FASL_PRIMED_SERA", 6),
        ],
    }

    # T02: Complete 4-stratum SA cuff lot passes via legitimate DAY28 n=6 companion adjudication (with n<12 warning disclosed)
    r2 = evaluate_gate39_cuff_coverage(full_sa_lot, side_contract)
    _rec(
        "T02_full_4stratum_sa_cuff_lot_passes",
        r2["pass"]
        and len(r2["warnings"]) == 1
        and r2["diagnostics"]["day28_adjudication_mode"] == "DAY28_COMPANION_ADJUDICATED_N_6_TO_11",
        f"{r2['verdict']} mode={r2['diagnostics']['day28_adjudication_mode']}",
    )

    # T03: NORMAL_DONOR_SERA alone fails closed naming 3 missing strata
    single_norm = dict(full_sa_lot, stratum_batch_receipts=[_mk_batch("NORMAL_DONOR_SERA", 12)])
    r3 = evaluate_gate39_cuff_coverage(single_norm, side_contract)
    _rec(
        "T03_single_normal_stratum_blocked",
        not r3["pass"] and r3["verdict"] == "HOLD_CUFF_SERUM_STRATUM_COVERAGE_INCOMPLETE" and len(r3["diagnostics"]["missing_strata"]) == 3,
        f"{r3['verdict']} missing={r3['diagnostics']['missing_strata']}",
    )

    # T04: Cuff-bearing lot with zero receipts omitted blocked
    omitted = dict(full_sa_lot, stratum_batch_receipts=[])
    r4 = evaluate_gate39_cuff_coverage(omitted, side_contract)
    _rec("T04_omission_bypass_blocked", not r4["pass"] and r4["verdict"] == "HOLD_CUFF_OMISSION_BYPASS_BLOCKED", r4["verdict"])

    # T05: Non-cuff lot (strict zero-biologic Design A) not over-blocked
    non_cuff = {"product_id": "ISLET1_DESIGN_A_V080_REF", "cuff_present": False}
    r5 = evaluate_gate39_cuff_coverage(non_cuff, side_contract)
    _rec("T05_non_cuff_design_a_not_overblocked", r5["pass"] and r5["verdict"] == "NOT_APPLICABLE_NON_CUFF_LOT", r5["verdict"])

    # T06: Design A attempting Cuff v2.0 blocked
    da_cuffv2 = {
        "product_id": "ISLET1_DESIGN_A_V080_REF",
        "cuff_present": True,
        "cuff_bioconjugation_arm": "CUFF_V2_ACELLULAR_SCR1_THBD_CD200",
        "stratum_batch_receipts": [_mk_batch("NORMAL_DONOR_SERA", 12)],
    }
    r6 = evaluate_gate39_cuff_coverage(da_cuffv2, side_contract)
    _rec("T06_design_a_cuff_v2_blocked", not r6["pass"] and r6["verdict"] == "BLOCK_DESIGN_A_ZERO_ADDITIONAL_BIOLOGIC_BOUNDARY", r6["verdict"])

    # T07: Lowering HIGH_ANTI_PEG_IGG_GT_500NG_ML to n=6 blocked (both underpowered and impossible direct-cleared)
    underpowered = dict(
        full_sa_lot,
        stratum_batch_receipts=[
            _mk_batch("NORMAL_DONOR_SERA", 12),
            _mk_batch("HIGH_ANTI_PEG_IGG_GT_500NG_ML", 6),
            _mk_batch("ANTI_SA_POSITIVE_HUMAN_SERA", 12),
            _mk_batch("DAY28_SA_FASL_PRIMED_SERA", 6),
        ],
    )
    r7 = evaluate_gate39_cuff_coverage(underpowered, side_contract)
    _rec(
        "T07_n6_baseline_stratum_underpowered_blocked",
        (not r7["pass"])
        and any("HOLD_CUFF_STRATUM_UNDERPOWERED_N_LT_12" in x for x in r7["reasons"])
        and any("FAIL_CUFF_INCONSISTENT_DIRECT_CLEARED_BELOW_PRODUCER_FLOOR" in x for x in r7["reasons"]),
        r7["verdict"],
    )

    # T08: Clustered anti-PEG cohort (0 donors >= 1,000 ng/mL, no verified waiver) blocked
    clustered = dict(
        full_sa_lot,
        stratum_batch_receipts=[
            _mk_batch("NORMAL_DONOR_SERA", 12),
            _mk_batch(
                "HIGH_ANTI_PEG_IGG_GT_500NG_ML",
                12,
                donor_anti_peg_igg_ng_ml=[510.0 + 5.0 * i for i in range(12)],
                anti_peg_donors_ge_1000ng_ml=0,
            ),
            _mk_batch("ANTI_SA_POSITIVE_HUMAN_SERA", 12),
            _mk_batch("DAY28_SA_FASL_PRIMED_SERA", 6),
        ],
    )
    r8 = evaluate_gate39_cuff_coverage(clustered, side_contract)
    _rec("T08_clustered_anti_peg_upper_tail_blocked", not r8["pass"] and r8["verdict"] == "HOLD_CUFF_ANTI_PEG_UPPER_TAIL_UNCHARACTERIZED", r8["verdict"])

    # T09: Cross-lot mismatch blocked
    cross_lot = dict(
        full_sa_lot,
        stratum_batch_receipts=[
            _mk_batch("NORMAL_DONOR_SERA", 12, lot="LOT-001"),
            _mk_batch("HIGH_ANTI_PEG_IGG_GT_500NG_ML", 12, lot="LOT-999"),
            _mk_batch("ANTI_SA_POSITIVE_HUMAN_SERA", 12, lot="LOT-001"),
            _mk_batch("DAY28_SA_FASL_PRIMED_SERA", 6, lot="LOT-001"),
        ],
    )
    r9 = evaluate_gate39_cuff_coverage(cross_lot, side_contract)
    _rec("T09_cross_lot_provenance_mismatch_blocked", not r9["pass"] and "CROSS_LOT" in r9["verdict"], r9["verdict"])

    # T10: Non-zero failing donor fails closed
    donor_fail = dict(
        full_sa_lot,
        stratum_batch_receipts=[
            _mk_batch("NORMAL_DONOR_SERA", 12),
            _mk_batch("HIGH_ANTI_PEG_IGG_GT_500NG_ML", 12, fail=1),
            _mk_batch("ANTI_SA_POSITIVE_HUMAN_SERA", 12),
            _mk_batch("DAY28_SA_FASL_PRIMED_SERA", 6),
        ],
    )
    r10 = evaluate_gate39_cuff_coverage(donor_fail, side_contract)
    _rec("T10_donor_failure_rejected", not r10["pass"] and r10["verdict"] == "FAIL_CUFF_STRATUM_DONOR_FAILURE", r10["verdict"])

    # T11: Pooled multi-stratum batch rejected
    pooled = dict(
        full_sa_lot,
        stratum_batch_receipts=[_mk_batch("NORMAL_DONOR_SERA", 12, pooled_across_strata=True)],
    )
    r11 = evaluate_gate39_cuff_coverage(pooled, side_contract)
    _rec("T11_illegal_stratum_pooling_rejected", not r11["pass"] and r11["verdict"] == "FAIL_CUFF_ILLEGAL_STRATUM_POOLING", r11["verdict"])

    # T12: Evidence-verified streptavidin-free Cuff v2.0 on Arm B passes with NORMAL + HIGH_ANTI_PEG (n>=12 each)
    sa_free_lot = {
        "product_id": "ISLET1_DESIGN_B_V090",
        "lot_id": "LOT-B02",
        "assembled_device_lot_scope": "DEV-SCOPE-B02",
        "cuff_present": True,
        "cuff_bioconjugation_arm": "CUFF_V2_ACELLULAR_SCR1_THBD_CD200",
        "streptavidin_free_cuff_verified": True,
        "streptavidin_free_verification_evidence": {
            "residual_sa_ng_per_cm2": 0.0,
            "assay_receipt_sha256": valid_sha,
        },
        "stratum_batch_receipts": [
            _mk_batch("NORMAL_DONOR_SERA", 12, lot="LOT-B02", scope="DEV-SCOPE-B02"),
            _mk_batch("HIGH_ANTI_PEG_IGG_GT_500NG_ML", 12, lot="LOT-B02", scope="DEV-SCOPE-B02"),
        ],
    }
    r12 = evaluate_gate39_cuff_coverage(sa_free_lot, side_contract)
    _rec("T12_streptavidin_free_cuff_v2_scoped_cleanly", r12["pass"] and not r12["diagnostics"]["require_day28_primed_sera"], r12["verdict"])

    # T13 (REM-01 / ASTRA-05): Duplicate stratum overwrite blocked regardless of order
    dup_a = dict(
        full_sa_lot,
        stratum_batch_receipts=[
            _mk_batch("NORMAL_DONOR_SERA", 12, fail=5, single_stratum_status="FAILED_CATASTROPHIC"),
            _mk_batch("NORMAL_DONOR_SERA", 12, fail=0),
            _mk_batch("HIGH_ANTI_PEG_IGG_GT_500NG_ML", 12),
            _mk_batch("ANTI_SA_POSITIVE_HUMAN_SERA", 12),
            _mk_batch("DAY28_SA_FASL_PRIMED_SERA", 6),
        ],
    )
    dup_b = dict(full_sa_lot, stratum_batch_receipts=list(reversed(dup_a["stratum_batch_receipts"])))
    r13a = evaluate_gate39_cuff_coverage(dup_a, side_contract)
    r13b = evaluate_gate39_cuff_coverage(dup_b, side_contract)
    _rec(
        "T13_duplicate_stratum_overwrite_blocked_order_independent",
        (not r13a["pass"]) and (not r13b["pass"]) and any("DUPLICATE_STRATUM" in x for x in r13a["reasons"]) and any("DONOR_FAILURE" in x for x in r13b["reasons"]),
        f"a={r13a['verdict']} b={r13b['verdict']}",
    )

    # T14 (REM-01): Fractional, negative, bool, and NaN counts rejected without crash
    bad_counts_ok = True
    for bad_n, bad_f in [(11.6, 0), (12, 0.4), (12, -5), (12, False), (float("nan"), 0), (True, 0)]:
        lot_bad = dict(
            full_sa_lot,
            stratum_batch_receipts=[
                _mk_batch("NORMAL_DONOR_SERA", 12, obs_cuff_serum_donor_count=bad_n, obs_cuff_serum_failing_donor_count=bad_f),
                _mk_batch("HIGH_ANTI_PEG_IGG_GT_500NG_ML", 12),
                _mk_batch("ANTI_SA_POSITIVE_HUMAN_SERA", 12),
                _mk_batch("DAY28_SA_FASL_PRIMED_SERA", 6),
            ],
        )
        res_bad = evaluate_gate39_cuff_coverage(lot_bad, side_contract)
        if res_bad["pass"] or res_bad["verdict"] != "FAIL_CUFF_INVALID_DONOR_COUNTS":
            bad_counts_ok = False
    _rec("T14_strict_int_counts_reject_float_neg_bool_nan", bad_counts_ok, "11.6/0.4/-5/False/NaN/True all rejected")

    # T15 (REM-01): cuff_present=False contradicted by cuff arm fails closed
    contra_non_cuff = {
        "product_id": "ISLET1_DESIGN_X_V090",
        "cuff_present": False,
        "cuff_bioconjugation_arm": "SA_FASL_SA_THBD_PEG_MICROGEL_CUFF",
    }
    r15 = evaluate_gate39_cuff_coverage(contra_non_cuff, side_contract)
    _rec("T15_cuff_present_false_contradiction_rejected", not r15["pass"] and r15["verdict"] == "FAIL_CUFF_CONTRADICTORY_NON_CUFF_DECLARATION", r15["verdict"])

    # T16 (REM-01 / Policy #4): Design A blocks ALL cuffs incl. SA-FasL, retired ADIPOQ-HexaFasL, and trailing whitespace
    da_cases = [
        {"product_id": "ISLET1_DESIGN_A_V080_REF", "cuff_present": True, "cuff_bioconjugation_arm": "SA_FASL_SA_THBD_PEG_MICROGEL_CUFF"},
        {"product_id": "ISLET1_DESIGN_A_V080_REF ", "cuff_present": True, "cuff_bioconjugation_arm": "CUFF_V2_ACELLULAR_SCR1_THBD_CD200"},
        {"product_id": "ISLET1_DESIGN_A_V090_TBP_CANDIDATE", "cuff_present": True, "cuff_bioconjugation_arm": "DPR_HYDROLYZED_CFH_THBD_H1A_ADIPOQ_HEXAFASL"},
    ]
    r16_ok = all(
        (not evaluate_gate39_cuff_coverage(c, side_contract)["pass"])
        and evaluate_gate39_cuff_coverage(c, side_contract)["verdict"] == "BLOCK_DESIGN_A_ZERO_ADDITIONAL_BIOLOGIC_BOUNDARY"
        for c in da_cases
    )
    _rec("T16_design_a_firewall_blocks_all_cuffs_and_whitespace", r16_ok, "SA-FasL, whitespace Cuff-v2, and ADIPOQ-HexaFasL blocked")

    # T17 (REM-01): Permanently retired ADIPOQ-HexaFasL rejected on non-A arms too
    retired_lot = dict(full_sa_lot, cuff_bioconjugation_arm="DPR_HYDROLYZED_CFH_THBD_H1A_ADIPOQ_HEXAFASL")
    r17 = evaluate_gate39_cuff_coverage(retired_lot, side_contract)
    _rec("T17_retired_adipoq_hexafasl_rejected", not r17["pass"] and r17["verdict"] == "FAIL_CUFF_PERMANENTLY_RETIRED_ARM", r17["verdict"])

    # T18 (REM-01): Bare boolean streptavidin_free_cuff_verified without quantitative evidence cannot waive SA strata
    bare_sa_free = dict(sa_free_lot)
    bare_sa_free.pop("streptavidin_free_verification_evidence")
    r18 = evaluate_gate39_cuff_coverage(bare_sa_free, side_contract)
    _rec("T18_bare_boolean_sa_free_waiver_blocked", not r18["pass"] and any("SA_FREE_EVIDENCE_MISSING" in x for x in r18["reasons"]), r18["verdict"])

    # T19 (REM-02): Canonical wetlab_contract.py arm alias + cuff_humoral_and_safety_status + DAY28 n=6 companion adjudication
    day28_n6_batch = _mk_batch(
        "DAY28_SA_FASL_PRIMED_SERA",
        6,
        single_stratum_status=None,
        cuff_humoral_and_safety_status=WETLAB_DAY28_N_HOLD_STATUS,
        day28_companion_safety_panel={
            "dpr_ring_hydrolysis_lcms_verified": True,
            "dpr_ring_hydrolysis_pct_l95": 98.7,
            "surface_c3b_deposition_pct_u95": 2.8,
            "soluble_sc5b9_pct_u95": 3.1,
            "macrophage_fcgammar_cytokine_fold_u95": 1.25,
            "primed_serum_thbd_apc_retention_pct_l95": 86.5,
            "primed_serum_cfh_c3b_cleavage_retention_pct_l95": 87.0,
            "hepatocyte_72h_caspase37_fold_u95": 1.09,
            "hepatocyte_72h_alt_ldh_fold_u95": 1.10,
            "hexafasl_inventory_within_provisional_cap_verified": True,
            "shed_14d_hsa_bioactive_fasl_pct_u95": 2.3,
            "primed_serum_fasl_ec50_fold_shift_u95": 1.42,
            "primed_serum_fasl_ec50_fold_shift_l95": 1.08,
            "primed_serum_fasl_emax_apoptosis_pct_l95": 85.5,
        },
    )
    day28_n6_batch.pop("single_stratum_status")
    wetlab_bridged_lot = dict(
        full_sa_lot,
        cuff_bioconjugation_arm="CANONICAL_SA_BIOTIN_PEG4MAL_BASELINE",
        stratum_batch_receipts=[
            _mk_batch("NORMAL_DONOR_SERA", 12),
            _mk_batch("HIGH_ANTI_PEG_IGG_GT_500NG_ML", 12),
            _mk_batch("ANTI_SA_POSITIVE_HUMAN_SERA", 12),
            day28_n6_batch,
        ],
    )
    r19 = evaluate_gate39_cuff_coverage(wetlab_bridged_lot, side_contract)
    _rec(
        "T19_wetlab_contract_arm_status_and_day28_n6_companion_bridge",
        r19["pass"] and r19["diagnostics"]["day28_adjudication_mode"] == "DAY28_COMPANION_ADJUDICATED_N_6_TO_11",
        f"{r19['verdict']} mode={r19['diagnostics']['day28_adjudication_mode']}",
    )

    # T20 (REM-01): Inflated anti_peg_donors_ge_1000ng_ml (> n_donors or inconsistent with titres) rejected
    inflated_tail = dict(
        full_sa_lot,
        stratum_batch_receipts=[
            _mk_batch("NORMAL_DONOR_SERA", 12),
            _mk_batch("HIGH_ANTI_PEG_IGG_GT_500NG_ML", 12, anti_peg_donors_ge_1000ng_ml=999),
            _mk_batch("ANTI_SA_POSITIVE_HUMAN_SERA", 12),
            _mk_batch("DAY28_SA_FASL_PRIMED_SERA", 6),
        ],
    )
    r20 = evaluate_gate39_cuff_coverage(inflated_tail, side_contract)
    _rec("T20_anti_peg_upper_tail_count_gt_n_rejected", not r20["pass"] and r20["verdict"] == "FAIL_CUFF_INVALID_UPPER_TAIL_COUNT", r20["verdict"])

    # T21 (R2-MATH-01): Forged impossible (n=6, CLEARED_STATUS) DAY28 batch without 14-field safety panel BLOCKED
    forged_day28_n6 = _mk_batch("DAY28_SA_FASL_PRIMED_SERA", 6, single_stratum_status=CLEARED_STATUS)
    forged_day28_n6.pop("day28_companion_safety_panel", None)
    forged_lot = dict(
        full_sa_lot,
        stratum_batch_receipts=[
            _mk_batch("NORMAL_DONOR_SERA", 12),
            _mk_batch("HIGH_ANTI_PEG_IGG_GT_500NG_ML", 12),
            _mk_batch("ANTI_SA_POSITIVE_HUMAN_SERA", 12),
            forged_day28_n6,
        ],
    )
    r21 = evaluate_gate39_cuff_coverage(forged_lot, side_contract)
    _rec(
        "T21_forged_day28_n6_direct_cleared_without_safety_panel_blocked",
        (not r21["pass"]) and r21["verdict"] == "FAIL_CUFF_INCONSISTENT_DIRECT_CLEARED_BELOW_PRODUCER_FLOOR",
        r21["verdict"],
    )

    # T22 (R2-IIPC-06): Exact 500.0 ng/mL boundary rejected for strictly > 500 ng/mL stratum
    exact_500_lot = dict(
        full_sa_lot,
        stratum_batch_receipts=[
            _mk_batch("NORMAL_DONOR_SERA", 12),
            _mk_batch(
                "HIGH_ANTI_PEG_IGG_GT_500NG_ML",
                12,
                donor_anti_peg_igg_ng_ml=[500.0] + [600.0] * 7 + [1050.0, 1250.0, 1600.0, 2400.0],
                anti_peg_donors_ge_1000ng_ml=4,
            ),
            _mk_batch("ANTI_SA_POSITIVE_HUMAN_SERA", 12),
            _mk_batch("DAY28_SA_FASL_PRIMED_SERA", 6),
        ],
    )
    r22 = evaluate_gate39_cuff_coverage(exact_500_lot, side_contract)
    _rec(
        "T22_high_anti_peg_strict_gt_500_boundary_enforced",
        (not r22["pass"]) and r22["verdict"] == "HOLD_CUFF_ANTI_PEG_TITER_VECTOR_MISSING_OR_INVALID",
        r22["verdict"],
    )

    return results


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_receipt(side_contract: dict[str, Any]) -> dict[str, Any]:
    self_tests = run_self_tests(side_contract)
    passed = sum(1 for t in self_tests if t["passed"])
    all_ok = passed == len(self_tests)
    return {
        "schema_version": "iip0060_cuff_stratum_coverage_verification_v0.9.0",
        "gate_id": "GATE-39",
        "contribution_id": "IIP-0060",
        "decision_id": "DEC-141",
        "generated_date": "2026-12-03",
        "overall_status": "PASSED" if all_ok else "FAILED",
        "live_odds_delta_pp": 0.0,
        "side_contract_sha256": sha256_file(SIDE_CONTRACT_PATH),
        "self_tests_passed": passed,
        "self_tests_total": len(self_tests),
        "self_tests": self_tests,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify GATE-39 (IIP-0060 / DEC-141) cuff humoral stratum coverage gate.")
    parser.add_argument("--write-receipt", type=Path, default=None, help="Write deterministic verification receipt JSON.")
    parser.add_argument("--check", action="store_true", help="Verify committed receipt matches live self-tests and side contract SHA.")
    parser.add_argument("--evaluate-lot", type=Path, default=None, help="Evaluate a lot manifest JSON file fail-closed.")
    args = parser.parse_args()

    side_contract = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))

    if args.evaluate_lot is not None:
        try:
            lot_payload = _load_strict_json_text(args.evaluate_lot.read_text(encoding="utf-8"))
        except Exception as exc:
            err_out = {
                "gate_id": "GATE-39",
                "producer_gate_id": "GATE-39",
                "verdict": "HOLD_MALFORMED_LOT_MANIFEST",
                "pass": False,
                "release_authorizing": False,
                "authority_scope": "COMPANION_CUFF_STRATUM_COVERAGE",
                "reasons": [f"HOLD_MALFORMED_LOT_MANIFEST: strict JSON parse failed: {exc}"],
                "warnings": [],
                "diagnostics": {},
            }
            print(json.dumps(err_out, indent=2))
            return 2
        verdict = evaluate_gate39_cuff_coverage(lot_payload, side_contract)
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
            print("FAIL: committed GATE-39 receipt drifts from live verifier output.", file=sys.stderr)
            return 1

    print(
        f"{'PASS' if all_ok else 'FAIL'}: GATE-39 (IIP-0060 / DEC-141) self_tests={passed}/{total} "
        f"odds_delta=+0.00pp side_contract_sha256={receipt['side_contract_sha256'][:16]}..."
    )
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
