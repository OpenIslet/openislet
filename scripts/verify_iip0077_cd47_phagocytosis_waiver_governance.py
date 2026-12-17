#!/usr/bin/env python3
"""
IIP-0077 / DEC-159 / GATE-51: Release-Authorizing Companion Gate for Resting CD47
Soft-Cliff Waiver Governance & Non-Waivable Macrophage Phagocytosis (Zero-LIMS-Touch).

Enforces Stage-0 dual-evaluator lot release over read-only frozen scripts/wetlab_contract.py
(SHA-256 pinned at 6bb3955530f8f05d3b2e88f7a36c507804ddae2476dd1ebd685e39a945666de2):
  1. Macrophage phagocytosis (> 5.0% point estimate OR > 5.0% one-sided upper95, plus
     C3b-opsonized phagocytosis > 5.0% / upper95 > 5.0%) is STRICTLY NON-WAIVABLE,
     closing both the 10.0% bare-boolean bypass and the line-4107 perverse reporting
     asymmetry (4.8% +/- 0.5% held vs 10.0% +/- 0.05% waived).
  2. Resting Hour-0 CD47 soft-cliff waivers (50,000 <= lower95 < 200,000 molecules/cell,
     when not dxs_joint_retention_verified and all DEC-061 hypoxic/p10 floors pass) are
     REFUSED unless bound conjunctively to:
       - Immutable GY-018 4-part lot identity (product_variant_id, mcb_clone_id,
         batch_id, current_lot_id) matching cd47_waiver_bound_scope_key,
       - Single-use cd47_waiver_approval_id verified against an external
         trusted_waiver_ledger (non-empty authorized QP roster, strict bool revoked=False,
         normalized approval_id uniqueness & consumption checks, and cryptographic
         waiver_record_sha256 binding ALL primary lot measurements + companion records),
       - Explicit non-empty submitter_id and independent QP approver ID differing after
         casefold + non-alphanumeric normalization (closing self-approval & empty-submitter
         bypasses),
       - Strict allowlisted reason code (no free text),
       - Mandatory quantitative evidentiary backstops: all 7 DEC-061 hypoxic/p10/retention
         endpoints explicitly present & passing (point + lower95 using exact frozen-contract
         crit_95_mult = 1.644854 or t_{0.95, n-1} when replicates n >= 6), independent repeat
         primary human macrophage phagocytosis assay (>= 3 distinct human donors, distinct run ID,
         macrophage_species == PRIMARY_HUMAN_MACROPHAGE, non-zero inter-donor variance above 0%,
         every donor <= 5.0%, exact Student-t one-sided upper95 <= 5.0%), and paired
         CC2C6/B6H12 + SIRPalpha-Fc + TSP-1 functional screen (IIP-0047, min SE >= 1e-6).
  3. Spurious cd47_playbook_200k_and_5pct_phago_waiver_approved=True outside the CD47 soft
     cliff (or under verified DX-S fallback) fails closed so boilerplate waiver flags cannot
     persist across lots.
  4. Never upgrades any HOLD or PROVISIONAL tier from frozen wetlab_contract.py; accepts both
     READY_FOR_ENCAPSULATION_COMPLETE_STAGE0_EVIDENCE and
     READY_WITH_RETAINED_PRIOR_S9_INVESTIGATION_HISTORY (zero HOLD_ components).

Pure-stdlib + zero-assert (-O -B safe). Run with:
  PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/verify_iip0077_cd47_phagocytosis_waiver_governance.py --self-test
  PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/verify_iip0077_cd47_phagocytosis_waiver_governance.py --write-receipt
  PYTHONDONTWRITEBYTECODE=1 python3 -O -B scripts/verify_iip0077_cd47_phagocytosis_waiver_governance.py --check
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import re
import sys
from typing import Any, Dict, List, Optional, Tuple

sys.dont_write_bytecode = True

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
CONTRACT_REL = "data/protocols/iip0077_cd47_phagocytosis_waiver_governance_side_contract_v0.9.1.json"
CONTRACT_PATH = REPO_ROOT / CONTRACT_REL
DEFAULT_RECEIPT_PATH = REPO_ROOT / "data" / "extracted" / "iip0077_cd47_phagocytosis_waiver_governance_verification_v0.9.1.json"
FROZEN_WETLAB_CONTRACT_REL = "scripts/wetlab_contract.py"
FROZEN_WETLAB_CONTRACT_SHA256 = "6bb3955530f8f05d3b2e88f7a36c507804ddae2476dd1ebd685e39a945666de2"

LEGACY_READY_TIER = "READY_FOR_ENCAPSULATION_COMPLETE_STAGE0_EVIDENCE"
LEGACY_READY_TIERS = frozenset({
    "READY_FOR_ENCAPSULATION_COMPLETE_STAGE0_EVIDENCE",
    "READY_WITH_RETAINED_PRIOR_S9_INVESTIGATION_HISTORY",
})
LEGACY_HOLD_TIER = "HOLD_FAILED_OR_INCOMPLETE_GATE"

CLINICAL_EVIDENCE_TIERS = frozenset({
    "AUTHENTICATED_ARCHIVED_WETLAB",
    "ARCHIVE_AUTH_VERIFIED",
})
SYNTHETIC_EVIDENCE_TIER = "SYNTHETIC_SELF_TEST"
UNVERIFIED_EVIDENCE_TIER = "UNVERIFIED_UNAUTHENTICATED"

# Exact match to frozen scripts/wetlab_contract.py:3535 default one-sided 95% z multiplier
Z_ONE_SIDED_95 = 1.644854
FUNCTIONAL_SCREEN_MIN_SE = 1e-6

ALLOWED_CD47_SOFT_CLIFF_WAIVER_REASON_CODES = frozenset({
    "HOUR0_POST_THAW_RECOVERY_KINETICS_VERIFIED_AT_72H",
    "CALIBRATED_ANTIBODY_LOT_SHIFT_CONFIRMED_BY_QIFIKIT_BEADS",
    "ISLET_CLUSTER_SURFACE_ACCESSIBILITY_DISSOCIATION_ARTIFACT_VERIFIED",
    "DONOR_SPECIFIC_B2M_BASAL_EXPRESSION_OFFSET_COMPENSATED_UNDER_HYPOXIA",
})

ALLOWED_REPEAT_PHAGO_MACROPHAGE_SPECIES = frozenset({
    "PRIMARY_HUMAN_MACROPHAGE",
})

# Under Zero-LIMS-Touch, only governed v0.8.0 Design A (ISLET1_DESIGN_A_V080_REF <-> ISLET1_A4_ARM1B)
# is live-bridgeable against frozen wetlab_contract.py; Wave-6+ arms remain execution_supported=False
# until v0.9.0 LIMS cutover (DEC-151+).
EXECUTABLE_V080_REFERENCE_BRIDGES: Dict[str, frozenset[str]] = {
    "ISLET1_DESIGN_A_V080_REF": frozenset({"ISLET1_A4_ARM1B"}),
}
NON_EXECUTABLE_WAVE6_PLUS_PRODUCT_IDS = frozenset({
    "ISLET1_DESIGN_A_V090_TBP_CANDIDATE",
    "ISLET1_DESIGN_B_V090",
    "ISLET1_DESIGN_X_V090",
    "ISLET1_DESIGN_Y_V3",
    "ISLET1_DESIGN_D1B_LEAN_K2",
    "ISLET1_ARM_Z_ENSC_V090",
})

# Exact one-sided 95% Student-t critical values t_{0.95, df} (verified against SciPy stats.t.ppf(0.95, df))
_STUDENT_T_95_TABLE: Dict[int, float] = {
    1: 6.313751514800932,
    2: 2.919985580355516,
    3: 2.3533634348018264,
    4: 2.13184678133629,
    5: 2.015048372669157,
    6: 1.9431802803927816,
    7: 1.894578605061305,
    8: 1.8595480375228424,
    9: 1.8331129326536335,
    10: 1.8124611228107335,
    11: 1.7958848187036691,
    12: 1.782287555649159,
    13: 1.7709333959867988,
    14: 1.7613101357748562,
    15: 1.7530503556925547,
    16: 1.74588367627624,
    17: 1.7396067260750672,
    18: 1.7340636066175354,
    19: 1.729132811521367,
    20: 1.7247182429207857,
    21: 1.7207429028118775,
    22: 1.717144374380242,
    23: 1.7138715277470473,
    24: 1.7108820799094275,
    25: 1.7081407612518986,
    26: 1.7056179197592727,
    27: 1.7032884457221265,
    28: 1.701130934265931,
    29: 1.6991270265334972,
    30: 1.6972608865939571,
}

# Explicit (se_key, min_point_and_lower95, max_val) matching STAGE0_DECISION_TREE_ENDPOINT_SPECS
MANDATORY_HYPOXIC_AND_P10_FLOORS: Dict[str, Tuple[str, float, float]] = {
    "obs_cd47_p10_single_cell_molecules": ("obs_cd47_p10_single_cell_se", 180000.0, 1000000.0),
    "obs_hypoxic_72h_cd47_p10_single_cell_molecules": ("obs_hypoxic_72h_cd47_p10_single_cell_se", 180000.0, 2000000.0),
    "obs_hypoxic_72h_cd47_retention_molecules": ("obs_hypoxic_72h_cd47_retention_se", 180000.0, 1000000.0),
    "obs_hypoxic_72h_hlae_p10_single_cell_molecules": ("obs_hypoxic_72h_hlae_p10_single_cell_se", 15000.0, 1000000.0),
    "obs_hypoxic_72h_hlae_retention_molecules": ("obs_hypoxic_72h_hlae_retention_se", 15000.0, 1000000.0),
    "obs_hypoxic_72h_five_transgene_joint_above_threshold_fraction": (
        "obs_hypoxic_72h_five_transgene_joint_above_threshold_se",
        0.90,
        1.0,
    ),
    "obs_hypoxic_15mmhg_f_isr_translation_ratio": ("obs_hypoxic_15mmhg_f_isr_translation_se", 0.50, 2.0),
}

GATE51_COMPANION_ONLY_KEYS = frozenset({
    "canonical_arm_product_id",
    "primary_phagocytosis_assay_run_id",
    "cd47_waiver_approval_id",
    "cd47_waiver_bound_scope_key",
    "cd47_waiver_independent_qp_approver_id",
    "cd47_waiver_reason_code",
    "cd47_waiver_repeat_phagocytosis_assay",
    "cd47_waiver_functional_screen",
})

_WETLAB_MOD_CACHE: Dict[Path, Any] = {}


def _is_finite_real(val: Any) -> bool:
    return type(val) in (int, float) and math.isfinite(float(val))


def _is_nonempty_unpadded_str(val: Any, min_len: int = 1) -> bool:
    return isinstance(val, str) and val == val.strip() and len(val) >= min_len


def _normalize_identity(val: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", val.casefold())


def _is_valid_identifier(val: Any, min_len: int, min_norm_len: Optional[int] = None) -> bool:
    if not _is_nonempty_unpadded_str(val, min_len=min_len):
        return False
    req_norm = min_len if min_norm_len is None else min_norm_len
    return len(_normalize_identity(val)) >= req_norm


def _canonical_json(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False)


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    return _sha256_bytes(path.read_bytes())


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


def _validate_strict_finite_json(obj: Any, path: str = "root") -> None:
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
    if isinstance(obj, list):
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


def _student_t_95(df: int) -> float:
    if df <= 0:
        return math.inf
    if df in _STUDENT_T_95_TABLE:
        return _STUDENT_T_95_TABLE[df]
    # Cornish-Fisher expansion accurate to < 1e-6 for df > 30
    z = 1.6448536269514722
    z2 = z * z
    z3 = z2 * z
    z5 = z3 * z2
    z7 = z5 * z2
    return (
        z
        + (z3 + z) / (4.0 * df)
        + (5.0 * z5 + 16.0 * z3 + 3.0 * z) / (96.0 * df * df)
        + (3.0 * z7 + 19.0 * z5 + 17.0 * z3 - 15.0 * z) / (384.0 * df * df * df)
    )


def compute_observation_sha256(observations: Dict[str, Any]) -> str:
    """Compute canonical SHA-256 over the full strict-finite Stage-0 observation dict."""
    _validate_strict_finite_json(observations, "observations")
    return _sha256_bytes(_canonical_json(observations).encode("utf-8"))


def compute_waiver_record_sha256(record_payload: Dict[str, Any]) -> str:
    """
    Cryptographic custody digest bound in the external trusted QP waiver ledger.
    Binds ALL governance/companion fields, ALL primary resting CD47 / phagocytosis / C3b /
    CC2C6 / replicate-count / 7 mandatory hypoxic-p10 measurements + SEs, AND the full
    canonical Stage-0 observation_sha256 so zero post-QP measurement tampering is possible.
    """
    full_obs_sha = compute_observation_sha256(record_payload)
    bound_primary: Dict[str, Any] = {
        "product_variant_id": record_payload.get("product_variant_id"),
        "canonical_arm_product_id": record_payload.get("canonical_arm_product_id"),
        "mcb_clone_id": record_payload.get("mcb_clone_id"),
        "batch_id": record_payload.get("batch_id"),
        "current_lot_id": record_payload.get("current_lot_id"),
        "obs_stage0_independent_lot_replicates_n": record_payload.get("obs_stage0_independent_lot_replicates_n"),
        "obs_cd47_hour0_molecules": record_payload.get("obs_cd47_hour0_molecules"),
        "obs_cd47_hour0_molecules_se": record_payload.get("obs_cd47_hour0_molecules_se"),
        "obs_phagocytosis_index_pct": record_payload.get("obs_phagocytosis_index_pct"),
        "obs_phagocytosis_index_se": record_payload.get("obs_phagocytosis_index_se"),
        "obs_complement_c3b_opsonized_phagocytosis_pct": record_payload.get(
            "obs_complement_c3b_opsonized_phagocytosis_pct"
        ),
        "obs_complement_c3b_opsonized_phagocytosis_se": record_payload.get(
            "obs_complement_c3b_opsonized_phagocytosis_se"
        ),
        "obs_cd47_cc2c6_over_b6h12_ratio": record_payload.get("obs_cd47_cc2c6_over_b6h12_ratio"),
        "obs_cd47_cc2c6_over_b6h12_se": record_payload.get("obs_cd47_cc2c6_over_b6h12_se"),
    }
    for mk, (sk, _, _) in MANDATORY_HYPOXIC_AND_P10_FLOORS.items():
        bound_primary[mk] = record_payload.get(mk)
        bound_primary[sk] = record_payload.get(sk)

    canonical_fields = {
        "full_observation_sha256": full_obs_sha,
        "primary_measurements": bound_primary,
        "cd47_waiver_approval_id": record_payload.get("cd47_waiver_approval_id"),
        "cd47_waiver_bound_scope_key": record_payload.get("cd47_waiver_bound_scope_key"),
        "cd47_waiver_independent_qp_approver_id": record_payload.get("cd47_waiver_independent_qp_approver_id"),
        "submitter_id": record_payload.get("submitter_id"),
        "cd47_waiver_reason_code": record_payload.get("cd47_waiver_reason_code"),
        "primary_phagocytosis_assay_run_id": record_payload.get("primary_phagocytosis_assay_run_id"),
        "cd47_waiver_repeat_phagocytosis_assay": record_payload.get("cd47_waiver_repeat_phagocytosis_assay"),
        "cd47_waiver_functional_screen": record_payload.get("cd47_waiver_functional_screen"),
    }
    return _sha256_bytes(_canonical_json(canonical_fields).encode("utf-8"))


def _load_frozen_wetlab_contract(repo_root: Path = REPO_ROOT) -> Tuple[Any, str, Optional[str]]:
    wl_path = (repo_root / FROZEN_WETLAB_CONTRACT_REL).resolve()
    if not wl_path.is_file():
        return None, "", f"Missing frozen wetlab contract at {wl_path}"
    digest = _sha256_file(wl_path)
    if digest != FROZEN_WETLAB_CONTRACT_SHA256:
        return None, digest, (
            f"Frozen wetlab_contract.py SHA-256 mismatch: expected {FROZEN_WETLAB_CONTRACT_SHA256}, got {digest}"
        )
    if wl_path not in _WETLAB_MOD_CACHE:
        mod_name = f"openislet_frozen_wetlab_ro_{_sha256_bytes(str(wl_path).encode('utf-8'))[:16]}"
        spec = importlib.util.spec_from_file_location(mod_name, str(wl_path))
        if spec is None or spec.loader is None:
            return None, digest, f"Could not load module spec for {wl_path}"
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _WETLAB_MOD_CACHE[wl_path] = mod
    return _WETLAB_MOD_CACHE[wl_path], digest, None


def _verify_side_contract_parity(repo_root: Path = REPO_ROOT) -> Tuple[bool, str, List[str]]:
    """Verify full JSON <-> Python constant parity against the pinned side contract."""
    c_path = (repo_root / CONTRACT_REL).resolve()
    if not c_path.is_file():
        return False, "", [f"Missing side contract at {c_path}"]
    c_sha = _sha256_file(c_path)
    errs: List[str] = []
    try:
        sc = _load_json_strict(c_path)
        _validate_strict_finite_json(sc, "side_contract")
    except Exception as exc:
        return False, c_sha, [f"Side contract invalid JSON: {exc}"]

    zlt = sc.get("zero_lims_touch_policy", {})
    if zlt.get("frozen_wetlab_contract_sha256_pin") != FROZEN_WETLAB_CONTRACT_SHA256:
        errs.append("frozen_wetlab_contract_sha256_pin mismatch")
    if set(zlt.get("accepted_legacy_ready_tiers", [])) != set(LEGACY_READY_TIERS):
        errs.append("accepted_legacy_ready_tiers mismatch")

    auth = sc.get("authority_scope", {})
    if set(auth.get("clinical_evidence_tiers", [])) != set(CLINICAL_EVIDENCE_TIERS):
        errs.append("clinical_evidence_tiers mismatch")
    if auth.get("synthetic_evidence_tier") != SYNTHETIC_EVIDENCE_TIER:
        errs.append("synthetic_evidence_tier mismatch")

    bridge = sc.get("wave6_topology_product_bridge", {})
    raw_bridges = bridge.get("executable_v080_reference_bridges", {})
    if {k: frozenset(v) for k, v in raw_bridges.items()} != EXECUTABLE_V080_REFERENCE_BRIDGES:
        errs.append("executable_v080_reference_bridges mismatch")
    if set(bridge.get("non_executable_wave6_plus_product_ids", [])) != set(NON_EXECUTABLE_WAVE6_PLUS_PRODUCT_IDS):
        errs.append("non_executable_wave6_plus_product_ids mismatch")

    ph = sc.get("phagocytosis_nonwaivable_policy", {})
    if ph.get("nonwaivable") is not True or ph.get("max_point_estimate_pct") != 5.0 or ph.get("max_upper95_pct") != 5.0:
        errs.append("phagocytosis_nonwaivable_policy threshold mismatch")
    if ph.get("max_explicit_se_pct") != 2.5 or ph.get("c3b_max_explicit_se_pct") != 2.5:
        errs.append("phagocytosis_nonwaivable_policy SE cap mismatch")
    if ph.get("ci_z_one_sided_95") != Z_ONE_SIDED_95:
        errs.append("ci_z_one_sided_95 mismatch")

    gov = sc.get("resting_cd47_soft_cliff_waiver_governance", {})
    if gov.get("hard_floor_lower95_molecules") != 50000.0 or gov.get("soft_cliff_upper_bound_lower95_molecules") != 200000.0:
        errs.append("CD47 soft-cliff bounds mismatch")
    if set(gov.get("allowed_reason_codes", [])) != set(ALLOWED_CD47_SOFT_CLIFF_WAIVER_REASON_CODES):
        errs.append("allowed_reason_codes mismatch")

    back = gov.get("mandatory_evidentiary_backstops", {})
    floors = back.get("mandatory_hypoxic_and_p10_floors", {})
    if set(floors.keys()) != set(MANDATORY_HYPOXIC_AND_P10_FLOORS.keys()):
        errs.append("mandatory_hypoxic_and_p10_floors keys mismatch")
    else:
        for mk, (sk, fl, mv) in MANDATORY_HYPOXIC_AND_P10_FLOORS.items():
            row = floors[mk]
            if row.get("se_key") != sk or row.get("min_point_and_lower95") != fl or row.get("max_val") != mv:
                errs.append(f"mandatory_hypoxic_and_p10_floors mismatch for {mk}")

    rep = back.get("repeat_macrophage_phagocytosis_assay", {})
    if set(rep.get("allowed_macrophage_species", [])) != set(ALLOWED_REPEAT_PHAGO_MACROPHAGE_SPECIES):
        errs.append("allowed_macrophage_species mismatch")
    if rep.get("min_independent_donors") != 3 or rep.get("max_student_t_upper95_pct") != 5.0:
        errs.append("repeat_macrophage_phagocytosis_assay parameters mismatch")

    fn = back.get("functional_sirpa_and_tsp1_screen", {})
    if fn.get("min_explicit_se") != FUNCTIONAL_SCREEN_MIN_SE or fn.get("cc2c6_over_b6h12_max_val") != 2.0:
        errs.append("functional_sirpa_and_tsp1_screen bounds mismatch")

    vc = sc.get("verdict_codes", {})
    if (
        vc.get("pass_no_waiver") != "PASS_GATE51_NO_WAIVER_REQUIRED"
        or vc.get("pass_governed_cd47_waiver") != "PASS_GATE51_GOVERNED_CD47_SOFT_CLIFF_WAIVER"
    ):
        errs.append("verdict_codes mismatch")

    return len(errs) == 0, c_sha, errs


def _build_gy018_scope_key(obs: Dict[str, Any]) -> Tuple[Optional[str], List[str]]:
    errors: List[str] = []
    parts: List[str] = []
    for k in ("product_variant_id", "mcb_clone_id", "batch_id", "current_lot_id"):
        v = obs.get(k)
        if not _is_valid_identifier(v, min_len=2):
            errors.append(f"HOLD_DEC159_GY018_SCOPE_FIELD_MISSING_OR_INVALID:{k}")
        elif "::" in v:
            errors.append(f"HOLD_DEC159_GY018_SCOPE_FIELD_DELIMITER_INJECTION:{k}")
        else:
            parts.append(v)
    if errors:
        return None, errors
    return "::".join(parts), []


def _extract_finite_with_optional_se(
    obs: Dict[str, Any],
    mean_key: str,
    se_key: str,
    *,
    require_se: bool,
    min_val: float,
    max_val: float,
    min_se: float = 0.0,
    max_se: Optional[float] = None,
) -> Tuple[Optional[float], Optional[float], List[str]]:
    errors: List[str] = []
    mean_raw = obs.get(mean_key)
    if not _is_finite_real(mean_raw):
        errors.append(f"HOLD_DEC159_ENDPOINT_MISSING_OR_NONFINITE:{mean_key}")
        return None, None, errors
    mean_v = float(mean_raw)
    if mean_v < min_val or mean_v > max_val:
        errors.append(f"HOLD_DEC159_ENDPOINT_OUT_OF_PHYSICAL_BOUNDS:{mean_key}={mean_v}")
        return None, None, errors

    se_raw = obs.get(se_key)
    if se_raw is None:
        if require_se:
            errors.append(f"HOLD_DEC159_EXPLICIT_SE_MISSING:{se_key}")
            return mean_v, None, errors
        return mean_v, 0.0, errors
    if not _is_finite_real(se_raw):
        errors.append(f"HOLD_DEC159_EXPLICIT_SE_NONFINITE:{se_key}")
        return mean_v, None, errors
    se_v = float(se_raw)
    if se_v < 0.0:
        errors.append(f"HOLD_DEC159_EXPLICIT_SE_NEGATIVE:{se_key}={se_v}")
        return mean_v, None, errors
    if se_v < min_se:
        errors.append(f"HOLD_DEC159_EXPLICIT_SE_BELOW_MINIMUM:{se_key}={se_v}<{min_se}")
        return mean_v, None, errors
    if max_se is not None and se_v > max_se:
        errors.append(f"HOLD_DEC159_EXPLICIT_SE_EXCEEDS_CAP:{se_key}={se_v}>{max_se}")
    return mean_v, se_v, errors


def _validate_repeat_phagocytosis_assay(obs: Dict[str, Any]) -> Tuple[Dict[str, Any], List[str]]:
    errors: List[str] = []
    primary_run_id = obs.get("primary_phagocytosis_assay_run_id")
    if not _is_valid_identifier(primary_run_id, min_len=3):
        errors.append("HOLD_DEC159_PRIMARY_PHAGOCYTOSIS_RUN_ID_MISSING_OR_INVALID")

    rep = obs.get("cd47_waiver_repeat_phagocytosis_assay")
    if not isinstance(rep, dict):
        errors.append("HOLD_DEC159_REPEAT_PHAGOCYTOSIS_ASSAY_MISSING")
        return {}, errors

    rep_run_id = rep.get("assay_run_id")
    if not _is_valid_identifier(rep_run_id, min_len=3):
        errors.append("HOLD_DEC159_REPEAT_PHAGOCYTOSIS_RUN_ID_MISSING_OR_INVALID")
    elif _is_valid_identifier(primary_run_id, min_len=3) and _normalize_identity(rep_run_id) == _normalize_identity(primary_run_id):
        errors.append("HOLD_DEC159_REPEAT_PHAGOCYTOSIS_NOT_INDEPENDENT_RUN")

    species = rep.get("macrophage_species")
    if not isinstance(species, str) or species not in ALLOWED_REPEAT_PHAGO_MACROPHAGE_SPECIES:
        errors.append("HOLD_DEC159_REPEAT_PHAGOCYTOSIS_NONHUMAN_OR_UNSPECIFIED_SPECIES")

    donor_ids = rep.get("donor_ids")
    pcts = rep.get("donor_phagocytosis_pcts")
    if not isinstance(donor_ids, list) or not isinstance(pcts, list):
        errors.append("HOLD_DEC159_REPEAT_PHAGOCYTOSIS_DONOR_VECTORS_INVALID")
        return {}, errors
    if len(donor_ids) < 3:
        errors.append(f"HOLD_DEC159_REPEAT_PHAGOCYTOSIS_TOO_FEW_DONORS:{len(donor_ids)}<3")
    if len(donor_ids) != len(pcts):
        errors.append(f"HOLD_DEC159_REPEAT_PHAGOCYTOSIS_VECTOR_LENGTH_MISMATCH:{len(donor_ids)}!={len(pcts)}")
        return {}, errors

    norm_donors: List[str] = []
    for idx, d in enumerate(donor_ids):
        if not _is_valid_identifier(d, min_len=2):
            errors.append(f"HOLD_DEC159_REPEAT_PHAGOCYTOSIS_DONOR_ID_INVALID:idx={idx}")
        else:
            norm_donors.append(_normalize_identity(d))
    if len(norm_donors) == len(donor_ids) and len(set(norm_donors)) != len(donor_ids):
        errors.append("HOLD_DEC159_REPEAT_PHAGOCYTOSIS_DUPLICATE_DONOR_IDS")

    vals: List[float] = []
    for idx, v in enumerate(pcts):
        if not _is_finite_real(v):
            errors.append(f"HOLD_DEC159_REPEAT_PHAGOCYTOSIS_VALUE_NONFINITE:idx={idx}")
            continue
        fv = float(v)
        if fv < 0.0 or fv > 100.0:
            errors.append(f"HOLD_DEC159_REPEAT_PHAGOCYTOSIS_VALUE_OUT_OF_RANGE:idx={idx}={fv}")
            continue
        vals.append(fv)
        if fv > 5.0:
            errors.append(f"HOLD_DEC159_REPEAT_PHAGOCYTOSIS_DONOR_ABOVE_5PCT:idx={idx}={fv}")

    summary: Dict[str, Any] = {"n_donors": len(vals), "macrophage_species": species if isinstance(species, str) else None}
    if len(vals) >= 3 and len(vals) == len(donor_ids):
        n = len(vals)
        is_constant = all(x == vals[0] for x in vals)
        mean_v = vals[0] if is_constant else (sum(vals) / n)
        var_v = 0.0 if is_constant else (sum((x - mean_v) ** 2 for x in vals) / (n - 1))
        sd_v = 0.0 if is_constant else math.sqrt(max(0.0, var_v))
        se_v = sd_v / math.sqrt(n)
        t_crit = _student_t_95(n - 1)
        u95 = mean_v + t_crit * se_v
        summary.update({
            "mean_pct": round(mean_v, 6),
            "sd_pct": round(sd_v, 6),
            "se_pct": round(se_v, 6),
            "t_crit_95": round(t_crit, 6),
            "student_t_upper95_pct": round(u95, 6),
        })
        if (is_constant or sd_v <= 1e-12) and mean_v > 0.0:
            errors.append(f"HOLD_DEC159_REPEAT_PHAGOCYTOSIS_ZERO_INTERDONOR_VARIANCE:mean={mean_v:.4f}")
        if mean_v > 5.0:
            errors.append(f"HOLD_DEC159_REPEAT_PHAGOCYTOSIS_MEAN_ABOVE_5PCT:{mean_v:.4f}")
        if u95 > 5.0:
            errors.append(f"HOLD_DEC159_REPEAT_PHAGOCYTOSIS_UPPER95_ABOVE_5PCT:{u95:.4f}")
    return summary, errors


def _validate_functional_sirpa_tsp1_screen(
    obs: Dict[str, Any],
    *,
    crit_95_mult: float,
) -> Tuple[Dict[str, Any], List[str]]:
    errors: List[str] = []
    summary: Dict[str, Any] = {}

    # 1. Verify CC2C6/B6H12 conformation ratio explicitly (lower95 >= 0.90; max_val=2.0 matching wetlab_contract.py)
    cc_mean, cc_se, cc_errs = _extract_finite_with_optional_se(
        obs,
        "obs_cd47_cc2c6_over_b6h12_ratio",
        "obs_cd47_cc2c6_over_b6h12_se",
        require_se=True,
        min_val=0.0,
        max_val=2.0,
        min_se=FUNCTIONAL_SCREEN_MIN_SE,
    )
    errors.extend(cc_errs)
    if cc_mean is not None and cc_se is not None:
        cc_l95 = cc_mean - crit_95_mult * cc_se
        summary["cc2c6_over_b6h12_lower95"] = round(cc_l95, 6)
        if cc_mean < 0.90 or cc_l95 < 0.90:
            errors.append(f"HOLD_DEC159_CD47_CONFORMATION_RATIO_BELOW_0P90:mean={cc_mean:.4f},l95={cc_l95:.4f}")

    # 2. Verify explicit SIRPalpha-Fc binding + IIP-0047 TSP-1 functional screen (strict min_se >= 1e-6)
    screen = obs.get("cd47_waiver_functional_screen")
    if not isinstance(screen, dict):
        errors.append("HOLD_DEC159_FUNCTIONAL_SIRPA_TSP1_SCREEN_MISSING")
        return summary, errors

    checks = [
        ("sirpa_fc_binding_mfi_ratio", "sirpa_fc_binding_mfi_ratio_se", 0.85, 0.0, 10.0),
        ("tsp1_gsis_si_retention_ratio", "tsp1_gsis_si_retention_ratio_se", 0.85, 0.0, 5.0),
        ("tsp1_hypoxic_viability_retention_ratio", "tsp1_hypoxic_viability_retention_ratio_se", 0.85, 0.0, 2.0),
    ]
    for mk, sk, floor, vmin, vmax in checks:
        mv, sv, errs = _extract_finite_with_optional_se(
            screen,
            mk,
            sk,
            require_se=True,
            min_val=vmin,
            max_val=vmax,
            min_se=FUNCTIONAL_SCREEN_MIN_SE,
        )
        errors.extend(errs)
        if mv is not None and sv is not None:
            l95 = mv - crit_95_mult * sv
            summary[f"{mk}_lower95"] = round(l95, 6)
            if mv < floor or l95 < floor:
                errors.append(f"HOLD_DEC159_FUNCTIONAL_SCREEN_BELOW_FLOOR:{mk}:mean={mv:.4f},l95={l95:.4f}<{floor}")

    return summary, errors


def _validate_external_waiver_ledger(
    obs: Dict[str, Any],
    scope_key: str,
    approval_id: str,
    record_sha256: str,
    trusted_waiver_ledger: Optional[Dict[str, Any]],
    *,
    is_synthetic_self_test: bool,
) -> List[str]:
    errors: List[str] = []
    if trusted_waiver_ledger is None:
        if not is_synthetic_self_test:
            errors.append("HOLD_DEC159_UNVERIFIED_EXTERNAL_WAIVER_LEDGER_MISSING")
        return errors
    if not isinstance(trusted_waiver_ledger, dict):
        errors.append("HOLD_DEC159_EXTERNAL_WAIVER_LEDGER_MALFORMED")
        return errors

    # 1. Mandatory non-empty authorized QP roster (never silently skipped!)
    authorized_qps = trusted_waiver_ledger.get("authorized_qp_approver_ids")
    if (
        not isinstance(authorized_qps, list)
        or len(authorized_qps) == 0
        or not all(_is_valid_identifier(x, min_len=3) for x in authorized_qps)
    ):
        errors.append("HOLD_DEC159_EXTERNAL_LEDGER_QP_ROSTER_MISSING_OR_MALFORMED")
    else:
        qp_id = obs.get("cd47_waiver_independent_qp_approver_id")
        if not isinstance(qp_id, str) or qp_id not in set(authorized_qps):
            errors.append("HOLD_DEC159_QP_APPROVER_NOT_IN_TRUSTED_ROSTER")

    # 2. Validate every entry in approved_waivers (reject corrupted non-dict entries; normalize approval_id)
    approved_records = trusted_waiver_ledger.get("approved_waivers")
    if not isinstance(approved_records, list):
        errors.append("HOLD_DEC159_EXTERNAL_WAIVER_LEDGER_MISSING_APPROVED_WAIVERS_LIST")
        return errors

    norm_aid = _normalize_identity(approval_id)
    matching_by_norm_id: List[Dict[str, Any]] = []
    for idx, rec in enumerate(approved_records):
        if not isinstance(rec, dict):
            errors.append(f"HOLD_DEC159_EXTERNAL_WAIVER_LEDGER_ENTRY_MALFORMED:idx={idx}")
            continue
        rec_aid = rec.get("cd47_waiver_approval_id")
        if not _is_valid_identifier(rec_aid, min_len=6):
            errors.append(f"HOLD_DEC159_EXTERNAL_WAIVER_LEDGER_ENTRY_APPROVAL_ID_INVALID:idx={idx}")
            continue
        if _normalize_identity(rec_aid) == norm_aid:
            matching_by_norm_id.append(rec)

    if len(matching_by_norm_id) == 0:
        errors.append(f"HOLD_DEC159_WAIVER_APPROVAL_ID_NOT_IN_TRUSTED_LEDGER:{approval_id}")
    elif len(matching_by_norm_id) > 1:
        errors.append(f"HOLD_DEC159_DUPLICATE_WAIVER_APPROVAL_ID_IN_LEDGER:{approval_id}")
    else:
        entry = matching_by_norm_id[0]
        if entry.get("cd47_waiver_approval_id") != approval_id:
            errors.append("HOLD_DEC159_WAIVER_APPROVAL_ID_CASE_OR_SEPARATOR_MISMATCH")
        rev = entry.get("revoked")
        if rev is True:
            errors.append(f"HOLD_DEC159_WAIVER_APPROVAL_REVOKED:{approval_id}")
        elif rev is not False:
            errors.append(f"HOLD_DEC159_WAIVER_APPROVAL_REVOKED_FIELD_INVALID:{approval_id}")
        if entry.get("cd47_waiver_bound_scope_key") != scope_key:
            errors.append("HOLD_DEC159_CROSS_BATCH_WAIVER_REPLAY_SCOPE_MISMATCH")
        if entry.get("waiver_record_sha256") != record_sha256:
            errors.append("HOLD_DEC159_WAIVER_RECORD_SHA256_MISMATCH_WITH_TRUSTED_LEDGER")

    # 3. Mandatory consumed_waiver_batch_bindings dict with normalized approval_id matching
    prior_consumed = trusted_waiver_ledger.get("consumed_waiver_batch_bindings")
    if not isinstance(prior_consumed, dict):
        errors.append("HOLD_DEC159_EXTERNAL_LEDGER_CONSUMED_BINDINGS_MISSING_OR_MALFORMED")
    else:
        for ck, prev_scope in prior_consumed.items():
            if not _is_valid_identifier(ck, min_len=6) or not _is_nonempty_unpadded_str(prev_scope, min_len=8):
                errors.append("HOLD_DEC159_EXTERNAL_LEDGER_CONSUMED_BINDINGS_ENTRY_INVALID")
                continue
            if _normalize_identity(ck) == norm_aid and prev_scope != scope_key:
                errors.append("HOLD_DEC159_WAIVER_APPROVAL_ALREADY_CONSUMED_BY_DIFFERENT_BATCH")

    return errors


def _validate_trusted_archive_attestation(
    lot_id: str,
    observation_sha256: str,
    trusted_archive_attestation: Optional[Dict[str, Any]],
) -> List[str]:
    """Require explicit external archive provenance attestation for clinical/release-authorizing tiers (R2-LATE-01)."""
    errors: List[str] = []
    if trusted_archive_attestation is None:
        return ["HOLD_DEC159_UNVERIFIED_ARCHIVE_PROVENANCE_MISSING"]
    if not isinstance(trusted_archive_attestation, dict):
        return ["HOLD_DEC159_ARCHIVE_ATTESTATION_MALFORMED"]
    if not _is_valid_identifier(trusted_archive_attestation.get("archive_store_id"), min_len=3):
        errors.append("HOLD_DEC159_ARCHIVE_STORE_ID_MISSING_OR_INVALID")
    if not _is_valid_identifier(trusted_archive_attestation.get("archive_record_id"), min_len=4):
        errors.append("HOLD_DEC159_ARCHIVE_RECORD_ID_MISSING_OR_INVALID")
    if not lot_id or trusted_archive_attestation.get("lot_id") != lot_id:
        errors.append("HOLD_DEC159_ARCHIVE_ATTESTATION_LOT_ID_MISMATCH")
    if trusted_archive_attestation.get("observation_sha256") != observation_sha256:
        errors.append("HOLD_DEC159_ARCHIVE_ATTESTATION_OBSERVATION_SHA256_MISMATCH")
    rev = trusted_archive_attestation.get("revoked")
    if rev is True:
        errors.append("HOLD_DEC159_ARCHIVE_ATTESTATION_REVOKED")
    elif rev is not False:
        errors.append("HOLD_DEC159_ARCHIVE_ATTESTATION_REVOKED_FIELD_INVALID")
    return errors


def _early_hold_response(
    *,
    verdict: str,
    hold_reasons: List[str],
    evidence_tier: str,
    wl_sha: str = "",
    lot_id: str = "",
    product_id: str = "",
    observation_sha256: str = "",
) -> Dict[str, Any]:
    return {
        "gate_id": "GATE-51",
        "decision_id": "DEC-159",
        "iip_id": "IIP-0077",
        "phagocytosis_scope": "AGGREGATE_ONLY",
        "readout3a_full_claim": review_readout3a_claim(),
        "lot_id": lot_id,
        "product_id": product_id,
        "observation_sha256": observation_sha256,
        "verdict": verdict,
        "pass": False,
        "passed": False,
        "component_qualification_passed": False,
        "release_authorizing": False,
        "whole_lot_release_requires_master_topology_and_qa_signoff": True,
        "authority_scope": "HOLD_REJECTED",
        "evidence_tier": evidence_tier,
        "frozen_wetlab_contract_sha256": wl_sha,
        "legacy_contract_lot_release_readiness_tier": "UNEXECUTED",
        "legacy_contract_hold_components": [],
        "phagocytosis_nonwaivable": True,
        "derived_metrics": {},
        "hold_reasons": hold_reasons,
        "exit_code": 2,
    }


def _above_aggregate_limit(point: float, upper95: float) -> bool:
    """The existing aggregate point and U95 limits both include equality."""
    return point > 5.0 or upper95 > 5.0


def review_readout3a_claim(strata: Any = None) -> Dict[str, Any]:
    """Diagnostic only. Never certify the stronger claim from aggregate evidence.

    No new required input to the frozen contract. Even complete illustrative
    values cannot substitute for an owner-approved schema or verified evidence.
    """
    keys = {"V1/V1", "V1/V2", "V2/V2"}
    reason = "HOLD_CONTRACT_OWNER_REVIEW"
    if not isinstance(strata, dict) or set(strata) != keys:
        reason = "HOLD_MISSING_OR_UNKNOWN_STRATA"
    elif any(type(v) not in (int, float) or not 0 <= v <= 100 for v in strata.values()):
        reason = "HOLD_INVALID_STRATUM"
    elif any(v >= 5.0 for v in strata.values()):
        reason = "HOLD_STRICT_PER_STRATUM_CRITERION_NOT_MET"
    return {"claim_verified": False, "reason": reason}


def evaluate_gate51_cd47_phagocytosis_waiver(
    observations: Dict[str, Any],
    *,
    trusted_waiver_ledger: Optional[Dict[str, Any]] = None,
    evidence_tier: Optional[str] = None,
    trusted_archive_attestation: Optional[Dict[str, Any]] = None,
    repo_root: Path = REPO_ROOT,
) -> Dict[str, Any]:
    """
    Evaluate coupled read-only frozen wetlab_contract.py + GATE-51 waiver governance.

    Never mutates `observations` or `scripts/wetlab_contract.py`.
    Never upgrades a frozen contract HOLD or PROVISIONAL tier.
    Never crashes on non-finite floats or malformed JSON inputs (returns fail-closed dict, exit_code=2).
    Fails closed whenever `evidence_tier` is omitted or unauthenticated, and requires explicit
    `trusted_archive_attestation` before authorizing clinical evidence tiers (R2-LATE-01).
    """
    if evidence_tier is None:
        return _early_hold_response(
            verdict="HOLD_DEC159_MISSING_EVIDENCE_TIER",
            hold_reasons=["HOLD_DEC159_MISSING_EVIDENCE_TIER"],
            evidence_tier="UNSPECIFIED",
        )
    if evidence_tier == UNVERIFIED_EVIDENCE_TIER:
        return _early_hold_response(
            verdict="HOLD_DEC159_UNAUTHENTICATED_EVIDENCE_TIER",
            hold_reasons=["HOLD_DEC159_UNAUTHENTICATED_EVIDENCE_TIER"],
            evidence_tier=UNVERIFIED_EVIDENCE_TIER,
        )
    if not isinstance(evidence_tier, str) or evidence_tier not in (CLINICAL_EVIDENCE_TIERS | {SYNTHETIC_EVIDENCE_TIER}):
        return _early_hold_response(
            verdict="HOLD_DEC159_INVALID_EVIDENCE_TIER",
            hold_reasons=[f"HOLD_DEC159_INVALID_EVIDENCE_TIER:{evidence_tier!r}"],
            evidence_tier=str(evidence_tier),
        )

    if not isinstance(observations, dict):
        return _early_hold_response(
            verdict="HOLD_DEC159_MALFORMED_OBSERVATIONS_NOT_DICT",
            hold_reasons=["HOLD_DEC159_MALFORMED_OBSERVATIONS_NOT_DICT"],
            evidence_tier=evidence_tier,
        )

    # Strict recursive finite-JSON validation on observations, trusted_waiver_ledger, and trusted_archive_attestation
    try:
        _validate_strict_finite_json(observations, "observations")
    except ValueError as exc:
        return _early_hold_response(
            verdict="HOLD_DEC159_NONFINITE_OR_NONJSON_OBSERVATIONS",
            hold_reasons=[f"HOLD_DEC159_NONFINITE_OR_NONJSON_OBSERVATIONS:{exc}"],
            evidence_tier=evidence_tier,
        )
    if trusted_waiver_ledger is not None:
        try:
            _validate_strict_finite_json(trusted_waiver_ledger, "trusted_waiver_ledger")
        except ValueError as exc:
            return _early_hold_response(
                verdict="HOLD_DEC159_NONFINITE_OR_NONJSON_LEDGER",
                hold_reasons=[f"HOLD_DEC159_NONFINITE_OR_NONJSON_LEDGER:{exc}"],
                evidence_tier=evidence_tier,
            )
    if trusted_archive_attestation is not None:
        try:
            _validate_strict_finite_json(trusted_archive_attestation, "trusted_archive_attestation")
        except ValueError as exc:
            return _early_hold_response(
                verdict="HOLD_DEC159_NONFINITE_OR_NONJSON_ARCHIVE_ATTESTATION",
                hold_reasons=[f"HOLD_DEC159_NONFINITE_OR_NONJSON_ARCHIVE_ATTESTATION:{exc}"],
                evidence_tier=evidence_tier,
            )

    raw_lot_id = observations.get("current_lot_id")
    lot_id = raw_lot_id if _is_nonempty_unpadded_str(raw_lot_id) else ""
    raw_pvid = observations.get("product_variant_id")
    emitted_product_id = raw_pvid if _is_nonempty_unpadded_str(raw_pvid) else ""
    observation_sha256 = compute_observation_sha256(observations)

    is_synthetic = evidence_tier == SYNTHETIC_EVIDENCE_TIER
    hold_reasons: List[str] = []

    if not is_synthetic:
        hold_reasons.extend(
            _validate_trusted_archive_attestation(lot_id, observation_sha256, trusted_archive_attestation)
        )

    # 1. Load & SHA-pin frozen scripts/wetlab_contract.py read-only
    wl_mod, wl_sha, wl_err = _load_frozen_wetlab_contract(repo_root)
    if wl_err is not None or wl_mod is None:
        reason = f"HOLD_DEC159_FROZEN_CONTRACT_INTEGRITY_FAILED:{wl_err}"
        return _early_hold_response(
            verdict=reason,
            hold_reasons=[reason],
            evidence_tier=evidence_tier,
            wl_sha=wl_sha,
            lot_id=lot_id,
            product_id=emitted_product_id,
            observation_sha256=observation_sha256,
        )

    # 2. Run read-only frozen contract on a deep copy stripping ONLY allowlisted GATE-51 companion keys
    obs_copy = {k: copy.deepcopy(v) for k, v in observations.items() if k not in GATE51_COMPANION_ONLY_KEYS}
    try:
        legacy_dt = wl_mod.evaluate_stage0_decision_tree(obs_copy)
    except Exception as exc:
        reason = f"HOLD_DEC159_FROZEN_CONTRACT_EXCEPTION:{type(exc).__name__}"
        return _early_hold_response(
            verdict=reason,
            hold_reasons=[reason],
            evidence_tier=evidence_tier,
            wl_sha=wl_sha,
            lot_id=lot_id,
            product_id=emitted_product_id,
            observation_sha256=observation_sha256,
        )

    ra = legacy_dt.get("resolved_architecture_assignments", {}) if isinstance(legacy_dt, dict) else {}
    legacy_tier = str(ra.get("lot_release_readiness_tier", "UNKNOWN"))
    resolved_pvid = str(ra.get("product_variant_id") or "")
    product_exec_supported = ra.get("product_execution_supported") is True
    legacy_hold_components = sorted(
        k for k, v in ra.items() if isinstance(v, str) and v.startswith("HOLD_")
    )
    if legacy_tier not in LEGACY_READY_TIERS or legacy_hold_components:
        hold_reasons.append(f"HOLD_DEC159_FROZEN_CONTRACT_NOT_READY:{legacy_tier}")

    # 2b. Optional Wave-6 topology canonical_arm_product_id bridge validation (strictly allowlisted)
    if "canonical_arm_product_id" in observations:
        canon_arm_pid = observations.get("canonical_arm_product_id")
        if not _is_nonempty_unpadded_str(canon_arm_pid, min_len=3):
            hold_reasons.append("HOLD_DEC159_INVALID_OR_NONEXECUTABLE_CANONICAL_ARM_BRIDGE:MALFORMED")
        else:
            allowed_v080_targets = EXECUTABLE_V080_REFERENCE_BRIDGES.get(canon_arm_pid)
            if (
                allowed_v080_targets is None
                or not product_exec_supported
                or resolved_pvid not in allowed_v080_targets
            ):
                hold_reasons.append(
                    f"HOLD_DEC159_INVALID_OR_NONEXECUTABLE_CANONICAL_ARM_BRIDGE:{canon_arm_pid}<-{resolved_pvid}"
                )
            else:
                emitted_product_id = canon_arm_pid

    # 3. Mirror exact frozen wetlab_contract.py:3482,3534-3542 crit_95_mult logic (eliminating n>=6 Student-t deadlock & matching None/"UNAVAILABLE" parity)
    crit_95_mult = Z_ONE_SIDED_95
    if observations.get("obs_stage0_independent_lot_replicates_n") not in (None, "UNAVAILABLE"):
        n_rep_raw = observations["obs_stage0_independent_lot_replicates_n"]
        if not _is_finite_real(n_rep_raw):
            hold_reasons.append("HOLD_DEC159_STAGE0_REPLICATES_N_NONFINITE")
        else:
            n_rep_f = float(n_rep_raw)
            if abs(n_rep_f - round(n_rep_f)) > 1e-9 or int(round(n_rep_f)) < 6:
                hold_reasons.append(f"HOLD_DEC159_STAGE0_REPLICATES_N_INVALID_OR_BELOW_6:{n_rep_raw}")
            else:
                crit_95_mult = _student_t_95(int(round(n_rep_f)) - 1)

    # 4. STRICTLY NON-WAIVABLE PHAGOCYTOSIS CHECK (primary + C3b-opsonized)
    # Closes BOTH the 10.0% bare-boolean bypass AND line-4107 perverse reporting asymmetry.
    phago_mean, phago_se, phago_errs = _extract_finite_with_optional_se(
        observations,
        "obs_phagocytosis_index_pct",
        "obs_phagocytosis_index_se",
        require_se=True,
        min_val=0.0,
        max_val=100.0,
        max_se=2.5,
    )
    hold_reasons.extend(phago_errs)
    phago_u95: Optional[float] = None
    if phago_mean is not None and phago_se is not None:
        phago_u95 = phago_mean + crit_95_mult * phago_se
        if _above_aggregate_limit(phago_mean, phago_u95):
            hold_reasons.append(
                f"HOLD_DEC159_PHAGOCYTOSIS_NONWAIVABLE_ABOVE_5PCT:mean={phago_mean!r},u95={phago_u95!r}"
            )

    c3b_mean, c3b_se, c3b_errs = _extract_finite_with_optional_se(
        observations,
        "obs_complement_c3b_opsonized_phagocytosis_pct",
        "obs_complement_c3b_opsonized_phagocytosis_se",
        require_se=True,
        min_val=0.0,
        max_val=100.0,
        max_se=2.5,
    )
    hold_reasons.extend(c3b_errs)
    c3b_u95: Optional[float] = None
    if c3b_mean is not None and c3b_se is not None:
        c3b_u95 = c3b_mean + crit_95_mult * c3b_se
        if _above_aggregate_limit(c3b_mean, c3b_u95):
            hold_reasons.append(
                f"HOLD_DEC159_C3B_PHAGOCYTOSIS_NONWAIVABLE_ABOVE_5PCT:mean={c3b_mean!r},u95={c3b_u95!r}"
            )

    # 5. Resting Hour-0 CD47 density classification (exact match to wetlab_contract.py L4417 & L4424)
    cd47_mean, cd47_se, cd47_errs = _extract_finite_with_optional_se(
        observations,
        "obs_cd47_hour0_molecules",
        "obs_cd47_hour0_molecules_se",
        require_se=True,
        min_val=0.0,
        max_val=1.0e8,
    )
    hold_reasons.extend(cd47_errs)
    cd47_l95: Optional[float] = None
    cd47_soft_cliff_active = False
    if cd47_mean is not None and cd47_se is not None:
        cd47_l95 = cd47_mean - crit_95_mult * cd47_se
        if cd47_l95 < 50000.0:
            hold_reasons.append(f"HOLD_DEC159_CD47_BELOW_50K_HARD_FLOOR:l95={cd47_l95:.2f}")
        elif cd47_l95 < 200000.0:
            cd47_soft_cliff_active = True

    waiver_flag_raw = observations.get("cd47_playbook_200k_and_5pct_phago_waiver_approved")
    if waiver_flag_raw is not None and type(waiver_flag_raw) is not bool:
        hold_reasons.append("HOLD_DEC159_WAIVER_FLAG_NON_BOOLEAN")
    waiver_requested = waiver_flag_raw is True

    # Detect whether the lot actually cleared DX-S joint retention in frozen wetlab_contract.py:7841-7842
    dxs_verified = bool(
        isinstance(legacy_dt, dict)
        and legacy_dt.get("switch_decisions", {}).get("S3_Locus1_Constitutive_Split_Fallback_DX_S")
        == "PROMOTE_ISLET1_A4_DXS_ARM1C_L4CD47"
    )

    repeat_assay_summary: Dict[str, Any] = {}
    functional_screen_summary: Dict[str, Any] = {}
    waiver_record_sha256: Optional[str] = None
    bound_scope_key: Optional[str] = None

    if cd47_soft_cliff_active:
        if dxs_verified:
            if waiver_requested:
                hold_reasons.append("HOLD_DEC159_SPURIOUS_WAIVER_FLAG_UNDER_VERIFIED_DXS_PATH")
        elif not waiver_requested:
            hold_reasons.append("HOLD_DEC159_RESTING_CD47_SOFT_CLIFF_UNWAIVED")
        else:
            # 6. FULL GY-018 + S9-PARITY GOVERNANCE FOR RESTING CD47 SOFT-CLIFF WAIVER
            scope_key, scope_errs = _build_gy018_scope_key(observations)
            hold_reasons.extend(scope_errs)
            bound_scope_key = scope_key

            declared_scope = observations.get("cd47_waiver_bound_scope_key")
            if not _is_nonempty_unpadded_str(declared_scope, min_len=8):
                hold_reasons.append("HOLD_DEC159_WAIVER_BOUND_SCOPE_KEY_MISSING_OR_INVALID")
            elif scope_key is not None and declared_scope != scope_key:
                hold_reasons.append("HOLD_DEC159_WAIVER_BOUND_SCOPE_KEY_MISMATCH")

            approval_id = observations.get("cd47_waiver_approval_id")
            if not _is_valid_identifier(approval_id, min_len=6):
                hold_reasons.append("HOLD_DEC159_WAIVER_APPROVAL_ID_MISSING_OR_INVALID")

            # Explicit non-empty submitter_id + independent QP approver (no empty-submitter bypass!)
            submitter_id = observations.get("submitter_id")
            qp_approver_id = observations.get("cd47_waiver_independent_qp_approver_id")
            if not _is_valid_identifier(submitter_id, min_len=3):
                hold_reasons.append("HOLD_DEC159_SUBMITTER_ID_MISSING_OR_INVALID")
            if not _is_valid_identifier(qp_approver_id, min_len=3):
                hold_reasons.append("HOLD_DEC159_INDEPENDENT_QP_APPROVER_ID_MISSING_OR_INVALID")
            elif _is_valid_identifier(submitter_id, min_len=3):
                if _normalize_identity(submitter_id) == _normalize_identity(qp_approver_id):
                    hold_reasons.append("HOLD_DEC159_SELF_APPROVAL_OR_COLLIDING_IDENTITY_FORBIDDEN")

            # Strict reason-code allowlist
            reason_code = observations.get("cd47_waiver_reason_code")
            if not isinstance(reason_code, str) or reason_code not in ALLOWED_CD47_SOFT_CLIFF_WAIVER_REASON_CODES:
                hold_reasons.append("HOLD_DEC159_WAIVER_REASON_CODE_NOT_ALLOWLISTED")

            # Mandatory DEC-061 hypoxic/p10/retention floors explicitly present & passing (point + lower95)
            for mk, (sk, floor, max_val) in MANDATORY_HYPOXIC_AND_P10_FLOORS.items():
                mv, sv, errs = _extract_finite_with_optional_se(
                    observations,
                    mk,
                    sk,
                    require_se=True,
                    min_val=0.0,
                    max_val=max_val,
                )
                hold_reasons.extend(errs)
                if mv is not None and sv is not None:
                    l95 = mv - crit_95_mult * sv
                    if mv < floor or l95 < floor:
                        hold_reasons.append(
                            f"HOLD_DEC159_MANDATORY_HYPOXIC_OR_P10_FLOOR_FAILED:{mk}:mean={mv:.4f},l95={l95:.4f}<{floor}"
                        )

            # Independent repeat primary human macrophage phagocytosis confirmation assay (>= 3 distinct donors)
            repeat_assay_summary, rep_errs = _validate_repeat_phagocytosis_assay(observations)
            hold_reasons.extend(rep_errs)

            # Paired CC2C6/B6H12 + SIRPalpha-Fc + IIP-0047 TSP-1 functional screen
            functional_screen_summary, func_errs = _validate_functional_sirpa_tsp1_screen(
                observations, crit_95_mult=crit_95_mult
            )
            hold_reasons.extend(func_errs)

            # Compute waiver custody digest (binding ALL primary measurements + governance) & verify external ledger
            try:
                waiver_record_sha256 = compute_waiver_record_sha256(observations)
            except (TypeError, ValueError) as exc:
                hold_reasons.append(f"HOLD_DEC159_WAIVER_RECORD_NONFINITE_OR_NONCANONICAL:{exc}")
                waiver_record_sha256 = None

            if scope_key is not None and _is_valid_identifier(approval_id, min_len=6) and waiver_record_sha256 is not None:
                hold_reasons.extend(
                    _validate_external_waiver_ledger(
                        observations,
                        scope_key,
                        approval_id,
                        waiver_record_sha256,
                        trusted_waiver_ledger,
                        is_synthetic_self_test=is_synthetic,
                    )
                )
    else:
        # Outside the resting CD47 soft cliff: forbid spurious/boilerplate waiver_approved=True
        if waiver_requested:
            hold_reasons.append("HOLD_DEC159_SPURIOUS_WAIVER_FLAG_OUTSIDE_CD47_SOFT_CLIFF")

    passed = len(hold_reasons) == 0
    if not passed:
        verdict = hold_reasons[0]
        release_authorizing = False
        authority_scope = "HOLD_REJECTED"
        exit_code = 2
    else:
        verdict = (
            "PASS_GATE51_GOVERNED_CD47_SOFT_CLIFF_WAIVER"
            if (cd47_soft_cliff_active and waiver_requested)
            else "PASS_GATE51_NO_WAIVER_REQUIRED"
        )
        release_authorizing = not is_synthetic
        authority_scope = (
            "SYNTHETIC_SELF_TEST"
            if is_synthetic
            else "COUPLED_WETLAB_CONTRACT_AND_GATE51_RELEASE"
        )
        exit_code = 0

    return {
        "gate_id": "GATE-51",
        "decision_id": "DEC-159",
        "iip_id": "IIP-0077",
        "phagocytosis_scope": "AGGREGATE_ONLY",
        "readout3a_full_claim": review_readout3a_claim(),
        "lot_id": lot_id,
        "product_id": emitted_product_id,
        "frozen_contract_product_variant_id": resolved_pvid,
        "observation_sha256": observation_sha256,
        "verdict": verdict,
        "pass": passed,
        "passed": passed,
        "component_qualification_passed": passed,
        "release_authorizing": release_authorizing,
        "whole_lot_release_requires_master_topology_and_qa_signoff": True,
        "authority_scope": authority_scope,
        "evidence_tier": evidence_tier,
        "frozen_wetlab_contract_sha256": wl_sha,
        "legacy_contract_lot_release_readiness_tier": legacy_tier,
        "legacy_contract_hold_components": legacy_hold_components,
        "phagocytosis_nonwaivable": True,
        "derived_metrics": {
            "crit_95_mult": round(crit_95_mult, 6),
            "dxs_verified": dxs_verified,
            "obs_phagocytosis_index_pct": phago_mean,
            "obs_phagocytosis_index_upper95_pct": round(phago_u95, 6) if phago_u95 is not None else None,
            "obs_complement_c3b_opsonized_phagocytosis_pct": c3b_mean,
            "obs_complement_c3b_opsonized_phagocytosis_upper95_pct": round(c3b_u95, 6) if c3b_u95 is not None else None,
            "obs_cd47_hour0_molecules": cd47_mean,
            "obs_cd47_hour0_lower95_molecules": round(cd47_l95, 4) if cd47_l95 is not None else None,
            "cd47_soft_cliff_active": cd47_soft_cliff_active,
            "waiver_requested": waiver_requested,
            "bound_scope_key": bound_scope_key,
            "waiver_record_sha256": waiver_record_sha256,
            "repeat_phagocytosis_assay": repeat_assay_summary,
            "functional_sirpa_tsp1_screen": functional_screen_summary,
        },
        "hold_reasons": hold_reasons,
        "exit_code": exit_code,
    }


def _baseline_passing_stage0_observations() -> Dict[str, Any]:
    """Complete extended Stage-0 fixture clearing frozen wetlab_contract.py with zero waiver."""
    return {
        "product_variant_id": "ISLET1_A4_ARM1B_EMB_A_STAR_4143",
        "mcb_clone_id": "MCB-CLONE-G51-01",
        "batch_id": "BATCH-G51-2026-001",
        "current_lot_id": "DEVLOT-G51-001",
        "submitter_id": "LAB-OP-SUBMITTER-01",
        "primary_phagocytosis_assay_run_id": "PHAGO-PRIMARY-RUN-001",
        "obs_icasp9_log10_kill": 4.6,
        "obs_tp53_ppm1d_bcor_vaf": 0.0,
        "obs_castseq_translocation_freq": 0.0,
        "obs_chop_coincidence_fold": 1.15,
        "obs_hc10_surface_fold_wt": 1.05,
        "obs_gate0m_shutoff_t90_min": 2.2,
        "obs_basal_insulin_frac_peak": 0.09,
        "obs_glucose_threshold_mM": 5.1,
        "obs_hlae_hour0_molecules": 18000.0,
        "obs_cd47_hour0_molecules": 220000.0,
        "obs_nkg2a_lysis_pct": 5.5,
        "obs_serpinb9_hour0_uM": 0.35,
        "obs_regimeII_lysis_2h_pct": 5.0,
        "obs_lot_ocr_ratio": 1.02,
        "obs_hlae_hour0_molecules_se": 200.0,
        "obs_cd47_hour0_molecules_se": 1000.0,
        "obs_stage7_yield_ratio": 0.985,
        "obs_stage7_yield_se": 0.01,
        "obs_cd47_fold": 8.0,
        "obs_cd47_fold_se": 0.01,
        "obs_serpinb9_log10_kass": 6.4,
        "obs_serpinb9_log10_kass_se": 0.01,
        "obs_icasp9_log10_kill_se": 0.05,
        "obs_pouch_min_po2_mmhg": 23.0,
        "obs_pouch_min_po2_se": 0.01,
        "obs_pouch_max_h2o2_uM": 2.0,
        "obs_pouch_max_h2o2_se": 0.01,
        "obs_pouch_max_ph": 7.40,
        "obs_pouch_max_ph_se": 0.001,
        "obs_ifng_hla_dr_dq_negative_pct": 99.99,
        "obs_ifng_hla_dr_dq_negative_se": 0.001,
        "obs_tp53_ppm1d_bcor_duplex_depth": 62958.0,
        "obs_castseq_duplex_or_amplicon_depth": 62958.0,
        "obs_mcb_effective_clonogenic_trials": 299573228.0,
        "obs_mcb_clonogenic_survivor_count_k": 0,
        "obs_nkg2a_lysis_se": 0.5,
        "obs_nkg2c_adaptive_nk_lysis_pct": 5.0,
        "obs_nkg2c_adaptive_nk_lysis_se": 0.5,
        "obs_kir_nkg2a_neg_nk_lysis_pct": 5.5,
        "obs_kir_nkg2a_neg_nk_lysis_se": 0.5,
        "obs_phagocytosis_index_pct": 3.5,
        "obs_phagocytosis_index_se": 0.5,
        "obs_chronic_capsule_thickness_um": 9.5,
        "obs_outer_band_kperf_s_inv": 0.1358,
        "obs_indirect_apc_cd4_ifng_si": 1.4,
        "obs_indirect_apc_dq2_dq8_cd4_stimulation_index": 1.2,
        "obs_gate0d_activated_cd4_fasl_apoptosis_pct": 85.0,
        "obs_gate0d_transwell_beta_annexin_v_pct": 6.0,
        "obs_exogenous_b2m_w632_surface_fold_isotype": 1.05,
        "obs_exogenous_b2m_t1d_ctl_lysis_pct": 2.0,
        "obs_gate0m_glucagon_2mM_fold_increase": 2.4,
        "obs_residual_psc_effective_fraction": 1.0e-10,
        "obs_residual_psc_effective_trials": 299573228.0,
        "obs_20q11_bcl2l1_cnv_ratio": 2.00,
        "obs_20q11_bcl2l1_single_cell_mosaic_fraction": 0.002,
        "obs_hazard_state_prolif_survivor_count_k": 0.0,
        "obs_hazard_state_prolif_effective_trials": 299573228.0,
        "obs_cd47_p10_single_cell_molecules": 210000.0,
        "obs_cd47_p10_single_cell_se": 2000.0,
        "obs_hypoxic_72h_cd47_p10_single_cell_molecules": 188000.0,
        "obs_hypoxic_72h_cd47_p10_single_cell_se": 500.0,
        "obs_hypoxic_72h_hlae_p10_single_cell_molecules": 15600.0,
        "obs_hypoxic_72h_hlae_p10_single_cell_se": 50.0,
        "obs_hypoxic_72h_cd47_retention_molecules": 190000.0,
        "obs_hypoxic_72h_cd47_retention_se": 500.0,
        "obs_hypoxic_72h_hlae_retention_molecules": 15800.0,
        "obs_hypoxic_72h_hlae_retention_se": 50.0,
        "obs_periimplant_fluid_film_um": 35.0,
        "obs_explant_en_bloc_recovery_fraction": 0.995,
        "obs_explant_en_bloc_recovery_se": 0.001,
        "obs_gate0s_ap1903_supernatant_insulin_dump_fraction_24h": 0.08,
        "obs_gate0s_ap1903_1h_insulin_burst_iu": 1.8,
        "obs_ap1903_pulsed_pk_log10_kill": 4.6,
        "obs_ap1903_monotherapy_pulsed_pk_log10_kill": 4.5,
        "obs_ap1903_step1_sublethal_survivor_count_k": 0.0,
        "obs_ap1903_step1_effective_trials": 29957323.0,
        "obs_hypoxic_15mmhg_f_isr_translation_ratio": 0.78,
        "obs_hypoxic_15mmhg_f_isr_translation_se": 0.02,
        "obs_iec_cd47_p10_molecules": 195000.0,
        "obs_iec_cd47_p10_se": 2000.0,
        "obs_iec_abo_ab_antigen_mfi_ratio": 1.01,
        "obs_iec_abo_ab_antigen_mfi_se": 0.005,
        "obs_post_stress_nkg2d_dnam1_attributed_lysis_pct": 2.5,
        "obs_senescent_p16_sasp_positive_cell_pct": 0.3,
        "obs_nkg2a_neg_kir2dl_neg_nkg2c_pos_nk_lysis_pct": 5.2,
        "obs_nkg2a_neg_kir2dl_neg_nkg2c_pos_nk_lysis_se": 0.5,
        "obs_il12_il18_sirpa_low_nk_lysis_pct": 6.4,
        "obs_il12_il18_sirpa_low_nk_lysis_se": 0.6,
        "obs_cd47_cc2c6_over_b6h12_ratio": 0.95,
        "obs_cd47_cc2c6_over_b6h12_se": 0.01,
        "obs_complement_c3b_opsonized_phagocytosis_pct": 3.2,
        "obs_complement_c3b_opsonized_phagocytosis_se": 0.4,
        "obs_iec_vascular_support_viability_pct": 91.5,
        "obs_recipient_insulin_clearance_tau_min": 6.5,
        "obs_12pulse_unprimed_hypoxic_serial_lysis_pct": 5.8,
        "obs_hlae_nkg2c_over_nkg2a_kd_ratio": 4.8,
        "obs_immaturity_corner_min_glucose_mM": 3.85,
        "obs_alpha_counterregulatory_gain_ratio": 0.92,
        "obs_ucn3_maturity_ratio": 0.88,
        "obs_combined_stress_embodiment_a_star_lysis_pct": 5.8,
        "obs_combined_stress_comp_r4_lysis_pct": 5.2,
        "obs_combined_stress_comp_r4_gsis_si": 2.9,
        "obs_combined_stress_comp_r4_viable_beta_mass_pct": 91.0,
        "obs_combined_stress_comp_r4_shutoff_t90_min": 2.1,
        "obs_combined_stress_comp_r4_max_h2o2_uM": 2.8,
        "obs_combined_stress_comp_r4_max_ph": 7.38,
        "obs_gate0v_cvb_day14_log10_viral_reduction": 4.2,
        "obs_gate0v_day28_persistent_vp1_ie1_positive_cell_pct": 0.0,
        "obs_gate0v_day28_persistent_vp1_ie1_cells_scored": 10000.0,
        "obs_post_stress_20q11_bcl2l1_outgrowth_fold": 0.92,
        "obs_assembled_cassette_chandler_loop_sc5b9_fold": 1.25,
        "obs_assembled_cassette_chandler_loop_platelet_retention_pct": 86.0,
        "obs_hypoxic_72h_five_transgene_joint_above_threshold_fraction": 0.95,
        "obs_hypoxic_72h_five_transgene_joint_above_threshold_se": 0.01,
        "obs_apoptotic_effero_clearance_retention_pct_of_wt": 92.0,
        "obs_nutlin3a_p21_mdm2_fold_induction": 8.4,
        "obs_vascular_pericyte_ng2_pdgfrb_coverage_pct": 78.0,
        "obs_assembled_cluster_slc18a1_enterochromaffin_pct": 0.3,
        "obs_assembled_cluster_ins_gcg_polyhormonal_pct": 0.8,
        "obs_assembled_cluster_ki67_progenitor_pct": 0.1,
        "obs_post_stress_mafa_nkx61_beta_identity_retention_pct": 91.0,
    }


def _make_fully_governed_cd47_waiver_fixture(
    cd47_hour0: float = 185000.0,
    cd47_se: float = 1000.0,
    extra_obs: Optional[Dict[str, Any]] = None,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    obs = _baseline_passing_stage0_observations()
    scope_key = (
        f"{obs['product_variant_id']}::{obs['mcb_clone_id']}::{obs['batch_id']}::{obs['current_lot_id']}"
    )
    obs.update({
        "obs_cd47_hour0_molecules": cd47_hour0,
        "obs_cd47_hour0_molecules_se": cd47_se,
        "cd47_playbook_200k_and_5pct_phago_waiver_approved": True,
        "cd47_waiver_approval_id": "WAIVER-QP-2026-0001",
        "cd47_waiver_bound_scope_key": scope_key,
        "cd47_waiver_independent_qp_approver_id": "QP-INDEPENDENT-07",
        "cd47_waiver_reason_code": "HOUR0_POST_THAW_RECOVERY_KINETICS_VERIFIED_AT_72H",
        "cd47_waiver_repeat_phagocytosis_assay": {
            "assay_run_id": "PHAGO-REPEAT-IND-RUN-002",
            "macrophage_species": "PRIMARY_HUMAN_MACROPHAGE",
            "donor_ids": ["HD-M1-101", "HD-M1-102", "HD-M1-103", "HD-M1-104"],
            "donor_phagocytosis_pcts": [2.8, 3.1, 3.4, 2.9],
        },
        "cd47_waiver_functional_screen": {
            "sirpa_fc_binding_mfi_ratio": 0.94,
            "sirpa_fc_binding_mfi_ratio_se": 0.02,
            "tsp1_gsis_si_retention_ratio": 0.93,
            "tsp1_gsis_si_retention_ratio_se": 0.02,
            "tsp1_hypoxic_viability_retention_ratio": 0.92,
            "tsp1_hypoxic_viability_retention_ratio_se": 0.02,
        },
    })
    if extra_obs:
        obs.update(extra_obs)
    digest = compute_waiver_record_sha256(obs)
    ledger = {
        "authorized_qp_approver_ids": ["QP-INDEPENDENT-07", "QP-INDEPENDENT-08"],
        "approved_waivers": [
            {
                "cd47_waiver_approval_id": "WAIVER-QP-2026-0001",
                "cd47_waiver_bound_scope_key": scope_key,
                "waiver_record_sha256": digest,
                "revoked": False,
            }
        ],
        "consumed_waiver_batch_bindings": {},
    }
    return obs, ledger


def _make_trusted_archive_attestation(obs: Dict[str, Any]) -> Dict[str, Any]:
    """Construct a matching external archive-provenance attestation for self-test / integration fixtures."""
    return {
        "archive_store_id": "QA-ARCHIVE-STORE-01",
        "archive_record_id": f"ARC-{obs.get('current_lot_id', 'UNKNOWN')}-001",
        "lot_id": obs.get("current_lot_id", ""),
        "observation_sha256": compute_observation_sha256(obs),
        "revoked": False,
    }


def run_self_tests(repo_root: Path = REPO_ROOT) -> Dict[str, Any]:
    wl_mod, wl_sha, wl_err = _load_frozen_wetlab_contract(repo_root)
    parity_ok, contract_sha, parity_errs = _verify_side_contract_parity(repo_root)
    results: List[Dict[str, Any]] = []

    def _rec(tid: str, ok: bool, detail: str) -> None:
        results.append({"test_id": tid, "passed": bool(ok), "detail": detail})

    def _eval_auth(obs_in: Dict[str, Any], *, trusted_waiver_ledger: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
        return evaluate_gate51_cd47_phagocytosis_waiver(
            obs_in,
            trusted_waiver_ledger=trusted_waiver_ledger,
            evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB",
            trusted_archive_attestation=_make_trusted_archive_attestation(obs_in),
            repo_root=repo_root,
        )

    # T01: Frozen wetlab_contract.py SHA-256 intact (Zero-LIMS-Touch)
    _rec("T01_frozen_wetlab_contract_sha256_intact", wl_err is None and wl_sha == FROZEN_WETLAB_CONTRACT_SHA256, wl_sha)

    # T02: Side-contract JSON <-> Python constant parity verified (LOW-01)
    _rec("T02_side_contract_json_python_parity", parity_ok, "OK" if parity_ok else ";".join(parity_errs))

    # T03: Live proof of IIP-0077 defect — 10.0% phagocytosis bare boolean bypasses frozen wetlab_contract.py
    obs_phago_exploit = _baseline_passing_stage0_observations()
    obs_phago_exploit.update({
        "obs_phagocytosis_index_pct": 10.0,
        "obs_phagocytosis_index_se": 0.05,
        "cd47_playbook_200k_and_5pct_phago_waiver_approved": True,
    })
    legacy_payload = {k: copy.deepcopy(v) for k, v in obs_phago_exploit.items() if k not in GATE51_COMPANION_ONLY_KEYS}
    legacy_exploit = wl_mod.evaluate_stage0_decision_tree(legacy_payload) if wl_mod else {}
    legacy_tier_exploit = legacy_exploit.get("resolved_architecture_assignments", {}).get("lot_release_readiness_tier")
    _rec(
        "T03_reproduce_legacy_10pct_phagocytosis_bare_boolean_bypass",
        legacy_tier_exploit == LEGACY_READY_TIER,
        f"legacy_tier={legacy_tier_exploit}",
    )

    # T04: GATE-51 blocks 10.0% phagocytosis even with waiver=True AND full governance attached
    obs_phago_gov, ledger_phago = _make_fully_governed_cd47_waiver_fixture(
        extra_obs={"obs_phagocytosis_index_pct": 10.0, "obs_phagocytosis_index_se": 0.05}
    )
    r_t04 = _eval_auth(obs_phago_gov, trusted_waiver_ledger=ledger_phago)
    _rec(
        "T04_gate51_blocks_10pct_phagocytosis_nonwaivable",
        (not r_t04["passed"]) and any("PHAGOCYTOSIS_NONWAIVABLE_ABOVE_5PCT" in h for h in r_t04["hold_reasons"]),
        r_t04["verdict"],
    )

    # T05: GATE-51 closes line-4107 perverse asymmetry (5.01% mean OR 4.8% +/- 0.5% upper95 > 5.0% BOTH held)
    obs_501 = _baseline_passing_stage0_observations()
    obs_501.update({"obs_phagocytosis_index_pct": 5.01, "obs_phagocytosis_index_se": 0.01, "cd47_playbook_200k_and_5pct_phago_waiver_approved": True})
    r_501 = _eval_auth(obs_501)
    obs_48 = _baseline_passing_stage0_observations()
    obs_48.update({"obs_phagocytosis_index_pct": 4.8, "obs_phagocytosis_index_se": 0.5, "cd47_playbook_200k_and_5pct_phago_waiver_approved": True})
    r_48 = _eval_auth(obs_48)
    _rec(
        "T05_gate51_eliminates_perverse_phagocytosis_asymmetry",
        (not r_501["passed"]) and (not r_48["passed"])
        and any("PHAGOCYTOSIS_NONWAIVABLE_ABOVE_5PCT" in h for h in r_501["hold_reasons"])
        and any("PHAGOCYTOSIS_NONWAIVABLE_ABOVE_5PCT" in h for h in r_48["hold_reasons"]),
        f"5.01%={r_501['verdict']} | 4.8+/-0.5%={r_48['verdict']}",
    )

    # T06: GATE-51 blocks C3b-opsonized phagocytosis upper95 > 5.0%
    obs_c3b = _baseline_passing_stage0_observations()
    obs_c3b.update({"obs_complement_c3b_opsonized_phagocytosis_pct": 4.7, "obs_complement_c3b_opsonized_phagocytosis_se": 0.4})
    r_c3b = _eval_auth(obs_c3b)
    _rec(
        "T06_gate51_blocks_c3b_phagocytosis_upper95_above_5pct",
        (not r_c3b["passed"]) and any("C3B_PHAGOCYTOSIS_NONWAIVABLE_ABOVE_5PCT" in h for h in r_c3b["hold_reasons"]),
        r_c3b["verdict"],
    )

    # T07 (R2-LATE-01): Default/unattested calls fail closed; explicit archive attestation required for clinical pass
    obs_clean_t07 = _baseline_passing_stage0_observations()
    r_default = evaluate_gate51_cd47_phagocytosis_waiver(obs_clean_t07, repo_root=repo_root)
    r_no_arc = evaluate_gate51_cd47_phagocytosis_waiver(
        obs_clean_t07, evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB", repo_root=repo_root
    )
    r_clean = _eval_auth(obs_clean_t07)
    _rec(
        "T07_clean_lot_requires_explicit_tier_and_archive_attestation",
        (not r_default["passed"])
        and r_default["release_authorizing"] is False
        and r_default["verdict"] == "HOLD_DEC159_MISSING_EVIDENCE_TIER"
        and (not r_no_arc["passed"])
        and r_no_arc["release_authorizing"] is False
        and "HOLD_DEC159_UNVERIFIED_ARCHIVE_PROVENANCE_MISSING" in r_no_arc["hold_reasons"]
        and r_clean["passed"]
        and r_clean["pass"] is True
        and r_clean["component_qualification_passed"] is True
        and r_clean["verdict"] == "PASS_GATE51_NO_WAIVER_REQUIRED"
        and r_clean["release_authorizing"] is True
        and r_clean["evidence_tier"] == "AUTHENTICATED_ARCHIVED_WETLAB"
        and r_clean["lot_id"] == "DEVLOT-G51-001"
        and len(r_clean["observation_sha256"]) == 64,
        f"default={r_default['verdict']}|no_arc={r_no_arc['verdict']}|auth={r_clean['verdict']}",
    )

    # T08: Synthetic self-test and unverified tiers never claim release_authorizing=True
    r_syn = evaluate_gate51_cd47_phagocytosis_waiver(
        _baseline_passing_stage0_observations(), evidence_tier="SYNTHETIC_SELF_TEST", repo_root=repo_root
    )
    r_unv = evaluate_gate51_cd47_phagocytosis_waiver(
        _baseline_passing_stage0_observations(), evidence_tier=UNVERIFIED_EVIDENCE_TIER, repo_root=repo_root
    )
    _rec(
        "T08_synthetic_and_unverified_tiers_never_release_authorizing",
        r_syn["passed"]
        and r_syn["release_authorizing"] is False
        and r_syn["authority_scope"] == "SYNTHETIC_SELF_TEST"
        and (not r_unv["passed"])
        and r_unv["release_authorizing"] is False
        and r_unv["verdict"] == "HOLD_DEC159_UNAUTHENTICATED_EVIDENCE_TIER",
        f"syn={r_syn['authority_scope']}|unv={r_unv['verdict']}",
    )

    # T09: Bare resting CD47 soft-cliff waiver (185k AND 55k) bypasses frozen contract but is BLOCKED by GATE-51
    for tag, cd47_val in (("T09a_bare_cd47_185k_blocked", 185000.0), ("T09b_bare_cd47_55k_blocked", 55000.0)):
        obs_bare = _baseline_passing_stage0_observations()
        obs_bare.update({
            "obs_cd47_hour0_molecules": cd47_val,
            "obs_cd47_hour0_molecules_se": 100.0,
            "cd47_playbook_200k_and_5pct_phago_waiver_approved": True,
        })
        r_b = _eval_auth(obs_bare)
        _rec(
            tag,
            r_b["legacy_contract_lot_release_readiness_tier"] == LEGACY_READY_TIER
            and (not r_b["passed"])
            and len(r_b["hold_reasons"]) >= 5,
            f"legacy={r_b['legacy_contract_lot_release_readiness_tier']} | gate51_holds={len(r_b['hold_reasons'])}",
        )

    # T10: Fully governed resting CD47 soft-cliff waiver (185k) with trusted external ledger PASSES GATE-51
    obs_gov, ledger_gov = _make_fully_governed_cd47_waiver_fixture(185000.0, 1000.0)
    r_gov = _eval_auth(obs_gov, trusted_waiver_ledger=ledger_gov)
    _rec(
        "T10_fully_governed_cd47_waiver_with_ledger_passes",
        r_gov["passed"] and r_gov["verdict"] == "PASS_GATE51_GOVERNED_CD47_SOFT_CLIFF_WAIVER" and r_gov["release_authorizing"] is True,
        r_gov["verdict"],
    )

    # T11: CRITICAL-01 — Post-QP primary measurement tampering (195k -> 52k CD47) BLOCKED via waiver_record_sha256
    obs_p195, ledger_p195 = _make_fully_governed_cd47_waiver_fixture(195000.0, 5000.0)
    obs_p195["obs_cd47_hour0_molecules"] = 52000.0
    obs_p195["obs_cd47_hour0_molecules_se"] = 100.0
    obs_p195["obs_phagocytosis_index_pct"] = 4.9
    obs_p195["obs_phagocytosis_index_se"] = 0.05
    r_p195 = _eval_auth(obs_p195, trusted_waiver_ledger=ledger_p195)
    _rec(
        "T11_post_qp_primary_measurement_tampering_blocked",
        (not r_p195["passed"]) and "HOLD_DEC159_WAIVER_RECORD_SHA256_MISMATCH_WITH_TRUSTED_LEDGER" in r_p195["hold_reasons"],
        r_p195["verdict"],
    )

    # T12: Clinical release without external trusted_waiver_ledger FAILS CLOSED
    r_no_ledger = _eval_auth(obs_gov, trusted_waiver_ledger=None)
    _rec(
        "T12_clinical_waiver_without_external_ledger_blocked",
        (not r_no_ledger["passed"]) and "HOLD_DEC159_UNVERIFIED_EXTERNAL_WAIVER_LEDGER_MISSING" in r_no_ledger["hold_reasons"],
        r_no_ledger["verdict"],
    )

    # T13: CRITICAL-03 — All 4 external ledger bypasses BLOCKED (omitted QP roster, non-bool revoked, case-variant approval_id, non-dict entry)
    obs_l1, led_no_roster = _make_fully_governed_cd47_waiver_fixture()
    led_no_roster.pop("authorized_qp_approver_ids")
    r_l1 = _eval_auth(obs_l1, trusted_waiver_ledger=led_no_roster)

    obs_l2, led_str_rev = _make_fully_governed_cd47_waiver_fixture()
    led_str_rev["approved_waivers"][0]["revoked"] = "true"
    r_l2 = _eval_auth(obs_l2, trusted_waiver_ledger=led_str_rev)

    obs_l3, led_case_cons = _make_fully_governed_cd47_waiver_fixture()
    led_case_cons["consumed_waiver_batch_bindings"]["waiver_qp_2026_0001"] = "OTHER::SCOPE::KEY::000"
    r_l3 = _eval_auth(obs_l3, trusted_waiver_ledger=led_case_cons)

    obs_l4, led_bad_item = _make_fully_governed_cd47_waiver_fixture()
    led_bad_item["approved_waivers"].append("NOT_A_DICT")
    r_l4 = _eval_auth(obs_l4, trusted_waiver_ledger=led_bad_item)
    _rec(
        "T13_all_four_external_ledger_bypasses_blocked",
        (not r_l1["passed"]) and "HOLD_DEC159_EXTERNAL_LEDGER_QP_ROSTER_MISSING_OR_MALFORMED" in r_l1["hold_reasons"]
        and (not r_l2["passed"]) and any("REVOKED_FIELD_INVALID" in h for h in r_l2["hold_reasons"])
        and (not r_l3["passed"]) and "HOLD_DEC159_WAIVER_APPROVAL_ALREADY_CONSUMED_BY_DIFFERENT_BATCH" in r_l3["hold_reasons"]
        and (not r_l4["passed"]) and any("LEDGER_ENTRY_MALFORMED" in h for h in r_l4["hold_reasons"]),
        f"no_roster={r_l1['verdict']}|str_rev={r_l2['verdict']}|case_cons={r_l3['verdict']}|bad_entry={r_l4['verdict']}",
    )

    # T14: Self-approval (exact AND case/separator variant) & missing submitter_id BLOCKED
    obs_self, _ = _make_fully_governed_cd47_waiver_fixture()
    obs_self["cd47_waiver_independent_qp_approver_id"] = "lab_op-submitter 01"
    r_self = _eval_auth(obs_self, trusted_waiver_ledger=ledger_gov)
    obs_nosub, _ = _make_fully_governed_cd47_waiver_fixture()
    obs_nosub.pop("submitter_id")
    r_nosub = _eval_auth(obs_nosub, trusted_waiver_ledger=ledger_gov)
    _rec(
        "T14_self_approval_and_missing_submitter_blocked",
        (not r_self["passed"]) and "HOLD_DEC159_SELF_APPROVAL_OR_COLLIDING_IDENTITY_FORBIDDEN" in r_self["hold_reasons"]
        and (not r_nosub["passed"]) and "HOLD_DEC159_SUBMITTER_ID_MISSING_OR_INVALID" in r_nosub["hold_reasons"],
        f"self={r_self['verdict']}|nosub={r_nosub['verdict']}",
    )

    # T15: Non-allowlisted free-text reason code & cross-batch replay & revoked waiver BLOCKED
    obs_badrc, _ = _make_fully_governed_cd47_waiver_fixture()
    obs_badrc["cd47_waiver_reason_code"] = "LOOKS_FINE_TO_ME"
    r_badrc = _eval_auth(obs_badrc, trusted_waiver_ledger=ledger_gov)
    obs_replay, ledger_replay = _make_fully_governed_cd47_waiver_fixture()
    obs_replay["batch_id"] = "BATCH-G51-2026-999"
    r_replay = _eval_auth(obs_replay, trusted_waiver_ledger=ledger_replay)
    obs_rev, ledger_rev = _make_fully_governed_cd47_waiver_fixture()
    ledger_rev["approved_waivers"][0]["revoked"] = True
    r_rev = _eval_auth(obs_rev, trusted_waiver_ledger=ledger_rev)
    _rec(
        "T15_bad_reason_cross_batch_replay_and_revoked_blocked",
        (not r_badrc["passed"]) and "HOLD_DEC159_WAIVER_REASON_CODE_NOT_ALLOWLISTED" in r_badrc["hold_reasons"]
        and (not r_replay["passed"]) and "HOLD_DEC159_WAIVER_BOUND_SCOPE_KEY_MISMATCH" in r_replay["hold_reasons"]
        and (not r_rev["passed"]) and any("WAIVER_APPROVAL_REVOKED" in h for h in r_rev["hold_reasons"]),
        f"rc={r_badrc['verdict']}|replay={r_replay['verdict']}|rev={r_rev['verdict']}",
    )

    # T16: Repeat phagocytosis: same run ID, Student-t u95 > 5%, zero-variance [5,5,5,5] & constant decimal triplets [0.3,0.3,0.3]/[1.4,1.4,1.4] (R2-LATE-05), non-human species ALL BLOCKED
    obs_samerun, ledger_sr = _make_fully_governed_cd47_waiver_fixture()
    obs_samerun["cd47_waiver_repeat_phagocytosis_assay"]["assay_run_id"] = obs_samerun["primary_phagocytosis_assay_run_id"]
    ledger_sr["approved_waivers"][0]["waiver_record_sha256"] = compute_waiver_record_sha256(obs_samerun)
    r_sr = _eval_auth(obs_samerun, trusted_waiver_ledger=ledger_sr)

    obs_u95, ledger_u95 = _make_fully_governed_cd47_waiver_fixture()
    obs_u95["cd47_waiver_repeat_phagocytosis_assay"]["donor_phagocytosis_pcts"] = [4.9, 4.8, 3.2, 4.9]
    ledger_u95["approved_waivers"][0]["waiver_record_sha256"] = compute_waiver_record_sha256(obs_u95)
    r_u95 = _eval_auth(obs_u95, trusted_waiver_ledger=ledger_u95)

    obs_zvar, ledger_zvar = _make_fully_governed_cd47_waiver_fixture()
    obs_zvar["cd47_waiver_repeat_phagocytosis_assay"]["donor_phagocytosis_pcts"] = [5.0, 5.0, 5.0, 5.0]
    ledger_zvar["approved_waivers"][0]["waiver_record_sha256"] = compute_waiver_record_sha256(obs_zvar)
    r_zvar = _eval_auth(obs_zvar, trusted_waiver_ledger=ledger_zvar)

    obs_zvar_dec, ledger_zvar_dec = _make_fully_governed_cd47_waiver_fixture()
    obs_zvar_dec["cd47_waiver_repeat_phagocytosis_assay"]["donor_ids"] = ["HD-M1-101", "HD-M1-102", "HD-M1-103"]
    obs_zvar_dec["cd47_waiver_repeat_phagocytosis_assay"]["donor_phagocytosis_pcts"] = [0.3, 0.3, 0.3]
    ledger_zvar_dec["approved_waivers"][0]["waiver_record_sha256"] = compute_waiver_record_sha256(obs_zvar_dec)
    r_zvar_dec = _eval_auth(obs_zvar_dec, trusted_waiver_ledger=ledger_zvar_dec)

    obs_zvar_14, ledger_zvar_14 = _make_fully_governed_cd47_waiver_fixture()
    obs_zvar_14["cd47_waiver_repeat_phagocytosis_assay"]["donor_ids"] = ["HD-M1-101", "HD-M1-102", "HD-M1-103"]
    obs_zvar_14["cd47_waiver_repeat_phagocytosis_assay"]["donor_phagocytosis_pcts"] = [1.4, 1.4, 1.4]
    ledger_zvar_14["approved_waivers"][0]["waiver_record_sha256"] = compute_waiver_record_sha256(obs_zvar_14)
    r_zvar_14 = _eval_auth(obs_zvar_14, trusted_waiver_ledger=ledger_zvar_14)

    obs_murine, ledger_murine = _make_fully_governed_cd47_waiver_fixture()
    obs_murine["cd47_waiver_repeat_phagocytosis_assay"]["macrophage_species"] = "MURINE_BMDM"
    ledger_murine["approved_waivers"][0]["waiver_record_sha256"] = compute_waiver_record_sha256(obs_murine)
    r_mur = _eval_auth(obs_murine, trusted_waiver_ledger=ledger_murine)
    _rec(
        "T16_repeat_phago_same_run_u95_zero_var_and_nonhuman_blocked",
        (not r_sr["passed"]) and "HOLD_DEC159_REPEAT_PHAGOCYTOSIS_NOT_INDEPENDENT_RUN" in r_sr["hold_reasons"]
        and (not r_u95["passed"]) and any("REPEAT_PHAGOCYTOSIS_UPPER95_ABOVE_5PCT" in h for h in r_u95["hold_reasons"])
        and (not r_zvar["passed"]) and any("REPEAT_PHAGOCYTOSIS_ZERO_INTERDONOR_VARIANCE" in h for h in r_zvar["hold_reasons"])
        and (not r_zvar_dec["passed"]) and any("REPEAT_PHAGOCYTOSIS_ZERO_INTERDONOR_VARIANCE" in h for h in r_zvar_dec["hold_reasons"])
        and (not r_zvar_14["passed"]) and any("REPEAT_PHAGOCYTOSIS_ZERO_INTERDONOR_VARIANCE" in h for h in r_zvar_14["hold_reasons"])
        and (not r_mur["passed"]) and "HOLD_DEC159_REPEAT_PHAGOCYTOSIS_NONHUMAN_OR_UNSPECIFIED_SPECIES" in r_mur["hold_reasons"],
        f"sr={r_sr['verdict']}|u95={r_u95['verdict']}|zvar={r_zvar['verdict']}|zvar03={r_zvar_dec['verdict']}|zvar14={r_zvar_14['verdict']}|mur={r_mur['verdict']}",
    )

    # T17: Functional screen: failing TSP-1 AND zero SE (0.0) attack (MEDIUM-03) BLOCKED
    obs_tsp1, ledger_tsp1 = _make_fully_governed_cd47_waiver_fixture()
    obs_tsp1["cd47_waiver_functional_screen"]["tsp1_gsis_si_retention_ratio"] = 0.80
    ledger_tsp1["approved_waivers"][0]["waiver_record_sha256"] = compute_waiver_record_sha256(obs_tsp1)
    r_tsp1 = _eval_auth(obs_tsp1, trusted_waiver_ledger=ledger_tsp1)

    obs_zse, ledger_zse = _make_fully_governed_cd47_waiver_fixture()
    obs_zse["cd47_waiver_functional_screen"]["sirpa_fc_binding_mfi_ratio"] = 0.85
    obs_zse["cd47_waiver_functional_screen"]["sirpa_fc_binding_mfi_ratio_se"] = 0.0
    ledger_zse["approved_waivers"][0]["waiver_record_sha256"] = compute_waiver_record_sha256(obs_zse)
    r_zse = _eval_auth(obs_zse, trusted_waiver_ledger=ledger_zse)
    _rec(
        "T17_functional_screen_tsp1_fail_and_zero_se_blocked",
        (not r_tsp1["passed"]) and any("FUNCTIONAL_SCREEN_BELOW_FLOOR:tsp1_gsis_si_retention_ratio" in h for h in r_tsp1["hold_reasons"])
        and (not r_zse["passed"]) and any("EXPLICIT_SE_BELOW_MINIMUM:sirpa_fc_binding_mfi_ratio_se" in h for h in r_zse["hold_reasons"]),
        f"tsp1={r_tsp1['verdict']}|zse={r_zse['verdict']}",
    )

    # T18: MEDIUM-04 — Punctuation-only run, donor, and approval IDs BLOCKED
    obs_punct, ledger_punct = _make_fully_governed_cd47_waiver_fixture()
    obs_punct["primary_phagocytosis_assay_run_id"] = "---"
    obs_punct["cd47_waiver_approval_id"] = "------"
    obs_punct["cd47_waiver_repeat_phagocytosis_assay"]["donor_ids"] = ["---", "D1", "D2", "D3"]
    ledger_punct["approved_waivers"][0]["cd47_waiver_approval_id"] = "------"
    ledger_punct["approved_waivers"][0]["waiver_record_sha256"] = compute_waiver_record_sha256(obs_punct)
    r_punct = _eval_auth(obs_punct, trusted_waiver_ledger=ledger_punct)
    _rec(
        "T18_punctuation_only_identifiers_blocked",
        (not r_punct["passed"])
        and "HOLD_DEC159_WAIVER_APPROVAL_ID_MISSING_OR_INVALID" in r_punct["hold_reasons"]
        and "HOLD_DEC159_PRIMARY_PHAGOCYTOSIS_RUN_ID_MISSING_OR_INVALID" in r_punct["hold_reasons"]
        and any("DONOR_ID_INVALID" in h for h in r_punct["hold_reasons"]),
        ",".join(r_punct["hold_reasons"][:3]),
    )

    # T19: Spurious boilerplate waiver_approved=True on passing lot (>= 200k CD47) BLOCKED
    obs_spur = _baseline_passing_stage0_observations()
    obs_spur["cd47_playbook_200k_and_5pct_phago_waiver_approved"] = True
    r_spur = _eval_auth(obs_spur)
    _rec(
        "T19_spurious_waiver_on_passing_lot_blocked",
        (not r_spur["passed"]) and "HOLD_DEC159_SPURIOUS_WAIVER_FLAG_OUTSIDE_CD47_SOFT_CLIFF" in r_spur["hold_reasons"],
        r_spur["verdict"],
    )

    # T20: HIGH-03 — Bool coercion AND NaN/Inf inside primary AND companion waiver dicts return fail-closed dict (zero crash)
    obs_bool = _baseline_passing_stage0_observations()
    obs_bool["obs_phagocytosis_index_pct"] = True
    r_bool = _eval_auth(obs_bool)
    obs_nan_rep, led_nan_rep = _make_fully_governed_cd47_waiver_fixture()
    obs_nan_rep["cd47_waiver_repeat_phagocytosis_assay"]["donor_phagocytosis_pcts"] = [float("nan"), 3.1, 3.4, 2.9]
    r_nan_rep = evaluate_gate51_cd47_phagocytosis_waiver(
        obs_nan_rep, trusted_waiver_ledger=led_nan_rep, evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB", repo_root=repo_root
    )
    obs_inf_fn, led_inf_fn = _make_fully_governed_cd47_waiver_fixture()
    obs_inf_fn["cd47_waiver_functional_screen"]["sirpa_fc_binding_mfi_ratio"] = float("inf")
    r_inf_fn = evaluate_gate51_cd47_phagocytosis_waiver(
        obs_inf_fn, trusted_waiver_ledger=led_inf_fn, evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB", repo_root=repo_root
    )
    _rec(
        "T20_bool_and_companion_nan_inf_fail_closed_without_crash",
        (not r_bool["passed"]) and (not r_nan_rep["passed"]) and r_nan_rep["exit_code"] == 2
        and (not r_inf_fn["passed"]) and r_inf_fn["exit_code"] == 2
        and "HOLD_DEC159_NONFINITE_OR_NONJSON_OBSERVATIONS" in r_nan_rep["verdict"],
        f"bool={r_bool['verdict']}|nan_rep={r_nan_rep['verdict']}|inf_fn={r_inf_fn['verdict']}",
    )

    # T21: Mandatory DEC-061 hypoxic retention failure & <50k CD47 hard floor & rogue QP BLOCKED
    obs_hyp, ledger_hyp = _make_fully_governed_cd47_waiver_fixture(
        extra_obs={"obs_hypoxic_72h_cd47_retention_molecules": 175000.0}
    )
    r_hyp = _eval_auth(obs_hyp, trusted_waiver_ledger=ledger_hyp)
    obs_low, ledger_low = _make_fully_governed_cd47_waiver_fixture(49000.0, 500.0)
    r_low = _eval_auth(obs_low, trusted_waiver_ledger=ledger_low)
    obs_qp, ledger_qp = _make_fully_governed_cd47_waiver_fixture()
    obs_qp["cd47_waiver_independent_qp_approver_id"] = "QP-ROGUE-99"
    ledger_qp["approved_waivers"][0]["waiver_record_sha256"] = compute_waiver_record_sha256(obs_qp)
    r_qp = _eval_auth(obs_qp, trusted_waiver_ledger=ledger_qp)
    _rec(
        "T21_hypoxic_failure_50k_floor_and_rogue_qp_blocked",
        (not r_hyp["passed"]) and any("MANDATORY_HYPOXIC_OR_P10_FLOOR_FAILED:obs_hypoxic_72h_cd47_retention_molecules" in h for h in r_hyp["hold_reasons"])
        and (not r_low["passed"]) and any("CD47_BELOW_50K_HARD_FLOOR" in h for h in r_low["hold_reasons"])
        and (not r_qp["passed"]) and "HOLD_DEC159_QP_APPROVER_NOT_IN_TRUSTED_ROSTER" in r_qp["hold_reasons"],
        f"hyp={r_hyp['verdict']}|low={r_low['verdict']}|qp={r_qp['verdict']}",
    )

    # T22: HIGH-01 — DX-S verified lot detected via exact S3_Locus1_Constitutive_Split_Fallback_DX_S key
    dxs_fields = {
        "obs_cd47_hour0_molecules": 185000.0,
        "obs_cd47_hour0_molecules_se": 1000.0,
        "obs_dxs_screened_cell_count": 1.0e9,
        "obs_dxs_clonogenic_fraction": 0.50,
        "obs_dxs_spike_in_detection_efficiency": 0.80,
        "obs_dxs_locus4_joint_retention_fraction": 0.99999,
        "obs_dxs_locus4_joint_retention_se": 1.0e-6,
        "obs_dxs_cd47low_icasp9low_fraction": 0.0,
        "obs_dxs_cd47low_icasp9low_se": 1.0e-10,
        "obs_dxs_ap1903_cd47high_escape_fraction": 0.0,
        "obs_dxs_ap1903_cd47high_escape_se": 1.0e-10,
    }
    obs_dxs_t = _baseline_passing_stage0_observations()
    obs_dxs_t.update(dxs_fields)
    obs_dxs_t["cd47_playbook_200k_and_5pct_phago_waiver_approved"] = True
    r_dxs_t = _eval_auth(obs_dxs_t)

    obs_dxs_f = _baseline_passing_stage0_observations()
    obs_dxs_f.update(dxs_fields)
    r_dxs_f = _eval_auth(obs_dxs_f)
    _rec(
        "T22_dxs_verified_detected_blocks_spurious_waiver_and_avoids_false_unwaived_hold",
        r_dxs_t["derived_metrics"].get("dxs_verified") is True
        and "HOLD_DEC159_SPURIOUS_WAIVER_FLAG_UNDER_VERIFIED_DXS_PATH" in r_dxs_t["hold_reasons"]
        and r_dxs_f["derived_metrics"].get("dxs_verified") is True
        and "HOLD_DEC159_RESTING_CD47_SOFT_CLIFF_UNWAIVED" not in r_dxs_f["hold_reasons"],
        f"dxs_true={r_dxs_t['hold_reasons']}|dxs_false={r_dxs_f['hold_reasons']}",
    )

    # T23: HIGH-02 — obs_stage0_independent_lot_replicates_n = 6 uses Student-t (2.015048), eliminating 201,800 +/- 1,000 deadlock
    obs_n6, ledger_n6 = _make_fully_governed_cd47_waiver_fixture(
        201800.0,
        1000.0,
        extra_obs={
            "obs_stage0_independent_lot_replicates_n": 6,
            "obs_chronic_capsule_thickness_um": 7.0,
        },
    )
    r_n6 = _eval_auth(obs_n6, trusted_waiver_ledger=ledger_n6)
    _rec(
        "T23_replicates_n6_student_t_multiplier_eliminates_soft_cliff_deadlock",
        r_n6["passed"]
        and r_n6["verdict"] == "PASS_GATE51_GOVERNED_CD47_SOFT_CLIFF_WAIVER"
        and abs(r_n6["derived_metrics"]["crit_95_mult"] - 2.015048) < 1e-5
        and r_n6["derived_metrics"]["cd47_soft_cliff_active"] is True,
        f"verdict={r_n6['verdict']}|crit={r_n6['derived_metrics'].get('crit_95_mult')}|l95={r_n6['derived_metrics'].get('obs_cd47_hour0_lower95_molecules')}",
    )

    # T24: MEDIUM-01 — obs_hypoxic_15mmhg_f_isr_translation_ratio = 1.05 (<= 2.0 per frozen contract) clears GATE-51
    obs_fisr, ledger_fisr = _make_fully_governed_cd47_waiver_fixture(
        185000.0, 1000.0, extra_obs={"obs_hypoxic_15mmhg_f_isr_translation_ratio": 1.05}
    )
    r_fisr = _eval_auth(obs_fisr, trusted_waiver_ledger=ledger_fisr)
    _rec(
        "T24_f_isr_ratio_1p05_accepted_within_frozen_2p0_bound",
        r_fisr["passed"] and r_fisr["verdict"] == "PASS_GATE51_GOVERNED_CD47_SOFT_CLIFF_WAIVER",
        r_fisr["verdict"],
    )

    # T25: MEDIUM-02 — Valid Design-A v0.8.0 canonical bridge passes; forged Wave-6+ bridge & non-exec Wave-6+ ID fail closed
    obs_bridge_ok = _baseline_passing_stage0_observations()
    obs_bridge_ok["canonical_arm_product_id"] = "ISLET1_DESIGN_A_V080_REF"
    r_br_ok = _eval_auth(obs_bridge_ok)

    obs_bridge_bad = _baseline_passing_stage0_observations()
    obs_bridge_bad["canonical_arm_product_id"] = "ISLET1_DESIGN_B_V090"
    r_br_bad = _eval_auth(obs_bridge_bad)

    obs_w6_direct = _baseline_passing_stage0_observations()
    obs_w6_direct["product_variant_id"] = "ISLET1_DESIGN_Y_V3"
    r_w6_dir = _eval_auth(obs_w6_direct)
    _rec(
        "T25_wave6_topology_bridge_design_a_ok_and_nonexec_wave6_held",
        r_br_ok["passed"] and r_br_ok["product_id"] == "ISLET1_DESIGN_A_V080_REF" and r_br_ok["frozen_contract_product_variant_id"] == "ISLET1_A4_ARM1B"
        and (not r_br_bad["passed"]) and any("INVALID_OR_NONEXECUTABLE_CANONICAL_ARM_BRIDGE" in h for h in r_br_bad["hold_reasons"])
        and (not r_w6_dir["passed"]) and any("FROZEN_CONTRACT_NOT_READY" in h for h in r_w6_dir["hold_reasons"]),
        f"ok_pid={r_br_ok['product_id']}|bad_br={r_br_bad['verdict']}|w6_dir={r_w6_dir['verdict']}",
    )

    # T26: LOW-02 — READY_WITH_RETAINED_PRIOR_S9_INVESTIGATION_HISTORY (zero HOLD_ components) passes GATE-51
    obs_s9 = _baseline_passing_stage0_observations()
    obs_s9.update({
        "prior_batch_sticky_s9_safety_stop": True,
        "reset_prior_safety_stop_after_investigation": True,
        "reset_prior_safety_stop_reason_code": "INSTRUMENT_CONTAMINATION_VERIFIED_NEGATIVE_RETEST",
        "reset_prior_safety_stop_repeat_batch_ids": ["BATCH-PRIOR-PASS-01", "BATCH-PRIOR-PASS-02"],
        "verified_ledger_passing_s9_batch_ids": ["BATCH-PRIOR-PASS-01", "BATCH-PRIOR-PASS-02"],
        "reset_prior_safety_stop_independent_qp_approver_id": "QP-INDEPENDENT-S9-01",
    })
    r_s9 = _eval_auth(obs_s9)
    _rec(
        "T26_retained_prior_s9_investigation_history_tier_accepted",
        r_s9["passed"]
        and r_s9["legacy_contract_lot_release_readiness_tier"] == "READY_WITH_RETAINED_PRIOR_S9_INVESTIGATION_HISTORY"
        and r_s9["verdict"] == "PASS_GATE51_NO_WAIVER_REQUIRED",
        f"legacy={r_s9['legacy_contract_lot_release_readiness_tier']}|verdict={r_s9['verdict']}",
    )

    # T27: S2-LOW-01 — Nullable obs_stage0_independent_lot_replicates_n (None / "UNAVAILABLE") matches frozen wetlab_contract.py:3482
    obs_rep_none = _baseline_passing_stage0_observations()
    obs_rep_none["obs_stage0_independent_lot_replicates_n"] = None
    r_rep_none = _eval_auth(obs_rep_none)
    obs_rep_unav = _baseline_passing_stage0_observations()
    obs_rep_unav["obs_stage0_independent_lot_replicates_n"] = "UNAVAILABLE"
    r_rep_unav = _eval_auth(obs_rep_unav)
    _rec(
        "T27_nullable_replicates_n_matches_frozen_contract",
        r_rep_none["passed"]
        and r_rep_unav["passed"]
        and r_rep_none["derived_metrics"]["crit_95_mult"] == Z_ONE_SIDED_95
        and r_rep_unav["derived_metrics"]["crit_95_mult"] == Z_ONE_SIDED_95,
        f"none={r_rep_none['verdict']}|unav={r_rep_unav['verdict']}",
    )

    all_passed = all(r["passed"] for r in results)
    payload = {
        "schema_version": "iip0077_cd47_phagocytosis_waiver_governance_verification_v0.9.1",
        "iip_id": "IIP-0077",
        "decision_id": "DEC-159",
        "gate_id": "GATE-51",
        "authority_scope": "SYNTHETIC_SELF_TEST",
        "release_authorizing": False,
        "live_odds_delta_pp": 0.0,
        "frozen_wetlab_contract_sha256": wl_sha,
        "side_contract_path": CONTRACT_REL,
        "side_contract_sha256": contract_sha,
        "self_tests_total": len(results),
        "self_tests_passed": sum(1 for r in results if r["passed"]),
        "all_self_tests_passed": all_passed,
        "self_tests": results,
    }
    payload["receipt_sha256"] = _sha256_bytes(_canonical_json(payload).encode("utf-8"))
    return payload


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="GATE-51 (IIP-0077 / DEC-159) CD47 Waiver & Non-Waivable Phagocytosis Gate")
    parser.add_argument("--self-test", action="store_true", help="Run all deterministic self-tests")
    parser.add_argument("--check", action="store_true", help="Run all deterministic self-tests and verify byte-exact pinned receipt parity")
    parser.add_argument("--write-receipt", action="store_true", help="Write pinned verification receipt JSON")
    parser.add_argument("--evaluate-lot", type=Path, help="Evaluate a Stage-0 lot observation JSON")
    parser.add_argument("--trusted-waiver-ledger", type=Path, help="External QA trusted waiver ledger JSON")
    parser.add_argument("--trusted-archive-attestation", type=Path, help="External archive provenance attestation JSON (required for clinical tiers)")
    parser.add_argument(
        "--evidence-tier",
        default=UNVERIFIED_EVIDENCE_TIER,
        choices=[UNVERIFIED_EVIDENCE_TIER, SYNTHETIC_EVIDENCE_TIER, "AUTHENTICATED_ARCHIVED_WETLAB", "ARCHIVE_AUTH_VERIFIED"],
    )
    args = parser.parse_args(argv)

    if args.evaluate_lot is not None:
        try:
            obs = _load_json_strict(args.evaluate_lot)
            ledger = _load_json_strict(args.trusted_waiver_ledger) if args.trusted_waiver_ledger is not None else None
            arc_att = _load_json_strict(args.trusted_archive_attestation) if args.trusted_archive_attestation is not None else None
        except Exception as exc:
            err_res = _early_hold_response(
                verdict="HOLD_DEC159_INVALID_JSON_INPUT",
                hold_reasons=[f"HOLD_DEC159_INVALID_JSON_INPUT:{exc}"],
                evidence_tier=args.evidence_tier,
            )
            print(json.dumps(err_res, indent=2, sort_keys=True, ensure_ascii=False))
            return 2
        res = evaluate_gate51_cd47_phagocytosis_waiver(
            obs,
            trusted_waiver_ledger=ledger,
            evidence_tier=args.evidence_tier,
            trusted_archive_attestation=arc_att,
        )
        print(json.dumps(res, indent=2, sort_keys=True, ensure_ascii=False))
        return int(res["exit_code"])

    receipt = run_self_tests()
    serialized = json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n"
    if args.write_receipt:
        DEFAULT_RECEIPT_PATH.parent.mkdir(parents=True, exist_ok=True)
        DEFAULT_RECEIPT_PATH.write_text(serialized, encoding="utf-8")

    ok = bool(receipt["all_self_tests_passed"])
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
                elif _canonical_json(pinned) != _canonical_json(receipt) or DEFAULT_RECEIPT_PATH.read_text(encoding="utf-8") != serialized:
                    ok = False
                    print("ERROR: Live GATE-51 receipt diverges from pinned receipt on disk!", file=sys.stderr)
            except Exception as exc:
                ok = False
                print(f"ERROR: Failed to parse pinned receipt: {exc}", file=sys.stderr)

    print(json.dumps({
        "gate_id": receipt["gate_id"],
        "decision_id": receipt["decision_id"],
        "all_self_tests_passed": ok,
        "self_tests_passed": receipt["self_tests_passed"],
        "self_tests_total": receipt["self_tests_total"],
        "receipt_sha256": receipt["receipt_sha256"],
    }, indent=2, sort_keys=True))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
