#!/usr/bin/env python3
"""
Standalone Zero-LIMS-Touch Diagnostic Verifier for IIP-0093 / DEC-176:
Gate 32 / Gate 45 Stressed-Debris and Insulin C19S Neoepitope Diagnostic Addendum.

Implements the scientifically corrected, two-step pre-screened, strictly non-adjudicating
diagnostic companion to GATE-32 (IIP-0050 / DEC-130) and GATE-45 (IIP-0068 / DEC-149):
  1. Preserves scripts/wetlab_contract.py, scripts/ingest_wetlab_results.py,
     scripts/verify_iip0050_islet_shield_coverage_and_debris_gate.py,
     scripts/verify_iip0068_gate32_parta_stratified_and_gate36_bridge.py, and
     data/protocols/iip0068_gate32_parta_stratified_and_gate36_bridge_side_contract_v0.9.0.json
     0-byte invariant (protecting verify_iip0069_open_track_fto.py SHA-256 pins and the
     sealed v2_round5_unified Gate 32 -> Gate 36 bridge).
  2. Step 1 (Zero-PBMC SPR/BLI): paired recombinant HLA-DQ8 + InsB12-20(C19S) (VEALYLVSG)
     and matched native Register-1 HLA-DQ8 + InsB12-20 (VEALYLVCG) using register-locked
     monomers (rejecting passive free-peptide loading that slides to Register 2).
  3. Step 2 (Single-batch SC-islet PRM/MRM LC-MS/MS): Srivastava-matched sub-lethal stress
     (2 h 1 ug/mL tunicamycin or 16 h 50 ng/mL cytokines; quarantining pro-apoptotic GY-032
     24-48 h and hypoxia-confounded Wang 2025 arms from primary C19S attribution), mandatory
     native InsB9-23 internal positive control, sub-lethal viability >= 85%, AND two distinct
     controls: (a) 16 h live-cell antioxidant pre-incubation (100 uM NAC/GSH/TUDCA, washed
     before harvest) proving intracellular ROS dependence and (b) ex-vivo lysis oxidation
     control (alkylation or heavy-isotope spike-in) ruling out bench-prep Cys->Ser artifact.
  4. Step 3A (Optional Part A DIAGNOSTIC_ONLY_GROUPS): strictly disjoint from GATE-45
     ON_TARGET_GROUPS and OFF_TARGET_GROUPS / clonal_offtarget_specificity_guard_groups so
     cross-blocking C19S is NEVER penalized as pan-MHC-II toxicity; rejects murine I-Ag7
     hybridomas (S5/9B9) as human HLA-DQ8 blockade proof and supports deferred human TCR
     cloning cleanly.
  5. Step 3B (Gated Part B paired stressed-debris diagnostic): requires all three paired
     stressed arms (vehicle, Islet-SHIELD, AND stressed pan-HLA-class-II ceiling), explicit
     APC priming state (requiring dedicated stressed_unstimulated_ifng_pg_ml when APCs are
     cytokine-primed), REM-06-grade flare/cytotoxicity/denominator-collapse guards, and
     HLA-DQ8-stratified Student-t reporting (requiring n >= 3 valid stressed donors per
     stratum before emitting CIs).

Universal Policy Firewall: adjudicating = False, trackb_atg_triggered = False,
live_odds_delta_pp = 0.0 across every evaluated state.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

ROOT = Path(__file__).resolve().parent.parent
SIDE_CONTRACT_PATH = (
    ROOT / "data" / "protocols" / "iip0093_gate32_stressed_debris_c19s_diagnostic_side_contract_v0.9.0.json"
)
DEFAULT_RECEIPT_PATH = (
    ROOT / "data" / "extracted" / "iip0093_gate32_stressed_debris_c19s_diagnostic_verification_v0.9.0.json"
)

CONTRIBUTION_ID = "IIP-0093"
DECISION_ID = "DEC-176"
FLOAT_EPS = 1e-9

DIAGNOSTIC_ONLY_GROUPS: Tuple[str, ...] = (
    "diagnostic_dq8_insb12_20_native_r1",
    "diagnostic_dq8_insb12_20_c19s",
)
GATE45_RESERVED_GROUPS = frozenset({
    "on_target_dq25_hip11",
    "on_target_dq8_insb923_r2",
    "on_target_dq8_insb923_r3",
    "nontarget_dq_cpep_or_insa",
    "hla_dr_islet_hip_or_drb4",
    "hla_dp_islet_proinsulin",
})

# Exact one-sided 95% (alpha = 0.05) Student-t critical values for df = 1..30
_STUDENT_T_95_ONE_SIDED: Dict[int, float] = {
    1: 6.313751514800932,
    2: 2.919985580355516,
    3: 2.3533634348018264,
    4: 2.131846786326649,
    5: 2.0150483733330233,
    6: 1.9431802805153022,
    7: 1.894578605090008,
    8: 1.8595480375309026,
    9: 1.8331129326562335,
    10: 1.8124611228116756,
    11: 1.7958848187040433,
    12: 1.7822875556493207,
    13: 1.7709333959868988,
    14: 1.761310135774891,
    15: 1.7530503556925726,
    16: 1.7458836762762997,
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


def _student_t_95_one_sided(df: int) -> float:
    if df <= 0:
        raise ValueError(f"Degrees of freedom must be positive, got {df}")
    if df in _STUDENT_T_95_ONE_SIDED:
        return _STUDENT_T_95_ONE_SIDED[df]
    z = 1.6448536269514722
    g1 = (z ** 3 + z) / 4.0
    g2 = (5.0 * z ** 5 + 16.0 * z ** 3 + 3.0 * z) / 96.0
    g3 = (3.0 * z ** 7 + 19.0 * z ** 5 + 17.0 * z ** 3 - 15.0 * z) / 384.0
    return z + g1 / df + g2 / (df ** 2) + g3 / (df ** 3)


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


def _is_nonempty_unpadded_str(val: Any) -> bool:
    return isinstance(val, str) and len(val) > 0 and val == val.strip()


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


def _canonical_json_sha256(obj: Any) -> str:
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode("utf-8")
    ).hexdigest()


def _student_t_summary(values: Sequence[float], min_n_for_ci: int = 3) -> Dict[str, Any]:
    n = len(values)
    if n == 0:
        return {"n": 0, "mean": None, "sd": None, "l95": None, "u95": None, "ci_computed": False}
    mean = sum(values) / n
    if n < min_n_for_ci:
        sd = math.sqrt(sum((x - mean) ** 2 for x in values) / (n - 1)) if n >= 2 else None
        return {
            "n": n,
            "mean": round(mean, 6),
            "sd": round(sd, 6) if sd is not None else None,
            "l95": None,
            "u95": None,
            "ci_computed": False,
        }
    sd = math.sqrt(sum((x - mean) ** 2 for x in values) / (n - 1))
    se = sd / math.sqrt(n)
    t_crit = _student_t_95_one_sided(n - 1)
    return {
        "n": n,
        "mean": round(mean, 6),
        "sd": round(sd, 6),
        "l95": round(mean - t_crit * se, 6),
        "u95": round(mean + t_crit * se, 6),
        "ci_computed": True,
    }


def verify_uniprot_p01308_c19s_coordinates(side_contract: Mapping[str, Any]) -> Dict[str, Any]:
    ins = side_contract["verified_primary_evidence"]["uniprot_human_insulin"]
    b_chain = str(ins["b_chain_sequence"])
    b_start = int(ins["b_chain_range_1based"][0])
    b9_23 = b_chain[8:23]
    b12_20 = b_chain[11:20]
    b13_21 = b_chain[12:21]
    b19_char = b_chain[18]
    b19_pos = b_start + 18
    b9_23_c19s = b9_23[:10] + "S" + b9_23[11:]
    b12_20_c19s = b12_20[:7] + "S" + b12_20[8:]
    b13_21_c19s = b13_21[:6] + "S" + b13_21[7:]

    checks = {
        "b_chain_len_30": len(b_chain) == 30,
        "b9_23_native_match": b9_23 == ins["insb9_23_native"] == "SHLVEALYLVCGERG",
        "b9_23_c19s_match": b9_23_c19s == ins["insb9_23_c19s"] == "SHLVEALYLVSGERG",
        "b12_20_native_r1_match": b12_20 == ins["insb12_20_native_r1"] == "VEALYLVCG",
        "b12_20_c19s_r1_match": b12_20_c19s == ins["insb12_20_c19s_r1"] == "VEALYLVSG",
        "b13_21_native_r2_match": b13_21 == ins["insb13_21_native_r2"] == "EALYLVCGE",
        "b13_21_c19s_r2_match": b13_21_c19s == ins["insb13_21_c19s_r2"] == "EALYLVSGE",
        "b19_residue_is_cys_at_p01308_43": b19_char == "C" and b19_pos == int(ins["b19_preproinsulin_pos_1based"]) == 43,
        "r1_c19s_at_p8_tcr_contact": b12_20_c19s[7] == "S" and b12_20_c19s[8] == "G",
        "r2_c19s_at_p7_mhc_pocket": b13_21_c19s[6] == "S" and b13_21_c19s[8] == "E",
    }
    return {
        "all_passed": all(checks.values()),
        "checks": checks,
    }


def verify_frozen_owning_gate_pins(side_contract: Mapping[str, Any], repo_root: Path = ROOT) -> Dict[str, Any]:
    pins = side_contract["scope_and_policy_firewall"]["frozen_files_preserved_zero_byte_sha256"]
    results: Dict[str, Dict[str, Any]] = {}
    all_ok = True
    for rel, expected in pins.items():
        fp = repo_root / rel
        if not fp.is_file():
            results[rel] = {"exists": False, "expected_sha256": expected, "actual_sha256": None, "matched": False}
            all_ok = False
        else:
            actual = _sha256_file(fp)
            matched = actual == expected
            results[rel] = {"exists": True, "expected_sha256": expected, "actual_sha256": actual, "matched": matched}
            if not matched:
                all_ok = False
    return {"all_matched": all_ok, "files": results}


def evaluate_step1_spr_register1_and_c19s(
    payload: Any,
    side_contract: Mapping[str, Any],
) -> Dict[str, Any]:
    req = side_contract["step1_spr_register1_and_c19s_requirements"]
    allowed_locks = set(req["allowed_pmhc_register_lock_modes"])
    forbidden_locks = set(req["forbidden_pmhc_register_lock_modes"])
    min_reps = int(req["min_replicates_n"])
    kd_bar = float(req["binding_ic50_or_kd_threshold_nm"])
    mandatory_seqs = req["mandatory_paired_analytes"]

    reasons: List[str] = []
    if not isinstance(payload, Mapping):
        return {
            "status": "HOLD_IIP0093_STEP1_INVALID_OR_MISSING_INPUT",
            "adjudicating": False,
            "trackb_atg_triggered": False,
            "reasons": ["step1_spr_register1_and_c19s must be a JSON object."],
            "construct_classifications": {},
        }

    constructs = payload.get("construct_screens")
    if not isinstance(constructs, list) or len(constructs) == 0:
        return {
            "status": "HOLD_IIP0093_STEP1_INVALID_OR_MISSING_INPUT",
            "adjudicating": False,
            "trackb_atg_triggered": False,
            "reasons": ["step1_spr_register1_and_c19s.construct_screens must be a non-empty list."],
            "construct_classifications": {},
        }

    classifications: Dict[str, Dict[str, Any]] = {}
    any_invalid = False
    any_cross_binds_c19s = False
    any_c19s_escape_or_r1_blindspot = False

    for idx, rec in enumerate(constructs):
        if not isinstance(rec, Mapping):
            any_invalid = True
            reasons.append(f"construct_screens[{idx}] must be an object.")
            continue
        cid = rec.get("construct_id")
        if not _is_nonempty_unpadded_str(cid):
            any_invalid = True
            reasons.append(f"construct_screens[{idx}].construct_id must be a non-empty unpadded string.")
            continue
        if cid in classifications:
            any_invalid = True
            reasons.append(f"Duplicate construct_id in Step 1 SPR screen: {cid!r}.")
            continue

        analytes = rec.get("analytes")
        if not isinstance(analytes, Mapping):
            any_invalid = True
            reasons.append(f"{cid}: missing analytes mapping.")
            continue

        row_invalid = False
        parsed_analytes: Dict[str, Dict[str, Any]] = {}
        lot_ids: List[str] = []

        for key, expected_seq in mandatory_seqs.items():
            a = analytes.get(key)
            if not isinstance(a, Mapping):
                row_invalid = True
                reasons.append(
                    f"{cid}: missing mandatory paired Register-1 analyte {key!r} "
                    "(both native InsB12-20 VEALYLVCG and C19S VEALYLVSG are required together)."
                )
                continue
            seq = a.get("peptide_sequence")
            if seq != expected_seq:
                row_invalid = True
                reasons.append(f"{cid}.{key}: peptide_sequence={seq!r} != expected {expected_seq!r}.")
            lock_mode = a.get("pmhc_register_lock_mode")
            if lock_mode in forbidden_locks or lock_mode not in allowed_locks:
                row_invalid = True
                reasons.append(
                    f"{cid}.{key}: pmhc_register_lock_mode={lock_mode!r} rejected "
                    f"(passive loading slides to Register 2 / fails weak-binding C19S; require one of {sorted(allowed_locks)})."
                )
            if a.get("pmhc_occupancy_qc_passed") is not True:
                row_invalid = True
                reasons.append(f"{cid}.{key}: pmhc_occupancy_qc_passed must be True.")
            reps = a.get("replicates_n")
            if not _is_strict_int(reps) or reps < min_reps:
                row_invalid = True
                reasons.append(f"{cid}.{key}: replicates_n={reps!r} < required {min_reps}.")
            lot_id = a.get("monomer_lot_id")
            if not _is_nonempty_unpadded_str(lot_id):
                row_invalid = True
                reasons.append(f"{cid}.{key}: monomer_lot_id must be a non-empty unpadded string.")
            else:
                lot_ids.append(lot_id)
            kd = a.get("kd_u95_nm")
            no_binding = a.get("no_measurable_binding") is True
            if not no_binding and (not _is_finite_real(kd) or float(kd) <= 0.0):
                row_invalid = True
                reasons.append(f"{cid}.{key}: requires finite positive kd_u95_nm or no_measurable_binding=True.")
            binds = (not no_binding) and _is_finite_real(kd) and float(kd) <= kd_bar + FLOAT_EPS
            parsed_analytes[key] = {
                "peptide_sequence": seq,
                "pmhc_register_lock_mode": lock_mode,
                "kd_u95_nm": None if no_binding else float(kd),
                "no_measurable_binding": no_binding,
                "binds_under_100nm": binds,
            }

        if len(lot_ids) == 2 and lot_ids[0] == lot_ids[1]:
            row_invalid = True
            reasons.append(f"{cid}: native R1 and C19S monomers must use distinct monomer_lot_id values.")

        opt_r2 = analytes.get("hla_dq8_insb13_21_c19s_r2")
        opt_r2_summary = None
        if opt_r2 is not None:
            if not isinstance(opt_r2, Mapping) or opt_r2.get("peptide_sequence") != "EALYLVSGE":
                row_invalid = True
                reasons.append(f"{cid}.hla_dq8_insb13_21_c19s_r2: invalid optional Register-2 C19S sequence (expected EALYLVSGE).")
            else:
                no_b2 = opt_r2.get("no_measurable_binding") is True
                kd2 = opt_r2.get("kd_u95_nm")
                if not no_b2 and (not _is_finite_real(kd2) or float(kd2) <= 0.0):
                    row_invalid = True
                    reasons.append(f"{cid}.hla_dq8_insb13_21_c19s_r2: invalid kd_u95_nm.")
                else:
                    opt_r2_summary = {
                        "peptide_sequence": "EALYLVSGE",
                        "kd_u95_nm": None if no_b2 else float(kd2),
                        "binds_under_100nm": (not no_b2) and float(kd2) <= kd_bar + FLOAT_EPS,
                    }

        if row_invalid:
            any_invalid = True
            classifications[cid] = {"classification": "INVALID_STEP1_RECORD", "optional_r2_c19s": opt_r2_summary}
            continue

        binds_r1 = parsed_analytes["hla_dq8_insb12_20_native_r1"]["binds_under_100nm"]
        binds_c19s = parsed_analytes["hla_dq8_insb12_20_c19s_r1"]["binds_under_100nm"]
        if binds_r1 and binds_c19s:
            cls = "CROSS_BINDS_C19S_AND_NATIVE_R1"
            any_cross_binds_c19s = True
        elif binds_r1 and not binds_c19s:
            cls = "BINDS_NATIVE_R1_ONLY_C19S_SPECIFIC_ESCAPE"
            any_c19s_escape_or_r1_blindspot = True
        elif not binds_r1 and not binds_c19s:
            cls = "GENERAL_REGISTER1_BLIND_SPOT"
            any_c19s_escape_or_r1_blindspot = True
        else:
            cls = "BINDS_C19S_ONLY_UNEXPECTED_SELECTIVITY"
            any_cross_binds_c19s = True

        classifications[cid] = {
            "classification": cls,
            "binds_native_r1": binds_r1,
            "binds_c19s_r1": binds_c19s,
            "offtarget_toxicity_penalty_applied": False,
            "optional_r2_c19s": opt_r2_summary,
        }

    if any_invalid:
        status = "HOLD_IIP0093_STEP1_INVALID_OR_MISSING_INPUT"
    elif any_c19s_escape_or_r1_blindspot and not any_cross_binds_c19s:
        status = "DIAGNOSTIC_STEP1_C19S_OR_R1_BLINDSPOT_OBSERVED"
    elif any_cross_binds_c19s and any_c19s_escape_or_r1_blindspot:
        status = "DIAGNOSTIC_STEP1_MIXED_CONSTRUCT_C19S_COVERAGE"
    else:
        status = "DIAGNOSTIC_STEP1_C19S_CROSS_BINDING_OBSERVED"

    return {
        "status": status,
        "adjudicating": False,
        "trackb_atg_triggered": False,
        "live_odds_delta_pp": 0.0,
        "any_construct_cross_binds_c19s": any_cross_binds_c19s,
        "any_construct_misses_c19s_or_r1": any_c19s_escape_or_r1_blindspot,
        "construct_classifications": classifications,
        "reasons": list(dict.fromkeys(reasons)),
    }


def evaluate_step2_sc_islet_lcms_c19s(
    payload: Any,
    side_contract: Mapping[str, Any],
    step1_any_c19s_gap: bool = True,
) -> Dict[str, Any]:
    req = side_contract["step2_sc_islet_lcms_c19s_requirements"]
    allowed_regimens = set(req["allowed_primary_stress_regimens"])
    exploratory_regimens = set(req["exploratory_non_attributable_regimens"])
    allowed_fractions = set(req["allowed_sample_fractions"])
    min_viab = float(req["min_post_stress_viability_pct"])
    live_req = req["live_cell_antioxidant_preincubation_control"]
    lysis_req = req["ex_vivo_lysis_oxidation_control"]

    reasons: List[str] = []
    if not isinstance(payload, Mapping):
        return {
            "status": "HOLD_IIP0093_STEP2_INVALID_OR_MISSING_INPUT",
            "adjudicating": False,
            "trackb_atg_triggered": False,
            "escalate_unstimulated_apc_stressed_part_b": False,
            "allow_cytokine_primed_apc_feedforward_part_b": False,
            "reasons": ["step2_sc_islet_lcms_c19s must be a JSON object."],
        }

    regimen = payload.get("stress_regimen_class")
    if regimen in exploratory_regimens:
        return {
            "status": "HOLD_IIP0093_STEP2_EXPLORATORY_REGIMEN_NON_ATTRIBUTABLE",
            "adjudicating": False,
            "trackb_atg_triggered": False,
            "escalate_unstimulated_apc_stressed_part_b": False,
            "allow_cytokine_primed_apc_feedforward_part_b": False,
            "stress_regimen_class": regimen,
            "reasons": [
                f"stress_regimen_class={regimen!r} is quarantined as exploratory/non-attributable "
                "(GY-032 24-48 h pro-apoptotic regimens and Wang 2025 hypoxia downregulate beta-cell "
                "identity/insulin transcription factors and confound primary C19S attribution; use "
                f"{sorted(allowed_regimens)})."
            ],
        }
    if regimen not in allowed_regimens:
        reasons.append(f"Unknown or missing stress_regimen_class={regimen!r}; allowed={sorted(allowed_regimens)}.")

    fraction = payload.get("sample_fraction")
    if fraction not in allowed_fractions:
        reasons.append(f"Invalid sample_fraction={fraction!r}; allowed={sorted(allowed_fractions)}.")

    viab = payload.get("post_stress_viability_pct")
    if not _is_finite_real(viab) or float(viab) < 0.0 or float(viab) > 100.0:
        reasons.append(f"post_stress_viability_pct must be in [0, 100], got {viab!r}.")
    elif float(viab) < min_viab - FLOAT_EPS:
        reasons.append(
            f"post_stress_viability_pct={float(viab):.1f}% < sub-lethal floor {min_viab:.1f}% "
            "(excessive cell death confounds intragranular C19S generation with bulk necrotic proteolysis)."
        )

    native_ok = payload.get("native_insb9_23_detected")
    if native_ok is not True:
        reasons.append(
            "native_insb9_23_detected must be True as an internal MS sensitivity control "
            "(prevents false-negative C19S calls from immature or degraded SC-islet preparations)."
        )

    # Control 1 (S1): 16 h live-cell antioxidant pre-incubation (washed prior to granule harvest)
    live_ctrl = payload.get("live_cell_antioxidant_preincubation_control")
    live_ctrl_valid = False
    antioxidant_reduction_pct: Optional[float] = None
    if not isinstance(live_ctrl, Mapping):
        reasons.append("Missing mandatory live_cell_antioxidant_preincubation_control object (16 h 100 uM NAC/GSH/TUDCA).")
    else:
        agent = live_ctrl.get("agent")
        washed = live_ctrl.get("washed_before_granule_harvest") is True
        if agent not in set(live_req["allowed_agents"]):
            reasons.append(f"live_cell_antioxidant_preincubation_control.agent={agent!r} not in {live_req['allowed_agents']}.")
        elif not washed:
            reasons.append("live_cell_antioxidant_preincubation_control.washed_before_granule_harvest must be True.")
        else:
            live_ctrl_valid = True

    # Control 2 (S1): ex-vivo lysis oxidation control (alkylation or heavy-isotope native InsB9-23 spike-in)
    lysis_ctrl = payload.get("ex_vivo_lysis_oxidation_control")
    lysis_ctrl_valid = False
    if not isinstance(lysis_ctrl, Mapping):
        reasons.append("Missing mandatory ex_vivo_lysis_oxidation_control object (alkylation or heavy-isotope spike-in).")
    else:
        method = lysis_ctrl.get("method")
        if method not in set(lysis_req["allowed_methods"]):
            reasons.append(f"ex_vivo_lysis_oxidation_control.method={method!r} not in {lysis_req['allowed_methods']}.")
        elif lysis_ctrl.get("ex_vivo_artifact_c19s_detected") is not False:
            reasons.append(
                "ex_vivo_lysis_oxidation_control.ex_vivo_artifact_c19s_detected is not False "
                "(bench-prep thiol oxidation artifact cannot be excluded)."
            )
        else:
            lysis_ctrl_valid = True

    veh_ratio = payload.get("vehicle_c19s_to_native_ratio")
    stressed_ratio = payload.get("stressed_c19s_to_native_ratio")
    antiox_ratio = (
        live_ctrl.get("stressed_plus_antioxidant_c19s_to_native_ratio")
        if isinstance(live_ctrl, Mapping)
        else None
    )
    for nm, val in (
        ("vehicle_c19s_to_native_ratio", veh_ratio),
        ("stressed_c19s_to_native_ratio", stressed_ratio),
        ("stressed_plus_antioxidant_c19s_to_native_ratio", antiox_ratio),
    ):
        if not _is_finite_real(val) or float(val) < 0.0:
            reasons.append(f"{nm} must be a finite non-negative number, got {val!r}.")

    c19s_detected = payload.get("stressed_c19s_detected")
    if not isinstance(c19s_detected, bool):
        reasons.append("stressed_c19s_detected must be a boolean.")

    if reasons:
        return {
            "status": "HOLD_IIP0093_STEP2_MISSING_OR_FAILED_CONTROLS",
            "adjudicating": False,
            "trackb_atg_triggered": False,
            "live_odds_delta_pp": 0.0,
            "escalate_unstimulated_apc_stressed_part_b": False,
            "allow_cytokine_primed_apc_feedforward_part_b": False,
            "reasons": list(dict.fromkeys(reasons)),
        }

    v_r = float(veh_ratio)
    s_r = float(stressed_ratio)
    a_r = float(antiox_ratio)
    biological_c19s_confirmed = False
    if c19s_detected and s_r > v_r + FLOAT_EPS:
        antioxidant_reduction_pct = 100.0 * (s_r - a_r) / s_r if s_r > 0.0 else 0.0
        if antioxidant_reduction_pct >= float(live_req["min_relative_reduction_pct"]) - FLOAT_EPS:
            biological_c19s_confirmed = True
        else:
            return {
                "status": "HOLD_IIP0093_STEP2_OXIDATION_DEPENDENCE_NOT_ESTABLISHED",
                "adjudicating": False,
                "trackb_atg_triggered": False,
                "live_odds_delta_pp": 0.0,
                "biological_sc_islet_c19s_confirmed": False,
                "antioxidant_reduction_pct": round(antioxidant_reduction_pct, 3),
                "escalate_unstimulated_apc_stressed_part_b": False,
                "allow_cytokine_primed_apc_feedforward_part_b": bool(step1_any_c19s_gap),
                "reasons": [
                    f"Live-cell antioxidant pre-incubation reduced C19S signal by only {antioxidant_reduction_pct:.1f}% "
                    f"(< {float(live_req['min_relative_reduction_pct']):.1f}% intracellular ROS threshold)."
                ],
            }

    escalate_unstim = bool(biological_c19s_confirmed and step1_any_c19s_gap)
    allow_apc_ff = bool(native_ok is True and step1_any_c19s_gap)
    if biological_c19s_confirmed:
        status = (
            "DIAGNOSTIC_STEP2_BIOLOGICAL_C19S_CONFIRMED_ESCALATE_PART_B"
            if escalate_unstim
            else "DIAGNOSTIC_STEP2_BIOLOGICAL_C19S_CONFIRMED_STEP1_ALREADY_COVERS"
        )
    else:
        status = "DIAGNOSTIC_STEP2_NO_SC_ISLET_INTRINSIC_C19S_APC_FEEDFORWARD_STILL_ELIGIBLE"

    return {
        "status": status,
        "adjudicating": False,
        "trackb_atg_triggered": False,
        "live_odds_delta_pp": 0.0,
        "stress_regimen_class": regimen,
        "sample_fraction": fraction,
        "post_stress_viability_pct": round(float(viab), 2),
        "native_insb9_23_detected": True,
        "live_cell_antioxidant_control_valid": live_ctrl_valid,
        "ex_vivo_lysis_oxidation_control_valid": lysis_ctrl_valid,
        "biological_sc_islet_c19s_confirmed": biological_c19s_confirmed,
        "antioxidant_reduction_pct": round(antioxidant_reduction_pct, 3) if antioxidant_reduction_pct is not None else None,
        "escalate_unstimulated_apc_stressed_part_b": escalate_unstim,
        "allow_cytokine_primed_apc_feedforward_part_b": allow_apc_ff,
        "reasons": [],
    }


def evaluate_step3a_part_a_diagnostic_only_groups(
    payload: Any,
    side_contract: Mapping[str, Any],
) -> Dict[str, Any]:
    req = side_contract["step3a_part_a_diagnostic_only_groups_requirements"]
    si_min = float(req["min_baseline_stimulation_index"])
    ifng_min = float(req["min_baseline_net_ifng_pg_ml"])
    flare_floor = float(req["min_single_line_flare_floor_pct"])
    block_bar = float(req["cross_blockade_signal_threshold_pct"])

    # Structural invariant check: diagnostic groups stay strictly disjoint from GATE-45 reserved groups
    disjoint_ok = set(DIAGNOSTIC_ONLY_GROUPS).isdisjoint(GATE45_RESERVED_GROUPS)
    if not disjoint_ok:
        raise RuntimeError("DIAGNOSTIC_ONLY_GROUPS overlaps GATE-45 ON_TARGET/OFF_TARGET groups!")

    if not isinstance(payload, Mapping):
        return {
            "status": "HOLD_IIP0093_STEP3A_INVALID_OR_MISSING_INPUT",
            "adjudicating": False,
            "trackb_atg_triggered": False,
            "disjoint_from_gate45_offtarget_specificity_guard": True,
            "reasons": ["step3a_part_a_diagnostic_only_groups must be a JSON object."],
        }

    prov = payload.get("reagent_provenance")
    if prov in set(req["refused_reagent_provenance"]):
        return {
            "status": "HOLD_IIP0093_MURINE_HYBRIDOMA_NOT_HUMAN_DQ8_BLOCKADE_PROOF",
            "adjudicating": False,
            "trackb_atg_triggered": False,
            "live_odds_delta_pp": 0.0,
            "disjoint_from_gate45_offtarget_specificity_guard": True,
            "reagent_provenance": prov,
            "reasons": [
                f"reagent_provenance={prov!r} uses mouse I-Ag7 hybridomas (S5/9B9), which cannot "
                "validate human HLA-DQ8 Islet-SHIELD steric blockade (allow only for non-human GAP granule checks)."
            ],
        }
    if prov == "DEFERRED_PENDING_HUMAN_TCR_CLONING":
        return {
            "status": "DIAGNOSTIC_PART_A_DEFERRED_PENDING_HUMAN_C19S_TCR",
            "adjudicating": False,
            "trackb_atg_triggered": False,
            "live_odds_delta_pp": 0.0,
            "disjoint_from_gate45_offtarget_specificity_guard": True,
            "reagent_provenance": prov,
            "reasons": [
                "No human HLA-DQ8 InsB12-20(C19S) clonal TCR reporter lines were generated in PMID:41315082; "
                "Step 3A is cleanly deferred to Step 1 SPR/BLI and Step 2 LC-MS/MS pre-screens."
            ],
        }
    if prov != "HUMAN_HLA_DQ8_CLONED_TCR_REPORTER":
        return {
            "status": "HOLD_IIP0093_STEP3A_INVALID_OR_MISSING_INPUT",
            "adjudicating": False,
            "trackb_atg_triggered": False,
            "disjoint_from_gate45_offtarget_specificity_guard": True,
            "reasons": [f"Unsupported reagent_provenance={prov!r}; allowed={req['allowed_reagent_provenance']}."],
        }

    reasons: List[str] = []
    if payload.get("mhc_restriction") != "HLA-DQ8":
        reasons.append(f"mhc_restriction must be 'HLA-DQ8', got {payload.get('mhc_restriction')!r}.")
    if payload.get("synthetic_peptide_discrimination_qc_passed") is not True:
        reasons.append("synthetic_peptide_discrimination_qc_passed must be True for human C19S TCR reporters.")
    clone_ids = payload.get("tcr_clone_ids")
    if not isinstance(clone_ids, list) or len(clone_ids) == 0 or not all(_is_nonempty_unpadded_str(c) for c in clone_ids):
        reasons.append("tcr_clone_ids must be a non-empty list of unpadded clone identifiers.")

    groups = payload.get("diagnostic_groups")
    if not isinstance(groups, Mapping):
        reasons.append("Missing diagnostic_groups mapping.")
        groups = {}
    else:
        overlap = set(groups.keys()) & GATE45_RESERVED_GROUPS
        if overlap:
            reasons.append(
                f"GATE-45 reserved groups {sorted(overlap)} must NEVER be placed inside diagnostic_groups."
            )

    per_group: Dict[str, Dict[str, Any]] = {}
    flare_hit = False
    for g_name in DIAGNOSTIC_ONLY_GROUPS:
        g_obj = groups.get(g_name)
        if not isinstance(g_obj, Mapping):
            reasons.append(
                f"Missing paired diagnostic group {g_name!r} "
                "(both diagnostic_dq8_insb12_20_native_r1 and diagnostic_dq8_insb12_20_c19s are mandatory together)."
            )
            continue
        b_si = g_obj.get("baseline_stimulation_index")
        b_ifng = g_obj.get("baseline_net_ifng_pg_ml")
        if not _is_finite_real(b_si) or float(b_si) < si_min or not _is_finite_real(b_ifng) or float(b_ifng) < ifng_min:
            reasons.append(
                f"{g_name}: baseline whole-debris responsiveness below floor "
                f"(SI={b_si!r} < {si_min} or net IFN-g={b_ifng!r} < {ifng_min} pg/mL)."
            )
        raw_vec = g_obj.get("line_suppression_pcts")
        if not isinstance(raw_vec, list) or len(raw_vec) == 0:
            reasons.append(f"{g_name}: missing non-empty line_suppression_pcts vector.")
            continue
        bad = [x for x in raw_vec if not _is_finite_real(x) or float(x) < -100.0 or float(x) > 100.0]
        if bad:
            reasons.append(f"{g_name}: invalid values in line_suppression_pcts: {bad!r}.")
            continue
        vals = [float(x) for x in raw_vec]
        mean_s = sum(vals) / len(vals)
        min_s = min(vals)
        max_s = max(vals)
        if min_s < flare_floor - FLOAT_EPS:
            flare_hit = True
            reasons.append(
                f"{g_name}: exacerbated autoimmune flare detected (min line={min_s:.2f}% < {flare_floor:.1f}%)."
            )
        # CRITICAL: ZERO upper suppression cap! High suppression on C19S is favorable cross-blockade, NEVER toxicity.
        per_group[g_name] = {
            "n_lines": len(vals),
            "mean_suppression_pct": round(mean_s, 3),
            "min_suppression_pct": round(min_s, 3),
            "max_suppression_pct": round(max_s, 3),
            "offtarget_nonspecific_suppression_cap_applied": False,
        }

    if reasons:
        status = (
            "HOLD_IIP0093_STEP3A_DIAGNOSTIC_FLARE_OBSERVED"
            if flare_hit and len(per_group) == 2
            else "HOLD_IIP0093_STEP3A_INVALID_OR_MISSING_INPUT"
        )
        return {
            "status": status,
            "adjudicating": False,
            "trackb_atg_triggered": False,
            "live_odds_delta_pp": 0.0,
            "disjoint_from_gate45_offtarget_specificity_guard": True,
            "per_group": per_group,
            "reasons": list(dict.fromkeys(reasons)),
        }

    r1_mean = per_group["diagnostic_dq8_insb12_20_native_r1"]["mean_suppression_pct"]
    c19s_mean = per_group["diagnostic_dq8_insb12_20_c19s"]["mean_suppression_pct"]
    if c19s_mean >= block_bar - FLOAT_EPS:
        status = "DIAGNOSTIC_C19S_CROSS_BLOCKADE_OBSERVED"
    elif r1_mean >= block_bar - FLOAT_EPS and c19s_mean < block_bar - FLOAT_EPS:
        status = "DIAGNOSTIC_C19S_SPECIFIC_ESCAPE_OBSERVED"
    else:
        status = "DIAGNOSTIC_GENERAL_REGISTER1_ESCAPE_OBSERVED"

    return {
        "status": status,
        "adjudicating": False,
        "trackb_atg_triggered": False,
        "live_odds_delta_pp": 0.0,
        "disjoint_from_gate45_offtarget_specificity_guard": True,
        "offtarget_toxicity_penalty_applied": False,
        "reagent_provenance": prov,
        "per_group": per_group,
        "reasons": [],
    }


def evaluate_step3b_part_b_stressed_debris_paired(
    payload: Any,
    side_contract: Mapping[str, Any],
) -> Dict[str, Any]:
    req = side_contract["step3b_part_b_stressed_debris_paired_requirements"]
    step2_req = side_contract["step2_sc_islet_lcms_c19s_requirements"]
    allowed_apc = set(req["allowed_apc_priming_states"])
    dq8_alleles = set(req["dq8_positive_alleles"])
    si_min = float(req["min_vehicle_stimulation_index"])
    net_min = float(req["min_vehicle_net_ifng_pg_ml"])
    pan_min = float(req["min_stressed_pan_class_ii_suppression_pct"])
    min_n_ci = int(req["min_stratum_valid_donors_for_student_t_ci"])
    flare_mult = float(req["flare_multiplier_above_vehicle"])
    si_tol = float(req["si_recompute_rel_tol"])
    required_arms = tuple(req["required_stressed_arms"])

    reasons: List[str] = []
    if not isinstance(payload, Mapping):
        return {
            "status": "HOLD_IIP0093_STEP3B_INVALID_OR_MISSING_INPUT",
            "adjudicating": False,
            "trackb_atg_triggered": False,
            "live_odds_delta_pp": 0.0,
            "reasons": ["step3b_part_b_stressed_debris_paired must be a JSON object."],
        }

    apc_state = payload.get("apc_priming_state")
    if apc_state not in allowed_apc:
        reasons.append(f"Invalid apc_priming_state={apc_state!r}; allowed={sorted(allowed_apc)}.")

    regimen = payload.get("stress_regimen_class")
    allowed_step3b_regimens = set(step2_req["allowed_primary_stress_regimens"]) | set(
        step2_req["exploratory_non_attributable_regimens"]
    )
    if regimen not in allowed_step3b_regimens:
        reasons.append(f"Invalid stress_regimen_class={regimen!r}.")

    if payload.get("live_cell_antioxidant_control_verified") is not True:
        reasons.append("live_cell_antioxidant_control_verified must be True.")
    if payload.get("ex_vivo_lysis_oxidation_control_verified") is not True:
        reasons.append("ex_vivo_lysis_oxidation_control_verified must be True.")

    donors = payload.get("donors")
    if not isinstance(donors, list) or len(donors) == 0:
        reasons.append("donors must be a non-empty list.")
        donors = []

    if reasons:
        return {
            "status": "HOLD_IIP0093_STEP3B_INVALID_OR_MISSING_INPUT",
            "adjudicating": False,
            "trackb_atg_triggered": False,
            "live_odds_delta_pp": 0.0,
            "reasons": list(dict.fromkeys(reasons)),
        }

    seen_ids: set = set()
    dq8_f_stressed: List[float] = []
    dq8_delta_f: List[float] = []
    dq8_fold: List[float] = []
    nondq8_f_stressed: List[float] = []
    nondq8_delta_f: List[float] = []
    nondq8_fold: List[float] = []
    donor_audit: List[Dict[str, Any]] = []

    hard_invalid_reasons: List[str] = []
    flare_donors: List[str] = []
    cytox_donors: List[str] = []
    invalid_baseline_donors: List[str] = []

    for idx, d in enumerate(donors):
        if not isinstance(d, Mapping):
            hard_invalid_reasons.append(f"donors[{idx}] must be an object.")
            continue
        did = d.get("donor_id")
        if not _is_nonempty_unpadded_str(did) or did in seen_ids:
            hard_invalid_reasons.append(f"donors[{idx}]: missing or duplicate donor_id {did!r}.")
            continue
        seen_ids.add(did)

        dq = d.get("hla_dq")
        if not _is_nonempty_unpadded_str(dq):
            hard_invalid_reasons.append(f"{did}: missing hla_dq.")
            continue
        is_dq8 = dq in dq8_alleles

        arms = d.get("stressed_arms_ifng_pg_ml")
        if not isinstance(arms, Mapping):
            hard_invalid_reasons.append(f"{did}: missing stressed_arms_ifng_pg_ml mapping.")
            continue
        missing_arms = [a for a in required_arms if a not in arms]
        if missing_arms:
            hard_invalid_reasons.append(
                f"{did}: missing required paired stressed arm(s) {missing_arms} "
                "(stressed_pan_class_ii_ceiling is mandatory; never borrow the unstressed ceiling)."
            )
            continue

        norm_unstim = d.get("normoxic_unstimulated_ifng_pg_ml")
        norm_veh = d.get("normoxic_no_block_vehicle_ifng_pg_ml")
        norm_f = d.get("normoxic_f_blockable_share")
        if not _is_finite_real(norm_unstim) or float(norm_unstim) <= 0.0:
            hard_invalid_reasons.append(f"{did}: normoxic_unstimulated_ifng_pg_ml must be finite > 0.")
            continue
        if not _is_finite_real(norm_veh) or float(norm_veh) <= float(norm_unstim):
            hard_invalid_reasons.append(f"{did}: normoxic_no_block_vehicle_ifng_pg_ml must exceed normoxic unstimulated baseline.")
            continue
        if not _is_finite_real(norm_f):
            hard_invalid_reasons.append(f"{did}: normoxic_f_blockable_share must be finite.")
            continue

        # S4.2: Dedicated stressed unstimulated APC baseline mandatory when APCs are cytokine-primed!
        if apc_state == "CYTOKINE_PRIMED_APC_FEEDFORWARD":
            if "stressed_unstimulated_ifng_pg_ml" not in d:
                hard_invalid_reasons.append(
                    f"{did}: CYTOKINE_PRIMED_APC_FEEDFORWARD requires explicit stressed_unstimulated_ifng_pg_ml "
                    "(never reuse normoxic unstimulated APC baseline)."
                )
                continue
            stressed_unstim_raw = d.get("stressed_unstimulated_ifng_pg_ml")
        else:
            stressed_unstim_raw = d.get("stressed_unstimulated_ifng_pg_ml", norm_unstim)

        if not _is_finite_real(stressed_unstim_raw) or float(stressed_unstim_raw) <= 0.0:
            hard_invalid_reasons.append(f"{did}: stressed_unstimulated_ifng_pg_ml must be finite > 0.")
            continue
        unstim_s = float(stressed_unstim_raw)

        vals_ok = True
        for a in required_arms:
            if not _is_finite_real(arms[a]) or float(arms[a]) < 0.0:
                hard_invalid_reasons.append(f"{did}.{a}: must be finite >= 0, got {arms[a]!r}.")
                vals_ok = False
        if not vals_ok:
            continue

        veh_s = float(arms["stressed_no_block_vehicle"])
        shield_s = float(arms["stressed_islet_shield_cocktail"])
        pan_ii_s = float(arms["stressed_pan_class_ii_ceiling"])

        # S4.3 (REM-06): Reject unphysical pan-class-II drop below 0.5x unstimulated background
        if pan_ii_s < 0.5 * unstim_s - FLOAT_EPS:
            hard_invalid_reasons.append(
                f"{did}: unphysical stressed_pan_class_ii_ceiling={pan_ii_s:.2f} < 0.5 * unstimulated ({unstim_s:.2f})."
            )
            continue

        recomputed_si_s = veh_s / unstim_s
        decl_si_s = d.get("stressed_vehicle_stimulation_index")
        if decl_si_s is not None:
            if not _is_finite_real(decl_si_s) or abs(float(decl_si_s) - recomputed_si_s) > si_tol * max(1.0, recomputed_si_s):
                hard_invalid_reasons.append(
                    f"{did}: declared stressed_vehicle_stimulation_index={decl_si_s!r} disagrees with recomputed {recomputed_si_s:.3f}."
                )
                continue

        net_veh_norm = float(norm_veh) - float(norm_unstim)
        net_veh_s = veh_s - unstim_s
        fold_change = net_veh_s / net_veh_norm if net_veh_norm > 0.0 else None

        # S4.1: Safe denominator calculation — NEVER divide by <= 0 or borrow normoxic ceiling!
        effective_floor_s = max(pan_ii_s, unstim_s)
        denom_s = veh_s - effective_floor_s
        pan_ii_supp_pct_s = (100.0 * denom_s / net_veh_s) if net_veh_s > 0.0 else 0.0

        if fold_change is not None:
            (dq8_fold if is_dq8 else nondq8_fold).append(fold_change)

        if (
            recomputed_si_s < si_min - FLOAT_EPS
            or net_veh_s < net_min - FLOAT_EPS
            or denom_s <= FLOAT_EPS
            or pan_ii_supp_pct_s < pan_min - FLOAT_EPS
        ):
            invalid_baseline_donors.append(did)
            donor_audit.append({
                "donor_id": did,
                "hla_dq": dq,
                "stratum": "hla_dq8_positive" if is_dq8 else "non_dq8_stress_debris",
                "status": "stressed_invalid_baseline_or_non_class_ii_background",
                "recomputed_si_stressed": round(recomputed_si_s, 4),
                "net_vehicle_stressed_pg_ml": round(net_veh_s, 3),
                "pan_ii_suppression_stressed_pct": round(pan_ii_supp_pct_s, 3),
                "recall_fold_change": round(fold_change, 4) if fold_change is not None else None,
                "f_stressed": None,
                "delta_f": None,
            })
            continue

        # S4.3: Flare & cytotoxicity guards; NEVER clamp f_stressed below 0.0
        flare_flag = shield_s > flare_mult * veh_s + FLOAT_EPS
        cytox_floor = effective_floor_s - max(10.0, 0.20 * effective_floor_s)
        cytox_flag = shield_s < cytox_floor - FLOAT_EPS
        if flare_flag:
            flare_donors.append(did)
        if cytox_flag:
            cytox_donors.append(did)

        f_s = (veh_s - shield_s) / denom_s
        f_s_reported = min(1.0, f_s)  # preserve negative flare values unclamped!
        delta_f = f_s_reported - float(norm_f)

        (dq8_f_stressed if is_dq8 else nondq8_f_stressed).append(f_s_reported)
        (dq8_delta_f if is_dq8 else nondq8_delta_f).append(delta_f)
        donor_audit.append({
            "donor_id": did,
            "hla_dq": dq,
            "stratum": "hla_dq8_positive" if is_dq8 else "non_dq8_stress_debris",
            "status": "valid_stressed_debris_donor",
            "recomputed_si_stressed": round(recomputed_si_s, 4),
            "net_vehicle_stressed_pg_ml": round(net_veh_s, 3),
            "pan_ii_suppression_stressed_pct": round(pan_ii_supp_pct_s, 3),
            "recall_fold_change": round(fold_change, 4) if fold_change is not None else None,
            "f_stressed": round(f_s_reported, 6),
            "delta_f": round(delta_f, 6),
            "stressed_flare_detected": flare_flag,
            "stressed_cytotoxicity_detected": cytox_flag,
        })

    if hard_invalid_reasons:
        return {
            "status": "HOLD_IIP0093_STEP3B_INVALID_OR_MISSING_INPUT",
            "adjudicating": False,
            "trackb_atg_triggered": False,
            "live_odds_delta_pp": 0.0,
            "donor_audit": donor_audit,
            "reasons": list(dict.fromkeys(hard_invalid_reasons)),
        }

    dq8_summary = {
        "valid_stressed_n": len(dq8_f_stressed),
        "f_stressed": _student_t_summary(dq8_f_stressed, min_n_for_ci=min_n_ci),
        "delta_f_stressed_minus_normoxic": _student_t_summary(dq8_delta_f, min_n_for_ci=min_n_ci),
        "recall_fold_change": _student_t_summary(dq8_fold, min_n_for_ci=min_n_ci),
    }
    nondq8_summary = {
        "valid_stressed_n": len(nondq8_f_stressed),
        "stratum_scope_note": (
            "Non-DQ8 stress-debris stratum (e.g. DQ2.5/DQ2.2); Srivastava et al. Fig. 1d also observed "
            "C19S peptides in human PBMC HLA-DR fractions, so non-DQ8 is a distinct stress stratum, not a guaranteed zero-stress control."
        ),
        "f_stressed": _student_t_summary(nondq8_f_stressed, min_n_for_ci=min_n_ci),
        "delta_f_stressed_minus_normoxic": _student_t_summary(nondq8_delta_f, min_n_for_ci=min_n_ci),
        "recall_fold_change": _student_t_summary(nondq8_fold, min_n_for_ci=min_n_ci),
    }

    advisories: List[str] = []
    if flare_donors:
        advisories.append(f"Stressed flare observed (>1.20x vehicle) in donor(s): {flare_donors}.")
    if cytox_donors:
        advisories.append(f"Stressed cytotoxicity signal below effective floor in donor(s): {cytox_donors}.")
    if invalid_baseline_donors:
        advisories.append(
            f"Excluded {len(invalid_baseline_donors)} donor(s) with invalid stressed baseline or non-Class-II background: {invalid_baseline_donors}."
        )

    if flare_donors:
        status = "HOLD_IIP0093_STRESSED_DEBRIS_FLARE_OBSERVED"
    elif cytox_donors:
        status = "HOLD_IIP0093_STRESSED_DEBRIS_CYTOTOXICITY_OBSERVED"
    elif len(dq8_f_stressed) < min_n_ci:
        status = "HOLD_IIP0093_STRESSED_DQ8_STRATUM_UNDERPOWERED"
        advisories.append(
            f"HLA-DQ8+ valid stressed donor count n={len(dq8_f_stressed)} < {min_n_ci}; "
            "Student-t L95/U95 withheld (raw per-donor values preserved)."
        )
    elif dq8_summary["f_stressed"]["l95"] is not None and dq8_summary["f_stressed"]["l95"] < 0.70 - FLOAT_EPS:
        status = "DIAGNOSTIC_IIP0093_STRESSED_DQ8_COVERAGE_DROP_OBSERVED"
    else:
        status = "DIAGNOSTIC_IIP0093_STRESSED_DEBRIS_CONCORDANT"

    return {
        "status": status,
        "adjudicating": False,
        "trackb_atg_triggered": False,
        "live_odds_delta_pp": 0.0,
        "apc_priming_state": apc_state,
        "stress_regimen_class": regimen,
        "hla_dq8_positive_stratum": dq8_summary,
        "non_dq8_stress_debris_stratum": nondq8_summary,
        "invalid_baseline_or_non_class_ii_donors": invalid_baseline_donors,
        "stressed_flare_donors": flare_donors,
        "stressed_cytotoxicity_donors": cytox_donors,
        "donor_audit": donor_audit,
        "reasons": advisories,
    }


def evaluate_iip0093_diagnostic_bundle(
    observation: Any,
    side_contract: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    if side_contract is None:
        side_contract = _strict_parse_json(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    if not isinstance(observation, Mapping):
        return {
            "contribution_id": CONTRIBUTION_ID,
            "decision_id": DECISION_ID,
            "status": "HOLD_IIP0093_INVALID_OR_MISSING_INPUT",
            "adjudicating": False,
            "trackb_atg_triggered": False,
            "live_odds_delta_pp": 0.0,
            "reasons": ["Diagnostic observation payload must be a JSON object."],
        }

    step1_res = (
        evaluate_step1_spr_register1_and_c19s(observation["step1_spr_register1_and_c19s"], side_contract)
        if "step1_spr_register1_and_c19s" in observation
        else None
    )
    step1_gap = True if step1_res is None else bool(step1_res.get("any_construct_misses_c19s_or_r1", True))
    step2_res = (
        evaluate_step2_sc_islet_lcms_c19s(observation["step2_sc_islet_lcms_c19s"], side_contract, step1_any_c19s_gap=step1_gap)
        if "step2_sc_islet_lcms_c19s" in observation
        else None
    )
    step3a_res = (
        evaluate_step3a_part_a_diagnostic_only_groups(observation["step3a_part_a_diagnostic_only_groups"], side_contract)
        if "step3a_part_a_diagnostic_only_groups" in observation
        else None
    )
    step3b_res = (
        evaluate_step3b_part_b_stressed_debris_paired(observation["step3b_part_b_stressed_debris_paired"], side_contract)
        if "step3b_part_b_stressed_debris_paired" in observation
        else None
    )

    present = [r for r in (step1_res, step2_res, step3a_res, step3b_res) if r is not None]
    if not present:
        return {
            "contribution_id": CONTRIBUTION_ID,
            "decision_id": DECISION_ID,
            "status": "HOLD_IIP0093_INVALID_OR_MISSING_INPUT",
            "adjudicating": False,
            "trackb_atg_triggered": False,
            "live_odds_delta_pp": 0.0,
            "reasons": ["Payload must contain at least one Step 1/2/3A/3B diagnostic block."],
        }

    holds = [r["status"] for r in present if str(r.get("status", "")).startswith("HOLD_")]
    overall = holds[0] if holds else "DIAGNOSTIC_IIP0093_EVALUATED_NON_ADJUDICATING"
    return {
        "contribution_id": CONTRIBUTION_ID,
        "decision_id": DECISION_ID,
        "status": overall,
        "adjudicating": False,
        "trackb_atg_triggered": False,
        "live_odds_delta_pp": 0.0,
        "v2_round5_unified_gate36_bridge_untouched": True,
        "step1_spr_register1_and_c19s": step1_res,
        "step2_sc_islet_lcms_c19s": step2_res,
        "step3a_part_a_diagnostic_only_groups": step3a_res,
        "step3b_part_b_stressed_debris_paired": step3b_res,
    }


def _make_step1_screen(
    *,
    c19s_kd: Optional[float] = 42.0,
    r1_kd: Optional[float] = 35.0,
    lock_mode: str = "COVALENT_N_TERM_TETHERED_REGISTER1",
    include_r1: bool = True,
) -> Dict[str, Any]:
    analytes: Dict[str, Any] = {
        "hla_dq8_insb12_20_c19s_r1": {
            "peptide_sequence": "VEALYLVSG",
            "pmhc_register_lock_mode": lock_mode,
            "pmhc_occupancy_qc_passed": True,
            "replicates_n": 3,
            "monomer_lot_id": "LOT-DQ8-R1-C19S-01",
            "kd_u95_nm": c19s_kd,
            "no_measurable_binding": c19s_kd is None,
        }
    }
    if include_r1:
        analytes["hla_dq8_insb12_20_native_r1"] = {
            "peptide_sequence": "VEALYLVCG",
            "pmhc_register_lock_mode": lock_mode,
            "pmhc_occupancy_qc_passed": True,
            "replicates_n": 3,
            "monomer_lot_id": "LOT-DQ8-R1-NAT-01",
            "kd_u95_nm": r1_kd,
            "no_measurable_binding": r1_kd is None,
        }
    return {"construct_screens": [{"construct_id": "IsletSHIELD_Comp2_T006", "analytes": analytes}]}


def _make_step2_lcms(
    *,
    regimen: str = "SRIVASTAVA_16H_50NG_ML_CYTOKINE_SUBLETHAL",
    viab: float = 92.5,
    native_ok: bool = True,
    c19s_det: bool = True,
    veh_r: float = 0.001,
    stress_r: float = 0.045,
    antiox_r: float = 0.008,
    ex_vivo_artifact: bool = False,
) -> Dict[str, Any]:
    return {
        "stress_regimen_class": regimen,
        "sample_fraction": "CRINOSOME_5000G_ENRICHED",
        "post_stress_viability_pct": viab,
        "native_insb9_23_detected": native_ok,
        "stressed_c19s_detected": c19s_det,
        "vehicle_c19s_to_native_ratio": veh_r,
        "stressed_c19s_to_native_ratio": stress_r,
        "live_cell_antioxidant_preincubation_control": {
            "agent": "GSH_100UM_16H_LIVE_CELL",
            "washed_before_granule_harvest": True,
            "stressed_plus_antioxidant_c19s_to_native_ratio": antiox_r,
        },
        "ex_vivo_lysis_oxidation_control": {
            "method": "HEAVY_ISOTOPE_NATIVE_INSB923_SPIKE_IN",
            "ex_vivo_artifact_c19s_detected": ex_vivo_artifact,
        },
    }


def _make_step3b_donors(n_dq8: int = 5, n_nondq8: int = 4, shield_s_dq8: float = 130.0) -> List[Dict[str, Any]]:
    donors: List[Dict[str, Any]] = []
    for i in range(n_dq8):
        donors.append({
            "donor_id": f"T1D-DQ8-{i+1:02d}",
            "hla_dq": "DQ8" if i % 2 == 0 else "DQ8-trans",
            "normoxic_unstimulated_ifng_pg_ml": 20.0,
            "normoxic_no_block_vehicle_ifng_pg_ml": 220.0,
            "normoxic_f_blockable_share": 0.82,
            "stressed_unstimulated_ifng_pg_ml": 22.0,
            "stressed_vehicle_stimulation_index": round(320.0 / 22.0, 3),
            "stressed_arms_ifng_pg_ml": {
                "stressed_no_block_vehicle": 320.0,
                "stressed_islet_shield_cocktail": shield_s_dq8 + (i * 4.0),
                "stressed_pan_class_ii_ceiling": 40.0,
            },
        })
    for j in range(n_nondq8):
        donors.append({
            "donor_id": f"T1D-DQ25-{j+1:02d}",
            "hla_dq": "DQ2.5",
            "normoxic_unstimulated_ifng_pg_ml": 20.0,
            "normoxic_no_block_vehicle_ifng_pg_ml": 210.0,
            "normoxic_f_blockable_share": 0.80,
            "stressed_unstimulated_ifng_pg_ml": 21.0,
            "stressed_vehicle_stimulation_index": round(240.0 / 21.0, 3),
            "stressed_arms_ifng_pg_ml": {
                "stressed_no_block_vehicle": 240.0,
                "stressed_islet_shield_cocktail": 75.0 + (j * 2.0),
                "stressed_pan_class_ii_ceiling": 35.0,
            },
        })
    return donors


def run_self_tests(side_contract: Mapping[str, Any], repo_root: Path = ROOT) -> Dict[str, Any]:
    cases: List[Dict[str, Any]] = []
    firewall_records: List[Mapping[str, Any]] = []

    def _rec(tid: str, desc: str, passed: bool, detail: str = "") -> None:
        cases.append({"test_id": tid, "description": desc, "passed": bool(passed), "detail": detail})

    # T01: Frozen owning-gate SHA-256 invariance & UniProt P01308 coordinate proof
    pins_res = verify_frozen_owning_gate_pins(side_contract, repo_root=repo_root)
    coord_res = verify_uniprot_p01308_c19s_coordinates(side_contract)
    _rec("T01", "Frozen owning-gate SHA-256 pins & UniProt P01308 B19 C19S coordinates", pins_res["all_matched"] and coord_res["all_passed"])

    # T02: Step 1 SPR cross-binding C19S succeeds with zero off-target penalty
    r02 = evaluate_step1_spr_register1_and_c19s(_make_step1_screen(c19s_kd=42.0, r1_kd=35.0), side_contract)
    firewall_records.append(r02)
    _rec(
        "T02",
        "Step 1 SPR cross-binding C19S + native R1 accepted without off-target toxicity penalty",
        r02["status"] == "DIAGNOSTIC_STEP1_C19S_CROSS_BINDING_OBSERVED"
        and r02["construct_classifications"]["IsletSHIELD_Comp2_T006"]["offtarget_toxicity_penalty_applied"] is False,
    )

    # T03: Step 1 SPR rejects passive free-peptide loading
    r03 = evaluate_step1_spr_register1_and_c19s(_make_step1_screen(lock_mode="PASSIVE_FREE_PEPTIDE_LOADING"), side_contract)
    firewall_records.append(r03)
    _rec("T03", "Step 1 SPR rejects PASSIVE_FREE_PEPTIDE_LOADING on weak-binding Register-1 C19S", r03["status"] == "HOLD_IIP0093_STEP1_INVALID_OR_MISSING_INPUT")

    # T04: Step 1 SPR distinguishes C19S-specific escape vs general R1 blind spot & rejects unpaired C19S
    r04a = evaluate_step1_spr_register1_and_c19s(_make_step1_screen(c19s_kd=None, r1_kd=40.0), side_contract)
    r04b = evaluate_step1_spr_register1_and_c19s(_make_step1_screen(c19s_kd=None, r1_kd=None), side_contract)
    r04c = evaluate_step1_spr_register1_and_c19s(_make_step1_screen(include_r1=False), side_contract)
    firewall_records.extend([r04a, r04b, r04c])
    _rec(
        "T04",
        "Step 1 SPR separates C19S-specific escape from general R1 blind spot and rejects unpaired C19S",
        r04a["construct_classifications"]["IsletSHIELD_Comp2_T006"]["classification"] == "BINDS_NATIVE_R1_ONLY_C19S_SPECIFIC_ESCAPE"
        and r04b["construct_classifications"]["IsletSHIELD_Comp2_T006"]["classification"] == "GENERAL_REGISTER1_BLIND_SPOT"
        and r04c["status"] == "HOLD_IIP0093_STEP1_INVALID_OR_MISSING_INPUT",
    )

    # T05: Step 2 LC-MS/MS Srivastava sub-lethal cytokine positive C19S with both S1 controls escalates Part B
    r05 = evaluate_step2_sc_islet_lcms_c19s(_make_step2_lcms(), side_contract, step1_any_c19s_gap=True)
    firewall_records.append(r05)
    _rec(
        "T05",
        "Step 2 LC-MS/MS Srivastava sub-lethal C19S with live-cell GSH + ex-vivo spike-in escalates Part B",
        r05["status"] == "DIAGNOSTIC_STEP2_BIOLOGICAL_C19S_CONFIRMED_ESCALATE_PART_B"
        and r05["biological_sc_islet_c19s_confirmed"] is True
        and r05["escalate_unstimulated_apc_stressed_part_b"] is True,
    )

    # T06: Step 2 LC-MS/MS rejects ex-vivo oxidation artifact & missing antioxidant pre-incubation control
    r06a = evaluate_step2_sc_islet_lcms_c19s(_make_step2_lcms(ex_vivo_artifact=True), side_contract)
    bad_no_live = _make_step2_lcms()
    del bad_no_live["live_cell_antioxidant_preincubation_control"]
    r06b = evaluate_step2_sc_islet_lcms_c19s(bad_no_live, side_contract)
    firewall_records.extend([r06a, r06b])
    _rec(
        "T06",
        "Step 2 LC-MS/MS fails closed on ex-vivo thiol oxidation artifact or missing live-cell antioxidant control",
        r06a["status"] == "HOLD_IIP0093_STEP2_MISSING_OR_FAILED_CONTROLS"
        and r06b["status"] == "HOLD_IIP0093_STEP2_MISSING_OR_FAILED_CONTROLS",
    )

    # T07: Step 2 LC-MS/MS rejects missing native InsB9-23 positive control or <85% sub-lethal viability
    r07a = evaluate_step2_sc_islet_lcms_c19s(_make_step2_lcms(native_ok=False), side_contract)
    r07b = evaluate_step2_sc_islet_lcms_c19s(_make_step2_lcms(viab=72.0), side_contract)
    firewall_records.extend([r07a, r07b])
    _rec(
        "T07",
        "Step 2 LC-MS/MS rejects missing native InsB9-23 internal positive control or lethal viability (<85%)",
        r07a["status"] == "HOLD_IIP0093_STEP2_MISSING_OR_FAILED_CONTROLS"
        and r07b["status"] == "HOLD_IIP0093_STEP2_MISSING_OR_FAILED_CONTROLS",
    )

    # T08: Step 2 LC-MS/MS quarantines pro-apoptotic GY-032 24-48 h & Wang 2025 hypoxia regimens
    r08a = evaluate_step2_sc_islet_lcms_c19s(_make_step2_lcms(regimen="GY032_PROAPOPTOTIC_24_48H_CYTOKINE"), side_contract)
    r08b = evaluate_step2_sc_islet_lcms_c19s(_make_step2_lcms(regimen="HYPOXIA_CONFOUNDED_WANG2025"), side_contract)
    firewall_records.extend([r08a, r08b])
    _rec(
        "T08",
        "Step 2 LC-MS/MS quarantines pro-apoptotic GY-032 24-48 h and hypoxia-confounded Wang 2025 arms",
        r08a["status"] == "HOLD_IIP0093_STEP2_EXPLORATORY_REGIMEN_NON_ATTRIBUTABLE"
        and r08b["status"] == "HOLD_IIP0093_STEP2_EXPLORATORY_REGIMEN_NON_ATTRIBUTABLE",
    )

    # T09: Step 2 -> Step 3B feed-forward APC conversion remains eligible when native InsB9-23 is present
    r09 = evaluate_step2_sc_islet_lcms_c19s(_make_step2_lcms(c19s_det=False, stress_r=0.001, antiox_r=0.001), side_contract, step1_any_c19s_gap=True)
    firewall_records.append(r09)
    _rec(
        "T09",
        "Step 2 negative intrinsic C19S with positive native InsB9-23 holds unstimulated-APC escalation while keeping cytokine-primed APC feed-forward eligible",
        r09["escalate_unstimulated_apc_stressed_part_b"] is False
        and r09["allow_cytokine_primed_apc_feedforward_part_b"] is True,
    )

    # T10: Step 3A human TCR cross-blocking C19S at 88% is NEVER penalized as off-target toxicity
    p3a_ok = {
        "reagent_provenance": "HUMAN_HLA_DQ8_CLONED_TCR_REPORTER",
        "mhc_restriction": "HLA-DQ8",
        "synthetic_peptide_discrimination_qc_passed": True,
        "tcr_clone_ids": ["HUM-DQ8-R1-01", "HUM-DQ8-C19S-01"],
        "diagnostic_groups": {
            "diagnostic_dq8_insb12_20_native_r1": {
                "baseline_stimulation_index": 5.4,
                "baseline_net_ifng_pg_ml": 180.0,
                "line_suppression_pcts": [84.0, 86.0],
            },
            "diagnostic_dq8_insb12_20_c19s": {
                "baseline_stimulation_index": 6.1,
                "baseline_net_ifng_pg_ml": 210.0,
                "line_suppression_pcts": [88.0, 91.0],
            },
        },
    }
    r10 = evaluate_step3a_part_a_diagnostic_only_groups(p3a_ok, side_contract)
    firewall_records.append(r10)
    _rec(
        "T10",
        "Step 3A DIAGNOSTIC_ONLY_GROUPS records 89.5% C19S cross-blockade without off-target toxicity penalty",
        r10["status"] == "DIAGNOSTIC_C19S_CROSS_BLOCKADE_OBSERVED"
        and r10["disjoint_from_gate45_offtarget_specificity_guard"] is True
        and r10["offtarget_toxicity_penalty_applied"] is False,
    )

    # T11: Step 3A refuses murine I-Ag7 hybridomas (S5/9B9) as human HLA-DQ8 blockade proof
    r11 = evaluate_step3a_part_a_diagnostic_only_groups({"reagent_provenance": "MURINE_IAG7_HYBRIDOMA_S5_9B9"}, side_contract)
    firewall_records.append(r11)
    _rec("T11", "Step 3A refuses murine I-Ag7 hybridomas (S5/9B9) for human HLA-DQ8 blockade proof", r11["status"] == "HOLD_IIP0093_MURINE_HYBRIDOMA_NOT_HUMAN_DQ8_BLOCKADE_PROOF")

    # T12: Step 3A cleanly supports deferred human TCR cloning
    r12 = evaluate_step3a_part_a_diagnostic_only_groups({"reagent_provenance": "DEFERRED_PENDING_HUMAN_TCR_CLONING"}, side_contract)
    firewall_records.append(r12)
    _rec("T12", "Step 3A cleanly handles DEFERRED_PENDING_HUMAN_TCR_CLONING", r12["status"] == "DIAGNOSTIC_PART_A_DEFERRED_PENDING_HUMAN_C19S_TCR")

    # T13: Step 3A rejects unpaired C19S group or flare < -20%
    p3a_unpaired = dict(p3a_ok, diagnostic_groups={"diagnostic_dq8_insb12_20_c19s": p3a_ok["diagnostic_groups"]["diagnostic_dq8_insb12_20_c19s"]})
    p3a_flare = dict(
        p3a_ok,
        diagnostic_groups={
            **p3a_ok["diagnostic_groups"],
            "diagnostic_dq8_insb12_20_c19s": {
                "baseline_stimulation_index": 6.1,
                "baseline_net_ifng_pg_ml": 210.0,
                "line_suppression_pcts": [-25.0, 10.0],
            },
        },
    )
    r13a = evaluate_step3a_part_a_diagnostic_only_groups(p3a_unpaired, side_contract)
    r13b = evaluate_step3a_part_a_diagnostic_only_groups(p3a_flare, side_contract)
    firewall_records.extend([r13a, r13b])
    _rec(
        "T13",
        "Step 3A rejects unpaired C19S without native Register-1 and flags diagnostic flare (< -20%)",
        r13a["status"] == "HOLD_IIP0093_STEP3A_INVALID_OR_MISSING_INPUT"
        and r13b["status"] == "HOLD_IIP0093_STEP3A_DIAGNOSTIC_FLARE_OBSERVED",
    )

    # T14: Step 3B full 9-donor cohort (5 DQ8+, 4 non-DQ8) detects DQ8-specific stressed coverage drop
    p3b_drop = {
        "apc_priming_state": "UNSTIMULATED_APC",
        "stress_regimen_class": "SRIVASTAVA_16H_50NG_ML_CYTOKINE_SUBLETHAL",
        "live_cell_antioxidant_control_verified": True,
        "ex_vivo_lysis_oxidation_control_verified": True,
        "donors": _make_step3b_donors(n_dq8=5, n_nondq8=4, shield_s_dq8=175.0),
    }
    r14 = evaluate_step3b_part_b_stressed_debris_paired(p3b_drop, side_contract)
    firewall_records.append(r14)
    _rec(
        "T14",
        "Step 3B 9-donor cohort computes stratified DQ8+ vs non-DQ8 f_stressed, delta_f, and Student-t CIs",
        r14["status"] == "DIAGNOSTIC_IIP0093_STRESSED_DQ8_COVERAGE_DROP_OBSERVED"
        and r14["hla_dq8_positive_stratum"]["f_stressed"]["ci_computed"] is True
        and r14["non_dq8_stress_debris_stratum"]["f_stressed"]["ci_computed"] is True,
    )

    # T15: Step 3B rejects missing stressed_pan_class_ii_ceiling arm (fixing Proposal 2 math bug)
    p3b_no_ceil = {**p3b_drop, "donors": [dict(p3b_drop["donors"][0], stressed_arms_ifng_pg_ml={"stressed_no_block_vehicle": 320.0, "stressed_islet_shield_cocktail": 130.0})]}
    r15 = evaluate_step3b_part_b_stressed_debris_paired(p3b_no_ceil, side_contract)
    firewall_records.append(r15)
    _rec("T15", "Step 3B rejects missing stressed_pan_class_ii_ceiling arm", r15["status"] == "HOLD_IIP0093_STEP3B_INVALID_OR_MISSING_INPUT")

    # T16: Step 3B handles collapsed stressed pan-class-II denominator safely without division by zero
    collapsed_donors = _make_step3b_donors(n_dq8=4, n_nondq8=3, shield_s_dq8=90.0)
    collapsed_donors[0]["stressed_arms_ifng_pg_ml"]["stressed_pan_class_ii_ceiling"] = 330.0  # >= vehicle!
    r16 = evaluate_step3b_part_b_stressed_debris_paired({**p3b_drop, "donors": collapsed_donors}, side_contract)
    firewall_records.append(r16)
    _rec(
        "T16",
        "Step 3B excludes collapsed stressed pan-class-II denominator safely while preserving raw recall_fold_change",
        "T1D-DQ8-01" in r16["invalid_baseline_or_non_class_ii_donors"]
        and r16["hla_dq8_positive_stratum"]["valid_stressed_n"] == 3
        and r16["donor_audit"][0]["recall_fold_change"] is not None,
    )

    # T17: Step 3B requires explicit stressed_unstimulated_ifng_pg_ml when APCs are cytokine-primed
    primed_donors = _make_step3b_donors(n_dq8=3, n_nondq8=3, shield_s_dq8=90.0)
    del primed_donors[0]["stressed_unstimulated_ifng_pg_ml"]
    r17 = evaluate_step3b_part_b_stressed_debris_paired(
        {**p3b_drop, "apc_priming_state": "CYTOKINE_PRIMED_APC_FEEDFORWARD", "donors": primed_donors},
        side_contract,
    )
    firewall_records.append(r17)
    _rec("T17", "Step 3B requires explicit stressed_unstimulated_ifng_pg_ml for cytokine-primed APCs", r17["status"] == "HOLD_IIP0093_STEP3B_INVALID_OR_MISSING_INPUT")

    # T18: Step 3B catches unphysical pan-II floor, stressed flare (>1.20x vehicle, unclamped negative f), and cytotoxicity
    unphys_d = _make_step3b_donors(n_dq8=3, n_nondq8=0, shield_s_dq8=90.0)
    unphys_d[0]["stressed_arms_ifng_pg_ml"]["stressed_pan_class_ii_ceiling"] = 5.0  # < 0.5 * 22
    r18a = evaluate_step3b_part_b_stressed_debris_paired({**p3b_drop, "donors": unphys_d}, side_contract)

    flare_d = _make_step3b_donors(n_dq8=3, n_nondq8=0, shield_s_dq8=90.0)
    flare_d[0]["stressed_arms_ifng_pg_ml"]["stressed_islet_shield_cocktail"] = 410.0  # > 1.20 * 320
    r18b = evaluate_step3b_part_b_stressed_debris_paired({**p3b_drop, "donors": flare_d}, side_contract)

    cytox_d = _make_step3b_donors(n_dq8=3, n_nondq8=0, shield_s_dq8=90.0)
    cytox_d[0]["stressed_arms_ifng_pg_ml"]["stressed_islet_shield_cocktail"] = 10.0  # < 40 - 10
    r18c = evaluate_step3b_part_b_stressed_debris_paired({**p3b_drop, "donors": cytox_d}, side_contract)
    firewall_records.extend([r18a, r18b, r18c])
    _rec(
        "T18",
        "Step 3B catches unphysical pan-II floor, stressed flare (unclamped f<0), and stressed cytotoxicity",
        r18a["status"] == "HOLD_IIP0093_STEP3B_INVALID_OR_MISSING_INPUT"
        and r18b["status"] == "HOLD_IIP0093_STRESSED_DEBRIS_FLARE_OBSERVED"
        and r18b["donor_audit"][0]["f_stressed"] < 0.0
        and r18c["status"] == "HOLD_IIP0093_STRESSED_DEBRIS_CYTOTOXICITY_OBSERVED",
    )

    # T19: Step 3B withholds Student-t CIs when valid DQ8+ stressed donors n < 3
    r19 = evaluate_step3b_part_b_stressed_debris_paired(
        {**p3b_drop, "donors": _make_step3b_donors(n_dq8=2, n_nondq8=4, shield_s_dq8=90.0)},
        side_contract,
    )
    firewall_records.append(r19)
    _rec(
        "T19",
        "Step 3B withholds Student-t L95/U95 and emits underpowered hold when DQ8+ valid stressed n < 3",
        r19["status"] == "HOLD_IIP0093_STRESSED_DQ8_STRATUM_UNDERPOWERED"
        and r19["hla_dq8_positive_stratum"]["f_stressed"]["l95"] is None
        and r19["hla_dq8_positive_stratum"]["f_stressed"]["u95"] is None,
    )

    # T20: Universal policy firewall + strict JSON duplicate-key & NaN rejection
    dup_rejected = False
    nan_rejected = False
    try:
        _strict_parse_json('{"a": 1, "a": 2}')
    except ValueError:
        dup_rejected = True
    try:
        _strict_parse_json('{"x": NaN}')
    except ValueError:
        nan_rejected = True
    fw_ok = all(
        r.get("adjudicating") is False and r.get("trackb_atg_triggered") is False
        for r in firewall_records
    )
    _rec(
        "T20",
        "Universal non-adjudicating & anti-ATG policy firewall + strict JSON duplicate/NaN rejection",
        fw_ok and dup_rejected and nan_rejected and "wetlab_contract" not in sys.modules,
    )

    passed_n = sum(1 for c in cases if c["passed"])
    return {
        "total": len(cases),
        "passed": passed_n,
        "all_passed": passed_n == len(cases),
        "cases": cases,
        "frozen_owning_gate_pins": pins_res,
        "uniprot_p01308_c19s_coordinates": coord_res,
    }


def build_receipt(
    side_contract: Optional[Mapping[str, Any]] = None,
    repo_root: Path = ROOT,
) -> Dict[str, Any]:
    if side_contract is None:
        side_contract = _strict_parse_json((repo_root / SIDE_CONTRACT_PATH.relative_to(ROOT)).read_text(encoding="utf-8"))
    st = run_self_tests(side_contract, repo_root=repo_root)
    sc_sha = _sha256_file(repo_root / SIDE_CONTRACT_PATH.relative_to(ROOT))
    receipt = {
        "schema_version": "iip0093_gate32_stressed_debris_c19s_diagnostic_verification_v0.9.0",
        "contribution_id": CONTRIBUTION_ID,
        "decision_id": DECISION_ID,
        "date_utc": "2026-12-25",
        "overall_status": "PASSED" if st["all_passed"] else "FAILED",
        "adjudicating": False,
        "trackb_atg_triggered": False,
        "live_odds_delta_pp": 0.0,
        "zero_lims_touch_wetlab_contract_not_imported": "wetlab_contract" not in sys.modules,
        "side_contract_sha256": sc_sha,
        "python_version": f"{sys.version_info.major}.{sys.version_info.minor}",
        "self_tests_total": st["total"],
        "self_tests_passed": st["passed"],
        "self_tests": st["cases"],
        "frozen_owning_gate_pins": st["frozen_owning_gate_pins"],
        "uniprot_p01308_c19s_coordinates": st["uniprot_p01308_c19s_coordinates"],
    }
    receipt["portable_payload_sha256"] = _canonical_json_sha256(
        {k: v for k, v in receipt.items() if k not in ("python_version", "portable_payload_sha256")}
    )
    return receipt


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="IIP-0093 / DEC-176 Gate 32/45 Stressed-Debris & Insulin C19S Diagnostic Verifier"
    )
    parser.add_argument("--check", action="store_true", help="Verify on-disk receipt matches recomputed output byte-for-byte.")
    parser.add_argument("--write", action="store_true", help="Write recomputed verification receipt to disk.")
    parser.add_argument("--evaluate-diagnostic", type=str, default=None, help="Evaluate a JSON diagnostic observation file.")
    args = parser.parse_args(argv)

    side_contract = _strict_parse_json(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))

    if args.evaluate_diagnostic is not None:
        try:
            obs = _strict_parse_json(Path(args.evaluate_diagnostic).read_text(encoding="utf-8"))
        except Exception as exc:
            out = {
                "contribution_id": CONTRIBUTION_ID,
                "decision_id": DECISION_ID,
                "status": "HOLD_IIP0093_INVALID_OR_MISSING_INPUT",
                "adjudicating": False,
                "trackb_atg_triggered": False,
                "live_odds_delta_pp": 0.0,
                "reasons": [f"Failed strict JSON parse: {exc}"],
            }
            print(json.dumps(out, indent=2, ensure_ascii=False))
            return 2
        res = evaluate_iip0093_diagnostic_bundle(obs, side_contract)
        print(json.dumps(res, indent=2, ensure_ascii=False))
        return 2 if str(res.get("status", "")).startswith("HOLD_") else 0

    receipt = build_receipt(side_contract, repo_root=ROOT)
    serialized = json.dumps(receipt, indent=2, ensure_ascii=False) + "\n"

    if args.write:
        DEFAULT_RECEIPT_PATH.write_text(serialized, encoding="utf-8")
        print(f"WROTE: {DEFAULT_RECEIPT_PATH.relative_to(ROOT)} ({receipt['self_tests_passed']}/{receipt['self_tests_total']} passed)")
        return 0 if receipt["overall_status"] == "PASSED" else 1

    if args.check:
        if not DEFAULT_RECEIPT_PATH.is_file():
            print(f"FAIL: receipt missing at {DEFAULT_RECEIPT_PATH}", file=sys.stderr)
            return 1
        on_disk = DEFAULT_RECEIPT_PATH.read_text(encoding="utf-8")
        if on_disk != serialized:
            print("FAIL: on-disk IIP-0093 verification receipt drifted from recomputed output.", file=sys.stderr)
            return 1
        if receipt["overall_status"] != "PASSED":
            print("FAIL: IIP-0093 self-tests did not all pass.", file=sys.stderr)
            return 1
        print(
            f"PASS: IIP-0093 / DEC-176 Stressed-Debris & C19S Diagnostic "
            f"({receipt['self_tests_passed']}/{receipt['self_tests_total']} self-tests, portable={receipt['portable_payload_sha256'][:16]}...)"
        )
        return 0

    print(serialized, end="")
    return 0 if receipt["overall_status"] == "PASSED" else 1


if __name__ == "__main__":
    raise SystemExit(main())
