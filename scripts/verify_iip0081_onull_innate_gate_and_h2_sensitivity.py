#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""
IIP-0081 / DEC-163 / GATE-52 (`GATE-46-ONULL`) / GY-043 (`OFFGRID_GUARD_032`):
Cloak-Free Class-I-Null Open-Arm (`Open-N` / `O-Null-v2` & `Arm-Z-Open-EP`) Innate
NK Cytotoxicity & Macrophage Phagocytosis Companion Gate Verifier, Baseline A10
Reconciliation, and Exact `H2 x phi_inc` Track 2 v2 Sensitivity Replay.

Pure Python stdlib ONLY, ZERO `ast.Assert` nodes, ZERO bare `except:` handlers,
ZERO disk writes during `--check`, strict duplicate-key & non-finite JSON
rejection, deterministic `-B` vs `-O -B` parity, and strict Zero-LIMS-Touch /
immutable Track 2 v2 wave preservation:
  1. Verifies SHA-256 pins of frozen `scripts/wetlab_contract.py`,
     `scripts/rank_islet1_stacks.py`, `scripts/verify_track2_v2_open80.py`,
     `data/extracted/ws7_open80_receipt.json`,
     `data/extracted/ws3_public_section9p1_metadata.json`, and
     `data/extracted/ws6_4a_openv3_results.json` (0-byte untouched).
  2. Audits `data/protocols/blueprint_spec_registry.json`,
     `data/protocols/stage0_master_gate_topology_v0.9.1.json`,
     `docs/GATE-46-FTO-OPEN-TRACK-CLEARANCE-PROTOCOL.md`, and
     `data/graveyard/idea_graveyard_v0.5.json` (`GY-043` / `DEC-163` / `IIP-0081`,
     all 9 verified PMIDs, accurate FTO-13 vs FTO-14 remedy-space bounds).
  3. Reconciles Issue #81 item A10 directly against `ws7_open80_receipt.json`
     (`E3_Earned_3Arm_Locked_ZD/phi_0p50`: `modular_pct = 63.7079` -> `63.71%`,
     `locked_pct = 59.2798` -> `59.28%`; `0.000000 pp` exact replay parity) and
     documents the verified Hurdle-2 ordinal inversion (`Open-N` & `Arm-Z-Open-EP`
     at `H2 = 80%` > Reference Design A at `H2 = 78%`).
  4. Replays frozen `evaluate_earned_track2_v2_portfolio(...)` across
     `H2 in {0.80, 0.78, 0.75, 0.70, 0.65, 0.60, 0.50, 0.40, 0.20, 0.00}` and
     `phi_inc in {0.00, 0.25, 0.50, 0.75, 1.00}` (sequenced jointly against
     `GY-042`'s `PGK1_300` correlation band) for Tier-1 3-Arm Core
     (`E3_Earned_3Arm_Locked_ZD`), Tier-1 2-Arm No-X (`E3_Earned_2Arm_noX_ZD`),
     and Tier-2 5-Arm Staged (`E3_Staged_5Arm_FollowOn_ZD`, shifting both
     `O-Null-v2` and `Arm-Z-Open-EP` together), proving exact monotonicity and
     exact 3-Arm / 2-Arm affine linearity in `H2`.
  5. Provides a fail-closed read-only shadow evaluator (`release_authorizing = False`,
     `authority_scope = "SHADOW_DIAGNOSTIC_ONLY"`, `live_odds_delta_pp = 0.0`)
     for `GATE-52` (`GATE-46-ONULL`), separating non-waivable NK cytotoxicity
     (`n >= 6` CMV-serotyped donors, `>= 2` CMV+, `>= 2` CMV-, paired resting &
     IFN-gamma-primed `<= 15.0%` point / `<= 20.0%` U95), strictly non-waivable
     macrophage phagocytosis (`n >= 3` donors, `<= 10.0%` point / `<= 15.0%` U95),
     and positive-control / B2M-null surface-flow controls from mandatory reportable
     stratifications (`NKG2A+/NKG2C-`, `NKG2C+/NKG2A-`, `CD16+`/`CD16-dim`,
     `CMV+`/`CMV-`, and activating-ligand flow `PVR`/`NECTIN2`/`MICA`/`B7-H3`),
     plus 88 executable internal self-tests. Arm-Z remains on identity hold.

Usage:
  PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/verify_iip0081_onull_innate_gate_and_h2_sensitivity.py --write-receipt
  PYTHONDONTWRITEBYTECODE=1 python3 -O -B scripts/verify_iip0081_onull_innate_gate_and_h2_sensitivity.py --check
  PYTHONDONTWRITEBYTECODE=1 python3 -O -B scripts/verify_iip0081_onull_innate_gate_and_h2_sensitivity.py --evaluate-gate52-record <record.json>
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import re
import sys
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

sys.dont_write_bytecode = True

SCHEMA_VERSION = "iip0081_onull_innate_gate_and_h2_sensitivity_v0.9.1"
DECISION_ID = "DEC-163"
CONTRIBUTION_ID = "IIP-0081"
GATE_ID = "GATE-52"
SUBGATE_ID = "GATE-46-ONULL"
GRAVEYARD_CARD_ID = "GY-043"
GUARDRAIL_ID = "OFFGRID_GUARD_032_CLASS_I_NULL_ZERO_NK_LIGAND_UNGATED"

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
DEFAULT_RECEIPT_REL = "data/extracted/iip0081_onull_innate_gate_and_h2_sensitivity_v0.9.1.json"

# The archived v0.9.1 receipt stays byte-for-byte intact. The current
# replay also records held identity, interpretation limits and extra checks.
# DEC-178 updates four version fields and GY-043 (and DEC-177/176/175/174/173/171 updated GY-043, GY-010, the frontier,
# reconciled CEG v1, and prior GY-043 amendment pins) since DEC-169. The regression suite reconstructs that predecessor byte for byte.
CURRENT_REGISTRY_SHA256 = "7cfcc5e321ac17aba5b696e6f97921d41ef34924e33d056937ee87d84cd2e3c0"
ARCHIVED_RANKER_SHA256 = "80503de41a3cb8dce6cb070feda0cd5c3e586fa44fcb997b20f3b99b8f25cf85"
CURRENT_RANKER_SHA256 = "33da037ac21e7bc9db8755fa3a0e245878eba5974eb76477ab952b72aaa96124"
ARCHIVED_RECEIPT_SHA256 = "50e25965998828573a724bff41dbc80956642998fb0f9e4eadc4f13924e0623a"
CURRENT_RECEIPT_SHA256 = "13249ad3dea1dba5fefb86976a3b20b54a77be70804cb00e377595623f75842c"

FROZEN_SHA256_PINS: Dict[str, str] = {
    "scripts/wetlab_contract.py": "6bb3955530f8f05d3b2e88f7a36c507804ddae2476dd1ebd685e39a945666de2",
    "scripts/rank_islet1_stacks.py": CURRENT_RANKER_SHA256,
    "scripts/verify_track2_v2_open80.py": "8490c7b2ffe1fa9c96b684bb88dedb03fa1dd351fb6faae88f61d737dbe5d61b",
    "data/extracted/ws7_open80_receipt.json": "149d0e38331e2e12f4e45691ef43f184854381a7cd74725f50fc4e468dcef8d9",
    "data/extracted/ws3_public_section9p1_metadata.json": "24582cbe37dd243bc879eb844d41382951940962b8c2ecdd1e9f31abd0af7d7f",
    "data/extracted/ws6_4a_openv3_results.json": "613bc7b28f07bbaddc9cb27c03965f514d10e1d9402ccd56ce17e93c613a34c6",
}

H2_GRID: Tuple[float, ...] = (0.80, 0.78, 0.75, 0.70, 0.65, 0.60, 0.50, 0.40, 0.20, 0.00)
PHI_GRID: Tuple[float, ...] = (0.00, 0.25, 0.50, 0.75, 1.00)

SWEEP_SCENARIO_SPECS: Tuple[Tuple[str, str, str], ...] = (
    ("E3_Earned_3Arm_Locked_ZD", "frozen_deliverable_earned_core_3arm", "scenarios"),
    ("E3_Earned_2Arm_noX_ZD", "frozen_deliverable_earned_core_3arm", "sensitivities"),
    ("E3_Staged_5Arm_FollowOn_ZD", "conditional_staged_follow_on_5arm", "scenarios"),
)

EXPECTED_GY043_PMIDS: Tuple[str, ...] = (
    "34407395",
    "28504668",
    "36170817",
    "39368806",
    "42518355",
    "31767837",
    "37038186",
    "23228393",
    "40757665",
)

GATE52_ELIGIBLE_PRODUCTS = frozenset({"O-Null-v2", "Open-N", "Arm-Z-Open-EP"})
GATE52_VALID_GATE_SOURCES = frozenset({"GATE-52", "GATE-46-ONULL"})
REQUIRED_ACTIVATING_LIGANDS = ("PVR", "NECTIN2", "MICA", "B7-H3")
REQUIRED_NK_SUBSETS = ("NKG2A_POS_NKG2C_NEG", "NKG2C_POS_NKG2A_NEG")
REQUIRED_CD16_SUBSETS = ("CD16_POS", "CD16_DIM")
REQUIRED_CMV_STRATA = ("CMV_POS", "CMV_NEG")

MAX_NK_LYSIS_POINT_PCT = 15.0
MAX_NK_LYSIS_U95_PCT = 20.0
MIN_NK_DONORS = 6
MIN_CMV_POS_DONORS = 3
MIN_CMV_NEG_DONORS = 3
MIN_CMV_STRATUM_PROPORTION_NUMERATOR = 1
MIN_CMV_STRATUM_PROPORTION_DENOMINATOR = 3
MAX_PHAGO_POINT_PCT = 10.0
MAX_PHAGO_U95_PCT = 15.0
MIN_PHAGO_DONORS = 3
MIN_POS_CTRL_LYSIS_PCT = 30.0
VALID_POSITIVE_CONTROL_TARGET_TYPES = frozenset({
    "K562",
    "CYTOKINE_PRIMED_BARE_CLASS_I_NULL_CONTROL",
})
# Existing local OpenIslet engineering flow QC for both fields.
MAX_SURFACE_RESIDUAL_HLA_PCT = 2.0
# IIP-0091 / DEC-174: Diagnostic graded-HOLD thresholds for complement-opsonized phagocytosis
# (non-authorizing diagnostic; NEVER hard-fails on uncalibrated biological elevation).
COMPLEMENT_WATCH_MEAN_PCT = 5.0
COMPLEMENT_GRADED_HOLD_MEAN_PCT = 10.0
COMPLEMENT_GRADED_HOLD_U95_PCT = 15.0
COMPLEMENT_GRADED_HOLD_NHS_MINUS_HIS_PP = 5.0
VALID_ANTI_HLA_SERUM_STATUSES = frozenset({
    "NEGATIVE_SCREENED",
    "DECLARED_LOW_TITER_QUANTIFIED",
    "POSITIVE_QUANTIFIED",
})
VALID_NON_HLA_SERUM_STATUSES = frozenset({
    "NEGATIVE_SCREENED",
    "SCREENED_AND_DECLARED",
    "POSITIVE_QUANTIFIED",
})


def _interpretation_limits() -> Dict[str, Any]:
    """Disclose assumptions separately from numerical decisions."""
    return {
        "mean_u95": {
            "method": "One-sided Student-t bound for the mean",
            "assumptions": "Independent, exchangeable observations and approximate normality",
            "limitation": "Small bounded skewed samples can under-cover. Zero spread does not establish certainty.",
            "synthetic_coverage_pct_at_p100_0p1_else_zero": {"n3": 27.1, "n6": 46.8559},
            "individual_ceiling_implied": False,
        },
        "surface_qc": {
            "basis": "Local OpenIslet engineering flow-cytometry QC",
            "fields": ["surface_hla_abc_pct", "surface_hla_e_pct"],
            "strict_upper_pct": MAX_SURFACE_RESIDUAL_HLA_PCT,
            "gating_isotype_bridge": "Unverified link between positivity definition, reference controls and denominator",
            "external_validation_claimed": False,
        },
        "macrophage_bound_rationale": {
            "retained_limits_pct": {
                "mean_max": MAX_PHAGO_POINT_PCT,
                "u95_max": MAX_PHAGO_U95_PCT,
                "min_donors": MIN_PHAGO_DONORS,
            },
            "historical_reference": (
                "Echoes scripts/wetlab_contract.py:4418 hard bound (10.0%) plus +5.0 pp n=3 Student-t headroom; "
                "companion gates can tighten frozen bounds (as GATE-51 did under DEC-159) and GATE-52 never imports wetlab_contract.py."
            ),
            "estimand_non_equivalence": (
                "GATE-52 enforces per-donor n>=3 Student-t u95 (t_0.95,2/sqrt(3)=1.6859; e.g., [3.6, 4.2, 4.8] yields "
                "t-u95=5.21% vs GATE-51 aggregate z-u95=4.77%) on a CD47-free chassis with an unverified cross-chassis gating/denominator bridge."
            ),
            "prelab_recalibration_policy": (
                "Stated revisable pre-lab engineering bound; recalibrate mean, u95, and/or donor floor via follow-on IIP "
                "once empirical Stage-0 per-donor unopsonized and complement-opsonized Open-N distributions exist."
            ),
            "complement_endpoint_mode": "DIAGNOSTIC_GRADED_HOLD_NON_AUTHORIZING",
            "amended_by": "IIP-0091 / DEC-174",
        },
        "cmv_stratum_bound_rationale": {
            "per_stratum_mean_max_pct": MAX_NK_LYSIS_POINT_PCT,
            "arms_enforced": ["resting_arm", "ifng_primed_arm"],
            "strata_enforced": ["CMV_POS", "CMV_NEG"],
            "donor_balance_floor": {
                "min_cmv_pos_donors": MIN_CMV_POS_DONORS,
                "min_cmv_neg_donors": MIN_CMV_NEG_DONORS,
                "min_each_stratum_proportion": f"{MIN_CMV_STRATUM_PROPORTION_NUMERATOR}/{MIN_CMV_STRATUM_PROPORTION_DENOMINATOR}",
            },
            "biological_basis": (
                "Primary texts (Chimienti 2022 PMID:36170817; Zhang 2025 PMID:39368806) proved CMV+ adaptive NKG2C+ escape "
                "specifically against HLA-E+ targets, whereas uncloaked B2M-/- targets faced active lysis by both 2Adom and "
                "2Cdom donors. Because cloak-free Open-N carries zero surface HLA-E, CMV serostatus remodels missing-self NK "
                "repertoires bidirectionally (NKG2A+ vs self-KIR+/adaptive subsets), motivating symmetric two-sided bounding "
                "of both CMV_POS and CMV_NEG strata across resting and IFN-gamma-primed arms."
            ),
            "per_stratum_u95_policy": (
                "Empirical per-stratum Student-t U95 is computed and reported across all four arm x stratum combinations; "
                "values > 20.0% emit non-failing diagnostic_warnings (DIAGNOSTIC_WATCH_NK_*_STRATUM_U95_EXCEEDS_20.0PCT), "
                "while any blocking per-stratum U95 cutoff is deferred pending Stage-0 empirical variance because df=2 has "
                "t/sqrt(3)=1.6859, 27.1% skewed coverage, and 45-59% false-reject/hold rates on clean n=3+3 lots at SD=5-6%."
            ),
            "residual_within_stratum_heterogeneity_disclosure": (
                "Enforcing per-stratum mean <= 15.0% without a blocking per-stratum U95 closes cross-stratum dilution at any "
                "roster size n, but still allows within-stratum outliers or Zhang-2025 50%-bimodal subclusters to clear with a "
                "diagnostic warning (e.g., n=3 [29, 8, 8] -> mean 15.0%, U95 35.44%; n=6 [24, 24, 24, 6, 6, 6] -> mean 15.0%, "
                "U95 23.11%); reassess once empirical Stage-0 per-donor distributions exist."
            ),
            "prelab_recalibration_policy": (
                "Stated revisable pre-lab engineering bound carried over from the pooled 15.0% NK lysis ceiling; recalibrate "
                "per-stratum thresholds, U95 disposition, and/or donor floors via follow-on IIP once empirical Stage-0 "
                "per-donor CMV-stratified Open-N distributions exist."
            ),
            "amended_by": "IIP-0094 / DEC-177",
        },
        "nk_positive_control_rationale": {
            "min_per_donor_lysis_pct": MIN_POS_CTRL_LYSIS_PCT,
            "allowed_orthogonal_target_types": sorted(VALID_POSITIVE_CONTROL_TARGET_TYPES),
            "one_control_per_donor_precondition": (
                "Primary texts (Parent 2021 PMID:34407395; Bogomiakova 2023 PMID:37038186; Chimienti 2022 PMID:36170817) "
                "establish that IFN-gamma primes target SC-islets rather than NK effectors. One orthogonal positive control "
                "per NK donor (6 conditions on a 6-donor plate) is valid only when resting targets, IFN-gamma-primed targets, "
                "WT comparator, and positive-control targets are co-plated on the same physical run (plate_id) from the same "
                "donor NK effector thaw/aliquot at the matched E:T ratio. Splitting arms across separate days or effector "
                "thaws cannot share a plate_id and would require a multi-plate schema."
            ),
            "sub_floor_disposition": (
                "Any donor positive control < 30.0% emits FAIL_INACTIVE_NK_DONOR_POSITIVE_CONTROL (consistent with T27's "
                "plate-level FAIL_INACTIVE_NK_EFFECTOR_POSITIVE_CONTROL and assay_controls' missing->HOLD / QC-breach->FAIL "
                "invariant) while never silently dropping or excluding that donor from the graft lysis mean."
            ),
            "orthogonal_axis_ceiling": (
                "K562 killing (largely NKG2A/KIR-independent missing-self lysis) validates effector lytic competence rather "
                "than receptor-repertoire potency against cloak-free B2M-/- islets; a K562-competent donor may still be "
                "biologically low-killing on Open-N, so this control screens dead/degraded preparations without turning "
                "donor variability into exclusion."
            ),
            "amended_by": "IIP-0095 / DEC-178",
        },
    }

_STUDENT_T_95_ONE_SIDED_TABLE: Dict[int, float] = {
    1: 6.313752, 2: 2.919986, 3: 2.353363, 4: 2.131847, 5: 2.015048,
    6: 1.943180, 7: 1.894579, 8: 1.859548, 9: 1.833113, 10: 1.812461,
    11: 1.795885, 12: 1.782288, 13: 1.770933, 14: 1.761310, 15: 1.753050,
    16: 1.745884, 17: 1.739607, 18: 1.734064, 19: 1.729133, 20: 1.724718,
    21: 1.720743, 22: 1.717144, 23: 1.713872, 24: 1.710882, 25: 1.708141,
    26: 1.705618, 27: 1.703288, 28: 1.701131, 29: 1.699127, 30: 1.697261,
}


def _student_t_95_one_sided(df: int) -> float:
    if df <= 0:
        return 1.644854
    if df in _STUDENT_T_95_ONE_SIDED_TABLE:
        return _STUDENT_T_95_ONE_SIDED_TABLE[df]
    z = 1.6448536269514722
    v = float(df)
    return (
        z
        + (z**3 + z) / (4.0 * v)
        + (5.0 * z**5 + 16.0 * z**3 + 3.0 * z) / (96.0 * v * v)
        + (3.0 * z**7 + 19.0 * z**5 + 17.0 * z**3 - 15.0 * z) / (384.0 * v**3)
    )


def _empirical_mean_and_u95(vals: Sequence[float]) -> Tuple[float, float]:
    n = len(vals)
    if n and all(v == vals[0] for v in vals):
        return vals[0], vals[0]
    mean_v = sum(vals) / n
    if n < 2:
        return mean_v, mean_v
    var_v = sum((x - mean_v) ** 2 for x in vals) / (n - 1)
    se_v = math.sqrt(var_v / n)
    return mean_v, mean_v + _student_t_95_one_sided(n - 1) * se_v


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"FAIL-CLOSED IIP-0081 ERROR: {msg}")


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    require(path.is_file(), f"Missing required file: {path}")
    return _sha256_bytes(path.read_bytes())


def _no_dup_object_pairs_hook(pairs: Sequence[Tuple[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON object key rejected: {k!r}")
        out[k] = v
    return out


def _reject_non_finite_constant(token: str) -> Any:
    raise ValueError(f"Non-finite JSON constant rejected: {token!r}")


def _load_json_strict_text(raw: str, label: str = "<string>") -> Any:
    try:
        return json.loads(
            raw,
            object_pairs_hook=_no_dup_object_pairs_hook,
            parse_constant=_reject_non_finite_constant,
        )
    except Exception as exc:
        raise ValueError(f"Strict JSON parse failed for {label}: {exc}") from exc


def _load_json_strict(path: Path) -> Any:
    require(path.is_file(), f"Missing JSON file: {path}")
    return _load_json_strict_text(path.read_text(encoding="utf-8"), str(path))


def _is_finite_real(val: Any) -> bool:
    return isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(float(val))


def _is_clean_nonempty_str(val: Any) -> bool:
    return isinstance(val, str) and bool(val.strip()) and val == val.strip()


def _verify_frozen_pins(repo_root: Path) -> Dict[str, Dict[str, Any]]:
    out: Dict[str, Dict[str, Any]] = {}
    for rel, expected in FROZEN_SHA256_PINS.items():
        path = repo_root / rel
        actual = _sha256_file(path)
        require(
            actual == expected,
            f"Frozen pin SHA-256 mismatch for {rel}: actual={actual}, expected={expected}",
        )
        out[rel] = {"sha256": actual, "expected_sha256": expected, "matched": True}
    return out


def _load_ws7_module(repo_root: Path) -> Any:
    script_path = repo_root / "scripts" / "verify_track2_v2_open80.py"
    require(script_path.is_file(), f"Missing frozen Track 2 v2 verifier: {script_path}")
    spec = importlib.util.spec_from_file_location("openislet_ws7_open80_iip0081", script_path)
    require(spec is not None and spec.loader is not None, "Failed to load verify_track2_v2_open80 spec")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def audit_blueprint_and_topology_alignment(repo_root: Path) -> Dict[str, Any]:
    reg = _load_json_strict(repo_root / "data" / "protocols" / "blueprint_spec_registry.json")
    topo = _load_json_strict(repo_root / "data" / "protocols" / "stage0_master_gate_topology_v0.9.1.json")
    g46_md = (repo_root / "docs" / "GATE-46-FTO-OPEN-TRACK-CLEARANCE-PROTOCOL.md").read_text(encoding="utf-8")

    # 1. Registry open-track and reference-track audit
    ot = reg["design_catalog"]["open_track"]
    open_arms_list = list(ot.get("core_public_families", [])) + list(ot.get("track2_v2_staged_followons", []))
    open_by_id = {str(a["canonical_id"]): a for a in open_arms_list}
    require("Open-N" in open_by_id and "Arm-Z-Open-EP" in open_by_id, "Missing Open-N or Arm-Z-Open-EP in registry")

    tier1_arms = [a["canonical_id"] for a in open_arms_list if a.get("tier") == "tier1_locked_core"]
    open_n = open_by_id["Open-N"]
    arm_z = open_by_id["Arm-Z-Open-EP"]
    open_c = open_by_id["Open-C"]
    open_s = open_by_id["Open-S"]
    o_mir = open_by_id["O-miR-Open"]

    open_n_h2 = float(open_n["hurdles_pct"][1])
    arm_z_h2 = float(arm_z["hurdles_pct"][1])
    open_c_h2 = float(open_c["hurdles_pct"][1])
    o_mir_h2 = float(o_mir["hurdles_pct"][1])
    open_s_h2 = float(open_s["hurdles_pct"][1])

    # Reference Design A H2 read dynamically from wave6_canonical_arm_manifest.json (not hardcoded)
    w6_manifest = _load_json_strict(repo_root / "data" / "protocols" / "wave6_canonical_arm_manifest.json")
    design_a_tuple = w6_manifest["design_a_strict_policy"]["wave6_governed_probability_tuple"]
    ref_design_a_h2 = round(float(design_a_tuple[1]) * 100.0, 4)
    ordinal_inversion_confirmed = bool(open_n_h2 > ref_design_a_h2 and arm_z_h2 > ref_design_a_h2)

    open_n_constructs = [str(c) for c in open_n.get("declared_constructs", [])]
    open_n_is_b2m_ciita_null = any("B2M_KO_CIITA_KO" in c for c in open_n_constructs)
    open_n_zero_nk_ligands_confirmed = open_n_is_b2m_ciita_null and not any(
        tok in c.upper() for c in open_n_constructs for tok in ("HLA-E", "HLA_E", "CD47", "HLA-G", "HLA_G", "HLA-C", "HLA_C")
    )

    # 2. GATE-46 protocol FTO-13 / HLA-E / ONULL audit (verifying FTO-13 does NOT ban HLA-E, FTO-14 covers B2M/HLA-II)
    g46_hla_e_count = len(re.findall(r"HLA-E", g46_md, flags=re.I))
    g46_fto13_present = "FTO-13" in g46_md
    g46_fto14_present = "FTO-14" in g46_md

    # 3. Topology audit: GATE-52 required on Open-N & Arm-Z-Open-EP, forbidden on all other 10 arms
    gates_by_id = {str(g["gate_id"]): g for g in topo["gates"]}
    g52_registered = GATE_ID in gates_by_id
    g52_subgates = list(gates_by_id[GATE_ID].get("sub_gates", [])) if g52_registered else []
    arm_mat = topo["arm_applicability_matrix"]

    # Required gates express scope, not an assertion of common phenotype.
    # Audit every applicable product against the existing WS7 declaration.
    required = {key for key, row in arm_mat.items() if GATE_ID in row.get("required_base_gates", [])}
    expected = {
        "Open-N": ("O-Null-v2", "B2M_NULL_CIITA_NULL"),
        "Arm-Z-Open-EP": ("Arm-Z-Open-EP", "MHC1_INTACT_ALLO_EP"),
    }
    require(required == expected.keys(), "Unreviewed or missing GATE-52 applicability")
    require(len(open_by_id) == len(open_arms_list), "Duplicate open arm")
    source = _load_json_strict(repo_root / "data" / "extracted" / "ws7_open80_receipt.json")
    staged = source["earned_track2_v2_iip0073_0076"]["conditional_staged_follow_on_5arm"]["scenarios"]
    audited = {}
    for key in sorted(required):
        pid, state = expected[key]
        item = open_by_id[key]
        ancestry = item.get("inherited_identity")
        tokens = item["declared_constructs"]
        fingerprint = hashlib.sha256(json.dumps(tokens, separators=(",", ":")).encode()).hexdigest()
        require(arm_mat[key]["product_id"] == arm_mat[key]["track2_v2_arm_id"] == item["track2_v2_arm_id"] == pid
                and isinstance(ancestry, Mapping)
                and ancestry.get("model") == "WS7_TRACK2_V2"
                and ancestry.get("product_id") == pid and ancestry.get("immune_state") == state
                and ancestry.get("loci") == ["OSH-1", "OSH-2"]
                and ancestry.get("inherited_edits") == []
                and ancestry.get("companion_regimen") == "OPEN_WEIGHTS_RELEASE_V1_3"
                and ancestry.get("declared_constructs_sha256") == fingerprint
                and len(staged) == 4
                and all(r["arm_marginals"][pid]["declared_constructs"] == tokens for r in staged.values()),
                f"GATE-52 identity mismatch on {key}")
        audited[key] = {"product_id": pid, "ws7_immune_state": state}
    review = arm_z.get("identity_review")
    require(isinstance(review, Mapping) and review.get("status") == "HOLD_UNRESOLVED_INHERITANCE"
            and review.get("comparison_model") == "IIP_0085_CLASS_0"
            and review.get("comparison_arm_id") == "Arm-Z-Open"
            and review.get("comparison_immune_branch") == "B2M_NULL"
            and review.get("comparison_regimen") == "CLASS_0_BIOLOGIC_FREE"
            and type(review.get("additional_credit_pp")) in (int, float) and review["additional_credit_pp"] == 0,
            "GATE-52 unresolved Z inheritance must remain held")
    audited["Arm-Z-Open-EP"]["identity_review"] = dict(review)

    req_on_open_n = GATE_ID in set(arm_mat["Open-N"].get("required_base_gates", []))
    req_on_arm_z = GATE_ID in set(arm_mat["Arm-Z-Open-EP"].get("required_base_gates", []))
    g51_forb_on_open_n = "GATE-51" in set(arm_mat["Open-N"].get("forbidden_gates", []))
    hla_e_in_open_n_forb_mods = any("HLA-E" in str(m).upper() or "HLA_E" in str(m).upper() for m in arm_mat["Open-N"].get("forbidden_modules", []))

    other_10_arms_forbid_g52 = all(
        GATE_ID in set(arm_mat[k].get("forbidden_gates", []))
        and GATE_ID not in set(arm_mat[k].get("required_base_gates", []))
        for k in arm_mat
        if k not in ("Open-N", "Arm-Z-Open-EP")
    )

    audit_ok = bool(
        tier1_arms == ["Open-S", "Open-N", "Open-C"]
        and open_n_h2 == 80.0
        and arm_z_h2 == 80.0
        and open_c_h2 == 82.0
        and o_mir_h2 == 82.0
        and open_s_h2 == 92.0
        and ordinal_inversion_confirmed
        and open_n_zero_nk_ligands_confirmed
        and g46_hla_e_count == 0
        and g46_fto13_present
        and g46_fto14_present
        and g52_registered
        and SUBGATE_ID in g52_subgates
        and req_on_open_n
        and req_on_arm_z
        and g51_forb_on_open_n
        and not hla_e_in_open_n_forb_mods
        and other_10_arms_forbid_g52
    )

    return {
        "gate52_product_identity_audit": audited,
        "tier1_locked_core_arms": tier1_arms,
        "hurdle2_pct_comparison": {
            "Reference_Design_A_HLAE_CD47_G38_G51": ref_design_a_h2,
            "Open-N_O-Null-v2_cloak_free": open_n_h2,
            "Arm-Z-Open-EP_historical_tier2_identity_held": arm_z_h2,
            "Open-C_X-Open-v2_HLA_C": open_c_h2,
            "O-miR-Open_unfused_HLA_G1": o_mir_h2,
            "Open-S_D-Open-v2_autologous": open_s_h2,
        },
        "ordinal_inversion_vs_design_a_confirmed": ordinal_inversion_confirmed,
        "open_n_zero_nk_ligands_confirmed": open_n_zero_nk_ligands_confirmed,
        "gate46_protocol_hla_e_mentions": g46_hla_e_count,
        "gate46_fto13_present": g46_fto13_present,
        "gate46_fto14_present": g46_fto14_present,
        "hla_e_absent_from_open_n_forbidden_modules": not hla_e_in_open_n_forb_mods,
        "gate51_forbidden_on_open_n": g51_forb_on_open_n,
        "gate52_registered_in_master_topology": g52_registered,
        "gate52_subgates": g52_subgates,
        "gate52_required_on_open_n": req_on_open_n,
        "gate52_required_on_arm_z_open_ep": req_on_arm_z,
        "gate52_forbidden_on_other_10_arms": other_10_arms_forbid_g52,
        "alignment_audit_verified": audit_ok,
    }


def audit_gy043_graveyard_entry(repo_root: Path) -> Dict[str, Any]:
    gy_doc = _load_json_strict(repo_root / "data" / "graveyard" / "idea_graveyard_v0.5.json")
    grid = gy_doc.get("graveyard_entries")
    og_block = gy_doc.get("off_grid_molecular_dead_end_guardrails")
    require(isinstance(grid, list) and isinstance(og_block, Mapping), "Invalid graveyard JSON structure")
    guardrails = og_block.get("guardrails")
    require(isinstance(guardrails, list), "Missing guardrails list")

    errors: List[str] = []
    if len(grid) != 10:
        errors.append(f"Expected 10 grid rules, got {len(grid)}")
    if len(guardrails) < 33:
        errors.append(f"Expected >= 33 off-grid guardrails (through GY-043), got {len(guardrails)}")

    latest_dec = str(og_block.get("latest_update_decision_id", ""))
    contrib_str = str(og_block.get("contribution_id", ""))
    dec_nums = [int(m.group(1)) for m in re.finditer(r"(?<![A-Za-z0-9])DEC[_-](\d+)(?![0-9])", latest_dec)]
    if not dec_nums or max(dec_nums) < 163:
        errors.append(f"Parent latest_update_decision_id={latest_dec!r} must be >= DEC-163")
    if CONTRIBUTION_ID not in contrib_str:
        errors.append(f"Parent contribution_id={contrib_str!r} must include {CONTRIBUTION_ID}")

    card_ids = [str(g.get("graveyard_card_id", "")) for g in guardrails]
    guardrail_ids = [str(g.get("guardrail_id", "")) for g in guardrails]
    if len(card_ids) != len(set(card_ids)):
        errors.append("Duplicate graveyard_card_id detected")
    if len(guardrail_ids) != len(set(guardrail_ids)):
        errors.append("Duplicate guardrail_id detected")

    matches = [g for g in guardrails if g.get("graveyard_card_id") == GRAVEYARD_CARD_ID]
    gy043 = matches[0] if len(matches) == 1 else None
    if len(matches) != 1:
        errors.append(f"Expected exactly 1 {GRAVEYARD_CARD_ID} entry, found {len(matches)}")
    else:
        if gy043.get("guardrail_id") != GUARDRAIL_ID:
            errors.append(f"Unexpected guardrail_id: {gy043.get('guardrail_id')!r}")
        if gy043.get("severity_level") != "WARN":
            errors.append(f"Severity must be WARN, got {gy043.get('severity_level')!r}")
        if gy043.get("contribution_id") != CONTRIBUTION_ID:
            errors.append(f"contribution_id mismatch: {gy043.get('contribution_id')!r}")
        if gy043.get("decision_id") != DECISION_ID:
            errors.append(f"decision_id mismatch: {gy043.get('decision_id')!r}")
        if gy043.get("gate_id") != GATE_ID:
            errors.append(f"gate_id must be {GATE_ID}, got {gy043.get('gate_id')!r}")
        if gy043.get("status") != "REVOCABLE_PRECAUTIONARY_WARN_ZERO_SCORING_PENALTY":
            errors.append(f"Unexpected status: {gy043.get('status')!r}")
        pmids = [str(x) for x in (gy043.get("pmids") or [])]
        if len(pmids) != len(EXPECTED_GY043_PMIDS) or set(pmids) != set(EXPECTED_GY043_PMIDS):
            errors.append(f"GY-043 PMIDs mismatch: {pmids} vs {EXPECTED_GY043_PMIDS}")
        summary = str(gy043.get("summary", ""))
        for tok in ("GATE-52", "GATE-46-ONULL", "FTO-13", "FTO-14", "GY-009", "GY-037", "GY-041", "GY-042", "OQ-021", "63.7079", "59.2798"):
            if tok not in summary:
                errors.append(f"GY-043 summary missing required token {tok!r}")

    return {
        "graveyard_grid_count": len(grid),
        "graveyard_off_grid_count": len(guardrails),
        "graveyard_total_count": len(grid) + len(guardrails),
        "parent_latest_update_decision_id": latest_dec,
        "parent_contribution_id_includes_iip0081": CONTRIBUTION_ID in contrib_str,
        "all_off_grid_ids_unique": len(card_ids) == len(set(card_ids)) and len(guardrail_ids) == len(set(guardrail_ids)),
        "gy043_present": gy043 is not None,
        "gy043_guardrail_id": gy043.get("guardrail_id") if gy043 else None,
        "gy043_severity_level": gy043.get("severity_level") if gy043 else None,
        "gy043_pmids": list(gy043.get("pmids") or []) if gy043 else [],
        "errors": errors,
        "gy043_audit_verified": len(errors) == 0,
    }


def replay_h2_x_phi_sensitivity_and_a10_reconciliation(repo_root: Path) -> Dict[str, Any]:
    ws7_mod = _load_ws7_module(repo_root)
    ws6_ing = ws7_mod.ingest_and_verify_ws6_4a_json(repo_root / "data" / "extracted" / "ws6_4a_openv3_results.json")
    h4_1b = ws6_ing["recomputed_h4_distributions"]["4R_TwoGate_c4u0p960__model_1b_plus_4a"]
    receipt = _load_json_strict(repo_root / "data" / "extracted" / "ws7_open80_receipt.json")
    earned_root = receipt["earned_track2_v2_iip0073_0076"]

    # Explicit Issue #81 A10 reconciliation directly from ws7_open80_receipt.json
    e3_3arm_phi50_disk = earned_root["frozen_deliverable_earned_core_3arm"]["scenarios"]["E3_Earned_3Arm_Locked_ZD"]["phi_0p50"]
    e3_2arm_phi50_disk = earned_root["frozen_deliverable_earned_core_3arm"]["sensitivities"]["E3_Earned_2Arm_noX_ZD"]["phi_0p50"]
    e3_5arm_phi50_disk = earned_root["conditional_staged_follow_on_5arm"]["scenarios"]["E3_Staged_5Arm_FollowOn_ZD"]["phi_0p50"]

    a10_reconciliation = {
        "e3_3arm_phi_0p50_receipt_modular_pct_4dp": float(e3_3arm_phi50_disk["modular_pct"]),
        "e3_3arm_phi_0p50_receipt_locked_pct_4dp": float(e3_3arm_phi50_disk["locked_pct"]),
        "e3_3arm_phi_0p50_published_2dp": {
            "modular_pct": round(float(e3_3arm_phi50_disk["modular_pct"]), 2),
            "locked_pct": round(float(e3_3arm_phi50_disk["locked_pct"]), 2),
        },
        "e3_2arm_nox_phi_0p50_receipt_modular_pct_4dp": float(e3_2arm_phi50_disk["modular_pct"]),
        "e3_2arm_nox_phi_0p50_receipt_locked_pct_4dp": float(e3_2arm_phi50_disk["locked_pct"]),
        "e3_5arm_staged_phi_0p50_receipt_modular_pct_4dp": float(e3_5arm_phi50_disk["modular_pct"]),
        "e3_5arm_staged_phi_0p50_receipt_locked_pct_4dp": float(e3_5arm_phi50_disk["locked_pct"]),
        "published_63p71_59p28_reconciles_exact_2dp": (
            round(float(e3_3arm_phi50_disk["modular_pct"]), 2) == 63.71
            and round(float(e3_3arm_phi50_disk["locked_pct"]), 2) == 59.28
        ),
        "a10_resolution_note": (
            "Published Tier-1 3-Arm Core 63.71% modular / 59.28% locked reconciles exactly to "
            "ws7_open80_receipt.json E3_Earned_3Arm_Locked_ZD/phi_0p50 (modular_pct=63.7079, locked_pct=59.2798); "
            "literal string search for '59.28' / '63.71' missed the 4-decimal-place floats."
        ),
    }

    scenarios_out: Dict[str, Any] = {}
    all_baseline_parity_ok = True
    all_h2_monotone_ok = True
    all_phi_monotone_ok = True
    affine_linearity_ok = True

    for code, tier_key, container_key in SWEEP_SCENARIO_SPECS:
        sc = earned_root[tier_key][container_key][code]
        arm_names = list(sc["arm_names"])
        arm_map = sc["arm_marginals"]
        regimen = str(sc["drug_regimen"])
        drugs = list(sc["declared_drugs"])
        ceilings = dict(sc["ceilings"])

        grid_rows: Dict[str, Any] = {}
        mod50_by_h2: List[Tuple[float, float]] = []
        lck50_by_h2: List[Tuple[float, float]] = []

        for h2 in H2_GRID:
            h2_key = f"h2_{h2:.2f}".replace(".", "p")
            arms: List[Dict[str, Any]] = []
            shifted_arms: List[str] = []
            for nm in arm_names:
                row = json.loads(json.dumps(arm_map[nm]))
                row["name"] = nm
                if nm in ("O-Null-v2", "Arm-Z-Open-EP"):
                    row["h2"] = float(h2)
                    row["delta_attribution"]["h2"]["delta"] = round(float(h2) - 0.80, 8)
                    shifted_arms.append(nm)
                arms.append(row)

            phi_map: Dict[str, Dict[str, float]] = {}
            mod_phi_seq: List[float] = []
            lck_phi_seq: List[float] = []
            for phi in PHI_GRID:
                pkey = f"phi_{phi:.2f}".replace(".", "p")
                out = ws7_mod.evaluate_earned_track2_v2_portfolio(
                    scenario_id=f"IIP0081_{code}_{h2_key}_{pkey}",
                    arms=arms,
                    route_names=h4_1b["routes"],
                    d4_route=h4_1b["d_route"],
                    drug_regimen=regimen,
                    declared_drugs=drugs,
                    phi_inc=float(phi),
                    phi_c=0.25,
                    enforce_pre_g48_allo_r4_hold=True,
                    **ceilings,
                )
                m_ex = float(out["modular_exact_pct"])
                l_ex = float(out["locked_exact_pct"])
                mod_phi_seq.append(m_ex)
                lck_phi_seq.append(l_ex)
                phi_map[pkey] = {
                    "phi_inc": float(phi),
                    "modular_pct": float(out["modular_pct"]),
                    "modular_exact_pct": round(m_ex, 8),
                    "locked_pct": float(out["locked_pct"]),
                    "locked_exact_pct": round(l_ex, 8),
                }
            # R2-OPEN-05: Monotone non-increasing in phi_inc for BOTH modular and locked across all H2 & scenarios
            if not all(mod_phi_seq[i] >= mod_phi_seq[i + 1] - 1e-12 for i in range(len(mod_phi_seq) - 1)):
                all_phi_monotone_ok = False
            if not all(lck_phi_seq[i] >= lck_phi_seq[i + 1] - 1e-12 for i in range(len(lck_phi_seq) - 1)):
                all_phi_monotone_ok = False

            mod50_by_h2.append((h2, phi_map["phi_0p50"]["modular_exact_pct"]))
            lck50_by_h2.append((h2, phi_map["phi_0p50"]["locked_exact_pct"]))
            grid_rows[h2_key] = {
                "h2_cloak_free": float(h2),
                "shifted_arms": shifted_arms,
                "phi_sweep": phi_map,
            }

        # Verify exact 0.000000 pp baseline parity at H2=0.80 for phi=0.25 and phi=0.50 against frozen receipt
        for pk in ("phi_0p25", "phi_0p50"):
            rec_m = float(sc[pk]["modular_pct"])
            rec_l = float(sc[pk]["locked_pct"])
            rep_m = grid_rows["h2_0p80"]["phi_sweep"][pk]["modular_pct"]
            rep_l = grid_rows["h2_0p80"]["phi_sweep"][pk]["locked_pct"]
            if abs(rec_m - rep_m) > 1e-9 or abs(rec_l - rep_l) > 1e-9:
                all_baseline_parity_ok = False

        # R2-OPEN-05: Monotone non-increasing as H2 decreases across ALL 5 phi values and BOTH modular & locked
        h2_keys_ordered = [f"h2_{h2:.2f}".replace(".", "p") for h2 in H2_GRID]
        for phi in PHI_GRID:
            pkey = f"phi_{phi:.2f}".replace(".", "p")
            for mode_k in ("modular_exact_pct", "locked_exact_pct"):
                seq = [grid_rows[hk]["phi_sweep"][pkey][mode_k] for hk in h2_keys_ordered]
                if not all(seq[i] >= seq[i + 1] - 1e-12 for i in range(len(seq) - 1)):
                    all_h2_monotone_ok = False

        # Compute single-rounded deltas vs H2=0.80 at phi=0.50
        base_m50 = grid_rows["h2_0p80"]["phi_sweep"]["phi_0p50"]["modular_exact_pct"]
        base_l50 = grid_rows["h2_0p80"]["phi_sweep"]["phi_0p50"]["locked_exact_pct"]
        for h2_key, row in grid_rows.items():
            m50 = row["phi_sweep"]["phi_0p50"]["modular_exact_pct"]
            l50 = row["phi_sweep"]["phi_0p50"]["locked_exact_pct"]
            row["delta_vs_h2_0p80_at_phi_0p50_modular_pp"] = round(m50 - base_m50, 4)
            row["delta_vs_h2_0p80_at_phi_0p50_locked_pp"] = round(l50 - base_l50, 4)

        # Single-arm H2 variation (3-Arm Core and 2-Arm No-X) must be strictly affine in H2 across ALL phi & modular/locked (20 series); 5-Arm is nonlinear (None)
        raw_slope_0p10_mod = grid_rows["h2_0p70"]["phi_sweep"]["phi_0p50"]["modular_exact_pct"] - base_m50
        raw_slope_0p10_lck = grid_rows["h2_0p70"]["phi_sweep"]["phi_0p50"]["locked_exact_pct"] - base_l50
        slope_per_0p10_mod = round(raw_slope_0p10_mod, 4)
        slope_per_0p10_lck = round(raw_slope_0p10_lck, 4)
        max_affine_err: Optional[float] = None
        if code in ("E3_Earned_3Arm_Locked_ZD", "E3_Earned_2Arm_noX_ZD"):
            err_acc = 0.0
            for phi in PHI_GRID:
                pkey = f"phi_{phi:.2f}".replace(".", "p")
                for mode_k in ("modular_exact_pct", "locked_exact_pct"):
                    y_hi = grid_rows["h2_0p80"]["phi_sweep"][pkey][mode_k]
                    y_lo = grid_rows["h2_0p00"]["phi_sweep"][pkey][mode_k]
                    slope_exact = (y_hi - y_lo) / 0.80
                    for h2_val, hk in zip(H2_GRID, h2_keys_ordered):
                        y_val = grid_rows[hk]["phi_sweep"][pkey][mode_k]
                        pred = y_hi - slope_exact * (0.80 - h2_val)
                        err_acc = max(err_acc, abs(y_val - pred))
            if err_acc > 1e-6:
                affine_linearity_ok = False
            max_affine_err = round(err_acc, 9)

        scenarios_out[code] = {
            "arm_names": arm_names,
            "slope_per_minus_0p10_h2_at_phi_0p50_modular_pp": slope_per_0p10_mod,
            "slope_per_minus_0p10_h2_at_phi_0p50_locked_pp": slope_per_0p10_lck,
            "_raw_slope_0p10_mod": raw_slope_0p10_mod,
            "single_arm_affine_max_err_pp": max_affine_err,
            "ordinal_cap_h2_0p78_phi_0p50": {
                "modular_pct": grid_rows["h2_0p78"]["phi_sweep"]["phi_0p50"]["modular_pct"],
                "locked_pct": grid_rows["h2_0p78"]["phi_sweep"]["phi_0p50"]["locked_pct"],
                "delta_modular_pp": grid_rows["h2_0p78"]["delta_vs_h2_0p80_at_phi_0p50_modular_pp"],
                "delta_locked_pp": grid_rows["h2_0p78"]["delta_vs_h2_0p80_at_phi_0p50_locked_pp"],
            },
            "joint_stress_h2_0p60_phi_0p75": {
                "modular_pct": grid_rows["h2_0p60"]["phi_sweep"]["phi_0p75"]["modular_pct"],
                "locked_pct": grid_rows["h2_0p60"]["phi_sweep"]["phi_0p75"]["locked_pct"],
                "delta_vs_baseline_modular_pp": round(
                    grid_rows["h2_0p60"]["phi_sweep"]["phi_0p75"]["modular_exact_pct"] - base_m50, 4
                ),
                "delta_vs_baseline_locked_pp": round(
                    grid_rows["h2_0p60"]["phi_sweep"]["phi_0p75"]["locked_exact_pct"] - base_l50, 4
                ),
            },
            "h2_grid": grid_rows,
        }

    nox_to_3arm_slope_ratio = round(
        abs(scenarios_out["E3_Earned_2Arm_noX_ZD"]["_raw_slope_0p10_mod"])
        / abs(scenarios_out["E3_Earned_3Arm_Locked_ZD"]["_raw_slope_0p10_mod"]),
        4,
    )
    for sc_obj in scenarios_out.values():
        sc_obj.pop("_raw_slope_0p10_mod", None)

    return {
        "a10_baseline_reconciliation": a10_reconciliation,
        "h2_grid": list(H2_GRID),
        "phi_grid": list(PHI_GRID),
        "nox_to_3arm_h2_sensitivity_ratio": nox_to_3arm_slope_ratio,
        "all_baseline_parity_verified": all_baseline_parity_ok,
        "all_h2_monotone_verified": all_h2_monotone_ok,
        "all_phi_monotone_verified": all_phi_monotone_ok,
        "single_arm_affine_linearity_verified": affine_linearity_ok,
        "scenarios": scenarios_out,
    }


def _validate_pct_pair(
    container: Mapping[str, Any],
    point_key: str,
    u95_key: str,
    *,
    max_point: float,
    max_u95: float,
    tag: str,
    fail_reasons: List[str],
    hold_reasons: List[str],
) -> Tuple[Optional[float], Optional[float]]:
    # Missing evidence must never suppress a failure in another observation.
    def scalar(key: str, kind: str, limit: float) -> Optional[float]:
        value = container.get(key)
        if value is None:
            hold_reasons.append(f"HOLD_{tag}_MISSING_{key.upper()}")
            return None
        if not _is_finite_real(value):
            fail_reasons.append(f"FAIL_{tag}_NON_FINITE_OR_INVALID_TYPE")
            return None
        value = float(value)
        if not 0.0 <= value <= 100.0:
            fail_reasons.append(f"FAIL_{tag}_PERCENT_OUT_OF_RANGE")
        if value > limit:
            fail_reasons.append(f"FAIL_{tag}_{kind}_EXCEEDS_{limit:.1f}PCT")
        return value

    point = scalar(point_key, "POINT", max_point)
    upper = scalar(u95_key, "U95", max_u95)
    if point is not None and upper is not None and upper < point:
        fail_reasons.append(f"FAIL_{tag}_INVERTED_U95_LT_POINT")
    return point, upper


def evaluate_gate52_onull_innate_record(record: Mapping[str, Any]) -> Dict[str, Any]:
    """Fail-closed read-only shadow evaluator for GATE-52 (GATE-46-ONULL).

    Never authorizes clinical release (`release_authorizing = False`,
    `authority_scope = 'SHADOW_DIAGNOSTIC_ONLY'`, `live_odds_delta_pp = 0.0`).
    """
    fail_reasons: List[str] = []
    hold_reasons: List[str] = []
    diagnostic_warnings: List[str] = []

    if not isinstance(record, Mapping):
        return {
            "gate_id": GATE_ID,
            "subgate_id": SUBGATE_ID,
            "decision": "FAIL_MALFORMED_RECORD",
            "interpretation_limits": _interpretation_limits(),
            "passed": False,
            "promotion_authorized": False,
            "release_authorizing": False,
            "authority_scope": "SHADOW_DIAGNOSTIC_ONLY",
            "live_odds_delta_pp": 0.0,
            "gy043_auto_revoked": False,
            "fail_reasons": ["FAIL_RECORD_NOT_MAPPING"],
            "hold_reasons": [],
        }

    # 1. Gate source, product identity, and lot binding
    gate_source = record.get("gate_source", GATE_ID)
    if not _is_clean_nonempty_str(gate_source) or gate_source not in GATE52_VALID_GATE_SOURCES:
        fail_reasons.append(f"FAIL_INVALID_GATE_SOURCE ({gate_source!r})")

    product_id = record.get("product_id")
    if not _is_clean_nonempty_str(product_id):
        fail_reasons.append("FAIL_MISSING_OR_INVALID_PRODUCT_ID")
    elif product_id not in GATE52_ELIGIBLE_PRODUCTS:
        fail_reasons.append(f"FAIL_INELIGIBLE_PRODUCT_FOR_GATE52 ({product_id!r})")
    elif product_id == "Arm-Z-Open-EP":
        # Keep Gate 52 applicable and report every observed failure. A
        # coherent synthetic summary cannot resolve the identity conflict.
        hold_reasons.append("HOLD_GATE52_UNRESOLVED_ARM_Z_INHERITANCE")

    lot_id = record.get("lot_id")
    if not _is_clean_nonempty_str(lot_id):
        fail_reasons.append("FAIL_MISSING_OR_INVALID_LOT_ID")

    for wk in ("waiver_requested", "waived"):
        if wk in record and record[wk] is not False:
            fail_reasons.append(f"FAIL_TOPLEVEL_WAIVER_FORBIDDEN_OR_INVALID_TYPE ({wk}={record[wk]!r})")

    # 2. Primary human NK cytotoxicity panel (n >= 6 unique CMV-serotyped donors; >= 3 CMV+, >= 3 CMV-,
    #    each >= 1/3 of roster; resting + IFN-gamma primed pooled and per-stratum CMV mean <= 15.0%)
    nk = record.get("nk_cytotoxicity")
    nk_plate_id: Any = None
    nk_donor_count = 0
    nk_donor_ids: set[str] = set()
    has_nk_donor_roster = False
    cmv_pos_count = 0
    cmv_neg_count = 0
    cmv_pos_rest_vals: List[float] = []
    cmv_neg_rest_vals: List[float] = []
    cmv_pos_primed_vals: List[float] = []
    cmv_neg_primed_vals: List[float] = []
    r_pt: Optional[float] = None
    r_u95: Optional[float] = None
    p_pt: Optional[float] = None
    p_u95: Optional[float] = None
    r_cmv_pos_pt: Optional[float] = None
    r_cmv_neg_pt: Optional[float] = None
    r_cmv_pos_u95: Optional[float] = None
    r_cmv_neg_u95: Optional[float] = None
    p_cmv_pos_pt: Optional[float] = None
    p_cmv_neg_pt: Optional[float] = None
    p_cmv_pos_u95: Optional[float] = None
    p_cmv_neg_u95: Optional[float] = None
    if not isinstance(nk, Mapping):
        hold_reasons.append("HOLD_MISSING_NK_CYTOTOXICITY_BLOCK")
    else:
        for wk in ("waiver_requested", "waived"):
            if wk in nk and nk[wk] is not False:
                fail_reasons.append(f"FAIL_NK_CYTOTOXICITY_WAIVER_FORBIDDEN_ON_GATE52 ({wk}={nk[wk]!r})")
        nk_lot = nk.get("lot_id")
        if not _is_clean_nonempty_str(nk_lot) or (isinstance(lot_id, str) and nk_lot != lot_id):
            fail_reasons.append("FAIL_NK_LOT_ID_MISSING_OR_MISMATCH")
        nk_pid = nk.get("product_id")
        if not _is_clean_nonempty_str(nk_pid) or (isinstance(product_id, str) and nk_pid != product_id):
            fail_reasons.append("FAIL_NK_PRODUCT_ID_MISSING_OR_MISMATCH")
        nk_plate_id = nk.get("plate_id")
        if nk_plate_id is None:
            hold_reasons.append("HOLD_MISSING_NK_PLATE_ID")
        elif not _is_clean_nonempty_str(nk_plate_id):
            fail_reasons.append("FAIL_INVALID_NK_PLATE_ID")
        donors = nk.get("donors")
        donor_rest_vals: List[float] = []
        donor_primed_vals: List[float] = []
        if not isinstance(donors, list) or len(donors) == 0:
            hold_reasons.append("HOLD_MISSING_NK_DONOR_ROSTER")
        else:
            seen_ids: set[str] = set()
            for idx, d in enumerate(donors):
                if not isinstance(d, Mapping):
                    fail_reasons.append(f"FAIL_NK_DONOR_{idx}_NOT_MAPPING")
                    continue
                did = d.get("donor_id")
                if not _is_clean_nonempty_str(did):
                    fail_reasons.append(f"FAIL_NK_DONOR_{idx}_INVALID_ID")
                    continue
                if did in seen_ids:
                    fail_reasons.append(f"FAIL_DUPLICATE_NK_DONOR_ID ({did!r})")
                    continue
                seen_ids.add(did)
                cmv = d.get("cmv_status")
                if cmv == "CMV_POS":
                    cmv_pos_count += 1
                elif cmv == "CMV_NEG":
                    cmv_neg_count += 1
                else:
                    fail_reasons.append(f"FAIL_NK_DONOR_{idx}_INVALID_CMV_STATUS ({cmv!r})")
                for arm_k, bucket in (("resting_lysis_pct", donor_rest_vals), ("ifng_primed_lysis_pct", donor_primed_vals)):
                    val = d.get(arm_k)
                    if val is None:
                        hold_reasons.append(f"HOLD_NK_DONOR_{idx}_MISSING_{arm_k.upper()}")
                    elif not _is_finite_real(val) or not (0.0 <= float(val) <= 100.0):
                        fail_reasons.append(f"FAIL_NK_DONOR_{idx}_INVALID_{arm_k.upper()}")
                    else:
                        vf = float(val)
                        bucket.append(vf)
                        if arm_k == "resting_lysis_pct":
                            if cmv == "CMV_POS":
                                cmv_pos_rest_vals.append(vf)
                            elif cmv == "CMV_NEG":
                                cmv_neg_rest_vals.append(vf)
                        elif arm_k == "ifng_primed_lysis_pct":
                            if cmv == "CMV_POS":
                                cmv_pos_primed_vals.append(vf)
                            elif cmv == "CMV_NEG":
                                cmv_neg_primed_vals.append(vf)
            nk_donor_count = len(seen_ids)
            nk_donor_ids = set(seen_ids)
            has_nk_donor_roster = True
            if nk_donor_count < MIN_NK_DONORS:
                hold_reasons.append(f"HOLD_NK_UNDERPOWERED_DONORS ({nk_donor_count} < {MIN_NK_DONORS})")
            if cmv_pos_count < MIN_CMV_POS_DONORS:
                hold_reasons.append(f"HOLD_NK_INSUFFICIENT_CMV_POS_DONORS ({cmv_pos_count} < {MIN_CMV_POS_DONORS})")
            if cmv_neg_count < MIN_CMV_NEG_DONORS:
                hold_reasons.append(f"HOLD_NK_INSUFFICIENT_CMV_NEG_DONORS ({cmv_neg_count} < {MIN_CMV_NEG_DONORS})")
            if nk_donor_count > 0:
                if MIN_CMV_STRATUM_PROPORTION_DENOMINATOR * cmv_pos_count < MIN_CMV_STRATUM_PROPORTION_NUMERATOR * nk_donor_count:
                    hold_reasons.append(
                        f"HOLD_NK_CMV_POS_PROPORTION_BELOW_ONE_THIRD ({cmv_pos_count}/{nk_donor_count} < 1/3)"
                    )
                if MIN_CMV_STRATUM_PROPORTION_DENOMINATOR * cmv_neg_count < MIN_CMV_STRATUM_PROPORTION_NUMERATOR * nk_donor_count:
                    hold_reasons.append(
                        f"HOLD_NK_CMV_NEG_PROPORTION_BELOW_ONE_THIRD ({cmv_neg_count}/{nk_donor_count} < 1/3)"
                    )

        resting = nk.get("resting_arm")
        r_pt = None
        r_u95 = None
        if not isinstance(resting, Mapping):
            hold_reasons.append("HOLD_MISSING_NK_RESTING_ARM")
        else:
            r_pt, r_u95 = _validate_pct_pair(
                resting, "mean_lysis_pct", "u95_lysis_pct",
                max_point=MAX_NK_LYSIS_POINT_PCT, max_u95=MAX_NK_LYSIS_U95_PCT,
                tag="NK_RESTING", fail_reasons=fail_reasons, hold_reasons=hold_reasons,
            )
        if len(donor_rest_vals) == nk_donor_count and nk_donor_count >= 2:
            emp_r, emp_r_u95 = _empirical_mean_and_u95(donor_rest_vals)
            if emp_r > MAX_NK_LYSIS_POINT_PCT + 1e-9:
                fail_reasons.append(f"FAIL_NK_RESTING_EMPIRICAL_MEAN_EXCEEDS_{MAX_NK_LYSIS_POINT_PCT:.1f}PCT ({emp_r:.2f}%)")
            if r_pt is not None and abs(r_pt - emp_r) > 0.10:
                fail_reasons.append(f"FAIL_NK_RESTING_MEAN_DISAGREES_WITH_DONORS (reported={r_pt:.2f} vs empirical={emp_r:.2f})")
            if emp_r_u95 > MAX_NK_LYSIS_U95_PCT + 1e-9:
                fail_reasons.append(f"FAIL_NK_RESTING_EMPIRICAL_U95_EXCEEDS_{MAX_NK_LYSIS_U95_PCT:.1f}PCT ({emp_r_u95:.2f}%)")
            if r_u95 is not None and r_u95 + 0.15 < emp_r_u95:
                fail_reasons.append(f"FAIL_NK_RESTING_REPORTED_U95_BELOW_EMPIRICAL_T95 (reported={r_u95:.2f} vs empirical={emp_r_u95:.2f})")

        primed = nk.get("ifng_primed_arm")
        p_pt = None
        p_u95 = None
        if not isinstance(primed, Mapping):
            hold_reasons.append("HOLD_MISSING_NK_IFNG_PRIMED_ARM")
        else:
            p_pt, p_u95 = _validate_pct_pair(
                primed, "mean_lysis_pct", "u95_lysis_pct",
                max_point=MAX_NK_LYSIS_POINT_PCT, max_u95=MAX_NK_LYSIS_U95_PCT,
                tag="NK_IFNG_PRIMED", fail_reasons=fail_reasons, hold_reasons=hold_reasons,
            )
        if len(donor_primed_vals) == nk_donor_count and nk_donor_count >= 2:
            emp_p, emp_p_u95 = _empirical_mean_and_u95(donor_primed_vals)
            if emp_p > MAX_NK_LYSIS_POINT_PCT + 1e-9:
                fail_reasons.append(f"FAIL_NK_IFNG_PRIMED_EMPIRICAL_MEAN_EXCEEDS_{MAX_NK_LYSIS_POINT_PCT:.1f}PCT ({emp_p:.2f}%)")
            if p_pt is not None and abs(p_pt - emp_p) > 0.10:
                fail_reasons.append(f"FAIL_NK_IFNG_PRIMED_MEAN_DISAGREES_WITH_DONORS (reported={p_pt:.2f} vs empirical={emp_p:.2f})")
            if emp_p_u95 > MAX_NK_LYSIS_U95_PCT + 1e-9:
                fail_reasons.append(f"FAIL_NK_IFNG_PRIMED_EMPIRICAL_U95_EXCEEDS_{MAX_NK_LYSIS_U95_PCT:.1f}PCT ({emp_p_u95:.2f}%)")
            if p_u95 is not None and p_u95 + 0.15 < emp_p_u95:
                fail_reasons.append(f"FAIL_NK_IFNG_PRIMED_REPORTED_U95_BELOW_EMPIRICAL_T95 (reported={p_u95:.2f} vs empirical={emp_p_u95:.2f})")

        # IIP-0094 / DEC-177: Symmetric two-sided per-stratum CMV empirical mean <= 15.0%
        # across both resting and IFN-gamma-primed arms (enforced at expected_count >= 1 so
        # underpowered or partial-missing rosters never downgrade a stratum breach to HOLD).
        def _eval_cmv_stratum(
            vals: List[float], expected_count: int, arm_tag: str, stratum_tag: str
        ) -> Tuple[Optional[float], Optional[float]]:
            if expected_count <= 0 or not vals:
                return None, None
            if len(vals) == expected_count:
                raw_mean = sum(vals) / expected_count
                mean_rounded = round(raw_mean, 6) + 0.0
                if raw_mean > MAX_NK_LYSIS_POINT_PCT + 1e-9:
                    fail_reasons.append(
                        f"FAIL_NK_{arm_tag}_{stratum_tag}_EMPIRICAL_MEAN_EXCEEDS_{MAX_NK_LYSIS_POINT_PCT:.1f}PCT ({raw_mean:.2f}%)"
                    )
                u95_rounded: Optional[float] = None
                if expected_count >= 2:
                    _, raw_u95 = _empirical_mean_and_u95(vals)
                    u95_rounded = round(raw_u95, 6) + 0.0
                    if raw_u95 > MAX_NK_LYSIS_U95_PCT + 1e-9:
                        diagnostic_warnings.append(
                            f"DIAGNOSTIC_WATCH_NK_{arm_tag}_{stratum_tag}_STRATUM_U95_EXCEEDS_{MAX_NK_LYSIS_U95_PCT:.1f}PCT"
                        )
                return mean_rounded, u95_rounded
            min_possible_mean = sum(vals) / expected_count
            if min_possible_mean > MAX_NK_LYSIS_POINT_PCT + 1e-9:
                fail_reasons.append(
                    f"FAIL_NK_{arm_tag}_{stratum_tag}_MIN_POSSIBLE_MEAN_EXCEEDS_{MAX_NK_LYSIS_POINT_PCT:.1f}PCT ({min_possible_mean:.2f}%)"
                )
            return None, None

        r_cmv_pos_pt, r_cmv_pos_u95 = _eval_cmv_stratum(cmv_pos_rest_vals, cmv_pos_count, "RESTING", "CMV_POS")
        r_cmv_neg_pt, r_cmv_neg_u95 = _eval_cmv_stratum(cmv_neg_rest_vals, cmv_neg_count, "RESTING", "CMV_NEG")
        p_cmv_pos_pt, p_cmv_pos_u95 = _eval_cmv_stratum(cmv_pos_primed_vals, cmv_pos_count, "IFNG_PRIMED", "CMV_POS")
        p_cmv_neg_pt, p_cmv_neg_u95 = _eval_cmv_stratum(cmv_neg_primed_vals, cmv_neg_count, "IFNG_PRIMED", "CMV_NEG")

    # 3. Strictly non-waivable primary human macrophage phagocytosis (same physical lot, n >= 3 unique donors)
    phago = record.get("macrophage_phagocytosis")
    phago_donor_count = 0
    phago_donor_id_list: Optional[List[str]] = None
    phago_plate_id: Any = None
    phago_wt_comp_included = False
    phago_pt: Optional[float] = None
    phago_u95: Optional[float] = None
    phago_nonwaivable = False
    if not isinstance(phago, Mapping):
        fail_reasons.append("FAIL_MISSING_NONWAIVABLE_MACROPHAGE_PHAGOCYTOSIS")
    else:
        phago_nonwaivable = phago.get("phagocytosis_nonwaivable") is True
        if not phago_nonwaivable:
            fail_reasons.append("FAIL_PHAGOCYTOSIS_NONWAIVABLE_FLAG_NOT_TRUE")
        for wk in ("waiver_requested", "waived"):
            if wk in phago and phago[wk] is not False:
                fail_reasons.append(f"FAIL_PHAGOCYTOSIS_WAIVER_FORBIDDEN_ON_GATE52 ({wk}={phago[wk]!r})")
        phago_lot = phago.get("lot_id")
        if not _is_clean_nonempty_str(phago_lot) or (isinstance(lot_id, str) and phago_lot != lot_id):
            fail_reasons.append("FAIL_PHAGOCYTOSIS_LOT_ID_MISSING_OR_MISMATCH")
        phago_pid = phago.get("product_id")
        if not _is_clean_nonempty_str(phago_pid) or (isinstance(product_id, str) and phago_pid != product_id):
            fail_reasons.append("FAIL_PHAGOCYTOSIS_PRODUCT_ID_MISSING_OR_MISMATCH")
        phago_plate_id = phago.get("plate_id")
        if phago_plate_id is None:
            hold_reasons.append("HOLD_MISSING_PHAGOCYTOSIS_PLATE_ID")
        elif not _is_clean_nonempty_str(phago_plate_id):
            fail_reasons.append("FAIL_INVALID_PHAGOCYTOSIS_PLATE_ID")
        phago_wt_raw = phago.get("isogenic_wt_comparator_included")
        if phago_wt_raw is True:
            phago_wt_comp_included = True
        elif phago_wt_raw is None or phago_wt_raw is False:
            hold_reasons.append("HOLD_MISSING_PHAGOCYTOSIS_ISOGENIC_WT_COMPARATOR")
        else:
            fail_reasons.append("FAIL_INVALID_PHAGOCYTOSIS_ISOGENIC_WT_COMPARATOR_TYPE")
        p_donors = phago.get("donor_ids")
        phago_donor_vals: List[float] = []
        if not isinstance(p_donors, list) or len(p_donors) == 0:
            hold_reasons.append("HOLD_MISSING_PHAGOCYTOSIS_DONOR_IDS")
        else:
            p_seen: set[str] = set()
            p_ordered: List[str] = []
            p_ids_valid = True
            for idx, did in enumerate(p_donors):
                if not _is_clean_nonempty_str(did):
                    fail_reasons.append(f"FAIL_PHAGO_DONOR_{idx}_INVALID_ID")
                    p_ids_valid = False
                elif did in p_seen:
                    fail_reasons.append(f"FAIL_DUPLICATE_PHAGO_DONOR_ID ({did!r})")
                    p_ids_valid = False
                else:
                    p_seen.add(did)
                    p_ordered.append(did)
            phago_donor_count = len(p_seen)
            if p_ids_valid:
                phago_donor_id_list = p_ordered
            if phago_donor_count < MIN_PHAGO_DONORS:
                hold_reasons.append(f"HOLD_PHAGOCYTOSIS_UNDERPOWERED_DONORS ({phago_donor_count} < {MIN_PHAGO_DONORS})")

        # R2-LATE-06: Require per-donor phagocytosis measurements and recompute empirical mean & Student-t U95
        raw_p_vals = phago.get("donor_phagocytosis_pcts")
        if raw_p_vals is None:
            hold_reasons.append("HOLD_MISSING_PHAGOCYTOSIS_PER_DONOR_VALUES")
        elif not isinstance(raw_p_vals, list):
            fail_reasons.append("FAIL_INVALID_PHAGOCYTOSIS_PER_DONOR_VALUES_NOT_LIST")
        elif isinstance(p_donors, list) and len(raw_p_vals) != len(p_donors):
            fail_reasons.append(
                f"FAIL_PHAGOCYTOSIS_PER_DONOR_COUNT_MISMATCH (values={len(raw_p_vals)} vs donor_ids={len(p_donors)})"
            )
        else:
            for idx, pv in enumerate(raw_p_vals):
                if not _is_finite_real(pv) or not (0.0 <= float(pv) <= 100.0):
                    fail_reasons.append(f"FAIL_PHAGO_DONOR_{idx}_INVALID_VALUE")
                else:
                    phago_donor_vals.append(float(pv))

        phago_pt, phago_u95 = _validate_pct_pair(
            phago, "mean_phagocytosis_pct", "u95_phagocytosis_pct",
            max_point=MAX_PHAGO_POINT_PCT, max_u95=MAX_PHAGO_U95_PCT,
            tag="PHAGOCYTOSIS", fail_reasons=fail_reasons, hold_reasons=hold_reasons,
        )
        if len(phago_donor_vals) == phago_donor_count and phago_donor_count >= 2:
            emp_ph, emp_ph_u95 = _empirical_mean_and_u95(phago_donor_vals)
            if emp_ph > MAX_PHAGO_POINT_PCT + 1e-9:
                fail_reasons.append(f"FAIL_PHAGOCYTOSIS_EMPIRICAL_MEAN_EXCEEDS_{MAX_PHAGO_POINT_PCT:.1f}PCT ({emp_ph:.2f}%)")
            if phago_pt is not None and abs(phago_pt - emp_ph) > 0.10:
                fail_reasons.append(
                    f"FAIL_PHAGOCYTOSIS_MEAN_DISAGREES_WITH_DONORS (reported={phago_pt:.2f} vs empirical={emp_ph:.2f})"
                )
            if emp_ph_u95 > MAX_PHAGO_U95_PCT + 1e-9:
                fail_reasons.append(f"FAIL_PHAGOCYTOSIS_EMPIRICAL_U95_EXCEEDS_{MAX_PHAGO_U95_PCT:.1f}PCT ({emp_ph_u95:.2f}%)")
            if phago_u95 is not None and phago_u95 + 0.15 < emp_ph_u95:
                fail_reasons.append(
                    f"FAIL_PHAGOCYTOSIS_REPORTED_U95_BELOW_EMPIRICAL_T95 (reported={phago_u95:.2f} vs empirical={emp_ph_u95:.2f})"
                )

    # 3B. Paired complement-opsonized phagocytosis & surface C3b/iC3b diagnostic (IIP-0091 / DEC-174)
    #     Mandatory diagnostic, graded HOLD, non-authorizing: same lot, same macrophage plate_id,
    #     same macrophage donor panel, qualified NHS (CH50/AH50/anti-HLA/non-HLA) + HIS control + C3b/iC3b flow.
    comp = record.get("complement_phagocytosis_diagnostic")
    comp_serum_qualified = False
    comp_complete = False
    comp_graded_hold = False
    comp_watch_flagged = False
    comp_status = "HOLD_INCOMPLETE_OR_UNQUALIFIED_SERUM"
    comp_mean_val: Optional[float] = None
    comp_u95_val: Optional[float] = None
    comp_his_mean_val: Optional[float] = None
    comp_nhs_minus_his_delta: Optional[float] = None
    comp_c3b_pct_val: Optional[float] = None
    comp_c3b_mfi_val: Optional[float] = None
    if comp is None:
        hold_reasons.append("HOLD_MISSING_COMPLEMENT_PHAGOCYTOSIS_DIAGNOSTIC")
    elif not isinstance(comp, Mapping):
        fail_reasons.append("FAIL_INVALID_COMPLEMENT_PHAGOCYTOSIS_DIAGNOSTIC_NOT_MAPPING")
        comp_status = "FAIL_INTEGRITY"
    else:
        comp_fail_before = len(fail_reasons)
        comp_hold_before = len(hold_reasons)
        for wk in ("waiver_requested", "waived"):
            if wk in comp and comp[wk] is not False:
                fail_reasons.append(f"FAIL_COMPLEMENT_DIAGNOSTIC_WAIVER_FORBIDDEN ({wk}={comp[wk]!r})")
        comp_lot = comp.get("lot_id")
        if not _is_clean_nonempty_str(comp_lot) or (isinstance(lot_id, str) and comp_lot != lot_id):
            fail_reasons.append("FAIL_COMPLEMENT_DIAGNOSTIC_LOT_ID_MISSING_OR_MISMATCH")
        comp_pid = comp.get("product_id")
        if not _is_clean_nonempty_str(comp_pid) or (isinstance(product_id, str) and comp_pid != product_id):
            fail_reasons.append("FAIL_COMPLEMENT_DIAGNOSTIC_PRODUCT_ID_MISSING_OR_MISMATCH")
        comp_plate_id = comp.get("plate_id")
        if comp_plate_id is None:
            hold_reasons.append("HOLD_MISSING_COMPLEMENT_DIAGNOSTIC_PLATE_ID")
        elif not _is_clean_nonempty_str(comp_plate_id):
            fail_reasons.append("FAIL_INVALID_COMPLEMENT_DIAGNOSTIC_PLATE_ID")
        elif _is_clean_nonempty_str(phago_plate_id) and comp_plate_id != phago_plate_id:
            fail_reasons.append(
                f"FAIL_COMPLEMENT_DIAGNOSTIC_PLATE_ID_MISMATCH (complement={comp_plate_id!r} vs phagocytosis={phago_plate_id!r})"
            )
        comp_wt_raw = comp.get("isogenic_wt_comparator_included")
        if comp_wt_raw is None or comp_wt_raw is False:
            hold_reasons.append("HOLD_MISSING_COMPLEMENT_DIAGNOSTIC_ISOGENIC_WT_COMPARATOR")
        elif not isinstance(comp_wt_raw, bool):
            fail_reasons.append("FAIL_INVALID_COMPLEMENT_DIAGNOSTIC_WT_COMPARATOR_TYPE")

        c_donors = comp.get("donor_ids")
        comp_donor_count = 0
        comp_donor_id_list: Optional[List[str]] = None
        if not isinstance(c_donors, list) or len(c_donors) == 0:
            hold_reasons.append("HOLD_MISSING_COMPLEMENT_DIAGNOSTIC_DONOR_IDS")
        else:
            c_seen: set[str] = set()
            c_ordered: List[str] = []
            c_ids_valid = True
            for idx, did in enumerate(c_donors):
                if not _is_clean_nonempty_str(did):
                    fail_reasons.append(f"FAIL_COMPLEMENT_DONOR_{idx}_INVALID_ID")
                    c_ids_valid = False
                elif did in c_seen:
                    fail_reasons.append(f"FAIL_DUPLICATE_COMPLEMENT_DONOR_ID ({did!r})")
                    c_ids_valid = False
                else:
                    c_seen.add(did)
                    c_ordered.append(did)
            comp_donor_count = len(c_seen)
            if c_ids_valid:
                comp_donor_id_list = c_ordered
            if comp_donor_count < MIN_PHAGO_DONORS:
                hold_reasons.append(f"HOLD_COMPLEMENT_UNDERPOWERED_DONORS ({comp_donor_count} < {MIN_PHAGO_DONORS})")
            if phago_donor_id_list is not None and comp_donor_id_list is not None and comp_donor_id_list != phago_donor_id_list:
                fail_reasons.append(
                    f"FAIL_COMPLEMENT_DONOR_ROSTER_MISMATCH_VS_PHAGOCYTOSIS (complement={comp_donor_id_list!r} vs phagocytosis={phago_donor_id_list!r})"
                )

        # Serum qualification (CH50, AH50, anti-HLA, non-HLA, source, concentration)
        serum = comp.get("serum_qualification")
        if serum is None:
            hold_reasons.append("HOLD_MISSING_COMPLEMENT_SERUM_QUALIFICATION")
        elif not isinstance(serum, Mapping):
            fail_reasons.append("FAIL_INVALID_COMPLEMENT_SERUM_QUALIFICATION_NOT_MAPPING")
        else:
            s_fail_before = len(fail_reasons)
            s_hold_before = len(hold_reasons)
            nhs_src = serum.get("pooled_nhs_source")
            if nhs_src is None:
                hold_reasons.append("HOLD_MISSING_COMPLEMENT_POOLED_NHS_SOURCE")
            elif not _is_clean_nonempty_str(nhs_src):
                fail_reasons.append("FAIL_INVALID_COMPLEMENT_POOLED_NHS_SOURCE")
            nhs_conc = serum.get("nhs_concentration_pct")
            if nhs_conc is None:
                hold_reasons.append("HOLD_MISSING_COMPLEMENT_NHS_CONCENTRATION_PCT")
            elif not _is_finite_real(nhs_conc) or not (0.0 < float(nhs_conc) <= 100.0):
                fail_reasons.append("FAIL_INVALID_COMPLEMENT_NHS_CONCENTRATION_PCT")
            for q_flag, q_val, q_tag in (
                ("ch50_qualified", "ch50_activity_u_per_ml", "CH50"),
                ("ah50_qualified", "ah50_activity_u_per_ml", "AH50"),
            ):
                qf = serum.get(q_flag)
                if qf is None or qf is False:
                    hold_reasons.append(f"HOLD_COMPLEMENT_SERUM_{q_tag}_UNQUALIFIED")
                elif not isinstance(qf, bool):
                    fail_reasons.append(f"FAIL_INVALID_COMPLEMENT_SERUM_{q_tag}_FLAG_TYPE")
                qv = serum.get(q_val)
                if qv is None:
                    hold_reasons.append(f"HOLD_MISSING_COMPLEMENT_SERUM_{q_tag}_ACTIVITY")
                elif not _is_finite_real(qv) or float(qv) <= 0.0:
                    fail_reasons.append(f"FAIL_INVALID_COMPLEMENT_SERUM_{q_tag}_ACTIVITY")
            anti_hla = serum.get("anti_hla_antibody_status")
            if anti_hla is None or anti_hla == "UNSCREENED":
                hold_reasons.append("HOLD_COMPLEMENT_SERUM_ANTI_HLA_UNSCREENED")
            elif not isinstance(anti_hla, str) or anti_hla not in VALID_ANTI_HLA_SERUM_STATUSES:
                fail_reasons.append(f"FAIL_INVALID_COMPLEMENT_SERUM_ANTI_HLA_STATUS ({anti_hla!r})")
            non_hla = serum.get("non_hla_antibody_status")
            if non_hla is None or non_hla == "UNSCREENED":
                hold_reasons.append("HOLD_COMPLEMENT_SERUM_NON_HLA_UNSCREENED")
            elif not isinstance(non_hla, str) or non_hla not in VALID_NON_HLA_SERUM_STATUSES:
                fail_reasons.append(f"FAIL_INVALID_COMPLEMENT_SERUM_NON_HLA_STATUS ({non_hla!r})")
            comp_serum_qualified = len(fail_reasons) == s_fail_before and len(hold_reasons) == s_hold_before

        # Per-donor NHS complement-opsonized phagocytosis measurements (no hard-fail biological ceiling; graded HOLD below)
        raw_c_vals = comp.get("opsonized_donor_phagocytosis_pcts")
        comp_nhs_vals: List[float] = []
        if raw_c_vals is None:
            hold_reasons.append("HOLD_MISSING_COMPLEMENT_PER_DONOR_VALUES")
        elif not isinstance(raw_c_vals, list):
            fail_reasons.append("FAIL_INVALID_COMPLEMENT_PER_DONOR_VALUES_NOT_LIST")
        elif isinstance(c_donors, list) and len(raw_c_vals) != len(c_donors):
            fail_reasons.append(
                f"FAIL_COMPLEMENT_PER_DONOR_COUNT_MISMATCH (values={len(raw_c_vals)} vs donor_ids={len(c_donors)})"
            )
        else:
            for idx, cv in enumerate(raw_c_vals):
                if not _is_finite_real(cv) or not (0.0 <= float(cv) <= 100.0):
                    fail_reasons.append(f"FAIL_COMPLEMENT_DONOR_{idx}_INVALID_VALUE")
                else:
                    comp_nhs_vals.append(float(cv))

        comp_mean_val, comp_u95_val = _validate_pct_pair(
            comp, "mean_opsonized_phagocytosis_pct", "u95_opsonized_phagocytosis_pct",
            max_point=100.0, max_u95=100.0,
            tag="COMPLEMENT_OPSONIZED", fail_reasons=fail_reasons, hold_reasons=hold_reasons,
        )
        emp_c_mean: Optional[float] = None
        emp_c_u95: Optional[float] = None
        if len(comp_nhs_vals) == comp_donor_count and comp_donor_count >= 2:
            emp_c_mean, emp_c_u95 = _empirical_mean_and_u95(comp_nhs_vals)
            if comp_mean_val is not None and abs(comp_mean_val - emp_c_mean) > 0.10:
                fail_reasons.append(
                    f"FAIL_COMPLEMENT_OPSONIZED_MEAN_DISAGREES_WITH_DONORS (reported={comp_mean_val:.2f} vs empirical={emp_c_mean:.2f})"
                )
            if comp_u95_val is not None and comp_u95_val + 0.15 < emp_c_u95:
                fail_reasons.append(
                    f"FAIL_COMPLEMENT_OPSONIZED_REPORTED_U95_BELOW_EMPIRICAL_T95 (reported={comp_u95_val:.2f} vs empirical={emp_c_u95:.2f})"
                )

        # Heat-inactivated serum (HIS) control on the same macrophage donors
        his_blk = comp.get("heat_inactivated_serum_control")
        emp_his_mean: Optional[float] = None
        if his_blk is None:
            hold_reasons.append("HOLD_MISSING_COMPLEMENT_HIS_CONTROL")
        elif not isinstance(his_blk, Mapping):
            fail_reasons.append("FAIL_INVALID_COMPLEMENT_HIS_CONTROL_NOT_MAPPING")
        else:
            his_inc = his_blk.get("his_control_included")
            if his_inc is None or his_inc is False:
                hold_reasons.append("HOLD_MISSING_COMPLEMENT_HIS_CONTROL_INCLUDED")
            elif not isinstance(his_inc, bool):
                fail_reasons.append("FAIL_INVALID_COMPLEMENT_HIS_CONTROL_INCLUDED_TYPE")
            raw_his_vals = his_blk.get("his_donor_phagocytosis_pcts")
            his_vals: List[float] = []
            if raw_his_vals is None:
                hold_reasons.append("HOLD_MISSING_COMPLEMENT_HIS_PER_DONOR_VALUES")
            elif not isinstance(raw_his_vals, list):
                fail_reasons.append("FAIL_INVALID_COMPLEMENT_HIS_PER_DONOR_VALUES_NOT_LIST")
            elif isinstance(c_donors, list) and len(raw_his_vals) != len(c_donors):
                fail_reasons.append(
                    f"FAIL_COMPLEMENT_HIS_PER_DONOR_COUNT_MISMATCH (values={len(raw_his_vals)} vs donor_ids={len(c_donors)})"
                )
            else:
                for idx, hv in enumerate(raw_his_vals):
                    if not _is_finite_real(hv) or not (0.0 <= float(hv) <= 100.0):
                        fail_reasons.append(f"FAIL_COMPLEMENT_HIS_DONOR_{idx}_INVALID_VALUE")
                    else:
                        his_vals.append(float(hv))
            raw_his_mean = his_blk.get("his_mean_phagocytosis_pct")
            if raw_his_mean is None:
                hold_reasons.append("HOLD_MISSING_COMPLEMENT_HIS_MEAN_PCT")
            elif not _is_finite_real(raw_his_mean) or not (0.0 <= float(raw_his_mean) <= 100.0):
                fail_reasons.append("FAIL_INVALID_COMPLEMENT_HIS_MEAN_PCT")
            else:
                comp_his_mean_val = float(raw_his_mean)
            if len(his_vals) == comp_donor_count and comp_donor_count >= 2:
                emp_his_mean = sum(his_vals) / len(his_vals)
                if comp_his_mean_val is not None and abs(comp_his_mean_val - emp_his_mean) > 0.10:
                    fail_reasons.append(
                        f"FAIL_COMPLEMENT_HIS_MEAN_DISAGREES_WITH_DONORS (reported={comp_his_mean_val:.2f} vs empirical={emp_his_mean:.2f})"
                    )

        # Surface C3b/iC3b deposition by flow cytometry on the same wells (NHS, HIS, and isogenic WT comparator)
        c3b_flow = comp.get("surface_c3b_ic3b_flow")
        if c3b_flow is None:
            hold_reasons.append("HOLD_MISSING_COMPLEMENT_SURFACE_C3B_FLOW")
        elif not isinstance(c3b_flow, Mapping):
            fail_reasons.append("FAIL_INVALID_COMPLEMENT_SURFACE_C3B_FLOW_NOT_MAPPING")
        else:
            for fk in ("nhs_c3b_ic3b_pct_positive", "his_c3b_ic3b_pct_positive", "isogenic_wt_c3b_ic3b_pct_positive"):
                fv = c3b_flow.get(fk)
                if fv is None:
                    hold_reasons.append(f"HOLD_MISSING_COMPLEMENT_{fk.upper()}")
                elif not _is_finite_real(fv) or not (0.0 <= float(fv) <= 100.0):
                    fail_reasons.append(f"FAIL_INVALID_COMPLEMENT_{fk.upper()}")
                elif fk == "nhs_c3b_ic3b_pct_positive":
                    comp_c3b_pct_val = float(fv)
            for fk in ("nhs_c3b_ic3b_mfi", "his_c3b_ic3b_mfi", "isogenic_wt_c3b_ic3b_mfi"):
                fv = c3b_flow.get(fk)
                if fv is None:
                    hold_reasons.append(f"HOLD_MISSING_COMPLEMENT_{fk.upper()}")
                elif not _is_finite_real(fv) or float(fv) < 0.0:
                    fail_reasons.append(f"FAIL_INVALID_COMPLEMENT_{fk.upper()}")
                elif fk == "nhs_c3b_ic3b_mfi":
                    comp_c3b_mfi_val = float(fv)

        non_graded_comp_holds = len(hold_reasons) - comp_hold_before

        # Graded HOLD & watch-band classification (evaluated even if other diagnostic fields are missing)
        eff_c_mean_candidates = [v for v in (comp_mean_val, emp_c_mean) if v is not None]
        eff_c_u95_candidates = [v for v in (comp_u95_val, emp_c_u95) if v is not None]
        eff_his_candidates = [v for v in (comp_his_mean_val, emp_his_mean) if v is not None]
        eff_c_mean = max(eff_c_mean_candidates) if eff_c_mean_candidates else None
        eff_c_u95 = max(eff_c_u95_candidates) if eff_c_u95_candidates else None
        eff_his = min(eff_his_candidates) if eff_his_candidates else None
        if eff_c_mean is not None and eff_his is not None:
            comp_nhs_minus_his_delta = round(eff_c_mean - eff_his, 4)

        if eff_c_mean is not None and eff_c_mean > COMPLEMENT_GRADED_HOLD_MEAN_PCT + 1e-9:
            comp_graded_hold = True
            hold_reasons.append(
                f"HOLD_COMPLEMENT_DIAGNOSTIC_OPSONIZED_MEAN_ABOVE_{COMPLEMENT_GRADED_HOLD_MEAN_PCT:.1f}PCT ({eff_c_mean:.2f}%)"
            )
        if eff_c_u95 is not None and eff_c_u95 > COMPLEMENT_GRADED_HOLD_U95_PCT + 1e-9:
            comp_graded_hold = True
            hold_reasons.append(
                f"HOLD_COMPLEMENT_DIAGNOSTIC_OPSONIZED_U95_ABOVE_{COMPLEMENT_GRADED_HOLD_U95_PCT:.1f}PCT ({eff_c_u95:.2f}%)"
            )
        if (
            eff_c_mean is not None
            and eff_c_mean > COMPLEMENT_WATCH_MEAN_PCT + 1e-9
            and comp_nhs_minus_his_delta is not None
            and comp_nhs_minus_his_delta > COMPLEMENT_GRADED_HOLD_NHS_MINUS_HIS_PP + 1e-9
        ):
            comp_graded_hold = True
            hold_reasons.append(
                f"HOLD_COMPLEMENT_DIAGNOSTIC_NHS_MINUS_HIS_INCREMENT_ABOVE_{COMPLEMENT_GRADED_HOLD_NHS_MINUS_HIS_PP:.1f}PP (+{comp_nhs_minus_his_delta:.2f} pp)"
            )
        if not comp_graded_hold and eff_c_mean is not None and eff_c_mean > COMPLEMENT_WATCH_MEAN_PCT + 1e-9:
            comp_watch_flagged = True
            diagnostic_warnings.append("DIAGNOSTIC_WATCH_COMPLEMENT_OPSONIZED_MEAN_5_TO_10PCT")

        comp_complete = len(fail_reasons) == comp_fail_before and non_graded_comp_holds == 0
        if len(fail_reasons) > comp_fail_before:
            comp_status = "FAIL_INTEGRITY"
        elif comp_graded_hold:
            comp_status = "GRADED_HOLD_COMPLEMENT_ELEVATED"
        elif non_graded_comp_holds > 0:
            comp_status = "HOLD_INCOMPLETE_OR_UNQUALIFIED_SERUM"
        elif comp_watch_flagged:
            comp_status = "DIAGNOSTIC_WATCH_5_TO_10PCT"
        else:
            comp_status = "DIAGNOSTIC_CLEAR"

    # 4. Isogenic comparator & positive-control validity (anti-null-assay guard + B2M-null flow confirmation)
    ctrls = record.get("assay_controls")
    pos_ctrl_val: Optional[float] = None
    pos_ctrl_min_donor_val: Optional[float] = None
    pos_ctrl_donors_verified = 0
    pos_ctrl_all_donors_competent = False
    pos_ctrl_target_type: Optional[str] = None
    wt_comp_included = False
    hla_abc_val: Optional[float] = None
    hla_e_val: Optional[float] = None
    same_plate_verified = False
    phago_same_plate_verified = False
    if not isinstance(ctrls, Mapping):
        hold_reasons.append("HOLD_MISSING_ASSAY_CONTROLS")
    else:
        ctrl_lot = ctrls.get("lot_id")
        if not _is_clean_nonempty_str(ctrl_lot) or (isinstance(lot_id, str) and ctrl_lot != lot_id):
            fail_reasons.append("FAIL_ASSAY_CONTROLS_LOT_ID_MISSING_OR_MISMATCH")
        ctrl_pid = ctrls.get("product_id")
        if not _is_clean_nonempty_str(ctrl_pid) or (isinstance(product_id, str) and ctrl_pid != product_id):
            fail_reasons.append("FAIL_ASSAY_CONTROLS_PRODUCT_ID_MISSING_OR_MISMATCH")
        ctrl_plate_id = ctrls.get("plate_id")
        if ctrl_plate_id is None:
            hold_reasons.append("HOLD_MISSING_ASSAY_CONTROLS_PLATE_ID")
        elif not _is_clean_nonempty_str(ctrl_plate_id):
            fail_reasons.append("FAIL_INVALID_ASSAY_CONTROLS_PLATE_ID")
        elif _is_clean_nonempty_str(nk_plate_id):
            if ctrl_plate_id != nk_plate_id:
                fail_reasons.append(
                    f"FAIL_ASSAY_CONTROLS_PLATE_ID_MISMATCH (controls={ctrl_plate_id!r} vs nk={nk_plate_id!r})"
                )
            else:
                same_plate_verified = True
        ctrl_phago_plate_id = ctrls.get("phagocytosis_plate_id")
        if ctrl_phago_plate_id is None:
            hold_reasons.append("HOLD_MISSING_ASSAY_CONTROLS_PHAGOCYTOSIS_PLATE_ID")
        elif not _is_clean_nonempty_str(ctrl_phago_plate_id):
            fail_reasons.append("FAIL_INVALID_ASSAY_CONTROLS_PHAGOCYTOSIS_PLATE_ID")
        elif _is_clean_nonempty_str(phago_plate_id):
            if ctrl_phago_plate_id != phago_plate_id:
                fail_reasons.append(
                    f"FAIL_ASSAY_CONTROLS_PHAGOCYTOSIS_PLATE_ID_MISMATCH (controls={ctrl_phago_plate_id!r} vs phagocytosis={phago_plate_id!r})"
                )
            else:
                phago_same_plate_verified = True
        raw_pos_target = ctrls.get("positive_control_target_type")
        if raw_pos_target is None:
            hold_reasons.append("HOLD_MISSING_POSITIVE_CONTROL_TARGET_TYPE")
        elif not _is_clean_nonempty_str(raw_pos_target) or raw_pos_target not in VALID_POSITIVE_CONTROL_TARGET_TYPES:
            fail_reasons.append(f"FAIL_INVALID_POSITIVE_CONTROL_TARGET_TYPE ({raw_pos_target!r})")
        else:
            pos_ctrl_target_type = raw_pos_target

        pos_l = ctrls.get("positive_control_nk_lysis_pct")
        if pos_l is None:
            hold_reasons.append("HOLD_MISSING_POSITIVE_CONTROL_NK_LYSIS")
        elif not _is_finite_real(pos_l) or not (0.0 <= float(pos_l) <= 100.0):
            fail_reasons.append("FAIL_INVALID_POSITIVE_CONTROL_NK_LYSIS")
        else:
            pos_ctrl_val = float(pos_l)
            if pos_ctrl_val < MIN_POS_CTRL_LYSIS_PCT - 1e-9:
                fail_reasons.append(f"FAIL_INACTIVE_NK_EFFECTOR_POSITIVE_CONTROL ({pos_ctrl_val:.2f}% < {MIN_POS_CTRL_LYSIS_PCT:.1f}%)")

        # IIP-0095 / DEC-178: Per-donor NK effector competence control keyed 1:1 to nk_cytotoxicity.donors on shared plate_id.
        per_donor_pos = ctrls.get("per_donor_positive_control_nk_lysis_pcts")
        if per_donor_pos is None:
            hold_reasons.append("HOLD_MISSING_PER_DONOR_POSITIVE_CONTROL_NK_LYSIS")
        elif not isinstance(per_donor_pos, Mapping):
            fail_reasons.append("FAIL_INVALID_PER_DONOR_POSITIVE_CONTROL_NOT_MAPPING")
        else:
            valid_pos_by_donor: Dict[str, float] = {}
            pos_invalid_entries = False
            extra_pos_ids: List[str] = []
            for dk, dv in per_donor_pos.items():
                if not _is_clean_nonempty_str(dk):
                    fail_reasons.append(f"FAIL_INVALID_PER_DONOR_POSITIVE_CONTROL_DONOR_ID ({dk!r})")
                    pos_invalid_entries = True
                    continue
                if has_nk_donor_roster and dk not in nk_donor_ids:
                    fail_reasons.append(f"FAIL_UNKNOWN_PER_DONOR_POSITIVE_CONTROL_DONOR_ID ({dk!r})")
                    extra_pos_ids.append(dk)
                    pos_invalid_entries = True
                    continue
                if dv is None:
                    hold_reasons.append(f"HOLD_MISSING_PER_DONOR_POSITIVE_CONTROL_DONOR ({dk!r})")
                    continue
                if not _is_finite_real(dv) or not (0.0 <= float(dv) <= 100.0):
                    fail_reasons.append(f"FAIL_INVALID_PER_DONOR_POSITIVE_CONTROL_VALUE ({dk!r}={dv!r})")
                    pos_invalid_entries = True
                    continue
                dvf = float(dv)
                valid_pos_by_donor[dk] = dvf
                if dvf < MIN_POS_CTRL_LYSIS_PCT - 1e-9:
                    fail_reasons.append(
                        f"FAIL_INACTIVE_NK_DONOR_POSITIVE_CONTROL ({dk}={dvf:.2f}% < {MIN_POS_CTRL_LYSIS_PCT:.1f}%)"
                    )

            if has_nk_donor_roster:
                for expected_did in sorted(nk_donor_ids):
                    if expected_did not in per_donor_pos:
                        hold_reasons.append(f"HOLD_MISSING_PER_DONOR_POSITIVE_CONTROL_DONOR ({expected_did!r})")
                matched_vals = [valid_pos_by_donor[d] for d in sorted(nk_donor_ids) if d in valid_pos_by_donor]
                pos_ctrl_donors_verified = len(matched_vals)
                if matched_vals:
                    pos_ctrl_min_donor_val = round(min(matched_vals), 6) + 0.0
                    if len(matched_vals) == nk_donor_count and nk_donor_count > 0:
                        emp_pos_mean = sum(matched_vals) / nk_donor_count
                        if emp_pos_mean < MIN_POS_CTRL_LYSIS_PCT - 1e-9:
                            fail_reasons.append(
                                f"FAIL_INACTIVE_NK_EFFECTOR_POSITIVE_CONTROL_EMPIRICAL_MEAN ({emp_pos_mean:.2f}% < {MIN_POS_CTRL_LYSIS_PCT:.1f}%)"
                            )
                        if pos_ctrl_val is not None and abs(pos_ctrl_val - emp_pos_mean) > 0.15 + 1e-9:
                            fail_reasons.append(
                                f"FAIL_POSITIVE_CONTROL_SCALAR_DISAGREES_WITH_DONORS (reported={pos_ctrl_val:.2f} vs empirical={emp_pos_mean:.2f})"
                            )
                    elif nk_donor_count > 0 and pos_ctrl_val is not None:
                        m_cnt = len(matched_vals)
                        lo_mean = sum(matched_vals) / nk_donor_count
                        hi_mean = (sum(matched_vals) + 100.0 * (nk_donor_count - m_cnt)) / nk_donor_count
                        if pos_ctrl_val < lo_mean - 0.15 - 1e-9 or pos_ctrl_val > hi_mean + 0.15 + 1e-9:
                            fail_reasons.append(
                                f"FAIL_POSITIVE_CONTROL_SCALAR_IMPOSSIBLE_WITH_PARTIAL_DONORS (reported={pos_ctrl_val:.2f}, feasible=[{lo_mean:.2f}, {hi_mean:.2f}])"
                            )
                pos_ctrl_all_donors_competent = (
                    nk_donor_count > 0
                    and pos_ctrl_donors_verified == nk_donor_count
                    and not extra_pos_ids
                    and not pos_invalid_entries
                    and pos_ctrl_min_donor_val is not None
                    and pos_ctrl_min_donor_val >= MIN_POS_CTRL_LYSIS_PCT - 1e-9
                )
            else:
                if valid_pos_by_donor:
                    pos_ctrl_min_donor_val = round(min(valid_pos_by_donor.values()), 6) + 0.0
                    emp_pos_mean = sum(valid_pos_by_donor.values()) / len(valid_pos_by_donor)
                    if emp_pos_mean < MIN_POS_CTRL_LYSIS_PCT - 1e-9:
                        fail_reasons.append(
                            f"FAIL_INACTIVE_NK_EFFECTOR_POSITIVE_CONTROL_EMPIRICAL_MEAN ({emp_pos_mean:.2f}% < {MIN_POS_CTRL_LYSIS_PCT:.1f}%)"
                        )
                pos_ctrl_all_donors_competent = False

        wt_comp_included = ctrls.get("isogenic_wt_comparator_included") is True
        if not wt_comp_included:
            hold_reasons.append("HOLD_MISSING_ISOGENIC_WT_COMPARATOR")

        # Both are strict local QC limits. They do not certify genotype.
        for hla_k in ("surface_hla_abc_pct", "surface_hla_e_pct"):
            hv = ctrls.get(hla_k)
            if hv is None:
                hold_reasons.append(f"HOLD_MISSING_{hla_k.upper()}")
            elif not _is_finite_real(hv) or not (0.0 <= float(hv) <= 100.0):
                fail_reasons.append(f"FAIL_INVALID_{hla_k.upper()}")
            else:
                hvf = float(hv)
                if hla_k == "surface_hla_abc_pct":
                    hla_abc_val = hvf
                else:
                    hla_e_val = hvf
                if hvf >= MAX_SURFACE_RESIDUAL_HLA_PCT:
                    fail_reasons.append(f"FAIL_RESIDUAL_SURFACE_HLA_LOCAL_QC_{hla_k.upper()} ({hvf:.2f}% >= {MAX_SURFACE_RESIDUAL_HLA_PCT:.1f}%)")

    # 5. Mandatory reportable stratifications (missing -> HOLD_MISSING_STRATIFICATION_DATA; invalid type/range -> FAIL)
    strat = record.get("reportable_stratifications")
    strat_hold_before = len(hold_reasons)
    strat_fail_before = len(fail_reasons)
    if not isinstance(strat, Mapping):
        hold_reasons.append("HOLD_MISSING_STRATIFICATION_DATA")
    else:
        strat_lot = strat.get("lot_id")
        if not _is_clean_nonempty_str(strat_lot) or (isinstance(lot_id, str) and strat_lot != lot_id):
            fail_reasons.append("FAIL_STRATIFICATION_LOT_ID_MISSING_OR_MISMATCH")
        strat_pid = strat.get("product_id")
        if not _is_clean_nonempty_str(strat_pid) or (isinstance(product_id, str) and strat_pid != product_id):
            fail_reasons.append("FAIL_STRATIFICATION_PRODUCT_ID_MISSING_OR_MISMATCH")

        for sub_key, req_keys, lbl in (
            ("nk_receptor_subsets_lysis_pct", REQUIRED_NK_SUBSETS, "NK_RECEPTOR_SUBSETS"),
            ("cd16_subsets_lysis_pct", REQUIRED_CD16_SUBSETS, "CD16_SUBSETS"),
            ("cmv_serostatus_lysis_pct", REQUIRED_CMV_STRATA, "CMV_STRATA"),
        ):
            sub_map = strat.get(sub_key)
            if not isinstance(sub_map, Mapping):
                hold_reasons.append(f"HOLD_MISSING_STRATIFICATION_DATA_{lbl}")
            else:
                for rk in req_keys:
                    if rk not in sub_map or sub_map[rk] is None:
                        hold_reasons.append(f"HOLD_MISSING_STRATIFICATION_DATA_{lbl}_{rk}")
                    elif not _is_finite_real(sub_map[rk]) or not (0.0 <= float(sub_map[rk]) <= 100.0):
                        fail_reasons.append(f"FAIL_INVALID_STRATIFICATION_{lbl}_{rk}")

        cmv_sub = strat.get("cmv_serostatus_lysis_pct")
        if isinstance(cmv_sub, Mapping):
            # IIP-0094 / DEC-177: Enforce <= 15.0% unconditionally on reported CMV strata even when donors are absent.
            for rk in REQUIRED_CMV_STRATA:
                if rk in cmv_sub and _is_finite_real(cmv_sub[rk]):
                    rep_v = float(cmv_sub[rk])
                    if 0.0 <= rep_v <= 100.0 and rep_v > MAX_NK_LYSIS_POINT_PCT + 1e-9:
                        fail_reasons.append(
                            f"FAIL_{rk}_STRATUM_EXCEEDS_{MAX_NK_LYSIS_POINT_PCT:.1f}PCT (reported={rep_v:.2f}%)"
                        )
            if cmv_pos_primed_vals and len(cmv_pos_primed_vals) == cmv_pos_count and "CMV_POS" in cmv_sub and _is_finite_real(cmv_sub["CMV_POS"]):
                emp_cmv_pos = sum(cmv_pos_primed_vals) / len(cmv_pos_primed_vals)
                if abs(float(cmv_sub["CMV_POS"]) - emp_cmv_pos) > 0.15:
                    fail_reasons.append(
                        f"FAIL_CMV_POS_STRATUM_DISAGREES_WITH_DONORS (reported={float(cmv_sub['CMV_POS']):.2f} vs empirical={emp_cmv_pos:.2f})"
                    )
            if cmv_neg_primed_vals and len(cmv_neg_primed_vals) == cmv_neg_count and "CMV_NEG" in cmv_sub and _is_finite_real(cmv_sub["CMV_NEG"]):
                emp_cmv_neg = sum(cmv_neg_primed_vals) / len(cmv_neg_primed_vals)
                if abs(float(cmv_sub["CMV_NEG"]) - emp_cmv_neg) > 0.15:
                    fail_reasons.append(
                        f"FAIL_CMV_NEG_STRATUM_DISAGREES_WITH_DONORS (reported={float(cmv_sub['CMV_NEG']):.2f} vs empirical={emp_cmv_neg:.2f})"
                    )

        # Optional reported resting CMV summary: if supplied, validate strictly against [0, 15.0] and empirical resting donors.
        cmv_rest_sub = strat.get("cmv_serostatus_resting_lysis_pct")
        if cmv_rest_sub is not None:
            if not isinstance(cmv_rest_sub, Mapping):
                fail_reasons.append("FAIL_INVALID_STRATIFICATION_CMV_RESTING_STRATA_NOT_MAPPING")
            else:
                for rk, emp_vals, exp_cnt in (
                    ("CMV_POS", cmv_pos_rest_vals, cmv_pos_count),
                    ("CMV_NEG", cmv_neg_rest_vals, cmv_neg_count),
                ):
                    if rk not in cmv_rest_sub or cmv_rest_sub[rk] is None:
                        fail_reasons.append(f"FAIL_INVALID_STRATIFICATION_CMV_RESTING_STRATA_MISSING_{rk}")
                    elif not _is_finite_real(cmv_rest_sub[rk]) or not (0.0 <= float(cmv_rest_sub[rk]) <= 100.0):
                        fail_reasons.append(f"FAIL_INVALID_STRATIFICATION_CMV_RESTING_STRATA_{rk}")
                    else:
                        rv = float(cmv_rest_sub[rk])
                        if rv > MAX_NK_LYSIS_POINT_PCT + 1e-9:
                            fail_reasons.append(
                                f"FAIL_RESTING_{rk}_STRATUM_EXCEEDS_{MAX_NK_LYSIS_POINT_PCT:.1f}PCT (reported={rv:.2f}%)"
                            )
                        if emp_vals and len(emp_vals) == exp_cnt:
                            emp_r_s = sum(emp_vals) / len(emp_vals)
                            if abs(rv - emp_r_s) > 0.15:
                                fail_reasons.append(
                                    f"FAIL_RESTING_{rk}_STRATUM_DISAGREES_WITH_DONORS (reported={rv:.2f} vs empirical={emp_r_s:.2f})"
                                )

        act_flow = strat.get("activating_ligand_flow_panel")
        if not isinstance(act_flow, Mapping):
            hold_reasons.append("HOLD_MISSING_STRATIFICATION_DATA_ACTIVATING_LIGAND_FLOW")
        else:
            for lig in REQUIRED_ACTIVATING_LIGANDS:
                entry = act_flow.get(lig)
                if not isinstance(entry, Mapping):
                    hold_reasons.append(f"HOLD_MISSING_STRATIFICATION_DATA_LIGAND_{lig}")
                else:
                    pp = entry.get("pct_positive")
                    mfi = entry.get("mfi")
                    if pp is None or mfi is None:
                        hold_reasons.append(f"HOLD_MISSING_STRATIFICATION_DATA_LIGAND_{lig}_FIELDS")
                    elif not _is_finite_real(pp) or not (0.0 <= float(pp) <= 100.0) or not _is_finite_real(mfi) or float(mfi) < 0.0:
                        fail_reasons.append(f"FAIL_INVALID_ACTIVATING_LIGAND_{lig}_METRICS")

    strat_complete = (
        isinstance(strat, Mapping)
        and len(hold_reasons) == strat_hold_before
        and len(fail_reasons) == strat_fail_before
    )

    if fail_reasons:
        decision = "FAIL_GATE_52_ONULL_INNATE"
        passed = False
    elif hold_reasons:
        decision = "HOLD_GATE_52_ONULL_INNATE"
        passed = False
    else:
        decision = "PASS_GATE_52_ONULL_INNATE_CLEARED"
        passed = True

    return {
        "gate_id": GATE_ID,
        "subgate_id": SUBGATE_ID,
        "gate_source": gate_source if isinstance(gate_source, str) else None,
        "product_id": product_id if isinstance(product_id, str) else None,
        "lot_id": lot_id if isinstance(lot_id, str) else None,
        "decision": decision,
        "interpretation_limits": _interpretation_limits(),
        "verdict": decision,
        "passed": passed,
        "promotion_authorized": False,
        "release_authorizing": False,
        "authority_scope": "SHADOW_DIAGNOSTIC_ONLY",
        "live_odds_delta_pp": 0.0,
        "gy043_auto_revoked": False,
        "phagocytosis_nonwaivable": phago_nonwaivable,
        "nk_donors_verified": nk_donor_count,
        "nk_cmv_pos_donors": cmv_pos_count,
        "nk_cmv_neg_donors": cmv_neg_count,
        "resting_nk_mean_lysis_pct": r_pt,
        "resting_nk_u95_lysis_pct": r_u95,
        "resting_cmv_pos_nk_mean_lysis_pct": r_cmv_pos_pt,
        "resting_cmv_neg_nk_mean_lysis_pct": r_cmv_neg_pt,
        "resting_cmv_pos_nk_u95_lysis_pct": r_cmv_pos_u95,
        "resting_cmv_neg_nk_u95_lysis_pct": r_cmv_neg_u95,
        "ifng_primed_nk_mean_lysis_pct": p_pt,
        "ifng_primed_nk_u95_lysis_pct": p_u95,
        "ifng_primed_cmv_pos_nk_mean_lysis_pct": p_cmv_pos_pt,
        "ifng_primed_cmv_neg_nk_mean_lysis_pct": p_cmv_neg_pt,
        "ifng_primed_cmv_pos_nk_u95_lysis_pct": p_cmv_pos_u95,
        "ifng_primed_cmv_neg_nk_u95_lysis_pct": p_cmv_neg_u95,
        "phagocytosis_donors_verified": phago_donor_count,
        "phagocytosis_mean_pct": phago_pt,
        "phagocytosis_u95_pct": phago_u95,
        "phagocytosis_same_plate_verified": phago_same_plate_verified,
        "phagocytosis_isogenic_wt_comparator_included": phago_wt_comp_included,
        "complement_diagnostic_complete": comp_complete,
        "complement_serum_qualified": comp_serum_qualified,
        "complement_diagnostic_status": comp_status,
        "complement_diagnostic_graded_hold": comp_graded_hold,
        "complement_opsonized_phagocytosis_mean_pct": comp_mean_val,
        "complement_opsonized_phagocytosis_u95_pct": comp_u95_val,
        "complement_his_control_mean_pct": comp_his_mean_val,
        "complement_nhs_minus_his_delta_pp": comp_nhs_minus_his_delta,
        "complement_c3b_ic3b_pct_positive": comp_c3b_pct_val,
        "complement_c3b_ic3b_mfi": comp_c3b_mfi_val,
        "diagnostic_warnings": diagnostic_warnings,
        "positive_control_nk_lysis_pct": pos_ctrl_val,
        "positive_control_nk_min_donor_lysis_pct": pos_ctrl_min_donor_val,
        "positive_control_nk_donors_verified": pos_ctrl_donors_verified,
        "positive_control_nk_all_donors_competent": pos_ctrl_all_donors_competent,
        "positive_control_target_type": pos_ctrl_target_type,
        "isogenic_wt_comparator_included": wt_comp_included,
        "assay_controls_same_plate_verified": same_plate_verified,
        "surface_hla_abc_pct": hla_abc_val,
        "surface_hla_e_pct": hla_e_val,
        "reportable_stratifications_complete": strat_complete,
        "fail_reasons": fail_reasons,
        "hold_reasons": hold_reasons,
    }


def make_synthetic_valid_gate52_record(product_id: str = "O-Null-v2", lot_id: str = "LOT-ONULL-SYN-001") -> Dict[str, Any]:
    plate_id = f"PLATE-NK-{lot_id}"
    phago_plate_id = f"PLATE-MAC-{lot_id}"
    return {
        "gate_source": GATE_ID,
        "product_id": product_id,
        "lot_id": lot_id,
        "nk_cytotoxicity": {
            "lot_id": lot_id,
            "product_id": product_id,
            "plate_id": plate_id,
            "donors": [
                {"donor_id": "NK_D01", "cmv_status": "CMV_POS", "resting_lysis_pct": 8.2, "ifng_primed_lysis_pct": 11.4},
                {"donor_id": "NK_D02", "cmv_status": "CMV_POS", "resting_lysis_pct": 9.1, "ifng_primed_lysis_pct": 12.1},
                {"donor_id": "NK_D03", "cmv_status": "CMV_POS", "resting_lysis_pct": 7.5, "ifng_primed_lysis_pct": 10.8},
                {"donor_id": "NK_D04", "cmv_status": "CMV_NEG", "resting_lysis_pct": 6.4, "ifng_primed_lysis_pct": 9.2},
                {"donor_id": "NK_D05", "cmv_status": "CMV_NEG", "resting_lysis_pct": 7.0, "ifng_primed_lysis_pct": 9.8},
                {"donor_id": "NK_D06", "cmv_status": "CMV_NEG", "resting_lysis_pct": 6.8, "ifng_primed_lysis_pct": 10.1},
            ],
            "resting_arm": {"mean_lysis_pct": 7.5, "u95_lysis_pct": 11.2},
            "ifng_primed_arm": {"mean_lysis_pct": 10.6, "u95_lysis_pct": 14.9},
        },
        "macrophage_phagocytosis": {
            "lot_id": lot_id,
            "product_id": product_id,
            "plate_id": phago_plate_id,
            "isogenic_wt_comparator_included": True,
            "phagocytosis_nonwaivable": True,
            "waiver_requested": False,
            "donor_ids": ["MAC_D01", "MAC_D02", "MAC_D03"],
            "donor_phagocytosis_pcts": [3.6, 4.2, 4.8],
            "mean_phagocytosis_pct": 4.2,
            "u95_phagocytosis_pct": 7.8,
        },
        "complement_phagocytosis_diagnostic": {
            "lot_id": lot_id,
            "product_id": product_id,
            "plate_id": phago_plate_id,
            "isogenic_wt_comparator_included": True,
            "waiver_requested": False,
            "donor_ids": ["MAC_D01", "MAC_D02", "MAC_D03"],
            "serum_qualification": {
                "pooled_nhs_source": "NHS-POOL-SYN-001",
                "nhs_concentration_pct": 20.0,
                "ch50_qualified": True,
                "ch50_activity_u_per_ml": 115.0,
                "ah50_qualified": True,
                "ah50_activity_u_per_ml": 85.0,
                "anti_hla_antibody_status": "NEGATIVE_SCREENED",
                "non_hla_antibody_status": "NEGATIVE_SCREENED",
            },
            "opsonized_donor_phagocytosis_pcts": [3.9, 4.5, 5.1],
            "mean_opsonized_phagocytosis_pct": 4.5,
            "u95_opsonized_phagocytosis_pct": 8.1,
            "heat_inactivated_serum_control": {
                "his_control_included": True,
                "his_donor_phagocytosis_pcts": [3.5, 4.1, 4.7],
                "his_mean_phagocytosis_pct": 4.1,
            },
            "surface_c3b_ic3b_flow": {
                "nhs_c3b_ic3b_pct_positive": 3.2,
                "nhs_c3b_ic3b_mfi": 145.0,
                "his_c3b_ic3b_pct_positive": 0.6,
                "his_c3b_ic3b_mfi": 48.0,
                "isogenic_wt_c3b_ic3b_pct_positive": 2.9,
                "isogenic_wt_c3b_ic3b_mfi": 132.0,
            },
        },
        "assay_controls": {
            "lot_id": lot_id,
            "product_id": product_id,
            "plate_id": plate_id,
            "phagocytosis_plate_id": phago_plate_id,
            "positive_control_target_type": "K562",
            "positive_control_nk_lysis_pct": 54.0,
            "per_donor_positive_control_nk_lysis_pcts": {
                "NK_D01": 52.0,
                "NK_D02": 56.0,
                "NK_D03": 51.0,
                "NK_D04": 58.0,
                "NK_D05": 53.0,
                "NK_D06": 54.0,
            },
            "isogenic_wt_comparator_included": True,
            "surface_hla_abc_pct": 0.4,
            "surface_hla_e_pct": 0.3,
        },
        "reportable_stratifications": {
            "lot_id": lot_id,
            "product_id": product_id,
            "nk_receptor_subsets_lysis_pct": {"NKG2A_POS_NKG2C_NEG": 9.5, "NKG2C_POS_NKG2A_NEG": 12.2},
            "cd16_subsets_lysis_pct": {"CD16_POS": 11.1, "CD16_DIM": 9.4},
            "cmv_serostatus_lysis_pct": {"CMV_POS": 11.4, "CMV_NEG": 9.7},
            "activating_ligand_flow_panel": {
                "PVR": {"pct_positive": 18.2, "mfi": 420.0},
                "NECTIN2": {"pct_positive": 14.5, "mfi": 310.0},
                "MICA": {"pct_positive": 3.1, "mfi": 95.0},
                "B7-H3": {"pct_positive": 22.0, "mfi": 540.0},
            },
        },
    }


def run_internal_self_tests() -> Dict[str, Any]:
    cases: List[Tuple[str, bool]] = []

    def _clone(product_id: str = "O-Null-v2") -> Dict[str, Any]:
        return json.loads(json.dumps(make_synthetic_valid_gate52_record(product_id=product_id)))

    # 1-4: Complete summaries. Arm-Z remains held for unresolved inheritance.
    for idx, (pid, src) in enumerate([
        ("O-Null-v2", "GATE-52"),
        ("Open-N", "GATE-52"),
        ("Arm-Z-Open-EP", "GATE-52"),
        ("O-Null-v2", "GATE-46-ONULL"),
    ], 1):
        r = _clone(pid)
        r["gate_source"] = src
        ev = evaluate_gate52_onull_innate_record(r)
        cases.append((
            f"T{idx:02d}_valid_{pid}_{src}",
            ev["decision"] == ("HOLD_GATE_52_ONULL_INNATE" if pid == "Arm-Z-Open-EP" else "PASS_GATE_52_ONULL_INNATE_CLEARED")
            and ev["passed"] == (pid != "Arm-Z-Open-EP")
            and ev["hold_reasons"] == (["HOLD_GATE52_UNRESOLVED_ARM_Z_INHERITANCE"] if pid == "Arm-Z-Open-EP" else [])
            and ev["release_authorizing"] is False
            and ev["promotion_authorized"] is False
            and ev["gy043_auto_revoked"] is False,
        ))

    # 5: Boundary exact thresholds (15.0 / 20.0 NK, 10.0 / 15.0 phago, 30.0 pos ctrl, 1.99 HLA) -> PASS
    r5 = _clone()
    for d in r5["nk_cytotoxicity"]["donors"]:
        d["resting_lysis_pct"] = 15.0
        d["ifng_primed_lysis_pct"] = 15.0
    r5["nk_cytotoxicity"]["resting_arm"] = {"mean_lysis_pct": 15.0, "u95_lysis_pct": 20.0}
    r5["nk_cytotoxicity"]["ifng_primed_arm"] = {"mean_lysis_pct": 15.0, "u95_lysis_pct": 20.0}
    r5["macrophage_phagocytosis"]["donor_phagocytosis_pcts"] = [9.5, 10.0, 10.5]
    r5["macrophage_phagocytosis"]["mean_phagocytosis_pct"] = 10.0
    r5["macrophage_phagocytosis"]["u95_phagocytosis_pct"] = 15.0
    r5["assay_controls"]["positive_control_nk_lysis_pct"] = 30.0
    r5["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"] = {
        d["donor_id"]: 30.0 for d in r5["nk_cytotoxicity"]["donors"]
    }
    r5["assay_controls"]["surface_hla_abc_pct"] = 1.99
    r5["assay_controls"]["surface_hla_e_pct"] = 1.99
    r5["reportable_stratifications"]["cmv_serostatus_lysis_pct"] = {"CMV_POS": 15.0, "CMV_NEG": 15.0}
    cases.append(("T05_exact_boundary_pass", evaluate_gate52_onull_innate_record(r5)["decision"] == "PASS_GATE_52_ONULL_INNATE_CLEARED"))

    # 6-9: Ineligible products rejected (Design A, Open-S, Open-C, O-miR-Open)
    for idx, bad_pid in enumerate(("A", "Open-S", "Open-C", "O-miR-Open"), 6):
        r = _clone()
        r["product_id"] = bad_pid
        ev = evaluate_gate52_onull_innate_record(r)
        cases.append((f"T{idx:02d}_reject_ineligible_{bad_pid}", ev["decision"] == "FAIL_GATE_52_ONULL_INNATE" and not ev["passed"]))

    # 10-11: Foreign gate_source & whitespace padded lot_id rejected
    r10 = _clone()
    r10["gate_source"] = "GATE-51"
    cases.append(("T10_reject_foreign_gate_source", evaluate_gate52_onull_innate_record(r10)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r11 = _clone()
    r11["lot_id"] = " LOT-ONULL-SYN-001 "
    cases.append(("T11_reject_whitespace_lot_id", evaluate_gate52_onull_innate_record(r11)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))

    # 12-15: NK cytotoxicity breaches (resting >15, resting U95 >20, primed >15, primed U95 >20)
    for idx, (arm, field, val) in enumerate([
        ("resting_arm", "mean_lysis_pct", 15.01),
        ("resting_arm", "u95_lysis_pct", 20.01),
        ("ifng_primed_arm", "mean_lysis_pct", 15.01),
        ("ifng_primed_arm", "u95_lysis_pct", 20.01),
    ], 12):
        r = _clone()
        r["nk_cytotoxicity"][arm][field] = val
        cases.append((f"T{idx:02d}_nk_breach_{arm}_{field}", evaluate_gate52_onull_innate_record(r)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))

    # 16-18: Resting-only omission (missing primed arm), <6 donors, all-CMV-negative panel -> HOLD
    r16 = _clone()
    r16["nk_cytotoxicity"].pop("ifng_primed_arm")
    cases.append(("T16_hold_missing_primed_arm", evaluate_gate52_onull_innate_record(r16)["decision"] == "HOLD_GATE_52_ONULL_INNATE"))
    r17 = _clone()
    r17["nk_cytotoxicity"]["donors"] = r17["nk_cytotoxicity"]["donors"][:5]
    r17["nk_cytotoxicity"]["resting_arm"]["mean_lysis_pct"] = 7.64
    r17["nk_cytotoxicity"]["ifng_primed_arm"]["mean_lysis_pct"] = 10.66
    r17["reportable_stratifications"]["cmv_serostatus_lysis_pct"]["CMV_NEG"] = 9.5
    r17["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"].pop("NK_D06")
    r17["assay_controls"]["positive_control_nk_lysis_pct"] = 54.0
    cases.append(("T17_hold_underpowered_5_donors", evaluate_gate52_onull_innate_record(r17)["decision"] == "HOLD_GATE_52_ONULL_INNATE"))
    r18 = _clone()
    for d in r18["nk_cytotoxicity"]["donors"]:
        d["cmv_status"] = "CMV_NEG"
    r18["reportable_stratifications"]["cmv_serostatus_lysis_pct"]["CMV_NEG"] = 10.57
    cases.append(("T18_hold_zero_cmv_pos_donors", evaluate_gate52_onull_innate_record(r18)["decision"] == "HOLD_GATE_52_ONULL_INNATE"))

    # 19-20: All-CMV-positive panel -> HOLD; duplicate donor ID -> FAIL
    r19 = _clone()
    for d in r19["nk_cytotoxicity"]["donors"]:
        d["cmv_status"] = "CMV_POS"
    r19["reportable_stratifications"]["cmv_serostatus_lysis_pct"]["CMV_POS"] = 10.57
    cases.append(("T19_hold_zero_cmv_neg_donors", evaluate_gate52_onull_innate_record(r19)["decision"] == "HOLD_GATE_52_ONULL_INNATE"))
    r20 = _clone()
    r20["nk_cytotoxicity"]["donors"][1]["donor_id"] = "NK_D01"
    cases.append(("T20_fail_duplicate_nk_donor", evaluate_gate52_onull_innate_record(r20)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))

    # 21-26: Non-waivable phagocytosis checks (missing block, nonwaivable=False, waiver_requested=True, point >10, U95 >15, <3 donors)
    r21 = _clone()
    r21.pop("macrophage_phagocytosis")
    cases.append(("T21_fail_missing_phago", evaluate_gate52_onull_innate_record(r21)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r22 = _clone()
    r22["macrophage_phagocytosis"]["phagocytosis_nonwaivable"] = False
    cases.append(("T22_fail_phago_nonwaivable_false", evaluate_gate52_onull_innate_record(r22)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r23 = _clone()
    r23["macrophage_phagocytosis"]["waiver_requested"] = True
    cases.append(("T23_fail_phago_waiver_requested", evaluate_gate52_onull_innate_record(r23)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r24 = _clone()
    r24["macrophage_phagocytosis"]["mean_phagocytosis_pct"] = 10.01
    cases.append(("T24_fail_phago_point_gt_10", evaluate_gate52_onull_innate_record(r24)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r25 = _clone()
    r25["macrophage_phagocytosis"]["u95_phagocytosis_pct"] = 15.01
    cases.append(("T25_fail_phago_u95_gt_15", evaluate_gate52_onull_innate_record(r25)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r26 = _clone()
    r26["macrophage_phagocytosis"]["donor_ids"] = ["MAC_D01", "MAC_D02"]
    r26["macrophage_phagocytosis"]["donor_phagocytosis_pcts"] = [4.0, 4.4]
    r26["complement_phagocytosis_diagnostic"]["donor_ids"] = ["MAC_D01", "MAC_D02"]
    r26["complement_phagocytosis_diagnostic"]["opsonized_donor_phagocytosis_pcts"] = [4.2, 4.8]
    r26["complement_phagocytosis_diagnostic"]["heat_inactivated_serum_control"]["his_donor_phagocytosis_pcts"] = [3.8, 4.4]
    cases.append(("T26_hold_phago_2_donors", evaluate_gate52_onull_innate_record(r26)["decision"] == "HOLD_GATE_52_ONULL_INNATE"))

    # 27-30: Assay controls (inactive pos ctrl <30%, missing WT comparator, residual HLA-ABC >=2%, residual HLA-E >=2%)
    r27 = _clone()
    r27["assay_controls"]["positive_control_nk_lysis_pct"] = 29.9
    r27["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"] = {
        d["donor_id"]: 29.9 for d in r27["nk_cytotoxicity"]["donors"]
    }
    cases.append(("T27_fail_inactive_pos_ctrl", evaluate_gate52_onull_innate_record(r27)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r28 = _clone()
    r28["assay_controls"]["isogenic_wt_comparator_included"] = False
    cases.append(("T28_hold_missing_wt_comparator", evaluate_gate52_onull_innate_record(r28)["decision"] == "HOLD_GATE_52_ONULL_INNATE"))
    r29 = _clone()
    r29["assay_controls"]["surface_hla_abc_pct"] = 2.0
    cases.append(("T29_fail_residual_hla_abc", evaluate_gate52_onull_innate_record(r29)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r30 = _clone()
    r30["assay_controls"]["surface_hla_e_pct"] = 2.0
    cases.append(("T30_fail_residual_hla_e", evaluate_gate52_onull_innate_record(r30)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))

    # 31-35: Missing reportable stratifications (block, NK subset, CD16, CMV, activating ligand PVR) -> HOLD
    r31 = _clone()
    r31.pop("reportable_stratifications")
    cases.append(("T31_hold_missing_strat_block", evaluate_gate52_onull_innate_record(r31)["decision"] == "HOLD_GATE_52_ONULL_INNATE"))
    r32 = _clone()
    r32["reportable_stratifications"]["nk_receptor_subsets_lysis_pct"].pop("NKG2C_POS_NKG2A_NEG")
    cases.append(("T32_hold_missing_nkg2c_subset", evaluate_gate52_onull_innate_record(r32)["decision"] == "HOLD_GATE_52_ONULL_INNATE"))
    r33 = _clone()
    r33["reportable_stratifications"]["cd16_subsets_lysis_pct"].pop("CD16_DIM")
    cases.append(("T33_hold_missing_cd16_dim", evaluate_gate52_onull_innate_record(r33)["decision"] == "HOLD_GATE_52_ONULL_INNATE"))
    r34 = _clone()
    r34["reportable_stratifications"]["cmv_serostatus_lysis_pct"].pop("CMV_POS")
    cases.append(("T34_hold_missing_cmv_stratum", evaluate_gate52_onull_innate_record(r34)["decision"] == "HOLD_GATE_52_ONULL_INNATE"))
    r35 = _clone()
    r35["reportable_stratifications"]["activating_ligand_flow_panel"].pop("PVR")
    cases.append(("T35_hold_missing_pvr_flow", evaluate_gate52_onull_innate_record(r35)["decision"] == "HOLD_GATE_52_ONULL_INNATE"))

    # 36-40: Adversarial type/bound/binding attacks (bool-as-num, NaN, inverted U95 < point, cross-lot phago mismatch, non-mapping)
    r36 = _clone()
    r36["nk_cytotoxicity"]["resting_arm"]["mean_lysis_pct"] = True
    cases.append(("T36_fail_bool_as_number", evaluate_gate52_onull_innate_record(r36)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r37 = _clone()
    r37["nk_cytotoxicity"]["ifng_primed_arm"]["u95_lysis_pct"] = float("nan")
    cases.append(("T37_fail_nan_lysis", evaluate_gate52_onull_innate_record(r37)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r38 = _clone()
    r38["macrophage_phagocytosis"]["mean_phagocytosis_pct"] = 6.0
    r38["macrophage_phagocytosis"]["u95_phagocytosis_pct"] = 5.0
    cases.append(("T38_fail_inverted_u95_lt_point", evaluate_gate52_onull_innate_record(r38)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r39 = _clone()
    r39["macrophage_phagocytosis"]["lot_id"] = "OTHER-LOT-999"
    cases.append(("T39_fail_cross_lot_phago_mismatch", evaluate_gate52_onull_innate_record(r39)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    cases.append(("T40_fail_non_mapping_record", evaluate_gate52_onull_innate_record("bad") ["decision"] == "FAIL_MALFORMED_RECORD"))  # type: ignore[arg-type]

    # 41-42: NK waiver forbidden & donor-roster vs summary mean tampering rejected
    r41 = _clone()
    r41["nk_cytotoxicity"]["waiver_requested"] = True
    cases.append(("T41_fail_nk_waiver_forbidden", evaluate_gate52_onull_innate_record(r41)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r42 = _clone()
    for d in r42["nk_cytotoxicity"]["donors"]:
        d["ifng_primed_lysis_pct"] = 60.0
    cases.append(("T42_fail_donor_summary_mean_mismatch", evaluate_gate52_onull_innate_record(r42)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))

    # 43-52: Red-team audit hardening tests (A01-A12: sub-record lot/product binding, Student-t U95 outlier,
    # mean-shaving >15%, CMV subgroup discrepancy, top-level & non-bool waivers, invalid-type stratification -> FAIL)
    r43 = _clone()
    r43["reportable_stratifications"].pop("lot_id")
    cases.append(("T43_fail_omitted_strat_lot_id", evaluate_gate52_onull_innate_record(r43)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r44 = _clone()
    r44["assay_controls"]["lot_id"] = "OTHER-LOT-999"
    cases.append(("T44_fail_mismatched_ctrl_lot_id", evaluate_gate52_onull_innate_record(r44)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r45 = _clone()
    r45["nk_cytotoxicity"]["product_id"] = "Open-S"
    cases.append(("T45_fail_subrecord_product_mismatch", evaluate_gate52_onull_innate_record(r45)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r46 = _clone()
    for idx, v in enumerate((90.0, 0.0, 0.0, 0.0, 0.0, 0.0)):
        r46["nk_cytotoxicity"]["donors"][idx]["ifng_primed_lysis_pct"] = v
    r46["nk_cytotoxicity"]["ifng_primed_arm"] = {"mean_lysis_pct": 15.0, "u95_lysis_pct": 15.0}
    r46["reportable_stratifications"]["cmv_serostatus_lysis_pct"] = {"CMV_POS": 30.0, "CMV_NEG": 0.0}
    cases.append(("T46_fail_single_donor_90pct_bogus_u95", evaluate_gate52_onull_innate_record(r46)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r47 = _clone()
    for d in r47["nk_cytotoxicity"]["donors"]:
        d["ifng_primed_lysis_pct"] = 15.24
    r47["nk_cytotoxicity"]["ifng_primed_arm"] = {"mean_lysis_pct": 15.0, "u95_lysis_pct": 19.9}
    r47["reportable_stratifications"]["cmv_serostatus_lysis_pct"] = {"CMV_POS": 15.24, "CMV_NEG": 15.24}
    cases.append(("T47_fail_mean_shaving_15p24_past_ceiling", evaluate_gate52_onull_innate_record(r47)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r48 = _clone()
    r48["reportable_stratifications"]["cmv_serostatus_lysis_pct"] = {"CMV_POS": 2.0, "CMV_NEG": 2.0}
    cases.append(("T48_fail_falsified_cmv_stratum_summary", evaluate_gate52_onull_innate_record(r48)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r49 = _clone()
    r49["waiver_requested"] = True
    cases.append(("T49_fail_toplevel_waiver_flag", evaluate_gate52_onull_innate_record(r49)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r50 = _clone()
    r50["macrophage_phagocytosis"]["waiver_requested"] = "true"
    cases.append(("T50_fail_nonbool_string_waiver_flag", evaluate_gate52_onull_innate_record(r50)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r51 = _clone()
    r51["reportable_stratifications"]["nk_receptor_subsets_lysis_pct"]["NKG2A_POS_NKG2C_NEG"] = True
    cases.append(("T51_fail_bool_in_stratification_emits_fail", evaluate_gate52_onull_innate_record(r51)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))
    r52 = _clone()
    r52["reportable_stratifications"]["cd16_subsets_lysis_pct"]["CD16_POS"] = -5.0
    cases.append(("T52_fail_negative_stratification_emits_fail", evaluate_gate52_onull_innate_record(r52)["decision"] == "FAIL_GATE_52_ONULL_INNATE"))

    # 53-56 (R2-LATE-06): Per-donor phagocytosis recomputation & same-plate plate_id binding
    r53 = _clone()
    r53["macrophage_phagocytosis"].pop("donor_phagocytosis_pcts")
    cases.append(("T53_hold_missing_phago_per_donor_values", evaluate_gate52_onull_innate_record(r53)["decision"] == "HOLD_GATE_52_ONULL_INNATE"))
    r54 = _clone()
    r54["macrophage_phagocytosis"]["donor_phagocytosis_pcts"] = [18.0, 20.0, 22.0]
    ev54 = evaluate_gate52_onull_innate_record(r54)
    cases.append((
        "T54_fail_phago_summary_disagrees_with_donors",
        ev54["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("PHAGOCYTOSIS_MEAN_DISAGREES_WITH_DONORS" in x for x in ev54["fail_reasons"]),
    ))
    r55 = _clone()
    r55["assay_controls"].pop("plate_id")
    cases.append(("T55_hold_missing_controls_plate_id", evaluate_gate52_onull_innate_record(r55)["decision"] == "HOLD_GATE_52_ONULL_INNATE"))
    r56 = _clone()
    r56["assay_controls"]["plate_id"] = "PLATE-OTHER-999"
    ev56 = evaluate_gate52_onull_innate_record(r56)
    cases.append((
        "T56_fail_mismatched_controls_plate_id",
        ev56["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("ASSAY_CONTROLS_PLATE_ID_MISMATCH" in x for x in ev56["fail_reasons"]),
    ))

    # T57 onwards. Exercise each independent observation and the complete
    # roster, including a missing summary block and coherent grouped means.
    for arm, tag in (("resting_arm", "NK_RESTING"), ("ifng_primed_arm", "NK_IFNG_PRIMED"),
                     ("macrophage_phagocytosis", "PHAGOCYTOSIS")):
        nk_arm = arm != "macrophage_phagocytosis"
        suffix = "lysis_pct" if nk_arm else "phagocytosis_pct"
        mean, upper = "mean_" + suffix, "u95_" + suffix
        limit = MAX_NK_LYSIS_POINT_PCT if nk_arm else MAX_PHAGO_POINT_PCT
        bound = MAX_NK_LYSIS_U95_PCT if nk_arm else MAX_PHAGO_U95_PCT

        def fixture(point: float, u95: float):
            rec = _clone()
            parent = rec["nk_cytotoxicity"] if nk_arm else rec
            summary = parent[arm]
            summary.update({mean: point, upper: u95})
            if nk_arm:
                for donor in parent["donors"]:
                    donor[arm.removesuffix("_arm") + "_lysis_pct"] = point
                if arm == "ifng_primed_arm":
                    rec["reportable_stratifications"]["cmv_serostatus_lysis_pct"] = {
                        "CMV_POS": point, "CMV_NEG": point,
                    }
            else:
                summary["donor_phagocytosis_pcts"] = [point] * 3
            return rec, parent, summary

        for mode in ("point", "upper", "roster", "both", "block"):
            if mode == "block" and not nk_arm:
                continue  # The macrophage roster lives inside this block.
            rec, parent, summary = fixture(99.0, 99.0)
            missing = [upper]
            breach = "EMPIRICAL_MEAN"
            if mode == "point":
                breach = "POINT"
            elif mode == "upper":
                missing, breach = [mean], "U95"
            elif mode == "both":
                missing = [mean, upper]
            elif mode == "roster":
                summary[mean] = limit
            if mode == "block":
                del parent[arm]
                holds = [f"HOLD_MISSING_{tag}_ARM"]
            else:
                for key in missing:
                    del summary[key]
                holds = [f"HOLD_{tag}_MISSING_{key.upper()}" for key in missing]
            ev = evaluate_gate52_onull_innate_record(rec)
            cases.append((
                f"T{len(cases)+1}_{tag}_{mode}_failure_dominates_missing",
                ev["decision"] == "FAIL_GATE_52_ONULL_INNATE"
                and all(h in ev["hold_reasons"] for h in holds)
                and any(r.startswith(f"FAIL_{tag}_{breach}_EXCEEDS_") for r in ev["fail_reasons"]),
            ))
        for axis in ("point", "upper"):
            for delta in (-0.01, 0.0, 0.01):
                rec, _, _ = fixture(limit + (delta if axis == "point" else 0.0),
                                    bound + (delta if axis == "upper" else 0.0))
                expected = "FAIL_GATE_52_ONULL_INNATE" if delta > 0 else "PASS_GATE_52_ONULL_INNATE_CLEARED"
                cases.append((f"T{len(cases)+1}_{tag}_{axis}_{delta:+.2f}",
                              evaluate_gate52_onull_innate_record(rec)["decision"] == expected))

    # T89-T110 (IIP-0091 / DEC-174): Macrophage plate binding & qualified complement-opsonized diagnostic graded HOLD
    # 89-91: Macrophage plate_id & isogenic WT binding
    r89 = _clone()
    r89["macrophage_phagocytosis"].pop("plate_id")
    ev89 = evaluate_gate52_onull_innate_record(r89)
    cases.append(("T89_hold_missing_phago_plate_id", ev89["decision"] == "HOLD_GATE_52_ONULL_INNATE" and not ev89["phagocytosis_same_plate_verified"]))

    r90 = _clone()
    r90["assay_controls"]["phagocytosis_plate_id"] = "PLATE-MAC-WRONG"
    ev90 = evaluate_gate52_onull_innate_record(r90)
    cases.append(("T90_fail_phago_plate_id_mismatch", ev90["decision"] == "FAIL_GATE_52_ONULL_INNATE" and any("PHAGOCYTOSIS_PLATE_ID_MISMATCH" in x for x in ev90["fail_reasons"])))

    r91 = _clone()
    r91["macrophage_phagocytosis"]["isogenic_wt_comparator_included"] = False
    ev91 = evaluate_gate52_onull_innate_record(r91)
    cases.append(("T91_hold_missing_phago_wt_comparator", ev91["decision"] == "HOLD_GATE_52_ONULL_INNATE" and not ev91["phagocytosis_isogenic_wt_comparator_included"]))

    # 92-97: Complement diagnostic presence, plate/lot/donor integrity & waiver blocks
    r92 = _clone()
    r92.pop("complement_phagocytosis_diagnostic")
    ev92 = evaluate_gate52_onull_innate_record(r92)
    cases.append(("T92_hold_missing_complement_block", ev92["decision"] == "HOLD_GATE_52_ONULL_INNATE" and ev92["complement_diagnostic_status"] == "HOLD_INCOMPLETE_OR_UNQUALIFIED_SERUM"))

    r93 = _clone()
    r93["complement_phagocytosis_diagnostic"]["plate_id"] = "PLATE-OTHER-MAC"
    ev93 = evaluate_gate52_onull_innate_record(r93)
    cases.append(("T93_fail_complement_plate_mismatch", ev93["decision"] == "FAIL_GATE_52_ONULL_INNATE" and ev93["complement_diagnostic_status"] == "FAIL_INTEGRITY"))

    r94 = _clone()
    r94["complement_phagocytosis_diagnostic"]["donor_ids"] = ["MAC_D01", "MAC_D02", "MAC_D99"]
    ev94 = evaluate_gate52_onull_innate_record(r94)
    cases.append(("T94_fail_complement_donor_roster_mismatch", ev94["decision"] == "FAIL_GATE_52_ONULL_INNATE" and any("DONOR_ROSTER_MISMATCH" in x for x in ev94["fail_reasons"])))

    r95 = _clone()
    r95["complement_phagocytosis_diagnostic"]["lot_id"] = "OTHER-LOT-777"
    ev95 = evaluate_gate52_onull_innate_record(r95)
    cases.append(("T95_fail_complement_cross_lot", ev95["decision"] == "FAIL_GATE_52_ONULL_INNATE" and any("COMPLEMENT_DIAGNOSTIC_LOT_ID" in x for x in ev95["fail_reasons"])))

    r96 = _clone()
    r96["complement_phagocytosis_diagnostic"]["waiver_requested"] = True
    ev96 = evaluate_gate52_onull_innate_record(r96)
    cases.append(("T96_fail_complement_waiver_forbidden", ev96["decision"] == "FAIL_GATE_52_ONULL_INNATE" and any("WAIVER_FORBIDDEN" in x for x in ev96["fail_reasons"])))

    r97 = _clone()
    r97["complement_phagocytosis_diagnostic"]["opsonized_donor_phagocytosis_pcts"] = [14.0, 15.0, 16.0]
    ev97 = evaluate_gate52_onull_innate_record(r97)
    cases.append(("T97_fail_complement_mean_disagrees_with_donors", ev97["decision"] == "FAIL_GATE_52_ONULL_INNATE" and any("COMPLEMENT_OPSONIZED_MEAN_DISAGREES" in x for x in ev97["fail_reasons"])))

    # 98-103: Serum qualification, HIS control, and C3b/iC3b flow omissions -> HOLD
    for idx_s, (label_s, mut_fn) in enumerate([
        ("T98_hold_unqualified_ch50", lambda rec: rec["complement_phagocytosis_diagnostic"]["serum_qualification"].update(ch50_qualified=False)),
        ("T99_hold_unqualified_ah50", lambda rec: rec["complement_phagocytosis_diagnostic"]["serum_qualification"].update(ah50_qualified=False)),
        ("T100_hold_unscreened_anti_hla", lambda rec: rec["complement_phagocytosis_diagnostic"]["serum_qualification"].update(anti_hla_antibody_status="UNSCREENED")),
        ("T101_hold_unscreened_non_hla", lambda rec: rec["complement_phagocytosis_diagnostic"]["serum_qualification"].update(non_hla_antibody_status="UNSCREENED")),
        ("T102_hold_missing_his_control", lambda rec: rec["complement_phagocytosis_diagnostic"].pop("heat_inactivated_serum_control")),
        ("T103_hold_missing_c3b_flow", lambda rec: rec["complement_phagocytosis_diagnostic"].pop("surface_c3b_ic3b_flow")),
    ], 98):
        rs = _clone()
        mut_fn(rs)
        evs = evaluate_gate52_onull_innate_record(rs)
        cases.append((
            label_s,
            evs["decision"] == "HOLD_GATE_52_ONULL_INNATE"
            and evs["complement_diagnostic_status"] == "HOLD_INCOMPLETE_OR_UNQUALIFIED_SERUM"
            and evs["fail_reasons"] == [],
        ))

    # 104-106: Elevated complement phagocytosis triggers GRADED HOLD (NEVER hard FAIL)
    r104 = _clone()
    r104["complement_phagocytosis_diagnostic"]["opsonized_donor_phagocytosis_pcts"] = [10.5, 11.0, 11.5]
    r104["complement_phagocytosis_diagnostic"]["mean_opsonized_phagocytosis_pct"] = 11.0
    r104["complement_phagocytosis_diagnostic"]["u95_opsonized_phagocytosis_pct"] = 12.5
    r104["complement_phagocytosis_diagnostic"]["heat_inactivated_serum_control"]["his_donor_phagocytosis_pcts"] = [8.5, 9.0, 9.5]
    r104["complement_phagocytosis_diagnostic"]["heat_inactivated_serum_control"]["his_mean_phagocytosis_pct"] = 9.0
    ev104 = evaluate_gate52_onull_innate_record(r104)
    cases.append((
        "T104_graded_hold_complement_mean_gt_10_not_fail",
        ev104["decision"] == "HOLD_GATE_52_ONULL_INNATE"
        and ev104["complement_diagnostic_graded_hold"] is True
        and ev104["complement_diagnostic_status"] == "GRADED_HOLD_COMPLEMENT_ELEVATED"
        and ev104["fail_reasons"] == [],
    ))

    r105 = _clone()
    r105["complement_phagocytosis_diagnostic"]["opsonized_donor_phagocytosis_pcts"] = [3.5, 7.5, 11.5]
    r105["complement_phagocytosis_diagnostic"]["mean_opsonized_phagocytosis_pct"] = 7.5
    r105["complement_phagocytosis_diagnostic"]["u95_opsonized_phagocytosis_pct"] = 16.0
    r105["complement_phagocytosis_diagnostic"]["heat_inactivated_serum_control"]["his_donor_phagocytosis_pcts"] = [4.0, 4.5, 5.0]
    r105["complement_phagocytosis_diagnostic"]["heat_inactivated_serum_control"]["his_mean_phagocytosis_pct"] = 4.5
    ev105 = evaluate_gate52_onull_innate_record(r105)
    cases.append((
        "T105_graded_hold_complement_u95_gt_15_not_fail",
        ev105["decision"] == "HOLD_GATE_52_ONULL_INNATE"
        and ev105["complement_diagnostic_graded_hold"] is True
        and ev105["complement_diagnostic_status"] == "GRADED_HOLD_COMPLEMENT_ELEVATED"
        and ev105["fail_reasons"] == [],
    ))

    r106 = _clone()
    r106["complement_phagocytosis_diagnostic"]["opsonized_donor_phagocytosis_pcts"] = [8.0, 8.5, 9.0]
    r106["complement_phagocytosis_diagnostic"]["mean_opsonized_phagocytosis_pct"] = 8.5
    r106["complement_phagocytosis_diagnostic"]["u95_opsonized_phagocytosis_pct"] = 10.0
    r106["complement_phagocytosis_diagnostic"]["heat_inactivated_serum_control"]["his_donor_phagocytosis_pcts"] = [2.5, 3.0, 3.5]
    r106["complement_phagocytosis_diagnostic"]["heat_inactivated_serum_control"]["his_mean_phagocytosis_pct"] = 3.0
    ev106 = evaluate_gate52_onull_innate_record(r106)
    cases.append((
        "T106_graded_hold_complement_nhs_minus_his_gt_5pp_not_fail",
        ev106["decision"] == "HOLD_GATE_52_ONULL_INNATE"
        and ev106["complement_diagnostic_graded_hold"] is True
        and ev106["complement_diagnostic_status"] == "GRADED_HOLD_COMPLEMENT_ELEVATED"
        and ev106["fail_reasons"] == [],
    ))

    # 107-109: Watch band (5-10% with delta <= 5 pp and u95 <= 15%) passes with diagnostic_warnings; boundaries exact
    r107 = _clone()
    r107["complement_phagocytosis_diagnostic"]["opsonized_donor_phagocytosis_pcts"] = [6.5, 7.0, 7.5]
    r107["complement_phagocytosis_diagnostic"]["mean_opsonized_phagocytosis_pct"] = 7.0
    r107["complement_phagocytosis_diagnostic"]["u95_opsonized_phagocytosis_pct"] = 9.0
    r107["complement_phagocytosis_diagnostic"]["heat_inactivated_serum_control"]["his_donor_phagocytosis_pcts"] = [3.5, 4.0, 4.5]
    r107["complement_phagocytosis_diagnostic"]["heat_inactivated_serum_control"]["his_mean_phagocytosis_pct"] = 4.0
    ev107 = evaluate_gate52_onull_innate_record(r107)
    cases.append((
        "T107_watch_band_5_to_10pct_passes_with_warning",
        ev107["decision"] == "PASS_GATE_52_ONULL_INNATE_CLEARED"
        and ev107["complement_diagnostic_graded_hold"] is False
        and ev107["complement_diagnostic_status"] == "DIAGNOSTIC_WATCH_5_TO_10PCT"
        and ev107["diagnostic_warnings"] == ["DIAGNOSTIC_WATCH_COMPLEMENT_OPSONIZED_MEAN_5_TO_10PCT"],
    ))

    r108 = _clone()
    r108["complement_phagocytosis_diagnostic"]["opsonized_donor_phagocytosis_pcts"] = [4.5, 5.0, 5.5]
    r108["complement_phagocytosis_diagnostic"]["mean_opsonized_phagocytosis_pct"] = 5.0
    r108["complement_phagocytosis_diagnostic"]["u95_opsonized_phagocytosis_pct"] = 7.0
    ev108 = evaluate_gate52_onull_innate_record(r108)
    cases.append((
        "T108_exact_5p0_complement_diagnostic_clear",
        ev108["decision"] == "PASS_GATE_52_ONULL_INNATE_CLEARED"
        and ev108["complement_diagnostic_status"] == "DIAGNOSTIC_CLEAR"
        and ev108["diagnostic_warnings"] == [],
    ))

    r109 = _clone()
    r109["complement_phagocytosis_diagnostic"]["opsonized_donor_phagocytosis_pcts"] = [9.5, 10.0, 10.5]
    r109["complement_phagocytosis_diagnostic"]["mean_opsonized_phagocytosis_pct"] = 10.0
    r109["complement_phagocytosis_diagnostic"]["u95_opsonized_phagocytosis_pct"] = 15.0
    r109["complement_phagocytosis_diagnostic"]["heat_inactivated_serum_control"]["his_donor_phagocytosis_pcts"] = [4.5, 5.0, 5.5]
    r109["complement_phagocytosis_diagnostic"]["heat_inactivated_serum_control"]["his_mean_phagocytosis_pct"] = 5.0
    ev109 = evaluate_gate52_onull_innate_record(r109)
    cases.append((
        "T109_exact_10p0_u95_15p0_delta_5p0_watch_passes",
        ev109["decision"] == "PASS_GATE_52_ONULL_INNATE_CLEARED"
        and ev109["complement_diagnostic_status"] == "DIAGNOSTIC_WATCH_5_TO_10PCT",
    ))

    # 110: Underreported complement U95 vs empirical Student-t -> FAIL_INTEGRITY
    r110 = _clone()
    r110["complement_phagocytosis_diagnostic"]["opsonized_donor_phagocytosis_pcts"] = [1.0, 5.0, 9.0]
    r110["complement_phagocytosis_diagnostic"]["mean_opsonized_phagocytosis_pct"] = 5.0
    r110["complement_phagocytosis_diagnostic"]["u95_opsonized_phagocytosis_pct"] = 5.5
    ev110 = evaluate_gate52_onull_innate_record(r110)
    cases.append((
        "T110_fail_complement_underreported_u95",
        ev110["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("COMPLEMENT_OPSONIZED_REPORTED_U95_BELOW_EMPIRICAL_T95" in x for x in ev110["fail_reasons"]),
    ))

    # T111-T132 (IIP-0094 / DEC-177): Per-stratum CMV NK-lysis bounds (resting & primed, symmetric CMV+/CMV-),
    # >= 3 & >= 1/3 donor balance floor, partial-missing/empty-roster fail dominance, IEEE 754 precision,
    # optional resting CMV summary validation, Arm-Z fail dominance, and per-stratum U95 watch warnings.
    def _build_nk_roster(pos_p: Sequence[float], neg_p: Sequence[float], pos_r: Optional[Sequence[float]] = None, neg_r: Optional[Sequence[float]] = None, product_id: str = "O-Null-v2") -> Dict[str, Any]:
        rec = _clone(product_id=product_id)
        pr = list(pos_r) if pos_r is not None else [5.0] * len(pos_p)
        nr = list(neg_r) if neg_r is not None else [5.0] * len(neg_p)
        donors_list: List[Dict[str, Any]] = []
        d_idx = 1
        for rv, pv in zip(pr, pos_p):
            donors_list.append({"donor_id": f"NK_D{d_idx:02d}", "cmv_status": "CMV_POS", "resting_lysis_pct": rv, "ifng_primed_lysis_pct": pv})
            d_idx += 1
        for rv, pv in zip(nr, neg_p):
            donors_list.append({"donor_id": f"NK_D{d_idx:02d}", "cmv_status": "CMV_NEG", "resting_lysis_pct": rv, "ifng_primed_lysis_pct": pv})
            d_idx += 1
        all_r = pr + nr
        all_p = list(pos_p) + list(neg_p)
        mr, u95r = _empirical_mean_and_u95(all_r)
        mp, u95p = _empirical_mean_and_u95(all_p)
        rec["nk_cytotoxicity"]["donors"] = donors_list
        rec["nk_cytotoxicity"]["resting_arm"] = {"mean_lysis_pct": round(mr, 4), "u95_lysis_pct": round(u95r, 4)}
        rec["nk_cytotoxicity"]["ifng_primed_arm"] = {"mean_lysis_pct": round(mp, 4), "u95_lysis_pct": round(u95p, 4)}
        rec["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"] = {
            d["donor_id"]: 54.0 for d in donors_list
        }
        rec["assay_controls"]["positive_control_nk_lysis_pct"] = 54.0
        rec["reportable_stratifications"]["cmv_serostatus_lysis_pct"] = {
            "CMV_POS": round(sum(pos_p) / len(pos_p), 4),
            "CMV_NEG": round(sum(neg_p) / len(neg_p), 4),
        }
        return rec

    # 111-114: Issue #94 exact dilution exploits must FAIL (dominating HOLD for <3 or <1/3)
    ev111 = evaluate_gate52_onull_innate_record(_build_nk_roster([26.35, 26.35], [0.0] * 4))
    cases.append((
        "T111_fail_iip0094_n6_worst_26p35_dominates_hold",
        ev111["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("IFNG_PRIMED_CMV_POS_EMPIRICAL_MEAN_EXCEEDS_15.0PCT" in x for x in ev111["fail_reasons"])
        and any("CMV_POS_STRATUM_EXCEEDS_15.0PCT" in x for x in ev111["fail_reasons"])
        and any("HOLD_NK_INSUFFICIENT_CMV_POS_DONORS" in x for x in ev111["hold_reasons"]),
    ))

    ev112 = evaluate_gate52_onull_innate_record(_build_nk_roster([22.0, 22.0], [11.0] * 4))
    cases.append((
        "T112_fail_iip0094_n6_realistic_22_11",
        ev112["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("IFNG_PRIMED_CMV_POS_EMPIRICAL_MEAN_EXCEEDS_15.0PCT" in x for x in ev112["fail_reasons"]),
    ))

    ev113 = evaluate_gate52_onull_innate_record(_build_nk_roster([91.32, 91.32], [0.0] * 18))
    cases.append((
        "T113_fail_iip0094_n20_k2_91p32_and_proportion_hold",
        ev113["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("IFNG_PRIMED_CMV_POS_EMPIRICAL_MEAN_EXCEEDS_15.0PCT" in x for x in ev113["fail_reasons"])
        and any("HOLD_NK_CMV_POS_PROPORTION_BELOW_ONE_THIRD" in x for x in ev113["hold_reasons"]),
    ))

    ev114 = evaluate_gate52_onull_innate_record(_build_nk_roster([68.57] * 3, [0.0] * 17))
    cases.append((
        "T114_fail_iip0094_n20_k3_68p57_and_proportion_hold",
        ev114["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("IFNG_PRIMED_CMV_POS_EMPIRICAL_MEAN_EXCEEDS_15.0PCT" in x for x in ev114["fail_reasons"])
        and any("HOLD_NK_CMV_POS_PROPORTION_BELOW_ONE_THIRD" in x for x in ev114["hold_reasons"]),
    ))

    # 115-117: Symmetric CMV_NEG primed breach and resting-arm CMV_POS / CMV_NEG breaches
    ev115 = evaluate_gate52_onull_innate_record(_build_nk_roster([8.0] * 3, [15.01] * 3))
    cases.append((
        "T115_fail_primed_cmv_neg_exceeds_15",
        ev115["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("IFNG_PRIMED_CMV_NEG_EMPIRICAL_MEAN_EXCEEDS_15.0PCT" in x for x in ev115["fail_reasons"]),
    ))

    ev116 = evaluate_gate52_onull_innate_record(_build_nk_roster([10.0] * 3, [10.0] * 3, [16.0] * 3, [5.0] * 3))
    cases.append((
        "T116_fail_resting_cmv_pos_exceeds_15",
        ev116["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("RESTING_CMV_POS_EMPIRICAL_MEAN_EXCEEDS_15.0PCT" in x for x in ev116["fail_reasons"]),
    ))

    ev117 = evaluate_gate52_onull_innate_record(_build_nk_roster([10.0] * 3, [10.0] * 3, [5.0] * 3, [16.0] * 3))
    cases.append((
        "T117_fail_resting_cmv_neg_exceeds_15",
        ev117["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("RESTING_CMV_NEG_EMPIRICAL_MEAN_EXCEEDS_15.0PCT" in x for x in ev117["fail_reasons"]),
    ))

    # 118-120: IEEE 754 exact 15.0 boundary PASS, 0.15 pp stratum mean-shaving FAIL, reported-only >15.0 FAIL
    ev118 = evaluate_gate52_onull_innate_record(_build_nk_roster([14.7, 15.1, 15.2], [10.0] * 3))
    cases.append((
        "T118_pass_ieee754_exact_15p0_stratum_mean",
        ev118["decision"] == "PASS_GATE_52_ONULL_INNATE_CLEARED"
        and ev118["ifng_primed_cmv_pos_nk_mean_lysis_pct"] == 15.0,
    ))

    r119 = _build_nk_roster([15.14, 15.14, 15.14], [10.0] * 3)
    r119["reportable_stratifications"]["cmv_serostatus_lysis_pct"]["CMV_POS"] = 15.0
    ev119 = evaluate_gate52_onull_innate_record(r119)
    cases.append((
        "T119_fail_cmv_stratum_mean_shaving_15p14",
        ev119["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("IFNG_PRIMED_CMV_POS_EMPIRICAL_MEAN_EXCEEDS_15.0PCT" in x for x in ev119["fail_reasons"]),
    ))

    r120 = _build_nk_roster([14.95, 14.95, 14.95], [10.0] * 3)
    r120["reportable_stratifications"]["cmv_serostatus_lysis_pct"]["CMV_POS"] = 15.05
    ev120 = evaluate_gate52_onull_innate_record(r120)
    cases.append((
        "T120_fail_reported_cmv_stratum_15p05_exceeds_15",
        ev120["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("CMV_POS_STRATUM_EXCEEDS_15.0PCT" in x for x in ev120["fail_reasons"]),
    ))

    # 121-125: Donor balance floor (>= 3 and >= 1/3) boundaries on clean lysis
    ev121 = evaluate_gate52_onull_innate_record(_build_nk_roster([10.0] * 2, [10.0] * 4))
    cases.append((
        "T121_hold_clean_n6_2_4_below_min_3",
        ev121["decision"] == "HOLD_GATE_52_ONULL_INNATE"
        and ev121["fail_reasons"] == []
        and any("HOLD_NK_INSUFFICIENT_CMV_POS_DONORS" in x for x in ev121["hold_reasons"]),
    ))

    ev122 = evaluate_gate52_onull_innate_record(_build_nk_roster([10.0] * 3, [10.0] * 6))
    cases.append((
        "T122_pass_clean_n9_3_6_exact_one_third",
        ev122["decision"] == "PASS_GATE_52_ONULL_INNATE_CLEARED",
    ))

    ev123 = evaluate_gate52_onull_innate_record(_build_nk_roster([10.0] * 3, [10.0] * 7))
    cases.append((
        "T123_hold_clean_n10_3_7_below_one_third",
        ev123["decision"] == "HOLD_GATE_52_ONULL_INNATE"
        and ev123["fail_reasons"] == []
        and any("HOLD_NK_CMV_POS_PROPORTION_BELOW_ONE_THIRD" in x for x in ev123["hold_reasons"]),
    ))

    ev124 = evaluate_gate52_onull_innate_record(_build_nk_roster([10.0] * 4, [10.0] * 6))
    cases.append((
        "T124_pass_clean_n10_4_6_above_one_third",
        ev124["decision"] == "PASS_GATE_52_ONULL_INNATE_CLEARED",
    ))

    ev125 = evaluate_gate52_onull_innate_record(_build_nk_roster([10.0] * 14, [10.0] * 6))
    cases.append((
        "T125_hold_clean_n20_14_6_cmv_neg_below_one_third",
        ev125["decision"] == "HOLD_GATE_52_ONULL_INNATE"
        and ev125["fail_reasons"] == []
        and any("HOLD_NK_CMV_NEG_PROPORTION_BELOW_ONE_THIRD" in x for x in ev125["hold_reasons"]),
    ))

    # 126-128: Missing donors + reported >15 FAIL, partial missing donor lower-bound >15 FAIL, Arm-Z fail dominance
    r126 = _clone()
    r126["nk_cytotoxicity"].pop("donors")
    r126["reportable_stratifications"]["cmv_serostatus_lysis_pct"] = {"CMV_POS": 26.35, "CMV_NEG": 5.0}
    ev126 = evaluate_gate52_onull_innate_record(r126)
    cases.append((
        "T126_fail_missing_donors_reported_cmv_gt_15_dominates_hold",
        ev126["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("CMV_POS_STRATUM_EXCEEDS_15.0PCT" in x for x in ev126["fail_reasons"]),
    ))

    r127 = _build_nk_roster([25.0, 25.0, 0.0], [5.0, 5.0, 5.0])
    r127["nk_cytotoxicity"]["donors"][2]["ifng_primed_lysis_pct"] = None
    r127["nk_cytotoxicity"]["ifng_primed_arm"] = {"mean_lysis_pct": 10.0, "u95_lysis_pct": 14.0}
    r127["reportable_stratifications"]["cmv_serostatus_lysis_pct"] = {"CMV_POS": 14.0, "CMV_NEG": 5.0}
    ev127 = evaluate_gate52_onull_innate_record(r127)
    cases.append((
        "T127_fail_partial_missing_donor_min_possible_stratum_mean_gt_15",
        ev127["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("IFNG_PRIMED_CMV_POS_MIN_POSSIBLE_MEAN_EXCEEDS_15.0PCT" in x for x in ev127["fail_reasons"]),
    ))

    ev128 = evaluate_gate52_onull_innate_record(_build_nk_roster([18.0] * 3, [5.0] * 3, product_id="Arm-Z-Open-EP"))
    cases.append((
        "T128_fail_arm_z_stratum_breach_dominates_identity_hold",
        ev128["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and "HOLD_GATE52_UNRESOLVED_ARM_Z_INHERITANCE" in ev128["hold_reasons"]
        and any("IFNG_PRIMED_CMV_POS_EMPIRICAL_MEAN_EXCEEDS_15.0PCT" in x for x in ev128["fail_reasons"]),
    ))

    # 129-130: Optional cmv_serostatus_resting_lysis_pct (valid PASS vs >15/mismatch FAIL)
    r129 = _clone()
    r129["reportable_stratifications"]["cmv_serostatus_resting_lysis_pct"] = {"CMV_POS": 8.27, "CMV_NEG": 6.73}
    cases.append(("T129_pass_optional_resting_cmv_summary_valid", evaluate_gate52_onull_innate_record(r129)["decision"] == "PASS_GATE_52_ONULL_INNATE_CLEARED"))

    r130 = _clone()
    r130["reportable_stratifications"]["cmv_serostatus_resting_lysis_pct"] = {"CMV_POS": 16.0, "CMV_NEG": 6.73}
    ev130 = evaluate_gate52_onull_innate_record(r130)
    cases.append((
        "T130_fail_optional_resting_cmv_summary_gt_15_and_mismatch",
        ev130["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("FAIL_RESTING_CMV_POS_STRATUM_EXCEEDS_15.0PCT" in x for x in ev130["fail_reasons"])
        and any("FAIL_RESTING_CMV_POS_STRATUM_DISAGREES_WITH_DONORS" in x for x in ev130["fail_reasons"]),
    ))

    # 131-132: Option A per-stratum U95 > 20.0% diagnostic watch warning (non-failing, complement status unaffected)
    ev131 = evaluate_gate52_onull_innate_record(_build_nk_roster([29.0, 8.0, 8.0], [11.0, 11.0, 11.0]))
    cases.append((
        "T131_watch_primed_cmv_pos_u95_gt_20_nonfailing_complement_clear",
        ev131["decision"] == "PASS_GATE_52_ONULL_INNATE_CLEARED"
        and ev131["complement_diagnostic_status"] == "DIAGNOSTIC_CLEAR"
        and ev131["ifng_primed_cmv_pos_nk_u95_lysis_pct"] is not None
        and ev131["ifng_primed_cmv_pos_nk_u95_lysis_pct"] > 35.0
        and "DIAGNOSTIC_WATCH_NK_IFNG_PRIMED_CMV_POS_STRATUM_U95_EXCEEDS_20.0PCT" in ev131["diagnostic_warnings"],
    ))

    ev132 = evaluate_gate52_onull_innate_record(_build_nk_roster([10.0] * 3, [10.0] * 3, [10.0] * 3, [29.0, 8.0, 8.0]))
    cases.append((
        "T132_watch_resting_cmv_neg_u95_gt_20_nonfailing_complement_clear",
        ev132["decision"] == "PASS_GATE_52_ONULL_INNATE_CLEARED"
        and ev132["complement_diagnostic_status"] == "DIAGNOSTIC_CLEAR"
        and ev132["resting_cmv_neg_nk_u95_lysis_pct"] is not None
        and ev132["resting_cmv_neg_nk_u95_lysis_pct"] > 35.0
        and "DIAGNOSTIC_WATCH_NK_RESTING_CMV_NEG_STRATUM_U95_EXCEEDS_20.0PCT" in ev132["diagnostic_warnings"],
    ))

    # T133-T154 (IIP-0095 / DEC-178): Per-donor NK effector competence control (>= 30.0% per donor,
    # 1:1 keyed to nk_cytotoxicity.donors), orthogonal target allowlist, scalar-vs-donor cross-check,
    # partial-missing impossibility, and closing Issue #95 symmetric & asymmetric masking exploits.
    r133 = _build_nk_roster([17.0, 17.0, 0.0], [17.0, 17.0, 0.0])
    r133["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"] = {
        "NK_D01": 55.0, "NK_D02": 55.0, "NK_D03": 10.0,
        "NK_D04": 55.0, "NK_D05": 55.0, "NK_D06": 10.0,
    }
    r133["assay_controls"]["positive_control_nk_lysis_pct"] = 40.0
    ev133 = evaluate_gate52_onull_innate_record(r133)
    cases.append((
        "T133_fail_iip0095_masked_17_17_0_subfloor_donors",
        ev133["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and ev133["positive_control_nk_min_donor_lysis_pct"] == 10.0
        and ev133["positive_control_nk_all_donors_competent"] is False
        and any("FAIL_INACTIVE_NK_DONOR_POSITIVE_CONTROL" in x for x in ev133["fail_reasons"]),
    ))

    r134 = _clone()
    r134["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"] = {
        "NK_D01": 58.82, "NK_D02": 58.82, "NK_D03": 58.82,
        "NK_D04": 58.82, "NK_D05": 58.82, "NK_D06": 29.9,
    }
    r134["assay_controls"]["positive_control_nk_lysis_pct"] = 54.0
    ev134 = evaluate_gate52_onull_innate_record(r134)
    cases.append((
        "T134_fail_single_donor_29p9_despite_54p0_plate_mean",
        ev134["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and ev134["positive_control_nk_min_donor_lysis_pct"] == 29.9
        and ev134["positive_control_nk_all_donors_competent"] is False
        and any("FAIL_INACTIVE_NK_DONOR_POSITIVE_CONTROL (NK_D06=29.90%" in x for x in ev134["fail_reasons"]),
    ))

    r135 = _clone()
    r135["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"] = {
        "NK_D01": 60.0, "NK_D02": 60.0, "NK_D03": 30.0,
        "NK_D04": 60.0, "NK_D05": 60.0, "NK_D06": 54.0,
    }
    r135["assay_controls"]["positive_control_nk_lysis_pct"] = 54.0
    ev135 = evaluate_gate52_onull_innate_record(r135)
    cases.append((
        "T135_pass_exact_30p0_single_donor_boundary",
        ev135["decision"] == "PASS_GATE_52_ONULL_INNATE_CLEARED"
        and ev135["positive_control_nk_min_donor_lysis_pct"] == 30.0
        and ev135["positive_control_nk_all_donors_competent"] is True,
    ))

    r136 = _clone()
    r136["assay_controls"]["positive_control_target_type"] = "CYTOKINE_PRIMED_BARE_CLASS_I_NULL_CONTROL"
    ev136 = evaluate_gate52_onull_innate_record(r136)
    cases.append((
        "T136_pass_alt_allowed_orthogonal_target_type",
        ev136["decision"] == "PASS_GATE_52_ONULL_INNATE_CLEARED"
        and ev136["positive_control_target_type"] == "CYTOKINE_PRIMED_BARE_CLASS_I_NULL_CONTROL",
    ))

    r137 = _clone()
    r137["assay_controls"].pop("per_donor_positive_control_nk_lysis_pcts")
    ev137 = evaluate_gate52_onull_innate_record(r137)
    cases.append((
        "T137_hold_missing_per_donor_pos_ctrl_block",
        ev137["decision"] == "HOLD_GATE_52_ONULL_INNATE"
        and ev137["fail_reasons"] == []
        and "HOLD_MISSING_PER_DONOR_POSITIVE_CONTROL_NK_LYSIS" in ev137["hold_reasons"],
    ))

    r138 = _clone()
    r138["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"].pop("NK_D06")
    ev138 = evaluate_gate52_onull_innate_record(r138)
    cases.append((
        "T138_hold_missing_single_donor_in_per_donor_pos_ctrl",
        ev138["decision"] == "HOLD_GATE_52_ONULL_INNATE"
        and ev138["fail_reasons"] == []
        and ev138["positive_control_nk_donors_verified"] == 5
        and ev138["positive_control_nk_all_donors_competent"] is False
        and any("HOLD_MISSING_PER_DONOR_POSITIVE_CONTROL_DONOR ('NK_D06')" in x for x in ev138["hold_reasons"]),
    ))

    r139 = _clone()
    r139["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"]["NK_D06"] = None
    ev139 = evaluate_gate52_onull_innate_record(r139)
    cases.append((
        "T139_hold_none_value_for_known_donor_pos_ctrl",
        ev139["decision"] == "HOLD_GATE_52_ONULL_INNATE"
        and ev139["fail_reasons"] == []
        and ev139["positive_control_nk_donors_verified"] == 5
        and ev139["positive_control_nk_all_donors_competent"] is False,
    ))

    r140 = _clone()
    r140["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"] = [54.0] * 6
    ev140 = evaluate_gate52_onull_innate_record(r140)
    cases.append((
        "T140_fail_non_mapping_per_donor_pos_ctrl",
        ev140["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and "FAIL_INVALID_PER_DONOR_POSITIVE_CONTROL_NOT_MAPPING" in ev140["fail_reasons"],
    ))

    r141 = _clone()
    r141["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"]["NK_D99"] = 60.0
    ev141 = evaluate_gate52_onull_innate_record(r141)
    cases.append((
        "T141_fail_extra_unknown_donor_id_in_per_donor_pos_ctrl",
        ev141["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and ev141["positive_control_nk_all_donors_competent"] is False
        and any("FAIL_UNKNOWN_PER_DONOR_POSITIVE_CONTROL_DONOR_ID ('NK_D99')" in x for x in ev141["fail_reasons"]),
    ))

    r142 = _clone()
    r142["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"][" NK_D01 "] = 52.0
    ev142 = evaluate_gate52_onull_innate_record(r142)
    cases.append((
        "T142_fail_whitespace_padded_donor_key_in_per_donor_pos_ctrl",
        ev142["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("FAIL_INVALID_PER_DONOR_POSITIVE_CONTROL_DONOR_ID" in x for x in ev142["fail_reasons"]),
    ))

    t143_ok = True
    for bad_v in (True, float("nan"), -0.1, 100.1):
        r143 = _clone()
        r143["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"]["NK_D01"] = bad_v
        ev143 = evaluate_gate52_onull_innate_record(r143)
        if ev143["decision"] != "FAIL_GATE_52_ONULL_INNATE" or not any("FAIL_INVALID_PER_DONOR_POSITIVE_CONTROL_VALUE" in x for x in ev143["fail_reasons"]):
            t143_ok = False
    cases.append(("T143_fail_invalid_per_donor_pos_ctrl_values", t143_ok))

    r144 = _clone()
    r144["assay_controls"]["positive_control_nk_lysis_pct"] = 54.2
    ev144 = evaluate_gate52_onull_innate_record(r144)
    cases.append((
        "T144_fail_pos_ctrl_scalar_disagrees_with_donors",
        ev144["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("FAIL_POSITIVE_CONTROL_SCALAR_DISAGREES_WITH_DONORS" in x for x in ev144["fail_reasons"]),
    ))

    r145 = _clone()
    r145["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"] = {
        d["donor_id"]: 29.9 for d in r145["nk_cytotoxicity"]["donors"]
    }
    r145["assay_controls"]["positive_control_nk_lysis_pct"] = 30.0
    ev145 = evaluate_gate52_onull_innate_record(r145)
    cases.append((
        "T145_fail_pos_ctrl_mean_shaving_29p9_vs_30p0",
        ev145["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("FAIL_INACTIVE_NK_DONOR_POSITIVE_CONTROL" in x for x in ev145["fail_reasons"])
        and any("FAIL_INACTIVE_NK_EFFECTOR_POSITIVE_CONTROL_EMPIRICAL_MEAN" in x for x in ev145["fail_reasons"]),
    ))

    r146 = _clone()
    r146["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"] = {
        d["donor_id"]: 54.0 for d in r146["nk_cytotoxicity"]["donors"]
    }
    r146["assay_controls"]["positive_control_nk_lysis_pct"] = 53.9
    ev146 = evaluate_gate52_onull_innate_record(r146)
    cases.append((
        "T146_pass_legitimate_0p10pp_scalar_rounding_down",
        ev146["decision"] == "PASS_GATE_52_ONULL_INNATE_CLEARED"
        and ev146["positive_control_nk_min_donor_lysis_pct"] == 54.0,
    ))

    r147 = _clone()
    r147["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"] = {
        "NK_D01": 55.0, "NK_D02": 55.0, "NK_D03": 55.0, "NK_D04": 55.0, "NK_D05": 55.0,
    }
    r147["assay_controls"]["positive_control_nk_lysis_pct"] = 95.0
    ev147 = evaluate_gate52_onull_innate_record(r147)
    cases.append((
        "T147_fail_partial_missing_pos_ctrl_impossible_scalar",
        ev147["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("FAIL_POSITIVE_CONTROL_SCALAR_IMPOSSIBLE_WITH_PARTIAL_DONORS" in x for x in ev147["fail_reasons"]),
    ))

    r148 = _clone()
    r148["nk_cytotoxicity"].pop("donors")
    r148["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"] = {"NK_D01": 10.0}
    ev148 = evaluate_gate52_onull_innate_record(r148)
    cases.append((
        "T148_fail_missing_donors_still_catches_subfloor_pos_ctrl",
        ev148["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("FAIL_INACTIVE_NK_DONOR_POSITIVE_CONTROL" in x for x in ev148["fail_reasons"]),
    ))

    r149 = _clone()
    r149["assay_controls"].pop("positive_control_target_type")
    ev149 = evaluate_gate52_onull_innate_record(r149)
    cases.append((
        "T149_hold_missing_pos_ctrl_target_type",
        ev149["decision"] == "HOLD_GATE_52_ONULL_INNATE"
        and ev149["fail_reasons"] == []
        and "HOLD_MISSING_POSITIVE_CONTROL_TARGET_TYPE" in ev149["hold_reasons"],
    ))

    t150_ok = True
    for bad_t in ("O-Null-v2", "GRAFT_TARGET", "k562", " K562", True, ""):
        r150 = _clone()
        r150["assay_controls"]["positive_control_target_type"] = bad_t
        ev150 = evaluate_gate52_onull_innate_record(r150)
        if ev150["decision"] != "FAIL_GATE_52_ONULL_INNATE" or not any("FAIL_INVALID_POSITIVE_CONTROL_TARGET_TYPE" in x for x in ev150["fail_reasons"]):
            t150_ok = False
    cases.append(("T150_fail_graft_or_invalid_pos_ctrl_target_type", t150_ok))

    r151 = _clone(product_id="Arm-Z-Open-EP")
    r151["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"]["NK_D03"] = 12.0
    r151["assay_controls"]["positive_control_nk_lysis_pct"] = 47.5
    ev151 = evaluate_gate52_onull_innate_record(r151)
    cases.append((
        "T151_fail_arm_z_subfloor_pos_ctrl_dominates_identity_hold",
        ev151["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and "HOLD_GATE52_UNRESOLVED_ARM_Z_INHERITANCE" in ev151["hold_reasons"]
        and any("FAIL_INACTIVE_NK_DONOR_POSITIVE_CONTROL" in x for x in ev151["fail_reasons"]),
    ))

    r152 = _build_nk_roster([17.0, 17.0, 17.0], [17.0, 17.0, 17.0])
    r152["assay_controls"].pop("per_donor_positive_control_nk_lysis_pcts")
    ev152 = evaluate_gate52_onull_innate_record(r152)
    cases.append((
        "T152_fail_biological_lysis_breach_dominates_missing_pos_ctrl",
        ev152["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and "HOLD_MISSING_PER_DONOR_POSITIVE_CONTROL_NK_LYSIS" in ev152["hold_reasons"]
        and any("EXCEEDS_15.0PCT" in x for x in ev152["fail_reasons"]),
    ))

    r153 = _build_nk_roster([18.92, 18.92, 7.16], [18.92, 18.92, 7.16])
    r153["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"] = {
        "NK_D01": 55.0, "NK_D02": 55.0, "NK_D03": 18.0,
        "NK_D04": 55.0, "NK_D05": 55.0, "NK_D06": 18.0,
    }
    r153["assay_controls"]["positive_control_nk_lysis_pct"] = 42.67
    ev153 = evaluate_gate52_onull_innate_record(r153)
    cases.append((
        "T153_fail_optimal_partial_degradation_18p92_masking_exploit",
        ev153["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("FAIL_INACTIVE_NK_DONOR_POSITIVE_CONTROL" in x for x in ev153["fail_reasons"]),
    ))

    r154 = _build_nk_roster([22.5, 22.5, 0.0], [10.0, 10.0, 10.0])
    r154["assay_controls"]["per_donor_positive_control_nk_lysis_pcts"] = {
        "NK_D01": 60.0, "NK_D02": 60.0, "NK_D03": 5.0,
        "NK_D04": 60.0, "NK_D05": 60.0, "NK_D06": 60.0,
    }
    r154["assay_controls"]["positive_control_nk_lysis_pct"] = 50.83
    ev154 = evaluate_gate52_onull_innate_record(r154)
    cases.append((
        "T154_fail_asymmetric_single_donor_22p5_cmv_pos_exploit",
        ev154["decision"] == "FAIL_GATE_52_ONULL_INNATE"
        and any("FAIL_INACTIVE_NK_DONOR_POSITIVE_CONTROL (NK_D03=5.00%" in x for x in ev154["fail_reasons"]),
    ))

    passed_n = sum(1 for _, ok in cases if ok)
    return {
        "total": len(cases),
        "passed": passed_n,
        "all_passed": passed_n == len(cases),
        "failed_cases": [nm for nm, ok in cases if not ok],
    }


def compute_portable_payload_sha256(receipt: Mapping[str, Any]) -> str:
    proj = dict(receipt)
    proj.pop("portable_payload_sha256", None)
    if isinstance(proj.get("runtime_environment"), Mapping):
        rt = dict(proj["runtime_environment"])
        rt.pop("python_version", None)
        rt.pop("python_version_info", None)
        proj["runtime_environment"] = rt
    raw = json.dumps(proj, sort_keys=True, ensure_ascii=False, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return _sha256_bytes(raw)


def build_verification_receipt(repo_root: Path = REPO_ROOT) -> Dict[str, Any]:
    frozen_pins = _verify_frozen_pins(repo_root)
    alignment_audit = audit_blueprint_and_topology_alignment(repo_root)
    gy043_audit = audit_gy043_graveyard_entry(repo_root)
    h2_replay = replay_h2_x_phi_sensitivity_and_a10_reconciliation(repo_root)
    self_tests = run_internal_self_tests()

    all_passed = bool(
        all(v["matched"] for v in frozen_pins.values())
        and alignment_audit["alignment_audit_verified"]
        and gy043_audit["gy043_audit_verified"]
        and h2_replay["a10_baseline_reconciliation"]["published_63p71_59p28_reconciles_exact_2dp"]
        and h2_replay["all_baseline_parity_verified"]
        and h2_replay["all_h2_monotone_verified"]
        and h2_replay["all_phi_monotone_verified"]
        and h2_replay["single_arm_affine_linearity_verified"]
        and self_tests["all_passed"]
    )

    receipt: Dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "contribution_id": CONTRIBUTION_ID,
        "decision_id": DECISION_ID,
        "gate_id": GATE_ID,
        "subgate_id": SUBGATE_ID,
        "graveyard_card_id": GRAVEYARD_CARD_ID,
        "guardrail_id": GUARDRAIL_ID,
        "mode": "READ_ONLY_SHADOW_MODE",
        "release_authorizing": False,
        "authority_scope": "SHADOW_DIAGNOSTIC_ONLY",
        "live_odds_delta_pp": 0.0,
        "zero_lims_touch_compliant": True,
        "runtime_environment": {
            "pure_stdlib_only": True,
        },
        "frozen_sha256_pins": frozen_pins,
        "blueprint_and_topology_alignment_audit": alignment_audit,
        "gy043_graveyard_audit": gy043_audit,
        "h2_x_phi_sensitivity_and_a10_reconciliation": h2_replay,
        "gate52_shadow_evaluator_self_tests": self_tests,
        "interpretation_limits": _interpretation_limits(),
        "all_checks_passed": all_passed,
    }
    receipt["portable_payload_sha256"] = compute_portable_payload_sha256(receipt)
    return receipt


def _ranker_successor(archive: bytes, repo_root: Path) -> bytes:
    """Derive the only admissible current receipt from fixed historical evidence."""
    if _sha256_bytes(archive) != ARCHIVED_RECEIPT_SHA256:
        raise ValueError("Historical receipt byte mismatch")
    receipt = json.loads(archive)
    row = receipt["frozen_sha256_pins"]["scripts/rank_islet1_stacks.py"]
    for field in ("expected_sha256", "sha256"):
        if row[field] != ARCHIVED_RANKER_SHA256:
            raise ValueError("Unexpected archived ranker")
        row[field] = CURRENT_RANKER_SHA256
    registry = (repo_root / "data" / "protocols" / "blueprint_spec_registry.json").read_bytes()
    require(_sha256_bytes(registry) == CURRENT_REGISTRY_SHA256, "Unexpected registry revision")
    catalog = json.loads(registry)["design_catalog"]["open_track"]
    alignment = receipt["blueprint_and_topology_alignment_audit"]
    audit = {}
    for section, arm in (("core_public_families", "Open-N"), ("track2_v2_staged_followons", "Arm-Z-Open-EP")):
        item = next(record for record in catalog[section] if record["canonical_id"] == arm)
        identity = item["inherited_identity"]
        audit[arm] = {"product_id": identity["product_id"], "ws7_immune_state": identity["immune_state"]}
        if arm == "Arm-Z-Open-EP":
            audit[arm]["identity_review"] = item["identity_review"]
    alignment["gate52_product_identity_audit"] = audit
    h2 = alignment["hurdle2_pct_comparison"]
    h2["Arm-Z-Open-EP_historical_tier2_identity_held"] = h2.pop("Arm-Z-Open-EP_cloak_free_tier2")
    receipt["interpretation_limits"] = _interpretation_limits()
    checks = receipt["gate52_shadow_evaluator_self_tests"]
    require(checks["passed"] == checks["total"] == 56, "Unexpected historical self-test count")
    # Retain all historical cases, plus the additional boundary, missing-data,
    # macrophage plate-binding, IIP-0091 complement graded-HOLD, IIP-0094 CMV stratum,
    # and IIP-0095 per-donor NK positive-control / orthogonal-target cases.
    checks["passed"] = checks["total"] = 56 + 98
    del receipt["portable_payload_sha256"]
    receipt["portable_payload_sha256"] = compute_portable_payload_sha256(receipt)
    data = (json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n").encode("utf-8")
    if _sha256_bytes(data) != CURRENT_RECEIPT_SHA256:
        raise ValueError("Successor receipt byte mismatch")
    return data


def main(argv: Sequence[str] | None = None) -> int:
    class SinglePath(argparse.Action):
        """Reject ambiguous path selections before any computation or output."""
        def __call__(self, parser, namespace, values, option_string=None):
            if not values.strip() or "\x00" in values:
                parser.error(f"{option_string} requires a non-blank path")
            if getattr(namespace, self.dest, None) is not None:
                parser.error(f"{option_string} may only be supplied once")
            setattr(namespace, self.dest, Path(values))

    parser = argparse.ArgumentParser(
        allow_abbrev=False,
        description="IIP-0081 / DEC-163 / GATE-52 (GATE-46-ONULL) / GY-043 Verifier & H2 x phi Sensitivity Replay"
    )
    parser.add_argument("--repo-root", action=SinglePath, default=None, help="OpenIslet repository root")
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--check", action="store_true", help="Read-only byte-exact receipt check (zero disk writes)")
    action.add_argument("--write-receipt", action="store_true", help="Write successor JSON to --out or a separate .successor.json")
    parser.add_argument("--out", action=SinglePath, default=None, help="Current successor path. Omit to check the installed archive.")
    action.add_argument("--evaluate-gate52-record", action=SinglePath, default=None, help="Evaluate a GATE-52 JSON payload in shadow mode")
    args = parser.parse_args(argv)
    if args.out is not None and not (args.check or args.write_receipt):
        parser.error("--out requires --check or --write-receipt")

    repo_root = (args.repo_root or REPO_ROOT).expanduser().resolve()
    if args.evaluate_gate52_record is not None:
        rec = _load_json_strict(args.evaluate_gate52_record.expanduser().resolve())
        out = evaluate_gate52_onull_innate_record(rec)
        print(json.dumps(out, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False))
        return 0 if out["passed"] else 2

    receipt = build_verification_receipt(repo_root)
    require(receipt["all_checks_passed"], f"IIP-0081 verification failed: {json.dumps(receipt, indent=2)}")
    rendered = json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n"
    expected_bytes = rendered.encode("utf-8")
    out_path = args.out.expanduser().resolve() if args.out is not None else (repo_root / DEFAULT_RECEIPT_REL)

    archive_path = repo_root / DEFAULT_RECEIPT_REL
    if args.write_receipt or args.check:
        require(_ranker_successor(archive_path.read_bytes(), repo_root) == expected_bytes, "Current ranker replay mismatch")
    if args.write_receipt:
        if args.out is None:
            out_path = archive_path.with_suffix(".successor.json")
        require(not out_path.exists() or not out_path.samefile(archive_path), "Historical receipt is immutable")
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(expected_bytes)
        print(
            f"[WROTE] {out_path.relative_to(repo_root) if out_path.is_relative_to(repo_root) else out_path} | "
            f"sha256={_sha256_bytes(expected_bytes)} | portable_sha256={receipt['portable_payload_sha256']} | "
            f"self_tests={receipt['gate52_shadow_evaluator_self_tests']['passed']}/{receipt['gate52_shadow_evaluator_self_tests']['total']} | "
            f"gy={receipt['gy043_graveyard_audit']['graveyard_total_count']} | live_odds_delta_pp=0.0"
        )
        return 0

    if args.check:
        require(out_path.is_file(), f"Missing verification receipt: {out_path}")
        disk_bytes = out_path.read_bytes()
        require(b"\r\n" not in disk_bytes, f"CRLF line endings rejected in {out_path.name}")
        # An explicit output always names a current receipt, even if it aliases the archive.
        role = "archive" if args.out is None else "successor"
        if args.out is None:
            require(_sha256_bytes(disk_bytes) == ARCHIVED_RECEIPT_SHA256, "Historical receipt byte mismatch")
        else:
            require(disk_bytes == expected_bytes, "Successor receipt byte mismatch")
        print(
            f"[CHECK PASS] {out_path.relative_to(repo_root) if out_path.is_relative_to(repo_root) else out_path} | "
            f"Zero disk writes | checked_role={role} | checked_file_sha256={_sha256_bytes(disk_bytes)} | "
            f"successor_sha256={_sha256_bytes(expected_bytes)} | "
            f"successor_portable_sha256={receipt['portable_payload_sha256']} | "
            f"scenarios={len(receipt['h2_x_phi_sensitivity_and_a10_reconciliation']['scenarios'])} | "
            f"successor_self_tests={receipt['gate52_shadow_evaluator_self_tests']['passed']}/{receipt['gate52_shadow_evaluator_self_tests']['total']} | "
            f"gy={receipt['gy043_graveyard_audit']['graveyard_total_count']} | live_odds_delta_pp=0.0"
        )
        return 0

    print(rendered, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
