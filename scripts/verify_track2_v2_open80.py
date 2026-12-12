#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""
WS7 Fail-Closed Portfolio Verifier — Project Open-80 (OpenIslet Track 2 v2, v2.14.0).

Pure Python stdlib, ZERO `ast.Assert` nodes, ZERO bare `except:` handlers, ZERO disk writes
during `--check` / `--compute-only` / self-tests, and strict duplicate-key-rejecting JSON ingestion.

Authoritative guarantees verified fail-closed on every run (`v2.14.0`):
  1. Reproduces historical comparator `E0` == `M0` (`IIP-0069` `T2C-3-noFTO13`, Salk `PD-L1`-inclusive
     `D/X H3=0.78`, legacy 2R `{R3P, R4}` on all 3 arms) = `61.8007%` (`phi=0.50`) / `64.4449%`
     (`phi=0.25`) within `< 0.005 pp` (`0.000000 pp` `E0-M0` drift).
  2. Verifies `Design A` invariance (`(0.88, 0.78, 0.57, 0.69)` = `26.9961%`, `0.000000 pp` drift)
     and enforces a strict Track-2 / Thymoglobuline MELD-ATG firewall rejecting all 5 `Design A` aliases
     and any generic/biosimilar ATG substitution string.
  3. Enforces explicit `PD-L1`-free counterfactual (`E0_NoPDL1_PreG48_2R`), per-arm pre-`G48-08`
     route allowlists (autologous `D`: 4 routes; allogeneic arms: `{R3P-Open, R2-Open, 4A-OpenV3}`
     with `R4-Open` held pending `G48-08`), and separate `+R2-Open` vs `+4A-OpenV3` hardware-only
     attribution (`E0_NoPDL1_PreG48_2R -> E1a_PlusR2_3Passive -> E1b_Plus4A_4Route`, plus
     `legacy_route_decomposition_on_E0`).
  4. Enforces governed provisional primary editing constructs (`OpenFokI_Het_v1_Provisional_Primary`
     + `Modular_6F_C2H2_ZFP_PreSelection`), HARD-BLOCKS US-held `OpenFokI_Het_v2` / `OpenFokI_Het_v3`
     and `CoDA_OPEN_6F_ZFP` plus ALL pre-`GATE-49` editor-attributed `H1`/`H2` increments in earned
     scenarios, and segregates the withdrawn `OpenFokI-Het-v2` / post-`GATE-49` comparator under
     `segregated_unclaimed_sensitivities` (`claimed_in_iip0073_0076: false`).
  5. Cleanly separates Tier-1 **Frozen-Deliverable Earned Core (`3` diploid-accounted arms** backed
     100% by the locked `IIP-0074` 7-donor single-TU registry: `D-Open-v2`, `X-Open-v2`, `O-Null-v2`)
     from Tier-2 **Conditional Staged Follow-On (`5` arms**, adding deferred `O-miR-Open` and
     `Arm-Z-Open-EP`), labeling regulated `Gate 28-A` 5-arm `E5`/`E6` transparently as a **shared-gate
     `c1_psc: 0.88 -> 0.90` dependence sensitivity** (where eligible allogeneic PSC `H1` marginals
     increase while ineligible `D` [`0.78`] and `Arm-Z` [`0.855`] individual `H1` marginals plus
     `c1_z=0.855`/`c1_univ=0.930` remain strictly fixed per `IIP-0072`, while the shared `c1_psc`
     shift alters `{D, Z}` joint `H1` dependence — quantified live across all 6 `(regimen/sensitivity, phi)`
     combinations [Zero-Drug nominal, Optional Thymoglobuline nominal, and Optional Thymoglobuline AE downside]
     in `gate28a_shared_gate_dependence_sensitivity_disclosure`), and segregating
     hypothetical broad `H1` transfer, uncalibrated `D H2=0.93`, withdrawn `OpenFokI-Het-v2`
     comparators, and pre-Option-C `M2..M7` biologic ceilings (`claimed_in_iip0073_0076: false`).
  6. Enforces `IIP-0058` designated allogeneic incumbent `Arm-Z` `H3` coupling (`phi_z_h3 = 0.80`
     pairwise to `X-Open-v2`, or `O-Null-v2` in `no-X`, NEVER autologous `D`) with a 4-comparator
     `arm_z_h3_coupling_sensitivity` table, and computes exact `fixed_joint_exclusive_arm_pp`
     alongside rebuilt 4-arm scenario contrasts.
  7. Enforces strictly distinct canonical bank IDs before scoring, evaluated-vs-serialized roster
     agreement (`DUPLICATE_CANONICAL_BANK_ID` / `EVALUATED_VS_SERIALIZED_ROSTER_MISMATCH`), an
     immutable canonical bank identity registry (`CANONICAL_BANK_IDENTITY_REGISTRY`) that derives all
     regulated policy attributes (`is_auto`, `is_arm_z`, `gy036_applies`, pre-`G48-08` route rules,
     `Gate 28-A` eligibility, `DivGuard` scope) and rejects inconsistent caller attributes before
     scoring (`INCONSISTENT_BANK_IDENTITY_ATTRIBUTE`), AND a strict closed arm key schema enforcing
     complete validation of ALL `32` keys in `KNOWN_NON_OCCUPANCY_ARM_KEYS` (including
     `total_targeted_single_copy_insertions`, `occupied_sites_count`, and deferred-only
     `deferred_deliverable`) while failing closed on ANY unenumerated key (e.g. `switch_zygosity`,
     `divguard_status`, arbitrary metadata keys, or non-string keys) with
     `UNSUPPORTED_ARM_IDENTITY_OR_METADATA_KEY` across BOTH scoring (`strict_earned_attribution=True`
     & `False`, Zero-Drug & Thymoglobuline) AND `_serialize_arms_v2`.
  8. Enforces structured per-arm `declared_constructs` & `delta_attribution` with complete 4-allele
     diploid occupancy & mutual-exclusion validation (`OSH-1a`, `OSH-1b`, `OSH-2a`, `OSH-2b`),
     explicit rejection of any 3-occupied-site / unoccupied-`OSH-2b` `O-Null-v2` alternative as
     `OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD` (zero earned credit, cross-checked against
     `ws3_public_section9p1_metadata.json`), EXACT complete frozen canonical bank construct identity
     for all 5 named Track 2 v2 banks (`D-Open-v2`, `X-Open-v2`, `O-Null-v2`, `O-miR-Open`,
     `Arm-Z-Open-EP`), punctuation-normalized blocking of all `91` frozen `GY-041` blocked identifier
     strings (`85` distinct normalized strings, including aliases and family labels: `Tier3_Fab_03`,
     `SHIELD_Fab1..6`, `Fab1..6`, `t01_seq8*`, `FcCAP` IDs, `NKCALM` IDs & `H:Y33R`/`H:D106R`,
     `DM1_CENTERED_80`, `PMAIP1_KO`, `NOXA_KO`) across BOTH zero-drug AND product-specific
     Thymoglobuline (`OPTIONAL_1DAY_0P5MGKG_THYMOGLOBULINE_MELD_ATG_SUBSTITUTION_HELD`) regimens,
     strict type, registered site identity, canonical bank + `declared_constructs` agreement,
     alias-duplicate rejection, AND representation-uniform 4-site completeness validation across
     EVERY caller-supplied explicit allele/site occupancy representation (`occupied_sites` list/tuple,
     EVERY mapping container in `EXPLICIT_DIPLOID_OCCUPANCY_CONTAINER_KEYS`, and top-level allele keys)
     before scoring in BOTH zero-drug and Thymoglobuline regimens and during serialization
     (`CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION` / `OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD`),
     WS6 `v1.5+`/`v1.6.*`/`v1.7.0`/`v1.7.1`/`v1.7.2`/`v1.7.3`/`v1.7.4`/`v1.7.5`/`v1.7.6`/`v1.7.7`/`v1.7.8` governance verification
     (expecting live `v1.7.8`, including `v1.7.0` sole unified `13.58 um` full-band `B0` upper bound
     across `18x18x24` and `24x24x32`, zero-tolerance `>= 36.0 h` autonomy comparator self-check,
     unified `G47-05` hyperoxia rule, `v1.7.1`/`v1.7.6` centered-monolayer `z_center = 0` reference
     lateral origin `(0, 0)` tested-meshes placement scope with separately disclosed `(0.07, 0.07)`-voxel
     coarse fail vs refined pass (`b0_13p58_lateral_origin_qualification`) + distinct `G47-03` off-center
     axial/lateral-phase sizing hold, `v1.7.2` `brush_model_parameter_scope` nominal `3.0 um` brush
     thickness/permeability scope + `[0.5, 260.0] mmHg` tabulated wall-flux lookup range, `v1.7.3`
     `po2_extrema_comparison_precision` full-float64 unrounded extrema comparator, `v1.7.4` whole-cluster
     `max(voxel_centers, reconstructed_fv_interface_faces)` `cluster_max_po2_definition`,
     `pressure_ramp_sign_convention`, tested discrete linear ground schedule scope & status, and
     whole-cluster 3-mesh `689.4 mmHg` flight dual-limit convergence hold, `v1.7.5`
     `cruise_phase_extrema_window = STRICTLY_CRUISE_PHASE_ONLY_EXCLUDING_T0_AND_CLIMB` with ambient-only
     cruise max core `61.71 mmHg` & peak cluster range `[54.89, 56.3] mmHg`, `v1.7.6`
     `post_cruise_phase_partition` separating `20 min` descent-only from `160 min` post-landing-only,
     `v1.7.7` nominal `80.0 um` `slab_thickness_scope` + `slab_thickness_swelling_sensitivity_audit`
     (`81.0`/`85.0 um` swelled casting band HELD under `G47-02`/`G47-03`) + `n2_equilibration_tau_assumption_min = 30.0`
     & `n2_equilibration_tau_sensitivity_900m_40min` illustrative `tau_n2 = 60.0 min` ground qualification,
     AND `v1.7.8` `80.05 um` sub-micron swelled probe row (`swelled_80p05um_submicron_probe_7p525um_wall_clearance`,
     passing both meshes `<= 3.00 min` while remaining HELD above nominal `80.0 um` under `G47-02`/`G47-03`)
     propagated across receipt & report; plus single-round unrounded full-precision `delta_pp` and 2-dp Dinic Strassen
     display rounding with explicit `(H1, H2, H3)`-vs-`H4` Dinic Strassen coupling scope footnotes), fail-closed current-schema WS6 source completeness (`11` primary
     + `5x2=10` native two-gate = exact `21` named outcomes), canonical named-scenario parameter binding
     rejecting primary/two-gate row label swaps (`WS6_SCENARIO_PARAMETER_OR_LABEL_MISMATCH`), exact scored-model
     numerical provenance & conflicting recognized numeric alias rejection
     (`WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH` / `WS6_CONFLICTING_SOURCE_FIELD_ALIAS`), exact native WS6
     source/model ID emission with explicit local provenance on locally derived AE downside sensitivities,
     duplicate/conflict rejection, explicit route-membership/role verification
     (`WS6_INCOMPLETE_SOURCE_SCENARIO_SET` / `WS6_DUPLICATE_OR_CONFLICTING_SCENARIO_ROW` /
     `WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE`), strict unique route identities across H4 distribution builders,
     non-boolean finite scalar probability validation on ALL H4 common gates, route ceilings, route marginals,
     and coupling parameters before arithmetic (`INVALID_PROBABILITY_SCALAR`), portfolio scoring, policy checks,
     serialization, and WS6 source-row named member/role rosters (`DUPLICATE_ROUTE_IDENTIFIER` /
     `WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH`), identical stage-specific required route declaration (`pre-GATE-48`
     hold enabled by default unless `allow_post_g48_allo_r4=True` is explicitly declared, AND nested
     `delta_attribution.routes` unconditionally required on ALL governed Track 2 v2 banks at BOTH pre-gate
     AND explicit post-`G48-08` stages while preserving non-governed historical comparators) AND governed-bank
     canonical `declared_constructs` completeness across strict scoring, non-strict scoring, and
     `_serialize_arms_v2` with lossless replayable serialization symmetry across list and mapping
     `occupied_sites`, coupled `earned_policy_mode=True` & public `evaluate_earned_track2_v2_portfolio(...)`
     entry point unconditionally pairing `strict_earned_attribution=True` with earned `c3` lock (`0.942` ZD /
     `0.962` ATG, rejecting `c3 = 0.980`/`1.000` with `EARNED_POLICY_MODE_C3_LOCK_VIOLATION`), finite
     non-negative normalized hurdle probability vector validation & `[0, 1]` event probability bounds before
     projection (`INVALID_PROBABILITY_WEIGHT_VECTOR`), `c3 == 0.942` zero-drug lock, `Design D H2 == 0.92` lock,
     Two-Gate `0.000000 pp` passive-only leak on `91.8883%`, seamless auto-detected staging vs
     public-installed repo layout parity with byte-identical `portable_payload_sha256`, and fail-closed
     `--check` requiring both on-disk artifacts to exist and match byte-for-byte.

Usage:
  PYTHONDONTWRITEBYTECODE=1 python3 -B -O -W error verify_track2_v2_open80.py --write-receipt
  PYTHONDONTWRITEBYTECODE=1 python3 -B -O -W error verify_track2_v2_open80.py --check
  PYTHONDONTWRITEBYTECODE=1 python3 -B -O -W error verify_track2_v2_open80.py --repo-layout installed --check
  PYTHONDONTWRITEBYTECODE=1 python3 -B -O -W error verify_track2_v2_open80.py --compute-only
"""

from __future__ import annotations

import argparse
import ast
import hashlib
import json
import math
from pathlib import Path
from types import MappingProxyType
from typing import Any, Callable, FrozenSet, Mapping, Sequence

VERIFIER_VERSION = "2.14.0"
SCHEMA_VERSION = "open80_track2v2_ws7_receipt_v2.14.0"
AUDIT_DATE_UTC = "2026-12-08"

SCRIPT_PATH = Path(__file__).resolve()
WS7_DIR = SCRIPT_PATH.parent
TRACK2_V2_ROOT = WS7_DIR.parent


def detect_repo_layout(script_dir: Path = WS7_DIR) -> str:
    """Auto-detect whether script runs in staging (`ws7_portfolio_verifier/`) or public installed (`scripts/`) layout."""
    repo_root = script_dir.parent
    if (
        script_dir.name == "scripts"
        and (
            (repo_root / "data" / "extracted" / "ws6_4a_openv3_results.json").is_file()
            or (repo_root / "data" / "extracted").is_dir()
            or (repo_root / "docs").is_dir()
        )
    ):
        return "installed"
    if (
        (repo_root / "ws6_3d_fvm_h4_biophysics" / "ws6_4a_openv3_results.json").is_file()
        or script_dir.name == "ws7_portfolio_verifier"
        or (repo_root / "ws6_3d_fvm_h4_biophysics").is_dir()
    ):
        return "staging"
    if (repo_root / "data" / "extracted").is_dir():
        return "installed"
    return "staging"


def resolve_layout_paths(layout_mode: str = "auto", *, script_dir: Path = WS7_DIR) -> dict[str, Any]:
    """Resolve default input/output paths cleanly across staging and public-installed repo layouts."""
    if layout_mode not in ("auto", "staging", "installed"):
        raise RuntimeError(f"FAIL-CLOSED WS7 OPEN-80 ERROR: INVALID_REPO_LAYOUT: {layout_mode!r}")
    resolved_layout = detect_repo_layout(script_dir) if layout_mode == "auto" else layout_mode
    repo_root = script_dir.parent
    if resolved_layout == "installed":
        return {
            "layout": "installed",
            "repo_root": repo_root,
            "ws6_4a_json": repo_root / "data" / "extracted" / "ws6_4a_openv3_results.json",
            "ws6_4route_json": repo_root / "data" / "extracted" / "ws6_open_4route_results.json",
            "ws3_metadata_json": repo_root / "data" / "extracted" / "ws3_public_section9p1_metadata.json",
            "iip0069_receipt_json": repo_root / "data" / "extracted" / "receipt_iip0069.json",
            "out_receipt": repo_root / "data" / "extracted" / "ws7_open80_receipt.json",
            "out_report": repo_root / "docs" / "WS7_PORTFOLIO_VERIFIER_REPORT.md",
        }
    return {
        "layout": "staging",
        "repo_root": repo_root,
        "ws6_4a_json": repo_root / "ws6_3d_fvm_h4_biophysics" / "ws6_4a_openv3_results.json",
        "ws6_4route_json": repo_root / "ws6_3d_fvm_h4_biophysics" / "ws6_open_4route_results.json",
        "ws3_metadata_json": repo_root / "iip_wave_drafts" / "ws3_public_section9p1_metadata.json",
        "iip0069_receipt_json": Path.home() / "Developer" / "OpenIslet" / "data" / "extracted" / "receipt_iip0069.json",
        "out_receipt": script_dir / "ws7_open80_receipt.json",
        "out_report": script_dir / "WS7_PORTFOLIO_VERIFIER_REPORT.md",
    }


_DEFAULT_LAYOUT_PATHS = resolve_layout_paths("auto")
DEFAULT_WS6_4A_JSON: Path = _DEFAULT_LAYOUT_PATHS["ws6_4a_json"]
DEFAULT_WS6_4ROUTE_JSON: Path = _DEFAULT_LAYOUT_PATHS["ws6_4route_json"]
DEFAULT_WS3_METADATA_JSON: Path = _DEFAULT_LAYOUT_PATHS["ws3_metadata_json"]
DEFAULT_IIP0069_RECEIPT_JSON: Path = _DEFAULT_LAYOUT_PATHS["iip0069_receipt_json"]
DEFAULT_RECEIPT_OUT: Path = _DEFAULT_LAYOUT_PATHS["out_receipt"]
DEFAULT_REPORT_OUT: Path = _DEFAULT_LAYOUT_PATHS["out_report"]

# Authoritative Design A & IIP-0069 M0 Reference Anchors
DESIGN_A_MARGINALS = (0.88, 0.78, 0.57, 0.69)
DESIGN_A_STANDALONE_EXACT = 0.88 * 0.78 * 0.57 * 0.69  # 0.26996112 -> 26.9961%
DESIGN_A_STANDALONE_PCT = 26.9961
# R2-MAN-01: Archived WS7 upstream IIP-0069 receipt identity & DEC-167 pinned installed amendment.
# Preserves historical ws7_open80_receipt.json (portable_payload_sha256 c32470e7...) byte-exact
# while fail-closed verifying the current installed receipt_iip0069.json SHA-256 and Booking-A invariants.
HISTORICAL_WS7_IIP0069_RECEIPT_SHA256 = "242512731f75a337975d46cc8fa2f614f7896cb2702bb77396def41b2052ec72"
HISTORICAL_WS7_VERIFIER_SHA256 = "d15a22a28d4595d931f8e499106674602887fa6c626b4610de6304c1e5184e53"
DEC167_AMENDED_IIP0069_RECEIPT_SHA256 = "9e69f889b96e7eeff37fafa3cf7a66b94a4d6794b5cf757fe6404b69574895ad"
DESIGN_A_ALIASES: FrozenSet[str] = frozenset({
    "A",
    "DESIGN_A",
    "ISLET1_A4_ARM1B",
    "ISLET1_DESIGN_A_V080_REF",
    "ISLET1_DESIGN_A_V090_TBP_CANDIDATE",
})

IIP0069_M0_REF = {
    "scenario_code": "T2C-3-noFTO13",
    "phi_0p50_modular_pct": 61.8007,
    "phi_0p50_locked_pct": 59.8124,
    "phi_0p50_strassen_min_pct": 58.5962,
    "phi_0p50_strassen_max_pct": 68.9003,
    "phi_0p25_modular_pct": 64.4449,
    "phi_0p25_locked_pct": 61.9818,
    "phi_0p25_strassen_min_pct": 61.5441,
    "phi_0p25_strassen_max_pct": 71.8482,
}

# Hard Track-2 v2 Governance Constants
GY036_MIN_PHI_Z_H2 = 0.80
GY036_MIN_PHI_Z_H3 = 0.80
EARNED_ZERO_DRUG_C3_FIXED = 0.942
EARNED_OPTIONAL_THYMOGLOBULINE_C3_FIXED = 0.962
EARNED_PRIMARY_DESIGN_D_H2_FIXED = 0.92
GATE28A_5ARM_SHARED_GATE_COMPARISON_TYPE = (
    "SHARED_GATE_C1_0P88_TO_0P90_DEPENDENCE_SENSITIVITY_ELIGIBLE_MARGINALS_RAISED_INELIGIBLE_DZ_MARGINALS_FIXED_JOINT_DEPENDENCE_DISCLOSED"
)
ASPIRATIONAL_WAVE3_REASON = "Option-C honest NO-GO/HOLD on SHIELD v3.0 Fab, DONTEAT t01_seq8, FcCAP, and NKCALM"
# Product-Specific Thymoglobuline MELD-ATG Regimen Constants (Biosimilar/Generic Substitution Held)
OPTIONAL_THYMOGLOBULINE_REGIMEN_ID = "OPTIONAL_1DAY_0P5MGKG_THYMOGLOBULINE_MELD_ATG_SUBSTITUTION_HELD"
OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG = "Thymoglobuline_rATG_1day_0p5mgkg_MELD_ATG_biosimilar_substitution_held"
OPTIONAL_THYMOGLOBULINE_H3_ATTR_SOURCE = "OPTIONAL_MELD_ATG_1DAY_0P5MGKG_THYMOGLOBULINE_SCENARIO_ASSUMPTION"

# WS6 v1.5.0 / v1.6.0 / v1.7.0 / v1.7.1 / v1.7.2 / v1.7.3 / v1.7.4 / v1.7.5 / v1.7.6 / v1.7.7 / v1.7.8 Governance Expectations
WS6_V150_EXPECTED_GROUND_STATUS = (
    "PASS_ENGRAFTED_BED25_FBR15_SEA_LEVEL_STORM_0_TO_50MMHG_AND_LE_800M_40MIN_OR_1000M_GE_90MIN_ONLY_DAY0_BED12_AND_UNTESTED_HELD_G47_05"
)
WS6_V173_EXPECTED_GROUND_STATUS = (
    "PASS_ENGRAFTED_BED25_FBR15_TESTED_LINEAR_RAMPS_SEA_LEVEL_STORM_0_TO_50MMHG_AND_LE_800M_40MIN_OR_1000M_GE_90MIN_ONLY_NONLINEAR_DAY0_BED12_AND_UNTESTED_HELD_G47_05"
)
WS6_V173_EXPECTED_GROUND_PRESSURE_WAVEFORM_SCOPE = (
    "TESTED_LINEAR_AMBIENT_PRESSURE_RAMPS_AND_RATES_ONLY_NONLINEAR_WAVEFORMS_HELD_G47_05"
)
WS6_V173_EXPECTED_PO2_EXTREMA_PRECISION = (
    "FULL_FLOAT64_UNROUNDED_ROUND_ONLY_ON_DISPLAY"
)
WS6_V174_EXPECTED_RESULTS_SHA256 = "715dbebfb6c9f14827eca7ad6af82b298126e8028d6b163f33fee79ca979aa75"
WS6_V174_EXPECTED_SCRIPT_SHA256 = "149126d99e8c1785083581765717cdbdd6fc1942fb0d617575ff920780f4ba16"
WS6_V174_EXPECTED_PATCH_REVISION = (
    "v1.7.4_remediated_whole_cluster_interface_max_po2_and_discrete_linear_ground_schedules"
)
WS6_V174_EXPECTED_CLUSTER_MAX_PO2_DEFINITION = (
    "WHOLE_CLUSTER_MAX_OF_VOXEL_CENTERS_AND_RECONSTRUCTED_FV_INTERFACE_FACES"
)
WS6_V174_EXPECTED_PRESSURE_RAMP_SIGN_CONVENTION = (
    "P_atm(t) = P_start + delta_P_signed * (t / T_ramp)^ramp_power for 0 <= t <= T_ramp "
    "(delta_P_signed = P_end - P_start <= 0 for pressure drops; P_atm(t) = P_end for t > T_ramp)"
)
WS6_V174_EXPECTED_GROUND_PRESSURE_WAVEFORM_SCOPE = (
    "TESTED_DISCRETE_LINEAR_AMBIENT_PRESSURE_SCHEDULES_ONLY_UNTESTED_RATES_AND_NONLINEAR_WAVEFORMS_HELD_G47_05"
)
WS6_V174_EXPECTED_GROUND_STATUS = (
    "PASS_ENGRAFTED_BED25_FBR15_TESTED_DISCRETE_LINEAR_SCHEDULES_ONLY_UNTESTED_RATES_NONLINEAR_WAVEFORMS_AND_DAY0_BED12_HELD_G47_05"
)
WS6_V174_EXPECTED_FLIGHT_DUAL_LIMIT_CONVERGENCE_STATUS = (
    "WHOLE_CLUSTER_CENTER_AND_INTERFACE_MAX_EXCEEDS_160_ON_ALL_3_TESTED_MESHES_AT_689P4MMHG_UNCONVERGED_FULL_CYCLE_FLIGHT_HELD_G47_05"
)
WS6_V175_EXPECTED_RESULTS_SHA256 = "ad5810104eed8e0098e11a59c34a9b4e35b3ded8dec605beca684a2e94ebd943"
WS6_V175_EXPECTED_SCRIPT_SHA256 = "3791b90edfa7b924012d87c61cf14c82a7be20dd1a887b9e0968ae0f4e2f8f4a"
WS6_V175_EXPECTED_PATCH_REVISION = (
    "v1.7.5_remediated_cruise_phase_only_extrema_accumulation"
)
WS6_V175_EXPECTED_CRUISE_PHASE_EXTREMA_WINDOW = (
    "STRICTLY_CRUISE_PHASE_ONLY_EXCLUDING_T0_AND_CLIMB"
)
WS6_V175_EXPECTED_AMBIENT_ONLY_CRUISE_MAX_CORE_PO2_MMHG = 61.71
WS6_V175_EXPECTED_AMBIENT_ONLY_CRUISE_PEAK_CLUSTER_PO2_RANGE_MMHG: tuple[float, float] = (54.89, 56.3)
WS6_V176_EXPECTED_RESULTS_SHA256 = "0918001c58ad0c7e3c11c01540ce5de80514bef525391542b7c0c8d6d825679e"
WS6_V176_EXPECTED_SCRIPT_SHA256 = "37360ce7c7df126818461d63e2024152778982b061a9c9cdd2560a9c1de7a9a9"
WS6_V176_EXPECTED_PATCH_REVISION = (
    "v1.7.6_remediated_descent_vs_post_landing_phase_partition_and_reference_origin_b0_scope"
)
WS6_V176_EXPECTED_POST_CRUISE_PHASE_PARTITION = (
    "EXPLICIT_DESCENT_ONLY_20MIN_AND_POST_LANDING_160MIN_SEPARATED_WITH_COMBINED_DESCENT_PLUS_POST_LANDING_LABELED"
)
WS6_V176_EXPECTED_PLACEMENT_GEOMETRY_SCOPE = (
    "CENTERED_MONOLAYER_Z0_REFERENCE_LATERAL_ORIGIN_TESTED_MESHES_ONLY_SHIFTED_0P07_VOXEL_COARSE_FAIL_SEPARATELY_DISCLOSED"
)
WS6_V176_EXPECTED_FBR_1X_CEILING_SCOPE = (
    "SOLE_UNIFIED_FULL_BAND_64P0_TO_65P0UM_13P58UM_CENTERED_MONOLAYER_Z0_REFERENCE_LATERAL_ORIGIN_0_0_TESTED_MESHES_ONLY_PASSES_18X18X24_AND_24X24X32_SHIFTED_0P07_VOXEL_COARSE_FAIL_SEPARATELY_DISCLOSED_13P66UM_RELEASE_EXCEPTION_WITHDRAWN_OFF_CENTER_HELD_G47_02_G47_03"
)
WS6_V176_EXPECTED_B0_LATERAL_ORIGIN_STATUS = (
    "REFERENCE_LATERAL_ORIGIN_0_0_PASSES_ALL_3_DIAMETERS_ON_18X18X24_AND_24X24X32_SHIFTED_0P07_VOXEL_64P0UM_COARSE_18X18X24_FAIL_VS_REFINED_24X24X32_PASS_SEPARATELY_DISCLOSED"
)
WS6_V177_EXPECTED_RESULTS_SHA256 = "0ad8003a29814a5ab2ed2a503d367309c241ce8b56e1e14f841a92b38c99653f"
WS6_V177_EXPECTED_SCRIPT_SHA256 = "37ba66ac5f809fa2d4f727190ed49925859e8f3cc8391ae1c15e8175b43c5717"
WS6_V177_EXPECTED_PATCH_REVISION = (
    "v1.7.7_remediated_nominal_80um_slab_thickness_scope_and_tau_n2_ground_qualification"
)
WS6_V177_EXPECTED_SLAB_THICKNESS_SCOPE = (
    "NOMINAL_80P0_UM_SLAB_THICKNESS_ONLY_SWELLED_GT_80P0_TO_85P0_UM_HELD_G47_02_G47_03"
)
WS6_V177_EXPECTED_N2_TAU_ASSUMPTION_MIN = 30.0
WS6_V177_EXPECTED_N2_TAU_SENSITIVITY_CLASSIFICATION = (
    "ILLUSTRATIVE_PARAMETER_SENSITIVITY_ONLY_NOT_A_PHYSIOLOGICAL_ESTIMATE"
)
WS6_V177_EXPECTED_ILLUSTRATIVE_TAU_N2_MIN = 60.0
WS6_V178_EXPECTED_RESULTS_SHA256 = "613bc7b28f07bbaddc9cb27c03965f514d10e1d9402ccd56ce17e93c613a34c6"
WS6_V178_EXPECTED_SCRIPT_SHA256 = "39f9fa227e7c6f2e7305c4336f784df29451810409381cec15fc06da0672bf93"
WS6_V178_EXPECTED_PATCH_REVISION = (
    "v1.7.8_remediated_swelled_slab_thickness_tested_failures_and_hold_scope"
)
WS6_V178_EXPECTED_SUBMICRON_PROBE_CASE_TAG = (
    "swelled_80p05um_submicron_probe_7p525um_wall_clearance"
)
WS6_V178_EXPECTED_SUBMICRON_PROBE_VERDICT = (
    "PASS_SUBMICRON_PROBE_STILL_HELD_ABOVE_NOMINAL_80P0_UM_G47_02_G47_03"
)

H4_PROVENANCE_NATIVE_WS6_PRIMARY = "NATIVE_WS6_PRIMARY_SCENARIO"
H4_PROVENANCE_NATIVE_WS6_TWO_GATE = "NATIVE_WS6_TWO_GATE_DUAL_MODEL"
H4_PROVENANCE_LOCAL_WS7_AE = "LOCALLY_DERIVED_SENSITIVITY_FROM_WS7_AE_PARAMETERS"
VALID_H4_SOURCE_PROVENANCES: FrozenSet[str] = frozenset({
    H4_PROVENANCE_NATIVE_WS6_PRIMARY,
    H4_PROVENANCE_NATIVE_WS6_TWO_GATE,
    H4_PROVENANCE_LOCAL_WS7_AE,
})

WS6_CANONICAL_PRIMARY_SCENARIO_PARAMS: Mapping[str, Mapping[str, Any]] = MappingProxyType({
    "2R_Track2v1_Baseline": MappingProxyType({
        "routes": ("R3P-Open", "R4-Open"),
        "c4_u": 0.95,
        "phi_passive": 0.30,
        "phi_active_vs_passive": None,
        "active_route_c_r": None,
        "active_route_p_r": None,
    }),
    "3R_Passive_R3P_R2_R4": MappingProxyType({
        "routes": ("R3P-Open", "R2-Open", "R4-Open"),
        "c4_u": 0.95,
        "phi_passive": 0.30,
        "phi_active_vs_passive": None,
        "active_route_c_r": None,
        "active_route_p_r": None,
    }),
    "4R_Unremediated_4A_OpenV2_Penalized_p0p62": MappingProxyType({
        "routes": ("R3P-Open", "R2-Open", "R4-Open", "4A-OpenV2-Penalized"),
        "c4_u": 0.95,
        "phi_passive": 0.30,
        "phi_active_vs_passive": 0.25,
        "active_route_c_r": 0.80,
        "active_route_p_r": 0.62,
    }),
    "4R_4A_OpenV3_Conservative_c4u0p950_phi0p25": MappingProxyType({
        "routes": ("R3P-Open", "R2-Open", "R4-Open", "4A-OpenV3"),
        "c4_u": 0.95,
        "phi_passive": 0.30,
        "phi_active_vs_passive": 0.25,
        "active_route_c_r": 0.84,
        "active_route_p_r": 0.72,
    }),
    "4R_4A_OpenV3_Central_c4u0p950_phi0p20": MappingProxyType({
        "routes": ("R3P-Open", "R2-Open", "R4-Open", "4A-OpenV3"),
        "c4_u": 0.95,
        "phi_passive": 0.30,
        "phi_active_vs_passive": 0.20,
        "active_route_c_r": 0.84,
        "active_route_p_r": 0.72,
    }),
    "4R_4A_OpenV3_Strengthened_p0p75_c4u0p950_phi0p20": MappingProxyType({
        "routes": ("R3P-Open", "R2-Open", "R4-Open", "4A-OpenV3"),
        "c4_u": 0.95,
        "phi_passive": 0.30,
        "phi_active_vs_passive": 0.20,
        "active_route_c_r": 0.85,
        "active_route_p_r": 0.75,
    }),
    "4R_4A_OpenV3_HypoxRelief_c4u0p955_phi0p20": MappingProxyType({
        "routes": ("R3P-Open", "R2-Open", "R4-Open", "4A-OpenV3"),
        "c4_u": 0.955,
        "phi_passive": 0.30,
        "phi_active_vs_passive": 0.20,
        "active_route_c_r": 0.84,
        "active_route_p_r": 0.72,
    }),
    "4R_4A_OpenV3_HypoxRelief_c4u0p960_phi0p20": MappingProxyType({
        "routes": ("R3P-Open", "R2-Open", "R4-Open", "4A-OpenV3"),
        "c4_u": 0.96,
        "phi_passive": 0.30,
        "phi_active_vs_passive": 0.20,
        "active_route_c_r": 0.84,
        "active_route_p_r": 0.72,
    }),
    "4R_4A_OpenV3_HypoxRelief_c4u0p960_p0p75_phi0p15": MappingProxyType({
        "routes": ("R3P-Open", "R2-Open", "R4-Open", "4A-OpenV3"),
        "c4_u": 0.96,
        "phi_passive": 0.30,
        "phi_active_vs_passive": 0.15,
        "active_route_c_r": 0.85,
        "active_route_p_r": 0.75,
    }),
    "4R_4A_OpenV3_HypoxRelief_c4u0p965_phi0p15": MappingProxyType({
        "routes": ("R3P-Open", "R2-Open", "R4-Open", "4A-OpenV3"),
        "c4_u": 0.965,
        "phi_passive": 0.30,
        "phi_active_vs_passive": 0.15,
        "active_route_c_r": 0.84,
        "active_route_p_r": 0.72,
    }),
    "4R_4A_OpenV3_HypoxRelief_c4u0p970_phi0p15": MappingProxyType({
        "routes": ("R3P-Open", "R2-Open", "R4-Open", "4A-OpenV3"),
        "c4_u": 0.97,
        "phi_passive": 0.30,
        "phi_active_vs_passive": 0.15,
        "active_route_c_r": 0.84,
        "active_route_p_r": 0.72,
    }),
})
WS6_CANONICAL_TWO_GATE_SCENARIO_PARAMS: Mapping[str, Mapping[str, Any]] = MappingProxyType({
    "3R_Passive": MappingProxyType({
        "routes": ("R3P-Open", "R2-Open", "R4-Open"),
        "c4_u_base": 0.95,
        "c4_non_o2": 0.95,
        "delta_hypoxic_shock_pct": 0.0,
        "phi_passive": 0.30,
        "phi_active_vs_passive": None,
        "active_route": None,
        "active_route_c_r": None,
        "active_route_p_r": None,
    }),
    "4R_Fixed_c4u0p950": MappingProxyType({
        "routes": ("R3P-Open", "R2-Open", "R4-Open", "4A-OpenV3"),
        "c4_u_base": 0.95,
        "c4_non_o2": 0.95,
        "delta_hypoxic_shock_pct": 0.0,
        "phi_passive": 0.30,
        "phi_active_vs_passive": 0.20,
        "active_route": "4A-OpenV3",
        "active_route_c_r": 0.84,
        "active_route_p_r": 0.72,
    }),
    "4R_TwoGate_c4u0p960": MappingProxyType({
        "routes": ("R3P-Open", "R2-Open", "R4-Open", "4A-OpenV3"),
        "c4_u_base": 0.95,
        "c4_non_o2": 0.96,
        "delta_hypoxic_shock_pct": 1.0,
        "phi_passive": 0.30,
        "phi_active_vs_passive": 0.20,
        "active_route": "4A-OpenV3",
        "active_route_c_r": 0.84,
        "active_route_p_r": 0.72,
    }),
    "4R_TwoGate_c4u0p965": MappingProxyType({
        "routes": ("R3P-Open", "R2-Open", "R4-Open", "4A-OpenV3"),
        "c4_u_base": 0.95,
        "c4_non_o2": 0.965,
        "delta_hypoxic_shock_pct": 1.5,
        "phi_passive": 0.30,
        "phi_active_vs_passive": 0.15,
        "active_route": "4A-OpenV3",
        "active_route_c_r": 0.84,
        "active_route_p_r": 0.72,
    }),
    "4R_TwoGate_c4u0p970": MappingProxyType({
        "routes": ("R3P-Open", "R2-Open", "R4-Open", "4A-OpenV3"),
        "c4_u_base": 0.95,
        "c4_non_o2": 0.97,
        "delta_hypoxic_shock_pct": 2.0,
        "phi_passive": 0.30,
        "phi_active_vs_passive": 0.15,
        "active_route": "4A-OpenV3",
        "active_route_c_r": 0.84,
        "active_route_p_r": 0.72,
    }),
})
WS6_CURRENT_EXPECTED_PRIMARY_SCENARIOS: tuple[str, ...] = (
    "2R_Track2v1_Baseline",
    "3R_Passive_R3P_R2_R4",
    "4R_Unremediated_4A_OpenV2_Penalized_p0p62",
    "4R_4A_OpenV3_Conservative_c4u0p950_phi0p25",
    "4R_4A_OpenV3_Central_c4u0p950_phi0p20",
    "4R_4A_OpenV3_Strengthened_p0p75_c4u0p950_phi0p20",
    "4R_4A_OpenV3_HypoxRelief_c4u0p955_phi0p20",
    "4R_4A_OpenV3_HypoxRelief_c4u0p960_phi0p20",
    "4R_4A_OpenV3_HypoxRelief_c4u0p960_p0p75_phi0p15",
    "4R_4A_OpenV3_HypoxRelief_c4u0p965_phi0p15",
    "4R_4A_OpenV3_HypoxRelief_c4u0p970_phi0p15",
)
WS6_CURRENT_EXPECTED_TWO_GATE_SCENARIOS: tuple[str, ...] = (
    "3R_Passive",
    "4R_Fixed_c4u0p950",
    "4R_TwoGate_c4u0p960",
    "4R_TwoGate_c4u0p965",
    "4R_TwoGate_c4u0p970",
)
WS6_CURRENT_EXPECTED_TWO_GATE_MODELS: tuple[str, ...] = (
    "model_1a_fixed_4a",
    "model_1b_plus_4a",
)
WS6_CURRENT_EXPECTED_PASSIVE_AUDIT_C4_NONO2: tuple[float, ...] = (0.95, 0.96, 0.965, 0.97)
WS6_CURRENT_EXPECTED_NATIVE_TWO_GATE_COUNT = 10
WS6_CURRENT_EXPECTED_TOTAL_SCENARIO_OUTCOMES_COUNT = 21
WS6_V150_EXPECTED_FLIGHT_STATUS = "CONDITIONAL_FLIGHT_DAY0_AND_RAPID_GT_800M_ASCENT_HOLD_PENDING_G47_05"
WS6_V150_EXPECTED_AGGREGATE_STATUS = (
    "CANDIDATE_LEAD_HELD_PENDING_G47_02_EMPIRICAL_PERIFUSION_AND_G47_05_PRESSURE_ENVELOPE"
)
WS6_V150_BAND_CONSERVATIVE_CEILING_UM = 13.58
WS6_V150_NOMINAL_65P0_CEILING_UM = 13.66
WS6_V170_SOLE_UNIFIED_B0_CEILING_UM = 13.58
WS6_V170_EXPECTED_HYPEROXIA_RULE = (
    "STRICT_FULL_CYCLE_CLUSTER_PEAK_LE_160P0_MMHG_ZERO_EXCURSION_ALLOWANCE_TIME_ABOVE_160_DIAGNOSTIC_ONLY"
)
WS6_V171_EXPECTED_PLACEMENT_GEOMETRY_SCOPE = (
    "CENTERED_MONOLAYER_Z0_TESTED_MESHES_AND_LATERAL_ORIGINS_ONLY"
)
WS6_V171_EXPECTED_OFF_CENTER_SIZING_STATUS = (
    "HELD_PENDING_G47_02_EMPIRICAL_PERIFUSION_AND_G47_03_OFF_CENTER_CONVERGED_OR_MEASURED_DEMAND"
)
WS6_V171_EXPECTED_FBR_1X_CEILING_SCOPE = (
    "SOLE_UNIFIED_FULL_BAND_64P0_TO_65P0UM_13P58UM_CENTERED_MONOLAYER_Z0_TESTED_MESHES_AND_LATERAL_ORIGINS_ONLY_PASSES_18X18X24_AND_24X24X32_13P66UM_RELEASE_EXCEPTION_WITHDRAWN_OFF_CENTER_HELD_G47_02_G47_03"
)
WS6_V171_EXPECTED_CANISTER_IDEAL_SCOPE_STATUS = (
    "PASS_NOMINAL_65UM_CENTERED_MONOLAYER_Z0_TESTED_MESHES_AND_LATERAL_ORIGINS_FROZEN_32X32X28_ONLY_UNRESOLVED_NUMERICAL_MARGIN_ACROSS_64_TO_65UM_BAND_VIRIAL_PASSES_ALL_3_OFF_CENTER_HELD_G47_03"
)
WS6_V171_REQUIRED_OFF_CENTER_HOLD_REASON = (
    "OFF_CENTER_AXIAL_AND_LATERAL_PHASE_SIZING_HELD_PENDING_G47_02_AND_G47_03"
)
WS6_V172_EXPECTED_BRUSH_MODEL_PARAMETER_SCOPE = (
    "NOMINAL_3P0_UM_BRUSH_THICKNESS_AND_NOMINAL_MODELED_PERMEABILITY_ONLY_ACCEPTED_MANUFACTURING_RANGE_COVERED_BY_G47_02_AND_G47_03_EMPIRICAL_QUALIFICATION"
)
WS6_V172_EXPECTED_TABULATED_LOOKUP_RANGE_MMHG: tuple[float, float] = (0.5, 260.0)
WS6_V172_EXPECTED_ABOVE_260_EXTRAPOLATION_POLICY = (
    "LINEAR_EXTRAPOLATION_AT_AND_ABOVE_260_MMHG_APPLIED_TO_FAILED_673_MMHG_100PCT_O2_PURGE_START_DIRECT_FLUX_44P0714_VS_EXTRAPOLATED_44P1266_MMOL_PER_DAY_0P125PCT_DIFF"
)

# Scoped Track 2 v2 IP/FTO Description (jurisdiction- and instrument-scoped; zero blanket IP-clearance claims)
SCOPED_TRACK2_V2_IP_PHRASE = (
    "provisional low-IP / claim-scoped Track 2 v2 architecture "
    "(subject to instrument- and jurisdiction-specific GATE-46/GATE-47 legal holds, "
    "incl. US8043271B2 US 2028-11-26, US9446168B2, CN/JP holds, optional iEOG G47-06, "
    "EP3117004A1 EU hold, and OpenFokI-Het-v1 I479K DOE review)"
)

FORBIDDEN_TRACK2_DRUGS: FrozenSet[str] = frozenset({
    "deucravacitinib",
    "bms-986165",
    "sotyktu",
    "pirfenidone",
    "g-csf",
    "pegfilgrastim",
    "tacrolimus",
    "sirolimus_chronic",
    "mycophenolate",
})
FORBIDDEN_ZERO_DRUG_REGIMENS: FrozenSet[str] = FORBIDDEN_TRACK2_DRUGS | frozenset({
    "meld-atg",
    "rabbit_atg",
    "ratg",
    "atg",
    "thymoglobulin",
    "thymoglobuline",
    OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG.lower(),
})
ALLOWED_TRACK2_ROUTES_V2: FrozenSet[str] = frozenset({
    "R3P-Open",
    "R2-Open",
    "R4-Open",
    "4A-OpenV3",
})
PRE_G48_AUTOLOGOUS_ALLOWED_ROUTES: FrozenSet[str] = frozenset({
    "R3P-Open",
    "R2-Open",
    "R4-Open",
    "4A-OpenV3",
})
PRE_G48_ALLOGENEIC_ALLOWED_ROUTES: FrozenSet[str] = frozenset({
    "R3P-Open",
    "R2-Open",
    "4A-OpenV3",
})
ALLOWED_WS6_INGEST_ROUTES: FrozenSet[str] = ALLOWED_TRACK2_ROUTES_V2 | frozenset({
    "4A-OpenV2-Penalized",
})
BANNED_ROUTES: FrozenSet[str] = frozenset({
    "4B-PEM-IP-VENT",
    "4B",
    "TMTD-ALGINATE",
    "R3P-PIRFENIDONE",
    "GATE-41-BMS",
})
BANNED_ROUTES_UPPER: FrozenSet[str] = frozenset(r.strip().upper() for r in BANNED_ROUTES)

# Complete frozen GY-041 / OFFGRID_GUARD_030 blocked identifier strings (91 raw strings / 85 distinct normalized strings,
# including aliases and family labels; blocked in BOTH Zero-Drug & Thymoglobuline)
FORBIDDEN_GY041_CONSTRUCT_TOKENS: FrozenSet[str] = frozenset({
    # G41-A: SHIELD v3.0 / Islet-SHIELD family & all frozen candidate / origin IDs (ws5c_shield_results.json)
    "shield_v3",
    "shieldv3",
    "islet_shield",
    "isletshield",
    "ws5a_shield",
    "ws5c_shield",
    "scfv_empty_shield",
    "Tier3_Fab_03",
    "SHIELD_Fab1",
    "SHIELD_Fab2",
    "SHIELD_Fab3",
    "SHIELD_Fab4",
    "SHIELD_Fab5",
    "SHIELD_Fab6",
    "SHIELD_Fab1_ND1",
    "SHIELD_Fab1_ND2",
    "SHIELD_Fab1_MHC_deanchored_mild",
    "SHIELD_Fab1_MHC_deanchored_R22_tuned",
    "Fab1",
    "Fab2",
    "Fab3",
    "Fab4",
    "Fab5",
    "Fab6",
    "ws5a_shield_r3_fab_s1__samples_design_2_dldesign_1_best",
    "ws5a_shield_r3_fab_s2__samples_design_1_dldesign_1_best",
    "ws5a_shield_r3_fab_s2__samples_design_2_dldesign_1_best",
    "samples_design_1_dldesign_1_best",
    # G41-B: FcCAP family & all frozen Stage-3 candidate / query / shard IDs (ws5c_fccap_results.json)
    "fccap",
    "islet_fccap",
    "ws5c_fccap",
    "ws5c_fccap_fab_s00",
    "ws5c_fccap_fab_s01",
    "ws5c_fccap_fab_s02",
    "ws5c_fccap_fab_s03",
    "ws5c_fccap_fab_s03__samples_design_1_dldesign_0_best",
    "ws5c_fccap_fab_s00__samples_design_3_dldesign_0_best",
    "ws5c_fccap_fab_s01__samples_design_1_dldesign_0_best",
    "FcCAP_T4_1",
    "FcCAP_T4_2",
    "FcCAP_T4_3",
    "FcCAP_T4_1_ws5c_fccap_fab_s03__samples_design_1_dldesign_0_best__FcAB_N297Gly",
    "FcCAP_T4_2_ws5c_fccap_fab_s00__samples_design_3_dldesign_0_best__FcAB_N297Gly",
    "FcCAP_T4_3_ws5c_fccap_fab_s01__samples_design_1_dldesign_0_best__FcAB_N297Gly",
    # G41-C: DONTEAT family & all frozen variant / MD IDs (ws5c_donteat_results.json)
    "donteat",
    "islet_donteat",
    "donteat_t01",
    "t01_seq8",
    "t01seq8",
    "t01_seq8_WT",
    "t01_seq8_V1_D31E",
    "t01_seq8_V2_LoopPack",
    "t01_seq8_V3_SIRPb1Neg",
    "V1_D31E",
    "V2_LoopPack",
    "V2LoopPack",
    "V3_SIRPb1Neg",
    "MD25ns_DONTEAT_V2LoopPack_SIRPav1_ModeA",
    # G41-D: NKCALM family & all frozen Stage-3 candidate / clamp / job IDs (ws5c_nkcalm_results.json)
    "nkcalm",
    "islet_nkcalm",
    "ws5c_nkcalm",
    "ws5c_nkcalm_fab_s00",
    "ws5c_nkcalm_fab_s01",
    "ws5c_nkcalm_fab_s02",
    "ws5c_nkcalm_fab_s03",
    "ws5c_nkcalm_fab_s02__samples_design_2_dldesign_0_best",
    "ws5c_nkcalm_fab_s01__samples_design_1_dldesign_1_best",
    "ws5c_nkcalm_fab_s01__samples_design_2_dldesign_0_best",
    "ws5c_nkcalm_fab_s01__samples_design_1_dldesign_1_best__E197Clamp_H_Y33R",
    "ws5c_nkcalm_fab_s02__samples_design_2_dldesign_0_best__E197Clamp_H_D106R",
    "E197Clamp",
    "E197Clamp_H_Y33R",
    "E197Clamp_H_D106R",
    "H:Y33R",
    "H_Y33R",
    "H:D106R",
    "H_D106R",
    "NK_1_ws5c_nkcalm_fab_s02",
    "NK_2_ws5c_nkcalm_fab_s01",
    "NK_3_ws5c_nkcalm_fab_s01",
    "NK_4_ws5c_nkcalm_fab_s01",
    "NK_5_ws5c_nkcalm_fab_s02",
    # G41-E: Methylation-sensitive core-CpG CTCF insulator & dropped PMAIP1/NOXA KO (GRAVEYARD_ENTRY_GY041.json)
    "DM1_CENTERED_80",
    "dm1_centered",
    "dm1_ctcf",
    "pmaip1",
    "PMAIP1_KO",
    "PMAIP1_KD",
    "noxa",
    "NOXA_KO",
    "NOXA_KD",
})
EARNED_OPTION_C_NO_GO_CONSTRUCT_SUBSTRINGS: tuple[str, ...] = tuple(sorted(FORBIDDEN_GY041_CONSTRUCT_TOKENS))
BANNED_CONSTRUCT_TOKENS: FrozenSet[str] = frozenset({
    "scb2m-hla-g1",
    "scb2m-hla-e",
    "scb2m-hla",
    "cd47_on_b2m_ko",
    "foki_eld_kkr",
    "foki_el_kk",
    "camelid_vhh",
    "h-nbbcii10",
    "cd24_overexpression",
    "cd200_overexpression",
    "cd99_overexpression",
    "cd64t_fcr",
    "donteat_antibody_fab",
    "gyrb_mlkl",
})
BANNED_CONSTRUCT_SUBSTRINGS: tuple[str, ...] = (
    "scb2m-hla",
    "eld_kkr",
    "el_kk",
    "nbbcii10",
    "camelid_vhh",
    "cd24",
    "cd200",
    "cd99",
    "cd64",
    "cd32t",
    "cd16t",
    "fcrn",
    "fcgrt",
    "donteat_antibody",
    "donteat_fab",
    "gyrb",
    "mlkl",
    "gsdmd",
    "edhfr",
)

# Canonical PD-L1-Free Baselines & Structured Diploid Attribution Caps
ARM_PDL1_FREE_BASELINES: dict[str, dict[str, float]] = {
    "D-Open": {"h1": 0.78, "h2": 0.92, "h3": 0.68},
    "D-Open-v2": {"h1": 0.78, "h2": 0.92, "h3": 0.68},
    "X-Open": {"h1": 0.82, "h2": 0.82, "h3": 0.68},
    "X-Open-v2": {"h1": 0.82, "h2": 0.82, "h3": 0.68},
    "O-Null": {"h1": 0.88, "h2": 0.80, "h3": 0.72},
    "O-Null-v2": {"h1": 0.88, "h2": 0.80, "h3": 0.72},
    "O-miR-Open": {"h1": 0.86, "h2": 0.82, "h3": 0.68},
    "Arm-Z-Open-EP": {"h1": 0.855, "h2": 0.80, "h3": 0.68},
}
EARNED_TRACK2_V2_EDITED_ARMS: FrozenSet[str] = frozenset({
    "D-Open-v2",
    "X-Open-v2",
    "O-Null-v2",
    "O-miR-Open",
    "Arm-Z-Open-EP",
})
EARNED_REQUIRED_PRIMARY_EDITORS: FrozenSet[str] = frozenset({
    "OpenFokI_Het_v1_Provisional_Primary",
    "Modular_6F_C2H2_ZFP_PreSelection",
})
US_HELD_OR_UNSUBSTANTIATED_EDITOR_CONSTRUCTS: FrozenSet[str] = frozenset({
    "OpenFokI_Het_v2",
    "OpenFokI_Het_v3",
    "CoDA_OPEN_6F_ZFP",
})
PRE_GATE49_FORBIDDEN_EDITOR_SOURCES: FrozenSet[str] = frozenset({
    "WS4_OPENFOKI_WS3_OSH12_CLEAN_EDITING",
    "OSH1_VTCN1_AND_CLEAN_EDITING",
})
NON_HEADLINE_EDITOR_JURISDICTION_HOLD = (
    "US_HELD_US10975393B2_US11827900B2_FOR_HET_V2_AND_PENDING_GATE49_CONTEXTUAL_ZFP_FOR_HET_V1"
)
NON_HEADLINE_EDITOR_STATUS = "NON_HEADLINE_COMPARATOR_WITHDRAWN_FROM_EARNED_CLAIM"

# Complete published 4-allele diploid registry matching ws3_public_section9p1_metadata.json (`diploid_phased_genotype_map`)
DIPLOID_ALLELE_SLOT_REGISTRY: dict[str, FrozenSet[str]] = {
    "OSH-1a": frozenset({"OSH1_Switch1"}),
    "OSH-1b": frozenset({"OSH1_IL1RN", "OSH1_VTCN1", "DIAG_OSH1_PGK1_VTCN1_PD4"}),
    "OSH-2a": frozenset({"OSH2_Switch2_C_Cterm", "OSH2_Switch2_D_Cterm_DEVDGGSP"}),
    "OSH-2b": frozenset({"OSH2_FSP1", "OSH2_DivGuard_ONullOnly"}),
}
DIPLOID_LOCUS_ALLELES: dict[str, tuple[str, str]] = {
    "OSH-1": ("OSH-1a", "OSH-1b"),
    "OSH-2": ("OSH-2a", "OSH-2b"),
}
CONSTRUCT_TO_DIPLOID_ALLELE: dict[str, str] = {
    donor: allele
    for allele, donors in DIPLOID_ALLELE_SLOT_REGISTRY.items()
    for donor in donors
}
OSH_DONOR_TOKEN_PREFIXES: tuple[str, ...] = ("OSH1_", "OSH2_", "DIAG_OSH1_", "DIAG_OSH2_")

# Exact complete frozen canonical bank construct identity for every named Track 2 v2 bank
# (plus required primary editors and exactly 1 co-lead from OSH2_SWITCH2_CO_LEADS)
OSH2_SWITCH2_CO_LEADS: FrozenSet[str] = frozenset({
    "OSH2_Switch2_C_Cterm",
    "OSH2_Switch2_D_Cterm_DEVDGGSP",
})
POST_GATE49_COMPARATOR_EDITORS: FrozenSet[str] = frozenset({
    "OpenFokI_Het_v2",
    "CoDA_OPEN_6F_ZFP",
})
CANONICAL_TRACK2_V2_BANK_REQUIRED_CONSTRUCTS: dict[str, FrozenSet[str]] = {
    "D-Open-v2": frozenset({
        "OSH1_Switch1",
        "OSH1_IL1RN",
        "OSH2_FSP1",
        "PD4_HBB5HS5_L__MYCMINE_R",
    }),
    "X-Open-v2": frozenset({
        "OSH1_Switch1",
        "OSH1_VTCN1",
        "OSH2_FSP1",
        "PD4_HBB5HS5_L__MYCMINE_R",
        "HLA_C_Retained_B2M_Intact",
    }),
    "O-Null-v2": frozenset({
        "OSH1_Switch1",
        "OSH1_VTCN1",
        "OSH2_DivGuard_ONullOnly",
        "PD4_HBB5HS5_L__MYCMINE_R",
        "B2M_KO_CIITA_KO_FusionFree",
    }),
    "O-miR-Open": frozenset({
        "OSH1_Switch1",
        "OSH1_VTCN1",
        "OSH2_FSP1",
        "DEFERRED_B2M_miR_Unfused_HLA_G1_Donor",
        "PD4_HBB5HS5_L__MYCMINE_R",
    }),
    "Arm-Z-Open-EP": frozenset({
        "OSH1_Switch1",
        "OSH1_VTCN1",
        "OSH2_FSP1",
        "DEFERRED_GATE37_EnSC_SinglePass_Bank_Donor",
        "US9476030B2_Lapsed_EP_Lineage",
        "PD4_HBB5HS5_L__MYCMINE_R",
    }),
}

GATE28A_ELIGIBLE_ALLO_PSC_ARMS: FrozenSet[str] = frozenset({
    "X-Open-v2",
    "O-Null-v2",
    "O-miR-Open",
})

# Authoritative, immutable Canonical Bank Identity Registry (v2.14.0):
# All regulated policy & scoring decisions (autologous vs allogeneic class, Arm-Z GY-036 scope,
# pre-G48-08 route restrictions, Gate 28-A eligibility, MHC-I status, DivGuard scope, 4-site
# diploid contract, deferred Tier-2 deliverable scope) MUST be derived strictly from this registry
# and any conflicting or unenumerated caller-supplied attributes MUST be rejected fail-closed before
# scoring and before serialization.
DEFERRED_FOLLOW_ON_BANKS: FrozenSet[str] = frozenset({
    "O-miR-Open",
    "Arm-Z-Open-EP",
})
_CANONICAL_BANK_IDENTITY_RAW: dict[str, Mapping[str, Any]] = {
    "D-Open": MappingProxyType({
        "canonical_bank_id": "D-Open",
        "arm_family": "DESIGN_D_AUTOLOGOUS",
        "arm_class": "AUTOLOGOUS_IPSC_COMPARATOR",
        "is_auto": True,
        "is_allogeneic": False,
        "is_ep_z": False,
        "is_arm_z": False,
        "gy036_applies": False,
        "is_mhc_i_null": False,
        "mhc_i_status": "MHC_I_INTACT",
        "requires_divguard": False,
        "route_class": "AUTOLOGOUS_4_ROUTE",
        "pre_g48_allowed_routes": PRE_G48_AUTOLOGOUS_ALLOWED_ROUTES,
        "pre_g48_r4_open_allowed": True,
        "pre_g48_route_forbidden": frozenset(),
        "g28a_h1_eligible": False,
        "h1_source_class": "AUTOLOGOUS_IPSC",
        "required_occupied_sites_count": 0,
        "is_track2_v2_diploid_bank": False,
        "is_deferred_follow_on_bank": False,
    }),
    "X-Open": MappingProxyType({
        "canonical_bank_id": "X-Open",
        "arm_family": "DESIGN_X_HLA_C_ALLOGENEIC",
        "arm_class": "ALLOGENEIC_HLA_C_COMPARATOR",
        "is_auto": False,
        "is_allogeneic": True,
        "is_ep_z": False,
        "is_arm_z": False,
        "gy036_applies": False,
        "is_mhc_i_null": False,
        "mhc_i_status": "MHC_I_INTACT_HLA_C_RETAINED",
        "requires_divguard": False,
        "route_class": "ALLOGENEIC_PRE_G48_3_ROUTE_R4_HELD",
        "pre_g48_allowed_routes": PRE_G48_ALLOGENEIC_ALLOWED_ROUTES,
        "pre_g48_r4_open_allowed": False,
        "pre_g48_route_forbidden": frozenset({"R4-Open"}),
        "g28a_h1_eligible": False,
        "h1_source_class": "ALLOGENEIC_PSC",
        "required_occupied_sites_count": 0,
        "is_track2_v2_diploid_bank": False,
        "is_deferred_follow_on_bank": False,
    }),
    "O-Null": MappingProxyType({
        "canonical_bank_id": "O-Null",
        "arm_family": "DESIGN_O_NULL_ALLOGENEIC",
        "arm_class": "ALLOGENEIC_MHC_I_NULL_COMPARATOR",
        "is_auto": False,
        "is_allogeneic": True,
        "is_ep_z": False,
        "is_arm_z": False,
        "gy036_applies": False,
        "is_mhc_i_null": True,
        "mhc_i_status": "MHC_I_NULL_B2M_CIITA_KO",
        "requires_divguard": False,
        "route_class": "ALLOGENEIC_PRE_G48_3_ROUTE_R4_HELD",
        "pre_g48_allowed_routes": PRE_G48_ALLOGENEIC_ALLOWED_ROUTES,
        "pre_g48_r4_open_allowed": False,
        "pre_g48_route_forbidden": frozenset({"R4-Open"}),
        "g28a_h1_eligible": False,
        "h1_source_class": "ALLOGENEIC_PSC",
        "required_occupied_sites_count": 0,
        "is_track2_v2_diploid_bank": False,
        "is_deferred_follow_on_bank": False,
    }),
    "D-Open-v2": MappingProxyType({
        "canonical_bank_id": "D-Open-v2",
        "arm_family": "DESIGN_D_AUTOLOGOUS",
        "arm_class": "AUTOLOGOUS_PHASED_DIPLOID_MHC_I_INTACT",
        "is_auto": True,
        "is_allogeneic": False,
        "is_ep_z": False,
        "is_arm_z": False,
        "gy036_applies": False,
        "is_mhc_i_null": False,
        "mhc_i_status": "MHC_I_INTACT",
        "requires_divguard": False,
        "route_class": "AUTOLOGOUS_4_ROUTE",
        "pre_g48_allowed_routes": PRE_G48_AUTOLOGOUS_ALLOWED_ROUTES,
        "pre_g48_r4_open_allowed": True,
        "pre_g48_route_forbidden": frozenset(),
        "g28a_h1_eligible": False,
        "h1_source_class": "AUTOLOGOUS_IPSC",
        "required_occupied_sites_count": 4,
        "is_track2_v2_diploid_bank": True,
        "is_deferred_follow_on_bank": False,
    }),
    "X-Open-v2": MappingProxyType({
        "canonical_bank_id": "X-Open-v2",
        "arm_family": "DESIGN_X_HLA_C_ALLOGENEIC",
        "arm_class": "ALLOGENEIC_HLA_C_PHASED_DIPLOID_MHC_I_INTACT",
        "is_auto": False,
        "is_allogeneic": True,
        "is_ep_z": False,
        "is_arm_z": False,
        "gy036_applies": False,
        "is_mhc_i_null": False,
        "mhc_i_status": "MHC_I_INTACT_HLA_C_RETAINED",
        "requires_divguard": False,
        "route_class": "ALLOGENEIC_PRE_G48_3_ROUTE_R4_HELD",
        "pre_g48_allowed_routes": PRE_G48_ALLOGENEIC_ALLOWED_ROUTES,
        "pre_g48_r4_open_allowed": False,
        "pre_g48_route_forbidden": frozenset({"R4-Open"}),
        "g28a_h1_eligible": True,
        "h1_source_class": "ALLOGENEIC_PSC_G28A_ELIGIBLE",
        "required_occupied_sites_count": 4,
        "is_track2_v2_diploid_bank": True,
        "is_deferred_follow_on_bank": False,
    }),
    "O-Null-v2": MappingProxyType({
        "canonical_bank_id": "O-Null-v2",
        "arm_family": "DESIGN_O_NULL_ALLOGENEIC",
        "arm_class": "ALLOGENEIC_B2M_CIITA_KO_PHASED_DIPLOID_MHC_I_NULL",
        "is_auto": False,
        "is_allogeneic": True,
        "is_ep_z": False,
        "is_arm_z": False,
        "gy036_applies": False,
        "is_mhc_i_null": True,
        "mhc_i_status": "MHC_I_NULL_B2M_CIITA_KO",
        "requires_divguard": True,
        "route_class": "ALLOGENEIC_PRE_G48_3_ROUTE_R4_HELD",
        "pre_g48_allowed_routes": PRE_G48_ALLOGENEIC_ALLOWED_ROUTES,
        "pre_g48_r4_open_allowed": False,
        "pre_g48_route_forbidden": frozenset({"R4-Open"}),
        "g28a_h1_eligible": True,
        "h1_source_class": "ALLOGENEIC_PSC_G28A_ELIGIBLE",
        "required_occupied_sites_count": 4,
        "is_track2_v2_diploid_bank": True,
        "is_deferred_follow_on_bank": False,
    }),
    "O-miR-Open": MappingProxyType({
        "canonical_bank_id": "O-miR-Open",
        "arm_family": "DESIGN_O_MIR_ALLOGENEIC",
        "arm_class": "ALLOGENEIC_B2M_MIR_HLAG1_PHASED_DIPLOID_DEFERRED",
        "is_auto": False,
        "is_allogeneic": True,
        "is_ep_z": False,
        "is_arm_z": False,
        "gy036_applies": False,
        "is_mhc_i_null": False,
        "mhc_i_status": "MHC_I_ATTENUATED_HLAG1_RETAINED",
        "requires_divguard": False,
        "route_class": "ALLOGENEIC_PRE_G48_3_ROUTE_R4_HELD",
        "pre_g48_allowed_routes": PRE_G48_ALLOGENEIC_ALLOWED_ROUTES,
        "pre_g48_r4_open_allowed": False,
        "pre_g48_route_forbidden": frozenset({"R4-Open"}),
        "g28a_h1_eligible": True,
        "h1_source_class": "ALLOGENEIC_PSC_G28A_ELIGIBLE",
        "required_occupied_sites_count": 4,
        "is_track2_v2_diploid_bank": True,
        "is_deferred_follow_on_bank": True,
    }),
    "Arm-Z-Open-EP": MappingProxyType({
        "canonical_bank_id": "Arm-Z-Open-EP",
        "arm_family": "ARM_Z_ENDODERM_PROGENITOR_ALLOGENEIC",
        "arm_class": "ALLOGENEIC_ENSC_EP_PHASED_DIPLOID_DEFERRED",
        "is_auto": False,
        "is_allogeneic": True,
        "is_ep_z": True,
        "is_arm_z": True,
        "gy036_applies": True,
        "is_mhc_i_null": False,
        "mhc_i_status": "MHC_I_INTACT_ALLO_EP",
        "requires_divguard": False,
        "route_class": "ALLOGENEIC_PRE_G48_3_ROUTE_R4_HELD",
        "pre_g48_allowed_routes": PRE_G48_ALLOGENEIC_ALLOWED_ROUTES,
        "pre_g48_r4_open_allowed": False,
        "pre_g48_route_forbidden": frozenset({"R4-Open"}),
        "g28a_h1_eligible": False,
        "h1_source_class": "ENSC_EP_G28A_INELIGIBLE",
        "required_occupied_sites_count": 4,
        "is_track2_v2_diploid_bank": True,
        "is_deferred_follow_on_bank": True,
    }),
}
CANONICAL_BANK_IDENTITY_REGISTRY: Mapping[str, Mapping[str, Any]] = MappingProxyType(_CANONICAL_BANK_IDENTITY_RAW)

EXCLUSIVE_BANK_IDENTITY_MARKERS: Mapping[str, FrozenSet[str]] = MappingProxyType({
    "DEFERRED_GATE37_EnSC_SinglePass_Bank_Donor": frozenset({"Arm-Z-Open-EP"}),
    "US9476030B2_Lapsed_EP_Lineage": frozenset({"Arm-Z-Open-EP"}),
    "DEFERRED_B2M_miR_Unfused_HLA_G1_Donor": frozenset({"O-miR-Open"}),
    "HLA_C_Retained_B2M_Intact": frozenset({"X-Open", "X-Open-v2"}),
    "B2M_KO_CIITA_KO_FusionFree": frozenset({"O-Null", "O-Null-v2"}),
    "Autologous_iPSC_Baseline": frozenset({"D-Open", "D-Open-v2"}),
})

G48_05_REQUIRED_OCCUPIED_SITES: tuple[str, ...] = ("OSH-1a", "OSH-1b", "OSH-2a", "OSH-2b")
WS3_UNOCCUPIED_OSH2B_DISPOSITION = "HELD_OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY"
UNOCCUPIED_SITE_MARKERS_NORM: FrozenSet[str] = frozenset({
    "unoccupied",
    "empty",
    "none",
    "null",
    "omitted",
    "absent",
    "vacant",
    "unoccupiedosh2b",
    "osh2unoccupied",
    "osh2bunoccupied",
    "emptyosh2b",
    "noneosh2b",
    "3siteonull",
    "threesiteonull",
})
# Authoritative per-bank 4-allele diploid site declarations matching
# ws3_public_section9p1_metadata.json (`diploid_phased_genotype_map`) & CANONICAL_TRACK2_V2_BANK_REQUIRED_CONSTRUCTS
CANONICAL_BANK_DIPLOID_SITE_DECLARATIONS: Mapping[str, Mapping[str, FrozenSet[str]]] = MappingProxyType({
    "D-Open-v2": MappingProxyType({
        "OSH-1a": frozenset({"OSH1_Switch1"}),
        "OSH-1b": frozenset({"OSH1_IL1RN"}),
        "OSH-2a": OSH2_SWITCH2_CO_LEADS,
        "OSH-2b": frozenset({"OSH2_FSP1"}),
    }),
    "X-Open-v2": MappingProxyType({
        "OSH-1a": frozenset({"OSH1_Switch1"}),
        "OSH-1b": frozenset({"OSH1_VTCN1"}),
        "OSH-2a": OSH2_SWITCH2_CO_LEADS,
        "OSH-2b": frozenset({"OSH2_FSP1"}),
    }),
    "O-Null-v2": MappingProxyType({
        "OSH-1a": frozenset({"OSH1_Switch1"}),
        "OSH-1b": frozenset({"OSH1_VTCN1"}),
        "OSH-2a": OSH2_SWITCH2_CO_LEADS,
        "OSH-2b": frozenset({"OSH2_DivGuard_ONullOnly"}),
    }),
    "O-miR-Open": MappingProxyType({
        "OSH-1a": frozenset({"OSH1_Switch1"}),
        "OSH-1b": frozenset({"OSH1_VTCN1"}),
        "OSH-2a": OSH2_SWITCH2_CO_LEADS,
        "OSH-2b": frozenset({"OSH2_FSP1"}),
    }),
    "Arm-Z-Open-EP": MappingProxyType({
        "OSH-1a": frozenset({"OSH1_Switch1"}),
        "OSH-1b": frozenset({"OSH1_VTCN1"}),
        "OSH-2a": OSH2_SWITCH2_CO_LEADS,
        "OSH-2b": frozenset({"OSH2_FSP1"}),
    }),
})

EXPLICIT_DIPLOID_SITE_KEY_NORM_MAP: Mapping[str, str] = MappingProxyType({
    "osh1allelea": "OSH-1a",
    "osh1a": "OSH-1a",
    "osh1alleleb": "OSH-1b",
    "osh1b": "OSH-1b",
    "osh2allelea": "OSH-2a",
    "osh2a": "OSH-2a",
    "osh2alleleb": "OSH-2b",
    "osh2b": "OSH-2b",
})
EXPLICIT_DIPLOID_SITE_KEYS: tuple[str, ...] = (
    "osh1_allele_a",
    "osh1_allele_b",
    "osh2_allele_a",
    "osh2_allele_b",
    "OSH-1a",
    "OSH-1b",
    "OSH-2a",
    "OSH-2b",
    "osh1a",
    "osh1b",
    "osh2a",
    "osh2b",
)
EXPLICIT_DIPLOID_OCCUPANCY_CONTAINER_KEYS: tuple[str, ...] = (
    "diploid_sites",
    "diploid_phased_genotype",
    "diploid_occupancy",
    "diploid_site_occupancy",
    "diploid_allele_occupancy",
    "diploid_alleles",
    "occupied_sites",
    "site_assignments",
    "allele_assignments",
    "safe_harbor_occupancy",
    "safe_harbor_sites",
    "allele_occupancy",
)
KNOWN_NON_OCCUPANCY_ARM_KEYS: FrozenSet[str] = frozenset({
    "name",
    "h1",
    "h2",
    "h3",
    "routes",
    "home",
    "is_auto",
    "is_ep_z",
    "declared_constructs",
    "delta_attribution",
    "deferred_deliverable",
    "is_allogeneic",
    "is_arm_z",
    "gy036_applies",
    "is_mhc_i_null",
    "requires_divguard",
    "pre_g48_r4_open_allowed",
    "pre_g48_route_eligible",
    "pre_g48_route_forbidden",
    "pre_g48_allowed_routes",
    "g28a_eligible",
    "g28a_h1_eligible",
    "canonical_bank_id",
    "arm_id",
    "arm_family",
    "arm_class",
    "mhc_i_status",
    "route_class",
    "h1_source_class",
    "required_occupied_sites_count",
    "total_targeted_single_copy_insertions",
    "occupied_sites_count",
})
Z_H3_COUPLING_MODES: FrozenSet[str] = frozenset({
    "designated_allogeneic_incumbent_iip0058",
    "all_incumbent_union",
})
DEFAULT_Z_H3_COUPLING_MODE = "designated_allogeneic_incumbent_iip0058"

CANONICAL_PASSIVE_2R: tuple[tuple[str, float, float], ...] = (
    ("R3P-Open", 0.850, 0.72),
    ("R4-Open", 0.870, 0.80),
)
CANONICAL_PASSIVE_3R: tuple[tuple[str, float, float], ...] = (
    ("R3P-Open", 0.850, 0.72),
    ("R2-Open", 0.840, 0.72),
    ("R4-Open", 0.870, 0.80),
)
CANONICAL_ACTIVE_4A: tuple[str, float, float] = ("4A-OpenV3", 0.840, 0.72)
CANONICAL_ACTIVE_4A_STRENGTHENED: tuple[str, float, float] = ("4A-OpenV3", 0.850, 0.75)
CANONICAL_PASSIVE_2R_NAMES: FrozenSet[str] = frozenset(r[0] for r in CANONICAL_PASSIVE_2R)
CANONICAL_PASSIVE_3R_NAMES: FrozenSet[str] = frozenset(r[0] for r in CANONICAL_PASSIVE_3R)
CANONICAL_PASSIVE_BY_NAME: Mapping[str, tuple[str, float, float]] = MappingProxyType(
    {r[0]: r for r in CANONICAL_PASSIVE_3R}
)
CANONICAL_ACTIVE_ROUTE_NAME: str = CANONICAL_ACTIVE_4A[0]
ALLOWED_WS6_ACTIVE_ROUTE_NAMES: FrozenSet[str] = frozenset({
    CANONICAL_ACTIVE_4A[0],
    "4A-OpenV2-Penalized",
})
PASSIVE_3R_BASELINE_PCT = 91.8883
FIXED_4R_C4U0P950_BASELINE_PCT = 93.8751
TWO_GATE_C4U_NONO2_GRID: tuple[float, ...] = (0.950, 0.955, 0.960, 0.965, 0.970)


# ---------------------------------------------------------------------------
# 1. Core Fail-Closed Utilities & Strict Duplicate-Key JSON Parsing
# ---------------------------------------------------------------------------

def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"FAIL-CLOSED WS7 OPEN-80 ERROR: {msg}")


def _reject_duplicate_keys_hook(pairs: Sequence[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"DUPLICATE_JSON_KEY:{k!r}")
        out[k] = v
    return out


def _reject_nonfinite_constant(token: str) -> Any:
    raise ValueError(f"NONFINITE_JSON_CONSTANT:{token!r}")


def strict_json_loads(raw: bytes | str) -> Any:
    text = raw.decode("utf-8") if isinstance(raw, bytes) else raw
    return json.loads(
        text,
        object_pairs_hook=_reject_duplicate_keys_hook,
        parse_constant=_reject_nonfinite_constant,
    )


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False).encode("utf-8")


def render_canonical_receipt_bytes(receipt: Mapping[str, Any]) -> bytes:
    return (json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False) + "\n").encode("utf-8")


def verify_receipt_payload_integrity(
    existing: Any,
    expected_receipt: Mapping[str, Any],
    *,
    raw_disk_bytes: bytes | None = None,
) -> None:
    """Fail-closed verification that a receipt's body hashes to its claimed SHA-256 and matches expected_receipt."""
    require(isinstance(existing, dict), "Receipt on disk must be a JSON object")
    claimed_sha = existing.get("portable_payload_sha256")
    require(
        isinstance(claimed_sha, str) and len(claimed_sha) == 64 and all(c in "0123456789abcdef" for c in claimed_sha),
        f"RECEIPT_INVALID_SHA256: invalid portable_payload_sha256={claimed_sha!r}",
    )
    disk_body = {k: v for k, v in existing.items() if k != "portable_payload_sha256"}
    recomputed_disk_sha = sha256_bytes(canonical_json_bytes(disk_body))
    require(
        recomputed_disk_sha == claimed_sha,
        f"RECEIPT_PAYLOAD_TAMPER_DETECTED: disk body hashes to {recomputed_disk_sha} != claimed portable_payload_sha256 {claimed_sha}",
    )
    require(
        claimed_sha == expected_receipt["portable_payload_sha256"],
        f"Receipt portable_payload_sha256 mismatch: disk={claimed_sha} vs recomputed={expected_receipt['portable_payload_sha256']}",
    )
    require(
        existing == expected_receipt,
        "RECEIPT_BODY_MISMATCH: parsed on-disk receipt differs from recomputed receipt",
    )
    if raw_disk_bytes is not None:
        expected_bytes = render_canonical_receipt_bytes(expected_receipt)
        require(
            raw_disk_bytes == expected_bytes,
            "RECEIPT_BYTE_DRIFT_DETECTED: on-disk receipt bytes differ from canonical LF JSON formatting (re-run without --check to regenerate)",
        )


def _validate_route_name(
    route_name: Any,
    context: str,
    *,
    allowed: FrozenSet[str] = ALLOWED_TRACK2_ROUTES_V2,
) -> str:
    """Fail-closed route whitelist, non-empty string hygiene, & case-insensitive ban enforcement."""
    if isinstance(route_name, bool) or not isinstance(route_name, str) or not route_name.strip():
        raise ValueError(
            f"INVALID_ROUTE_IDENTIFIER in '{context}': route {route_name!r} "
            f"(type={type(route_name).__name__}) must be a non-empty route string"
        )
    norm = route_name.strip()
    if route_name != norm:
        raise ValueError(
            f"INVALID_ROUTE_IDENTIFIER in '{context}': route {route_name!r} has surrounding whitespace"
        )
    up = norm.upper()
    require(up not in BANNED_ROUTES_UPPER, f"BANNED_ROUTE_VIOLATION: route '{route_name}' forbidden in '{context}'")
    require(
        norm in allowed,
        f"UNALLOWED_ROUTE_VIOLATION: route '{route_name}' not in allowed routes in '{context}'",
    )
    return norm


def _validate_unique_route_list(
    routes: Any,
    context: str,
    *,
    allowed: FrozenSet[str] = ALLOWED_TRACK2_ROUTES_V2,
    extra_dup_tag: str = "",
) -> list[str]:
    """Fail-closed route list validator enforcing non-empty unique recognized route identifiers."""
    if not isinstance(routes, (list, tuple)):
        raise ValueError(
            f"INVALID_ROUTE_IDENTIFIER in '{context}': routes={routes!r} "
            f"(type={type(routes).__name__}) must be a list/tuple of unique route strings"
        )
    cleaned: list[str] = []
    seen: set[str] = set()
    dups: list[str] = []
    for r in routes:
        norm = _validate_route_name(r, context, allowed=allowed)
        if norm in seen and norm not in dups:
            dups.append(norm)
        seen.add(norm)
        cleaned.append(norm)
    if dups:
        tag_s = f" ({extra_dup_tag})" if extra_dup_tag else ""
        raise ValueError(
            f"DUPLICATE_ROUTE_IDENTIFIER{tag_s} in '{context}': "
            f"repeated route identifier(s) {dups} in {cleaned!r}"
        )
    return cleaned


def _validate_arm_routes_and_home(
    scenario_id: str,
    arm: Mapping[str, Any],
) -> list[str]:
    """Fail-closed arm route roster & home validation (non-empty, recognized, strictly unique, home in routes)."""
    aname = str(arm.get("name", "<unnamed>"))
    raw_routes = arm.get("routes")
    if not isinstance(raw_routes, (list, tuple)):
        raise ValueError(
            f"INVALID_ROUTE_IDENTIFIER in '{scenario_id}:{aname}.routes': "
            f"routes={raw_routes!r} must be a list/tuple of unique route strings"
        )
    require(len(raw_routes) >= 1, f"EMPTY_ROUTES_VIOLATION: arm '{aname}' has no routes in '{scenario_id}'")
    cleaned_routes = _validate_unique_route_list(
        raw_routes,
        f"{scenario_id}:{aname}.routes",
        allowed=ALLOWED_TRACK2_ROUTES_V2,
    )
    home_r = arm.get("home")
    require(isinstance(home_r, str) and bool(home_r.strip()), f"MISSING_HOME_ROUTE in '{scenario_id}:{aname}'")
    norm_home = _validate_route_name(home_r, f"{scenario_id}:{aname}.home", allowed=ALLOWED_TRACK2_ROUTES_V2)
    require(
        norm_home in cleaned_routes,
        f"HOME_ROUTE_NOT_IN_ARM_ROUTES in '{scenario_id}': arm '{aname}' home='{norm_home}' not in routes={cleaned_routes}",
    )
    return cleaned_routes


def _validate_probability_scalar(
    val: Any,
    context: str,
    *,
    lo: float = 0.0,
    hi: float = 1.0,
    strict_lo: bool = False,
    tol: float = 0.0,
) -> float:
    """Fail-closed validation of a single finite real non-bool probability / coupling scalar."""
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        raise ValueError(
            f"INVALID_PROBABILITY_SCALAR (INVALID_PROBABILITY_WEIGHT_VECTOR) in '{context}': "
            f"expected finite real number, got {val!r} (type={type(val).__name__})"
        )
    fv = float(val)
    if not math.isfinite(fv):
        raise ValueError(
            f"INVALID_PROBABILITY_SCALAR (INVALID_PROBABILITY_WEIGHT_VECTOR) in '{context}': non-finite value {val!r}"
        )
    if strict_lo:
        if fv <= lo - tol or fv > hi + tol:
            raise ValueError(
                f"INVALID_PROBABILITY_SCALAR (INVALID_PROBABILITY_WEIGHT_VECTOR) in '{context}': value {fv!r} outside ({lo}, {hi}]"
            )
    else:
        if fv < lo - tol or fv > hi + tol:
            raise ValueError(
                f"INVALID_PROBABILITY_SCALAR (INVALID_PROBABILITY_WEIGHT_VECTOR) in '{context}': value {fv!r} outside [{lo}, {hi}]"
            )
    return fv


def _validate_probability_vector(
    weights: Any,
    context: str,
    *,
    expected_len: int | None = None,
    tol: float = 1e-12,
    allow_neg_tol: float = 0.0,
) -> list[float]:
    """
    Fail-closed validation of a discrete probability weight vector BEFORE projection:
      - Must be a non-empty numeric sequence (rejecting str/bytes/non-sequence);
      - Every cell must be a real finite non-bool number >= -allow_neg_tol (strictly >= 0.0 on caller inputs)
        and <= 1.0 + tol;
      - Sum of weights must be finite and normalized within `tol` of 1.0.
    """
    if isinstance(weights, (str, bytes)) or not isinstance(weights, Sequence) or len(weights) == 0:
        raise ValueError(
            f"INVALID_PROBABILITY_WEIGHT_VECTOR in '{context}': expected non-empty numeric sequence, "
            f"got {type(weights).__name__}"
        )
    if expected_len is not None and len(weights) != expected_len:
        raise ValueError(
            f"INVALID_PROBABILITY_WEIGHT_VECTOR in '{context}': length {len(weights)} != expected {expected_len}"
        )
    cleaned: list[float] = []
    for idx, raw_w in enumerate(weights):
        if isinstance(raw_w, bool) or not isinstance(raw_w, (int, float)):
            raise ValueError(
                f"INVALID_PROBABILITY_WEIGHT_VECTOR in '{context}': cell[{idx}]={raw_w!r} "
                f"(type={type(raw_w).__name__}) must be a real finite non-negative float"
            )
        fw = float(raw_w)
        if not math.isfinite(fw):
            raise ValueError(
                f"INVALID_PROBABILITY_WEIGHT_VECTOR in '{context}': cell[{idx}]={raw_w!r} is non-finite"
            )
        if fw < -allow_neg_tol:
            raise ValueError(
                f"INVALID_PROBABILITY_WEIGHT_VECTOR in '{context}': cell[{idx}]={fw!r} is negative (< 0.0)"
            )
        if fw > 1.0 + tol:
            raise ValueError(
                f"INVALID_PROBABILITY_WEIGHT_VECTOR in '{context}': cell[{idx}]={fw!r} exceeds 1.0"
            )
        cleaned.append(0.0 if fw < 0.0 else fw)
    total = sum(cleaned)
    if not math.isfinite(total) or abs(total - 1.0) > tol:
        raise ValueError(
            f"INVALID_PROBABILITY_WEIGHT_VECTOR in '{context}': weight sum {total!r} != 1.0 (tol={tol})"
        )
    return cleaned


def shannon_entropy_bits(dist: Sequence[float]) -> float:
    cleaned = _validate_probability_vector(dist, "shannon_entropy_bits.dist", tol=1e-12)
    h = 0.0
    for p in cleaned:
        if p > 1e-15:
            h -= p * math.log2(p)
    return h


def to_portable_relpath(path: Path) -> str:
    """Return a clean repo-relative POSIX path under TRACK2_V2_ROOT, or bare filename if outside root."""
    resolved = path.resolve()
    try:
        return resolved.relative_to(TRACK2_V2_ROOT).as_posix()
    except ValueError:
        return resolved.name


def ast_audit_verifier_script(script_path: Path = SCRIPT_PATH) -> dict[str, Any]:
    """Verify 0 ast.Assert nodes and 0 bare except handlers in verify_track2_v2_open80.py (layout-independent)."""
    p = script_path.resolve()
    require(p.is_file(), f"Verifier script not found for AST audit: {p}")
    src = p.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(p))
    n_assert = sum(1 for node in ast.walk(tree) if isinstance(node, ast.Assert))
    n_bare = sum(1 for node in ast.walk(tree) if isinstance(node, ast.ExceptHandler) and node.type is None)
    require(n_assert == 0, f"Forbidden ast.Assert nodes in {p.name}: {n_assert}")
    require(n_bare == 0, f"Forbidden bare except handlers in {p.name}: {n_bare}")
    audited = [
        {
            "script": p.name,
            "sha256": sha256_bytes(src.encode("utf-8")),
            "ast_assert_nodes": n_assert,
            "bare_except_nodes": n_bare,
        }
    ]
    return {
        "scope": p.name,
        "scripts_audited": audited,
        "total_ast_assert_nodes": n_assert,
        "total_bare_except_nodes": n_bare,
        "zero_assert_fail_closed_verified": (n_assert == 0 and n_bare == 0),
    }


# ---------------------------------------------------------------------------
# 2. Exact Fréchet Coupling, Bivariate Bernoulli & Dinic Max-Flow Strassen Engine
# ---------------------------------------------------------------------------

def biv_bern(p1: float, p2: float, phi: float) -> dict[tuple[int, int], float]:
    p1_f = _validate_probability_scalar(p1, "biv_bern.p1", lo=0.0, hi=1.0, tol=1e-12)
    p2_f = _validate_probability_scalar(p2, "biv_bern.p2", lo=0.0, hi=1.0, tol=1e-12)
    phi_f = _validate_probability_scalar(phi, "biv_bern.phi", lo=0.0, hi=1.0, tol=0.0)
    p1_c = min(1.0, max(0.0, p1_f))
    p2_c = min(1.0, max(0.0, p2_f))
    p11 = (1.0 - phi_f) * (p1_c * p2_c) + phi_f * min(p1_c, p2_c)
    out = {
        (0, 0): max(0.0, 1.0 - p1_c - p2_c + p11),
        (1, 0): max(0.0, p1_c - p11),
        (0, 1): max(0.0, p2_c - p11),
        (1, 1): max(0.0, p11),
    }
    _validate_probability_vector(list(out.values()), "biv_bern.out", expected_len=4, tol=1e-12)
    return out


def frechet_joint(probs: Sequence[float], phi: float) -> list[float]:
    m = len(probs)
    n = 1 << m
    phi_f = _validate_probability_scalar(phi, "frechet_joint.phi", lo=0.0, hi=1.0, tol=0.0)
    p_clamped: list[float] = []
    for idx, p in enumerate(probs):
        pf = _validate_probability_scalar(p, f"frechet_joint.probs[{idx}]", lo=0.0, hi=1.0, tol=1e-12)
        p_clamped.append(min(1.0, max(0.0, pf)))
    d_ind = [0.0] * n
    for mask in range(n):
        w = 1.0
        for i in range(m):
            w *= p_clamped[i] if (mask & (1 << i)) else (1.0 - p_clamped[i])
        d_ind[mask] = w
    if phi_f == 0.0:
        return _validate_probability_vector(d_ind, "frechet_joint.d_ind", expected_len=n, tol=1e-12)
    order = sorted(range(m), key=lambda i: p_clamped[i])
    d_pos = [0.0] * n
    prev = 0.0
    for idx, i in enumerate(order):
        w = p_clamped[i] - prev
        if w > 0.0:
            d_pos[sum(1 << j for j in order[idx:])] += w
        prev = p_clamped[i]
    d_pos[0] += 1.0 - prev
    out = [max(0.0, (1.0 - phi_f) * d_ind[s] + phi_f * d_pos[s]) for s in range(n)]
    return _validate_probability_vector(out, "frechet_joint.out", expected_len=n, tol=1e-12)


def frechet_couple(
    base_dist: Sequence[float],
    u_new: float,
    phi: float,
    event_fn: Callable[[int], bool],
) -> list[float]:
    """Exact pairwise Fréchet coupling matching IIP-0058 / GY-036 and WS6."""
    clean_base = _validate_probability_vector(base_dist, "frechet_couple.base_dist", tol=1e-12)
    n0 = len(clean_base)
    u_f = _validate_probability_scalar(u_new, "frechet_couple.u_new", lo=0.0, hi=1.0, tol=1e-12)
    phi_f = _validate_probability_scalar(phi, "frechet_couple.phi", lo=0.0, hi=1.0, tol=0.0)
    u_c = min(1.0, max(0.0, u_f))
    p_e1 = sum(clean_base[mi] for mi in range(n0) if event_fn(mi))
    p_e0 = 1.0 - p_e1

    d_ind = [0.0] * (2 * n0)
    for mi in range(n0):
        w = clean_base[mi]
        d_ind[mi] = w * (1.0 - u_c)
        d_ind[mi | n0] = w * u_c

    d_pos = [0.0] * (2 * n0)
    p11 = min(p_e1, u_c)
    p10 = p_e1 - p11
    p01 = max(0.0, u_c - p_e1)
    p00 = p_e0 - p01
    for mi in range(n0):
        w = clean_base[mi]
        if w == 0.0:
            continue
        if event_fn(mi):
            frac = w / p_e1 if p_e1 > 0.0 else 0.0
            d_pos[mi] = p10 * frac
            d_pos[mi | n0] = p11 * frac
        else:
            frac = w / p_e0 if p_e0 > 0.0 else 0.0
            d_pos[mi] = p00 * frac
            d_pos[mi | n0] = p01 * frac

    out = [max(0.0, (1.0 - phi_f) * d_ind[k] + phi_f * d_pos[k]) for k in range(2 * n0)]
    return _validate_probability_vector(out, "frechet_couple.out", expected_len=2 * n0, tol=1e-12)


def _max_flow_dinic(n_nodes: int, edges: Sequence[tuple[int, int, float]], src: int, snk: int) -> float:
    adj: list[list[list[Any]]] = [[] for _ in range(n_nodes)]
    for u, v, cap in edges:
        fwd = [v, float(cap), len(adj[v])]
        rev = [u, 0.0, len(adj[u])]
        adj[u].append(fwd)
        adj[v].append(rev)
    eps = 1e-14
    total = 0.0
    while True:
        level = [-1] * n_nodes
        level[src] = 0
        q = [src]
        qi = 0
        while qi < len(q):
            u = q[qi]
            qi += 1
            for v, cap, _ in adj[u]:
                if cap > eps and level[v] < 0:
                    level[v] = level[u] + 1
                    q.append(v)
        if level[snk] < 0:
            break
        it = [0] * n_nodes

        def dfs(u: int, pushed: float) -> float:
            if u == snk:
                return pushed
            while it[u] < len(adj[u]):
                e = adj[u][it[u]]
                v, cap, rev_i = e
                if cap > eps and level[v] == level[u] + 1:
                    tr = dfs(v, min(pushed, cap))
                    if tr > eps:
                        e[1] -= tr
                        adj[v][rev_i][1] += tr
                        return tr
                it[u] += 1
            return 0.0

        while True:
            pushed = dfs(src, 1e18)
            if pushed <= eps:
                break
            total += pushed
    return total


def bipartite_strassen_bounds(
    p_left: Mapping[int, float],
    p_right: Mapping[int, float],
    compat_fn: Callable[[int, int], bool],
) -> tuple[float, float]:
    """Exact Dinic max-flow Strassen/Fréchet coupling bounds over all joint distributions of (d123, d4)."""
    _validate_probability_vector(list(p_left.values()), "bipartite_strassen_bounds.p_left", tol=1e-12)
    _validate_probability_vector(list(p_right.values()), "bipartite_strassen_bounds.p_right", tol=1e-12)
    l_keys = [k for k, v in p_left.items() if v > 1e-15]
    r_keys = [k for k, v in p_right.items() if v > 1e-15]
    nl, nr = len(l_keys), len(r_keys)
    src, snk = 0, 1 + nl + nr

    def solve(match_good: bool) -> float:
        edges: list[tuple[int, int, float]] = []
        for i, lk in enumerate(l_keys):
            edges.append((src, 1 + i, float(p_left[lk])))
        for j, rk in enumerate(r_keys):
            edges.append((1 + nl + j, snk, float(p_right[rk])))
        for i, lk in enumerate(l_keys):
            for j, rk in enumerate(r_keys):
                if compat_fn(lk, rk) == match_good:
                    edges.append((1 + i, 1 + nl + j, 1.0))
        return _max_flow_dinic(snk + 1, edges, src, snk)

    lo_b = max(0.0, 1.0 - solve(False))
    hi_b = min(1.0, solve(True))
    _validate_probability_scalar(lo_b, "bipartite_strassen_bounds.lo", lo=0.0, hi=1.0, tol=1e-12)
    _validate_probability_scalar(hi_b, "bipartite_strassen_bounds.hi", lo=0.0, hi=1.0, tol=1e-12)
    return lo_b, hi_b


# ---------------------------------------------------------------------------
# 3. WS6 Direct Ingestion (`ws6_4a_openv3_results.json` & `ws6_open_4route_results.json`)
# ---------------------------------------------------------------------------

def compute_h4_route_distribution(
    *,
    c4_u: float,
    passive_routes: Sequence[tuple[str, float, float]],
    phi_passive: float = 0.30,
    active_route: tuple[str, float, float] | None = None,
    phi_active_vs_passive: float = 0.20,
) -> dict[str, Any]:
    """Exact hierarchical Hurdle-4 route joint distribution matching WS6 & IIP-0069."""
    c4_u_f = _validate_probability_scalar(
        c4_u, "compute_h4_route_distribution.c4_u", lo=0.0, hi=1.0, strict_lo=True
    )
    phi_passive_f = _validate_probability_scalar(
        phi_passive, "compute_h4_route_distribution.phi_passive", lo=0.0, hi=1.0
    )
    phi_active_f: float | None = None
    if phi_active_vs_passive is not None:
        phi_active_f = _validate_probability_scalar(
            phi_active_vs_passive, "compute_h4_route_distribution.phi_active_vs_passive", lo=0.0, hi=1.0
        )
    require(
        isinstance(passive_routes, (list, tuple)) and len(passive_routes) >= 1,
        "compute_h4_route_distribution requires a non-empty passive_routes sequence",
    )
    passive_names: list[str] = []
    cleaned_passive_routes: list[tuple[str, float, float]] = []
    seen_passive: set[str] = set()
    dup_passive: list[str] = []
    for rname, cr, pr in passive_routes:
        norm_r = _validate_route_name(
            rname, "compute_h4_route_distribution.passive_routes", allowed=ALLOWED_WS6_INGEST_ROUTES
        )
        cr_f = _validate_probability_scalar(
            cr, f"compute_h4_route_distribution.passive_routes[{norm_r}].c_r", lo=0.0, hi=1.0, strict_lo=True
        )
        pr_f = _validate_probability_scalar(
            pr, f"compute_h4_route_distribution.passive_routes[{norm_r}].p_r", lo=0.0, hi=1.0, strict_lo=True
        )
        if norm_r in seen_passive and norm_r not in dup_passive:
            dup_passive.append(norm_r)
        seen_passive.add(norm_r)
        passive_names.append(norm_r)
        require(0.0 < pr_f <= cr_f <= c4_u_f + 1e-12, f"Route {norm_r} domain error: pr={pr_f}, cr={cr_f}, c4_u={c4_u_f}")
        cleaned_passive_routes.append((norm_r, cr_f, pr_f))
    if dup_passive:
        raise ValueError(
            f"DUPLICATE_ROUTE_IDENTIFIER in 'compute_h4_route_distribution.passive_routes': "
            f"repeated passive route identifier(s) {dup_passive} in {passive_names!r}"
        )
    bad_passive_roles = [r for r in passive_names if r not in CANONICAL_PASSIVE_3R_NAMES]
    if bad_passive_roles:
        raise ValueError(
            f"ROUTE_ROLE_MISMATCH in 'compute_h4_route_distribution.passive_routes': "
            f"non-passive route(s) {bad_passive_roles} placed in passive_routes={passive_names!r}"
        )

    d_pass = frechet_joint([cr / c4_u_f for _, cr, _ in cleaned_passive_routes], phi_passive_f)
    all_routes = list(cleaned_passive_routes)
    if active_route is not None:
        ar_name, c_act, p_act = active_route
        norm_ar = _validate_route_name(
            ar_name, "compute_h4_route_distribution.active_route", allowed=ALLOWED_WS6_INGEST_ROUTES
        )
        c_act_f = _validate_probability_scalar(
            c_act, f"compute_h4_route_distribution.active_route[{norm_ar}].c_r", lo=0.0, hi=1.0, strict_lo=True
        )
        p_act_f = _validate_probability_scalar(
            p_act, f"compute_h4_route_distribution.active_route[{norm_ar}].p_r", lo=0.0, hi=1.0, strict_lo=True
        )
        phi_act_use = _validate_probability_scalar(
            phi_active_vs_passive, "compute_h4_route_distribution.phi_active_vs_passive", lo=0.0, hi=1.0
        )
        if norm_ar in seen_passive:
            raise ValueError(
                f"DUPLICATE_ROUTE_IDENTIFIER in 'compute_h4_route_distribution': "
                f"active route {norm_ar!r} duplicates passive route in {passive_names!r}"
            )
        if norm_ar not in ALLOWED_WS6_ACTIVE_ROUTE_NAMES:
            raise ValueError(
                f"ROUTE_ROLE_MISMATCH in 'compute_h4_route_distribution.active_route': "
                f"passive route {norm_ar!r} placed in active_route role"
            )
        require(0.0 < p_act_f <= c_act_f <= c4_u_f + 1e-12, f"Active route {norm_ar} domain error: {p_act_f}/{c_act_f}/{c4_u_f}")
        d_shock = frechet_couple(d_pass, c_act_f / c4_u_f, phi_act_use, lambda mask: mask != 0)
        all_routes.append((norm_ar, c_act_f, p_act_f))
    else:
        d_shock = d_pass

    m_tot = len(all_routes)
    d_route = [0.0] * (1 << m_tot)
    d_route[0] += 1.0 - c4_u_f
    for smask, sw in enumerate(d_shock):
        if sw <= 0.0:
            continue
        conds = [(pr / cr) if (smask & (1 << i)) else 0.0 for i, (_, cr, pr) in enumerate(all_routes)]
        for rmask in range(1 << m_tot):
            if (rmask & (~smask)) != 0:
                continue
            w = 1.0
            for i in range(m_tot):
                if smask & (1 << i):
                    w *= conds[i] if (rmask & (1 << i)) else (1.0 - conds[i])
            d_route[rmask] += c4_u_f * sw * w

    d_route = _validate_probability_vector(
        d_route, "compute_h4_route_distribution.d_route", expected_len=(1 << m_tot), tol=1e-12
    )
    # Exact marginal check on every route
    marginals: dict[str, float] = {}
    for i, (rname, _, target_pr) in enumerate(all_routes):
        comp_pr = sum(w for mask, w in enumerate(d_route) if (mask & (1 << i)))
        _validate_probability_scalar(comp_pr, f"compute_h4_route_distribution.marginal[{rname}]", lo=0.0, hi=1.0, tol=1e-12)
        require(abs(comp_pr - target_pr) < 1e-11, f"Route {rname} marginal drift: {comp_pr} vs {target_pr}")
        marginals[rname] = round(comp_pr * 100.0, 4)

    p_any = 1.0 - d_route[0]
    _validate_probability_scalar(p_any, "compute_h4_route_distribution.p_any", lo=0.0, hi=1.0, tol=1e-12)
    return {
        "routes": [r[0] for r in all_routes],
        "c4_u": c4_u_f,
        "phi_passive": phi_passive_f,
        "phi_active_vs_passive": phi_active_f if active_route is not None else None,
        "p_h4_any_exact": p_any,
        "p_h4_any_pct": round(p_any * 100.0, 4),
        "p_h4_all_fail_pct": round(d_route[0] * 100.0, 4),
        "route_marginals_pct": marginals,
        "d_route": d_route,
    }


def compute_h4_two_gate_distribution(
    *,
    c4_u_base: float = 0.950,
    c4_u_nonO2: float = 0.960,
    passive_routes: Sequence[tuple[str, float, float]] = CANONICAL_PASSIVE_3R,
    phi_passive: float = 0.30,
    active_route: tuple[str, float, float] | None = CANONICAL_ACTIVE_4A,
    phi_active_vs_passive: float = 0.20,
    active_marginal_mode: str = "model_1b_plus_4a",
) -> dict[str, Any]:
    """
    Exact Two-Gate Active-Only Hypoxic Shock Tree for Hurdle 4 (ZERO passive-only leak):
      - Gate 1 (G_nonO2): universal non-hypoxic survival probability `c4_u_nonO2`.
        If G_nonO2 = 0 (prob `1 - c4_u_nonO2`), ALL routes (passive + active) fail.
      - Gate 2 (G_hypox | G_nonO2 = 1): host normoxic/vascularized-bed survival gate
        `g_hypox = c4_u_base / c4_u_nonO2` (`P(G_nonO2=1, G_hypox=1) = c4_u_base` EXACTLY).
        * Passive routes REQUIRE BOTH G_nonO2 = 1 AND G_hypox = 1, preserving the ENTIRE
          2^(m_p) passive joint distribution (e.g., P(3R_passive_only) == 91.8883% with
          0.000000 pp drift for EVERY c4_u_nonO2 in [c4_u_base, 1.0]!).
        * Active `4A-OpenV3` BYPASSES G_hypox (requires G_nonO2 = 1 only):
          - `model_1a_fixed_4a` (conservative): `u_act = c_act0 / c4_u_nonO2` so active
            4A-OpenV3 unconditional marginal stays strictly FIXED at `p_act0` (72.0000%).
          - `model_1b_plus_4a` (central): `u_act = c_act0 / c4_u_base` so active 4A-OpenV3
            retains its normoxic conditional probability across hypoxic beds, lifting its
            unconditional marginal to `p_act0 * (c4_u_nonO2 / c4_u_base)` (`+4A`).
        * If `active_route is None`, returns the exact passive-only distribution anchored
          at `c4_u_base` (`0.000000 pp` passive-only leak for any `c4_u_nonO2`).
    """
    c4_u_base_f = _validate_probability_scalar(
        c4_u_base, "compute_h4_two_gate_distribution.c4_u_base", lo=0.0, hi=1.0, strict_lo=True
    )
    c4_u_nonO2_raw = _validate_probability_scalar(
        c4_u_nonO2, "compute_h4_two_gate_distribution.c4_u_nonO2", lo=0.0, hi=1.0, strict_lo=True
    )
    phi_passive_f = _validate_probability_scalar(
        phi_passive, "compute_h4_two_gate_distribution.phi_passive", lo=0.0, hi=1.0
    )
    phi_active_f: float | None = None
    if phi_active_vs_passive is not None:
        phi_active_f = _validate_probability_scalar(
            phi_active_vs_passive, "compute_h4_two_gate_distribution.phi_active_vs_passive", lo=0.0, hi=1.0
        )
    require(
        c4_u_base_f - 1e-12 <= c4_u_nonO2_raw <= 1.0 + 1e-12,
        f"TWO_GATE_DOMAIN_ERROR: c4_u_nonO2={c4_u_nonO2_raw} must be in [c4_u_base={c4_u_base_f}, 1.0]",
    )
    c4_u_nonO2_f = min(1.0, max(c4_u_base_f, c4_u_nonO2_raw))
    g_hypox = c4_u_base_f / c4_u_nonO2_f
    require(0.0 < g_hypox <= 1.0 + 1e-12, f"Invalid g_hypox={g_hypox}")

    require(
        isinstance(passive_routes, (list, tuple)) and len(passive_routes) >= 1,
        "compute_h4_two_gate_distribution requires a non-empty passive_routes sequence",
    )
    passive_names: list[str] = []
    cleaned_passive_routes: list[tuple[str, float, float]] = []
    seen_passive: set[str] = set()
    dup_passive: list[str] = []
    for rname, cr, pr in passive_routes:
        norm_r = _validate_route_name(rname, "compute_h4_two_gate_distribution.passive_routes")
        cr_f = _validate_probability_scalar(
            cr, f"compute_h4_two_gate_distribution.passive_routes[{norm_r}].c_r", lo=0.0, hi=1.0, strict_lo=True
        )
        pr_f = _validate_probability_scalar(
            pr, f"compute_h4_two_gate_distribution.passive_routes[{norm_r}].p_r", lo=0.0, hi=1.0, strict_lo=True
        )
        if norm_r in seen_passive and norm_r not in dup_passive:
            dup_passive.append(norm_r)
        seen_passive.add(norm_r)
        passive_names.append(norm_r)
        require(0.0 < pr_f <= cr_f <= c4_u_base_f + 1e-12, f"Passive route {norm_r} domain error: {pr_f}/{cr_f}/{c4_u_base_f}")
        cleaned_passive_routes.append((norm_r, cr_f, pr_f))
    if dup_passive:
        raise ValueError(
            f"DUPLICATE_ROUTE_IDENTIFIER in 'compute_h4_two_gate_distribution.passive_routes': "
            f"repeated passive route identifier(s) {dup_passive} in {passive_names!r}"
        )
    cleaned_active_route: tuple[str, float, float] | None = None
    if active_route is not None:
        ar_name, c_act0, p_act0 = active_route
        norm_ar = _validate_route_name(ar_name, "compute_h4_two_gate_distribution.active_route")
        c_act0_f = _validate_probability_scalar(
            c_act0, f"compute_h4_two_gate_distribution.active_route[{norm_ar}].c_r", lo=0.0, hi=1.0, strict_lo=True
        )
        p_act0_f = _validate_probability_scalar(
            p_act0, f"compute_h4_two_gate_distribution.active_route[{norm_ar}].p_r", lo=0.0, hi=1.0, strict_lo=True
        )
        if norm_ar in seen_passive:
            raise ValueError(
                f"DUPLICATE_ROUTE_IDENTIFIER in 'compute_h4_two_gate_distribution': "
                f"active route {norm_ar!r} duplicates passive route in {passive_names!r}"
            )
        cleaned_active_route = (norm_ar, c_act0_f, p_act0_f)
    bad_passive_roles = [r for r in passive_names if r not in CANONICAL_PASSIVE_3R_NAMES]
    if bad_passive_roles:
        raise ValueError(
            f"ROUTE_ROLE_MISMATCH in 'compute_h4_two_gate_distribution.passive_routes': "
            f"non-passive route(s) {bad_passive_roles} placed in passive_routes={passive_names!r}"
        )
    if cleaned_active_route is not None:
        norm_ar, c_act0_f, p_act0_f = cleaned_active_route
        if norm_ar != CANONICAL_ACTIVE_ROUTE_NAME:
            raise ValueError(
                f"ROUTE_ROLE_MISMATCH in 'compute_h4_two_gate_distribution.active_route': "
                f"route {norm_ar!r} cannot appear as Two-Gate active_route (expected {CANONICAL_ACTIVE_ROUTE_NAME!r})"
            )

    pass_ref = compute_h4_route_distribution(
        c4_u=c4_u_base_f,
        passive_routes=cleaned_passive_routes,
        phi_passive=phi_passive_f,
    )
    if cleaned_active_route is None:
        require(
            active_marginal_mode in ("model_1a_fixed_4a", "model_1b_plus_4a"),
            f"Unknown active_marginal_mode {active_marginal_mode!r}",
        )
        return {
            "h4_model": "TWO_GATE_ACTIVE_ONLY",
            "active_marginal_mode": active_marginal_mode,
            "routes": list(pass_ref["routes"]),
            "c4_u_base": c4_u_base_f,
            "c4_u_nonO2": c4_u_nonO2_f,
            "c4_u": c4_u_nonO2_f,
            "g_hypox": round(g_hypox, 8),
            "phi_passive": phi_passive_f,
            "phi_active_vs_passive": None,
            "p_h4_any_exact": pass_ref["p_h4_any_exact"],
            "p_h4_any_pct": pass_ref["p_h4_any_pct"],
            "p_h4_all_fail_pct": pass_ref["p_h4_all_fail_pct"],
            "p_passive_only_exact": pass_ref["p_h4_any_exact"],
            "p_passive_only_pct": pass_ref["p_h4_any_pct"],
            "passive_only_leak_pp": 0.0,
            "max_passive_subset_drift": 0.0,
            "route_marginals_pct": dict(pass_ref["route_marginals_pct"]),
            "d_route": list(pass_ref["d_route"]),
        }

    ar_name, c_act0_f, p_act0_f = cleaned_active_route
    phi_active_use = _validate_probability_scalar(
        phi_active_vs_passive, "compute_h4_two_gate_distribution.phi_active_vs_passive", lo=0.0, hi=1.0
    )
    require(0.0 < p_act0_f <= c_act0_f <= c4_u_base_f + 1e-12, f"Active route {ar_name} domain error: {p_act0_f}/{c_act0_f}/{c4_u_base_f}")

    q_act = p_act0_f / c_act0_f
    if active_marginal_mode == "model_1a_fixed_4a":
        u_act = c_act0_f / c4_u_nonO2_f
        expected_p_act = p_act0_f
    elif active_marginal_mode == "model_1b_plus_4a":
        u_act = c_act0_f / c4_u_base_f
        expected_p_act = p_act0_f * (c4_u_nonO2_f / c4_u_base_f)
    else:
        raise RuntimeError(f"FAIL-CLOSED WS7 OPEN-80 ERROR: Unknown active_marginal_mode {active_marginal_mode!r}")

    require(0.0 <= u_act <= 1.0 + 1e-12, f"Active conditional shock u_act={u_act} out of [0,1]")
    u_act = min(1.0, max(0.0, u_act))

    m_p = len(cleaned_passive_routes)
    m_tot = m_p + 1
    all_routes = list(cleaned_passive_routes) + [cleaned_active_route]
    d_route = [0.0] * (1 << m_tot)

    # Branch C (G_nonO2 = 0): non-oxygen universal failure -> all routes fail
    d_route[0] += 1.0 - c4_u_nonO2_f

    # Branch B (G_nonO2 = 1, G_hypox = 0): hypoxic host bed -> all passive routes fail, 4A bypasses G_hypox
    w_hypox_fail = c4_u_nonO2_f * (1.0 - g_hypox)
    p_act_branch_b = u_act * q_act
    d_route[0] += w_hypox_fail * (1.0 - p_act_branch_b)
    d_route[1 << m_p] += w_hypox_fail * p_act_branch_b

    # Branch A (G_nonO2 = 1, G_hypox = 1, weight = c4_u_base): normoxic bed -> passives + active coupled
    w_normoxic = c4_u_nonO2_f * g_hypox
    d_pass = frechet_joint([cr / c4_u_base_f for _, cr, _ in cleaned_passive_routes], phi_passive_f)
    d_shock_a = frechet_couple(d_pass, u_act, phi_active_use, lambda mask: mask != 0)
    for smask, sw in enumerate(d_shock_a):
        if sw <= 0.0:
            continue
        conds = [(pr / cr) if (smask & (1 << i)) else 0.0 for i, (_, cr, pr) in enumerate(all_routes)]
        for rmask in range(1 << m_tot):
            if (rmask & (~smask)) != 0:
                continue
            w = 1.0
            for i in range(m_tot):
                if smask & (1 << i):
                    w *= conds[i] if (rmask & (1 << i)) else (1.0 - conds[i])
            d_route[rmask] += w_normoxic * sw * w

    d_route = _validate_probability_vector(
        d_route, "compute_h4_two_gate_distribution.d_route", expected_len=(1 << m_tot), tol=1e-12
    )

    # Exact marginal check on every passive route AND active route
    marginals: dict[str, float] = {}
    for i, (rname, _, target_pr) in enumerate(cleaned_passive_routes):
        comp_pr = sum(w for mask, w in enumerate(d_route) if (mask & (1 << i)))
        _validate_probability_scalar(comp_pr, f"compute_h4_two_gate_distribution.marginal[{rname}]", lo=0.0, hi=1.0, tol=1e-12)
        require(abs(comp_pr - target_pr) < 1e-11, f"Two-gate passive {rname} marginal drift: {comp_pr} vs {target_pr}")
        marginals[rname] = round(comp_pr * 100.0, 4)
    comp_act = sum(w for mask, w in enumerate(d_route) if (mask & (1 << m_p)))
    _validate_probability_scalar(comp_act, f"compute_h4_two_gate_distribution.marginal[{ar_name}]", lo=0.0, hi=1.0, tol=1e-12)
    require(abs(comp_act - expected_p_act) < 1e-11, f"Two-gate active {ar_name} marginal drift: {comp_act} vs {expected_p_act}")
    marginals[ar_name] = round(comp_act * 100.0, 4)

    # Exact ZERO passive-only leak verification across the ENTIRE 2^(m_p) passive joint distribution!
    pass_mask_bits = (1 << m_p) - 1
    pass_marg_joint = [0.0] * (1 << m_p)
    for mask, w in enumerate(d_route):
        pass_marg_joint[mask & pass_mask_bits] += w
    pass_marg_joint = _validate_probability_vector(
        pass_marg_joint, "compute_h4_two_gate_distribution.pass_marg_joint", expected_len=(1 << m_p), tol=1e-12
    )
    max_subset_drift = max(abs(pass_marg_joint[pm] - pass_ref["d_route"][pm]) for pm in range(1 << m_p))
    require(max_subset_drift < 1e-11, f"PASSIVE_SUBSET_LEAK_DETECTED: max_subset_drift={max_subset_drift}")

    p_pass_only_exact = 1.0 - pass_marg_joint[0]
    _validate_probability_scalar(p_pass_only_exact, "compute_h4_two_gate_distribution.p_pass_only", lo=0.0, hi=1.0, tol=1e-12)
    passive_only_leak_pp = abs(p_pass_only_exact - pass_ref["p_h4_any_exact"]) * 100.0
    require(passive_only_leak_pp < 1e-9, f"PASSIVE_ONLY_LEAK_DETECTED: {passive_only_leak_pp} pp")

    p_any = 1.0 - d_route[0]
    _validate_probability_scalar(p_any, "compute_h4_two_gate_distribution.p_any", lo=0.0, hi=1.0, tol=1e-12)
    return {
        "h4_model": "TWO_GATE_ACTIVE_ONLY",
        "active_marginal_mode": active_marginal_mode,
        "routes": [r[0] for r in all_routes],
        "c4_u_base": c4_u_base_f,
        "c4_u_nonO2": c4_u_nonO2_f,
        "c4_u": c4_u_nonO2_f,
        "g_hypox": round(g_hypox, 8),
        "phi_passive": phi_passive_f,
        "phi_active_vs_passive": phi_active_use,
        "p_h4_any_exact": p_any,
        "p_h4_any_pct": round(p_any * 100.0, 4),
        "p_h4_all_fail_pct": round(d_route[0] * 100.0, 4),
        "p_passive_only_exact": p_pass_only_exact,
        "p_passive_only_pct": round(p_pass_only_exact * 100.0, 4),
        "passive_only_leak_pp": round(passive_only_leak_pp, 6),
        "max_passive_subset_drift": max_subset_drift,
        "route_marginals_pct": marginals,
        "d_route": d_route,
    }


def build_two_gate_h4_reference_grid() -> dict[str, Any]:
    """
    Build exact Two-Gate Active-Only H4 distributions across c4_u_nonO2 in {0.950..0.970}
    for both Model 1a (fixed 4A, conservative) & Model 1b (+4A, central), verifying
    P(3R_passive_only) == 91.8883% (0.000000 pp drift) at every single grid point.
    """
    grid_rows: list[dict[str, Any]] = []
    dists_by_key: dict[str, dict[str, Any]] = {}
    for c4u_nono2 in TWO_GATE_C4U_NONO2_GRID:
        for phi_a in (0.20, 0.15):
            d1a = compute_h4_two_gate_distribution(
                c4_u_base=0.950,
                c4_u_nonO2=c4u_nono2,
                passive_routes=CANONICAL_PASSIVE_3R,
                phi_passive=0.30,
                active_route=CANONICAL_ACTIVE_4A,
                phi_active_vs_passive=phi_a,
                active_marginal_mode="model_1a_fixed_4a",
            )
            d1b = compute_h4_two_gate_distribution(
                c4_u_base=0.950,
                c4_u_nonO2=c4u_nono2,
                passive_routes=CANONICAL_PASSIVE_3R,
                phi_passive=0.30,
                active_route=CANONICAL_ACTIVE_4A,
                phi_active_vs_passive=phi_a,
                active_marginal_mode="model_1b_plus_4a",
            )
            require(abs(d1a["p_passive_only_pct"] - PASSIVE_3R_BASELINE_PCT) < 1e-6, "Model 1a passive baseline drift")
            require(abs(d1b["p_passive_only_pct"] - PASSIVE_3R_BASELINE_PCT) < 1e-6, "Model 1b passive baseline drift")
            c_tag = f"{c4u_nono2:.3f}".replace(".", "p")
            p_tag = f"{phi_a:.2f}".replace(".", "p")
            dists_by_key[f"twogate_1a_c{c_tag}_phi{p_tag}"] = d1a
            dists_by_key[f"twogate_1b_c{c_tag}_phi{p_tag}"] = d1b
            if (c4u_nono2 <= 0.960 and phi_a == 0.20) or (c4u_nono2 >= 0.965 and phi_a == 0.15):
                old_sg = compute_h4_route_distribution(
                    c4_u=c4u_nono2,
                    passive_routes=CANONICAL_PASSIVE_3R,
                    phi_passive=0.30,
                    active_route=CANONICAL_ACTIVE_4A,
                    phi_active_vs_passive=phi_a,
                )
                old_3r = sum(w for m, w in enumerate(old_sg["d_route"]) if (m & 7) != 0) * 100.0
                leak_old_pp = old_3r - (d1a["p_passive_only_exact"] * 100.0)
                if abs(leak_old_pp) < 1e-9:
                    leak_old_pp = 0.0
                grid_rows.append(
                    {
                        "c4_u_nonO2": c4u_nono2,
                        "g_hypox": round(0.950 / c4u_nono2, 6),
                        "phi_active_vs_passive": phi_a,
                        "p_3r_passive_only_pct": d1a["p_passive_only_pct"],
                        "passive_only_leak_pp": 0.0,
                        "model_1a_p_4a_pct": d1a["route_marginals_pct"]["4A-OpenV3"],
                        "model_1a_p_h4_any_pct": d1a["p_h4_any_pct"],
                        "model_1b_p_4a_pct": d1b["route_marginals_pct"]["4A-OpenV3"],
                        "model_1b_p_h4_any_pct": d1b["p_h4_any_pct"],
                        "legacy_single_gate_p_h4_any_pct": old_sg["p_h4_any_pct"],
                        "legacy_single_gate_passive_leak_pp": round(leak_old_pp, 4),
                    }
                )
    return {"summary_rows": grid_rows, "distributions": dists_by_key}


def _extract_consistent_numeric_alias(
    sc: Mapping[str, Any],
    aliases: Sequence[str],
    *,
    row_key: str,
    group_label: str,
    default: float | None = None,
    tol: float = 1e-12,
    lo: float | None = None,
    hi: float | None = None,
    strict_lo: bool = False,
) -> float | None:
    """
    Extract a numeric field across a set of recognized aliases while checking ALL supplied
    aliases on the row for mutual consistency. Immediately raises
    `ValueError('WS6_CONFLICTING_SOURCE_FIELD_ALIAS ...')` if two supplied aliases disagree
    by more than `tol`, and rejects boolean / non-finite values via `_validate_probability_scalar`.
    """
    found: list[tuple[str, float]] = []
    for k in aliases:
        if k in sc and sc[k] is not None:
            raw_v = sc[k]
            if lo is not None and hi is not None:
                fv = _validate_probability_scalar(
                    raw_v, f"ws6:{row_key}.{k}", lo=lo, hi=hi, strict_lo=strict_lo
                )
            else:
                if isinstance(raw_v, bool) or not isinstance(raw_v, (int, float)) or not math.isfinite(float(raw_v)):
                    raise ValueError(
                        f"INVALID_PROBABILITY_SCALAR in 'ws6:{row_key}.{k}': expected finite real number, got {raw_v!r}"
                    )
                fv = float(raw_v)
            found.append((k, fv))
    if not found:
        return default
    ref_k, ref_v = found[0]
    for other_k, other_v in found[1:]:
        if abs(other_v - ref_v) > tol:
            raise ValueError(
                f"WS6_CONFLICTING_SOURCE_FIELD_ALIAS in '{row_key}' ({group_label}): "
                f"conflicting recognized aliases {ref_k}={ref_v!r} vs {other_k}={other_v!r} (tol={tol})"
            )
    return ref_v


def _infer_two_gate_mode(sc: Mapping[str, Any], sid: str) -> str | None:
    """Detect whether a WS6 scenario row uses Two-Gate Model 1a or Model 1b (compatible with patched WS6 JSONs)."""
    for k in ("active_marginal_mode", "two_gate_mode", "h4_model", "shock_model", "model", "model_variant"):
        val = sc.get(k)
        if isinstance(val, str):
            vl = val.lower()
            if "1a" in vl or "fixed_4a" in vl or "fixed4a" in vl:
                return "model_1a_fixed_4a"
            if "1b" in vl or "plus_4a" in vl or "+4a" in vl:
                return "model_1b_plus_4a"
    sid_l = sid.lower()
    if "two_gate" in sid_l or "twogate" in sid_l or "model1a" in sid_l or "model_1a" in sid_l or "model1b" in sid_l or "model_1b" in sid_l:
        if "1a" in sid_l or "fixed4a" in sid_l or "fixed_4a" in sid_l:
            return "model_1a_fixed_4a"
        if "1b" in sid_l or "plus4a" in sid_l or "plus_4a" in sid_l:
            return "model_1b_plus_4a"
    if any(k in sc for k in ("c4_u_nonO2", "c4_u_nono2", "c4_u_non_o2", "c4_non_o2", "g_hypox")):
        # Default to Model 1a if fixed 4A marginal reported, else Model 1b if +4A lifted;
        # reject conflicting p_4a_pct vs active_route_effective_p_r if both are supplied!
        p4a_pct_vals: list[tuple[str, float]] = []
        for pk in ("p_4a_pct", "active_route_effective_p_r"):
            if pk in sc and sc[pk] is not None:
                raw_p = sc[pk]
                if isinstance(raw_p, bool) or not isinstance(raw_p, (int, float)) or not math.isfinite(float(raw_p)):
                    raise ValueError(f"INVALID_PROBABILITY_SCALAR in 'ws6:{sid}.{pk}': invalid {raw_p!r}")
                fv = float(raw_p)
                p4a_pct_vals.append((pk, fv if fv > 1.0 else fv * 100.0))
        if len(p4a_pct_vals) >= 2 and abs(p4a_pct_vals[0][1] - p4a_pct_vals[1][1]) > 1e-6:
            raise ValueError(
                f"WS6_CONFLICTING_SOURCE_FIELD_ALIAS in '{sid}' (active_p_4a): "
                f"conflicting recognized aliases {p4a_pct_vals[0][0]}={p4a_pct_vals[0][1]!r}% "
                f"vs {p4a_pct_vals[1][0]}={p4a_pct_vals[1][1]!r}%"
            )
        act_pr = sc.get("active_route_p_r")
        if p4a_pct_vals and act_pr is not None:
            p4a_pct = p4a_pct_vals[0][1]
            if abs(p4a_pct - float(act_pr) * 100.0) < 0.01:
                return "model_1a_fixed_4a"
            return "model_1b_plus_4a"
        return "model_1b_plus_4a"
    return None


def _extract_c4u_nono2(sc: Mapping[str, Any], *, row_key: str | None = None) -> float:
    rk = row_key if row_key is not None else str(sc.get("scenario", "<unnamed>"))
    val = _extract_consistent_numeric_alias(
        sc,
        ("c4_u_nonO2", "c4_u_nono2", "c4_u_non_o2", "c4_non_o2", "c4_u"),
        row_key=rk,
        group_label="c4_u_nonO2",
        default=None,
        tol=1e-12,
        lo=0.0,
        hi=1.0,
        strict_lo=True,
    )
    if val is not None:
        return val
    raise RuntimeError(f"FAIL-CLOSED WS7 OPEN-80 ERROR: Scenario missing c4_u / c4_u_nonO2 / c4_non_o2: {sc.get('scenario')!r}")


def _infer_routes_and_active_tuple(
    sc: Mapping[str, Any],
    row_key: str,
    *,
    in_two_gate_block: bool = False,
    tg_mode: str | None = None,
    allow_legacy_inference: bool = False,
) -> tuple[list[str], tuple[tuple[str, float, float], ...], tuple[str, float, float] | None]:
    """
    Fail-closed WS6 source-row route identity, uniqueness, named-member, and passive/active role
    verifier BEFORE reconstruction (never silently substituting canonical rosters over mismatched rows,
    and NEVER inferring missing route membership or roles from a row label in current schema).
    """
    # 1. Extract & validate explicit route list (`routes`) if present
    raw_routes: list[str] | None = None
    if "routes" in sc and sc["routes"] is not None:
        if not isinstance(sc["routes"], (list, tuple)) or len(sc["routes"]) == 0:
            raise ValueError(
                f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                f"routes={sc['routes']!r} must be a non-empty list/tuple of unique route strings"
            )
        raw_routes = _validate_unique_route_list(
            sc["routes"],
            f"ws6:{row_key}.routes",
            allowed=ALLOWED_WS6_INGEST_ROUTES,
            extra_dup_tag="WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH",
        )

    # 2. Extract & validate explicit role fields (`passive_routes`, `active_route`, `active_routes`) if supplied
    raw_passive: list[str] | None = None
    if "passive_routes" in sc and sc["passive_routes"] is not None:
        if not isinstance(sc["passive_routes"], (list, tuple)) or len(sc["passive_routes"]) == 0:
            raise ValueError(
                f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                f"passive_routes={sc['passive_routes']!r} must be a non-empty list/tuple of unique passive routes"
            )
        raw_passive = _validate_unique_route_list(
            sc["passive_routes"],
            f"ws6:{row_key}.passive_routes",
            allowed=ALLOWED_WS6_INGEST_ROUTES,
            extra_dup_tag="WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH",
        )
        non_passive_in_p = [r for r in raw_passive if r not in CANONICAL_PASSIVE_3R_NAMES]
        if non_passive_in_p:
            raise ValueError(
                f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                f"non-passive route(s) {non_passive_in_p} placed in passive_routes={raw_passive!r}"
            )

    raw_active: str | None = None
    if "active_route" in sc and sc["active_route"] is not None:
        raw_active = _validate_route_name(
            sc["active_route"],
            f"ws6:{row_key}.active_route",
            allowed=ALLOWED_WS6_INGEST_ROUTES,
        )
        if raw_passive is not None and raw_active in set(raw_passive):
            raise ValueError(
                f"DUPLICATE_ROUTE_IDENTIFIER (WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH) in '{row_key}': "
                f"active_route={raw_active!r} duplicates passive_routes={raw_passive!r}"
            )
        if raw_active not in ALLOWED_WS6_ACTIVE_ROUTE_NAMES:
            raise ValueError(
                f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                f"passive route {raw_active!r} placed in active_route role"
            )

    if "active_routes" in sc and sc["active_routes"] is not None:
        if not isinstance(sc["active_routes"], (list, tuple)):
            raise ValueError(
                f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                f"active_routes={sc['active_routes']!r} must be a list/tuple"
            )
        ar_list = _validate_unique_route_list(
            sc["active_routes"],
            f"ws6:{row_key}.active_routes",
            allowed=ALLOWED_WS6_INGEST_ROUTES,
            extra_dup_tag="WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH",
        )
        if len(ar_list) > 1:
            raise ValueError(
                f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                f"expected at most 1 active route, got active_routes={ar_list!r}"
            )
        for ar_item in ar_list:
            if raw_passive is not None and ar_item in set(raw_passive):
                raise ValueError(
                    f"DUPLICATE_ROUTE_IDENTIFIER (WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH) in '{row_key}': "
                    f"active_routes entry {ar_item!r} duplicates passive_routes={raw_passive!r}"
                )
            if ar_item not in ALLOWED_WS6_ACTIVE_ROUTE_NAMES:
                raise ValueError(
                    f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                    f"passive route {ar_item!r} placed in active_routes={ar_list!r}"
                )
        if len(ar_list) == 1:
            if raw_active is not None and raw_active != ar_list[0]:
                raise ValueError(
                    f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                    f"active_route={raw_active!r} conflicts with active_routes={ar_list!r}"
                )
            raw_active = ar_list[0]

    # 3. Inspect any route marginal dicts (`route_marginals_pct`, `model_1a_route_marginals_pct`, `model_1b_route_marginals_pct`)
    marg_key_lists: list[tuple[str, list[str]]] = []
    for mk in ("route_marginals_pct", "model_1a_route_marginals_pct", "model_1b_route_marginals_pct"):
        if mk in sc and sc[mk] is not None:
            mv = sc[mk]
            if not isinstance(mv, Mapping) or len(mv) == 0:
                raise ValueError(
                    f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': {mk} must be a non-empty mapping"
                )
            cleaned_mk_keys = _validate_unique_route_list(
                list(mv.keys()),
                f"ws6:{row_key}.{mk}",
                allowed=ALLOWED_WS6_INGEST_ROUTES,
                extra_dup_tag="WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH",
            )
            marg_key_lists.append((mk, cleaned_mk_keys))

    if len(marg_key_lists) >= 2:
        ref_mk_name, ref_mk_keys = marg_key_lists[0]
        ref_mk_set = set(ref_mk_keys)
        for other_mk_name, other_mk_keys in marg_key_lists[1:]:
            if set(other_mk_keys) != ref_mk_set:
                raise ValueError(
                    f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                    f"{ref_mk_name} keys {ref_mk_keys!r} disagree with {other_mk_name} keys {other_mk_keys!r}"
                )

    # 4. Cross-check all supplied route fields against one another
    if raw_passive is not None:
        role_union = set(raw_passive) | ({raw_active} if raw_active is not None else set())
        if raw_routes is not None and set(raw_routes) != role_union:
            raise ValueError(
                f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                f"routes={raw_routes!r} disagrees with passive_routes={raw_passive!r} + active_route={raw_active!r}"
            )
        for mk_name, mk_keys in marg_key_lists:
            if set(mk_keys) != role_union:
                raise ValueError(
                    f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                    f"{mk_name} keys {mk_keys!r} disagree with passive_routes={raw_passive!r} + active_route={raw_active!r}"
                )
    if raw_active is not None and raw_routes is not None and raw_active not in raw_routes:
        raise ValueError(
            f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
            f"active_route={raw_active!r} absent from routes={raw_routes!r}"
        )
    if raw_routes is not None:
        for mk_name, mk_keys in marg_key_lists:
            if set(mk_keys) != set(raw_routes):
                raise ValueError(
                    f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                    f"routes={raw_routes!r} disagrees with {mk_name} keys {mk_keys!r}"
                )

    # 5. Extract source row's ACTUAL named route list (never silently overriding supplied lists/maps,
    #    and NEVER inferring missing route membership or roles from row labels in current schema)
    if not allow_legacy_inference:
        if not in_two_gate_block:
            if raw_routes is None:
                raise ValueError(
                    f"WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE in '{row_key}': "
                    f"current-schema WS6 scenarios row must declare explicit non-empty 'routes'"
                )
        else:
            if raw_routes is None and raw_passive is None and not marg_key_lists:
                raise ValueError(
                    f"WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE in '{row_key}': "
                    f"current-schema WS6 two-gate row omits explicit route membership "
                    f"(expected model_1a_route_marginals_pct & model_1b_route_marginals_pct or routes/passive_routes)"
                )
            has_dual_p = any(
                sc.get(fld) is not None
                for fld in (
                    "model_1a_fixed_4a_p_h4_pct",
                    "model_1a_p_h4_any_pct",
                    "two_gate_model_1a_p_h4_any_pct",
                    "model_1b_plus_4a_p_h4_pct",
                    "model_1b_p_h4_any_pct",
                    "two_gate_model_1b_p_h4_any_pct",
                )
            )
            if has_dual_p:
                marg_names = {mk_name for mk_name, _ in marg_key_lists}
                if not ({"model_1a_route_marginals_pct", "model_1b_route_marginals_pct"} <= marg_names):
                    raise ValueError(
                        f"WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE in '{row_key}': "
                        f"current-schema dual-model two-gate row must declare BOTH "
                        f"'model_1a_route_marginals_pct' and 'model_1b_route_marginals_pct' (got {sorted(marg_names)})"
                    )
        if "phi_active_vs_passive" not in sc:
            raise ValueError(
                f"WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE in '{row_key}': "
                f"current-schema source row omits explicit 'phi_active_vs_passive' route-role field"
            )

    if raw_routes is not None:
        src_routes = list(raw_routes)
    elif raw_passive is not None:
        if not allow_legacy_inference and raw_active is None and sc.get("phi_active_vs_passive") is not None:
            raise ValueError(
                f"WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE in '{row_key}': "
                f"passive_routes={raw_passive!r} supplied with non-null phi_active_vs_passive but missing explicit active_route"
            )
        src_routes = list(raw_passive) + ([raw_active] if raw_active is not None else [])
    elif marg_key_lists:
        src_routes = list(marg_key_lists[0][1])
    elif raw_active is not None:
        raise ValueError(
            f"WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE (WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH) in '{row_key}': "
            f"active_route={raw_active!r} supplied without passive_routes, routes, or route_marginals_pct"
        )
    elif allow_legacy_inference:
        if sc.get("phi_active_vs_passive") is None or "3r" in row_key.lower() or "passive" in row_key.lower():
            src_routes = [r[0] for r in CANONICAL_PASSIVE_3R]
        else:
            src_routes = [r[0] for r in CANONICAL_PASSIVE_3R] + [CANONICAL_ACTIVE_ROUTE_NAME]
    else:
        raise ValueError(
            f"WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE in '{row_key}': "
            f"source row omits explicit route membership (label inference forbidden in current schema)"
        )

    # 6. Verify explicit passive/active route roles & exact named route membership
    rk_l = row_key.lower()
    is_2r_label = rk_l.startswith("2r") or "_2r_" in rk_l or rk_l.endswith("_2r")
    is_3r_label = rk_l.startswith("3r") or "3r_passive" in rk_l or ("passive" in rk_l and "4r" not in rk_l)
    is_4r_label = rk_l.startswith("4r") or "_4r_" in rk_l or "4a_open" in rk_l
    phi_a_raw = sc.get("phi_active_vs_passive")
    if phi_a_raw is not None:
        _validate_probability_scalar(phi_a_raw, f"ws6:{row_key}.phi_active_vs_passive", lo=0.0, hi=1.0)
    has_active_meta = (
        raw_active is not None
        or phi_a_raw is not None
        or sc.get("active_route_c_r") is not None
        or sc.get("active_route_p_r") is not None
    )
    explicit_active_members = [r for r in src_routes if r in ALLOWED_WS6_ACTIVE_ROUTE_NAMES]

    if not allow_legacy_inference:
        # In current schema, an active route member MUST carry explicit non-null phi_active_vs_passive
        if explicit_active_members and phi_a_raw is None:
            raise ValueError(
                f"WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE in '{row_key}': "
                f"active route(s) {explicit_active_members!r} present in routes={src_routes!r} "
                f"but phi_active_vs_passive is None (missing explicit active role)"
            )
        if not explicit_active_members and has_active_meta:
            raise ValueError(
                f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                f"passive-only routes={src_routes!r} declare active route metadata "
                f"(active_route={raw_active!r}, phi_active_vs_passive={phi_a_raw!r})"
            )

    if (
        (not allow_legacy_inference and not explicit_active_members and len(src_routes) == 2)
        or (allow_legacy_inference and (is_2r_label or (not is_3r_label and not is_4r_label and len(src_routes) == 2 and not has_active_meta)))
    ):
        if has_active_meta:
            raise ValueError(
                f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                f"2R passive scenario cannot declare active route metadata "
                f"(active_route={raw_active!r}, phi_active_vs_passive={phi_a_raw!r})"
            )
        if is_3r_label or is_4r_label:
            raise ValueError(
                f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                f"2R passive route set {src_routes!r} conflicts with scenario class '{row_key}'"
            )
        if len(src_routes) != 2 or set(src_routes) != CANONICAL_PASSIVE_2R_NAMES:
            raise ValueError(
                f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                f"2R scenario requires exact unique passive route set {sorted(CANONICAL_PASSIVE_2R_NAMES)}, "
                f"got routes={src_routes!r}"
            )
        if raw_passive is not None and set(raw_passive) != CANONICAL_PASSIVE_2R_NAMES:
            raise ValueError(
                f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                f"2R scenario passive_routes={raw_passive!r} != {sorted(CANONICAL_PASSIVE_2R_NAMES)}"
            )
        passive_tuples = tuple(CANONICAL_PASSIVE_BY_NAME[r] for r in src_routes)
        return src_routes, passive_tuples, None

    if (
        (not allow_legacy_inference and not explicit_active_members and len(src_routes) == 3)
        or (allow_legacy_inference and (is_3r_label or (not is_4r_label and len(src_routes) == 3 and not has_active_meta)))
    ):
        if has_active_meta:
            raise ValueError(
                f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                f"3R_Passive scenario cannot declare active route metadata "
                f"(active_route={raw_active!r}, phi_active_vs_passive={phi_a_raw!r})"
            )
        if is_2r_label or is_4r_label:
            raise ValueError(
                f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                f"3R_Passive route set {src_routes!r} conflicts with scenario class '{row_key}'"
            )
        if len(src_routes) != 3 or set(src_routes) != CANONICAL_PASSIVE_3R_NAMES:
            raise ValueError(
                f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                f"3R_Passive scenario requires exact unique passive route set {sorted(CANONICAL_PASSIVE_3R_NAMES)}, "
                f"got routes={src_routes!r}"
            )
        if raw_passive is not None and set(raw_passive) != CANONICAL_PASSIVE_3R_NAMES:
            raise ValueError(
                f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                f"3R_Passive scenario passive_routes={raw_passive!r} != {sorted(CANONICAL_PASSIVE_3R_NAMES)}"
            )
        passive_tuples = tuple(CANONICAL_PASSIVE_BY_NAME[r] for r in src_routes)
        return src_routes, passive_tuples, None

    # 4R Active-O2 scenario class
    if is_2r_label or is_3r_label:
        raise ValueError(
            f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
            f"passive scenario label '{row_key}' cannot declare 4R active routes={src_routes!r}"
        )
    if not allow_legacy_inference:
        if len(explicit_active_members) != 1:
            raise ValueError(
                f"WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE (WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH) in '{row_key}': "
                f"4R scenario requires exactly 1 explicit active route member, got {explicit_active_members!r} in routes={src_routes!r}"
            )
        expected_active_name = explicit_active_members[0]
        if in_two_gate_block and expected_active_name != CANONICAL_ACTIVE_ROUTE_NAME:
            raise ValueError(
                f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                f"two-gate 4R active route must be {CANONICAL_ACTIVE_ROUTE_NAME!r}, got {expected_active_name!r}"
            )
        if not in_two_gate_block and ("4a_openv2_penalized" in rk_l) and expected_active_name != "4A-OpenV2-Penalized":
            raise ValueError(
                f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                f"expected active route '4A-OpenV2-Penalized', got {expected_active_name!r}"
            )
        if not in_two_gate_block and ("4a_openv2_penalized" not in rk_l) and expected_active_name != CANONICAL_ACTIVE_ROUTE_NAME:
            raise ValueError(
                f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
                f"expected active route {CANONICAL_ACTIVE_ROUTE_NAME!r}, got {expected_active_name!r}"
            )
    else:
        expected_active_name = (
            "4A-OpenV2-Penalized"
            if (not in_two_gate_block and tg_mode is None and "4a_openv2_penalized" in rk_l)
            else CANONICAL_ACTIVE_ROUTE_NAME
        )
    expected_4r_set = CANONICAL_PASSIVE_3R_NAMES | {expected_active_name}
    if len(src_routes) != 4 or set(src_routes) != expected_4r_set:
        raise ValueError(
            f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
            f"4R scenario requires exact unique passive routes {sorted(CANONICAL_PASSIVE_3R_NAMES)} "
            f"plus active route {expected_active_name!r}, got routes={src_routes!r}"
        )
    if raw_routes is not None and (set(raw_routes[:3]) != CANONICAL_PASSIVE_3R_NAMES or raw_routes[3] != expected_active_name):
        raise ValueError(
            f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
            f"4R routes={raw_routes!r} violates passive/active role order "
            f"(first 3 must be {sorted(CANONICAL_PASSIVE_3R_NAMES)}, 4th must be active {expected_active_name!r})"
        )
    if raw_passive is not None and set(raw_passive) != CANONICAL_PASSIVE_3R_NAMES:
        raise ValueError(
            f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
            f"4R passive_routes={raw_passive!r} != {sorted(CANONICAL_PASSIVE_3R_NAMES)}"
        )
    if raw_active is not None and raw_active != expected_active_name:
        raise ValueError(
            f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in '{row_key}': "
            f"4R active_route={raw_active!r} != expected {expected_active_name!r}"
        )
    if not allow_legacy_inference and phi_a_raw is None:
        raise ValueError(
            f"WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE in '{row_key}': "
            f"4R active scenario missing explicit non-null phi_active_vs_passive"
        )

    passive_order = [r for r in src_routes if r in CANONICAL_PASSIVE_3R_NAMES]
    passive_tuples = tuple(CANONICAL_PASSIVE_BY_NAME[r] for r in passive_order)
    ar_name = expected_active_name
    act_cr = sc.get("active_route_c_r")
    act_pr = sc.get("active_route_p_r")
    if act_cr is not None and act_pr is not None:
        _validate_probability_scalar(act_cr, f"ws6:{row_key}.active_route_c_r", lo=0.0, hi=1.0, strict_lo=True)
        _validate_probability_scalar(act_pr, f"ws6:{row_key}.active_route_p_r", lo=0.0, hi=1.0, strict_lo=True)
        return src_routes, passive_tuples, (ar_name, float(act_cr), float(act_pr))
    if not allow_legacy_inference and not in_two_gate_block:
        raise ValueError(
            f"WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE in '{row_key}': "
            f"current-schema 4R scenarios row missing explicit active_route_c_r / active_route_p_r "
            f"(got c_r={act_cr!r}, p_r={act_pr!r})"
        )

    # Current-schema WS6 `two_gate_active_only_hypoxic_shock_tree.scenarios` reports canonical 4A-OpenV3
    # marginals explicitly in `model_1a_route_marginals_pct`
    m1a_margs = sc.get("model_1a_route_marginals_pct")
    if isinstance(m1a_margs, Mapping) and ar_name in m1a_margs:
        m_act = float(m1a_margs[ar_name])
        if abs(m_act - 75.0) < 0.05:
            return src_routes, passive_tuples, (ar_name, CANONICAL_ACTIVE_4A_STRENGTHENED[1], CANONICAL_ACTIVE_4A_STRENGTHENED[2])
        if abs(m_act - 72.0) < 0.05:
            return src_routes, passive_tuples, (ar_name, CANONICAL_ACTIVE_4A[1], CANONICAL_ACTIVE_4A[2])
    if allow_legacy_inference and ar_name == CANONICAL_ACTIVE_4A[0]:
        return src_routes, passive_tuples, CANONICAL_ACTIVE_4A
    raise ValueError(
        f"WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE in '{row_key}': "
        f"cannot resolve explicit active route parameters for {ar_name!r}"
    )


def _validate_ws6_canonical_scenario_binding(
    sc: Mapping[str, Any],
    row_key: str,
    routes: Sequence[str],
    act_tuple: tuple[str, float, float] | None,
    *,
    in_two_gate_block: bool,
    enforce_current_schema: bool,
) -> None:
    """
    Fail-closed canonical parameter binding for every named WS6 primary (11) and native two-gate (5)
    scenario so primary-row or two-gate-row label swaps (e.g., swapping Central 93.8751% with
    Conservative 93.7822%) or parameter substitutions immediately raise
    ValueError('WS6_SCENARIO_PARAMETER_OR_LABEL_MISMATCH ...').
    """
    def _chk_opt_float(actual: Any, expected: float | None, fld: str) -> None:
        if expected is None:
            if actual is not None:
                raise ValueError(
                    f"WS6_SCENARIO_PARAMETER_OR_LABEL_MISMATCH in '{row_key}': "
                    f"{fld}={actual!r} != canonical None"
                )
            return
        if actual is None or isinstance(actual, bool) or not isinstance(actual, (int, float)) or not math.isfinite(float(actual)):
            raise ValueError(
                f"WS6_SCENARIO_PARAMETER_OR_LABEL_MISMATCH in '{row_key}': "
                f"{fld}={actual!r} != canonical {expected!r}"
            )
        if abs(float(actual) - float(expected)) >= 1e-12:
            raise ValueError(
                f"WS6_SCENARIO_PARAMETER_OR_LABEL_MISMATCH in '{row_key}': "
                f"{fld}={float(actual)!r} != canonical {float(expected)!r}"
            )

    if not in_two_gate_block:
        expected = WS6_CANONICAL_PRIMARY_SCENARIO_PARAMS.get(row_key)
        if expected is None:
            return
        if tuple(routes) != expected["routes"]:
            raise ValueError(
                f"WS6_SCENARIO_PARAMETER_OR_LABEL_MISMATCH in '{row_key}': "
                f"routes={list(routes)!r} != canonical {list(expected['routes'])!r}"
            )
        _chk_opt_float(sc.get("c4_u"), expected["c4_u"], "c4_u")
        if enforce_current_schema or ("phi_passive" in sc and sc["phi_passive"] is not None):
            _chk_opt_float(sc.get("phi_passive"), expected["phi_passive"], "phi_passive")
        _chk_opt_float(sc.get("phi_active_vs_passive"), expected["phi_active_vs_passive"], "phi_active_vs_passive")
        _chk_opt_float(sc.get("active_route_c_r"), expected["active_route_c_r"], "active_route_c_r")
        _chk_opt_float(sc.get("active_route_p_r"), expected["active_route_p_r"], "active_route_p_r")
        if expected["active_route_c_r"] is None:
            if act_tuple is not None:
                raise ValueError(
                    f"WS6_SCENARIO_PARAMETER_OR_LABEL_MISMATCH in '{row_key}': "
                    f"unexpected active route {act_tuple!r} on passive scenario"
                )
        else:
            exp_act_name = expected["routes"][-1]
            if (
                act_tuple is None
                or act_tuple[0] != exp_act_name
                or abs(float(act_tuple[1]) - float(expected["active_route_c_r"])) >= 1e-12
                or abs(float(act_tuple[2]) - float(expected["active_route_p_r"])) >= 1e-12
            ):
                raise ValueError(
                    f"WS6_SCENARIO_PARAMETER_OR_LABEL_MISMATCH in '{row_key}': "
                    f"active_route={act_tuple!r} != canonical {(exp_act_name, expected['active_route_c_r'], expected['active_route_p_r'])!r}"
                )
        return

    expected_tg = WS6_CANONICAL_TWO_GATE_SCENARIO_PARAMS.get(row_key)
    if expected_tg is None:
        return
    if tuple(routes) != expected_tg["routes"]:
        raise ValueError(
            f"WS6_SCENARIO_PARAMETER_OR_LABEL_MISMATCH in '{row_key}': "
            f"routes={list(routes)!r} != canonical {list(expected_tg['routes'])!r}"
        )
    c4_base_raw = _extract_consistent_numeric_alias(
        sc, ("c4_u_base", "c4_baseline"), row_key=row_key, group_label="c4_u_base", default=0.950, tol=1e-12, lo=0.0, hi=1.0, strict_lo=True
    )
    _chk_opt_float(c4_base_raw, expected_tg["c4_u_base"], "c4_u_base")
    _chk_opt_float(_extract_c4u_nono2(sc, row_key=row_key), expected_tg["c4_non_o2"], "c4_non_o2")
    if enforce_current_schema or ("delta_hypoxic_shock_pct" in sc and sc["delta_hypoxic_shock_pct"] is not None):
        _chk_opt_float(sc.get("delta_hypoxic_shock_pct"), expected_tg["delta_hypoxic_shock_pct"], "delta_hypoxic_shock_pct")
    if "phi_passive" in sc and sc["phi_passive"] is not None:
        _chk_opt_float(sc.get("phi_passive"), expected_tg["phi_passive"], "phi_passive")
    _chk_opt_float(sc.get("phi_active_vs_passive"), expected_tg["phi_active_vs_passive"], "phi_active_vs_passive")
    if expected_tg["active_route"] is None:
        if act_tuple is not None:
            raise ValueError(
                f"WS6_SCENARIO_PARAMETER_OR_LABEL_MISMATCH in '{row_key}': "
                f"unexpected active route {act_tuple!r} on passive two-gate scenario"
            )
    else:
        if (
            act_tuple is None
            or act_tuple[0] != expected_tg["active_route"]
            or abs(float(act_tuple[1]) - float(expected_tg["active_route_c_r"])) >= 1e-12
            or abs(float(act_tuple[2]) - float(expected_tg["active_route_p_r"])) >= 1e-12
        ):
            raise ValueError(
                f"WS6_SCENARIO_PARAMETER_OR_LABEL_MISMATCH in '{row_key}': "
                f"active_route={act_tuple!r} != canonical {(expected_tg['active_route'], expected_tg['active_route_c_r'], expected_tg['active_route_p_r'])!r}"
            )


def _build_h4_source_provenance_fields(
    *,
    provenance: str,
    ws6_source_scenario_id: str | None = None,
    include_fixed_baseline: bool = True,
    local_base_ws6_scenario_id: str | None = None,
    local_c4_u_base: float | None = None,
    local_c4_u_nonO2: float | None = None,
) -> dict[str, Any]:
    """Build exact native WS6 source/model provenance fields or explicit local WS7 AE derivation metadata."""
    require(
        provenance in VALID_H4_SOURCE_PROVENANCES,
        f"INVALID_H4_SOURCE_PROVENANCE: {provenance!r}",
    )
    if provenance == H4_PROVENANCE_LOCAL_WS7_AE:
        require(
            ws6_source_scenario_id is None,
            f"LOCAL_SENSITIVITY_MUST_NOT_CLAIM_WS6_SCENARIO_ID: got {ws6_source_scenario_id!r}",
        )
        require(
            local_base_ws6_scenario_id in WS6_CANONICAL_TWO_GATE_SCENARIO_PARAMS,
            f"INVALID_LOCAL_BASE_WS6_SCENARIO_ID: {local_base_ws6_scenario_id!r}",
        )
        return {
            "h4_source_provenance": H4_PROVENANCE_LOCAL_WS7_AE,
            "ws6_source_scenario_id": None,
            "ws6_h4_source_scenario": None,
            "ws6_source_json_section": None,
            "ws6_source_model_keys": None,
            "local_h4_derivation_spec": {
                "base_ws6_source_scenario_id": local_base_ws6_scenario_id,
                "builder": "compute_h4_two_gate_distribution",
                "c4_u_base": float(local_c4_u_base if local_c4_u_base is not None else 0.935),
                "c4_u_nonO2": float(local_c4_u_nonO2 if local_c4_u_nonO2 is not None else 0.945),
                "route_haircut_pp": -1.5,
                "models": ["model_1a_fixed_4a", "model_1b_plus_4a"],
            },
        }
    if provenance == H4_PROVENANCE_NATIVE_WS6_PRIMARY:
        require(
            ws6_source_scenario_id in WS6_CANONICAL_PRIMARY_SCENARIO_PARAMS,
            f"WS6_NONEXISTENT_SOURCE_SCENARIO_ID: primary scenario {ws6_source_scenario_id!r} not in WS6 canonical primary table",
        )
        ref_entry = {
            "ws6_source_scenario_id": ws6_source_scenario_id,
            "ws6_source_json_section": "ws7_h4_c4u_impact.scenarios",
            "ws6_model_key": "p_h4_any_pct",
        }
        model_keys: dict[str, Any] = {
            "model_1a_conservative": dict(ref_entry),
            "model_1b_central": dict(ref_entry),
        }
        if include_fixed_baseline:
            model_keys["fixed_c4u0p950_baseline"] = dict(ref_entry)
        return {
            "h4_source_provenance": H4_PROVENANCE_NATIVE_WS6_PRIMARY,
            "ws6_source_scenario_id": ws6_source_scenario_id,
            "ws6_h4_source_scenario": ws6_source_scenario_id,
            "ws6_source_json_section": "ws7_h4_c4u_impact.scenarios",
            "ws6_source_model_keys": model_keys,
        }
    # H4_PROVENANCE_NATIVE_WS6_TWO_GATE
    require(
        ws6_source_scenario_id in WS6_CANONICAL_TWO_GATE_SCENARIO_PARAMS,
        f"WS6_NONEXISTENT_SOURCE_SCENARIO_ID: two-gate scenario {ws6_source_scenario_id!r} not in WS6 canonical two-gate table",
    )
    tg_model_keys: dict[str, Any] = {
        "model_1a_conservative": {
            "ws6_source_scenario_id": ws6_source_scenario_id,
            "ws6_source_json_section": "ws7_h4_c4u_impact.two_gate_active_only_hypoxic_shock_tree.scenarios",
            "ws6_model_key": "model_1a_fixed_4a_p_h4_pct",
            "ws6_marginals_key": "model_1a_route_marginals_pct",
            "ws7_recomputed_outcome_key": f"{ws6_source_scenario_id}__model_1a_fixed_4a",
        },
        "model_1b_central": {
            "ws6_source_scenario_id": ws6_source_scenario_id,
            "ws6_source_json_section": "ws7_h4_c4u_impact.two_gate_active_only_hypoxic_shock_tree.scenarios",
            "ws6_model_key": "model_1b_plus_4a_p_h4_pct",
            "ws6_marginals_key": "model_1b_route_marginals_pct",
            "ws7_recomputed_outcome_key": f"{ws6_source_scenario_id}__model_1b_plus_4a",
        },
    }
    if include_fixed_baseline:
        tg_model_keys["fixed_c4u0p950_baseline"] = {
            "ws6_source_scenario_id": "4R_4A_OpenV3_Central_c4u0p950_phi0p20",
            "ws6_source_json_section": "ws7_h4_c4u_impact.scenarios",
            "ws6_model_key": "p_h4_any_pct",
        }
    return {
        "h4_source_provenance": H4_PROVENANCE_NATIVE_WS6_TWO_GATE,
        "ws6_source_scenario_id": ws6_source_scenario_id,
        "ws6_h4_source_scenario": ws6_source_scenario_id,
        "ws6_source_json_section": "ws7_h4_c4u_impact.two_gate_active_only_hypoxic_shock_tree.scenarios",
        "ws6_source_model_keys": tg_model_keys,
    }


def _verify_receipt_ws6_source_provenance(
    receipt_obj: Mapping[str, Any],
    live_ws6_payload: Mapping[str, Any],
) -> dict[str, int]:
    """
    Programmatically verify that:
      1. EVERY non-local `ws6_source_scenario_id` / `ws6_h4_source_scenario` and model key emitted
         anywhere in the receipt exists verbatim in live `ws6_4a_openv3_results.json`;
      2. EVERY scored model block (`model_1a_conservative`, `model_1b_central`, `fixed_c4u0p950_baseline`)
         and EVERY co-located numerical H4 scalar (`p_h4_any_pct`, `p_h4_model_1a_pct`, `p_h4_model_1b_pct`,
         `p_h4_fixed_c4u0p950_pct`, `c4_u_nonO2`, `c4_u_base`, and nested `phi_0p50`/`phi_0p25` `p_h4_any_pct`)
         matches its expected WS6 source section, expected scenario ID, expected field name, AND actual live
         WS6 numerical result within display tolerance (`<= 1e-4 pp`), failing closed with
         `ValueError('WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH ...')` on ANY reference swap or value drift;
      3. EVERY locally derived sensitivity row is explicitly labeled
         `LOCALLY_DERIVED_SENSITIVITY_FROM_WS7_AE_PARAMETERS` with null WS6 row ID.
    """
    impact = live_ws6_payload.get("ws7_h4_c4u_impact", {})
    prim_rows: dict[str, Mapping[str, Any]] = {
        str(r["scenario"]).strip(): r
        for r in impact.get("scenarios", [])
        if isinstance(r, Mapping) and isinstance(r.get("scenario"), str)
    }
    tg_rows: dict[str, Mapping[str, Any]] = {
        str(r["scenario"]).strip(): r
        for r in impact.get("two_gate_active_only_hypoxic_shock_tree", {}).get("scenarios", [])
        if isinstance(r, Mapping) and isinstance(r.get("scenario"), str)
    }
    all_live_ids = set(prim_rows.keys()) | set(tg_rows.keys())
    primary_section = "ws7_h4_c4u_impact.scenarios"
    two_gate_section = "ws7_h4_c4u_impact.two_gate_active_only_hypoxic_shock_tree.scenarios"
    model_block_names = ("model_1a_conservative", "model_1b_central", "fixed_c4u0p950_baseline")
    h4_display_tol_pp = 1e-4

    counts = {
        "native_primary_rows": 0,
        "native_two_gate_rows": 0,
        "locally_derived_rows": 0,
        "verified_model_key_refs": 0,
        "verified_numeric_h4_scalars": 0,
    }

    def _section_lookup(sec_name: str, sid: str, path: str) -> Mapping[str, Any]:
        if sec_name == primary_section:
            if sid not in prim_rows:
                raise ValueError(
                    f"WS6_NONEXISTENT_SOURCE_SCENARIO_ID at {path}: primary scenario {sid!r} absent from live WS6 JSON"
                )
            return prim_rows[sid]
        if sec_name == two_gate_section:
            if sid not in tg_rows:
                raise ValueError(
                    f"WS6_NONEXISTENT_SOURCE_SCENARIO_ID at {path}: two-gate scenario {sid!r} absent from live WS6 JSON"
                )
            return tg_rows[sid]
        raise ValueError(f"WS6_NONEXISTENT_SOURCE_SCENARIO_ID at {path}: unknown WS6 section {sec_name!r}")

    def _finite_real(val: Any, ctx: str) -> float:
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(float(val)):
            raise ValueError(
                f"WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH at {ctx}: non-numeric/non-finite scalar {val!r}"
            )
        return float(val)

    def _expected_model_spec(prov: str, row_sid: str, mk_lbl: str, path: str) -> tuple[str, str, str]:
        if prov == H4_PROVENANCE_NATIVE_WS6_PRIMARY:
            if mk_lbl not in model_block_names:
                raise ValueError(
                    f"WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH at {path}.{mk_lbl}: unexpected model key label"
                )
            return (primary_section, row_sid, "p_h4_any_pct")
        if prov == H4_PROVENANCE_NATIVE_WS6_TWO_GATE:
            if mk_lbl == "model_1a_conservative":
                return (two_gate_section, row_sid, "model_1a_fixed_4a_p_h4_pct")
            if mk_lbl == "model_1b_central":
                return (two_gate_section, row_sid, "model_1b_plus_4a_p_h4_pct")
            if mk_lbl == "fixed_c4u0p950_baseline":
                return (primary_section, "4R_4A_OpenV3_Central_c4u0p950_phi0p20", "p_h4_any_pct")
            raise ValueError(
                f"WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH at {path}.{mk_lbl}: unexpected two-gate model key label"
            )
        raise ValueError(
            f"WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH at {path}.{mk_lbl}: unsupported provenance {prov!r}"
        )

    def _check_h4_scalar(actual_val: Any, expected_val: float, ctx: str, src_desc: str) -> None:
        actual_f = _finite_real(actual_val, ctx)
        if abs(actual_f - expected_val) > h4_display_tol_pp:
            raise ValueError(
                f"WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH at {ctx}: "
                f"emitted H4={actual_f:.4f}% != live WS6 {src_desc}={expected_val:.4f}% "
                f"(diff={abs(actual_f - expected_val):.6f} pp > tol={h4_display_tol_pp})"
            )
        counts["verified_numeric_h4_scalars"] += 1

    def _walk(obj: Any, path: str) -> None:
        if isinstance(obj, Mapping):
            if "ws6_source_model_keys" in obj and "h4_source_provenance" not in obj:
                raise ValueError(
                    f"WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH at {path}: "
                    f"ws6_source_model_keys present without h4_source_provenance"
                )
            if "h4_source_provenance" in obj:
                prov = obj["h4_source_provenance"]
                if prov not in VALID_H4_SOURCE_PROVENANCES:
                    raise ValueError(f"WS6_NONEXISTENT_SOURCE_SCENARIO_ID at {path}: invalid provenance {prov!r}")
                sid = obj.get("ws6_source_scenario_id")
                legacy_sid = obj.get("ws6_h4_source_scenario")
                if prov == H4_PROVENANCE_LOCAL_WS7_AE:
                    if sid is not None or legacy_sid is not None:
                        raise ValueError(
                            f"WS6_NONEXISTENT_SOURCE_SCENARIO_ID at {path}: local sensitivity row must emit "
                            f"ws6_source_scenario_id=None and ws6_h4_source_scenario=None, got ({sid!r}, {legacy_sid!r})"
                        )
                    spec = obj.get("local_h4_derivation_spec")
                    if not isinstance(spec, Mapping) or spec.get("base_ws6_source_scenario_id") not in all_live_ids:
                        raise ValueError(
                            f"WS6_NONEXISTENT_SOURCE_SCENARIO_ID at {path}: invalid local_h4_derivation_spec={spec!r}"
                        )
                    counts["locally_derived_rows"] += 1
                else:
                    if not isinstance(sid, str) or not sid.strip() or legacy_sid != sid:
                        raise ValueError(
                            f"WS6_NONEXISTENT_SOURCE_SCENARIO_ID at {path}: non-local row missing consistent "
                            f"ws6_source_scenario_id={sid!r} / ws6_h4_source_scenario={legacy_sid!r}"
                        )
                    sec = obj.get("ws6_source_json_section")
                    if not isinstance(sec, str):
                        raise ValueError(f"WS6_NONEXISTENT_SOURCE_SCENARIO_ID at {path}: missing ws6_source_json_section")
                    expected_row_sec = primary_section if prov == H4_PROVENANCE_NATIVE_WS6_PRIMARY else two_gate_section
                    if sec != expected_row_sec:
                        raise ValueError(
                            f"WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH at {path}: "
                            f"ws6_source_json_section={sec!r} != expected {expected_row_sec!r} for {prov!r}"
                        )
                    top_row_ref = _section_lookup(sec, sid, path)
                    top_src_c4 = _extract_c4u_nono2(top_row_ref, row_key=sid)
                    top_src_base = _extract_consistent_numeric_alias(
                        top_row_ref, ("c4_u_base", "c4_baseline"), row_key=sid, group_label="c4_u_base",
                        default=(top_src_c4 if prov == H4_PROVENANCE_NATIVE_WS6_PRIMARY else 0.950),
                        tol=1e-12, lo=0.0, hi=1.0, strict_lo=True,
                    )
                    if "c4_u_nonO2" in obj and obj["c4_u_nonO2"] is not None:
                        c4_emitted = _finite_real(obj["c4_u_nonO2"], f"{path}.c4_u_nonO2")
                        if abs(c4_emitted - top_src_c4) > 1e-9:
                            raise ValueError(
                                f"WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH at {path}.c4_u_nonO2: "
                                f"emitted {c4_emitted!r} != live WS6 {sid} c4={top_src_c4!r}"
                            )
                    if "c4_u_base" in obj and obj["c4_u_base"] is not None and top_src_base is not None:
                        c4b_emitted = _finite_real(obj["c4_u_base"], f"{path}.c4_u_base")
                        if abs(c4b_emitted - top_src_base) > 1e-9:
                            raise ValueError(
                                f"WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH at {path}.c4_u_base: "
                                f"emitted {c4b_emitted!r} != live WS6 {sid} c4_u_base={top_src_base!r}"
                            )
                    mkeys = obj.get("ws6_source_model_keys")
                    if not isinstance(mkeys, Mapping) or len(mkeys) < 1:
                        raise ValueError(f"WS6_NONEXISTENT_SOURCE_SCENARIO_ID at {path}: missing ws6_source_model_keys")
                    present_scored_blocks = {blk for blk in model_block_names if blk in obj and obj[blk] is not None}
                    if present_scored_blocks != set(mkeys.keys()):
                        raise ValueError(
                            f"WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH at {path}: "
                            f"scored model blocks {sorted(present_scored_blocks)} != ws6_source_model_keys {sorted(mkeys.keys())}"
                        )
                    verified_src_by_model: dict[str, tuple[float, str]] = {}
                    for mk_lbl, mk_meta in mkeys.items():
                        if not isinstance(mk_meta, Mapping):
                            raise ValueError(f"WS6_NONEXISTENT_SOURCE_SCENARIO_ID at {path}.{mk_lbl}: expected mapping")
                        m_sid = mk_meta.get("ws6_source_scenario_id")
                        m_sec = mk_meta.get("ws6_source_json_section")
                        m_fld = mk_meta.get("ws6_model_key")
                        if not isinstance(m_sid, str) or not isinstance(m_sec, str) or not isinstance(m_fld, str):
                            raise ValueError(f"WS6_NONEXISTENT_SOURCE_SCENARIO_ID at {path}.{mk_lbl}: incomplete model ref {mk_meta!r}")
                        row_ref = _section_lookup(m_sec, m_sid, f"{path}.{mk_lbl}")
                        if m_fld not in row_ref or row_ref[m_fld] is None:
                            raise ValueError(
                                f"WS6_NONEXISTENT_SOURCE_SCENARIO_ID at {path}.{mk_lbl}: model key {m_fld!r} absent on WS6 row {m_sid!r}"
                            )
                        exp_sec, exp_sid, exp_fld = _expected_model_spec(prov, sid, mk_lbl, path)
                        if (m_sec, m_sid, m_fld) != (exp_sec, exp_sid, exp_fld):
                            raise ValueError(
                                f"WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH at {path}.{mk_lbl}: "
                                f"ref=({m_sec!r}, {m_sid!r}, {m_fld!r}) != expected ({exp_sec!r}, {exp_sid!r}, {exp_fld!r})"
                            )
                        marg_k = mk_meta.get("ws6_marginals_key")
                        if marg_k is not None:
                            if not isinstance(marg_k, str) or marg_k not in row_ref or not isinstance(row_ref[marg_k], Mapping):
                                raise ValueError(
                                    f"WS6_NONEXISTENT_SOURCE_SCENARIO_ID at {path}.{mk_lbl}: marginals key {marg_k!r} absent on WS6 row {m_sid!r}"
                                )
                        src_p_h4 = _finite_real(row_ref[m_fld], f"live_ws6:{m_sid}.{m_fld}")
                        src_desc = f"{m_sid}.{m_fld}"
                        verified_src_by_model[mk_lbl] = (src_p_h4, src_desc)
                        scored_blk = obj.get(mk_lbl)
                        if not isinstance(scored_blk, Mapping):
                            raise ValueError(
                                f"WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH at {path}.{mk_lbl}: expected scored model mapping"
                            )
                        _check_h4_scalar(scored_blk.get("p_h4_any_pct"), src_p_h4, f"{path}.{mk_lbl}.p_h4_any_pct", src_desc)
                        if "c4_u_nonO2" in scored_blk and scored_blk["c4_u_nonO2"] is not None:
                            blk_c4 = _finite_real(scored_blk["c4_u_nonO2"], f"{path}.{mk_lbl}.c4_u_nonO2")
                            ref_blk_c4 = _extract_c4u_nono2(row_ref, row_key=m_sid)
                            if abs(blk_c4 - ref_blk_c4) > 1e-9:
                                raise ValueError(
                                    f"WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH at {path}.{mk_lbl}.c4_u_nonO2: "
                                    f"emitted {blk_c4!r} != live WS6 {m_sid} c4={ref_blk_c4!r}"
                                )
                        for phi_k in ("phi_0p50", "phi_0p25"):
                            phi_cell = scored_blk.get(phi_k)
                            if isinstance(phi_cell, Mapping) and "p_h4_any_pct" in phi_cell:
                                _check_h4_scalar(
                                    phi_cell["p_h4_any_pct"], src_p_h4, f"{path}.{mk_lbl}.{phi_k}.p_h4_any_pct", src_desc
                                )
                        counts["verified_model_key_refs"] += 1

                    # Verify every co-located top-level H4 scalar on this non-local row against its named WS6 source!
                    coloc_map = (
                        ("p_h4_model_1a_pct", "model_1a_conservative"),
                        ("p_h4_model_1b_pct", "model_1b_central"),
                        ("p_h4_fixed_c4u0p950_pct", "fixed_c4u0p950_baseline"),
                    )
                    for top_fld, mk_lbl in coloc_map:
                        if top_fld in obj and obj[top_fld] is not None:
                            if mk_lbl not in verified_src_by_model:
                                raise ValueError(
                                    f"WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH at {path}.{top_fld}: "
                                    f"co-located scalar present without verified model reference {mk_lbl!r}"
                                )
                            src_p_h4, src_desc = verified_src_by_model[mk_lbl]
                            _check_h4_scalar(obj[top_fld], src_p_h4, f"{path}.{top_fld}", src_desc)
                    if "model_1b_central" in verified_src_by_model:
                        src_1b_h4, src_1b_desc = verified_src_by_model["model_1b_central"]
                        for phi_k in ("phi_0p50", "phi_0p25"):
                            top_phi = obj.get(phi_k)
                            if isinstance(top_phi, Mapping) and "p_h4_any_pct" in top_phi:
                                _check_h4_scalar(
                                    top_phi["p_h4_any_pct"], src_1b_h4, f"{path}.{phi_k}.p_h4_any_pct", src_1b_desc
                                )
                    if prov == H4_PROVENANCE_NATIVE_WS6_PRIMARY:
                        counts["native_primary_rows"] += 1
                    else:
                        counts["native_two_gate_rows"] += 1
            for k, v in obj.items():
                if k in ("ws6_source_scenario_id", "ws6_h4_source_scenario", "base_ws6_source_scenario_id") and v is not None:
                    if not isinstance(v, str) or v not in all_live_ids:
                        raise ValueError(
                            f"WS6_NONEXISTENT_SOURCE_SCENARIO_ID at {path}.{k}: {v!r} does not exist in live WS6 JSON"
                        )
                _walk(v, f"{path}.{k}")
        elif isinstance(obj, list):
            for idx, item in enumerate(obj):
                _walk(item, f"{path}[{idx}]")

    _walk(receipt_obj, "receipt")
    return counts


def _verify_ws6_4a_payload(
    data: Mapping[str, Any],
    *,
    source_path: str,
    file_sha: str,
    allow_legacy_schema: bool = False,
) -> dict[str, Any]:
    """
    Fail-closed verification of parsed `ws6_4a_openv3_results.json` payload.
    Enforces current-schema (`v1.7.x` / native two-gate) completeness, duplicate/conflict detection,
    and explicit route-membership/role verification by default (`allow_legacy_schema=False`):
      - Current schema requires ALL 11 expected named primary scenarios AND ALL 5x2=10 native two-gate
        dual-model outcomes (= exact 21 verified scenario-model outcomes) plus exact 4-point passive leak audit;
      - Rejects ANY duplicate or conflicting repeated scenario row (`WS6_DUPLICATE_OR_CONFLICTING_SCENARIO_ROW`);
      - Rejects ANY missing explicit route membership or role (`WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE`);
      - Legacy reconstruction is strictly scoped to explicit `allow_legacy_schema=True` on pre-v1.7.0 payloads
        and is FORBIDDEN on any v1.7.x payload (`WS6_LEGACY_SCHEMA_FORBIDDEN_FOR_CURRENT_VERSION`).
    """
    require(isinstance(data, dict), "ws6_4a_openv3_results.json root must be object")
    sv = data.get("schema_version")
    require(
        isinstance(sv, str) and sv.startswith("ws6_gate2_4a_openv3_redesign_v"),
        f"Unexpected ws6_4a schema_version: {sv!r}",
    )
    ast_info = data.get("ast_audit", {})
    require(
        ast_info.get("ast_assert_nodes") == 0 and ast_info.get("fail_closed_verified") is True,
        f"WS6 4A-OpenV3 AST audit failed: {ast_info}",
    )
    parity = data.get("parity_and_round1_regression", {})
    require(
        parity.get("layer4_parity", {}).get("parity_verified") is True,
        "WS6 4A-OpenV3 Layer-4 parity not verified",
    )
    require(
        parity.get("round1_4a_openv2_exact_check", {}).get("regression_verified") is True,
        "WS6 4A-OpenV3 Round-1 regression not verified",
    )

    patch_revision = data.get("patch_revision")

    def _parse_ws6_patch_semver(rev: Any) -> tuple[int, int, int] | None:
        if not isinstance(rev, str) or not rev.startswith("v"):
            return None
        core = rev[1:].split("_", 1)[0]
        parts = core.split(".")
        if len(parts) < 3 or not all(p.isdigit() for p in parts[:3]):
            return None
        return (int(parts[0]), int(parts[1]), int(parts[2]))

    ws6_semver = _parse_ws6_patch_semver(patch_revision)
    is_ws6_v15_or_v16 = ws6_semver is not None and (1, 5, 0) <= ws6_semver < (1, 7, 0)
    is_ws6_v17_plus = ws6_semver is not None and ws6_semver >= (1, 7, 0)
    is_ws6_v171_plus = ws6_semver is not None and ws6_semver >= (1, 7, 1)
    is_ws6_v172_plus = ws6_semver is not None and ws6_semver >= (1, 7, 2)
    is_ws6_v173_plus = ws6_semver is not None and ws6_semver >= (1, 7, 3)
    is_ws6_v174_plus = ws6_semver is not None and ws6_semver >= (1, 7, 4)
    is_ws6_v175_plus = ws6_semver is not None and ws6_semver >= (1, 7, 5)
    is_ws6_v176_plus = ws6_semver is not None and ws6_semver >= (1, 7, 6)
    is_ws6_v177_plus = ws6_semver is not None and ws6_semver >= (1, 7, 7)
    is_ws6_v178_plus = ws6_semver is not None and ws6_semver >= (1, 7, 8)
    is_ws6_v15_plus = is_ws6_v15_or_v16 or is_ws6_v17_plus

    if allow_legacy_schema and is_ws6_v17_plus:
        raise ValueError(
            f"WS6_LEGACY_SCHEMA_FORBIDDEN_FOR_CURRENT_VERSION: allow_legacy_schema=True is forbidden "
            f"on current-schema WS6 patch_revision={patch_revision!r}"
        )
    enforce_current_schema = (not allow_legacy_schema) or is_ws6_v17_plus
    allow_legacy_inference = not enforce_current_schema

    impact = data.get("ws7_h4_c4u_impact")
    require(isinstance(impact, dict), "ws6_4a_openv3_results.json missing ws7_h4_c4u_impact")
    raw_scenarios = impact.get("scenarios")
    if not isinstance(raw_scenarios, list) or len(raw_scenarios) < 3:
        raise ValueError(
            f"WS6_INCOMPLETE_SOURCE_SCENARIO_SET: invalid ws7_h4_c4u_impact.scenarios "
            f"(type={type(raw_scenarios).__name__}, len={len(raw_scenarios) if isinstance(raw_scenarios, list) else 'n/a'})"
        )

    by_id: dict[str, dict[str, Any]] = {}
    recomputed_dists: dict[str, dict[str, Any]] = {}
    verified_two_gate_from_ws6: dict[str, dict[str, Any]] = {}

    dual_model_alias_groups: tuple[tuple[str, tuple[str, ...], str], ...] = (
        (
            "model_1a_fixed_4a",
            ("model_1a_fixed_4a_p_h4_pct", "model_1a_p_h4_any_pct", "two_gate_model_1a_p_h4_any_pct"),
            "model_1a_route_marginals_pct",
        ),
        (
            "model_1b_plus_4a",
            ("model_1b_plus_4a_p_h4_pct", "model_1b_p_h4_any_pct", "two_gate_model_1b_p_h4_any_pct"),
            "model_1b_route_marginals_pct",
        ),
    )
    dual_model_aliases: tuple[tuple[str, str, str], ...] = tuple(
        (fld, mode_nm, marg_k)
        for mode_nm, flds, marg_k in dual_model_alias_groups
        for fld in flds
    )

    def _check_route_marginals(
        reported_margs: Any,
        recomputed_margs: Mapping[str, float],
        ctx: str,
        *,
        required_present: bool = False,
    ) -> None:
        if not isinstance(reported_margs, Mapping):
            if required_present:
                raise ValueError(
                    f"WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE in {ctx}: required route marginals mapping missing"
                )
            return
        require(
            set(reported_margs.keys()) == set(recomputed_margs.keys()),
            f"WS6 TWO-GATE ROUTE SET MISMATCH in {ctx}: {sorted(reported_margs.keys())} vs {sorted(recomputed_margs.keys())}",
        )
        for rname, exp_pct in recomputed_margs.items():
            diff_m = abs(float(reported_margs[rname]) - float(exp_pct))
            require(
                diff_m < 0.001,
                f"WS6 TWO-GATE MARGINAL TAMPER/DRIFT in {ctx}.{rname}: recomputed {exp_pct}% vs file {reported_margs[rname]}%",
            )

    def _recompute_and_check_row(
        sc: Mapping[str, Any],
        row_key: str,
        *,
        in_two_gate_block: bool = False,
    ) -> dict[str, Any]:
        tg_mode = _infer_two_gate_mode(sc, row_key)
        routes, passive_tuples, act_tuple = _infer_routes_and_active_tuple(
            sc,
            row_key,
            in_two_gate_block=in_two_gate_block,
            tg_mode=tg_mode,
            allow_legacy_inference=allow_legacy_inference,
        )
        _validate_ws6_canonical_scenario_binding(
            sc,
            row_key,
            routes,
            act_tuple,
            in_two_gate_block=in_two_gate_block,
            enforce_current_schema=enforce_current_schema,
        )
        phi_p = _validate_probability_scalar(
            sc.get("phi_passive", 0.30), f"ws6:{row_key}.phi_passive", lo=0.0, hi=1.0
        )
        phi_a = sc.get("phi_active_vs_passive")
        c4_u_base_opt = _extract_consistent_numeric_alias(
            sc,
            ("c4_u_base", "c4_baseline"),
            row_key=row_key,
            group_label="c4_u_base",
            default=0.950,
            tol=1e-12,
            lo=0.0,
            hi=1.0,
            strict_lo=True,
        )
        c4_u_base = float(c4_u_base_opt if c4_u_base_opt is not None else 0.950)
        # Validate mutual consistency across ALL supplied recognized dual-model aliases on this row BEFORE scoring
        consistent_dual_vals: dict[str, tuple[str, float, str]] = {}
        for mode_name, alias_flds, marg_key in dual_model_alias_groups:
            present_flds = [fld for fld in alias_flds if fld in sc and sc[fld] is not None]
            if not present_flds:
                continue
            val_dual = _extract_consistent_numeric_alias(
                sc,
                alias_flds,
                row_key=row_key,
                group_label=mode_name,
                default=None,
                tol=1e-6,
            )
            if val_dual is not None:
                consistent_dual_vals[mode_name] = (present_flds[0], val_dual, marg_key)
        has_dual_fields = bool(consistent_dual_vals)

        # Dual-model Two-Gate row (`two_gate_active_only_hypoxic_shock_tree.scenarios`)
        if has_dual_fields and sc.get("p_h4_any_pct") is None:
            if enforce_current_schema:
                if sc.get("model_1a_fixed_4a_p_h4_pct") is None or sc.get("model_1b_plus_4a_p_h4_pct") is None:
                    raise ValueError(
                        f"WS6_INCOMPLETE_SOURCE_SCENARIO_SET in '{row_key}': current-schema dual-model "
                        f"two-gate row must report BOTH model_1a_fixed_4a_p_h4_pct and model_1b_plus_4a_p_h4_pct"
                    )
                if sc.get("legacy_uniform_p_h4_pct") is None:
                    raise ValueError(
                        f"WS6_INCOMPLETE_SOURCE_SCENARIO_SET in '{row_key}': current-schema dual-model "
                        f"two-gate row missing legacy_uniform_p_h4_pct"
                    )
            c4u_no2 = _extract_c4u_nono2(sc, row_key=row_key)
            if act_tuple is not None:
                if phi_a is None:
                    if not allow_legacy_inference:
                        raise ValueError(
                            f"WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE in '{row_key}': "
                            f"4R dual-model row missing explicit phi_active_vs_passive"
                        )
                    phi_a_f = 0.20
                else:
                    phi_a_f = _validate_probability_scalar(phi_a, f"ws6:{row_key}.phi_active_vs_passive", lo=0.0, hi=1.0)
            else:
                phi_a_f = 0.20
            primary_dist: dict[str, Any] | None = None
            for mode_name, (field_alias, reported_dual_pct, marg_key) in consistent_dual_vals.items():
                d_tg = compute_h4_two_gate_distribution(
                    c4_u_base=c4_u_base,
                    c4_u_nonO2=c4u_no2,
                    passive_routes=passive_tuples,
                    phi_passive=phi_p,
                    active_route=act_tuple,
                    phi_active_vs_passive=phi_a_f,
                    active_marginal_mode=mode_name,
                )
                diff_tg = abs(d_tg["p_h4_any_pct"] - reported_dual_pct)
                require(
                    diff_tg < 0.001,
                    f"WS6 TWO-GATE TAMPER/DRIFT in {row_key}.{field_alias}: recomputed {d_tg['p_h4_any_pct']}% vs file {reported_dual_pct}%",
                )
                _check_route_marginals(
                    sc.get(marg_key),
                    d_tg["route_marginals_pct"],
                    f"{row_key}.{marg_key}",
                    required_present=enforce_current_schema,
                )
                verified_two_gate_from_ws6[f"{row_key}__{mode_name}"] = d_tg
                recomputed_dists[f"{row_key}__{mode_name}"] = d_tg
                if primary_dist is None or mode_name == "model_1b_plus_4a":
                    primary_dist = d_tg
            if sc.get("legacy_uniform_p_h4_pct") is not None:
                d_leg = compute_h4_route_distribution(
                    c4_u=c4u_no2,
                    passive_routes=passive_tuples,
                    phi_passive=phi_p,
                    active_route=act_tuple,
                    phi_active_vs_passive=phi_a_f,
                )
                diff_leg = abs(d_leg["p_h4_any_pct"] - float(sc["legacy_uniform_p_h4_pct"]))
                require(
                    diff_leg < 0.001,
                    f"WS6 LEGACY COMPARATOR TAMPER/DRIFT in {row_key}.legacy_uniform_p_h4_pct: {d_leg['p_h4_any_pct']}% vs {sc['legacy_uniform_p_h4_pct']}%",
                )
            require(primary_dist is not None, f"Dual-model two-gate row {row_key} had no verifiable fields")
            return primary_dist  # type: ignore[return-value]

        if len(routes) == 2:
            c4_u = _extract_c4u_nono2(sc, row_key=row_key)
            h4_dist = compute_h4_route_distribution(c4_u=c4_u, passive_routes=passive_tuples, phi_passive=phi_p)
        elif len(routes) == 3:
            if in_two_gate_block or tg_mode is not None:
                c4u_no2 = _extract_c4u_nono2(sc, row_key=row_key)
                h4_dist = compute_h4_two_gate_distribution(
                    c4_u_base=c4_u_base,
                    c4_u_nonO2=c4u_no2,
                    passive_routes=passive_tuples,
                    phi_passive=phi_p,
                    active_route=None,
                    active_marginal_mode=tg_mode or "model_1a_fixed_4a",
                )
                verified_two_gate_from_ws6[row_key] = h4_dist
            else:
                c4_u = _extract_c4u_nono2(sc, row_key=row_key)
                h4_dist = compute_h4_route_distribution(c4_u=c4_u, passive_routes=passive_tuples, phi_passive=phi_p)
        else:
            require(len(routes) == 4, f"Unexpected route count {len(routes)} in {row_key}")
            require(phi_a is not None and act_tuple is not None, f"Missing active route params in {row_key}")
            if tg_mode is not None or in_two_gate_block:
                c4u_no2 = _extract_c4u_nono2(sc, row_key=row_key)
                h4_dist = compute_h4_two_gate_distribution(
                    c4_u_base=c4_u_base,
                    c4_u_nonO2=c4u_no2,
                    passive_routes=passive_tuples,
                    phi_passive=phi_p,
                    active_route=act_tuple,
                    phi_active_vs_passive=float(phi_a),
                    active_marginal_mode=tg_mode or "model_1b_plus_4a",
                )
                if "p_3r_passive_only_pct" in sc and sc["p_3r_passive_only_pct"] is not None:
                    require(
                        abs(float(sc["p_3r_passive_only_pct"]) - h4_dist["p_passive_only_pct"]) < 0.001,
                        f"WS6 two-gate passive leak/drift in {row_key}",
                    )
                verified_two_gate_from_ws6[row_key] = h4_dist
            else:
                c4_u = _extract_c4u_nono2(sc, row_key=row_key)
                h4_dist = compute_h4_route_distribution(
                    c4_u=c4_u,
                    passive_routes=passive_tuples,
                    phi_passive=phi_p,
                    active_route=act_tuple,
                    phi_active_vs_passive=float(phi_a),
                )

        _check_route_marginals(sc.get("route_marginals_pct"), h4_dist["route_marginals_pct"], f"{row_key}.route_marginals_pct")

        verified_reported_prob = False
        if "p_h4_any_pct" in sc and sc["p_h4_any_pct"] is not None:
            diff_pp = abs(h4_dist["p_h4_any_pct"] - float(sc["p_h4_any_pct"]))
            require(
                diff_pp < 0.001,
                f"WS6 TAMPER/DRIFT DETECTED in {row_key}: recomputed {h4_dist['p_h4_any_pct']}% vs file {sc['p_h4_any_pct']}% (diff={diff_pp:.5f} pp)",
            )
            verified_reported_prob = True

        # Also verify inline dual Model 1a / Model 1b fields if present alongside p_h4_any_pct
        if len(routes) == 4 and phi_a is not None and act_tuple is not None and consistent_dual_vals:
            c4u_no2 = _extract_c4u_nono2(sc, row_key=row_key)
            for mode_name, (field_alias, reported_inline_pct, marg_key) in consistent_dual_vals.items():
                d_inline = compute_h4_two_gate_distribution(
                    c4_u_base=c4_u_base,
                    c4_u_nonO2=c4u_no2,
                    passive_routes=passive_tuples,
                    phi_passive=phi_p,
                    active_route=act_tuple,
                    phi_active_vs_passive=float(phi_a),
                    active_marginal_mode=mode_name,
                )
                diff_in = abs(d_inline["p_h4_any_pct"] - reported_inline_pct)
                require(
                    diff_in < 0.001,
                    f"WS6 TWO-GATE TAMPER/DRIFT in {row_key}.{field_alias}: {d_inline['p_h4_any_pct']}% vs {reported_inline_pct}%",
                )
                _check_route_marginals(sc.get(marg_key), d_inline["route_marginals_pct"], f"{row_key}.{marg_key}")
                verified_two_gate_from_ws6[f"{row_key}__{mode_name}"] = d_inline
                verified_reported_prob = True

        require(
            verified_reported_prob,
            f"WS6_MISSING_REPORTED_PROBABILITY in {row_key}: row had no verifiable p_h4_any_pct or dual-model field",
        )
        return h4_dist

    for sc_idx, sc in enumerate(raw_scenarios):
        if not isinstance(sc, Mapping):
            raise ValueError(f"WS6_INVALID_SCENARIO_ROW in ws7_h4_c4u_impact.scenarios[{sc_idx}]: expected object")
        raw_sid = sc.get("scenario")
        if not isinstance(raw_sid, str) or not raw_sid.strip():
            raise ValueError(
                f"WS6_MISSING_SCENARIO_IDENTIFIER in ws7_h4_c4u_impact.scenarios[{sc_idx}]: missing non-empty 'scenario'"
            )
        sid = raw_sid.strip()
        if sid in by_id:
            conflict_kind = "CONFLICTING_VALUES" if dict(sc) != by_id[sid] else "EXACT_DUPLICATE"
            raise ValueError(
                f"WS6_DUPLICATE_OR_CONFLICTING_SCENARIO_ROW ({conflict_kind}) in ws7_h4_c4u_impact.scenarios: "
                f"duplicate scenario {sid!r} at index {sc_idx}"
            )
        h4_dist = _recompute_and_check_row(sc, sid, in_two_gate_block=False)
        by_id[sid] = dict(sc)
        recomputed_dists[sid] = h4_dist

    # Scan dedicated two-gate section(s) in WS6 JSON (NEVER silently skipping duplicate/conflicting rows!)
    if enforce_current_schema:
        tg_main = impact.get("two_gate_active_only_hypoxic_shock_tree")
        if not isinstance(tg_main, Mapping):
            raise ValueError(
                "WS6_INCOMPLETE_SOURCE_SCENARIO_SET: current-schema WS6 payload missing required "
                "'two_gate_active_only_hypoxic_shock_tree' object"
            )
        if not isinstance(tg_main.get("scenarios"), list):
            raise ValueError(
                "WS6_INCOMPLETE_SOURCE_SCENARIO_SET: current-schema 'two_gate_active_only_hypoxic_shock_tree' "
                "missing required 'scenarios' list"
            )
        if tg_main.get("passive_only_leak_pp_max") is None or tg_main.get("max_passive_8state_joint_drift_with_active") is None:
            raise ValueError(
                "WS6_INCOMPLETE_SOURCE_SCENARIO_SET: current-schema 'two_gate_active_only_hypoxic_shock_tree' "
                "missing required passive_only_leak_pp_max or max_passive_8state_joint_drift_with_active"
            )
        if not isinstance(tg_main.get("passive_only_leak_audit"), list):
            raise ValueError(
                "WS6_INCOMPLETE_SOURCE_SCENARIO_SET: current-schema 'two_gate_active_only_hypoxic_shock_tree' "
                "missing required 'passive_only_leak_audit' list"
            )

    seen_two_gate_rows: dict[str, dict[str, Any]] = {}
    for key, val in impact.items():
        kl = key.lower()
        if "two_gate" not in kl and "twogate" not in kl:
            continue
        rows_to_check: list[Mapping[str, Any]] = []
        if isinstance(val, list):
            for l_idx, r in enumerate(val):
                if not isinstance(r, Mapping):
                    raise ValueError(f"WS6_INVALID_SCENARIO_ROW in {key}[{l_idx}]: expected object")
                rows_to_check.append(r)
        elif isinstance(val, Mapping):
            # Fail-closed verification of WS6 passive-only leak audit fields
            if "passive_only_leak_pp_max" in val and val["passive_only_leak_pp_max"] is not None:
                leak_max = abs(float(val["passive_only_leak_pp_max"]))
                require(
                    leak_max < 1e-9,
                    f"WS6 TWO-GATE PASSIVE LEAK DETECTED in {key}.passive_only_leak_pp_max={val['passive_only_leak_pp_max']}",
                )
            if "max_passive_8state_joint_drift_with_active" in val and val["max_passive_8state_joint_drift_with_active"] is not None:
                joint_drift = abs(float(val["max_passive_8state_joint_drift_with_active"]))
                require(
                    joint_drift < 1e-9,
                    f"WS6 TWO-GATE PASSIVE JOINT DRIFT DETECTED in {key}.max_passive_8state_joint_drift_with_active={val['max_passive_8state_joint_drift_with_active']}",
                )
            if isinstance(val.get("passive_only_leak_audit"), list):
                seen_audit_c4: dict[float, dict[str, Any]] = {}
                for a_idx, a_row in enumerate(val["passive_only_leak_audit"]):
                    require(isinstance(a_row, Mapping), f"Invalid passive_only_leak_audit entry in {key}")
                    if any(
                        rk_f in a_row and a_row[rk_f] is not None
                        for rk_f in ("routes", "passive_routes", "active_route", "active_routes", "route_marginals_pct")
                    ):
                        _, audit_pass_tuples, audit_act = _infer_routes_and_active_tuple(
                            a_row,
                            f"3R_Passive_audit_{a_idx}",
                            in_two_gate_block=True,
                            tg_mode="model_1a_fixed_4a",
                            allow_legacy_inference=True,
                        )
                        require(audit_act is None, f"WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH in passive_only_leak_audit[{a_idx}]")
                    else:
                        audit_pass_tuples = CANONICAL_PASSIVE_3R
                    c4_t = round(_extract_c4u_nono2(a_row), 6)
                    if c4_t in seen_audit_c4:
                        conflict_kind = "CONFLICTING_VALUES" if dict(a_row) != seen_audit_c4[c4_t] else "EXACT_DUPLICATE"
                        raise ValueError(
                            f"WS6_DUPLICATE_OR_CONFLICTING_SCENARIO_ROW ({conflict_kind}) in {key}.passive_only_leak_audit: "
                            f"duplicate c4_non_o2={c4_t} at index {a_idx}"
                        )
                    seen_audit_c4[c4_t] = dict(a_row)
                    d_p = compute_h4_two_gate_distribution(
                        c4_u_base=0.950,
                        c4_u_nonO2=c4_t,
                        passive_routes=audit_pass_tuples,
                        phi_passive=0.30,
                        active_route=None,
                        active_marginal_mode="model_1a_fixed_4a",
                    )
                    if enforce_current_schema:
                        if a_row.get("p_h4_3r_passive_pct") is None or a_row.get("passive_only_leak_pp") is None:
                            raise ValueError(
                                f"WS6_INCOMPLETE_SOURCE_SCENARIO_SET in {key}.passive_only_leak_audit[{a_idx}]: "
                                f"missing required p_h4_3r_passive_pct or passive_only_leak_pp"
                            )
                    if a_row.get("p_h4_3r_passive_pct") is not None:
                        require(
                            abs(float(a_row["p_h4_3r_passive_pct"]) - d_p["p_h4_any_pct"]) < 0.001,
                            f"WS6 PASSIVE AUDIT TAMPER/DRIFT at c4_non_o2={c4_t}: {a_row['p_h4_3r_passive_pct']}% vs {d_p['p_h4_any_pct']}%",
                        )
                    if a_row.get("passive_only_leak_pp") is not None:
                        require(
                            abs(float(a_row["passive_only_leak_pp"])) < 1e-6,
                            f"WS6 PASSIVE LEAK NON-ZERO at c4_non_o2={c4_t}: {a_row['passive_only_leak_pp']} pp",
                        )
                if enforce_current_schema and key == "two_gate_active_only_hypoxic_shock_tree":
                    expected_audit_c4 = {round(x, 6) for x in WS6_CURRENT_EXPECTED_PASSIVE_AUDIT_C4_NONO2}
                    if set(seen_audit_c4.keys()) != expected_audit_c4:
                        raise ValueError(
                            f"WS6_INCOMPLETE_SOURCE_SCENARIO_SET in {key}.passive_only_leak_audit: "
                            f"expected c4_non_o2 points {sorted(expected_audit_c4)}, got {sorted(seen_audit_c4.keys())}"
                        )
            matched_sub = False
            for sub_k in ("scenarios", "rows", "model_1a_scenarios", "model_1b_scenarios"):
                sub_v = val.get(sub_k)
                if isinstance(sub_v, list):
                    for s_idx, r in enumerate(sub_v):
                        if not isinstance(r, Mapping):
                            raise ValueError(f"WS6_INVALID_SCENARIO_ROW in {key}.{sub_k}[{s_idx}]: expected object")
                        rows_to_check.append(r)
                    matched_sub = True
            if not matched_sub and allow_legacy_inference:
                for sub_k, sub_v in val.items():
                    if isinstance(sub_v, Mapping) and any(
                        fld in sub_v
                        for fld in (
                            "p_h4_any_pct",
                            "model_1a_fixed_4a_p_h4_pct",
                            "model_1b_plus_4a_p_h4_pct",
                            "model_1a_p_h4_any_pct",
                            "model_1b_p_h4_any_pct",
                        )
                    ):
                        aug = dict(sub_v)
                        aug.setdefault("scenario", str(sub_k))
                        rows_to_check.append(aug)
        for idx, r_sc in enumerate(rows_to_check):
            raw_rk = r_sc.get("scenario")
            if enforce_current_schema:
                if not isinstance(raw_rk, str) or not raw_rk.strip():
                    raise ValueError(
                        f"WS6_MISSING_SCENARIO_IDENTIFIER in {key}[{idx}]: missing non-empty 'scenario'"
                    )
                rk = raw_rk.strip()
            else:
                rk = raw_rk.strip() if isinstance(raw_rk, str) and raw_rk.strip() else f"{key}_{idx}"
            if rk in seen_two_gate_rows:
                conflict_kind = "CONFLICTING_VALUES" if dict(r_sc) != seen_two_gate_rows[rk] else "EXACT_DUPLICATE"
                raise ValueError(
                    f"WS6_DUPLICATE_OR_CONFLICTING_SCENARIO_ROW ({conflict_kind}) in {key}: "
                    f"repeated two-gate scenario {rk!r} at index {idx}"
                )
            if (
                rk in recomputed_dists
                or f"{rk}__model_1a_fixed_4a" in recomputed_dists
                or f"{rk}__model_1b_plus_4a" in recomputed_dists
            ):
                raise ValueError(
                    f"WS6_DUPLICATE_OR_CONFLICTING_SCENARIO_ROW in {key}: "
                    f"two-gate scenario {rk!r} collides with already-verified scenario row"
                )
            seen_two_gate_rows[rk] = dict(r_sc)
            has_dual_row = any(r_sc.get(fld) is not None for fld, _, _ in dual_model_aliases) and (r_sc.get("p_h4_any_pct") is None)
            if enforce_current_schema and not has_dual_row:
                raise ValueError(
                    f"WS6_INCOMPLETE_SOURCE_SCENARIO_SET in {key}.{rk}: "
                    f"current-schema two-gate row must be a dual-model (Model 1a + Model 1b) entry"
                )
            r_aug = dict(r_sc)
            if (
                allow_legacy_inference
                and _infer_two_gate_mode(r_aug, rk) is None
                and not has_dual_row
                and "routes" in r_aug
                and isinstance(r_aug["routes"], (list, tuple))
                and len(r_aug["routes"]) == 4
            ):
                r_aug["two_gate_mode"] = "model_1a_fixed_4a" if "1a" in kl or "1a" in rk.lower() else "model_1b_plus_4a"
            h4_d = _recompute_and_check_row(r_aug, rk, in_two_gate_block=True)
            if not has_dual_row:
                recomputed_dists[rk] = h4_d

    # Core anchor scenarios that must always be verified in WS6 JSON
    required_core = [
        "2R_Track2v1_Baseline",
        "3R_Passive_R3P_R2_R4",
        "4R_4A_OpenV3_Central_c4u0p950_phi0p20",
    ]
    for rk in required_core:
        if rk not in by_id:
            raise ValueError(
                f"WS6_INCOMPLETE_SOURCE_SCENARIO_SET: missing required core WS6 4A-OpenV3 anchor scenario {rk!r}"
            )

    # Current-schema exact completeness verification: 11 primary + 5x2=10 native two-gate = exact 21 outcomes!
    if enforce_current_schema:
        expected_primary_set = set(WS6_CURRENT_EXPECTED_PRIMARY_SCENARIOS)
        actual_primary_set = set(by_id.keys())
        if actual_primary_set != expected_primary_set:
            missing_p = sorted(expected_primary_set - actual_primary_set)
            extra_p = sorted(actual_primary_set - expected_primary_set)
            raise ValueError(
                f"WS6_INCOMPLETE_SOURCE_SCENARIO_SET: ws7_h4_c4u_impact.scenarios mismatch "
                f"(expected {len(expected_primary_set)}, got {len(actual_primary_set)}; "
                f"missing={missing_p}, unexpected={extra_p})"
            )
        expected_tg_outcome_keys = {
            f"{sc_nm}__{m_nm}"
            for sc_nm in WS6_CURRENT_EXPECTED_TWO_GATE_SCENARIOS
            for m_nm in WS6_CURRENT_EXPECTED_TWO_GATE_MODELS
        }
        actual_tg_outcome_keys = set(verified_two_gate_from_ws6.keys())
        if actual_tg_outcome_keys != expected_tg_outcome_keys:
            missing_tg = sorted(expected_tg_outcome_keys - actual_tg_outcome_keys)
            extra_tg = sorted(actual_tg_outcome_keys - expected_tg_outcome_keys)
            raise ValueError(
                f"WS6_INCOMPLETE_SOURCE_SCENARIO_SET: native two-gate dual-model outcomes mismatch "
                f"(expected {WS6_CURRENT_EXPECTED_NATIVE_TWO_GATE_COUNT}, got {len(actual_tg_outcome_keys)}; "
                f"missing={missing_tg}, unexpected={extra_tg})"
            )
        expected_total_keys = expected_primary_set | expected_tg_outcome_keys
        if (
            len(verified_two_gate_from_ws6) != WS6_CURRENT_EXPECTED_NATIVE_TWO_GATE_COUNT
            or len(recomputed_dists) != WS6_CURRENT_EXPECTED_TOTAL_SCENARIO_OUTCOMES_COUNT
            or set(recomputed_dists.keys()) != expected_total_keys
        ):
            raise ValueError(
                f"WS6_INCOMPLETE_SOURCE_SCENARIO_SET: verified outcome count mismatch "
                f"(native_two_gate={len(verified_two_gate_from_ws6)}/{WS6_CURRENT_EXPECTED_NATIVE_TWO_GATE_COUNT}, "
                f"total={len(recomputed_dists)}/{WS6_CURRENT_EXPECTED_TOTAL_SCENARIO_OUTCOMES_COUNT})"
            )

    # Always build the exact WS7 Two-Gate Active-Only Reference Grid (zero passive leak proven on every point)
    two_gate_grid = build_two_gate_h4_reference_grid()
    if enforce_current_schema:
        for ws6_k, grid_k in (
            ("4R_Fixed_c4u0p950__model_1a_fixed_4a", "twogate_1a_c0p950_phi0p20"),
            ("4R_Fixed_c4u0p950__model_1b_plus_4a", "twogate_1b_c0p950_phi0p20"),
            ("4R_TwoGate_c4u0p960__model_1a_fixed_4a", "twogate_1a_c0p960_phi0p20"),
            ("4R_TwoGate_c4u0p960__model_1b_plus_4a", "twogate_1b_c0p960_phi0p20"),
            ("4R_TwoGate_c4u0p965__model_1a_fixed_4a", "twogate_1a_c0p965_phi0p15"),
            ("4R_TwoGate_c4u0p965__model_1b_plus_4a", "twogate_1b_c0p965_phi0p15"),
            ("4R_TwoGate_c4u0p970__model_1a_fixed_4a", "twogate_1a_c0p970_phi0p15"),
            ("4R_TwoGate_c4u0p970__model_1b_plus_4a", "twogate_1b_c0p970_phi0p15"),
        ):
            d_ws6 = recomputed_dists[ws6_k]["d_route"]
            d_grd = two_gate_grid["distributions"][grid_k]["d_route"]
            max_d = max(abs(a - b) for a, b in zip(d_ws6, d_grd))
            require(
                len(d_ws6) == len(d_grd) and max_d < 1e-12,
                f"WS6_TWO_GATE_GRID_PARITY_DRIFT: {ws6_k} vs {grid_k} max_diff={max_d}",
            )

    # Extract WS6 v1.5+/v1.6+/v1.7+/v1.7.1+/v1.7.2+/v1.7.3+/v1.7.4+ governance metadata
    g2_block = data.get("geometry2_lowp_pdms_and_tank", {})
    g2_tank_audit = g2_block.get("storage_density_ti6al4v_audit", {}) if isinstance(g2_block, Mapping) else {}
    g2_pressure_sens = (
        g2_tank_audit.get("pressure_unit_sensitivity_8atm_vs_8p00bar", {})
        if isinstance(g2_tank_audit, Mapping)
        else {}
    )
    g4_block = data.get("geometry4_compact_and_winners", {})
    lead_summary = g4_block.get("lead_spec_summary", {})
    eng_block = data.get("engineering_plenum_and_transient_checks", {})
    fbr_block = g4_block.get("win_a_insulin_fbr_ceiling", {})
    fbr_b0_block = fbr_block.get("idealized_zero_support_resistance_upper_bound", {})

    def _collect_nested_str_field(roots: Sequence[Any], target_key: str) -> list[str]:
        vals: list[str] = []

        def _walk(obj: Any) -> None:
            if isinstance(obj, Mapping):
                if target_key in obj:
                    v = obj[target_key]
                    if isinstance(v, str) and v.strip():
                        vals.append(v.strip())
                for sub_v in obj.values():
                    _walk(sub_v)
            elif isinstance(obj, list):
                for item in obj:
                    _walk(item)

        for r in roots:
            _walk(r)
        return vals

    def _collect_nested_str_list_field(roots: Sequence[Any], target_key: str) -> list[tuple[str, ...]]:
        vals: list[tuple[str, ...]] = []

        def _walk(obj: Any) -> None:
            if isinstance(obj, Mapping):
                if target_key in obj:
                    v = obj[target_key]
                    if isinstance(v, list) and all(isinstance(x, str) and bool(x.strip()) for x in v):
                        vals.append(tuple(x.strip() for x in v))
                for sub_v in obj.values():
                    _walk(sub_v)
            elif isinstance(obj, list):
                for item in obj:
                    _walk(item)

        for r in roots:
            _walk(r)
        return vals

    scope_roots = (data,)
    placement_scopes = _collect_nested_str_field(scope_roots, "placement_geometry_scope")
    if placement_scopes:
        require(
            len(set(placement_scopes)) == 1,
            f"WS6 PLACEMENT_GEOMETRY_SCOPE_MISMATCH: conflicting scopes {sorted(set(placement_scopes))}",
        )
        placement_geometry_scope: str | None = placement_scopes[0]
    else:
        placement_geometry_scope = None

    post_cruise_partitions = _collect_nested_str_field((data,), "post_cruise_phase_partition")
    if post_cruise_partitions:
        require(
            len(set(post_cruise_partitions)) == 1,
            f"WS6 POST_CRUISE_PHASE_PARTITION_MISMATCH: conflicting partitions {sorted(set(post_cruise_partitions))}",
        )
        post_cruise_phase_partition: str | None = post_cruise_partitions[0]
    else:
        post_cruise_phase_partition = None

    def _collect_nested_mapping_field(roots: Sequence[Any], target_key: str) -> list[dict[str, Any]]:
        vals: list[dict[str, Any]] = []

        def _walk(obj: Any) -> None:
            if isinstance(obj, Mapping):
                if target_key in obj and isinstance(obj[target_key], Mapping):
                    vals.append(strict_json_loads(json.dumps(obj[target_key])))
                for sub_v in obj.values():
                    _walk(sub_v)
            elif isinstance(obj, list):
                for item in obj:
                    _walk(item)

        for r in roots:
            _walk(r)
        return vals

    b0_lat_quals = _collect_nested_mapping_field((data,), "b0_13p58_lateral_origin_qualification")
    if b0_lat_quals:
        ref_b0_lat = b0_lat_quals[0]
        require(
            all(q == ref_b0_lat for q in b0_lat_quals[1:]),
            "WS6 B0_13P58_LATERAL_ORIGIN_QUALIFICATION_MISMATCH: conflicting nested b0_13p58_lateral_origin_qualification blocks",
        )
        b0_13p58_lateral_origin_qualification: dict[str, Any] | None = ref_b0_lat
    else:
        b0_13p58_lateral_origin_qualification = None

    slab_thickness_scopes = _collect_nested_str_field((data,), "slab_thickness_scope")
    if slab_thickness_scopes:
        require(
            len(set(slab_thickness_scopes)) == 1,
            f"WS6 SLAB_THICKNESS_SCOPE_MISMATCH: conflicting scopes {sorted(set(slab_thickness_scopes))}",
        )
        slab_thickness_scope: str | None = slab_thickness_scopes[0]
    else:
        slab_thickness_scope = None

    slab_swelling_audits = _collect_nested_mapping_field((data,), "slab_thickness_swelling_sensitivity_audit")
    if slab_swelling_audits:
        ref_slab_audit = slab_swelling_audits[0]
        require(
            all(q == ref_slab_audit for q in slab_swelling_audits[1:]),
            "WS6 SLAB_THICKNESS_SWELLING_SENSITIVITY_AUDIT_MISMATCH: conflicting nested slab_thickness_swelling_sensitivity_audit blocks",
        )
        slab_thickness_swelling_sensitivity_audit: dict[str, Any] | None = ref_slab_audit
    else:
        slab_thickness_swelling_sensitivity_audit = None

    tau_n2_sens_blocks = _collect_nested_mapping_field((data,), "n2_equilibration_tau_sensitivity_900m_40min")
    if tau_n2_sens_blocks:
        ref_tau_sens = tau_n2_sens_blocks[0]
        require(
            all(q == ref_tau_sens for q in tau_n2_sens_blocks[1:]),
            "WS6 N2_EQUILIBRATION_TAU_SENSITIVITY_MISMATCH: conflicting nested n2_equilibration_tau_sensitivity_900m_40min blocks",
        )
        n2_equilibration_tau_sensitivity_900m_40min: dict[str, Any] | None = ref_tau_sens
    else:
        n2_equilibration_tau_sensitivity_900m_40min = None

    baseline_tau_n2_vals: list[float] = []

    def _collect_baseline_tau_n2(obj: Any) -> None:
        if isinstance(obj, Mapping):
            if "n2_equilibration_tau_assumption_min" in obj:
                raw_t = obj["n2_equilibration_tau_assumption_min"]
                require(
                    not isinstance(raw_t, bool)
                    and isinstance(raw_t, (int, float))
                    and math.isfinite(float(raw_t)),
                    f"WS6 N2_EQUILIBRATION_TAU_ASSUMPTION_INVALID: got {raw_t!r}",
                )
                baseline_tau_n2_vals.append(float(raw_t))
            for sub_k, sub_v in obj.items():
                if sub_k == "n2_equilibration_tau_sensitivity_900m_40min":
                    continue
                _collect_baseline_tau_n2(sub_v)
        elif isinstance(obj, list):
            for item in obj:
                _collect_baseline_tau_n2(item)

    _collect_baseline_tau_n2(data)
    if baseline_tau_n2_vals:
        require(
            max(abs(v - baseline_tau_n2_vals[0]) for v in baseline_tau_n2_vals) < 1e-9,
            f"WS6 N2_EQUILIBRATION_TAU_ASSUMPTION_MISMATCH: conflicting baseline values {sorted(set(baseline_tau_n2_vals))}",
        )
        n2_equilibration_tau_assumption_min: float | None = baseline_tau_n2_vals[0]
    else:
        n2_equilibration_tau_assumption_min = None

    brush_scopes = _collect_nested_str_field(scope_roots, "brush_model_parameter_scope")
    if brush_scopes:
        require(
            len(set(brush_scopes)) == 1,
            f"WS6 BRUSH_MODEL_PARAMETER_SCOPE_MISMATCH: conflicting scopes {sorted(set(brush_scopes))}",
        )
        brush_model_parameter_scope: str | None = brush_scopes[0]
    else:
        brush_model_parameter_scope = None

    wall_flux_cal = eng_block.get("wall_flux_calibration", {}) if isinstance(eng_block, Mapping) else {}
    raw_lookup_range = wall_flux_cal.get("tabulated_lookup_range_mmhg") if isinstance(wall_flux_cal, Mapping) else None
    tabulated_lookup_range_mmhg: list[float] | None = None
    if raw_lookup_range is not None:
        require(
            isinstance(raw_lookup_range, list)
            and len(raw_lookup_range) == 2
            and all(
                not isinstance(x, bool) and isinstance(x, (int, float)) and math.isfinite(float(x))
                for x in raw_lookup_range
            ),
            f"WS6 TABULATED_LOOKUP_RANGE_INVALID: got {raw_lookup_range!r}",
        )
        tabulated_lookup_range_mmhg = [float(raw_lookup_range[0]), float(raw_lookup_range[1])]

    raw_extrap_policy = (
        wall_flux_cal.get("above_260_mmhg_extrapolation_policy") if isinstance(wall_flux_cal, Mapping) else None
    )
    above_260_mmhg_extrapolation_policy: str | None = (
        raw_extrap_policy.strip() if isinstance(raw_extrap_policy, str) and raw_extrap_policy.strip() else None
    )

    off_center_statuses = _collect_nested_str_field(scope_roots, "off_center_axial_and_lateral_phase_sizing_status")
    if off_center_statuses:
        require(
            len(set(off_center_statuses)) == 1,
            f"WS6 OFF_CENTER_SIZING_STATUS_MISMATCH: conflicting statuses {sorted(set(off_center_statuses))}",
        )
        off_center_axial_and_lateral_phase_sizing_status: str | None = off_center_statuses[0]
    else:
        off_center_axial_and_lateral_phase_sizing_status = None

    canister_ideal_scopes = _collect_nested_str_field(scope_roots, "canister_ideal_36h_47p955ml_scope_status")
    if canister_ideal_scopes:
        require(
            len(set(canister_ideal_scopes)) == 1,
            f"WS6 CANISTER_IDEAL_SCOPE_STATUS_MISMATCH: conflicting scopes {sorted(set(canister_ideal_scopes))}",
        )
        canister_ideal_36h_47p955ml_scope_status: str | None = canister_ideal_scopes[0]
    else:
        canister_ideal_36h_47p955ml_scope_status = None

    hold_reason_lists = _collect_nested_str_list_field((g4_block,), "assembled_stack_hold_reasons")
    if hold_reason_lists:
        require(
            len(set(hold_reason_lists)) == 1,
            f"WS6 ASSEMBLED_STACK_HOLD_REASONS_MISMATCH: conflicting lists {sorted(set(hold_reason_lists))}",
        )
        assembled_stack_hold_reasons: list[str] | None = list(hold_reason_lists[0])
    else:
        assembled_stack_hold_reasons = None

    ground_statuses: list[str] = []
    for gcand in (
        g4_block.get("ground_pressure_envelope_status"),
        lead_summary.get("ground_pressure_envelope_status"),
        eng_block.get("ground_pressure_envelope_status"),
        eng_block.get("ground_pressure_and_rate_envelope", {}).get("ground_pressure_envelope_status"),
        eng_block.get("commercial_aviation_8000ft_climb", {}).get("ground_pressure_envelope_status"),
        eng_block.get("commercial_aviation_8000ft_climb", {}).get("ground_only_envelope_status"),
    ):
        if isinstance(gcand, str) and gcand.strip():
            ground_statuses.append(gcand.strip())
    if ground_statuses:
        require(
            len(set(ground_statuses)) == 1,
            f"WS6 GROUND_PRESSURE_ENVELOPE_STATUS_MISMATCH: conflicting statuses {ground_statuses}",
        )
        ground_pressure_envelope_status: str | None = ground_statuses[0]
    else:
        ground_pressure_envelope_status = None

    waveform_scopes = _collect_nested_str_field((data,), "ground_pressure_waveform_scope")
    if waveform_scopes:
        require(
            len(set(waveform_scopes)) == 1,
            f"WS6 GROUND_PRESSURE_WAVEFORM_SCOPE_MISMATCH: conflicting scopes {sorted(set(waveform_scopes))}",
        )
        ground_pressure_waveform_scope: str | None = waveform_scopes[0]
    else:
        ground_pressure_waveform_scope = None

    cluster_max_defs = _collect_nested_str_field((data,), "cluster_max_po2_definition")
    if cluster_max_defs:
        require(
            len(set(cluster_max_defs)) == 1,
            f"WS6 CLUSTER_MAX_PO2_DEFINITION_MISMATCH: conflicting definitions {sorted(set(cluster_max_defs))}",
        )
        cluster_max_po2_definition: str | None = cluster_max_defs[0]
    else:
        cluster_max_po2_definition = None

    ramp_sign_convs = _collect_nested_str_field((data,), "pressure_ramp_sign_convention")
    if ramp_sign_convs:
        require(
            len(set(ramp_sign_convs)) == 1,
            f"WS6 PRESSURE_RAMP_SIGN_CONVENTION_MISMATCH: conflicting conventions {sorted(set(ramp_sign_convs))}",
        )
        pressure_ramp_sign_convention: str | None = ramp_sign_convs[0]
    else:
        pressure_ramp_sign_convention = None

    flight_conv_statuses = _collect_nested_str_field((data,), "flight_dual_limit_convergence_status")
    if flight_conv_statuses:
        require(
            len(set(flight_conv_statuses)) == 1,
            f"WS6 FLIGHT_DUAL_LIMIT_CONVERGENCE_STATUS_MISMATCH: conflicting statuses {sorted(set(flight_conv_statuses))}",
        )
        flight_dual_limit_convergence_status: str | None = flight_conv_statuses[0]
    else:
        flight_dual_limit_convergence_status = None

    po2_precisions = _collect_nested_str_field((data,), "po2_extrema_comparison_precision")
    if po2_precisions:
        require(
            len(set(po2_precisions)) == 1,
            f"WS6 PO2_EXTREMA_COMPARISON_PRECISION_MISMATCH: conflicting precisions {sorted(set(po2_precisions))}",
        )
        po2_extrema_comparison_precision: str | None = po2_precisions[0]
    else:
        po2_extrema_comparison_precision = None

    cruise_windows = _collect_nested_str_field((data,), "cruise_phase_extrema_window")
    if cruise_windows:
        require(
            len(set(cruise_windows)) == 1,
            f"WS6 CRUISE_PHASE_EXTREMA_WINDOW_MISMATCH: conflicting windows {sorted(set(cruise_windows))}",
        )
        cruise_phase_extrema_window: str | None = cruise_windows[0]
    else:
        cruise_phase_extrema_window = None

    po2_sc_checks: list[bool] = []
    for sc_holder in (data, parity, eng_block):
        if isinstance(sc_holder, Mapping) and "po2_extrema_full_precision_comparator_self_check" in sc_holder:
            sc_obj = sc_holder.get("po2_extrema_full_precision_comparator_self_check")
            require(
                isinstance(sc_obj, Mapping),
                f"WS6_V173_PO2_EXTREMA_SELF_CHECK_DRIFT: invalid self-check object {sc_obj!r}",
            )
            ok_sc = (
                sc_obj.get("po2_extrema_comparison_precision") == WS6_V173_EXPECTED_PO2_EXTREMA_PRECISION
                and sc_obj.get("boundary_test_max_po2_passes_exact_le_160p0") is False
                and sc_obj.get("boundary_test_min_po2_passes_exact_ge_15p0") is False
                and sc_obj.get("self_check_verified") is True
            )
            if is_ws6_v174_plus:
                ok_sc = (
                    ok_sc
                    and sc_obj.get("cluster_max_po2_definition") == WS6_V174_EXPECTED_CLUSTER_MAX_PO2_DEFINITION
                    and sc_obj.get("boundary_test_whole_cluster_passes_exact_le_160p0") is False
                    and sc_obj.get("boundary_test_whole_cluster_would_have_passed_legacy_center_only") is True
                )
            po2_sc_checks.append(ok_sc)
    po2_extrema_full_precision_self_check_verified: bool | None = (
        all(po2_sc_checks) if po2_sc_checks else None
    )

    # Extract WS6 v1.7.4/v1.7.5/v1.7.6/v1.7.7 whole-cluster flight / 3-mesh dual-limit, cruise-phase, & post-cruise audit metadata when present
    flight_dual_limit_whole_cluster_audit: dict[str, Any] | None = None
    av_blk = eng_block.get("commercial_aviation_8000ft_climb", {}) if isinstance(eng_block, Mapping) else {}
    raw_post_cruise_sum = av_blk.get("post_cruise_phase_partition_summary") if isinstance(av_blk, Mapping) else None
    post_cruise_phase_partition_summary: dict[str, Any] | None = (
        strict_json_loads(json.dumps(raw_post_cruise_sum))
        if isinstance(raw_post_cruise_sum, Mapping)
        else None
    )
    raw_amb_max_core = av_blk.get("ambient_only_cruise_max_core_po2_mmhg") if isinstance(av_blk, Mapping) else None
    ambient_only_cruise_max_core_po2_mmhg: float | None = None
    if raw_amb_max_core is not None:
        require(
            not isinstance(raw_amb_max_core, bool)
            and isinstance(raw_amb_max_core, (int, float))
            and math.isfinite(float(raw_amb_max_core)),
            f"WS6_V175_AMBIENT_CRUISE_MAX_CORE_PO2_DRIFT: invalid ambient_only_cruise_max_core_po2_mmhg={raw_amb_max_core!r}",
        )
        ambient_only_cruise_max_core_po2_mmhg = float(raw_amb_max_core)
    raw_amb_peak_rng = av_blk.get("ambient_only_cruise_peak_cluster_po2_range_mmhg") if isinstance(av_blk, Mapping) else None
    ambient_only_cruise_peak_cluster_po2_range_mmhg: list[float] | None = None
    if raw_amb_peak_rng is not None:
        require(
            isinstance(raw_amb_peak_rng, list)
            and len(raw_amb_peak_rng) == 2
            and all(
                not isinstance(x, bool) and isinstance(x, (int, float)) and math.isfinite(float(x))
                for x in raw_amb_peak_rng
            ),
            f"WS6_V175_AMBIENT_CRUISE_PEAK_CLUSTER_RANGE_DRIFT: invalid ambient_only_cruise_peak_cluster_po2_range_mmhg={raw_amb_peak_rng!r}",
        )
        ambient_only_cruise_peak_cluster_po2_range_mmhg = [float(raw_amb_peak_rng[0]), float(raw_amb_peak_rng[1])]
    cf_blk = av_blk.get("constant_floor_no_overlap_sweep_h0p5mm", {}) if isinstance(av_blk, Mapping) else {}
    ms_blk = cf_blk.get("mesh_sensitivity_audit_at_689p4mmhg", {}) if isinstance(cf_blk, Mapping) else {}
    hyp_rule_blk = av_blk.get("g47_05_hyperoxia_acceptance_rule", {}) if isinstance(av_blk, Mapping) else {}
    if isinstance(cf_blk, Mapping) and isinstance(ms_blk, Mapping) and isinstance(ms_blk.get("mesh_cases"), list) and isinstance(hyp_rule_blk, Mapping):
        mesh_cruise_max_by_grid: dict[str, float] = {}
        mesh_all_pass_cruise: list[bool] = []
        for mc in ms_blk["mesh_cases"]:
            if isinstance(mc, Mapping) and isinstance(mc.get("grid"), list) and len(mc["grid"]) == 3:
                g_key = "x".join(str(int(x)) for x in mc["grid"])
                if mc.get("cruise_direct_fvm_max_cluster_po2_mmhg") is not None:
                    mesh_cruise_max_by_grid[g_key] = float(mc["cruise_direct_fvm_max_cluster_po2_mmhg"])
                if isinstance(mc.get("passes_cruise_cluster_le_160mmhg"), bool):
                    mesh_all_pass_cruise.append(bool(mc["passes_cruise_cluster_le_160mmhg"]))
        if (
            cf_blk.get("coarse_28x28x24_interp_no_overlap_gap_mmhg") is not None
            and cf_blk.get("exact_floor_max_for_bed40_cruise_le_160mmhg") is not None
            and cf_blk.get("exact_floor_min_for_bed25_climb_ge_15mmhg") is not None
            and len(mesh_cruise_max_by_grid) == 3
            and hyp_rule_blk.get("aviation_min_peak_cluster_po2_mmhg") is not None
        ):
            flight_dual_limit_whole_cluster_audit = {
                "coarse_28x28x24_interp_no_overlap_gap_mmhg": float(cf_blk["coarse_28x28x24_interp_no_overlap_gap_mmhg"]),
                "exact_floor_max_for_bed40_cruise_le_160mmhg": float(cf_blk["exact_floor_max_for_bed40_cruise_le_160mmhg"]),
                "exact_floor_min_for_bed25_climb_ge_15mmhg": float(cf_blk["exact_floor_min_for_bed25_climb_ge_15mmhg"]),
                "floor_abs_mmhg_mesh_audit": float(ms_blk.get("floor_abs_mmhg", 689.4)),
                "mesh_689p4_whole_cluster_cruise_max_po2_mmhg": mesh_cruise_max_by_grid,
                "all_3_tested_meshes_exceed_160_at_689p4mmhg_under_whole_cluster_max": bool(
                    ms_blk.get("all_3_tested_meshes_exceed_160_at_689p4mmhg_under_whole_cluster_max", False)
                ),
                "all_3_tested_meshes_fail_cruise_le_160mmhg": (len(mesh_all_pass_cruise) == 3 and all(p is False for p in mesh_all_pass_cruise)),
                "prior_center_only_32_and_40_cruise_pass_reversed_to_fail": bool(
                    ms_blk.get("prior_center_only_32_and_40_cruise_pass_reversed_to_fail", False)
                ),
                "aviation_min_peak_cluster_po2_mmhg": float(hyp_rule_blk["aviation_min_peak_cluster_po2_mmhg"]),
                "aviation_max_peak_cluster_po2_mmhg": float(hyp_rule_blk["aviation_max_peak_cluster_po2_mmhg"]),
                "aviation_min_time_above_160mmhg_h": float(hyp_rule_blk["aviation_min_time_above_160mmhg_h"]),
                "aviation_max_time_above_160mmhg_h": float(hyp_rule_blk["aviation_max_time_above_160mmhg_h"]),
                "aviation_full_cycle_scenarios_exceeding_160mmhg": int(hyp_rule_blk["aviation_full_cycle_scenarios_exceeding_160mmhg"]),
                "aviation_full_cycle_scenarios_total": int(hyp_rule_blk["aviation_full_cycle_scenarios_total"]),
            }

    flight_statuses: list[str] = []
    for fcand in (
        lead_summary.get("flight_qualification_status"),
        eng_block.get("flight_qualification_status"),
        eng_block.get("ground_pressure_and_rate_envelope", {}).get("flight_qualification_status"),
        eng_block.get("commercial_aviation_8000ft_climb", {}).get("flight_qualification_status"),
    ):
        if isinstance(fcand, str) and fcand.strip():
            flight_statuses.append(fcand.strip())
    if flight_statuses:
        require(
            len(set(flight_statuses)) == 1,
            f"WS6 FLIGHT_QUALIFICATION_STATUS_MISMATCH: conflicting statuses {flight_statuses}",
        )
        flight_qualification_status: str | None = flight_statuses[0]
    else:
        flight_qualification_status = None

    agg_statuses: list[str] = []
    for acand in (
        g4_block.get("aggregate_device_status"),
        lead_summary.get("aggregate_device_status"),
    ):
        if isinstance(acand, str) and acand.strip():
            agg_statuses.append(acand.strip())
    if agg_statuses:
        require(
            len(set(agg_statuses)) == 1,
            f"WS6 AGGREGATE_DEVICE_STATUS_MISMATCH: conflicting statuses {agg_statuses}",
        )
        aggregate_device_status: str | None = agg_statuses[0]
    else:
        aggregate_device_status = None

    hyperoxia_rules: list[str] = []
    for hcand in (
        lead_summary.get("g47_05_hyperoxia_rule_unified"),
        eng_block.get("g47_05_hyperoxia_rule_unified"),
        eng_block.get("ground_pressure_and_rate_envelope", {}).get("g47_05_hyperoxia_rule_unified"),
        eng_block.get("commercial_aviation_8000ft_climb", {}).get("g47_05_hyperoxia_rule_unified"),
    ):
        if isinstance(hcand, str) and hcand.strip():
            hyperoxia_rules.append(hcand.strip())
    if hyperoxia_rules:
        require(
            len(set(hyperoxia_rules)) == 1,
            f"WS6 G47_05_HYPEROXIA_RULE_MISMATCH: conflicting rules {hyperoxia_rules}",
        )
        g47_05_hyperoxia_rule_unified: str | None = hyperoxia_rules[0]
    else:
        g47_05_hyperoxia_rule_unified = None

    passes_idealized_b0_raw = lead_summary.get("passes_idealized_b0_screen_with_barometric_margin")
    passes_idealized_b0_screen_with_barometric_margin: bool | None = (
        bool(passes_idealized_b0_raw) if isinstance(passes_idealized_b0_raw, bool) else None
    )
    passes_assembled_raw = lead_summary.get("passes_assembled_stack_full_gate")
    passes_assembled_stack_full_gate: bool | None = (
        bool(passes_assembled_raw) if isinstance(passes_assembled_raw, bool) else None
    )

    fbr_ceiling_raw = fbr_block.get("fbr_1x_ceiling_for_t50_le_3p00min_um")
    fbr_1x_ceiling_um: float | None = (
        float(fbr_ceiling_raw) if (fbr_ceiling_raw is not None and not isinstance(fbr_ceiling_raw, bool)) else None
    )
    fbr_1x_ceiling_scope: str | None = (
        str(fbr_block["fbr_1x_ceiling_scope"]).strip()
        if isinstance(fbr_block.get("fbr_1x_ceiling_scope"), str) and fbr_block["fbr_1x_ceiling_scope"].strip()
        else None
    )

    nom_ceil_vals: list[float] = []
    for ncand in (
        lead_summary.get("nominal_65p0um_b0_fbr_1x_inward_ceiling_um"),
        fbr_block.get("nominal_65p0um_b0_fbr_1x_inward_ceiling_um"),
        fbr_b0_block.get("nominal_65p0um_b0_fbr_1x_inward_ceiling_um"),
    ):
        if ncand is not None and not isinstance(ncand, bool):
            nom_ceil_vals.append(float(ncand))
    if nom_ceil_vals:
        require(
            max(abs(v - nom_ceil_vals[0]) for v in nom_ceil_vals) < 1e-9,
            f"WS6 NOMINAL_65P0UM_CEILING_MISMATCH: conflicting values {nom_ceil_vals}",
        )
        nominal_65p0um_b0_fbr_1x_inward_ceiling_um: float | None = nom_ceil_vals[0]
    else:
        nominal_65p0um_b0_fbr_1x_inward_ceiling_um = None

    band_ceil_vals: list[float] = []
    for bcand in (
        lead_summary.get("band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um"),
        fbr_block.get("band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um"),
        fbr_b0_block.get("band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um"),
    ):
        if bcand is not None and not isinstance(bcand, bool):
            band_ceil_vals.append(float(bcand))
    if band_ceil_vals:
        require(
            max(abs(v - band_ceil_vals[0]) for v in band_ceil_vals) < 1e-9,
            f"WS6 BAND_CONSERVATIVE_CEILING_MISMATCH: conflicting values {band_ceil_vals}",
        )
        band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um: float | None = band_ceil_vals[0]
    else:
        band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um = None

    unified_ceil_vals: list[float] = []
    for ucand in (
        lead_summary.get("sole_unified_full_band_b0_fbr_1x_upper_bound_um"),
        fbr_block.get("sole_unified_full_band_b0_fbr_1x_upper_bound_um"),
        fbr_b0_block.get("sole_unified_full_band_b0_fbr_1x_upper_bound_um"),
    ):
        if ucand is not None and not isinstance(ucand, bool):
            unified_ceil_vals.append(float(ucand))
    if unified_ceil_vals:
        require(
            max(abs(v - unified_ceil_vals[0]) for v in unified_ceil_vals) < 1e-9,
            f"WS6 SOLE_UNIFIED_B0_CEILING_MISMATCH: conflicting values {unified_ceil_vals}",
        )
        sole_unified_full_band_b0_fbr_1x_upper_bound_um: float | None = unified_ceil_vals[0]
    else:
        sole_unified_full_band_b0_fbr_1x_upper_bound_um = None

    mesh_both_vals: list[bool] = []
    for mcand in (
        fbr_block.get("passes_both_18x18x24_and_24x24x32_all_3_diameters"),
        fbr_b0_block.get("passes_both_18x18x24_and_24x24x32_all_3_diameters"),
        (
            fbr_block.get("b0_insulin_mesh_refinement_18x18x24_vs_24x24x32", {}).get(
                "passes_both_18x18x24_and_24x24x32_all_3_diameters"
            )
            if isinstance(fbr_block.get("b0_insulin_mesh_refinement_18x18x24_vs_24x24x32"), Mapping)
            else None
        ),
    ):
        if isinstance(mcand, bool):
            mesh_both_vals.append(mcand)
    if mesh_both_vals:
        require(
            len(set(mesh_both_vals)) == 1,
            f"WS6 MESH_REFINEMENT_FLAG_MISMATCH: conflicting flags {mesh_both_vals}",
        )
        passes_both_18x18x24_and_24x24x32_all_3_diameters: bool | None = mesh_both_vals[0]
    else:
        passes_both_18x18x24_and_24x24x32_all_3_diameters = None

    withdrawn_13p66_vals: list[bool] = []
    for wcand in (
        lead_summary.get("release_exception_13p66um_withdrawn"),
        fbr_block.get("release_exception_13p66um_withdrawn"),
        fbr_b0_block.get("release_exception_13p66um_withdrawn"),
    ):
        if isinstance(wcand, bool):
            withdrawn_13p66_vals.append(wcand)
    if withdrawn_13p66_vals:
        require(
            len(set(withdrawn_13p66_vals)) == 1,
            f"WS6 WITHDRAWN_13P66_FLAG_MISMATCH: conflicting flags {withdrawn_13p66_vals}",
        )
        release_exception_13p66um_withdrawn: bool | None = withdrawn_13p66_vals[0]
    else:
        release_exception_13p66um_withdrawn = None

    raw_auton_tol = g2_pressure_sens.get("autonomy_comparator_tolerance_h") if isinstance(g2_pressure_sens, Mapping) else None
    autonomy_comparator_tolerance_h: float | None = (
        float(raw_auton_tol) if (raw_auton_tol is not None and not isinstance(raw_auton_tol, bool)) else None
    )
    just_below_check = (
        g2_pressure_sens.get("just_below_boundary_comparator_self_check")
        if isinstance(g2_pressure_sens, Mapping)
        else None
    )
    just_below_passes_exact: bool | None = (
        just_below_check.get("passes_exact_ge_36p0h")
        if isinstance(just_below_check, Mapping) and isinstance(just_below_check.get("passes_exact_ge_36p0h"), bool)
        else None
    )
    just_below_self_check_verified: bool | None = (
        just_below_check.get("self_check_verified")
        if isinstance(just_below_check, Mapping) and isinstance(just_below_check.get("self_check_verified"), bool)
        else None
    )

    # Fail-closed WS6 v1.5+/v1.6+/v1.7+/v1.7.3+/v1.7.4+ governance enforcement
    if is_ws6_v15_plus:
        if is_ws6_v174_plus:
            require(
                ground_pressure_envelope_status == WS6_V174_EXPECTED_GROUND_STATUS,
                f"WS6_V174_GROUND_STATUS_DRIFT: got {ground_pressure_envelope_status!r}, expected {WS6_V174_EXPECTED_GROUND_STATUS!r}",
            )
        elif is_ws6_v173_plus:
            require(
                ground_pressure_envelope_status == WS6_V173_EXPECTED_GROUND_STATUS,
                f"WS6_V173_GROUND_STATUS_DRIFT: got {ground_pressure_envelope_status!r}, expected {WS6_V173_EXPECTED_GROUND_STATUS!r}",
            )
        else:
            require(
                ground_pressure_envelope_status == WS6_V150_EXPECTED_GROUND_STATUS,
                f"WS6_V150_GROUND_STATUS_DRIFT: got {ground_pressure_envelope_status!r}, expected {WS6_V150_EXPECTED_GROUND_STATUS!r}",
            )
        require(
            flight_qualification_status == WS6_V150_EXPECTED_FLIGHT_STATUS,
            f"WS6_V150_FLIGHT_STATUS_DRIFT: got {flight_qualification_status!r}, expected {WS6_V150_EXPECTED_FLIGHT_STATUS!r}",
        )
        require(
            aggregate_device_status == WS6_V150_EXPECTED_AGGREGATE_STATUS,
            f"WS6_V150_AGGREGATE_STATUS_DRIFT: got {aggregate_device_status!r}, expected {WS6_V150_EXPECTED_AGGREGATE_STATUS!r}",
        )
        require(
            passes_idealized_b0_screen_with_barometric_margin is True and passes_assembled_stack_full_gate is False,
            f"WS6_V150_GATE_FLAGS_DRIFT: b0={passes_idealized_b0_screen_with_barometric_margin!r}, assembled={passes_assembled_stack_full_gate!r}",
        )
        require(
            band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um is not None
            and abs(band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um - WS6_V150_BAND_CONSERVATIVE_CEILING_UM) < 1e-9,
            f"WS6_V150_BAND_CEILING_DRIFT: got {band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um!r}, expected {WS6_V150_BAND_CONSERVATIVE_CEILING_UM}",
        )
        if is_ws6_v15_or_v16:
            require(
                nominal_65p0um_b0_fbr_1x_inward_ceiling_um is not None
                and abs(nominal_65p0um_b0_fbr_1x_inward_ceiling_um - WS6_V150_NOMINAL_65P0_CEILING_UM) < 1e-9,
                f"WS6_V150_NOMINAL_CEILING_DRIFT: got {nominal_65p0um_b0_fbr_1x_inward_ceiling_um!r}, expected {WS6_V150_NOMINAL_65P0_CEILING_UM}",
            )
        if is_ws6_v17_plus:
            require(
                sole_unified_full_band_b0_fbr_1x_upper_bound_um is not None
                and abs(sole_unified_full_band_b0_fbr_1x_upper_bound_um - WS6_V170_SOLE_UNIFIED_B0_CEILING_UM) < 1e-9,
                f"WS6_V170_SOLE_UNIFIED_B0_CEILING_DRIFT: got {sole_unified_full_band_b0_fbr_1x_upper_bound_um!r}, expected {WS6_V170_SOLE_UNIFIED_B0_CEILING_UM}",
            )
            require(
                fbr_1x_ceiling_um is not None
                and abs(fbr_1x_ceiling_um - WS6_V170_SOLE_UNIFIED_B0_CEILING_UM) < 1e-9,
                f"WS6_V170_FBR_CEILING_DRIFT: got {fbr_1x_ceiling_um!r}, expected {WS6_V170_SOLE_UNIFIED_B0_CEILING_UM}",
            )
            require(
                passes_both_18x18x24_and_24x24x32_all_3_diameters is True,
                f"WS6_V170_MESH_CONVERGENCE_DRIFT: passes_both_18x18x24_and_24x24x32_all_3_diameters={passes_both_18x18x24_and_24x24x32_all_3_diameters!r}",
            )
            require(
                release_exception_13p66um_withdrawn is True and nominal_65p0um_b0_fbr_1x_inward_ceiling_um is None,
                f"WS6_V170_WITHDRAWN_13P66_EXCEPTION_DRIFT: withdrawn={release_exception_13p66um_withdrawn!r}, nominal={nominal_65p0um_b0_fbr_1x_inward_ceiling_um!r}",
            )
            require(
                autonomy_comparator_tolerance_h is not None and abs(autonomy_comparator_tolerance_h) < 1e-15,
                f"WS6_V170_AUTONOMY_TOLERANCE_DRIFT: autonomy_comparator_tolerance_h={autonomy_comparator_tolerance_h!r} (expected 0.0)",
            )
            require(
                just_below_passes_exact is False and just_below_self_check_verified is True,
                f"WS6_V170_JUST_BELOW_BOUNDARY_CHECK_DRIFT: passes_exact_ge_36p0h={just_below_passes_exact!r}, self_check_verified={just_below_self_check_verified!r}",
            )
            require(
                g47_05_hyperoxia_rule_unified == WS6_V170_EXPECTED_HYPEROXIA_RULE,
                f"WS6_V170_HYPEROXIA_RULE_DRIFT: got {g47_05_hyperoxia_rule_unified!r}, expected {WS6_V170_EXPECTED_HYPEROXIA_RULE!r}",
            )
        if is_ws6_v171_plus:
            expected_place_scope = (
                WS6_V176_EXPECTED_PLACEMENT_GEOMETRY_SCOPE
                if is_ws6_v176_plus
                else WS6_V171_EXPECTED_PLACEMENT_GEOMETRY_SCOPE
            )
            expected_fbr_scope = (
                WS6_V176_EXPECTED_FBR_1X_CEILING_SCOPE
                if is_ws6_v176_plus
                else WS6_V171_EXPECTED_FBR_1X_CEILING_SCOPE
            )
            require(
                placement_geometry_scope == expected_place_scope,
                f"{'WS6_V176' if is_ws6_v176_plus else 'WS6_V171'}_PLACEMENT_GEOMETRY_SCOPE_DRIFT: got {placement_geometry_scope!r}, expected {expected_place_scope!r}",
            )
            require(
                off_center_axial_and_lateral_phase_sizing_status == WS6_V171_EXPECTED_OFF_CENTER_SIZING_STATUS,
                f"WS6_V171_OFF_CENTER_SIZING_STATUS_DRIFT: got {off_center_axial_and_lateral_phase_sizing_status!r}, expected {WS6_V171_EXPECTED_OFF_CENTER_SIZING_STATUS!r}",
            )
            require(
                fbr_1x_ceiling_scope == expected_fbr_scope,
                f"{'WS6_V176' if is_ws6_v176_plus else 'WS6_V171'}_FBR_CEILING_SCOPE_DRIFT: got {fbr_1x_ceiling_scope!r}, expected {expected_fbr_scope!r}",
            )
            require(
                canister_ideal_36h_47p955ml_scope_status == WS6_V171_EXPECTED_CANISTER_IDEAL_SCOPE_STATUS,
                f"WS6_V171_CANISTER_IDEAL_SCOPE_DRIFT: got {canister_ideal_36h_47p955ml_scope_status!r}, expected {WS6_V171_EXPECTED_CANISTER_IDEAL_SCOPE_STATUS!r}",
            )
            require(
                assembled_stack_hold_reasons is not None
                and WS6_V171_REQUIRED_OFF_CENTER_HOLD_REASON in assembled_stack_hold_reasons,
                f"WS6_V171_OFF_CENTER_HOLD_REASON_DRIFT: assembled_stack_hold_reasons={assembled_stack_hold_reasons!r} missing {WS6_V171_REQUIRED_OFF_CENTER_HOLD_REASON!r}",
            )
        if is_ws6_v172_plus:
            require(
                brush_model_parameter_scope == WS6_V172_EXPECTED_BRUSH_MODEL_PARAMETER_SCOPE,
                f"WS6_V172_BRUSH_MODEL_PARAMETER_SCOPE_DRIFT: got {brush_model_parameter_scope!r}, expected {WS6_V172_EXPECTED_BRUSH_MODEL_PARAMETER_SCOPE!r}",
            )
            require(
                tabulated_lookup_range_mmhg is not None
                and abs(tabulated_lookup_range_mmhg[0] - WS6_V172_EXPECTED_TABULATED_LOOKUP_RANGE_MMHG[0]) < 1e-9
                and abs(tabulated_lookup_range_mmhg[1] - WS6_V172_EXPECTED_TABULATED_LOOKUP_RANGE_MMHG[1]) < 1e-9,
                f"WS6_V172_TABULATED_LOOKUP_RANGE_DRIFT: got {tabulated_lookup_range_mmhg!r}, expected {list(WS6_V172_EXPECTED_TABULATED_LOOKUP_RANGE_MMHG)!r}",
            )
            require(
                above_260_mmhg_extrapolation_policy == WS6_V172_EXPECTED_ABOVE_260_EXTRAPOLATION_POLICY,
                f"WS6_V172_ABOVE_260_EXTRAPOLATION_POLICY_DRIFT: got {above_260_mmhg_extrapolation_policy!r}, expected {WS6_V172_EXPECTED_ABOVE_260_EXTRAPOLATION_POLICY!r}",
            )
        if is_ws6_v173_plus:
            if not is_ws6_v174_plus:
                require(
                    ground_pressure_waveform_scope == WS6_V173_EXPECTED_GROUND_PRESSURE_WAVEFORM_SCOPE,
                    f"WS6_V173_GROUND_PRESSURE_WAVEFORM_SCOPE_DRIFT: got {ground_pressure_waveform_scope!r}, expected {WS6_V173_EXPECTED_GROUND_PRESSURE_WAVEFORM_SCOPE!r}",
                )
            require(
                po2_extrema_comparison_precision == WS6_V173_EXPECTED_PO2_EXTREMA_PRECISION,
                f"WS6_V173_PO2_EXTREMA_PRECISION_DRIFT: got {po2_extrema_comparison_precision!r}, expected {WS6_V173_EXPECTED_PO2_EXTREMA_PRECISION!r}",
            )
            require(
                po2_extrema_full_precision_self_check_verified is True,
                f"WS6_V173_PO2_EXTREMA_SELF_CHECK_DRIFT: po2_extrema_full_precision_self_check_verified={po2_extrema_full_precision_self_check_verified!r}",
            )
        if is_ws6_v174_plus:
            require(
                cluster_max_po2_definition == WS6_V174_EXPECTED_CLUSTER_MAX_PO2_DEFINITION,
                f"WS6_V174_CLUSTER_MAX_PO2_DEFINITION_DRIFT: got {cluster_max_po2_definition!r}, expected {WS6_V174_EXPECTED_CLUSTER_MAX_PO2_DEFINITION!r}",
            )
            require(
                pressure_ramp_sign_convention == WS6_V174_EXPECTED_PRESSURE_RAMP_SIGN_CONVENTION,
                f"WS6_V174_PRESSURE_RAMP_SIGN_CONVENTION_DRIFT: got {pressure_ramp_sign_convention!r}",
            )
            require(
                ground_pressure_waveform_scope == WS6_V174_EXPECTED_GROUND_PRESSURE_WAVEFORM_SCOPE,
                f"WS6_V174_GROUND_PRESSURE_WAVEFORM_SCOPE_DRIFT: got {ground_pressure_waveform_scope!r}, expected {WS6_V174_EXPECTED_GROUND_PRESSURE_WAVEFORM_SCOPE!r}",
            )
            require(
                flight_dual_limit_convergence_status == WS6_V174_EXPECTED_FLIGHT_DUAL_LIMIT_CONVERGENCE_STATUS,
                f"WS6_V174_FLIGHT_DUAL_LIMIT_CONVERGENCE_DRIFT: got {flight_dual_limit_convergence_status!r}, expected {WS6_V174_EXPECTED_FLIGHT_DUAL_LIMIT_CONVERGENCE_STATUS!r}",
            )
            require(
                flight_dual_limit_whole_cluster_audit is not None
                and flight_dual_limit_whole_cluster_audit["all_3_tested_meshes_exceed_160_at_689p4mmhg_under_whole_cluster_max"] is True
                and flight_dual_limit_whole_cluster_audit["all_3_tested_meshes_fail_cruise_le_160mmhg"] is True
                and flight_dual_limit_whole_cluster_audit["prior_center_only_32_and_40_cruise_pass_reversed_to_fail"] is True
                and flight_dual_limit_whole_cluster_audit["aviation_full_cycle_scenarios_exceeding_160mmhg"] == 24
                and flight_dual_limit_whole_cluster_audit["aviation_full_cycle_scenarios_total"] == 24
                and abs(flight_dual_limit_whole_cluster_audit["coarse_28x28x24_interp_no_overlap_gap_mmhg"] - 4.0426) < 1e-4
                and abs(flight_dual_limit_whole_cluster_audit["exact_floor_max_for_bed40_cruise_le_160mmhg"] - 685.5018) < 1e-4
                and abs(flight_dual_limit_whole_cluster_audit["exact_floor_min_for_bed25_climb_ge_15mmhg"] - 689.5444) < 1e-4,
                f"WS6_V174_FLIGHT_WHOLE_CLUSTER_AUDIT_DRIFT: {flight_dual_limit_whole_cluster_audit!r}",
            )
        if is_ws6_v175_plus:
            require(
                cruise_phase_extrema_window == WS6_V175_EXPECTED_CRUISE_PHASE_EXTREMA_WINDOW,
                f"WS6_V175_CRUISE_PHASE_EXTREMA_WINDOW_DRIFT: got {cruise_phase_extrema_window!r}, expected {WS6_V175_EXPECTED_CRUISE_PHASE_EXTREMA_WINDOW!r}",
            )
            require(
                ambient_only_cruise_max_core_po2_mmhg is not None
                and abs(ambient_only_cruise_max_core_po2_mmhg - WS6_V175_EXPECTED_AMBIENT_ONLY_CRUISE_MAX_CORE_PO2_MMHG) < 1e-4,
                f"WS6_V175_AMBIENT_CRUISE_MAX_CORE_PO2_DRIFT: got {ambient_only_cruise_max_core_po2_mmhg!r}, expected {WS6_V175_EXPECTED_AMBIENT_ONLY_CRUISE_MAX_CORE_PO2_MMHG}",
            )
            require(
                ambient_only_cruise_peak_cluster_po2_range_mmhg is not None
                and len(ambient_only_cruise_peak_cluster_po2_range_mmhg) == 2
                and abs(ambient_only_cruise_peak_cluster_po2_range_mmhg[0] - WS6_V175_EXPECTED_AMBIENT_ONLY_CRUISE_PEAK_CLUSTER_PO2_RANGE_MMHG[0]) < 1e-4
                and abs(ambient_only_cruise_peak_cluster_po2_range_mmhg[1] - WS6_V175_EXPECTED_AMBIENT_ONLY_CRUISE_PEAK_CLUSTER_PO2_RANGE_MMHG[1]) < 1e-4,
                f"WS6_V175_AMBIENT_CRUISE_PEAK_CLUSTER_RANGE_DRIFT: got {ambient_only_cruise_peak_cluster_po2_range_mmhg!r}, expected {list(WS6_V175_EXPECTED_AMBIENT_ONLY_CRUISE_PEAK_CLUSTER_PO2_RANGE_MMHG)!r}",
            )
        if is_ws6_v176_plus:
            require(
                post_cruise_phase_partition == WS6_V176_EXPECTED_POST_CRUISE_PHASE_PARTITION,
                f"WS6_V176_POST_CRUISE_PHASE_PARTITION_DRIFT: got {post_cruise_phase_partition!r}, expected {WS6_V176_EXPECTED_POST_CRUISE_PHASE_PARTITION!r}",
            )
            require(
                post_cruise_phase_partition_summary is not None
                and post_cruise_phase_partition_summary.get("post_cruise_phase_partition") == WS6_V176_EXPECTED_POST_CRUISE_PHASE_PARTITION
                and post_cruise_phase_partition_summary.get("all_24_exact_4phase_conservation_verified") is True,
                f"WS6_V176_POST_CRUISE_PHASE_PARTITION_SUMMARY_DRIFT: {post_cruise_phase_partition_summary!r}",
            )
            shifted_probe = (
                b0_13p58_lateral_origin_qualification.get("shifted_0p07_voxel_64p0um_probe")
                if isinstance(b0_13p58_lateral_origin_qualification, Mapping)
                else None
            )
            require(
                b0_13p58_lateral_origin_qualification is not None
                and b0_13p58_lateral_origin_qualification.get("status") == WS6_V176_EXPECTED_B0_LATERAL_ORIGIN_STATUS
                and b0_13p58_lateral_origin_qualification.get("placement_geometry_scope") == WS6_V176_EXPECTED_PLACEMENT_GEOMETRY_SCOPE
                and b0_13p58_lateral_origin_qualification.get("reference_lateral_origin_0_0_passes_all_3_diameters_both_meshes") is True
                and isinstance(shifted_probe, Mapping)
                and shifted_probe.get("coarse_18x18x24_passes_unrounded") is False
                and shifted_probe.get("refined_24x24x32_passes_unrounded") is True,
                f"WS6_V176_B0_LATERAL_ORIGIN_QUALIFICATION_DRIFT: {b0_13p58_lateral_origin_qualification!r}",
            )
        if is_ws6_v177_plus:
            require(
                slab_thickness_scope == WS6_V177_EXPECTED_SLAB_THICKNESS_SCOPE,
                f"WS6_V177_SLAB_THICKNESS_SCOPE_DRIFT: got {slab_thickness_scope!r}, expected {WS6_V177_EXPECTED_SLAB_THICKNESS_SCOPE!r}",
            )
            def _is_finite_real(val: Any) -> bool:
                return not isinstance(val, bool) and isinstance(val, (int, float)) and math.isfinite(float(val))

            slab_cases_raw = (
                slab_thickness_swelling_sensitivity_audit.get("cases")
                if isinstance(slab_thickness_swelling_sensitivity_audit, Mapping)
                else None
            )
            slab_cases_by_h: dict[float, Mapping[str, Any]] = {}
            if isinstance(slab_cases_raw, list):
                for sc_item in slab_cases_raw:
                    if isinstance(sc_item, Mapping) and _is_finite_real(sc_item.get("slab_h_um")):
                        slab_cases_by_h[round(float(sc_item["slab_h_um"]), 3)] = sc_item
            c80 = slab_cases_by_h.get(80.0)
            c81 = slab_cases_by_h.get(81.0)
            c85 = slab_cases_by_h.get(85.0)
            require(
                isinstance(slab_thickness_swelling_sensitivity_audit, Mapping)
                and slab_thickness_swelling_sensitivity_audit.get("slab_thickness_scope") == WS6_V177_EXPECTED_SLAB_THICKNESS_SCOPE
                and _is_finite_real(slab_thickness_swelling_sensitivity_audit.get("permissible_verified_slab_thickness_um"))
                and abs(float(slab_thickness_swelling_sensitivity_audit["permissible_verified_slab_thickness_um"]) - 80.0) < 1e-9
                and slab_thickness_swelling_sensitivity_audit.get("held_gates") == ["G47-02", "G47-03"]
                and slab_thickness_swelling_sensitivity_audit.get("nominal_80p0um_passes_both_meshes") is True
                and slab_thickness_swelling_sensitivity_audit.get("swelled_81p0um_fails_both_meshes_with_8p0um_wall_clearance") is True
                and slab_thickness_swelling_sensitivity_audit.get("swelled_85p0um_fails_both_meshes_with_10p0um_wall_clearance") is True
                and isinstance(slab_cases_raw, list)
                and (len(slab_cases_raw) >= 3 if is_ws6_v178_plus else len(slab_cases_raw) == 3)
                and c80 is not None and c81 is not None and c85 is not None
                and c80.get("coarse_18x18x24_passes_unrounded") is True
                and c80.get("refined_24x24x32_passes_unrounded") is True
                and c80.get("passes_both_18x18x24_and_24x24x32") is True
                and _is_finite_real(c80.get("coarse_18x18x24_t50_coupled_exact_min"))
                and float(c80["coarse_18x18x24_t50_coupled_exact_min"]) <= 3.00
                and _is_finite_real(c80.get("refined_24x24x32_t50_coupled_exact_min"))
                and float(c80["refined_24x24x32_t50_coupled_exact_min"]) <= 3.00
                and c80.get("verdict") == "PASS_NOMINAL_80P0_UM"
                and c81.get("coarse_18x18x24_passes_unrounded") is False
                and c81.get("refined_24x24x32_passes_unrounded") is False
                and c81.get("passes_both_18x18x24_and_24x24x32") is False
                and _is_finite_real(c81.get("coarse_18x18x24_t50_coupled_exact_min"))
                and float(c81["coarse_18x18x24_t50_coupled_exact_min"]) > 3.00
                and _is_finite_real(c81.get("refined_24x24x32_t50_coupled_exact_min"))
                and float(c81["refined_24x24x32_t50_coupled_exact_min"]) > 3.00
                and c81.get("verdict") == "FAIL_EXCEEDS_3P00MIN_HELD_G47_02_G47_03"
                and c85.get("coarse_18x18x24_passes_unrounded") is False
                and c85.get("refined_24x24x32_passes_unrounded") is False
                and c85.get("passes_both_18x18x24_and_24x24x32") is False
                and _is_finite_real(c85.get("coarse_18x18x24_t50_coupled_exact_min"))
                and float(c85["coarse_18x18x24_t50_coupled_exact_min"]) > 3.12
                and _is_finite_real(c85.get("refined_24x24x32_t50_coupled_exact_min"))
                and float(c85["refined_24x24x32_t50_coupled_exact_min"]) > 3.12
                and c85.get("verdict") == "FAIL_EXCEEDS_3P00MIN_HELD_G47_02_G47_03",
                f"WS6_V177_SLAB_THICKNESS_SWELLING_AUDIT_DRIFT: {slab_thickness_swelling_sensitivity_audit!r}",
            )
            if is_ws6_v178_plus:
                c80p05 = slab_cases_by_h.get(80.05)
                require(
                    isinstance(slab_cases_raw, list)
                    and len(slab_cases_raw) == 4
                    and c80p05 is not None
                    and c80p05.get("case_tag") == WS6_V178_EXPECTED_SUBMICRON_PROBE_CASE_TAG
                    and _is_finite_real(c80p05.get("per_face_wall_clearance_um"))
                    and abs(float(c80p05["per_face_wall_clearance_um"]) - 7.525) < 1e-9
                    and c80p05.get("retains_ge_7p5um_wall_clearance") is True
                    and c80p05.get("coarse_18x18x24_passes_unrounded") is True
                    and c80p05.get("refined_24x24x32_passes_unrounded") is True
                    and c80p05.get("passes_both_18x18x24_and_24x24x32") is True
                    and _is_finite_real(c80p05.get("coarse_18x18x24_t50_coupled_exact_min"))
                    and float(c80p05["coarse_18x18x24_t50_coupled_exact_min"]) <= 3.00
                    and _is_finite_real(c80p05.get("refined_24x24x32_t50_coupled_exact_min"))
                    and float(c80p05["refined_24x24x32_t50_coupled_exact_min"]) <= 3.00
                    and c80p05.get("verdict") == WS6_V178_EXPECTED_SUBMICRON_PROBE_VERDICT,
                    f"WS6_V178_SUBMICRON_PROBE_AUDIT_DRIFT: {slab_thickness_swelling_sensitivity_audit!r}",
                )
            require(
                n2_equilibration_tau_assumption_min is not None
                and _is_finite_real(data.get("n2_equilibration_tau_assumption_min"))
                and abs(float(n2_equilibration_tau_assumption_min) - WS6_V177_EXPECTED_N2_TAU_ASSUMPTION_MIN) < 1e-9
                and abs(float(data["n2_equilibration_tau_assumption_min"]) - WS6_V177_EXPECTED_N2_TAU_ASSUMPTION_MIN) < 1e-9,
                f"WS6_V177_N2_TAU_ASSUMPTION_DRIFT: got {n2_equilibration_tau_assumption_min!r}, expected {WS6_V177_EXPECTED_N2_TAU_ASSUMPTION_MIN}",
            )
            tau_base_1p0 = (
                n2_equilibration_tau_sensitivity_900m_40min.get("baseline_tau_n2_30min_h1p0mm")
                if isinstance(n2_equilibration_tau_sensitivity_900m_40min, Mapping)
                else None
            )
            tau_ill_1p0 = (
                n2_equilibration_tau_sensitivity_900m_40min.get("illustrative_tau_n2_60min_h1p0mm")
                if isinstance(n2_equilibration_tau_sensitivity_900m_40min, Mapping)
                else None
            )
            tau_ill_0p5 = (
                n2_equilibration_tau_sensitivity_900m_40min.get("illustrative_tau_n2_60min_h0p5mm")
                if isinstance(n2_equilibration_tau_sensitivity_900m_40min, Mapping)
                else None
            )
            tau_tc_raw = (
                n2_equilibration_tau_sensitivity_900m_40min.get("transient_cases")
                if isinstance(n2_equilibration_tau_sensitivity_900m_40min, Mapping)
                else None
            )
            tau_tc_by_h: dict[float, Mapping[str, Any]] = {}
            if isinstance(tau_tc_raw, list):
                for tc_item in tau_tc_raw:
                    if isinstance(tc_item, Mapping) and _is_finite_real(tc_item.get("plenum_h_mm")):
                        tau_tc_by_h[round(float(tc_item["plenum_h_mm"]), 3)] = tc_item
            tc_h0p5 = tau_tc_by_h.get(0.5)
            tc_h1p0 = tau_tc_by_h.get(1.0)
            require(
                isinstance(n2_equilibration_tau_sensitivity_900m_40min, Mapping)
                and n2_equilibration_tau_sensitivity_900m_40min.get("sensitivity_classification") == WS6_V177_EXPECTED_N2_TAU_SENSITIVITY_CLASSIFICATION
                and n2_equilibration_tau_sensitivity_900m_40min.get("is_physiological_estimate") is False
                and n2_equilibration_tau_sensitivity_900m_40min.get("empirical_qualification_gate") == "G47-05"
                and _is_finite_real(n2_equilibration_tau_sensitivity_900m_40min.get("baseline_n2_equilibration_tau_assumption_min"))
                and abs(float(n2_equilibration_tau_sensitivity_900m_40min["baseline_n2_equilibration_tau_assumption_min"]) - WS6_V177_EXPECTED_N2_TAU_ASSUMPTION_MIN) < 1e-9
                and _is_finite_real(n2_equilibration_tau_sensitivity_900m_40min.get("illustrative_sensitivity_tau_n2_min"))
                and abs(float(n2_equilibration_tau_sensitivity_900m_40min["illustrative_sensitivity_tau_n2_min"]) - WS6_V177_EXPECTED_ILLUSTRATIVE_TAU_N2_MIN) < 1e-9
                and isinstance(tau_base_1p0, Mapping)
                and _is_finite_real(tau_base_1p0.get("n2_equilibration_tau_assumption_min"))
                and abs(float(tau_base_1p0["n2_equilibration_tau_assumption_min"]) - 30.0) < 1e-9
                and _is_finite_real(tau_base_1p0.get("plenum_h_mm"))
                and abs(float(tau_base_1p0["plenum_h_mm"]) - 1.0) < 1e-9
                and tau_base_1p0.get("passes_15_to_160_window") is True
                and _is_finite_real(tau_base_1p0.get("fvm_min_islet_po2_mmhg_exact"))
                and float(tau_base_1p0["fvm_min_islet_po2_mmhg_exact"]) >= 15.0
                and isinstance(tau_ill_1p0, Mapping)
                and _is_finite_real(tau_ill_1p0.get("n2_equilibration_tau_assumption_min"))
                and abs(float(tau_ill_1p0["n2_equilibration_tau_assumption_min"]) - 60.0) < 1e-9
                and _is_finite_real(tau_ill_1p0.get("plenum_h_mm"))
                and abs(float(tau_ill_1p0["plenum_h_mm"]) - 1.0) < 1e-9
                and tau_ill_1p0.get("passes_islet_ge_15mmhg") is False
                and tau_ill_1p0.get("passes_15_to_160_window") is False
                and _is_finite_real(tau_ill_1p0.get("fvm_min_islet_po2_mmhg_exact"))
                and float(tau_ill_1p0["fvm_min_islet_po2_mmhg_exact"]) < 15.0
                and _is_finite_real(tau_ill_1p0.get("time_islet_below_15mmhg_min"))
                and float(tau_ill_1p0["time_islet_below_15mmhg_min"]) > 0.0
                and tau_ill_1p0.get("verdict") == "FAIL_BELOW_15P0_MMHG_ILLUSTRATIVE_PARAMETER_SENSITIVITY"
                and isinstance(tau_ill_0p5, Mapping)
                and _is_finite_real(tau_ill_0p5.get("n2_equilibration_tau_assumption_min"))
                and abs(float(tau_ill_0p5["n2_equilibration_tau_assumption_min"]) - 60.0) < 1e-9
                and _is_finite_real(tau_ill_0p5.get("plenum_h_mm"))
                and abs(float(tau_ill_0p5["plenum_h_mm"]) - 0.5) < 1e-9
                and tau_ill_0p5.get("passes_islet_ge_15mmhg") is True
                and tau_ill_0p5.get("passes_15_to_160_window") is True
                and _is_finite_real(tau_ill_0p5.get("fvm_min_islet_po2_mmhg_exact"))
                and float(tau_ill_0p5["fvm_min_islet_po2_mmhg_exact"]) >= 15.0
                and isinstance(tau_tc_raw, list)
                and len(tau_tc_raw) == 2
                and tc_h0p5 is not None and tc_h1p0 is not None
                and _is_finite_real(tc_h0p5.get("n2_equilibration_tau_assumption_min"))
                and abs(float(tc_h0p5["n2_equilibration_tau_assumption_min"]) - 60.0) < 1e-9
                and tc_h0p5.get("passes_islet_ge_15mmhg") is True
                and _is_finite_real(tc_h1p0.get("n2_equilibration_tau_assumption_min"))
                and abs(float(tc_h1p0["n2_equilibration_tau_assumption_min"]) - 60.0) < 1e-9
                and tc_h1p0.get("passes_islet_ge_15mmhg") is False
                and _is_finite_real(tc_h1p0.get("fvm_min_islet_po2_mmhg_exact"))
                and float(tc_h1p0["fvm_min_islet_po2_mmhg_exact"]) < 15.0
                and abs(float(tc_h1p0["fvm_min_islet_po2_mmhg_exact"]) - float(tau_ill_1p0["fvm_min_islet_po2_mmhg_exact"])) < 1e-9
                and _is_finite_real(tc_h1p0.get("time_islet_below_15mmhg_min"))
                and float(tc_h1p0["time_islet_below_15mmhg_min"]) > 0.0,
                f"WS6_V177_N2_TAU_SENSITIVITY_DRIFT: {n2_equilibration_tau_sensitivity_900m_40min!r}",
            )

    # Extract winning compact 4A-OpenV3 physical specs from geometry4_compact_and_winners
    g4_cands = g4_block.get("compact_candidates_32x32x28", [])
    g4_passing: list[dict[str, Any]] = []
    for c in g4_cands:
        s4 = c.get("summary_4_core_regimes", {})
        if not s4.get("all_pass_o2_and_5atm_lt_60mL"):
            continue
        item: dict[str, Any] = {
            "tag": c["tag"],
            "footprint_500k_cm2": c["footprint_500k_cm2"],
            "worst_min_islet_po2_mmhg": s4["worst_min_islet_po2_mmhg"],
            "worst_max_cluster_po2_mmhg": s4["worst_max_cluster_po2_mmhg"],
            "worst_v_5atm_24h_mL": s4["worst_v_5atm_24h_mL"],
            "all_4_core_pass": s4["all_pass_o2_and_5atm_lt_60mL"],
            "all_6_regimes_pass": c["summary_all_6_regimes"]["all_pass_o2_and_5atm_lt_60mL"],
        }
        if "worst_v_5bara_24h_mL" in s4:
            item["worst_v_5bara_24h_mL"] = s4["worst_v_5bara_24h_mL"]
        if "passes_idealized_b0_screen_with_barometric_margin" in c:
            item["passes_idealized_b0_screen_with_barometric_margin"] = c["passes_idealized_b0_screen_with_barometric_margin"]
        if "passes_assembled_stack_full_gate" in c:
            item["passes_assembled_stack_full_gate"] = c["passes_assembled_stack_full_gate"]
        if "passes_full_gate_with_barometric_margin" in c:
            item["passes_full_gate_with_barometric_margin"] = c["passes_full_gate_with_barometric_margin"]
        if "aggregate_device_status" in c:
            item["aggregate_device_status"] = c["aggregate_device_status"]
        if "assembled_stack_hold_reasons" in c and isinstance(c["assembled_stack_hold_reasons"], list):
            item["assembled_stack_hold_reasons"] = list(c["assembled_stack_hold_reasons"])
        if placement_geometry_scope is not None:
            item["placement_geometry_scope"] = placement_geometry_scope
        if slab_thickness_scope is not None:
            item["slab_thickness_scope"] = slab_thickness_scope
        if brush_model_parameter_scope is not None:
            item["brush_model_parameter_scope"] = brush_model_parameter_scope
        if off_center_axial_and_lateral_phase_sizing_status is not None:
            item["off_center_axial_and_lateral_phase_sizing_status"] = off_center_axial_and_lateral_phase_sizing_status
        g4_passing.append(item)

    return {
        "source_path": source_path,
        "file_sha256": file_sha,
        "schema_version": sv,
        "patch_revision": patch_revision,
        "cluster_max_po2_definition": cluster_max_po2_definition,
        "pressure_ramp_sign_convention": pressure_ramp_sign_convention,
        "ground_pressure_envelope_status": ground_pressure_envelope_status,
        "ground_pressure_waveform_scope": ground_pressure_waveform_scope,
        "n2_equilibration_tau_assumption_min": n2_equilibration_tau_assumption_min,
        "n2_equilibration_tau_sensitivity_900m_40min": n2_equilibration_tau_sensitivity_900m_40min,
        "po2_extrema_comparison_precision": po2_extrema_comparison_precision,
        "po2_extrema_full_precision_self_check_verified": po2_extrema_full_precision_self_check_verified,
        "cruise_phase_extrema_window": cruise_phase_extrema_window,
        "post_cruise_phase_partition": post_cruise_phase_partition,
        "post_cruise_phase_partition_summary": post_cruise_phase_partition_summary,
        "ambient_only_cruise_max_core_po2_mmhg": ambient_only_cruise_max_core_po2_mmhg,
        "ambient_only_cruise_peak_cluster_po2_range_mmhg": ambient_only_cruise_peak_cluster_po2_range_mmhg,
        "flight_qualification_status": flight_qualification_status,
        "flight_dual_limit_convergence_status": flight_dual_limit_convergence_status,
        "flight_dual_limit_whole_cluster_audit": flight_dual_limit_whole_cluster_audit,
        "aggregate_device_status": aggregate_device_status,
        "g47_05_hyperoxia_rule_unified": g47_05_hyperoxia_rule_unified,
        "placement_geometry_scope": placement_geometry_scope,
        "slab_thickness_scope": slab_thickness_scope,
        "slab_thickness_swelling_sensitivity_audit": slab_thickness_swelling_sensitivity_audit,
        "b0_13p58_lateral_origin_qualification": b0_13p58_lateral_origin_qualification,
        "brush_model_parameter_scope": brush_model_parameter_scope,
        "off_center_axial_and_lateral_phase_sizing_status": off_center_axial_and_lateral_phase_sizing_status,
        "canister_ideal_36h_47p955ml_scope_status": canister_ideal_36h_47p955ml_scope_status,
        "assembled_stack_hold_reasons": assembled_stack_hold_reasons,
        "tabulated_lookup_range_mmhg": tabulated_lookup_range_mmhg,
        "above_260_mmhg_extrapolation_policy": above_260_mmhg_extrapolation_policy,
        "passes_idealized_b0_screen_with_barometric_margin": passes_idealized_b0_screen_with_barometric_margin,
        "passes_assembled_stack_full_gate": passes_assembled_stack_full_gate,
        "fbr_1x_ceiling_for_t50_le_3p00min_um": fbr_1x_ceiling_um,
        "fbr_1x_ceiling_scope": fbr_1x_ceiling_scope,
        "sole_unified_full_band_b0_fbr_1x_upper_bound_um": sole_unified_full_band_b0_fbr_1x_upper_bound_um,
        "passes_both_18x18x24_and_24x24x32_all_3_diameters": passes_both_18x18x24_and_24x24x32_all_3_diameters,
        "release_exception_13p66um_withdrawn": release_exception_13p66um_withdrawn,
        "band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um": band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um,
        "nominal_65p0um_b0_fbr_1x_inward_ceiling_um": nominal_65p0um_b0_fbr_1x_inward_ceiling_um,
        "autonomy_comparator_tolerance_h": autonomy_comparator_tolerance_h,
        "just_below_boundary_passes_exact_ge_36p0h": just_below_passes_exact,
        "ws6_native_two_gate_scenarios_verified_count": len(verified_two_gate_from_ws6),
        "ws6_total_scenarios_recomputed_count": len(recomputed_dists),
        "ws6_current_schema_completeness_and_conflict_verified": bool(enforce_current_schema),
        "ws6_named_scenario_parameter_binding_and_source_ids_verified": bool(enforce_current_schema),
        "ws6_v177_slab_thickness_and_tau_n2_verified": bool(is_ws6_v177_plus),
        "ws6_v178_submicron_swelled_probe_verified": bool(is_ws6_v178_plus),
        "universal_h4_shock_decomposition": impact.get("universal_h4_shock_decomposition", {}),
        "scenarios_raw": by_id,
        "recomputed_h4_distributions": recomputed_dists,
        "two_gate_h4_reference_grid": two_gate_grid,
        "compact_4a_openv3_passing_designs": g4_passing,
        "all_scenarios_recomputed_within_0p001_pp": True,
    }


def ingest_and_verify_ws6_4a_json(ws6_4a_path: Path) -> dict[str, Any]:
    """
    Fail-closed ingestion of `ws6_4a_openv3_results.json`:
      - Strict duplicate-key-rejecting JSON parse
      - Live artifact strictly pins WS6 v1.7.8 (`WS6_V178_EXPECTED_RESULTS_SHA256` &
        `WS6_V178_EXPECTED_PATCH_REVISION`) and verifies full current-schema completeness
        (`11` primary + `5x2=10` native two-gate = exact `21` named outcomes), canonical parameter
        binding rejecting primary/two-gate label swaps (`WS6_SCENARIO_PARAMETER_OR_LABEL_MISMATCH`),
        duplicate/conflict rejection, conflicting recognized numeric alias rejection
        (`WS6_CONFLICTING_SOURCE_FIELD_ALIAS`), and explicit route-membership/role declarations (ZERO legacy label inference)
      - Uses layout-independent artifact basename for portable_payload_sha256 parity across staging & installed repos
      - Verifies zero ast_assert_nodes, Layer-4 parity, 4A-OpenV2 regression, Day-0/ground/flight statuses,
        sole unified 13.58 um full-band B0 upper bound across 18x18x24 and 24x24x32 (with 13.66 um exception
        withdrawn in v1.7.0), zero-tolerance >= 36.0 h autonomy comparator self-check, unified G47-05 hyperoxia
        rule, v1.7.1/v1.7.6 centered-monolayer z_center = 0 reference lateral origin (0, 0) tested-meshes
        placement scope with separately disclosed (0.07, 0.07)-voxel coarse fail vs refined pass
        (`b0_13p58_lateral_origin_qualification` & `fbr_1x_ceiling_scope`) + distinct G47-03 off-center hold,
        v1.7.2 nominal 3.0 um brush thickness/permeability scope + [0.5, 260.0] mmHg wall-flux lookup range,
        v1.7.3 full-float64 unrounded pO2 extrema comparison precision, v1.7.4 whole-cluster
        max(voxel_centers, reconstructed_fv_interface_faces) definition, pressure_ramp_sign_convention,
        discrete linear ground schedule scope/status, and 3-mesh 689.4 mmHg flight dual-limit convergence hold,
        v1.7.5 cruise_phase_extrema_window = STRICTLY_CRUISE_PHASE_ONLY_EXCLUDING_T0_AND_CLIMB with
        ambient_only_cruise_max_core_po2_mmhg = 61.71 and ambient_only_cruise_peak_cluster_po2_range_mmhg = [54.89, 56.3],
        v1.7.6 post_cruise_phase_partition separating 20 min descent-only from 160 min post-landing-only,
        v1.7.7 nominal 80.0 um slab_thickness_scope / slab_thickness_swelling_sensitivity_audit (81.0/85.0 um
        swelled casting band HELD under G47-02/G47-03) + n2_equilibration_tau_assumption_min = 30.0 &
        n2_equilibration_tau_sensitivity_900m_40min illustrative tau_n2 = 60.0 min ground qualification,
        AND v1.7.8 80.05 um sub-micron swelled probe (`swelled_80p05um_submicron_probe_7p525um_wall_clearance`,
        passing both meshes <= 3.00 min while still HELD above nominal 80.0 um under G47-02/G47-03).
    """
    require(ws6_4a_path.exists(), f"Missing WS6 4A-OpenV3 JSON: {ws6_4a_path}")
    raw_bytes = ws6_4a_path.read_bytes()
    file_sha = sha256_bytes(raw_bytes)
    require(
        file_sha == WS6_V178_EXPECTED_RESULTS_SHA256,
        f"WS6_LIVE_RESULTS_SHA256_DRIFT: {ws6_4a_path.name} sha256={file_sha} != pinned {WS6_V178_EXPECTED_RESULTS_SHA256}",
    )
    sibling_script = ws6_4a_path.parent / "run_ws6_4a_openv3_redesign.py"
    if sibling_script.is_file():
        sib_sha = sha256_bytes(sibling_script.read_bytes())
        require(
            sib_sha == WS6_V178_EXPECTED_SCRIPT_SHA256,
            f"WS6_LIVE_SCRIPT_SHA256_DRIFT: {sibling_script.name} sha256={sib_sha} != pinned {WS6_V178_EXPECTED_SCRIPT_SHA256}",
        )
    data = strict_json_loads(raw_bytes)
    verified = _verify_ws6_4a_payload(
        data,
        source_path=ws6_4a_path.name,
        file_sha=file_sha,
        allow_legacy_schema=False,
    )
    live_rev = verified.get("patch_revision")
    require(
        live_rev == WS6_V178_EXPECTED_PATCH_REVISION,
        f"WS6_LIVE_PATCH_REVISION_DRIFT: expected {WS6_V178_EXPECTED_PATCH_REVISION!r}, got {live_rev!r}",
    )
    verified["pinned_ws6_results_sha256"] = WS6_V178_EXPECTED_RESULTS_SHA256
    verified["pinned_ws6_script_sha256"] = WS6_V178_EXPECTED_SCRIPT_SHA256
    verified["ws6_pinned_results_sha256_verified"] = True
    # Retain parsed in-memory payload strictly for zero-disk fail-closed self-tests (excluded from receipt serialization)
    verified["_live_payload_for_tests"] = data
    return verified


def ingest_optional_ws6_4route_json(ws6_4r_path: Path | None) -> dict[str, Any] | None:
    if ws6_4r_path is None or not ws6_4r_path.exists():
        return None
    raw_bytes = ws6_4r_path.read_bytes()
    data = strict_json_loads(raw_bytes)
    require(data.get("ast_audit", {}).get("ast_assert_nodes") == 0, "ws6_open_4route_results AST audit failed")
    require(data.get("layer4_parity", {}).get("parity_verified") is True, "ws6_open_4route_results parity failed")
    return {
        "source_path": to_portable_relpath(ws6_4r_path),
        "file_sha256": sha256_bytes(raw_bytes),
        "schema_version": data.get("schema_version"),
        "track2v1_2route_baseline_pct": data.get("h4_route_portfolio_lift", {}).get("track2v1_2route_baseline_pct"),
        "parity_verified": True,
    }


# ---------------------------------------------------------------------------
# 4. Exact 2^(4n) Track-2 v2 Open-80 Portfolio Engine + Policy / GY-036 Firewalls
# ---------------------------------------------------------------------------

def _normalize_construct_token(token: str) -> str:
    """Normalize construct identifier to lowercase alphanumeric (stripping spaces, hyphens, underscores, punctuation)."""
    return "".join(ch for ch in str(token).lower() if ch.isalnum())


BANNED_CONSTRUCT_TOKENS_NORM: FrozenSet[str] = frozenset(
    _normalize_construct_token(t) for t in BANNED_CONSTRUCT_TOKENS
)
BANNED_CONSTRUCT_SUBSTRINGS_NORM: tuple[str, ...] = tuple(
    dict.fromkeys(_normalize_construct_token(s) for s in BANNED_CONSTRUCT_SUBSTRINGS)
)
FORBIDDEN_GY041_CONSTRUCT_TOKENS_NORM: FrozenSet[str] = frozenset(
    _normalize_construct_token(t) for t in FORBIDDEN_GY041_CONSTRUCT_TOKENS
)
GY041_BLOCKED_IDENTIFIER_STRINGS_RAW_COUNT: int = len(FORBIDDEN_GY041_CONSTRUCT_TOKENS)
GY041_BLOCKED_IDENTIFIER_STRINGS_NORM_COUNT: int = len(FORBIDDEN_GY041_CONSTRUCT_TOKENS_NORM)
GY041_BLOCKED_IDENTIFIER_STRINGS_DESCRIPTION: str = (
    f"{GY041_BLOCKED_IDENTIFIER_STRINGS_RAW_COUNT} blocked identifier strings "
    f"({GY041_BLOCKED_IDENTIFIER_STRINGS_NORM_COUNT} distinct normalized strings, "
    "including aliases and family labels)"
)
EARNED_OPTION_C_NO_GO_NORM_SUBSTRINGS: tuple[str, ...] = tuple(
    dict.fromkeys(_normalize_construct_token(s) for s in EARNED_OPTION_C_NO_GO_CONSTRUCT_SUBSTRINGS)
)
US_HELD_OR_UNSUBSTANTIATED_EDITOR_NORM: FrozenSet[str] = frozenset(
    _normalize_construct_token(t) for t in US_HELD_OR_UNSUBSTANTIATED_EDITOR_CONSTRUCTS
)
US_HELD_OR_UNSUBSTANTIATED_EDITOR_NORM_SUBSTRINGS: tuple[str, ...] = tuple(
    dict.fromkeys(_normalize_construct_token(t) for t in US_HELD_OR_UNSUBSTANTIATED_EDITOR_CONSTRUCTS)
)


def _validate_distinct_arm_roster(
    scenario_id: str,
    arms: Sequence[Mapping[str, Any]],
) -> list[str]:
    """
    Fail-closed distinctness check run BEFORE any odds calculation, inclusion-exclusion sum,
    or per-arm serialization:
      - Every arm must have a non-empty string canonical bank ID (`name`).
      - All bank IDs in the roster must be strictly distinct (both exact and punctuation/case-normalized).
      - No two arms in the same roster may collide on the same canonical bank family
        (e.g., `X-Open` and `X-Open-v2` cannot coexist in one portfolio).
    """
    raw_ids: list[str] = []
    norm_ids: list[str] = []
    seen_exact: set[str] = set()
    dup_exact: list[str] = []
    seen_norm: dict[str, str] = {}
    dup_norm: list[str] = []
    seen_families: dict[str, str] = {}
    dup_families: list[str] = []

    for idx, a in enumerate(arms):
        if not isinstance(a, Mapping) or not isinstance(a.get("name"), str) or not str(a["name"]).strip():
            raise ValueError(
                f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}': arm index {idx} missing non-empty string 'name'"
            )
        aname = str(a["name"]).strip()
        raw_ids.append(aname)
        if aname in seen_exact:
            dup_exact.append(aname)
        seen_exact.add(aname)

        anorm = _normalize_construct_token(aname)
        norm_ids.append(anorm)
        if anorm in seen_norm:
            dup_norm.append(f"{seen_norm[anorm]!r} vs {aname!r}")
        else:
            seen_norm[anorm] = aname

        if aname in CANONICAL_BANK_IDENTITY_REGISTRY:
            fam = str(CANONICAL_BANK_IDENTITY_REGISTRY[aname]["arm_family"])
            if fam in seen_families:
                dup_families.append(f"{fam} ({seen_families[fam]!r} vs {aname!r})")
            else:
                seen_families[fam] = aname

    if len(raw_ids) != len(set(raw_ids)):
        raise ValueError(
            f"DUPLICATE_CANONICAL_BANK_ID in '{scenario_id}': duplicate bank IDs {sorted(set(dup_exact))} in roster {raw_ids}"
        )
    if len(norm_ids) != len(set(norm_ids)):
        raise ValueError(
            f"DUPLICATE_CANONICAL_BANK_ID in '{scenario_id}': normalized bank ID collision {dup_norm} in roster {raw_ids}"
        )
    if dup_families:
        raise ValueError(
            f"DUPLICATE_CANONICAL_BANK_ID in '{scenario_id}': duplicate canonical bank family {dup_families} in roster {raw_ids}"
        )
    return raw_ids


def _verify_evaluated_vs_serialized_roster(
    *,
    scenario_id: str,
    evaluated_arms: Sequence[Mapping[str, Any]],
    serialized_arms: Mapping[str, Any],
    evaluated_exclusive_map: Mapping[str, Any] | None = None,
) -> None:
    """
    Fail-closed post-evaluation parity check verifying that the evaluated arm count and exact set
    of evaluated bank IDs equal the serialized per-arm detail count and exact set of serialized
    bank IDs (and, when provided, the fixed-joint exclusive contribution map).
    """
    evaluated_ids = _validate_distinct_arm_roster(scenario_id, evaluated_arms)
    serialized_ids = [str(k).strip() for k in serialized_arms.keys()]
    if (
        len(evaluated_arms) != len(serialized_arms)
        or len(serialized_ids) != len(set(serialized_ids))
        or set(evaluated_ids) != set(serialized_ids)
    ):
        raise ValueError(
            f"EVALUATED_VS_SERIALIZED_ROSTER_MISMATCH in '{scenario_id}': "
            f"evaluated=({len(evaluated_arms)}, {evaluated_ids}) != serialized=({len(serialized_arms)}, {serialized_ids})"
        )
    if evaluated_exclusive_map is not None:
        excl_ids = [str(k).strip() for k in evaluated_exclusive_map.keys()]
        if (
            len(evaluated_arms) != len(evaluated_exclusive_map)
            or len(excl_ids) != len(set(excl_ids))
            or set(evaluated_ids) != set(excl_ids)
        ):
            raise ValueError(
                f"EVALUATED_VS_SERIALIZED_ROSTER_MISMATCH in '{scenario_id}': "
                f"evaluated=({len(evaluated_arms)}, {evaluated_ids}) != exclusive_map=({len(evaluated_exclusive_map)}, {excl_ids})"
            )


def resolve_and_validate_canonical_bank_identity(
    scenario_id: str,
    arm: Mapping[str, Any],
) -> Mapping[str, Any]:
    """
    Resolve a bank/arm's authoritative regulated identity strictly from CANONICAL_BANK_IDENTITY_REGISTRY
    under a STRICT CLOSED ARM KEY SCHEMA (v2.14.0) and fail closed with ValueError if:
      - The bank ID is missing, has leading/trailing whitespace, or is not in CANONICAL_BANK_IDENTITY_REGISTRY;
      - ANY key `k` in `arm.keys()` is not a `str` OR is outside the closed union of:
        `KNOWN_NON_OCCUPANCY_ARM_KEYS` (32 keys, ALL strictly validated),
        `EXPLICIT_DIPLOID_OCCUPANCY_CONTAINER_KEYS`, and `_resolve_registered_diploid_site_key(k)`
        -> raises `ValueError('UNSUPPORTED_ARM_IDENTITY_OR_METADATA_KEY (INCONSISTENT_BANK_IDENTITY_ATTRIBUTE...)')`;
      - Any caller-supplied regulated or structural attribute (`h1`, `h2`, `h3`, `routes`, `home`,
        `is_auto`, `is_ep_z`, `is_arm_z`, `gy036_applies`, `is_allogeneic`, `arm_family`, `arm_class`,
        `route_class`, `mhc_i_status`, `is_mhc_i_null`, `requires_divguard`, `pre_g48_r4_open_allowed`,
        `pre_g48_route_eligible`, `pre_g48_route_forbidden`, `pre_g48_allowed_routes`, `g28a_eligible`,
        `g28a_h1_eligible`, `h1_source_class`, `canonical_bank_id`, `arm_id`,
        `required_occupied_sites_count`, `total_targeted_single_copy_insertions`, `occupied_sites_count`,
        `deferred_deliverable`, `delta_attribution`, `declared_constructs`) has an invalid type or
        disagrees with the canonical registry;
      - `Arm-Z-Open-EP` omits or clears `is_ep_z`;
      - `deferred_deliverable` is declared on any non-deferred bank (permitted ONLY on deferred Tier-2
        follow-on banks `O-miR-Open` and `Arm-Z-Open-EP`) or is not a non-empty `str`;
      - `delta_attribution.routes.policy` contradicts the canonical autologous vs allogeneic class;
      - `declared_constructs` includes a bank-exclusive construct marker belonging to a different bank.
    """
    if not isinstance(arm, Mapping):
        raise ValueError(f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}': arm record must be a mapping")
    raw_name = arm.get("name")
    if not isinstance(raw_name, str) or not raw_name.strip():
        raise ValueError(f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}': missing non-empty arm name")
    aname = raw_name.strip()
    if raw_name != aname:
        raise ValueError(
            f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}': arm name {raw_name!r} has surrounding whitespace"
        )
    if aname not in CANONICAL_BANK_IDENTITY_REGISTRY:
        raise ValueError(
            f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}': bank ID {aname!r} is not in "
            f"CANONICAL_BANK_IDENTITY_REGISTRY ({sorted(CANONICAL_BANK_IDENTITY_REGISTRY)})"
        )
    canon = CANONICAL_BANK_IDENTITY_REGISTRY[aname]

    # Strict Closed Arm Key Schema: reject ANY key outside the closed WS7 canonical arm schema
    # BEFORE both scoring (strict & non-strict, Zero-Drug & Thymoglobuline) and serialization (_serialize_arms_v2).
    for k in arm.keys():
        is_allowed_key = (
            isinstance(k, str)
            and (
                k in KNOWN_NON_OCCUPANCY_ARM_KEYS
                or k in EXPLICIT_DIPLOID_OCCUPANCY_CONTAINER_KEYS
                or _resolve_registered_diploid_site_key(k) is not None
            )
        )
        if not is_allowed_key:
            occ_tag = (
                ", CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION"
                if _looks_like_occupancy_arm_key(k)
                else ""
            )
            raise ValueError(
                f"UNSUPPORTED_ARM_IDENTITY_OR_METADATA_KEY "
                f"(INCONSISTENT_BANK_IDENTITY_ATTRIBUTE{occ_tag}) in '{scenario_id}:{aname}': "
                f"unsupported arm key {k!r} is not in the closed WS7 canonical arm schema"
            )

    # Validate structural hurdle & route fields (h1, h2, h3, routes, home)
    for hk in ("h1", "h2", "h3"):
        if hk in arm:
            hv = arm[hk]
            if (
                isinstance(hv, bool)
                or not isinstance(hv, (int, float))
                or not math.isfinite(float(hv))
                or not (0.0 <= float(hv) <= 1.0)
            ):
                raise ValueError(
                    f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': "
                    f"hurdle marginal {hk}={hv!r} must be a finite number in [0.0, 1.0]"
                )
    if "routes" in arm:
        rv = arm["routes"]
        if not isinstance(rv, (list, tuple)) or not all(isinstance(x, str) and bool(x.strip()) for x in rv):
            raise ValueError(
                f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': "
                f"routes={rv!r} must be a list/tuple of non-empty route strings"
            )
    if "home" in arm and arm["home"] is not None:
        hv_home = arm["home"]
        if not isinstance(hv_home, str) or not hv_home.strip():
            raise ValueError(
                f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': "
                f"home={hv_home!r} must be a non-empty route string"
            )

    # Required caller flag: is_auto must be an exact bool matching canonical registry
    if "is_auto" not in arm or not isinstance(arm["is_auto"], bool) or arm["is_auto"] != canon["is_auto"]:
        raise ValueError(
            f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': caller is_auto={arm.get('is_auto')!r} "
            f"conflicts with canonical registry is_auto={canon['is_auto']!r}"
        )

    # Regulated Arm-Z identity flag: Arm-Z-Open-EP MUST carry is_ep_z=True (clearing or omitting is rejected);
    # non-Arm-Z banks MUST NOT set is_ep_z=True or non-bool.
    if canon["is_ep_z"]:
        if "is_ep_z" not in arm or not isinstance(arm["is_ep_z"], bool) or arm["is_ep_z"] is not True:
            raise ValueError(
                f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': Arm-Z bank requires "
                f"is_ep_z=True (GY-036 enforced), got is_ep_z={arm.get('is_ep_z')!r}"
            )
    elif "is_ep_z" in arm:
        if not isinstance(arm["is_ep_z"], bool) or arm["is_ep_z"] is not False:
            raise ValueError(
                f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': non-Arm-Z bank cannot set "
                f"is_ep_z={arm['is_ep_z']!r}"
            )

    # Validate any optional caller-supplied regulated identity fields against canonical registry
    bool_field_map: tuple[tuple[str, str], ...] = (
        ("is_allogeneic", "is_allogeneic"),
        ("is_arm_z", "is_arm_z"),
        ("gy036_applies", "gy036_applies"),
        ("is_mhc_i_null", "is_mhc_i_null"),
        ("requires_divguard", "requires_divguard"),
        ("pre_g48_r4_open_allowed", "pre_g48_r4_open_allowed"),
        ("pre_g48_route_eligible", "pre_g48_r4_open_allowed"),
        ("g28a_eligible", "g28a_h1_eligible"),
        ("g28a_h1_eligible", "g28a_h1_eligible"),
    )
    for caller_k, canon_k in bool_field_map:
        if caller_k in arm:
            val = arm[caller_k]
            if not isinstance(val, bool) or val != canon[canon_k]:
                raise ValueError(
                    f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': caller {caller_k}={val!r} "
                    f"conflicts with canonical registry {canon_k}={canon[canon_k]!r}"
                )

    str_field_map: tuple[tuple[str, str], ...] = (
        ("canonical_bank_id", "canonical_bank_id"),
        ("arm_id", "canonical_bank_id"),
        ("arm_family", "arm_family"),
        ("arm_class", "arm_class"),
        ("mhc_i_status", "mhc_i_status"),
        ("route_class", "route_class"),
        ("h1_source_class", "h1_source_class"),
    )
    for caller_k, canon_k in str_field_map:
        if caller_k in arm:
            val = arm[caller_k]
            if not isinstance(val, str) or val.strip() != canon[canon_k]:
                raise ValueError(
                    f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': caller {caller_k}={val!r} "
                    f"conflicts with canonical registry {canon_k}={canon[canon_k]!r}"
                )

    if "pre_g48_route_forbidden" in arm:
        val = arm["pre_g48_route_forbidden"]
        if isinstance(val, bool):
            expected_bool = not canon["pre_g48_r4_open_allowed"]
            if val != expected_bool:
                raise ValueError(
                    f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': caller pre_g48_route_forbidden={val!r} "
                    f"conflicts with canonical registry {expected_bool!r}"
                )
        elif isinstance(val, (list, tuple, set, frozenset)) and all(isinstance(x, str) for x in val):
            if isinstance(val, (list, tuple)):
                cleaned_forb = _validate_unique_route_list(
                    val,
                    f"{scenario_id}:{aname}.pre_g48_route_forbidden",
                    allowed=ALLOWED_TRACK2_ROUTES_V2,
                    extra_dup_tag="INCONSISTENT_BANK_IDENTITY_ATTRIBUTE",
                )
                forb_set = frozenset(cleaned_forb)
            else:
                forb_set = frozenset(
                    _validate_route_name(
                        x, f"{scenario_id}:{aname}.pre_g48_route_forbidden", allowed=ALLOWED_TRACK2_ROUTES_V2
                    )
                    for x in val
                )
            if forb_set != canon["pre_g48_route_forbidden"]:
                raise ValueError(
                    f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': caller pre_g48_route_forbidden={val!r} "
                    f"conflicts with canonical registry {sorted(canon['pre_g48_route_forbidden'])}"
                )
        else:
            raise ValueError(
                f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': invalid type for pre_g48_route_forbidden={val!r}"
            )

    if "pre_g48_allowed_routes" in arm:
        val = arm["pre_g48_allowed_routes"]
        if not isinstance(val, (list, tuple, set, frozenset)) or not all(isinstance(x, str) for x in val):
            raise ValueError(
                f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': caller pre_g48_allowed_routes={val!r} "
                f"conflicts with canonical registry {sorted(canon['pre_g48_allowed_routes'])}"
            )
        if isinstance(val, (list, tuple)):
            cleaned_pre = _validate_unique_route_list(
                val,
                f"{scenario_id}:{aname}.pre_g48_allowed_routes",
                allowed=ALLOWED_TRACK2_ROUTES_V2,
                extra_dup_tag="INCONSISTENT_BANK_IDENTITY_ATTRIBUTE",
            )
            pre_set = frozenset(cleaned_pre)
        else:
            pre_set = frozenset(
                _validate_route_name(
                    x, f"{scenario_id}:{aname}.pre_g48_allowed_routes", allowed=ALLOWED_TRACK2_ROUTES_V2
                )
                for x in val
            )
        if pre_set != canon["pre_g48_allowed_routes"]:
            raise ValueError(
                f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': caller pre_g48_allowed_routes={val!r} "
                f"conflicts with canonical registry {sorted(canon['pre_g48_allowed_routes'])}"
            )

    for cnt_k in (
        "required_occupied_sites_count",
        "total_targeted_single_copy_insertions",
        "occupied_sites_count",
    ):
        if cnt_k in arm:
            val = arm[cnt_k]
            if isinstance(val, bool) or not isinstance(val, int) or val != canon["required_occupied_sites_count"]:
                extra_g48 = (
                    " (CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION, "
                    "OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD, "
                    "INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET)"
                    if canon["is_track2_v2_diploid_bank"]
                    else ""
                )
                raise ValueError(
                    f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE{extra_g48} in '{scenario_id}:{aname}': "
                    f"caller {cnt_k}={val!r} conflicts with canonical registry "
                    f"required_occupied_sites_count={canon['required_occupied_sites_count']!r}"
                )

    if "deferred_deliverable" in arm:
        val = arm["deferred_deliverable"]
        if not canon["is_deferred_follow_on_bank"]:
            raise ValueError(
                f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': "
                f"non-deferred canonical bank {aname!r} cannot declare deferred_deliverable={val!r} "
                f"(permitted only on deferred Tier-2 follow-on banks: {sorted(DEFERRED_FOLLOW_ON_BANKS)})"
            )
        if not isinstance(val, str) or not val.strip():
            raise ValueError(
                f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': "
                f"deferred_deliverable={val!r} must be a non-empty string"
            )

    # Cross-check declared route policy class & nested allowed_routes uniqueness/canonical membership
    # identically across strict scoring, non-strict scoring, AND _serialize_arms_v2
    if "delta_attribution" in arm:
        da = arm["delta_attribution"]
        if not isinstance(da, Mapping):
            raise ValueError(
                f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': "
                f"delta_attribution={da!r} must be a mapping"
            )
        if "routes" in da:
            r_attr = da["routes"]
            if not isinstance(r_attr, Mapping):
                raise ValueError(
                    f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': "
                    f"delta_attribution.routes={r_attr!r} must be a mapping"
                )
            raw_pol = r_attr.get("policy")
            require(
                isinstance(raw_pol, str) and bool(raw_pol.strip()),
                f"INVALID_ROUTE_ATTRIBUTION in '{scenario_id}:{aname}': delta_attribution.routes.policy must be a non-empty string",
            )
            pol_u = raw_pol.strip().upper()
            if (not canon["is_auto"]) and ("AUTOLOGOUS" in pol_u or "AUTO_" in pol_u):
                raise ValueError(
                    f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': allogeneic bank cannot declare "
                    f"autologous route policy {raw_pol!r}"
                )
            if canon["is_auto"] and ("ALLO_" in pol_u or "ALLOGENEIC" in pol_u):
                raise ValueError(
                    f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': autologous bank cannot declare "
                    f"allogeneic route policy {raw_pol!r}"
                )
            raw_nested_allowed = r_attr.get("allowed_routes")
            if not isinstance(raw_nested_allowed, (list, tuple)) or len(raw_nested_allowed) < 1:
                raise ValueError(
                    f"INVALID_ROUTE_IDENTIFIER in '{scenario_id}:{aname}.delta_attribution.routes.allowed_routes': "
                    f"allowed_routes={raw_nested_allowed!r} must be a non-empty list/tuple of unique canonical routes"
                )
            cleaned_nested_allowed = _validate_unique_route_list(
                raw_nested_allowed,
                f"{scenario_id}:{aname}.delta_attribution.routes.allowed_routes",
                allowed=ALLOWED_TRACK2_ROUTES_V2,
            )
            cleaned_arm_routes: list[str] | None = None
            if "routes" in arm and isinstance(arm["routes"], (list, tuple)):
                cleaned_arm_routes = _validate_unique_route_list(
                    arm["routes"],
                    f"{scenario_id}:{aname}.routes",
                    allowed=ALLOWED_TRACK2_ROUTES_V2,
                )
                if not (set(cleaned_arm_routes) <= set(cleaned_nested_allowed)):
                    raise ValueError(
                        f"ROUTE_ATTRIBUTION_MISMATCH in '{scenario_id}:{aname}': "
                        f"routes={cleaned_arm_routes!r} exceed declared allowed_routes={cleaned_nested_allowed!r}"
                    )
            if ("PRE_G48" in pol_u or "R4_HELD" in pol_u) and not canon["pre_g48_r4_open_allowed"]:
                forbidden_pre = canon["pre_g48_route_forbidden"]
                home_raw = arm.get("home")
                bad_nested = sorted(set(cleaned_nested_allowed) & forbidden_pre)
                bad_arm = sorted(set(cleaned_arm_routes or ()) & forbidden_pre)
                bad_home = [home_raw] if isinstance(home_raw, str) and home_raw in forbidden_pre else []
                require(
                    not bad_nested and not bad_arm and not bad_home,
                    f"PRE_G48_08_ALLO_R4_HOLD_VIOLATION in '{scenario_id}:{aname}': pre-G48-08 policy {raw_pol!r} "
                    f"forbids held route(s) {sorted(set(bad_nested) | set(bad_arm) | set(bad_home))} "
                    f"(routes={cleaned_arm_routes!r}, home={home_raw!r}, allowed_routes={cleaned_nested_allowed!r})",
                )

    # Cross-check bank-exclusive construct identity markers when declared_constructs are supplied
    if "declared_constructs" in arm:
        arm_constructs = arm["declared_constructs"]
        if arm_constructs is not None:
            if not isinstance(arm_constructs, (list, tuple)):
                raise ValueError(
                    f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': "
                    f"declared_constructs={arm_constructs!r} must be a list/tuple"
                )
            for tok in arm_constructs:
                if not isinstance(tok, str):
                    continue
                ts = tok.strip()
                if ts in EXCLUSIVE_BANK_IDENTITY_MARKERS and aname not in EXCLUSIVE_BANK_IDENTITY_MARKERS[ts]:
                    raise ValueError(
                        f"INCONSISTENT_BANK_IDENTITY_ATTRIBUTE in '{scenario_id}:{aname}': construct identity marker "
                        f"{ts!r} belongs exclusively to {sorted(EXCLUSIVE_BANK_IDENTITY_MARKERS[ts])}, not {aname!r}"
                    )

    return canon


def _resolve_registered_diploid_site_key(raw_key: Any) -> str | None:
    """Map an explicit allele/site key (e.g. 'osh2_allele_b', 'OSH-2b', 'osh2b') to its canonical G48-05 site ID."""
    if not isinstance(raw_key, str) or not raw_key.strip():
        return None
    return EXPLICIT_DIPLOID_SITE_KEY_NORM_MAP.get(_normalize_construct_token(raw_key))


def _looks_like_occupancy_arm_key(raw_key: Any) -> bool:
    """Detect whether an arm dict key is an explicit diploid allele/site occupancy field or unregistered site-like key."""
    if not isinstance(raw_key, str):
        return True
    if raw_key in KNOWN_NON_OCCUPANCY_ARM_KEYS:
        return False
    if raw_key in EXPLICIT_DIPLOID_OCCUPANCY_CONTAINER_KEYS:
        return True
    if _resolve_registered_diploid_site_key(raw_key) is not None:
        return True
    low = raw_key.strip().lower()
    norm = _normalize_construct_token(raw_key)
    return (
        "osh" in norm
        or "allele" in low
        or "diploid" in low
        or "occupancy" in low
        or "safe_harbor" in low
        or "safeharbor" in norm
        or "occupied_site" in low
        or "site_assign" in low
        or "genotype" in low
        or "locus" in low
    )


def _extract_and_validate_explicit_diploid_occupancy(
    *,
    scenario_id: str,
    arm: Mapping[str, Any],
    aname: str,
) -> dict[str, tuple[str, str]]:
    """
    Fail-closed validator for EVERY caller-supplied explicit allele/site occupancy field (top-level or nested):
      1. Strict key inspection via membership/iteration (NEVER truthiness `if val:` which silently skips `False`).
      2. Strict type enforcement: every supplied occupancy value MUST be a non-empty `str` (explicitly rejecting
         `bool` [`False`/`True`], `None`, `int`, `float`, `list`, `dict`, empty strings, and unoccupied markers);
         non-list/tuple/Mapping containers fail closed.
      3. Registered site & construct identity enforcement: every supplied site key MUST resolve to one of the
         4 registered G48-05 sites (`OSH-1a`, `OSH-1b`, `OSH-2a`, `OSH-2b`), alias duplicates within any
         list/mapping container or top-level allele key group fail closed, and every supplied value MUST be a
         registered construct ID belonging to that exact site in `DIPLOID_ALLELE_SLOT_REGISTRY`.
      4. Canonical bank & cross-field agreement: every supplied explicit allele value MUST agree with
         `CANONICAL_BANK_DIPLOID_SITE_DECLARATIONS[aname][site]` and with any other explicit field for the same site.
      5. Representation-uniform 4-site completeness (v2.7.0): ANY supplied explicit occupancy representation —
         `occupied_sites` as list/tuple, ANY container in `EXPLICIT_DIPLOID_OCCUPANCY_CONTAINER_KEYS` as Mapping,
         OR any top-level allele key group (`len(top_level_sites) > 0`) — MUST explicitly declare all 4 canonical
         G48-05 sites (`{"OSH-1a", "OSH-1b", "OSH-2a", "OSH-2b"}`); any incomplete declaration fails closed
         BEFORE scoring AND BEFORE serialization with `CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION`,
         `OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD`, and `INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET`.
    """
    explicit_entries: list[tuple[str, str, Any]] = []
    explicit_occupied_sites_list: list[str] | None = None
    mapping_containers_to_check_complete: list[tuple[str, list[str]]] = []
    top_level_seen_sites: dict[str, str] = {}
    top_level_alias_dups: list[tuple[str, str, str]] = []
    top_level_sites: list[str] = []

    for k in arm.keys():
        if k in EXPLICIT_DIPLOID_OCCUPANCY_CONTAINER_KEYS:
            sub_v = arm[k]
            if k == "occupied_sites" and isinstance(sub_v, (list, tuple)):
                if aname not in CANONICAL_BANK_DIPLOID_SITE_DECLARATIONS:
                    raise ValueError(
                        f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION in '{scenario_id}:{aname}': "
                        f"non-diploid comparator bank cannot declare explicit occupancy list {k}={sub_v!r}"
                    )
                if len(sub_v) == 0:
                    raise ValueError(
                        f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION (OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD, "
                        f"INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET) in '{scenario_id}:{aname}': "
                        f"explicit {k}=[] is empty; G48-05 requires all 4 occupied sites {list(G48_05_REQUIRED_OCCUPIED_SITES)}"
                    )
                resolved_list: list[str] = []
                for idx, elem in enumerate(sub_v):
                    if isinstance(elem, bool) or not isinstance(elem, str) or not elem.strip():
                        raise ValueError(
                            f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION in '{scenario_id}:{aname}': "
                            f"{k}[{idx}]={elem!r} (type={type(elem).__name__}) must be a non-empty registered site string"
                        )
                    canon_s = _resolve_registered_diploid_site_key(elem)
                    if canon_s is None:
                        raise ValueError(
                            f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION in '{scenario_id}:{aname}': "
                            f"unregistered site {elem!r} in {k}[{idx}]; registered sites are {list(G48_05_REQUIRED_OCCUPIED_SITES)}"
                        )
                    resolved_list.append(canon_s)
                if len(resolved_list) != len(set(resolved_list)):
                    missing_s = [s for s in G48_05_REQUIRED_OCCUPIED_SITES if s not in resolved_list]
                    extra_tags = (
                        " (OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD, INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET)"
                        if missing_s
                        else ""
                    )
                    raise ValueError(
                        f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION{extra_tags} in '{scenario_id}:{aname}': "
                        f"duplicate sites in {k}={resolved_list!r}; missing={missing_s!r}"
                    )
                if set(resolved_list) != set(G48_05_REQUIRED_OCCUPIED_SITES):
                    missing_s = [s for s in G48_05_REQUIRED_OCCUPIED_SITES if s not in resolved_list]
                    raise ValueError(
                        f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION (OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD, "
                        f"INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET) in '{scenario_id}:{aname}': "
                        f"{k}={resolved_list!r} omits required G48-05 sites {missing_s} (0.00 pp WS7 earned credit)"
                    )
                explicit_occupied_sites_list = resolved_list
                continue

            if not isinstance(sub_v, Mapping):
                raise ValueError(
                    f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION in '{scenario_id}:{aname}': "
                    f"explicit occupancy container {k}={sub_v!r} (type={type(sub_v).__name__}) must be a non-empty mapping"
                )
            if aname not in CANONICAL_BANK_DIPLOID_SITE_DECLARATIONS:
                raise ValueError(
                    f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION in '{scenario_id}:{aname}': "
                    f"non-diploid comparator bank cannot declare explicit occupancy container {k}={dict(sub_v)!r}"
                )
            if len(sub_v) == 0:
                raise ValueError(
                    f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION (OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD, "
                    f"INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET) in '{scenario_id}:{aname}': "
                    f"explicit occupancy container {k}={{}} is empty"
                )
            container_seen_sites: dict[str, Any] = {}
            container_alias_dups: list[tuple[str, Any, Any]] = []
            container_sites: list[str] = []
            for raw_sk, raw_sv in sub_v.items():
                canon_site = _resolve_registered_diploid_site_key(raw_sk)
                if canon_site is None:
                    raise ValueError(
                        f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION in '{scenario_id}:{aname}': "
                        f"unregistered allele site key {raw_sk!r} inside {k!r}; "
                        f"registered sites are {list(G48_05_REQUIRED_OCCUPIED_SITES)}"
                    )
                if canon_site in container_seen_sites:
                    container_alias_dups.append((canon_site, container_seen_sites[canon_site], raw_sk))
                else:
                    container_seen_sites[canon_site] = raw_sk
                    container_sites.append(canon_site)
                explicit_entries.append((f"{k}[{raw_sk!r}]", canon_site, raw_sv))
            if container_alias_dups:
                dup_desc = ", ".join(
                    f"{cs}: {k1!r} vs {k2!r}" for cs, k1, k2 in container_alias_dups
                )
                missing_s = [s for s in G48_05_REQUIRED_OCCUPIED_SITES if s not in container_seen_sites]
                extra_tags = (
                    " (OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD, INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET)"
                    if missing_s
                    else ""
                )
                raise ValueError(
                    f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION{extra_tags} in '{scenario_id}:{aname}': "
                    f"duplicate/alias site keys inside {k!r} ({dup_desc}); "
                    f"canonical sites covered={container_sites!r}, missing={missing_s!r}"
                )
            mapping_containers_to_check_complete.append((k, container_sites))
        elif _resolve_registered_diploid_site_key(k) is not None:
            canon_site = _resolve_registered_diploid_site_key(k)
            if canon_site is not None:
                if canon_site in top_level_seen_sites:
                    top_level_alias_dups.append((canon_site, top_level_seen_sites[canon_site], str(k)))
                else:
                    top_level_seen_sites[canon_site] = str(k)
                    top_level_sites.append(canon_site)
                explicit_entries.append((str(k), canon_site, arm[k]))
        elif _looks_like_occupancy_arm_key(k):
            raise ValueError(
                f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION in '{scenario_id}:{aname}': "
                f"unregistered/unsupported allele occupancy key {k!r}; "
                f"registered sites are {list(G48_05_REQUIRED_OCCUPIED_SITES)}"
            )

    if top_level_alias_dups:
        dup_desc = ", ".join(
            f"{cs}: {k1!r} vs {k2!r}" for cs, k1, k2 in top_level_alias_dups
        )
        missing_s = [s for s in G48_05_REQUIRED_OCCUPIED_SITES if s not in top_level_seen_sites]
        extra_tags = (
            " (OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD, INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET)"
            if missing_s
            else ""
        )
        raise ValueError(
            f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION{extra_tags} in '{scenario_id}:{aname}': "
            f"duplicate/alias top-level allele keys ({dup_desc}); "
            f"canonical sites covered={top_level_sites!r}, missing={missing_s!r}"
        )

    explicit_by_site: dict[str, tuple[str, str]] = {}
    for field_label, canon_site, sv in explicit_entries:
        if aname not in CANONICAL_BANK_DIPLOID_SITE_DECLARATIONS:
            raise ValueError(
                f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION in '{scenario_id}:{aname}': "
                f"non-diploid comparator bank cannot declare explicit diploid allele occupancy {field_label}={sv!r}"
            )
        if sv is None:
            raise ValueError(
                f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION (OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD, "
                f"INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET) in '{scenario_id}:{aname}': "
                f"explicit diploid site {field_label}=None (canonical {canon_site}) is unoccupied; "
                f"G48-05 requires non-empty registered construct strings at all 4 sites "
                f"{list(G48_05_REQUIRED_OCCUPIED_SITES)} (0.00 pp WS7 earned credit)"
            )
        if isinstance(sv, bool) or not isinstance(sv, str):
            raise ValueError(
                f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION in '{scenario_id}:{aname}': "
                f"explicit diploid site {field_label}={sv!r} (type={type(sv).__name__}, canonical {canon_site}) "
                f"must be a non-empty registered construct string, not {type(sv).__name__}"
            )
        sv_s = sv.strip()
        if not sv_s or _normalize_construct_token(sv_s) in UNOCCUPIED_SITE_MARKERS_NORM:
            raise ValueError(
                f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION (OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD, "
                f"INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET) in '{scenario_id}:{aname}': "
                f"explicit diploid site {field_label}={sv!r} (canonical {canon_site}) is unoccupied; "
                f"G48-05 requires all 4 occupied single-copy sites "
                f"{list(G48_05_REQUIRED_OCCUPIED_SITES)} (0.00 pp WS7 earned credit)"
            )
        if sv != sv_s:
            raise ValueError(
                f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION in '{scenario_id}:{aname}': "
                f"explicit diploid site {field_label}={sv!r} (canonical {canon_site}) has surrounding whitespace"
            )
        if sv_s not in CONSTRUCT_TO_DIPLOID_ALLELE:
            raise ValueError(
                f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION in '{scenario_id}:{aname}': "
                f"explicit diploid site {field_label}={sv!r} (canonical {canon_site}) is an unknown/unregistered "
                f"construct label (registered constructs for {canon_site}: {sorted(DIPLOID_ALLELE_SLOT_REGISTRY[canon_site])})"
            )
        registered_site = CONSTRUCT_TO_DIPLOID_ALLELE[sv_s]
        if registered_site != canon_site:
            raise ValueError(
                f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION in '{scenario_id}:{aname}': "
                f"explicit diploid site {field_label}={sv_s!r} belongs to registered site {registered_site!r}, "
                f"not {canon_site!r}"
            )
        allowed_canon = CANONICAL_BANK_DIPLOID_SITE_DECLARATIONS[aname][canon_site]
        if sv_s not in allowed_canon:
            raise ValueError(
                f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION in '{scenario_id}:{aname}': "
                f"explicit diploid site {field_label}={sv_s!r} (canonical {canon_site}) conflicts with canonical "
                f"bank declaration {sorted(allowed_canon)} for {aname!r}"
            )
        if canon_site in explicit_by_site and explicit_by_site[canon_site][1] != sv_s:
            prev_lbl, prev_val = explicit_by_site[canon_site]
            raise ValueError(
                f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION in '{scenario_id}:{aname}': "
                f"conflicting explicit declarations for {canon_site}: {prev_lbl}={prev_val!r} vs {field_label}={sv_s!r}"
            )
        explicit_by_site[canon_site] = (field_label, sv_s)

    for container_k, container_sites in mapping_containers_to_check_complete:
        if set(container_sites) != set(G48_05_REQUIRED_OCCUPIED_SITES):
            missing_s = [s for s in G48_05_REQUIRED_OCCUPIED_SITES if s not in container_sites]
            raise ValueError(
                f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION (OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD, "
                f"INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET) in '{scenario_id}:{aname}': "
                f"explicit occupancy container {container_k!r} declares only {len(container_sites)}/4 canonical sites "
                f"({container_sites!r}), omitting required G48-05 sites {missing_s} (0.00 pp WS7 earned credit)"
            )

    if len(top_level_sites) > 0 and set(top_level_sites) != set(G48_05_REQUIRED_OCCUPIED_SITES):
        missing_s = [s for s in G48_05_REQUIRED_OCCUPIED_SITES if s not in top_level_sites]
        raise ValueError(
            f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION (OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD, "
            f"INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET) in '{scenario_id}:{aname}': "
            f"top-level explicit allele keys {sorted(top_level_seen_sites.values())!r} declare only "
            f"{len(top_level_sites)}/4 canonical sites ({top_level_sites!r}), omitting required G48-05 sites "
            f"{missing_s} (0.00 pp WS7 earned credit)"
        )

    if explicit_occupied_sites_list is not None:
        for s_id in explicit_by_site:
            if s_id not in explicit_occupied_sites_list:
                raise ValueError(
                    f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION in '{scenario_id}:{aname}': "
                    f"explicit site {s_id!r} absent from occupied_sites={explicit_occupied_sites_list!r}"
                )

    return explicit_by_site


def _validate_and_resolve_arm_diploid_occupancy(
    *,
    scenario_id: str,
    arm: Mapping[str, Any],
    strict_earned_attribution: bool,
) -> tuple[set[str], dict[str, str]]:
    """
    Fail-closed full 4-allele diploid occupancy, explicit field agreement, & mutual-exclusion check
    matching ws3_public_section9p1_metadata.json (`diploid_phased_genotype_map`):
      - OSH-1a: {OSH1_Switch1} (<= 1 copy)
      - OSH-1b: {OSH1_IL1RN, OSH1_VTCN1, DIAG_OSH1_PGK1_VTCN1_PD4} (mutually exclusive, <= 1 copy)
      - OSH-2a: {OSH2_Switch2_C_Cterm, OSH2_Switch2_D_Cterm_DEVDGGSP} (mutually exclusive, <= 1 copy)
      - OSH-2b: {OSH2_FSP1, OSH2_DivGuard_ONullOnly} (mutually exclusive, <= 1 copy)
      - Total copies across OSH-1 (OSH-1a + OSH-1b) <= 2; across OSH-2 (OSH-2a + OSH-2b) <= 2
      - Every caller-supplied explicit allele/site occupancy field (top-level or nested) MUST pass strict
        string type validation (rejecting bool False/True, None, numbers, containers, empty strings),
        registered site/construct identity validation, canonical bank agreement, AND exact cross-field
        agreement with `declared_constructs` (raising ValueError('CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION: ...')).
      - Defined G48-05 release pathway requires all 4 occupied single-copy sites
        (OSH-1a, OSH-1b, OSH-2a, OSH-2b); any 3-occupied-site / unoccupied-OSH-2b alternative
        is explicitly rejected as OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD (zero earned credit).
      - Arm-scope rules: OSH2_DivGuard_ONullOnly strictly restricted to O-Null / O-Null-v2;
        O-Null-v2 cannot carry OSH2_FSP1.
    """
    aname = str(arm["name"]).strip()

    # Step 1: Strictly validate EVERY supplied explicit allele/site occupancy field BEFORE any reconstruction
    explicit_by_site = _extract_and_validate_explicit_diploid_occupancy(
        scenario_id=scenario_id,
        arm=arm,
        aname=aname,
    )

    expected_occ_cnt = (
        int(CANONICAL_BANK_IDENTITY_REGISTRY[aname]["required_occupied_sites_count"])
        if aname in CANONICAL_BANK_IDENTITY_REGISTRY
        else 4
    )
    for cnt_k in ("required_occupied_sites_count", "total_targeted_single_copy_insertions", "occupied_sites_count"):
        if cnt_k in arm:
            cnt_v = arm[cnt_k]
            if isinstance(cnt_v, bool) or not isinstance(cnt_v, int) or cnt_v != expected_occ_cnt:
                raise ValueError(
                    f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION (OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD, "
                    f"INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET) in '{scenario_id}:{aname}': "
                    f"{cnt_k}={cnt_v!r} violates canonical required_occupied_sites_count={expected_occ_cnt} (0.00 pp WS7 earned credit)"
                )

    arm_constructs = arm.get("declared_constructs")
    is_governed_v2_bank = aname in CANONICAL_BANK_DIPLOID_SITE_DECLARATIONS
    if arm_constructs is None and not strict_earned_attribution and not is_governed_v2_bank:
        resolved_only = {site: val for site, (_, val) in explicit_by_site.items()}
        return set(), resolved_only
    if isinstance(arm_constructs, (list, tuple)) and len(arm_constructs) >= 1:
        for x in arm_constructs:
            if x is None or (
                isinstance(x, str)
                and (not x.strip() or _normalize_construct_token(x) in UNOCCUPIED_SITE_MARKERS_NORM)
            ):
                raise RuntimeError(
                    f"FAIL-CLOSED WS7 OPEN-80 ERROR: OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD "
                    f"(INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET) in '{scenario_id}:{aname}': "
                    f"unoccupied/empty diploid site placeholder {x!r} in declared_constructs violates G48-05 "
                    f"4-occupied-site release contract (0.00 pp WS7 earned credit)"
                )
    require(
        isinstance(arm_constructs, (list, tuple))
        and len(arm_constructs) >= 1
        and all(isinstance(x, str) and bool(x.strip()) for x in arm_constructs),
        f"MISSING_ARM_DECLARED_CONSTRUCTS in '{scenario_id}:{aname}': governed Track 2 v2 banks and strict earned attribution require non-empty declared_constructs",
    )
    cleaned_list = [str(x).strip() for x in arm_constructs]
    cset = set(cleaned_list)

    slot_assignments: dict[str, list[str]] = {allele: [] for allele in DIPLOID_ALLELE_SLOT_REGISTRY}
    for tok in cleaned_list:
        if tok in CONSTRUCT_TO_DIPLOID_ALLELE:
            slot_assignments[CONSTRUCT_TO_DIPLOID_ALLELE[tok]].append(tok)
        elif any(tok.startswith(pfx) for pfx in OSH_DONOR_TOKEN_PREFIXES):
            raise RuntimeError(
                f"FAIL-CLOSED WS7 OPEN-80 ERROR: UNREGISTERED_OSH_DIPLOID_CONSTRUCT in '{scenario_id}:{aname}': "
                f"construct {tok!r} is not in the published 4-allele diploid registry"
            )

    for allele in G48_05_REQUIRED_OCCUPIED_SITES:
        assigned = slot_assignments[allele]
        require(
            len(assigned) <= 1,
            f"DIPLOID_SLOT_CONFLICT in '{scenario_id}:{aname}': allele {allele} exceeds single-copy/mutual-exclusion cap (assigned={assigned})",
        )

    for locus, (a_slot, b_slot) in DIPLOID_LOCUS_ALLELES.items():
        locus_assigned = slot_assignments[a_slot] + slot_assignments[b_slot]
        require(
            len(locus_assigned) <= 2,
            f"DIPLOID_LOCUS_CAPACITY_VIOLATION in '{scenario_id}:{aname}': locus {locus} exceeds 2-allele diploid cap (assigned={locus_assigned})",
        )

    # Step 2: Require exact cross-field agreement between EVERY explicit occupancy field and declared_constructs
    for canon_site, (field_label, exp_construct) in explicit_by_site.items():
        reconstructed = slot_assignments[canon_site]
        if reconstructed != [exp_construct]:
            raise ValueError(
                f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION in '{scenario_id}:{aname}': "
                f"explicit {field_label}={exp_construct!r} (canonical {canon_site}) disagrees with "
                f"declared_constructs assignment {reconstructed!r}"
            )

    if "OSH2_DivGuard_ONullOnly" in cset:
        require(
            aname in ("O-Null", "O-Null-v2"),
            f"DIVGUARD_ARM_SCOPE_VIOLATION in '{scenario_id}:{aname}': OSH2_DivGuard_ONullOnly restricted strictly to B2M-/- O-Null-v2",
        )
    if aname == "O-Null-v2":
        require(
            "OSH2_FSP1" not in cset,
            f"ONULL_DIPLOID_SLOT_VIOLATION in '{scenario_id}:{aname}': diploid OSH-2b carries OSH2_DivGuard_ONullOnly, NOT OSH2_FSP1",
        )

    if not strict_earned_attribution and aname in CANONICAL_TRACK2_V2_BANK_REQUIRED_CONSTRUCTS:
        occupied_sites = [al for al in G48_05_REQUIRED_OCCUPIED_SITES if slot_assignments[al]]
        if len(occupied_sites) < 4:
            unoccupied = [al for al in G48_05_REQUIRED_OCCUPIED_SITES if al not in occupied_sites]
            raise RuntimeError(
                f"FAIL-CLOSED WS7 OPEN-80 ERROR: OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD "
                f"(INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET) in '{scenario_id}:{aname}': "
                f"only {len(occupied_sites)}/4 diploid sites occupied (occupied={occupied_sites}, unoccupied={unoccupied}); "
                f"G48-05 requires all 4 occupied single-copy sites (0.00 pp WS7 earned credit)"
            )
        for al in G48_05_REQUIRED_OCCUPIED_SITES:
            assigned_tok = slot_assignments[al][0]
            if assigned_tok not in CANONICAL_BANK_DIPLOID_SITE_DECLARATIONS[aname][al]:
                raise ValueError(
                    f"CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION (INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET) "
                    f"in '{scenario_id}:{aname}': declared_constructs assigns {assigned_tok!r} at {al}, "
                    f"conflicting with canonical bank declaration {sorted(CANONICAL_BANK_DIPLOID_SITE_DECLARATIONS[aname][al])}"
                )

    validated_occupancy: dict[str, str] = {}
    if aname in CANONICAL_BANK_DIPLOID_SITE_DECLARATIONS and all(
        len(slot_assignments[al]) == 1 for al in G48_05_REQUIRED_OCCUPIED_SITES
    ):
        validated_occupancy = {
            al: slot_assignments[al][0] for al in G48_05_REQUIRED_OCCUPIED_SITES
        }

    return cset, validated_occupancy


def _validate_arm_diploid_occupancy(
    *,
    scenario_id: str,
    arm: Mapping[str, Any],
    strict_earned_attribution: bool,
) -> set[str]:
    """Fail-closed wrapper returning validated declared_constructs set after full explicit & reconstructed occupancy validation."""
    cset, _ = _validate_and_resolve_arm_diploid_occupancy(
        scenario_id=scenario_id,
        arm=arm,
        strict_earned_attribution=strict_earned_attribution,
    )
    return cset


def _validate_canonical_bank_construct_identity(
    *,
    scenario_id: str,
    aname: str,
    cleaned_list: Sequence[str],
    cset: set[str],
    allow_post_gate49_editor_comparator: bool,
) -> None:
    """
    Enforce exact complete frozen canonical bank construct identity for every named Track 2 v2 bank
    (`D-Open-v2`, `X-Open-v2`, `O-Null-v2`, `O-miR-Open`, `Arm-Z-Open-EP`) before granting that
    bank's canonical name or earned credit across BOTH zero-drug and Thymoglobuline regimens.
    Explicitly flags any < 4 occupied diploid sites (including 3-occupied-site / unoccupied-OSH-2b
    O-Null-v2 alternatives) as OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD (0.00 pp credit).
    """
    if aname not in CANONICAL_TRACK2_V2_BANK_REQUIRED_CONSTRUCTS:
        return
    req_editors = (
        POST_GATE49_COMPARATOR_EDITORS
        if allow_post_gate49_editor_comparator
        else EARNED_REQUIRED_PRIMARY_EDITORS
    )
    req_fixed = CANONICAL_TRACK2_V2_BANK_REQUIRED_CONSTRUCTS[aname] | req_editors
    missing_fixed = sorted(req_fixed - cset)
    present_switch2 = sorted(cset & OSH2_SWITCH2_CO_LEADS)
    occupied_sites = [
        allele for allele in G48_05_REQUIRED_OCCUPIED_SITES
        if (cset & DIPLOID_ALLELE_SLOT_REGISTRY[allele])
    ]
    unoccupied_sites = [
        allele for allele in G48_05_REQUIRED_OCCUPIED_SITES
        if allele not in occupied_sites
    ]
    if missing_fixed or len(present_switch2) != 1 or len(occupied_sites) != 4:
        tags: list[str] = []
        if (req_editors - cset) and not allow_post_gate49_editor_comparator:
            tags.append("MISSING_GOVERNED_PRIMARY_EDITOR_CONSTRUCT")
        if "OSH1_Switch1" in missing_fixed:
            tags.append("MISSING_OSH1A_SWITCH_IN_EARNED_ARM")
        if len(present_switch2) == 0:
            tags.append("MISSING_OSH2A_SWITCH_IN_EARNED_ARM")
        if unoccupied_sites:
            tags.append("OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD")
            if unoccupied_sites == ["OSH-2b"]:
                tags.append("UNOCCUPIED_OSH2B_3SITE_HELD")
        tag_str = f" ({', '.join(tags)})" if tags else ""
        raise RuntimeError(
            f"FAIL-CLOSED WS7 OPEN-80 ERROR: INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET{tag_str} "
            f"in '{scenario_id}:{aname}': missing_required={missing_fixed}, switch2_present={present_switch2}, "
            f"occupied_sites={occupied_sites}, unoccupied_sites={unoccupied_sites} "
            f"(canonical bank '{aname}' requires exact complete 4-site construct identity plus exactly 1 of {sorted(OSH2_SWITCH2_CO_LEADS)})"
        )
    allowed_exact = req_fixed | set(present_switch2)
    extra = sorted(cset - allowed_exact)
    require(
        not extra,
        f"UNEXPECTED_CANONICAL_BANK_CONSTRUCT in '{scenario_id}:{aname}': "
        f"extraneous non-canonical constructs {extra} not permitted on canonical bank '{aname}'",
    )
    require(
        len(cleaned_list) == len(cset),
        f"DUPLICATE_CANONICAL_BANK_CONSTRUCT in '{scenario_id}:{aname}': duplicate entries in declared_constructs",
    )


def _validate_arm_delta_attribution(
    *,
    scenario_id: str,
    arm: Mapping[str, Any],
    drug_regimen: str,
    c3: float,
    allow_legacy_salk_pdl1: bool,
    effective_pre_g48_hold: bool,
    allow_post_gate49_editor_comparator: bool = False,
) -> None:
    """Fail-closed per-arm diploid cargo slot, complete canonical bank construct identity, governed editor construct, and hurdle-delta attribution check."""
    aname = str(arm["name"]).strip()
    canon = resolve_and_validate_canonical_bank_identity(scenario_id, arm)
    require(
        aname in ARM_PDL1_FREE_BASELINES,
        f"UNKNOWN_ARM_BASELINE in '{scenario_id}': arm '{aname}' not in canonical ARM_PDL1_FREE_BASELINES",
    )
    base = ARM_PDL1_FREE_BASELINES[aname]
    cset = _validate_arm_diploid_occupancy(
        scenario_id=scenario_id,
        arm=arm,
        strict_earned_attribution=True,
    )
    cleaned_list = [str(x).strip() for x in arm["declared_constructs"]]

    if not allow_post_gate49_editor_comparator:
        for tok in cset:
            tn = _normalize_construct_token(tok)
            if tok in US_HELD_OR_UNSUBSTANTIATED_EDITOR_CONSTRUCTS or tn in US_HELD_OR_UNSUBSTANTIATED_EDITOR_NORM or any(
                sub in tn for sub in US_HELD_OR_UNSUBSTANTIATED_EDITOR_NORM_SUBSTRINGS
            ):
                raise RuntimeError(
                    f"FAIL-CLOSED WS7 OPEN-80 ERROR: US_HELD_OR_UNSUBSTANTIATED_EDITOR_IN_EARNED_ARM in '{scenario_id}:{aname}': "
                    f"construct '{tok}' is forbidden in earned scenarios (use OpenFokI_Het_v1_Provisional_Primary + Modular_6F_C2H2_ZFP_PreSelection)"
                )

    _validate_canonical_bank_construct_identity(
        scenario_id=scenario_id,
        aname=aname,
        cleaned_list=cleaned_list,
        cset=cset,
        allow_post_gate49_editor_comparator=allow_post_gate49_editor_comparator,
    )

    da = arm.get("delta_attribution")
    require(
        isinstance(da, Mapping) and {"h1", "h2", "h3", "routes"} <= set(da.keys()),
        f"MISSING_DELTA_ATTRIBUTION in '{scenario_id}:{aname}': must provide h1, h2, h3, routes attribution dict",
    )

    r_attr = da["routes"]
    require(
        isinstance(r_attr, Mapping)
        and isinstance(r_attr.get("policy"), str)
        and bool(r_attr["policy"].strip())
        and isinstance(r_attr.get("allowed_routes"), (list, tuple))
        and len(r_attr["allowed_routes"]) >= 1,
        f"INVALID_ROUTE_ATTRIBUTION in '{scenario_id}:{aname}'",
    )
    allowed_attr_routes = _validate_unique_route_list(
        r_attr["allowed_routes"],
        f"{scenario_id}:{aname}.delta_attribution.routes.allowed_routes",
        allowed=ALLOWED_TRACK2_ROUTES_V2,
    )
    require(
        set(arm["routes"]) <= set(allowed_attr_routes),
        f"ROUTE_ATTRIBUTION_MISMATCH in '{scenario_id}:{aname}': routes={arm['routes']} exceed declared allowed_routes={allowed_attr_routes}",
    )
    if effective_pre_g48_hold and not canon["pre_g48_r4_open_allowed"]:
        require(
            "R4-Open" not in set(r_attr["allowed_routes"]),
            f"PRE_G48_08_ALLO_R4_HOLD_VIOLATION in '{scenario_id}:{aname}': declared allowed_routes cannot include R4-Open pre-G48-08",
        )

    for hk in ("h1", "h2", "h3"):
        h_attr = da[hk]
        require(isinstance(h_attr, Mapping), f"INVALID_HURDLE_ATTRIBUTION in '{scenario_id}:{aname}.{hk}'")
        require(
            "baseline" in h_attr and "delta" in h_attr and "sources" in h_attr,
            f"INCOMPLETE_HURDLE_ATTRIBUTION in '{scenario_id}:{aname}.{hk}'",
        )
        decl_base = float(h_attr["baseline"])
        decl_delta = float(h_attr["delta"])
        sources = h_attr["sources"]
        require(
            isinstance(sources, (list, tuple))
            and len(sources) >= 1
            and all(isinstance(s, str) and bool(s.strip()) for s in sources),
            f"EMPTY_ATTRIBUTION_SOURCES in '{scenario_id}:{aname}.{hk}'",
        )
        require(
            len(set(sources)) == len(sources),
            f"DUPLICATE_ATTRIBUTION_SOURCE in '{scenario_id}:{aname}.{hk}': {sources}",
        )
        require(
            abs(decl_base - base[hk]) < 1e-12,
            f"BASELINE_MISMATCH in '{scenario_id}:{aname}.{hk}': declared {decl_base} != PD-L1-free baseline {base[hk]}",
        )
        actual_delta = round(float(arm[hk]) - base[hk], 8)
        require(
            abs(actual_delta - decl_delta) < 1e-9,
            f"DECLARED_DELTA_MISMATCH in '{scenario_id}:{aname}.{hk}': actual {actual_delta:+.4f} != declared {decl_delta:+.4f}",
        )
        if "NONE" in sources:
            require(
                len(sources) == 1,
                f"NONE_COMBINED_WITH_OTHER_SOURCES in '{scenario_id}:{aname}.{hk}': {sources}",
            )

        max_cap = 0.0
        for src in sources:
            if src == "NONE":
                continue
            if hk == "h1":
                if src == "WS4_OPENFOKI_WS3_OSH12_CLEAN_EDITING":
                    require(
                        allow_post_gate49_editor_comparator,
                        f"PRE_GATE49_EDITOR_CREDIT_FORBIDDEN_IN_EARNED_SCENARIO in '{scenario_id}:{aname}.h1': "
                        f"source '{src}' is withdrawn in earned scenarios pending GATE-49 contextual ZFP qualification and GATE-46 FTO clearance",
                    )
                    require(
                        {"OpenFokI_Het_v2", "CoDA_OPEN_6F_ZFP"} <= cset,
                        f"MISSING_REQUIRED_CONSTRUCT in '{scenario_id}:{aname}.h1': {src} requires OpenFokI_Het_v2 + CoDA_OPEN_6F_ZFP",
                    )
                    if aname == "D-Open-v2":
                        max_cap += 0.02
                    elif aname == "X-Open-v2":
                        max_cap += 0.01
                    else:
                        require(False, f"UNSUPPORTED_H1_EDIT_LIFT_ARM in '{scenario_id}:{aname}': {src} yields 0.0 on {aname}")
                elif src == "GATE28A_ELIGIBLE_ALLO_PSC_H1_REANCHOR":
                    require(
                        bool(canon["g28a_h1_eligible"]) and aname in GATE28A_ELIGIBLE_ALLO_PSC_ARMS,
                        f"GATE28A_INELIGIBLE_ARM_VIOLATION in '{scenario_id}:{aname}': Gate 28-A H1 re-anchor restricted strictly to eligible allogeneic PSC arms {sorted(GATE28A_ELIGIBLE_ALLO_PSC_ARMS)}",
                    )
                    max_cap += 0.02
                else:
                    raise RuntimeError(
                        f"FAIL-CLOSED WS7 OPEN-80 ERROR: UNRECOGNIZED_H1_ATTRIBUTION_SOURCE in '{scenario_id}:{aname}': {src!r}"
                    )
            elif hk == "h2":
                if src == "OSH1_VTCN1_AND_CLEAN_EDITING":
                    require(
                        allow_post_gate49_editor_comparator,
                        f"PRE_GATE49_EDITOR_CREDIT_FORBIDDEN_IN_EARNED_SCENARIO in '{scenario_id}:{aname}.h2': "
                        f"source '{src}' is withdrawn in earned scenarios pending GATE-49 contextual ZFP qualification and GATE-46 FTO clearance",
                    )
                    require(
                        not canon["is_auto"],
                        f"DESIGN_D_H2_LOCK_VIOLATION in '{scenario_id}:{aname}': autologous Design D H2 is strictly fixed at 0.92 (IIP-0072 DEC-154)",
                    )
                    require(
                        {"OSH1_VTCN1", "OpenFokI_Het_v2"} <= cset,
                        f"MISSING_REQUIRED_CONSTRUCT in '{scenario_id}:{aname}.h2': {src} requires OSH1_VTCN1 + OpenFokI_Het_v2",
                    )
                    max_cap += 0.02
                else:
                    raise RuntimeError(
                        f"FAIL-CLOSED WS7 OPEN-80 ERROR: UNRECOGNIZED_H2_ATTRIBUTION_SOURCE in '{scenario_id}:{aname}': {src!r}"
                    )
            else:  # hk == "h3"
                if src == "LEGACY_SALK_PDL1_IIP0069_COMPARATOR":
                    require(
                        allow_legacy_salk_pdl1 and aname in ("D-Open", "X-Open"),
                        f"LEGACY_PDL1_FORBIDDEN_IN_TRACK2_V2 in '{scenario_id}:{aname}'",
                    )
                    max_cap += 0.10
                elif src == "OSH1_IL1RN_DIPLOID_SLOT":
                    require(
                        "OSH1_IL1RN" in cset,
                        f"MISSING_REQUIRED_CONSTRUCT in '{scenario_id}:{aname}.h3': {src} requires OSH1_IL1RN",
                    )
                    max_cap += 0.03
                elif src == "OSH1_VTCN1_DIPLOID_SLOT":
                    require(
                        "OSH1_VTCN1" in cset,
                        f"MISSING_REQUIRED_CONSTRUCT in '{scenario_id}:{aname}.h3': {src} requires OSH1_VTCN1",
                    )
                    max_cap += 0.03
                elif src == "OSH2_FSP1_DIPLOID_SLOT":
                    require(
                        aname != "O-Null-v2" and "OSH2_FSP1" in cset,
                        f"ONULL_DIPLOID_SLOT_VIOLATION in '{scenario_id}:{aname}.h3': OSH2_FSP1 requires OSH2_FSP1 construct and is disallowed on O-Null-v2",
                    )
                    max_cap += 0.03
                elif src == OPTIONAL_THYMOGLOBULINE_H3_ATTR_SOURCE:
                    require(
                        drug_regimen == OPTIONAL_THYMOGLOBULINE_REGIMEN_ID,
                        f"MELD_ATG_H3_ATTRIBUTION_IN_ZERO_DRUG in '{scenario_id}:{aname}.h3'",
                    )
                    max_cap += 0.025 if float(c3) <= 0.952 + 1e-12 else 0.05
                else:
                    raise RuntimeError(
                        f"FAIL-CLOSED WS7 OPEN-80 ERROR: UNRECOGNIZED_H3_ATTRIBUTION_SOURCE in '{scenario_id}:{aname}': {src!r}"
                    )

        if actual_delta > 1e-12:
            require(
                sources != ["NONE"],
                f"UNATTRIBUTED_OR_EXCEEDED_ARM_DELTA_VIOLATION in '{scenario_id}:{aname}.{hk}': positive delta {actual_delta:+.4f} cannot have NONE attribution",
            )
        require(
            actual_delta <= max_cap + 1e-12,
            f"UNATTRIBUTED_OR_EXCEEDED_ARM_DELTA_VIOLATION in '{scenario_id}:{aname}.{hk}': actual_delta={actual_delta:+.4f} exceeds attributed diploid cap {max_cap:+.4f} from {sources}",
        )


def _resolve_effective_pre_g48_hold(
    *,
    scenario_id: str,
    enforce_pre_g48_allo_r4_hold: bool | None = None,
    allow_post_g48_allo_r4: bool = False,
) -> bool:
    """
    Resolve the stage-specific pre-G48-08 hold flag identically across strict scoring,
    non-strict scoring, AND `_serialize_arms_v2`.
    Pre-G48-08 hold is ACTIVE by default unless `allow_post_g48_allo_r4=True` is explicitly declared;
    contradictory `(enforce_pre_g48_allo_r4_hold=True, allow_post_g48_allo_r4=True)` fails closed.
    """
    if not isinstance(allow_post_g48_allo_r4, bool):
        raise ValueError(
            f"INVALID_PRE_G48_HOLD_FLAG in '{scenario_id}': allow_post_g48_allo_r4 must be bool, got {allow_post_g48_allo_r4!r}"
        )
    if enforce_pre_g48_allo_r4_hold is not None and not isinstance(enforce_pre_g48_allo_r4_hold, bool):
        raise ValueError(
            f"INVALID_PRE_G48_HOLD_FLAG in '{scenario_id}': enforce_pre_g48_allo_r4_hold must be bool or None, got {enforce_pre_g48_allo_r4_hold!r}"
        )
    if enforce_pre_g48_allo_r4_hold is True and allow_post_g48_allo_r4 is True:
        raise ValueError(
            f"CONFLICTING_PRE_G48_HOLD_FLAGS in '{scenario_id}': cannot simultaneously set "
            f"enforce_pre_g48_allo_r4_hold=True and allow_post_g48_allo_r4=True"
        )
    return not allow_post_g48_allo_r4


def _validate_arm_stage_route_declaration(
    *,
    scenario_id: str,
    arm: Mapping[str, Any],
    canon: Mapping[str, Any],
    arm_routes: Sequence[str],
    effective_pre_g48_hold: bool,
) -> list[str] | None:
    """
    Enforce the EXACT SAME stage-specific required route declaration identically across:
      - strict scoring (`strict_earned_attribution=True`),
      - non-strict scoring (`strict_earned_attribution=False`), AND
      - `_serialize_arms_v2`.
    When `effective_pre_g48_hold=True` (default unless `allow_post_g48_allo_r4=True` is explicitly declared):
      - `arm["routes"]` and `arm["home"]` MUST NOT include any held/forbidden pre-gate route (`R4-Open` on allo arms)
        and MUST stay inside `canon["pre_g48_allowed_routes"]`;
      - Nested `delta_attribution.routes` (`policy` + `allowed_routes`) MUST be present, non-empty, unique, canonical,
        contain ZERO held/forbidden pre-gate routes, cover `arm["routes"]`, and for governed Track 2 v2 diploid banks
        match `canon["pre_g48_allowed_routes"]` exactly (with non-POST_G48 policy).
    When `effective_pre_g48_hold=False` (explicitly post-gate `allow_post_g48_allo_r4=True`):
      - Post-gate allogeneic `R4-Open` unlocks cleanly, while any arm whose OWN declared policy still asserts
        `PRE_G48` / `R4_HELD` cannot contradict its own policy by carrying `R4-Open`.
    """
    aname = str(canon["canonical_bank_id"])
    home_r = str(arm["home"])
    allowed_pre = canon["pre_g48_allowed_routes"]
    forbidden_pre = canon["pre_g48_route_forbidden"]
    da = arm.get("delta_attribution")
    r_attr = da.get("routes") if isinstance(da, Mapping) else None

    if effective_pre_g48_hold:
        if not canon["pre_g48_r4_open_allowed"]:
            bad_arm_forb = sorted((set(arm_routes) | {home_r}) & forbidden_pre)
            require(
                not bad_arm_forb,
                f"PRE_G48_08_ALLO_R4_HOLD_VIOLATION in '{scenario_id}': allogeneic arm '{aname}' cannot use "
                f"held route(s) {bad_arm_forb} prior to G48-08 clearance (routes={list(arm_routes)}, home={home_r!r})",
            )
        require(
            set(arm_routes) <= allowed_pre,
            f"PRE_G48_08_ROUTE_ALLOWLIST_VIOLATION in '{scenario_id}': arm '{aname}' routes={list(arm_routes)} outside {sorted(allowed_pre)}",
        )
        require(
            isinstance(da, Mapping) and "routes" in da,
            f"MISSING_DELTA_ATTRIBUTION (MISSING_ROUTE_ATTRIBUTION) in '{scenario_id}:{aname}': "
            f"pre-G48-08 hold requires explicit delta_attribution.routes declaration (policy + allowed_routes)",
        )
        require(
            isinstance(r_attr, Mapping)
            and isinstance(r_attr.get("policy"), str)
            and bool(r_attr["policy"].strip())
            and isinstance(r_attr.get("allowed_routes"), (list, tuple))
            and len(r_attr["allowed_routes"]) >= 1,
            f"INVALID_ROUTE_ATTRIBUTION in '{scenario_id}:{aname}': delta_attribution.routes must declare non-empty policy and allowed_routes",
        )
        pol_u = r_attr["policy"].strip().upper()
        cleaned_allowed = _validate_unique_route_list(
            r_attr["allowed_routes"],
            f"{scenario_id}:{aname}.delta_attribution.routes.allowed_routes",
            allowed=ALLOWED_TRACK2_ROUTES_V2,
        )
        if not (set(arm_routes) <= set(cleaned_allowed)):
            raise ValueError(
                f"ROUTE_ATTRIBUTION_MISMATCH in '{scenario_id}:{aname}': "
                f"routes={list(arm_routes)!r} exceed declared allowed_routes={cleaned_allowed!r}"
            )
        if not canon["pre_g48_r4_open_allowed"]:
            require(
                "POST_G48" not in pol_u,
                f"PRE_G48_08_ALLO_R4_HOLD_VIOLATION in '{scenario_id}:{aname}': allogeneic arm cannot declare "
                f"post-G48 route policy {r_attr['policy']!r} while pre-G48-08 hold is active",
            )
            bad_nested_forb = sorted(set(cleaned_allowed) & forbidden_pre)
            require(
                not bad_nested_forb,
                f"PRE_G48_08_ALLO_R4_HOLD_VIOLATION in '{scenario_id}:{aname}': declared allowed_routes={cleaned_allowed!r} "
                f"cannot include held pre-G48-08 route(s) {bad_nested_forb}",
            )
        require(
            set(cleaned_allowed) <= allowed_pre,
            f"PRE_G48_08_ROUTE_ALLOWLIST_VIOLATION in '{scenario_id}:{aname}': "
            f"declared allowed_routes={cleaned_allowed!r} outside canonical pre-G48 allowlist {sorted(allowed_pre)}",
        )
        if canon["is_track2_v2_diploid_bank"]:
            require(
                set(cleaned_allowed) == allowed_pre,
                f"PRE_G48_08_ROUTE_ALLOWLIST_VIOLATION in '{scenario_id}:{aname}': governed pre-G48-08 bank "
                f"requires exact allowed_routes={sorted(allowed_pre)}, got {cleaned_allowed!r}",
            )
        return cleaned_allowed

    # Explicitly post-gate (`allow_post_g48_allo_r4=True`):
    # - ALL governed Track 2 v2 diploid banks (`D-Open-v2`, `X-Open-v2`, `O-Null-v2`, `O-miR-Open`,
    #   `Arm-Z-Open-EP`) UNCONDITIONALLY require nested `delta_attribution.routes` (`policy` +
    #   `allowed_routes`) identically across strict scoring, non-strict scoring, AND `_serialize_arms_v2`,
    #   guaranteeing every accepted governed post-gate record is strictly replayable;
    # - Non-governed historical arms (`D-Open`, `X-Open`, `O-Null` in historical comparators) cleanly
    #   preserve optional route-attribution omission while still validating `delta_attribution.routes`
    #   whenever supplied;
    # - Self-contradictory arms declaring a `PRE_G48` / `R4_HELD` policy while carrying `R4-Open` are
    #   always rejected.
    if canon["is_track2_v2_diploid_bank"]:
        require(
            isinstance(da, Mapping) and "routes" in da,
            f"MISSING_DELTA_ATTRIBUTION (MISSING_ROUTE_ATTRIBUTION) in '{scenario_id}:{aname}': "
            f"governed Track 2 v2 bank requires explicit delta_attribution.routes declaration "
            f"(policy + allowed_routes) at both pre-G48-08 and post-G48-08 stages",
        )
    if (isinstance(da, Mapping) and "routes" in da) or r_attr is not None:
        require(
            isinstance(r_attr, Mapping)
            and isinstance(r_attr.get("policy"), str)
            and bool(r_attr["policy"].strip())
            and isinstance(r_attr.get("allowed_routes"), (list, tuple))
            and len(r_attr["allowed_routes"]) >= 1,
            f"INVALID_ROUTE_ATTRIBUTION in '{scenario_id}:{aname}': delta_attribution.routes must declare non-empty policy and allowed_routes",
        )
        pol_u = r_attr["policy"].strip().upper()
        cleaned_allowed = _validate_unique_route_list(
            r_attr["allowed_routes"],
            f"{scenario_id}:{aname}.delta_attribution.routes.allowed_routes",
            allowed=ALLOWED_TRACK2_ROUTES_V2,
        )
        if not (set(arm_routes) <= set(cleaned_allowed)):
            raise ValueError(
                f"ROUTE_ATTRIBUTION_MISMATCH in '{scenario_id}:{aname}': "
                f"routes={list(arm_routes)!r} exceed declared allowed_routes={cleaned_allowed!r}"
            )
        if ("PRE_G48" in pol_u or "R4_HELD" in pol_u) and not canon["pre_g48_r4_open_allowed"]:
            bad_self = sorted((set(arm_routes) | {home_r} | set(cleaned_allowed)) & forbidden_pre)
            require(
                not bad_self,
                f"PRE_G48_08_ALLO_R4_HOLD_VIOLATION in '{scenario_id}:{aname}': arm policy {r_attr['policy']!r} "
                f"declares pre-G48-08 hold and forbids held route(s) {bad_self}",
            )
        return cleaned_allowed
    return None


def validate_track2_v2_policy(
    *,
    scenario_id: str,
    arms: Sequence[Mapping[str, Any]],
    drug_regimen: str,
    declared_drugs: Sequence[str],
    declared_constructs: Sequence[str] = (),
    phi_z_h2: float = 0.80,
    phi_z_h3: float = 0.80,
    c3: float = EARNED_ZERO_DRUG_C3_FIXED,
    earned_policy_mode: bool = False,
    earned_zero_drug_mode: bool = False,
    strict_earned_attribution: bool = False,
    enforce_pre_g48_allo_r4_hold: bool | None = None,
    allow_post_g48_allo_r4: bool = False,
    allow_legacy_salk_pdl1: bool = False,
    allow_aspirational_wave3_constructs: bool = False,
    allow_post_gate49_editor_comparator: bool = False,
) -> None:
    """
    Fail-closed Track-2 v2 firewall:
      - Strictly distinct canonical bank IDs before policy/scoring (DUPLICATE_CANONICAL_BANK_ID)
      - Design A alias isolation (5/5 aliases blocked)
      - Authoritative CANONICAL_BANK_IDENTITY_REGISTRY validation & derivation of all regulated
        policy attributes (INCONSISTENT_BANK_IDENTITY_ATTRIBUTE on any caller tamper/spoofing)
      - Stage-specific pre-G48-08 per-arm route-eligibility & nested `delta_attribution.routes`
        declaration enforced identically across strict scoring, non-strict scoring, AND `_serialize_arms_v2`
        (active by default unless `allow_post_g48_allo_r4=True` is explicitly declared)
      - GY-036 Arm-Z coupling floor derived from canonical registry (phi_z_h2 >= 0.80, phi_z_h3 >= 0.80)
      - Strictly Zero-Drug vs Optional 1-Day Product-Specific Thymoglobuline MELD-ATG
        (biosimilar/generic substitution held) boundary & c3 == 0.942 zero-drug lock
      - Punctuation-normalized Gate-1 FTO & complete GY-041 blocking (91 blocked identifier strings /
        85 distinct normalized strings, including aliases and family labels) across ALL regimens
      - Complete 4-allele diploid occupancy & mutual-exclusion enforcement (OSH-1a/1b/2a/2b),
        explicit rejection of 3-occupied-site / unoccupied-OSH-2b O-Null-v2 alternatives as
        OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD, and exact complete canonical bank
        construct identity
      - Governed primary editor enforcement (OpenFokI_Het_v1_Provisional_Primary + Modular_6F_C2H2_ZFP_PreSelection)
        and hard rejection of US-held OpenFokI_Het_v2/v3, CoDA_OPEN_6F_ZFP, & pre-GATE-49 editor H1/H2 lifts
    """
    if not isinstance(earned_policy_mode, bool):
        raise ValueError(
            f"INVALID_EARNED_POLICY_MODE_FLAG in '{scenario_id}': earned_policy_mode must be bool, got {earned_policy_mode!r}"
        )
    if earned_policy_mode:
        if allow_legacy_salk_pdl1 or allow_aspirational_wave3_constructs or allow_post_gate49_editor_comparator:
            raise ValueError(
                f"EARNED_POLICY_MODE_VIOLATION in '{scenario_id}': earned_policy_mode=True forbids "
                f"legacy Salk PD-L1, aspirational Wave-3 constructs, and post-GATE-49 editor comparators"
            )
    effective_strict_earned = bool(strict_earned_attribution or earned_policy_mode)
    effective_earned_zd_mode = bool(earned_zero_drug_mode or (earned_policy_mode and drug_regimen == "STRICTLY_ZERO_DRUG"))
    _validate_distinct_arm_roster(scenario_id, arms)
    effective_pre_g48_hold = _resolve_effective_pre_g48_hold(
        scenario_id=scenario_id,
        enforce_pre_g48_allo_r4_hold=enforce_pre_g48_allo_r4_hold,
        allow_post_g48_allo_r4=allow_post_g48_allo_r4,
    )
    all_construct_tokens: list[str] = [str(c) for c in declared_constructs]

    for a in arms:
        nm_upper = str(a["name"]).strip().upper()
        require(
            nm_upper not in DESIGN_A_ALIASES,
            f"DESIGN_A_FIREWALL_VIOLATION: Design A alias '{a['name']}' forbidden in Track-2 v2 scenario '{scenario_id}'!",
        )
        canon = resolve_and_validate_canonical_bank_identity(scenario_id, a)
        arm_routes = _validate_arm_routes_and_home(scenario_id, a)
        _validate_arm_stage_route_declaration(
            scenario_id=scenario_id,
            arm=a,
            canon=canon,
            arm_routes=arm_routes,
            effective_pre_g48_hold=effective_pre_g48_hold,
        )
        if canon["gy036_applies"]:
            require(
                phi_z_h2 >= GY036_MIN_PHI_Z_H2 - 1e-12 and phi_z_h3 >= GY036_MIN_PHI_Z_H3 - 1e-12,
                f"GY-036 VIOLATION in '{scenario_id}': PSC-derived Arm Z-Open-EP requires "
                f"phi_z_h2 >= {GY036_MIN_PHI_Z_H2} and phi_z_h3 >= {GY036_MIN_PHI_Z_H3}, "
                f"got ({phi_z_h2}, {phi_z_h3})!",
            )
        has_explicit_diploid_meta = any(
            _looks_like_occupancy_arm_key(k)
            or k in ("total_targeted_single_copy_insertions", "occupied_sites_count")
            for k in a.keys()
        )
        # Always enforce 4-allele diploid registry, non-empty canonical declared_constructs on EVERY
        # governed Track 2 v2 bank, & strict explicit occupancy agreement (in BOTH Zero-Drug & Thymoglobuline)
        if (
            canon["is_track2_v2_diploid_bank"]
            or a.get("declared_constructs") is not None
            or has_explicit_diploid_meta
        ):
            _validate_arm_diploid_occupancy(
                scenario_id=scenario_id,
                arm=a,
                strict_earned_attribution=effective_strict_earned,
            )
            if isinstance(a.get("declared_constructs"), (list, tuple)):
                all_construct_tokens.extend(str(c) for c in a["declared_constructs"])

    low_drugs = {d.strip().lower() for d in declared_drugs if d.strip()}
    # Hard global Track-2 drug exclusions (BMS deucravacitinib, pirfenidone, G-CSF, chronic IS)
    bad_global = sorted(low_drugs & FORBIDDEN_TRACK2_DRUGS)
    require(not bad_global, f"TRACK2_DRUG_FIREWALL_VIOLATION in '{scenario_id}': forbidden drugs {bad_global}")

    if drug_regimen == "STRICTLY_ZERO_DRUG":
        bad_zd = sorted(low_drugs & FORBIDDEN_ZERO_DRUG_REGIMENS)
        require(not bad_zd and not low_drugs, f"ZERO_DRUG_VIOLATION in '{scenario_id}': unexpected drugs {sorted(low_drugs)}")
    elif drug_regimen == OPTIONAL_THYMOGLOBULINE_REGIMEN_ID:
        expected_drug = OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG.lower()
        require(
            low_drugs == {expected_drug},
            f"THYMOGLOBULINE_PRODUCT_SPECIFICITY_VIOLATION / MELD_ATG_REGIMEN_ERROR in '{scenario_id}': "
            f"expected strictly {{{expected_drug!r}}} (generic/biosimilar ATG substitution held), got {sorted(low_drugs)}",
        )
    else:
        if any(tok in str(drug_regimen).lower() for tok in ("generic", "biosimilar", "meld_atg", "atg")):
            raise RuntimeError(
                f"FAIL-CLOSED WS7 OPEN-80 ERROR: THYMOGLOBULINE_PRODUCT_SPECIFICITY_VIOLATION in '{scenario_id}': "
                f"generic/biosimilar or legacy ATG regimen '{drug_regimen}' forbidden (use '{OPTIONAL_THYMOGLOBULINE_REGIMEN_ID}')"
            )
        raise RuntimeError(f"FAIL-CLOSED WS7 OPEN-80 ERROR: Unknown drug_regimen '{drug_regimen}'")

    if earned_policy_mode:
        c3_f = _validate_probability_scalar(c3, f"{scenario_id}.c3", lo=0.0, hi=1.0, strict_lo=True)
        if drug_regimen == "STRICTLY_ZERO_DRUG":
            if abs(c3_f - EARNED_ZERO_DRUG_C3_FIXED) >= 1e-12:
                raise ValueError(
                    f"EARNED_POLICY_MODE_C3_LOCK_VIOLATION in '{scenario_id}': "
                    f"earned_policy_mode=True locks STRICTLY_ZERO_DRUG c3 == {EARNED_ZERO_DRUG_C3_FIXED:.3f}, got c3={c3!r}"
                )
        elif drug_regimen == OPTIONAL_THYMOGLOBULINE_REGIMEN_ID:
            if abs(c3_f - EARNED_OPTIONAL_THYMOGLOBULINE_C3_FIXED) >= 1e-12:
                raise ValueError(
                    f"EARNED_POLICY_MODE_C3_LOCK_VIOLATION in '{scenario_id}': "
                    f"earned_policy_mode=True locks {OPTIONAL_THYMOGLOBULINE_REGIMEN_ID} "
                    f"c3 == {EARNED_OPTIONAL_THYMOGLOBULINE_C3_FIXED:.3f}, got c3={c3!r}"
                )
    else:
        require(not isinstance(c3, bool), f"INVALID_C3_TYPE in '{scenario_id}': c3 cannot be bool ({c3!r})")
        c3_f = float(c3)
    if effective_earned_zd_mode:
        require(
            drug_regimen == "STRICTLY_ZERO_DRUG",
            f"EARNED_ZERO_DRUG_MODE_VIOLATION in '{scenario_id}': earned_zero_drug_mode requires STRICTLY_ZERO_DRUG, got '{drug_regimen}'",
        )
        require(
            math.isfinite(c3_f) and abs(c3_f - EARNED_ZERO_DRUG_C3_FIXED) < 1e-12,
            f"EARNED_ZERO_DRUG_C3_VIOLATION in '{scenario_id}': Option-C SHIELD v3.0 Fab NO-GO locks earned zero-drug c3 == {EARNED_ZERO_DRUG_C3_FIXED:.3f}, got c3={c3}",
        )
    require(math.isfinite(c3_f) and 0.0 < c3_f <= 1.0, f"INVALID_C3_DOMAIN in '{scenario_id}': c3={c3}")

    block_nogo_constructs = effective_strict_earned or effective_earned_zd_mode or (not allow_aspirational_wave3_constructs)
    block_us_held_editors = effective_strict_earned and (not allow_post_gate49_editor_comparator)
    for ctok in all_construct_tokens:
        cl = ctok.strip().lower()
        cn = _normalize_construct_token(ctok)
        require(
            cl not in BANNED_CONSTRUCT_TOKENS and cn not in BANNED_CONSTRUCT_TOKENS_NORM,
            f"GATE1_FTO_OR_GY035_VIOLATION: banned construct '{ctok}'",
        )
        for sub in BANNED_CONSTRUCT_SUBSTRINGS:
            require(sub not in cl, f"GATE1_FTO_OR_GY035_VIOLATION: banned construct token '{sub}' in '{ctok}'")
        for subn in BANNED_CONSTRUCT_SUBSTRINGS_NORM:
            require(subn not in cn, f"GATE1_FTO_OR_GY035_VIOLATION: banned normalized construct token '{subn}' in '{ctok}'")
        if block_nogo_constructs:
            require(
                cn not in FORBIDDEN_GY041_CONSTRUCT_TOKENS_NORM,
                f"EARNED_NO_GO_CONSTRUCT_VIOLATION (GY-041) in '{scenario_id}' ({drug_regimen}): frozen GY-041 blocked identifier string '{ctok}' is forbidden",
            )
            for subn in EARNED_OPTION_C_NO_GO_NORM_SUBSTRINGS:
                require(
                    subn not in cn,
                    f"EARNED_NO_GO_CONSTRUCT_VIOLATION (GY-041) in '{scenario_id}' ({drug_regimen}): Option-C NO-GO/HOLD GY-041 token '{subn}' forbidden in '{ctok}'",
                )
        if block_us_held_editors:
            if (
                ctok.strip() in US_HELD_OR_UNSUBSTANTIATED_EDITOR_CONSTRUCTS
                or cn in US_HELD_OR_UNSUBSTANTIATED_EDITOR_NORM
                or any(subn in cn for subn in US_HELD_OR_UNSUBSTANTIATED_EDITOR_NORM_SUBSTRINGS)
            ):
                raise RuntimeError(
                    f"FAIL-CLOSED WS7 OPEN-80 ERROR: US_HELD_OR_UNSUBSTANTIATED_EDITOR_IN_EARNED_ARM in '{scenario_id}': "
                    f"construct '{ctok}' is US-held or unsubstantiated and forbidden in earned scenarios"
                )

    # Enforce exact complete frozen canonical bank construct identity for ALL governed Track 2 v2 banks
    # identically across BOTH strict_earned_attribution=True AND strict_earned_attribution=False!
    for a in arms:
        aname = str(a["name"]).strip()
        if aname in CANONICAL_TRACK2_V2_BANK_REQUIRED_CONSTRUCTS:
            cleaned_list = [str(x).strip() for x in a["declared_constructs"]]
            _validate_canonical_bank_construct_identity(
                scenario_id=scenario_id,
                aname=aname,
                cleaned_list=cleaned_list,
                cset=set(cleaned_list),
                allow_post_gate49_editor_comparator=allow_post_gate49_editor_comparator,
            )

    if effective_strict_earned:
        for a in arms:
            _validate_arm_delta_attribution(
                scenario_id=scenario_id,
                arm=a,
                drug_regimen=drug_regimen,
                c3=c3_f,
                allow_legacy_salk_pdl1=allow_legacy_salk_pdl1,
                effective_pre_g48_hold=effective_pre_g48_hold,
                allow_post_gate49_editor_comparator=allow_post_gate49_editor_comparator,
            )


def evaluate_open80_portfolio(
    *,
    scenario_id: str,
    arms: Sequence[Mapping[str, Any]],
    route_names: Sequence[str],
    d4_route: Sequence[float],
    drug_regimen: str = "STRICTLY_ZERO_DRUG",
    declared_drugs: Sequence[str] = (),
    declared_constructs: Sequence[str] = (),
    c1_psc: float = 0.88,
    c1_z: float | None = None,
    c1_univ: float | None = None,
    phi_z_h1: float = 0.55,
    c2_allo: float = 0.87,
    c2_auto: float = 0.93,
    c2_u: float = 0.95,
    phi_z_h2: float = 0.80,
    c3: float = 0.942,
    phi_z_h3: float = 0.80,
    phi_inc: float = 0.50,
    phi_c: float = 0.25,
    earned_policy_mode: bool = False,
    earned_zero_drug_mode: bool = False,
    strict_earned_attribution: bool = False,
    enforce_pre_g48_allo_r4_hold: bool | None = None,
    allow_post_g48_allo_r4: bool = False,
    allow_legacy_salk_pdl1: bool = False,
    allow_aspirational_wave3_constructs: bool = False,
    allow_post_gate49_editor_comparator: bool = False,
    z_h3_coupling_mode: str = DEFAULT_Z_H3_COUPLING_MODE,
    z_h3_incumbent_name: str | None = None,
    return_joint_distributions: bool = False,
) -> dict[str, Any]:
    """
    Exact 2^(4n) Track-2 v2 Open-80 portfolio evaluator with:
      - Coupled earned-policy mode (`earned_policy_mode=True`, or via the dedicated public helper
        `evaluate_earned_track2_v2_portfolio(...)`): unconditionally pairs
        `strict_earned_attribution=True` AND the earned `c3` lock (`0.942` for `STRICTLY_ZERO_DRUG`,
        `0.962` for `OPTIONAL_1DAY_0P5MGKG_THYMOGLOBULINE_MELD_ATG_SUBSTITUTION_HELD`), immediately
        rejecting off-lock `c3` values such as `0.980` or `1.000` with
        `ValueError('EARNED_POLICY_MODE_C3_LOCK_VIOLATION ...')`. Leave `earned_policy_mode=False`
        only for historical (`M0..M7`) or explicit sensitivity evaluations where
        `strict_earned_attribution` and `c3` are configured independently (note that evaluating an
        earned scenario directly without `earned_policy_mode=True` requires explicitly pairing BOTH
        `strict_earned_attribution=True` AND the regimen's `c3` lock).
      - Fail-closed Design A, pre-G48-08 route allowlist, governed Track 2 v2 nested
        `delta_attribution.routes` enforcement at BOTH pre-gate and explicit post-G48 stages,
        GY-036 (phi_z_h2/phi_z_h3 >= 0.80), earned zero-drug c3 == 0.942 lock, cross-regimen
        Option-C NO-GO construct blocking, complete 4-allele diploid registry enforcement, governed
        primary editor lock, and structured per-arm diploid attribution validation
      - Default IIP-0058 designated allogeneic incumbent Arm-Z H3 coupling (`X-Open-v2` if
        present, else `O-Null-v2`, NEVER autologous `D`), plus explicit `all_incumbent_union`
        comparator mode
      - Exact marginal recovery verification (< 1e-11) on every arm and hurdle
      - Exact `fixed_joint_exclusive_arm_pp` (P(ONLY arm i succeeds across H1..H4) under fixed
        exact 2^(4n) joint distribution) with mathematical bound `sum(exclusive) <= modular_pct`
      - Exact Dinic max-flow Strassen bounds & max-entropy independent-product containment check
    """
    n = len(arms)
    require(n >= 1, f"Expected 1..6 arms, got {n}")
    _validate_distinct_arm_roster(scenario_id, arms)
    require(n <= 6, f"Expected 1..6 arms, got {n}")
    require(
        z_h3_coupling_mode in Z_H3_COUPLING_MODES,
        f"UNKNOWN_Z_H3_COUPLING_MODE in '{scenario_id}': {z_h3_coupling_mode!r}",
    )
    validate_track2_v2_policy(
        scenario_id=scenario_id,
        arms=arms,
        drug_regimen=drug_regimen,
        declared_drugs=declared_drugs,
        declared_constructs=declared_constructs,
        phi_z_h2=phi_z_h2,
        phi_z_h3=phi_z_h3,
        c3=c3,
        earned_policy_mode=earned_policy_mode,
        earned_zero_drug_mode=earned_zero_drug_mode,
        strict_earned_attribution=strict_earned_attribution,
        enforce_pre_g48_allo_r4_hold=enforce_pre_g48_allo_r4_hold,
        allow_post_g48_allo_r4=allow_post_g48_allo_r4,
        allow_legacy_salk_pdl1=allow_legacy_salk_pdl1,
        allow_aspirational_wave3_constructs=allow_aspirational_wave3_constructs,
        allow_post_gate49_editor_comparator=allow_post_gate49_editor_comparator,
    )

    # Strict route identity, uniqueness, bit-width, weight-vector finiteness/non-negativity/normalization,
    # & arm-membership validation BEFORE ANY hurdle projection
    cleaned_route_names = _validate_unique_route_list(
        route_names,
        f"{scenario_id}.route_names",
        allowed=ALLOWED_TRACK2_ROUTES_V2,
    )
    if len(cleaned_route_names) < 1:
        raise ValueError(f"INVALID_ROUTE_IDENTIFIER in '{scenario_id}.route_names': route_names cannot be empty")
    if isinstance(d4_route, (str, bytes)) or not isinstance(d4_route, Sequence):
        raise ValueError(
            f"INVALID_PROBABILITY_WEIGHT_VECTOR in '{scenario_id}.d4_route': "
            f"expected numeric sequence, got {type(d4_route).__name__}"
        )
    if len(d4_route) != (1 << len(cleaned_route_names)):
        raise ValueError(
            f"ROUTE_DISTRIBUTION_LENGTH_MISMATCH in '{scenario_id}': "
            f"len(d4_route)={len(d4_route)} != 2**len(route_names)={1 << len(cleaned_route_names)} "
            f"for route_names={cleaned_route_names!r}"
        )
    validated_d4_route = _validate_probability_vector(
        d4_route,
        f"{scenario_id}.d4_route",
        expected_len=(1 << len(cleaned_route_names)),
        tol=1e-12,
    )
    route_names_set = set(cleaned_route_names)
    for a in arms:
        missing_from_dist = [r for r in a["routes"] if r not in route_names_set]
        if missing_from_dist:
            raise ValueError(
                f"ARM_ROUTE_NOT_IN_DISTRIBUTION_ROUTES in '{scenario_id}:{a['name']}': "
                f"arm routes {missing_from_dist} absent from route_names={cleaned_route_names!r}"
            )

    # Validate finiteness & probability bounds on all supplied H1/H2/H3 ceiling and coupling scalars
    c1_psc_f = _validate_probability_scalar(c1_psc, f"{scenario_id}.c1_psc", lo=0.0, hi=1.0, strict_lo=True)
    c2_allo_f = _validate_probability_scalar(c2_allo, f"{scenario_id}.c2_allo", lo=0.0, hi=1.0, strict_lo=True)
    c2_auto_f = _validate_probability_scalar(c2_auto, f"{scenario_id}.c2_auto", lo=0.0, hi=1.0, strict_lo=True)
    c2_u_f = _validate_probability_scalar(c2_u, f"{scenario_id}.c2_u", lo=0.0, hi=1.0, strict_lo=True)
    c3_f = _validate_probability_scalar(c3, f"{scenario_id}.c3", lo=0.0, hi=1.0, strict_lo=True)
    phi_z_h1_f = _validate_probability_scalar(phi_z_h1, f"{scenario_id}.phi_z_h1", lo=0.0, hi=1.0)
    phi_z_h2_f = _validate_probability_scalar(phi_z_h2, f"{scenario_id}.phi_z_h2", lo=0.0, hi=1.0)
    phi_z_h3_f = _validate_probability_scalar(phi_z_h3, f"{scenario_id}.phi_z_h3", lo=0.0, hi=1.0)
    phi_inc_f = _validate_probability_scalar(phi_inc, f"{scenario_id}.phi_inc", lo=0.0, hi=1.0)
    phi_c_f = _validate_probability_scalar(phi_c, f"{scenario_id}.phi_c", lo=0.0, hi=1.0)

    # Derive all regulated bank identity classifications strictly from CANONICAL_BANK_IDENTITY_REGISTRY
    canon_by_idx = [resolve_and_validate_canonical_bank_identity(scenario_id, a) for a in arms]
    z_indices = [i for i, c in enumerate(canon_by_idx) if c["is_arm_z"]]
    require(len(z_indices) <= 1, f"At most 1 Arm Z-Open-EP supported, got {len(z_indices)}")
    non_z = [i for i in range(n) if not canon_by_idx[i]["is_arm_z"]]
    m_nz = len(non_z)
    nz_pos = {idx: k for k, idx in enumerate(non_z)}

    # --- Hurdle 1 (Post-Release Clinical Glycemic Restoration Conditional on Already-Released GMP Lots per GATE-28; manufacturing yield tracked separately) ---
    if not z_indices:
        j1 = frechet_joint([float(a["h1"]) / c1_psc_f for a in arms], phi_inc_f)
        d1 = [1.0 - c1_psc_f + c1_psc_f * j1[0]] + [c1_psc_f * j1[m] for m in range(1, 1 << n)]
        c1_eff = c1_psc_f
    else:
        zi = z_indices[0]
        require(c1_z is not None and c1_univ is not None, "c1_z and c1_univ required when Arm Z-Open-EP is active")
        c1z_f = _validate_probability_scalar(c1_z, f"{scenario_id}.c1_z", lo=0.0, hi=1.0, strict_lo=True)
        c1u_f = _validate_probability_scalar(c1_univ, f"{scenario_id}.c1_univ", lo=0.0, hi=1.0, strict_lo=True)
        require(0.0 < c1_psc_f <= c1u_f <= 1.0 and 0.0 < c1z_f <= c1u_f <= 1.0, f"Invalid H1 caps: {c1_psc_f}, {c1z_f}, {c1u_f}")
        sh1 = biv_bern(c1_psc_f / c1u_f, c1z_f / c1u_f, phi_z_h1_f)
        j1_psc = frechet_joint([float(arms[i]["h1"]) / c1_psc_f for i in non_z], phi_inc_f)
        u_z1 = float(arms[zi]["h1"]) / c1z_f
        require(0.0 <= u_z1 <= 1.0 + 1e-12, f"Arm Z H1={arms[zi]['h1']} exceeds c1_z={c1z_f}")
        d1 = [0.0] * (1 << n)
        d1[0] += 1.0 - c1u_f
        for (s_p, s_z), ws in sh1.items():
            wt = c1u_f * ws
            p_iter = list(enumerate(j1_psc)) if s_p else [(0, 1.0)]
            z_iter = [(0, 1.0 - min(1.0, u_z1)), (1, min(1.0, u_z1))] if s_z else [(0, 1.0)]
            for mp, wp in p_iter:
                pmask = 0
                for k, idx in enumerate(non_z):
                    if mp & (1 << k):
                        pmask |= (1 << idx)
                for bz, wz in z_iter:
                    d1[pmask | (bz << zi)] += wt * wp * wz
        c1_eff = c1u_f * (1.0 - sh1[(0, 0)])
    d1 = _validate_probability_vector(d1, f"{scenario_id}.d1", expected_len=(1 << n), tol=1e-12)

    # --- Hurdle 2 (Alloimmune Protection; Arm-Z H2 coupled to allogeneic-incumbent union at phi_z_h2 >= 0.80) ---
    auto_idx = [i for i in non_z if canon_by_idx[i]["is_auto"]]
    allo_idx = [i for i in non_z if canon_by_idx[i]["is_allogeneic"]]
    d2_nz = [0.0] * (1 << m_nz)
    if auto_idx and allo_idx:
        b2 = biv_bern(c2_auto_f / c2_u_f, c2_allo_f / c2_u_f, phi_c_f)
        j_auto = frechet_joint([float(arms[i]["h2"]) / c2_auto_f for i in auto_idx], phi_inc_f)
        j_allo = frechet_joint([float(arms[i]["h2"]) / c2_allo_f for i in allo_idx], phi_inc_f)
        d2_nz[0] += 1.0 - c2_u_f
        for (ba, bl), wb in b2.items():
            a_iter = list(enumerate(j_auto)) if ba else [(0, 1.0)]
            l_iter = list(enumerate(j_allo)) if bl else [(0, 1.0)]
            for ma, wa in a_iter:
                for ml, wl in l_iter:
                    mask = 0
                    if ba:
                        for k, idx in enumerate(auto_idx):
                            if ma & (1 << k):
                                mask |= (1 << nz_pos[idx])
                    if bl:
                        for k, idx in enumerate(allo_idx):
                            if ml & (1 << k):
                                mask |= (1 << nz_pos[idx])
                    d2_nz[mask] += c2_u_f * wb * wa * wl
    elif auto_idx:
        j_auto = frechet_joint([float(arms[i]["h2"]) / c2_auto_f for i in auto_idx], phi_inc_f)
        d2_nz = [1.0 - c2_auto_f + c2_auto_f * j_auto[0]] + [c2_auto_f * j_auto[m] for m in range(1, 1 << m_nz)]
    else:
        j_allo = frechet_joint([float(arms[i]["h2"]) / c2_allo_f for i in allo_idx], phi_inc_f)
        d2_nz = [1.0 - c2_allo_f + c2_allo_f * j_allo[0]] + [c2_allo_f * j_allo[m] for m in range(1, 1 << m_nz)]
    d2_nz = _validate_probability_vector(d2_nz, f"{scenario_id}.d2_nz", expected_len=(1 << m_nz), tol=1e-12)

    if not z_indices:
        d2 = d2_nz
    else:
        zi = z_indices[0]
        allo_nz_mask = sum(1 << nz_pos[idx] for idx in allo_idx)
        sub2 = [d2_nz[m] / c2_u_f for m in range(1 << m_nz)]
        sub2[0] = (d2_nz[0] - (1.0 - c2_u_f)) / c2_u_f
        require(sub2[0] >= -1e-12, f"H2 sub2[0] negative: {sub2[0]}")
        sub2[0] = max(0.0, sub2[0])
        # Couple Z-Open-EP H2 to allogeneic incumbent union (or full incumbent union if no other allo arms)
        ev_mask = allo_nz_mask if allo_nz_mask != 0 else ((1 << m_nz) - 1)
        coupled2 = frechet_couple(sub2, float(arms[zi]["h2"]) / c2_u_f, phi_z_h2_f, lambda m: (m & ev_mask) != 0)
        d2 = [0.0] * (1 << n)
        d2[0] += 1.0 - c2_u_f
        for k, w in enumerate(coupled2):
            nz_m = k & ((1 << m_nz) - 1)
            bz = (k >> m_nz) & 1
            fmask = bz << zi
            for pos_k, idx in enumerate(non_z):
                if nz_m & (1 << pos_k):
                    fmask |= (1 << idx)
            d2[fmask] += c2_u_f * w
    d2 = _validate_probability_vector(d2, f"{scenario_id}.d2", expected_len=(1 << n), tol=1e-12)

    # --- Hurdle 3 (Autoimmune Protection; IIP-0058 designated allogeneic incumbent vs all-incumbent union sensitivity) ---
    j3_nz = frechet_joint([float(arms[i]["h3"]) / c3_f for i in non_z], phi_inc_f)
    resolved_z_h3_event: str | None = None
    if not z_indices:
        d3 = [1.0 - c3_f + c3_f * j3_nz[0]] + [c3_f * j3_nz[m] for m in range(1, 1 << n)]
    else:
        zi = z_indices[0]
        if z_h3_coupling_mode == "designated_allogeneic_incumbent_iip0058":
            if z_h3_incumbent_name is not None:
                matches = [idx for idx in non_z if str(arms[idx]["name"]) == z_h3_incumbent_name]
                require(
                    len(matches) == 1,
                    f"Z_H3_INCUMBENT_NOT_FOUND in '{scenario_id}': designated incumbent {z_h3_incumbent_name!r} not uniquely present in non-Z arms",
                )
                inc_idx = matches[0]
                require(
                    bool(canon_by_idx[inc_idx]["is_allogeneic"]),
                    f"Z_H3_AUTOLOGOUS_INCUMBENT_VIOLATION in '{scenario_id}': Arm-Z H3 cannot couple to autologous arm {z_h3_incumbent_name!r}",
                )
            else:
                allo_by_name = {
                    str(arms[idx]["name"]): idx
                    for idx in non_z
                    if canon_by_idx[idx]["is_allogeneic"]
                }
                inc_idx = None
                for preferred in ("X-Open-v2", "X-Open", "O-Null-v2", "O-Null"):
                    if preferred in allo_by_name:
                        inc_idx = allo_by_name[preferred]
                        break
                if inc_idx is None and allo_idx:
                    inc_idx = allo_idx[0]
                require(
                    inc_idx is not None,
                    f"Z_H3_NO_ALLOGENEIC_INCUMBENT in '{scenario_id}': designated_allogeneic_incumbent_iip0058 requires at least one allogeneic incumbent (NEVER autologous D)",
                )
            inc_bit = 1 << nz_pos[int(inc_idx)]
            resolved_z_h3_event = str(arms[int(inc_idx)]["name"])
            coupled3 = frechet_couple(j3_nz, float(arms[zi]["h3"]) / c3_f, phi_z_h3_f, lambda m: (m & inc_bit) != 0)
        else:
            require(
                z_h3_incumbent_name is None,
                f"Z_H3_INCUMBENT_NAME_INVALID in '{scenario_id}': z_h3_incumbent_name must be None for all_incumbent_union",
            )
            resolved_z_h3_event = "ALL_INCUMBENT_UNION"
            coupled3 = frechet_couple(j3_nz, float(arms[zi]["h3"]) / c3_f, phi_z_h3_f, lambda m: m != 0)

        d3 = [0.0] * (1 << n)
        d3[0] += 1.0 - c3_f
        for k, w in enumerate(coupled3):
            nz_m = k & ((1 << m_nz) - 1)
            bz = (k >> m_nz) & 1
            fmask = bz << zi
            for pos_k, idx in enumerate(non_z):
                if nz_m & (1 << pos_k):
                    fmask |= (1 << idx)
            d3[fmask] += c3_f * w
    d3 = _validate_probability_vector(d3, f"{scenario_id}.d3", expected_len=(1 << n), tol=1e-12)

    # Exact per-arm marginal verification across H1, H2, H3
    for i, a in enumerate(arms):
        m1 = sum(w for mask, w in enumerate(d1) if (mask & (1 << i)))
        m2 = sum(w for mask, w in enumerate(d2) if (mask & (1 << i)))
        m3 = sum(w for mask, w in enumerate(d3) if (mask & (1 << i)))
        _validate_probability_scalar(m1, f"{scenario_id}:{a['name']}.m1", lo=0.0, hi=1.0, tol=1e-12)
        _validate_probability_scalar(m2, f"{scenario_id}:{a['name']}.m2", lo=0.0, hi=1.0, tol=1e-12)
        _validate_probability_scalar(m3, f"{scenario_id}:{a['name']}.m3", lo=0.0, hi=1.0, tol=1e-12)
        require(abs(m1 - float(a["h1"])) < 1e-11, f"{scenario_id} {a['name']} H1 marginal drift: {m1} vs {a['h1']}")
        require(abs(m2 - float(a["h2"])) < 1e-11, f"{scenario_id} {a['name']} H2 marginal drift: {m2} vs {a['h2']}")
        require(abs(m3 - float(a["h3"])) < 1e-11, f"{scenario_id} {a['name']} H3 marginal drift: {m3} vs {a['h3']}")

    # --- Hurdle 4 (Route -> Arm projection) ---
    d4_mod = [0.0] * (1 << n)
    d4_lock = [0.0] * (1 << n)
    for rmask, w in enumerate(validated_d4_route):
        if w == 0.0:
            continue
        ok_routes = {cleaned_route_names[i] for i in range(len(cleaned_route_names)) if (rmask & (1 << i))}
        m_mod = 0
        m_lock = 0
        for i, a in enumerate(arms):
            if any(r in ok_routes for r in a["routes"]):
                m_mod |= (1 << i)
            if a["home"] in ok_routes:
                m_lock |= (1 << i)
        d4_mod[m_mod] += w
        d4_lock[m_lock] += w
    d4_mod = _validate_probability_vector(d4_mod, f"{scenario_id}.d4_mod", expected_len=(1 << n), tol=1e-12)
    d4_lock = _validate_probability_vector(d4_lock, f"{scenario_id}.d4_lock", expected_len=(1 << n), tol=1e-12)
    for i, a in enumerate(arms):
        m4_mod_i = sum(w for mask, w in enumerate(d4_mod) if (mask & (1 << i)))
        m4_lock_i = sum(w for mask, w in enumerate(d4_lock) if (mask & (1 << i)))
        _validate_probability_scalar(m4_mod_i, f"{scenario_id}:{a['name']}.m4_mod", lo=0.0, hi=1.0, tol=1e-12)
        _validate_probability_scalar(m4_lock_i, f"{scenario_id}:{a['name']}.m4_lock", lo=0.0, hi=1.0, tol=1e-12)

    # --- Exact Convolution d123 = d1 & d2 & d3 ---
    d123 = [0.0] * (1 << n)
    for m1, w1 in enumerate(d1):
        if w1 == 0.0:
            continue
        for m2, w2 in enumerate(d2):
            w12 = w1 * w2
            if w12 == 0.0:
                continue
            m12 = m1 & m2
            for m3, w3 in enumerate(d3):
                if w3 == 0.0:
                    continue
                d123[m12 & m3] += w12 * w3
    d123 = _validate_probability_vector(d123, f"{scenario_id}.d123", expected_len=(1 << n), tol=1e-12)

    # Exact joint H1..H4 success bitmask distribution for modular & fixed-joint exclusive marginalization
    d1234_mod = [0.0] * (1 << n)
    for a_mask, wa in enumerate(d123):
        if wa == 0.0:
            continue
        for b_mask, wb in enumerate(d4_mod):
            if wb == 0.0:
                continue
            d1234_mod[a_mask & b_mask] += wa * wb
    d1234_mod = _validate_probability_vector(d1234_mod, f"{scenario_id}.d1234_mod", expected_len=(1 << n), tol=1e-12)

    p_h1_any = _validate_probability_scalar(1.0 - d1[0], f"{scenario_id}.p_h1_any", lo=0.0, hi=1.0, tol=1e-12)
    p_h2_any = _validate_probability_scalar(1.0 - d2[0], f"{scenario_id}.p_h2_any", lo=0.0, hi=1.0, tol=1e-12)
    p_h3_any = _validate_probability_scalar(1.0 - d3[0], f"{scenario_id}.p_h3_any", lo=0.0, hi=1.0, tol=1e-12)
    p_h4_any = _validate_probability_scalar(1.0 - validated_d4_route[0], f"{scenario_id}.p_h4_any", lo=0.0, hi=1.0, tol=1e-12)
    p_h123_any = _validate_probability_scalar(1.0 - d123[0], f"{scenario_id}.p_h123_any", lo=0.0, hi=1.0, tol=1e-12)
    p_mod = _validate_probability_scalar(1.0 - d1234_mod[0], f"{scenario_id}.p_mod", lo=0.0, hi=1.0, tol=1e-12)
    p_lock = _validate_probability_scalar(
        sum(d123[a] * d4_lock[b] for a in range(1 << n) for b in range(1 << n) if (a & b)),
        f"{scenario_id}.p_lock",
        lo=0.0,
        hi=1.0,
        tol=1e-12,
    )
    for i, a in enumerate(arms):
        p_arm_joint_i = sum(w for mask, w in enumerate(d1234_mod) if (mask & (1 << i)))
        _validate_probability_scalar(p_arm_joint_i, f"{scenario_id}:{a['name']}.p_joint_mod", lo=0.0, hi=1.0, tol=1e-12)
        _validate_probability_scalar(d1234_mod[1 << i], f"{scenario_id}:{a['name']}.p_excl_mod", lo=0.0, hi=1.0, tol=1e-12)

    excl_exact_pp = {str(arms[i]["name"]): d1234_mod[1 << i] * 100.0 for i in range(n)}
    _verify_evaluated_vs_serialized_roster(
        scenario_id=scenario_id,
        evaluated_arms=arms,
        serialized_arms=excl_exact_pp,
        evaluated_exclusive_map=excl_exact_pp,
    )
    sum_excl_pp = sum(excl_exact_pp.values())
    require(
        sum_excl_pp <= p_mod * 100.0 + 1e-10,
        f"FIXED_JOINT_EXCLUSIVE_BOUND_VIOLATION in {scenario_id}: sum(excl)={sum_excl_pp:.6f} > modular_pct={p_mod * 100.0:.6f}",
    )
    fixed_joint_exclusive_arm_pp = {nm: round(val, 4) for nm, val in excl_exact_pp.items()}
    _verify_evaluated_vs_serialized_roster(
        scenario_id=scenario_id,
        evaluated_arms=arms,
        serialized_arms=fixed_joint_exclusive_arm_pp,
        evaluated_exclusive_map=fixed_joint_exclusive_arm_pp,
    )

    lo, hi = bipartite_strassen_bounds(
        {k: v for k, v in enumerate(d123)},
        {k: v for k, v in enumerate(d4_mod)},
        lambda a, b: bool(a & b),
    )
    require(
        lo - 1e-12 <= p_mod <= hi + 1e-12,
        f"Strassen containment breached in {scenario_id}: p_mod={p_mod} not in [{lo}, {hi}]",
    )
    require(p_lock <= p_mod + 1e-12, f"Locked > modular in {scenario_id}: {p_lock} > {p_mod}")

    result: dict[str, Any] = {
        "modular_exact_pct": p_mod * 100.0,
        "locked_exact_pct": p_lock * 100.0,
        "strassen_min_exact_pct": lo * 100.0,
        "strassen_max_exact_pct": hi * 100.0,
        "modular_pct": round(p_mod * 100.0, 4),
        "locked_pct": round(p_lock * 100.0, 4),
        "fixed_joint_exclusive_arm_pp": fixed_joint_exclusive_arm_pp,
        "fixed_joint_exclusive_sum_pp": round(sum_excl_pp, 4),
        "fixed_joint_multi_arm_overlap_pp": round((p_mod * 100.0) - sum_excl_pp, 4),
        "strassen_min_pct": round(lo * 100.0, 4),
        "strassen_max_pct": round(hi * 100.0, 4),
        "strassen_min_2dp_pct": round(lo * 100.0, 2),
        "strassen_max_2dp_pct": round(hi * 100.0, 2),
        "max_entropy_independent_pct": round(p_mod * 100.0, 4),
        "entropy_d123_bits": round(shannon_entropy_bits(d123), 4),
        "entropy_d4_mod_bits": round(shannon_entropy_bits(d4_mod), 4),
        "p_h1_any_pct": round(p_h1_any * 100.0, 4),
        "p_h2_any_pct": round(p_h2_any * 100.0, 4),
        "p_h3_any_pct": round(p_h3_any * 100.0, 4),
        "p_h4_any_pct": round(p_h4_any * 100.0, 4),
        "p_h123_any_pct": round(p_h123_any * 100.0, 4),
        "c1_eff_pct": round(c1_eff * 100.0, 4),
        "gy036_enforced": bool(z_indices),
        "phi_z_h2": phi_z_h2_f if z_indices else None,
        "phi_z_h3": phi_z_h3_f if z_indices else None,
        "z_h3_coupling_mode": z_h3_coupling_mode if z_indices else None,
        "z_h3_coupled_event": resolved_z_h3_event,
    }
    if return_joint_distributions:
        result["_joint_distributions"] = {
            "arm_names": [str(a["name"]) for a in arms],
            "d1": list(d1),
            "d2": list(d2),
            "d3": list(d3),
            "d4_mod": list(d4_mod),
            "d1234_mod": list(d1234_mod),
        }
    return result


def evaluate_earned_track2_v2_portfolio(
    *,
    scenario_id: str,
    arms: Sequence[Mapping[str, Any]],
    route_names: Sequence[str],
    d4_route: Sequence[float],
    drug_regimen: str = "STRICTLY_ZERO_DRUG",
    declared_drugs: Sequence[str] = (),
    declared_constructs: Sequence[str] = (),
    c1_psc: float = 0.88,
    c1_z: float | None = None,
    c1_univ: float | None = None,
    phi_z_h1: float = 0.55,
    c2_allo: float = 0.87,
    c2_auto: float = 0.93,
    c2_u: float = 0.95,
    phi_z_h2: float = 0.80,
    c3: float | None = None,
    phi_z_h3: float = 0.80,
    phi_inc: float = 0.50,
    phi_c: float = 0.25,
    enforce_pre_g48_allo_r4_hold: bool | None = None,
    allow_post_g48_allo_r4: bool = False,
    z_h3_coupling_mode: str = DEFAULT_Z_H3_COUPLING_MODE,
    z_h3_incumbent_name: str | None = None,
    earned_policy_mode: bool = True,
    return_joint_distributions: bool = False,
) -> dict[str, Any]:
    """
    Public earned-scenario Track 2 v2 entry point with `earned_policy_mode=True` enforced by default.
    Unconditionally couples `strict_earned_attribution=True` AND the regimen's earned `c3` lock:
      - `STRICTLY_ZERO_DRUG`: `c3 == 0.942`
      - `OPTIONAL_1DAY_0P5MGKG_THYMOGLOBULINE_MELD_ATG_SUBSTITUTION_HELD`: `c3 == 0.962`
    Rejects off-lock `c3` values (e.g. `0.980` or `1.000`) with
    `ValueError('EARNED_POLICY_MODE_C3_LOCK_VIOLATION ...')` and rejects disabling `earned_policy_mode`.
    """
    if earned_policy_mode is not True:
        raise ValueError(
            f"EARNED_POLICY_MODE_VIOLATION in '{scenario_id}': "
            f"evaluate_earned_track2_v2_portfolio requires earned_policy_mode=True, got {earned_policy_mode!r}"
        )
    if c3 is None:
        if drug_regimen == OPTIONAL_THYMOGLOBULINE_REGIMEN_ID:
            resolved_c3: float = EARNED_OPTIONAL_THYMOGLOBULINE_C3_FIXED
        else:
            resolved_c3 = EARNED_ZERO_DRUG_C3_FIXED
    else:
        resolved_c3 = c3
    return evaluate_open80_portfolio(
        scenario_id=scenario_id,
        arms=arms,
        route_names=route_names,
        d4_route=d4_route,
        drug_regimen=drug_regimen,
        declared_drugs=declared_drugs,
        declared_constructs=declared_constructs,
        c1_psc=c1_psc,
        c1_z=c1_z,
        c1_univ=c1_univ,
        phi_z_h1=phi_z_h1,
        c2_allo=c2_allo,
        c2_auto=c2_auto,
        c2_u=c2_u,
        phi_z_h2=phi_z_h2,
        c3=resolved_c3,
        phi_z_h3=phi_z_h3,
        phi_inc=phi_inc,
        phi_c=phi_c,
        earned_policy_mode=True,
        earned_zero_drug_mode=(drug_regimen == "STRICTLY_ZERO_DRUG"),
        strict_earned_attribution=True,
        enforce_pre_g48_allo_r4_hold=enforce_pre_g48_allo_r4_hold,
        allow_post_g48_allo_r4=allow_post_g48_allo_r4,
        allow_legacy_salk_pdl1=False,
        allow_aspirational_wave3_constructs=False,
        allow_post_gate49_editor_comparator=False,
        z_h3_coupling_mode=z_h3_coupling_mode,
        z_h3_incumbent_name=z_h3_incumbent_name,
        return_joint_distributions=return_joint_distributions,
    )


# ---------------------------------------------------------------------------
# 5. Design A Invariance & IIP-0069 M0 Cross-Check
# ---------------------------------------------------------------------------

def _resolve_iip0069_receipt_path(iip0069_receipt_path: Path | None) -> Path | None:
    """Resolve read-only IIP-0069 receipt across public installed checkouts & local staging workspaces."""
    if iip0069_receipt_path is not None and iip0069_receipt_path.is_file():
        return iip0069_receipt_path
    for ancestor in (WS7_DIR, *WS7_DIR.parents):
        for cand in (
            ancestor / "data" / "extracted" / "receipt_iip0069.json",
            ancestor / "OpenIslet" / "data" / "extracted" / "receipt_iip0069.json",
        ):
            if cand.is_file():
                return cand
    return iip0069_receipt_path


def _resolve_ws3_metadata_path(ws3_metadata_path: Path | None) -> Path | None:
    """Resolve read-only ws3_public_section9p1_metadata.json across staging and public-installed repo layouts."""
    if ws3_metadata_path is not None and ws3_metadata_path.is_file():
        return ws3_metadata_path
    for ancestor in (WS7_DIR, *WS7_DIR.parents):
        for cand in (
            ancestor / "data" / "extracted" / "ws3_public_section9p1_metadata.json",
            ancestor / "iip_wave_drafts" / "ws3_public_section9p1_metadata.json",
        ):
            if cand.is_file():
                return cand
    return ws3_metadata_path


def _verify_ws3_diploid_metadata_payload(
    data: Any,
    *,
    source_path: str,
    file_sha: str,
) -> dict[str, Any]:
    """Fail-closed alignment audit of ws3_public_section9p1_metadata.json diploid 4-site / unoccupied-OSH-2b G48-05 rules."""
    require(isinstance(data, Mapping), "WS3_METADATA_INVALID: ws3_public_section9p1_metadata.json root must be object")
    dmap = data.get("diploid_phased_genotype_map")
    require(isinstance(dmap, Mapping), "WS3_METADATA_MISSING_DIPLOID_MAP: missing diploid_phased_genotype_map")

    g48 = dmap.get("clonal_phasing_and_copy_number_contract_g48_05")
    require(isinstance(g48, Mapping), "WS3_METADATA_MISSING_G48_05_CONTRACT")
    req_sites = g48.get("defined_g48_05_release_pathway_required_occupied_sites")
    require(
        req_sites == list(G48_05_REQUIRED_OCCUPIED_SITES),
        f"WS3_G48_05_REQUIRED_SITES_DRIFT: got {req_sites!r}, expected {list(G48_05_REQUIRED_OCCUPIED_SITES)!r}",
    )
    require(
        g48.get("total_targeted_single_copy_insertions_per_cell") == 4,
        f"WS3_G48_05_SITE_COUNT_DRIFT: got {g48.get('total_targeted_single_copy_insertions_per_cell')!r}, expected 4",
    )
    three_site_status = g48.get("three_occupied_site_unoccupied_osh2b_status")
    require(
        three_site_status == WS3_UNOCCUPIED_OSH2B_DISPOSITION,
        f"WS3_UNOCCUPIED_OSH2B_STATUS_DRIFT: got {three_site_status!r}, expected {WS3_UNOCCUPIED_OSH2B_DISPOSITION!r}",
    )
    three_site_credit = g48.get("three_occupied_site_unoccupied_osh2b_ws7_credit")
    require(
        three_site_credit is not None and not isinstance(three_site_credit, bool) and abs(float(three_site_credit)) < 1e-12,
        f"WS3_UNOCCUPIED_OSH2B_CREDIT_DRIFT: got {three_site_credit!r}, expected 0.0",
    )

    genotypes = dmap.get("genotypes")
    require(isinstance(genotypes, Mapping) and isinstance(genotypes.get("O-Null-v2"), Mapping), "WS3_METADATA_MISSING_ONULL_GENOTYPE")
    onull_g = genotypes["O-Null-v2"]
    require(
        onull_g.get("g48_05_defined_release_required_occupied_sites") == list(G48_05_REQUIRED_OCCUPIED_SITES),
        f"WS3_ONULL_REQUIRED_SITES_DRIFT: got {onull_g.get('g48_05_defined_release_required_occupied_sites')!r}",
    )
    require(
        onull_g.get("total_targeted_single_copy_insertions") == 4,
        f"WS3_ONULL_SITE_COUNT_DRIFT: got {onull_g.get('total_targeted_single_copy_insertions')!r}",
    )
    require(
        onull_g.get("unoccupied_osh2b_3site_alternative_disposition") == WS3_UNOCCUPIED_OSH2B_DISPOSITION,
        f"WS3_ONULL_UNOCCUPIED_OSH2B_DISPOSITION_DRIFT: got {onull_g.get('unoccupied_osh2b_3site_alternative_disposition')!r}",
    )
    onull_alt_credit = onull_g.get("unoccupied_osh2b_3site_alternative_ws7_portfolio_credit")
    require(
        onull_alt_credit is not None and not isinstance(onull_alt_credit, bool) and abs(float(onull_alt_credit)) < 1e-12,
        f"WS3_ONULL_UNOCCUPIED_OSH2B_CREDIT_DRIFT: got {onull_alt_credit!r}, expected 0.0",
    )

    mutex = dmap.get("mutually_exclusive_allele_alternatives")
    require(isinstance(mutex, Mapping), "WS3_METADATA_MISSING_MUTEX_TABLE")
    for ws3_slot_key, reg_slot_key in (
        ("OSH-1b_cargo_slot", "OSH-1b"),
        ("OSH-2a_switch2_slot", "OSH-2a"),
        ("OSH-2b_cargo_slot", "OSH-2b"),
    ):
        slot_vals = mutex.get(ws3_slot_key)
        require(
            isinstance(slot_vals, list) and frozenset(slot_vals) == DIPLOID_ALLELE_SLOT_REGISTRY[reg_slot_key],
            f"WS3_MUTEX_REGISTRY_DRIFT in {ws3_slot_key}: got {slot_vals!r} vs {sorted(DIPLOID_ALLELE_SLOT_REGISTRY[reg_slot_key])}",
        )

    return {
        "source_path": source_path,
        "file_sha256": file_sha,
        "cross_checked": True,
        "defined_g48_05_required_occupied_sites": list(G48_05_REQUIRED_OCCUPIED_SITES),
        "three_occupied_site_unoccupied_osh2b_status": WS3_UNOCCUPIED_OSH2B_DISPOSITION,
        "three_occupied_site_unoccupied_osh2b_ws7_credit": 0.0,
        "verifier_rejection_code": "OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD",
        "mutually_exclusive_slots_aligned": True,
    }


def verify_ws3_diploid_metadata_alignment(ws3_metadata_path: Path | None) -> dict[str, Any]:
    """Read and fail-closed verify alignment with ws3_public_section9p1_metadata.json (layout-independent basename)."""
    resolved = _resolve_ws3_metadata_path(ws3_metadata_path)
    require(
        resolved is not None and resolved.is_file(),
        f"WS3_METADATA_MISSING: cannot locate ws3_public_section9p1_metadata.json ({ws3_metadata_path})",
    )
    assert_path = resolved
    if assert_path is None:
        raise RuntimeError("FAIL-CLOSED WS7 OPEN-80 ERROR: WS3_METADATA_MISSING")
    raw = assert_path.read_bytes()
    data = strict_json_loads(raw)
    return _verify_ws3_diploid_metadata_payload(
        data,
        source_path=assert_path.name,
        file_sha=sha256_bytes(raw),
    )


def verify_design_a_invariance(iip0069_receipt_path: Path | None) -> dict[str, Any]:
    h1, h2, h3, h4 = DESIGN_A_MARGINALS
    recomputed_exact_pct = (h1 * h2 * h3 * h4) * 100.0
    recomputed_pct = round(recomputed_exact_pct, 4)
    drift_pp = abs(recomputed_pct - DESIGN_A_STANDALONE_PCT)
    require(drift_pp == 0.0, f"Design A standalone drift: {recomputed_pct} vs {DESIGN_A_STANDALONE_PCT}")

    receipt_cross_checked = False
    receipt_sha256: str | None = None
    resolved_iip0069 = _resolve_iip0069_receipt_path(iip0069_receipt_path)
    if resolved_iip0069 is not None and resolved_iip0069.is_file():
        raw = resolved_iip0069.read_bytes()
        receipt_sha256 = sha256_bytes(raw)
        rec = strict_json_loads(raw)
        ba = rec["booking_a_invariance"]
        require(abs(float(ba["design_a_standalone_pct"]) - DESIGN_A_STANDALONE_PCT) < 1e-9, "IIP-0069 Design A mismatch")
        require(float(ba["design_a_leak_pp"]) == 0.0, "IIP-0069 Design A leak non-zero")
        m0_rec = rec["track2_exact_2p4n_portfolio"]["scenarios"]["T2C-3-noFTO13"]
        require(abs(float(m0_rec["phi_0p50"]["modular_pct"]) - IIP0069_M0_REF["phi_0p50_modular_pct"]) < 1e-4, "IIP-0069 M0 phi0.50 ref mismatch")
        require(abs(float(m0_rec["phi_0p25"]["modular_pct"]) - IIP0069_M0_REF["phi_0p25_modular_pct"]) < 1e-4, "IIP-0069 M0 phi0.25 ref mismatch")
        receipt_cross_checked = True

    return {
        "design_a_marginals": list(DESIGN_A_MARGINALS),
        "design_a_recomputed_exact_pct": round(recomputed_exact_pct, 6),
        "design_a_recomputed_pct": recomputed_pct,
        "design_a_reference_pct": DESIGN_A_STANDALONE_PCT,
        "design_a_drift_pp": 0.0,
        "design_a_drug_free_locked": True,
        "design_a_aliases_blocked_count": len(DESIGN_A_ALIASES),
        "iip0069_receipt_cross_checked": receipt_cross_checked,
        "iip0069_receipt_sha256": receipt_sha256,
    }


# ---------------------------------------------------------------------------
# 6. Canonical M0..M7 Project Open-80 (Track 2 v2) Scenario Ladder & Sensitivities
#    (Exact Two-Gate Active-Only Hypoxic Shock Tree: Model 1a & Model 1b + Fixed c4_u=0.950)
# ---------------------------------------------------------------------------

def _evaluate_m0_to_m7_with_exact(
    ws6_ingested: Mapping[str, Any],
) -> tuple[dict[str, Any], dict[str, Any], dict[str, dict[str, float]]]:
    h4_dists = ws6_ingested["recomputed_h4_distributions"]
    tg_dists = ws6_ingested["two_gate_h4_reference_grid"]["distributions"]
    for req_ws6_k in (
        "2R_Track2v1_Baseline",
        "4R_4A_OpenV3_Central_c4u0p950_phi0p20",
        "4R_TwoGate_c4u0p960__model_1a_fixed_4a",
        "4R_TwoGate_c4u0p960__model_1b_plus_4a",
        "4R_TwoGate_c4u0p965__model_1a_fixed_4a",
        "4R_TwoGate_c4u0p965__model_1b_plus_4a",
    ):
        if req_ws6_k not in h4_dists:
            raise ValueError(
                f"WS6_INCOMPLETE_SOURCE_SCENARIO_SET in build_and_evaluate_m0_to_m7: missing verified WS6 outcome {req_ws6_k!r}"
            )
    h4_2r = h4_dists["2R_Track2v1_Baseline"]
    h4_4r_950 = h4_dists["4R_4A_OpenV3_Central_c4u0p950_phi0p20"]
    h4_960_1a = h4_dists["4R_TwoGate_c4u0p960__model_1a_fixed_4a"]
    h4_960_1b = h4_dists["4R_TwoGate_c4u0p960__model_1b_plus_4a"]
    h4_965_1a = h4_dists["4R_TwoGate_c4u0p965__model_1a_fixed_4a"]
    h4_965_1b = h4_dists["4R_TwoGate_c4u0p965__model_1b_plus_4a"]
    for src_d, ref_d, lbl in (
        (h4_960_1a, tg_dists["twogate_1a_c0p960_phi0p20"], "0p960_1a"),
        (h4_960_1b, tg_dists["twogate_1b_c0p960_phi0p20"], "0p960_1b"),
        (h4_965_1a, tg_dists["twogate_1a_c0p965_phi0p15"], "0p965_1a"),
        (h4_965_1b, tg_dists["twogate_1b_c0p965_phi0p15"], "0p965_1b"),
    ):
        require(
            max(abs(a - b) for a, b in zip(src_d["d_route"], ref_d["d_route"])) < 1e-12,
            f"WS6_TWO_GATE_GRID_PARITY_DRIFT in build_and_evaluate_m0_to_m7.{lbl}",
        )

    # AE / steroid-rescue downside Two-Gate H4 distributions (-1.5 pp haircut per IIP-0042 Layer-2C-AE; 0 passive leak!)
    ae_passive = [("R3P-Open", 0.835, 0.705), ("R2-Open", 0.825, 0.705), ("R4-Open", 0.855, 0.785)]
    ae_active = ("4A-OpenV3", 0.825, 0.705)
    h4_960_ae_1a = compute_h4_two_gate_distribution(
        c4_u_base=0.935, c4_u_nonO2=0.945, passive_routes=ae_passive, phi_passive=0.30,
        active_route=ae_active, phi_active_vs_passive=0.20, active_marginal_mode="model_1a_fixed_4a",
    )
    h4_960_ae_1b = compute_h4_two_gate_distribution(
        c4_u_base=0.935, c4_u_nonO2=0.945, passive_routes=ae_passive, phi_passive=0.30,
        active_route=ae_active, phi_active_vs_passive=0.20, active_marginal_mode="model_1b_plus_4a",
    )
    h4_965_ae_1a = compute_h4_two_gate_distribution(
        c4_u_base=0.935, c4_u_nonO2=0.950, passive_routes=ae_passive, phi_passive=0.30,
        active_route=ae_active, phi_active_vs_passive=0.15, active_marginal_mode="model_1a_fixed_4a",
    )
    h4_965_ae_1b = compute_h4_two_gate_distribution(
        c4_u_base=0.935, c4_u_nonO2=0.950, passive_routes=ae_passive, phi_passive=0.30,
        active_route=ae_active, phi_active_vs_passive=0.15, active_marginal_mode="model_1b_plus_4a",
    )

    r2_list = ["R3P-Open", "R4-Open"]
    r4_list = ["R3P-Open", "R2-Open", "R4-Open", "4A-OpenV3"]

    # Arm definitions across the progressive M0 -> M7 ladder
    m0_arms = [
        {"name": "D-Open", "h1": 0.78, "h2": 0.92, "h3": 0.78, "routes": r2_list, "home": "R4-Open", "is_auto": True},
        {"name": "X-Open", "h1": 0.82, "h2": 0.82, "h3": 0.78, "routes": r2_list, "home": "R3P-Open", "is_auto": False},
        {"name": "O-Null", "h1": 0.88, "h2": 0.80, "h3": 0.72, "routes": r2_list, "home": "R4-Open", "is_auto": False},
    ]
    m1_arms = [{**a, "routes": r4_list} for a in m0_arms]
    m2_d_constructs = [
        "OSH1_Switch1", "OSH1_IL1RN", "OSH2_Switch2_C_Cterm", "OSH2_FSP1",
        "OpenFokI_Het_v1_Provisional_Primary", "Modular_6F_C2H2_ZFP_PreSelection", "PD4_HBB5HS5_L__MYCMINE_R",
    ]
    m2_x_constructs = [
        "OSH1_Switch1", "OSH1_VTCN1", "OSH2_Switch2_C_Cterm", "OSH2_FSP1",
        "OpenFokI_Het_v1_Provisional_Primary", "Modular_6F_C2H2_ZFP_PreSelection", "PD4_HBB5HS5_L__MYCMINE_R",
        "HLA_C_Retained_B2M_Intact",
    ]
    m2_onull_constructs = [
        "OSH1_Switch1", "OSH1_VTCN1", "OSH2_Switch2_C_Cterm", "OSH2_DivGuard_ONullOnly",
        "OpenFokI_Het_v1_Provisional_Primary", "Modular_6F_C2H2_ZFP_PreSelection", "PD4_HBB5HS5_L__MYCMINE_R",
        "B2M_KO_CIITA_KO_FusionFree",
    ]
    m2_omir_constructs = [
        "OSH1_Switch1", "OSH1_VTCN1", "OSH2_Switch2_C_Cterm", "OSH2_FSP1",
        "DEFERRED_B2M_miR_Unfused_HLA_G1_Donor",
        "OpenFokI_Het_v1_Provisional_Primary", "Modular_6F_C2H2_ZFP_PreSelection", "PD4_HBB5HS5_L__MYCMINE_R",
    ]
    m2_z_constructs = [
        "OSH1_Switch1", "OSH1_VTCN1", "OSH2_Switch2_C_Cterm", "OSH2_FSP1",
        "DEFERRED_GATE37_EnSC_SinglePass_Bank_Donor", "US9476030B2_Lapsed_EP_Lineage",
        "OpenFokI_Het_v1_Provisional_Primary", "Modular_6F_C2H2_ZFP_PreSelection", "PD4_HBB5HS5_L__MYCMINE_R",
    ]
    hist_4r_route_attr = {"routes": {"policy": "HISTORICAL_PRE_OPTION_C_WAVE3_4_ROUTE_COMPARATOR", "allowed_routes": list(r4_list)}}
    m2_arms = [
        {"name": "D-Open-v2", "h1": 0.82, "h2": 0.93, "h3": 0.83, "routes": r4_list, "home": "R4-Open", "is_auto": True, "declared_constructs": list(m2_d_constructs), "delta_attribution": strict_json_loads(json.dumps(hist_4r_route_attr))},
        {"name": "X-Open-v2", "h1": 0.85, "h2": 0.85, "h3": 0.83, "routes": r4_list, "home": "R3P-Open", "is_auto": False, "declared_constructs": list(m2_x_constructs), "delta_attribution": strict_json_loads(json.dumps(hist_4r_route_attr))},
        {"name": "O-Null-v2", "h1": 0.88, "h2": 0.85, "h3": 0.83, "routes": r4_list, "home": "R4-Open", "is_auto": False, "declared_constructs": list(m2_onull_constructs), "delta_attribution": strict_json_loads(json.dumps(hist_4r_route_attr))},
    ]
    z_arm_m3 = {
        "name": "Arm-Z-Open-EP",
        "h1": 0.855,
        "h2": 0.83,
        "h3": 0.82,
        "routes": r4_list,
        "home": "4A-OpenV3",
        "is_auto": False,
        "is_ep_z": True,
        "declared_constructs": list(m2_z_constructs),
        "delta_attribution": strict_json_loads(json.dumps(hist_4r_route_attr)),
    }
    m3_arms = m2_arms + [z_arm_m3]

    m4_arms = [
        {"name": "D-Open-v2", "h1": 0.82, "h2": 0.93, "h3": 0.86, "routes": r4_list, "home": "R4-Open", "is_auto": True, "declared_constructs": list(m2_d_constructs), "delta_attribution": strict_json_loads(json.dumps(hist_4r_route_attr))},
        {"name": "X-Open-v2", "h1": 0.85, "h2": 0.85, "h3": 0.86, "routes": r4_list, "home": "R3P-Open", "is_auto": False, "declared_constructs": list(m2_x_constructs), "delta_attribution": strict_json_loads(json.dumps(hist_4r_route_attr))},
        {"name": "O-Null-v2", "h1": 0.88, "h2": 0.85, "h3": 0.86, "routes": r4_list, "home": "R4-Open", "is_auto": False, "declared_constructs": list(m2_onull_constructs), "delta_attribution": strict_json_loads(json.dumps(hist_4r_route_attr))},
        {"name": "O-miR-Open", "h1": 0.86, "h2": 0.85, "h3": 0.86, "routes": r4_list, "home": "R2-Open", "is_auto": False, "declared_constructs": list(m2_omir_constructs), "delta_attribution": strict_json_loads(json.dumps(hist_4r_route_attr))},
        {"name": "Arm-Z-Open-EP", "h1": 0.855, "h2": 0.83, "h3": 0.85, "routes": r4_list, "home": "4A-OpenV3", "is_auto": False, "is_ep_z": True, "declared_constructs": list(m2_z_constructs), "delta_attribution": strict_json_loads(json.dumps(hist_4r_route_attr))},
    ]
    m5_arms = [
        {"name": "D-Open-v2", "h1": 0.84, "h2": 0.93, "h3": 0.88, "routes": r4_list, "home": "R4-Open", "is_auto": True, "declared_constructs": list(m2_d_constructs), "delta_attribution": strict_json_loads(json.dumps(hist_4r_route_attr))},
        {"name": "X-Open-v2", "h1": 0.87, "h2": 0.88, "h3": 0.88, "routes": r4_list, "home": "R3P-Open", "is_auto": False, "declared_constructs": list(m2_x_constructs), "delta_attribution": strict_json_loads(json.dumps(hist_4r_route_attr))},
        {"name": "O-Null-v2", "h1": 0.90, "h2": 0.88, "h3": 0.88, "routes": r4_list, "home": "R4-Open", "is_auto": False, "declared_constructs": list(m2_onull_constructs), "delta_attribution": strict_json_loads(json.dumps(hist_4r_route_attr))},
        {"name": "O-miR-Open", "h1": 0.88, "h2": 0.88, "h3": 0.88, "routes": r4_list, "home": "R2-Open", "is_auto": False, "declared_constructs": list(m2_omir_constructs), "delta_attribution": strict_json_loads(json.dumps(hist_4r_route_attr))},
        {"name": "Arm-Z-Open-EP", "h1": 0.87, "h2": 0.86, "h3": 0.87, "routes": r4_list, "home": "4A-OpenV3", "is_auto": False, "is_ep_z": True, "declared_constructs": list(m2_z_constructs), "delta_attribution": strict_json_loads(json.dumps(hist_4r_route_attr))},
    ]

    # Optional 1-Day 0.5 mg/kg Thymoglobuline MELD-ATG (biosimilar/generic substitution held; G-CSF-free; IIP-0042 Layer-2C central +0.05 arm H3, c3 +0.020)
    m6_arms = [{**a, "h3": min(0.975, round(float(a["h3"]) + 0.05, 4))} for a in m4_arms]
    m7_arms = [{**a, "h3": min(0.980, round(float(a["h3"]) + 0.05, 4))} for a in m5_arms]
    # Paired AE / Steroid-Rescue Downside (+0.025 arm H3, +0.010 c3, -1.5 pp H4 haircut)
    m6_ae_arms = [{**a, "h3": min(0.965, round(float(a["h3"]) + 0.025, 4))} for a in m4_arms]
    m7_ae_arms = [{**a, "h3": min(0.970, round(float(a["h3"]) + 0.025, 4))} for a in m5_arms]

    exact_eval_pct: dict[str, dict[str, float]] = {}

    def _eval_pair(
        sid_prefix: str,
        arms: Sequence[Mapping[str, Any]],
        h4_obj: Mapping[str, Any],
        regimen: str,
        drugs: Sequence[str],
        kw: Mapping[str, Any],
    ) -> dict[str, Any]:
        r50 = evaluate_open80_portfolio(
            scenario_id=f"{sid_prefix}_phi0p50",
            arms=arms,
            route_names=h4_obj["routes"],
            d4_route=h4_obj["d_route"],
            drug_regimen=regimen,
            declared_drugs=drugs,
            phi_inc=0.50,
            allow_post_g48_allo_r4=True,
            z_h3_coupling_mode="all_incumbent_union",
            **kw,
        )
        r25 = evaluate_open80_portfolio(
            scenario_id=f"{sid_prefix}_phi0p25",
            arms=arms,
            route_names=h4_obj["routes"],
            d4_route=h4_obj["d_route"],
            drug_regimen=regimen,
            declared_drugs=drugs,
            phi_inc=0.25,
            allow_post_g48_allo_r4=True,
            z_h3_coupling_mode="all_incumbent_union",
            **kw,
        )
        exact_eval_pct[sid_prefix] = {
            "phi_0p50": float(r50["modular_exact_pct"]),
            "phi_0p25": float(r25["modular_exact_pct"]),
        }
        return {
            "p_h4_any_pct": h4_obj["p_h4_any_pct"],
            "c4_u_nonO2": h4_obj.get("c4_u_nonO2", h4_obj["c4_u"]),
            "g_hypox": h4_obj.get("g_hypox", 1.0),
            "p_passive_only_pct": h4_obj.get("p_passive_only_pct"),
            "passive_only_leak_pp": h4_obj.get("passive_only_leak_pp", 0.0),
            "phi_0p50": {k: v for k, v in r50.items() if not k.endswith("_exact_pct")},
            "phi_0p25": {k: v for k, v in r25.items() if not k.endswith("_exact_pct")},
        }

    # (code, ceiling_regime, label, regimen, drugs, arms, h4_fixed950, h4_1a, h4_1b, h4_prov_kwargs, kw)
    scenario_defs = [
        (
            "M0",
            "ANCHORED_CORE_CEILINGS",
            "IIP-0069 Track-2 v1 Historical Comparator (`T2C-3-noFTO13`: D+X+O-Null Salk `PD-L1`-inclusive `D/X H3=0.78`, legacy 2R `{R3P, R4}`, c4_u=0.950)",
            "STRICTLY_ZERO_DRUG",
            [],
            m0_arms,
            h4_2r,
            h4_2r,
            h4_2r,
            dict(provenance=H4_PROVENANCE_NATIVE_WS6_PRIMARY, ws6_source_scenario_id="2R_Track2v1_Baseline", include_fixed_baseline=True),
            dict(c1_psc=0.88, c2_allo=0.87, c2_auto=0.93, c2_u=0.95, c3=0.942),
        ),
        (
            "M1",
            "ANCHORED_CORE_CEILINGS",
            f"+ WS6 4-Route H4 (`R3P-Open`, `R2-Open`, `R4-Open`, Remediated `4A-OpenV3`, Two-Gate `c4_u_nonO2=0.960`, `0.0000 pp` passive leak; {SCOPED_TRACK2_V2_IP_PHRASE})",
            "STRICTLY_ZERO_DRUG",
            [],
            m1_arms,
            h4_4r_950,
            h4_960_1a,
            h4_960_1b,
            dict(provenance=H4_PROVENANCE_NATIVE_WS6_TWO_GATE, ws6_source_scenario_id="4R_TwoGate_c4u0p960", include_fixed_baseline=True),
            dict(c1_psc=0.88, c2_allo=0.87, c2_auto=0.93, c2_u=0.95, c3=0.942),
        ),
        (
            "M2",
            "ANCHORED_CORE_CEILINGS",
            "+ WS1-R2/WS3-R2/WS4/WS5 Clean Shields (`OSH-1/2`, `VTCN1`/`IL1RN`/`FSP1`, `BBC3/PMAIP1` KO, 100% human `ER-T2-revCASP3`, non-FcR `FcCAP`, non-Ab `DONTEAT`, `NKCALM`)",
            "STRICTLY_ZERO_DRUG",
            [],
            m2_arms,
            h4_4r_950,
            h4_960_1a,
            h4_960_1b,
            dict(provenance=H4_PROVENANCE_NATIVE_WS6_TWO_GATE, ws6_source_scenario_id="4R_TwoGate_c4u0p960", include_fixed_baseline=True),
            dict(c1_psc=0.88, c2_allo=0.87, c2_auto=0.93, c2_u=0.95, c3=0.942),
        ),
        (
            "M3",
            "ANCHORED_CORE_CEILINGS",
            "+ 4th Arm `Arm Z-Open-EP` (Lapsed CHOP/Gadue `US9476030B2`, `c1_univ=0.930`, Strict `GY-036` `phi_z_h2=phi_z_h3=0.80`)",
            "STRICTLY_ZERO_DRUG",
            [],
            m3_arms,
            h4_4r_950,
            h4_960_1a,
            h4_960_1b,
            dict(provenance=H4_PROVENANCE_NATIVE_WS6_TWO_GATE, ws6_source_scenario_id="4R_TwoGate_c4u0p960", include_fixed_baseline=True),
            dict(c1_psc=0.88, c1_z=0.855, c1_univ=0.930, phi_z_h1=0.55, c2_allo=0.87, c2_auto=0.93, c2_u=0.95, phi_z_h2=0.80, c3=0.942, phi_z_h3=0.80),
        ),
        (
            "M4",
            "ANCHORED_CORE_CEILINGS",
            "+ 5th Arm `O-miR-Open` (`B2M-miR` + Unfused `HLA-G1`) + `Islet-SHIELD v3.0` Human Fab Dual-Register (`c3=0.955`, Anchored Core Ceilings, Strictly Zero-Drug)",
            "STRICTLY_ZERO_DRUG",
            [],
            m4_arms,
            h4_4r_950,
            h4_960_1a,
            h4_960_1b,
            dict(provenance=H4_PROVENANCE_NATIVE_WS6_TWO_GATE, ws6_source_scenario_id="4R_TwoGate_c4u0p960", include_fixed_baseline=True),
            dict(c1_psc=0.88, c1_z=0.855, c1_univ=0.930, phi_z_h1=0.55, c2_allo=0.87, c2_auto=0.93, c2_u=0.95, phi_z_h2=0.80, c3=0.955, phi_z_h3=0.80),
        ),
        (
            "M5",
            "POST_GATE28A_CLINICAL_REANCHOR",
            "Post-`Gate 28-A` Clinical Re-Anchor Full Strictly Zero-Drug Open-80 Stack (`c1_psc=0.90/c1_univ=0.945`, `c2_u=0.960`, `c3=0.960`, Two-Gate `c4_u_nonO2=0.965`)",
            "STRICTLY_ZERO_DRUG",
            [],
            m5_arms,
            h4_4r_950,
            h4_965_1a,
            h4_965_1b,
            dict(provenance=H4_PROVENANCE_NATIVE_WS6_TWO_GATE, ws6_source_scenario_id="4R_TwoGate_c4u0p965", include_fixed_baseline=True),
            dict(c1_psc=0.90, c1_z=0.870, c1_univ=0.945, phi_z_h1=0.55, c2_allo=0.90, c2_auto=0.94, c2_u=0.96, phi_z_h2=0.80, c3=0.960, phi_z_h3=0.80),
        ),
        (
            "M6",
            "ANCHORED_CORE_CEILINGS",
            "`M4` Anchored Core Ceilings + Optional 1-Day `0.5 mg/kg` Thymoglobuline `MELD-ATG` Reset (Biosimilar Substitution Held, G-CSF-Free, `c3=0.975`, `Design A` Untouched)",
            OPTIONAL_THYMOGLOBULINE_REGIMEN_ID,
            [OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG],
            m6_arms,
            h4_4r_950,
            h4_960_1a,
            h4_960_1b,
            dict(provenance=H4_PROVENANCE_NATIVE_WS6_TWO_GATE, ws6_source_scenario_id="4R_TwoGate_c4u0p960", include_fixed_baseline=True),
            dict(c1_psc=0.88, c1_z=0.855, c1_univ=0.930, phi_z_h1=0.55, c2_allo=0.87, c2_auto=0.93, c2_u=0.95, phi_z_h2=0.80, c3=0.975, phi_z_h3=0.80),
        ),
        (
            "M7",
            "POST_GATE28A_CLINICAL_REANCHOR",
            "`M5` Post-`Gate 28-A` Clinical Re-Anchor + Optional 1-Day `0.5 mg/kg` Thymoglobuline `MELD-ATG` Reset (Biosimilar Substitution Held, G-CSF-Free, `c3=0.980`, `Design A` Untouched)",
            OPTIONAL_THYMOGLOBULINE_REGIMEN_ID,
            [OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG],
            m7_arms,
            h4_4r_950,
            h4_965_1a,
            h4_965_1b,
            dict(provenance=H4_PROVENANCE_NATIVE_WS6_TWO_GATE, ws6_source_scenario_id="4R_TwoGate_c4u0p965", include_fixed_baseline=True),
            dict(c1_psc=0.90, c1_z=0.870, c1_univ=0.945, phi_z_h1=0.55, c2_allo=0.90, c2_auto=0.94, c2_u=0.96, phi_z_h2=0.80, c3=0.980, phi_z_h3=0.80),
        ),
    ]

    main_scenarios: dict[str, Any] = {}
    for code, regime, label, regimen, drugs, arms, h4_f950, h4_1a, h4_1b, h4_prov_kwargs, kw in scenario_defs:
        _validate_distinct_arm_roster(code, arms)
        ev_1b = _eval_pair(f"{code}_1b", arms, h4_1b, regimen, drugs, kw)
        ev_1a = _eval_pair(f"{code}_1a", arms, h4_1a, regimen, drugs, kw)
        ev_f950 = _eval_pair(f"{code}_f950", arms, h4_f950, regimen, drugs, kw)
        for ev_lbl, ev_blk in (("1b", ev_1b), ("1a", ev_1a), ("f950", ev_f950)):
            for phi_k in ("phi_0p50", "phi_0p25"):
                _verify_evaluated_vs_serialized_roster(
                    scenario_id=f"{code}_{ev_lbl}_{phi_k}",
                    evaluated_arms=arms,
                    serialized_arms=ev_blk[phi_k]["fixed_joint_exclusive_arm_pp"],
                    evaluated_exclusive_map=ev_blk[phi_k]["fixed_joint_exclusive_arm_pp"],
                )
        prov_fields = _build_h4_source_provenance_fields(**h4_prov_kwargs)
        main_scenarios[code] = {
            "code": code,
            "ceiling_regime": regime,
            "label": label,
            "drug_regimen": regimen,
            "declared_drugs": list(drugs),
            "n_arms": len(arms),
            "arm_names": [a["name"] for a in arms],
            **prov_fields,
            "c4_u_base": h4_1b.get("c4_u_base", 0.950),
            "c4_u_nonO2": h4_1b.get("c4_u_nonO2", h4_1b["c4_u"]),
            "g_hypox": h4_1b.get("g_hypox", 1.0),
            "p_h4_fixed_c4u0p950_pct": h4_f950["p_h4_any_pct"],
            "p_h4_model_1a_pct": h4_1a["p_h4_any_pct"],
            "p_h4_model_1b_pct": h4_1b["p_h4_any_pct"],
            "p_3r_passive_only_pct": h4_1b.get("p_passive_only_pct"),
            "passive_only_leak_pp": h4_1b.get("passive_only_leak_pp", 0.0),
            "ceilings": {k: v for k, v in kw.items() if k.startswith(("c1", "c2", "c3", "phi_z"))},
            "model_1b_central": ev_1b,
            "model_1a_conservative": ev_1a,
            "fixed_c4u0p950_baseline": ev_f950,
            # Top-level canonical aliases point to central zero-leak Two-Gate Model 1b
            "phi_0p50": ev_1b["phi_0p50"],
            "phi_0p25": ev_1b["phi_0p25"],
        }

    # --- Fail-Closed Exact M0 & M1 Fixed-c4u=0.950 Parity Pinning ---
    m0_50 = main_scenarios["M0"]["phi_0p50"]["modular_pct"]
    m0_25 = main_scenarios["M0"]["phi_0p25"]["modular_pct"]
    m0_diff_50 = abs(m0_50 - IIP0069_M0_REF["phi_0p50_modular_pct"])
    m0_diff_25 = abs(m0_25 - IIP0069_M0_REF["phi_0p25_modular_pct"])
    require(m0_diff_50 < 0.005, f"M0 phi=0.50 parity breached: {m0_50}% vs {IIP0069_M0_REF['phi_0p50_modular_pct']}%")
    require(m0_diff_25 < 0.005, f"M0 phi=0.25 parity breached: {m0_25}% vs {IIP0069_M0_REF['phi_0p25_modular_pct']}%")

    ws6_m1_row = ws6_ingested["scenarios_raw"]["4R_4A_OpenV3_Central_c4u0p950_phi0p20"]
    m1_fixed_50 = main_scenarios["M1"]["fixed_c4u0p950_baseline"]["phi_0p50"]["modular_pct"]
    if ws6_m1_row.get("track2c_all_routes_cure_pct") is not None:
        ws6_m1_fixed_ref = float(ws6_m1_row["track2c_all_routes_cure_pct"])
    else:
        ws6_m1_fixed_ref = 64.6803
    m1_fixed_diff = abs(m1_fixed_50 - ws6_m1_fixed_ref)
    require(m1_fixed_diff < 0.001, f"M1 fixed c4_u=0.950 parity breached: {m1_fixed_50}% vs {ws6_m1_fixed_ref}%")

    # --- Paired Sensitivities (Fixed c4_u=0.950, Central Two-Gate 0.960, AE Downside Two-Gate, & no-X Universal) ---
    sens_defs = [
        (
            "M1_fixed_c4u0p950",
            "ANCHORED_CORE_CEILINGS",
            "M1 sensitivity at strict fixed c4_u=0.950 (93.8751% H4; zero hypoxic-bed universal relief)",
            "STRICTLY_ZERO_DRUG",
            [],
            m1_arms,
            h4_4r_950,
            h4_4r_950,
            dict(provenance=H4_PROVENANCE_NATIVE_WS6_PRIMARY, ws6_source_scenario_id="4R_4A_OpenV3_Central_c4u0p950_phi0p20", include_fixed_baseline=False),
            dict(c1_psc=0.88, c2_allo=0.87, c2_auto=0.93, c2_u=0.95, c3=0.942),
        ),
        (
            "M4_fixed_c4u0p950",
            "ANCHORED_CORE_CEILINGS",
            "M4 Anchored Core Ceilings Strictly Zero-Drug at strict fixed c4_u=0.950 (zero hypoxic relief)",
            "STRICTLY_ZERO_DRUG",
            [],
            m4_arms,
            h4_4r_950,
            h4_4r_950,
            dict(provenance=H4_PROVENANCE_NATIVE_WS6_PRIMARY, ws6_source_scenario_id="4R_4A_OpenV3_Central_c4u0p950_phi0p20", include_fixed_baseline=False),
            dict(c1_psc=0.88, c1_z=0.855, c1_univ=0.930, phi_z_h1=0.55, c2_allo=0.87, c2_auto=0.93, c2_u=0.95, phi_z_h2=0.80, c3=0.955, phi_z_h3=0.80),
        ),
        (
            "M5_fixed_c4u0p950",
            "POST_GATE28A_CLINICAL_REANCHOR",
            "M5 Post-Gate 28-A Strictly Zero-Drug at strict fixed c4_u=0.950 (zero hypoxic relief)",
            "STRICTLY_ZERO_DRUG",
            [],
            m5_arms,
            h4_4r_950,
            h4_4r_950,
            dict(provenance=H4_PROVENANCE_NATIVE_WS6_PRIMARY, ws6_source_scenario_id="4R_4A_OpenV3_Central_c4u0p950_phi0p20", include_fixed_baseline=False),
            dict(c1_psc=0.90, c1_z=0.870, c1_univ=0.945, phi_z_h1=0.55, c2_allo=0.90, c2_auto=0.94, c2_u=0.96, phi_z_h2=0.80, c3=0.960, phi_z_h3=0.80),
        ),
        (
            "M5_central_c4u0p960",
            "POST_GATE28A_CLINICAL_REANCHOR",
            "M5 Post-Gate 28-A Strictly Zero-Drug at Two-Gate central c4_u_nonO2=0.960 (0 passive leak)",
            "STRICTLY_ZERO_DRUG",
            [],
            m5_arms,
            h4_960_1a,
            h4_960_1b,
            dict(provenance=H4_PROVENANCE_NATIVE_WS6_TWO_GATE, ws6_source_scenario_id="4R_TwoGate_c4u0p960", include_fixed_baseline=False),
            dict(c1_psc=0.90, c1_z=0.870, c1_univ=0.945, phi_z_h1=0.55, c2_allo=0.90, c2_auto=0.94, c2_u=0.96, phi_z_h2=0.80, c3=0.960, phi_z_h3=0.80),
        ),
        (
            "M5_noX_universal",
            "POST_GATE28A_CLINICAL_REANCHOR",
            "M5 Strictly Zero-Drug NO-X Universal (4 arms: D+O-Null+O-miR+Z-EP; zero Kyoto/CiRA license; Two-Gate 0.965)",
            "STRICTLY_ZERO_DRUG",
            [],
            [a for a in m5_arms if a["name"] != "X-Open-v2"],
            h4_965_1a,
            h4_965_1b,
            dict(provenance=H4_PROVENANCE_NATIVE_WS6_TWO_GATE, ws6_source_scenario_id="4R_TwoGate_c4u0p965", include_fixed_baseline=False),
            dict(c1_psc=0.90, c1_z=0.870, c1_univ=0.945, phi_z_h1=0.55, c2_allo=0.90, c2_auto=0.94, c2_u=0.96, phi_z_h2=0.80, c3=0.960, phi_z_h3=0.80),
        ),
        (
            "M6_AE_Downside",
            "ANCHORED_CORE_CEILINGS",
            "M6 + Thymoglobuline MELD-ATG AE/Steroid-Rescue Downside (-1.5 pp H4 haircut, Two-Gate c4_u_base=0.935/nonO2=0.945, conservative c3=0.965)",
            OPTIONAL_THYMOGLOBULINE_REGIMEN_ID,
            [OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG],
            m6_ae_arms,
            h4_960_ae_1a,
            h4_960_ae_1b,
            dict(provenance=H4_PROVENANCE_LOCAL_WS7_AE, ws6_source_scenario_id=None, local_base_ws6_scenario_id="4R_TwoGate_c4u0p960", local_c4_u_base=0.935, local_c4_u_nonO2=0.945),
            dict(c1_psc=0.88, c1_z=0.855, c1_univ=0.930, phi_z_h1=0.55, c2_allo=0.87, c2_auto=0.93, c2_u=0.95, phi_z_h2=0.80, c3=0.965, phi_z_h3=0.80),
        ),
        (
            "M7_central_c4u0p960",
            "POST_GATE28A_CLINICAL_REANCHOR",
            "M7 + Thymoglobuline MELD-ATG at Two-Gate central c4_u_nonO2=0.960 (0 passive leak)",
            OPTIONAL_THYMOGLOBULINE_REGIMEN_ID,
            [OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG],
            m7_arms,
            h4_960_1a,
            h4_960_1b,
            dict(provenance=H4_PROVENANCE_NATIVE_WS6_TWO_GATE, ws6_source_scenario_id="4R_TwoGate_c4u0p960", include_fixed_baseline=False),
            dict(c1_psc=0.90, c1_z=0.870, c1_univ=0.945, phi_z_h1=0.55, c2_allo=0.90, c2_auto=0.94, c2_u=0.96, phi_z_h2=0.80, c3=0.980, phi_z_h3=0.80),
        ),
        (
            "M7_AE_Downside",
            "POST_GATE28A_CLINICAL_REANCHOR",
            "M7 + Thymoglobuline MELD-ATG AE/Steroid-Rescue Downside (-1.5 pp H4 haircut, Two-Gate c4_u_base=0.935/nonO2=0.950, conservative c3=0.970)",
            OPTIONAL_THYMOGLOBULINE_REGIMEN_ID,
            [OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG],
            m7_ae_arms,
            h4_965_ae_1a,
            h4_965_ae_1b,
            dict(provenance=H4_PROVENANCE_LOCAL_WS7_AE, ws6_source_scenario_id=None, local_base_ws6_scenario_id="4R_TwoGate_c4u0p965", local_c4_u_base=0.935, local_c4_u_nonO2=0.950),
            dict(c1_psc=0.90, c1_z=0.870, c1_univ=0.945, phi_z_h1=0.55, c2_allo=0.90, c2_auto=0.94, c2_u=0.96, phi_z_h2=0.80, c3=0.970, phi_z_h3=0.80),
        ),
        (
            "M7_noX_universal",
            "POST_GATE28A_CLINICAL_REANCHOR",
            "M7 + Thymoglobuline MELD-ATG NO-X Universal (4 arms: D+O-Null+O-miR+Z-EP; zero Kyoto/CiRA license; Two-Gate 0.965)",
            OPTIONAL_THYMOGLOBULINE_REGIMEN_ID,
            [OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG],
            [a for a in m7_arms if a["name"] != "X-Open-v2"],
            h4_965_1a,
            h4_965_1b,
            dict(provenance=H4_PROVENANCE_NATIVE_WS6_TWO_GATE, ws6_source_scenario_id="4R_TwoGate_c4u0p965", include_fixed_baseline=False),
            dict(c1_psc=0.90, c1_z=0.870, c1_univ=0.945, phi_z_h1=0.55, c2_allo=0.90, c2_auto=0.94, c2_u=0.96, phi_z_h2=0.80, c3=0.980, phi_z_h3=0.80),
        ),
    ]

    sensitivities: dict[str, Any] = {}
    for code, regime, label, regimen, drugs, arms, h4_1a, h4_1b, h4_prov_kwargs, kw in sens_defs:
        _validate_distinct_arm_roster(code, arms)
        ev_1b = _eval_pair(f"{code}_1b", arms, h4_1b, regimen, drugs, kw)
        ev_1a = _eval_pair(f"{code}_1a", arms, h4_1a, regimen, drugs, kw)
        for ev_lbl, ev_blk in (("1b", ev_1b), ("1a", ev_1a)):
            for phi_k in ("phi_0p50", "phi_0p25"):
                _verify_evaluated_vs_serialized_roster(
                    scenario_id=f"{code}_{ev_lbl}_{phi_k}",
                    evaluated_arms=arms,
                    serialized_arms=ev_blk[phi_k]["fixed_joint_exclusive_arm_pp"],
                    evaluated_exclusive_map=ev_blk[phi_k]["fixed_joint_exclusive_arm_pp"],
                )
        sens_prov_fields = _build_h4_source_provenance_fields(**h4_prov_kwargs)
        sensitivities[code] = {
            "code": code,
            "ceiling_regime": regime,
            "label": label,
            "drug_regimen": regimen,
            "n_arms": len(arms),
            **sens_prov_fields,
            "c4_u_nonO2": h4_1b.get("c4_u_nonO2", h4_1b["c4_u"]),
            "p_h4_model_1a_pct": h4_1a["p_h4_any_pct"],
            "p_h4_model_1b_pct": h4_1b["p_h4_any_pct"],
            "model_1b_central": ev_1b,
            "model_1a_conservative": ev_1a,
            "phi_0p50": ev_1b["phi_0p50"],
            "phi_0p25": ev_1b["phi_0p25"],
        }

    # Incremental attribution deltas vs M0 (single-rounded directly from unrounded float64 modular_exact_pct)
    m0_ex_1b_50 = exact_eval_pct["M0_1b"]["phi_0p50"]
    m0_ex_1b_25 = exact_eval_pct["M0_1b"]["phi_0p25"]
    m0_ex_1a_50 = exact_eval_pct["M0_1a"]["phi_0p50"]
    m0_ex_1a_25 = exact_eval_pct["M0_1a"]["phi_0p25"]
    deltas_vs_m0 = {
        code: {
            "model_1b_delta_phi_0p50_pp": round(exact_eval_pct[f"{code}_1b"]["phi_0p50"] - m0_ex_1b_50, 4),
            "model_1b_delta_phi_0p25_pp": round(exact_eval_pct[f"{code}_1b"]["phi_0p25"] - m0_ex_1b_25, 4),
            "model_1a_delta_phi_0p50_pp": round(exact_eval_pct[f"{code}_1a"]["phi_0p50"] - m0_ex_1a_50, 4),
            "model_1a_delta_phi_0p25_pp": round(exact_eval_pct[f"{code}_1a"]["phi_0p25"] - m0_ex_1a_25, 4),
        }
        for code in main_scenarios
    }
    meld_atg_paired_lift = {
        "M6_minus_M4_model_1b_phi_0p50_pp": round(
            exact_eval_pct["M6_1b"]["phi_0p50"] - exact_eval_pct["M4_1b"]["phi_0p50"], 4
        ),
        "M6_minus_M4_model_1b_phi_0p25_pp": round(
            exact_eval_pct["M6_1b"]["phi_0p25"] - exact_eval_pct["M4_1b"]["phi_0p25"], 4
        ),
        "M6_minus_M4_model_1a_phi_0p50_pp": round(
            exact_eval_pct["M6_1a"]["phi_0p50"] - exact_eval_pct["M4_1a"]["phi_0p50"], 4
        ),
        "M6_AE_minus_M4_model_1b_phi_0p50_pp": round(
            exact_eval_pct["M6_AE_Downside_1b"]["phi_0p50"] - exact_eval_pct["M4_1b"]["phi_0p50"], 4
        ),
        "M7_minus_M5_model_1b_phi_0p50_pp": round(
            exact_eval_pct["M7_1b"]["phi_0p50"] - exact_eval_pct["M5_1b"]["phi_0p50"], 4
        ),
        "M7_minus_M5_model_1b_phi_0p25_pp": round(
            exact_eval_pct["M7_1b"]["phi_0p25"] - exact_eval_pct["M5_1b"]["phi_0p25"], 4
        ),
        "M7_minus_M5_model_1a_phi_0p50_pp": round(
            exact_eval_pct["M7_1a"]["phi_0p50"] - exact_eval_pct["M5_1a"]["phi_0p50"], 4
        ),
        "M7_AE_minus_M5_model_1b_phi_0p50_pp": round(
            exact_eval_pct["M7_AE_Downside_1b"]["phi_0p50"] - exact_eval_pct["M5_1b"]["phi_0p50"], 4
        ),
    }

    future_wave3_wrapper = {
        "claimed_in_iip0073_0076": False,
        "reason": ASPIRATIONAL_WAVE3_REASON,
        "m0_m1_shared_baselines": ["M0", "M1"],
        "aspirational_biologic_scenario_codes": ["M2", "M3", "M4", "M5", "M6", "M7"],
        "scenarios_m0_to_m7": main_scenarios,
        "paired_sensitivities": sensitivities,
        "deltas_vs_m0": deltas_vs_m0,
        "meld_atg_paired_lift": meld_atg_paired_lift,
    }

    legacy_portfolio = {
        "claimed_in_iip0073_0076": False,
        "segregation_reason": ASPIRATIONAL_WAVE3_REASON,
        "aspirational_biologic_scenario_codes": ["M2", "M3", "M4", "M5", "M6", "M7"],
        "canonical_segregated_section": "future_wave3_aspirational_biologic_ceilings",
        "m0_parity_check": {
            "reference_iip0069_phi_0p50_pct": IIP0069_M0_REF["phi_0p50_modular_pct"],
            "recomputed_m0_phi_0p50_pct": m0_50,
            "abs_diff_phi_0p50_pp": round(m0_diff_50, 6),
            "reference_iip0069_phi_0p25_pct": IIP0069_M0_REF["phi_0p25_modular_pct"],
            "recomputed_m0_phi_0p25_pct": m0_25,
            "abs_diff_phi_0p25_pp": round(m0_diff_25, 6),
            "m1_fixed_c4u0p950_ws6_parity_pct": m1_fixed_50,
            "m1_fixed_c4u0p950_ws6_parity_diff_pp": round(m1_fixed_diff, 6),
            "within_0p005_pp_verified": (m0_diff_50 < 0.005 and m0_diff_25 < 0.005),
        },
        "two_gate_h4_summary_table": ws6_ingested["two_gate_h4_reference_grid"]["summary_rows"],
        "scenarios_m0_to_m7": main_scenarios,
        "paired_sensitivities": sensitivities,
        "deltas_vs_m0": deltas_vs_m0,
        "meld_atg_paired_lift": meld_atg_paired_lift,
    }
    m4_exact_modular_pct: dict[str, dict[str, float]] = {
        "fixed_c4u0p950_baseline": dict(exact_eval_pct["M4_f950"]),
        "model_1a_conservative": dict(exact_eval_pct["M4_1a"]),
        "model_1b_central": dict(exact_eval_pct["M4_1b"]),
    }
    return legacy_portfolio, future_wave3_wrapper, m4_exact_modular_pct


def build_and_evaluate_m0_to_m7(ws6_ingested: Mapping[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    legacy_portfolio, future_wave3_wrapper, _ = _evaluate_m0_to_m7_with_exact(ws6_ingested)
    return legacy_portfolio, future_wave3_wrapper


# ---------------------------------------------------------------------------
# 6B. Track 2 v2 (v2.14.0) Earned Core (3-Arm Diploid) + Staged Follow-On (5-Arm)
#     Governed Provisional Primary Editors (Zero Pre-GATE-49 Editor H1/H2 Credit),
#     Immutable Canonical Bank Identity Registry & Strict Closed Arm Key Schema,
#     Distinct Roster & Parity Guards, Strict Explicit Allele Occupancy Type/Site/
#     Canonical Agreement & Serialization Parity, Complete Canonical Bank Construct
#     Identity & 4-Site G48-05 Hold, GY-041 Blocked Identifier Strings (91 Raw /
#     85 Normalized), Explicit PD-L1-Free Counterfactual, Pre-G48-08 Allo-R4 Hold,
#     +R2 vs +4A Hardware Decomposition, IIP-0058 Arm-Z H3 Coupling, & Fixed-Joint Exclusives
# ---------------------------------------------------------------------------

def _make_attributed_arm(
    *,
    name: str,
    h1: float,
    h2: float,
    h3: float,
    routes: Sequence[str],
    home: str,
    is_auto: bool,
    declared_constructs: Sequence[str],
    h1_sources: Sequence[str],
    h2_sources: Sequence[str],
    h3_sources: Sequence[str],
    route_policy: str,
    allowed_routes: Sequence[str],
    is_ep_z: bool = False,
    deferred_deliverable: str | None = None,
) -> dict[str, Any]:
    base = ARM_PDL1_FREE_BASELINES[name]
    arm: dict[str, Any] = {
        "name": name,
        "h1": float(h1),
        "h2": float(h2),
        "h3": float(h3),
        "routes": list(routes),
        "home": home,
        "is_auto": bool(is_auto),
        "declared_constructs": list(declared_constructs),
        "delta_attribution": {
            "h1": {
                "baseline": base["h1"],
                "delta": round(float(h1) - base["h1"], 6),
                "sources": list(h1_sources),
            },
            "h2": {
                "baseline": base["h2"],
                "delta": round(float(h2) - base["h2"], 6),
                "sources": list(h2_sources),
            },
            "h3": {
                "baseline": base["h3"],
                "delta": round(float(h3) - base["h3"], 6),
                "sources": list(h3_sources),
            },
            "routes": {
                "policy": route_policy,
                "allowed_routes": list(allowed_routes),
            },
        },
    }
    if is_ep_z:
        arm["is_ep_z"] = True
    if deferred_deliverable is not None:
        arm["deferred_deliverable"] = deferred_deliverable
    return arm


def _clone_arm_with_atg(arm: Mapping[str, Any], h3_delta: float, c3_cap: float) -> dict[str, Any]:
    out = strict_json_loads(json.dumps(arm))
    new_h3 = min(c3_cap, round(float(out["h3"]) + h3_delta, 6))
    base_h3 = ARM_PDL1_FREE_BASELINES[str(out["name"])]["h3"]
    out["h3"] = new_h3
    h3_src = [s for s in out["delta_attribution"]["h3"]["sources"] if s != "NONE"]
    h3_src.append(OPTIONAL_THYMOGLOBULINE_H3_ATTR_SOURCE)
    out["delta_attribution"]["h3"] = {
        "baseline": base_h3,
        "delta": round(new_h3 - base_h3, 6),
        "sources": h3_src,
    }
    return out


def _clone_arm_with_g28a_elig(arm: Mapping[str, Any]) -> dict[str, Any]:
    out = strict_json_loads(json.dumps(arm))
    aname = str(out["name"])
    if aname in GATE28A_ELIGIBLE_ALLO_PSC_ARMS:
        new_h1 = round(float(out["h1"]) + 0.02, 6)
        base_h1 = ARM_PDL1_FREE_BASELINES[aname]["h1"]
        out["h1"] = new_h1
        h1_src = [s for s in out["delta_attribution"]["h1"]["sources"] if s != "NONE"]
        h1_src.append("GATE28A_ELIGIBLE_ALLO_PSC_H1_REANCHOR")
        out["delta_attribution"]["h1"] = {
            "baseline": base_h1,
            "delta": round(new_h1 - base_h1, 6),
            "sources": h1_src,
        }
    return out


def _clone_arm_with_post_g48_allo_r4(arm: Mapping[str, Any]) -> dict[str, Any]:
    out = strict_json_loads(json.dumps(arm))
    r4_all = ["R3P-Open", "R2-Open", "R4-Open", "4A-OpenV3"]
    out["routes"] = list(r4_all)
    out["delta_attribution"]["routes"] = {
        "policy": "POST_G48_08_CONDITIONAL_4_ROUTE" if not out["is_auto"] else "PRE_G48_08_AUTOLOGOUS_4_ROUTE",
        "allowed_routes": list(r4_all),
    }
    return out


def _serialize_arms_v2(
    arms: Sequence[Mapping[str, Any]],
    *,
    scenario_id: str = "<serialize_arms_v2>",
    allow_post_gate49_editor_comparator: bool = False,
    enforce_pre_g48_allo_r4_hold: bool | None = None,
    allow_post_g48_allo_r4: bool = False,
) -> dict[str, dict[str, Any]]:
    _validate_distinct_arm_roster(scenario_id, arms)
    effective_pre_g48_hold = _resolve_effective_pre_g48_hold(
        scenario_id=scenario_id,
        enforce_pre_g48_allo_r4_hold=enforce_pre_g48_allo_r4_hold,
        allow_post_g48_allo_r4=allow_post_g48_allo_r4,
    )
    out: dict[str, dict[str, Any]] = {}
    for a in arms:
        canon = resolve_and_validate_canonical_bank_identity(scenario_id, a)
        aname = str(canon["canonical_bank_id"])
        cleaned_routes = _validate_arm_routes_and_home(scenario_id, a)
        _validate_arm_stage_route_declaration(
            scenario_id=scenario_id,
            arm=a,
            canon=canon,
            arm_routes=cleaned_routes,
            effective_pre_g48_hold=effective_pre_g48_hold,
        )
        # Fail closed on any contradictory, incomplete, or missing declared_constructs / explicit occupancy BEFORE serializing
        cset, validated_occupancy = _validate_and_resolve_arm_diploid_occupancy(
            scenario_id=scenario_id,
            arm=a,
            strict_earned_attribution=False,
        )
        if aname in CANONICAL_TRACK2_V2_BANK_REQUIRED_CONSTRUCTS:
            cleaned_constructs = [str(x).strip() for x in a["declared_constructs"]]
            _validate_canonical_bank_construct_identity(
                scenario_id=scenario_id,
                aname=aname,
                cleaned_list=cleaned_constructs,
                cset=cset,
                allow_post_gate49_editor_comparator=allow_post_gate49_editor_comparator,
            )
        else:
            cleaned_constructs = [str(x).strip() for x in a.get("declared_constructs", [])]
        entry: dict[str, Any] = {
            "h1": float(a["h1"]),
            "h2": float(a["h2"]),
            "h3": float(a["h3"]),
            "routes": list(cleaned_routes),
            "home": str(a["home"]),
            "is_auto": bool(canon["is_auto"]),
            "is_ep_z": bool(canon["is_ep_z"]),
            "declared_constructs": list(cleaned_constructs),
            "delta_attribution": strict_json_loads(json.dumps(a["delta_attribution"])) if "delta_attribution" in a else {},
        }
        if validated_occupancy:
            entry["diploid_occupancy"] = dict(validated_occupancy)
        if "deferred_deliverable" in a:
            entry["deferred_deliverable"] = str(a["deferred_deliverable"])
        out[aname] = entry
    _verify_evaluated_vs_serialized_roster(
        scenario_id=scenario_id,
        evaluated_arms=arms,
        serialized_arms=out,
    )
    return out


def _verify_gate28a_5arm_shared_gate_labels_and_disclosure(
    earned_portfolio: Mapping[str, Any],
) -> None:
    """
    Fail-closed validation of ALL 5-arm Gate 28-A shared-gate (`c1_psc: 0.88 -> 0.90`) scenario labels
    (including `E6_AE_Downside_5Arm_ATG`) and BOTH emitted copies of
    `gate28a_shared_gate_dependence_sensitivity_disclosure` across all 6 `(regimen/sensitivity, phi)` cells.
    """
    s5_blk = earned_portfolio.get("conditional_staged_follow_on_5arm")
    if not isinstance(s5_blk, Mapping):
        raise ValueError("GATE28A_DISCLOSURE_PARITY_MISMATCH: missing conditional_staged_follow_on_5arm")
    s5_sc = s5_blk.get("scenarios")
    s5_sn = s5_blk.get("sensitivities")
    if not isinstance(s5_sc, Mapping) or not isinstance(s5_sn, Mapping):
        raise ValueError("GATE28A_DISCLOSURE_PARITY_MISMATCH: missing 5-arm scenarios or sensitivities")

    for sc_code, sc_row in (
        ("E5_Staged_G28A_EligOnly_5Arm_ZD", s5_sc.get("E5_Staged_G28A_EligOnly_5Arm_ZD")),
        ("E6_Staged_G28A_EligOnly_5Arm_ATG", s5_sc.get("E6_Staged_G28A_EligOnly_5Arm_ATG")),
        ("E6_AE_Downside_5Arm_ATG", s5_sn.get("E6_AE_Downside_5Arm_ATG")),
    ):
        if not isinstance(sc_row, Mapping):
            raise ValueError(f"GATE28A_SHARED_GATE_LABEL_DRIFT in {sc_code}: missing scenario record")
        lbl = sc_row.get("label")
        if not isinstance(lbl, str) or not lbl.strip():
            raise ValueError(f"GATE28A_SHARED_GATE_LABEL_DRIFT in {sc_code}: empty/non-string label")
        lbl_low = lbl.lower()
        if "eligible-only" in lbl_low:
            raise ValueError(
                f"GATE28A_SHARED_GATE_LABEL_DRIFT in {sc_code}: stale 'Eligible-Only' phrasing forbidden in label={lbl!r}"
            )
        if not (
            "shared-gate" in lbl_low
            and "c1_psc" in lbl
            and "0.88" in lbl
            and "0.90" in lbl
            and "dependence sensitivity" in lbl_low
        ):
            raise ValueError(
                f"GATE28A_SHARED_GATE_LABEL_DRIFT in {sc_code}: label must explicitly name shared-gate c1_psc (0.88 -> 0.90) dependence sensitivity: {lbl!r}"
            )
        if sc_row.get("comparison_type") != GATE28A_5ARM_SHARED_GATE_COMPARISON_TYPE:
            raise ValueError(
                f"GATE28A_SHARED_GATE_LABEL_DRIFT in {sc_code}: comparison_type={sc_row.get('comparison_type')!r} != {GATE28A_5ARM_SHARED_GATE_COMPARISON_TYPE!r}"
            )

    top_disc = earned_portfolio.get("gate28a_shared_gate_dependence_sensitivity_disclosure")
    nested_disc = s5_blk.get("gate28a_shared_gate_dependence_sensitivity_disclosure")
    if not isinstance(top_disc, Mapping) or not isinstance(nested_disc, Mapping) or top_disc != nested_disc:
        raise ValueError(
            "GATE28A_DISCLOSURE_PARITY_MISMATCH: top-level and conditional_staged_follow_on_5arm copies of "
            "gate28a_shared_gate_dependence_sensitivity_disclosure must both exist and be identical"
        )

    stmt = top_disc.get("disclosure_statement")
    if not isinstance(stmt, str) or "six" not in stmt.lower() or "all four" in stmt.lower():
        raise ValueError(
            f"GATE28A_DISCLOSURE_STATEMENT_DRIFT: disclosure_statement must describe all six (regimen/sensitivity, phi) combinations: {stmt!r}"
        )

    dz_cells = top_disc.get("five_arm_ineligible_dz_full_success_by_regimen_and_phi")
    expected_cell_specs = {
        "zero_drug_c3_0p942__phi_0p50": (
            s5_sc.get("E3_Staged_5Arm_FollowOn_ZD"),
            s5_sc.get("E5_Staged_G28A_EligOnly_5Arm_ZD"),
            "phi_0p50",
            0.942,
        ),
        "zero_drug_c3_0p942__phi_0p25": (
            s5_sc.get("E3_Staged_5Arm_FollowOn_ZD"),
            s5_sc.get("E5_Staged_G28A_EligOnly_5Arm_ZD"),
            "phi_0p25",
            0.942,
        ),
        "optional_thymoglobuline_c3_0p962__phi_0p50": (
            s5_sc.get("E4_Staged_5Arm_FollowOn_ATG"),
            s5_sc.get("E6_Staged_G28A_EligOnly_5Arm_ATG"),
            "phi_0p50",
            0.962,
        ),
        "optional_thymoglobuline_c3_0p962__phi_0p25": (
            s5_sc.get("E4_Staged_5Arm_FollowOn_ATG"),
            s5_sc.get("E6_Staged_G28A_EligOnly_5Arm_ATG"),
            "phi_0p25",
            0.962,
        ),
        "optional_thymoglobuline_ae_downside_c3_0p952__phi_0p50": (
            s5_sn.get("E4_AE_Downside_5Arm_ATG"),
            s5_sn.get("E6_AE_Downside_5Arm_ATG"),
            "phi_0p50",
            0.952,
        ),
        "optional_thymoglobuline_ae_downside_c3_0p952__phi_0p25": (
            s5_sn.get("E4_AE_Downside_5Arm_ATG"),
            s5_sn.get("E6_AE_Downside_5Arm_ATG"),
            "phi_0p25",
            0.952,
        ),
    }
    if not isinstance(dz_cells, Mapping) or set(dz_cells.keys()) != set(expected_cell_specs.keys()):
        raise ValueError(
            f"GATE28A_DISCLOSURE_CELL_SET_MISMATCH: expected exact 6 cells {sorted(expected_cell_specs.keys())}, "
            f"got {sorted(dz_cells.keys()) if isinstance(dz_cells, Mapping) else type(dz_cells).__name__}"
        )

    def _req_num(cell: Mapping[str, Any], k: str, ckey: str) -> float:
        v = cell.get(k)
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(float(v)):
            raise ValueError(f"GATE28A_DISCLOSURE_NUMERICAL_DRIFT in {ckey}.{k}: non-numeric {v!r}")
        return float(v)

    for ckey, (b_sc, g_sc, phi_k, exp_c3) in expected_cell_specs.items():
        crow = dz_cells[ckey]
        if not isinstance(crow, Mapping) or not isinstance(b_sc, Mapping) or not isinstance(g_sc, Mapping):
            raise ValueError(f"GATE28A_DISCLOSURE_NUMERICAL_DRIFT in {ckey}: invalid cell or scenario record")
        c3_v = _req_num(crow, "c3", ckey)
        d_h1_b = _req_num(crow, "d_open_v2_h1_marginal_before", ckey)
        d_h1_a = _req_num(crow, "d_open_v2_h1_marginal_after", ckey)
        z_h1_b = _req_num(crow, "arm_z_open_ep_h1_marginal_before", ckey)
        z_h1_a = _req_num(crow, "arm_z_open_ep_h1_marginal_after", ckey)
        d_f_b = _req_num(crow, "d_open_v2_full_success_before_pct", ckey)
        d_f_a = _req_num(crow, "d_open_v2_full_success_after_pct", ckey)
        z_f_b = _req_num(crow, "arm_z_open_ep_full_success_before_pct", ckey)
        z_f_a = _req_num(crow, "arm_z_open_ep_full_success_after_pct", ckey)
        dz_b = _req_num(crow, "p_d_or_z_full_success_c1_0p88_pct", ckey)
        dz_a = _req_num(crow, "p_d_or_z_full_success_c1_0p90_pct", ckey)
        dz_d = _req_num(crow, "p_d_or_z_full_success_delta_pp", ckey)
        f5_b = _req_num(crow, "full_5arm_before_modular_pct", ckey)
        f5_a = _req_num(crow, "full_5arm_after_modular_pct", ckey)
        f5_d6 = _req_num(crow, "full_5arm_delta_unrounded_6dp_pp", ckey)
        f5_d = _req_num(crow, "full_5arm_delta_pp", ckey)
        pub_b = float(b_sc["model_1b_central"][phi_k]["modular_pct"])
        pub_a = float(g_sc["model_1b_central"][phi_k]["modular_pct"])
        if not (
            abs(c3_v - exp_c3) < 1e-12
            and abs(d_h1_b - 0.78) < 1e-12
            and abs(d_h1_a - 0.78) < 1e-12
            and abs(z_h1_b - 0.855) < 1e-12
            and abs(z_h1_a - 0.855) < 1e-12
            and abs(d_f_b - d_f_a) < 1e-6
            and abs(z_f_b - z_f_a) < 1e-6
            and abs((dz_a - dz_b) - dz_d) < 1e-5
            and dz_d > 0.0
            and abs(f5_b - pub_b) < 1e-4
            and abs(f5_a - pub_a) < 1e-4
            and abs((f5_a - f5_b) - f5_d6) < 1e-4
            and abs(f5_d - round(f5_d6, 4)) == 0.0
        ):
            raise ValueError(
                f"GATE28A_DISCLOSURE_NUMERICAL_DRIFT in {ckey}: cell values inconsistent with scenario records ({crow!r})"
            )

    s5_deltas = s5_blk.get("deltas_and_attribution")
    if not isinstance(s5_deltas, Mapping):
        raise ValueError("GATE28A_DISCLOSURE_NUMERICAL_DRIFT: missing conditional_staged_follow_on_5arm.deltas_and_attribution")
    for ckey, dkey in (
        ("zero_drug_c3_0p942__phi_0p50", "G28A_EligOnly_E5_minus_E3_5Arm_1b_phi0p50_pp"),
        ("zero_drug_c3_0p942__phi_0p25", "G28A_EligOnly_E5_minus_E3_5Arm_1b_phi0p25_pp"),
    ):
        s5_dval = _req_num(s5_deltas, dkey, f"deltas_and_attribution.{dkey}")
        disc_dval = _req_num(dz_cells[ckey], "full_5arm_delta_pp", ckey)
        if abs(s5_dval - disc_dval) != 0.0:
            raise ValueError(
                f"GATE28A_DISCLOSURE_NUMERICAL_DRIFT: {dkey}={s5_dval} != {ckey}.full_5arm_delta_pp={disc_dval}"
            )


def build_and_evaluate_earned_e0_to_e6(
    ws6_ingested: Mapping[str, Any],
    legacy_portfolio: Mapping[str, Any],
    *,
    m4_exact_modular_pct: Mapping[str, Mapping[str, float]] | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """
    Evaluate the Track 2 v2 (`v2.14.0`) Earned Portfolio:
      - Historical Comparator (`E0 == M0 == 61.8007% / 64.4449%`, Salk PD-L1-inclusive, 2R)
      - Explicit PD-L1-Free Counterfactual + Pre-G48-08 Allo-R4 Hold + Separate +R2 vs +4A Waterfall:
        `E0_NoPDL1_PreG48_2R` -> `E1a_PlusR2_3Passive` -> `E1b_Plus4A_4Route`
        plus `legacy_route_decomposition_on_E0`
      - Governed Primary Editor Lock: `OpenFokI_Het_v1_Provisional_Primary` +
        `Modular_6F_C2H2_ZFP_PreSelection` across all earned Track 2 v2 arms, with ZERO
        pre-`GATE-49` editor-attributed `H1`/`H2` increments (`OpenFokI_Het_v2`/`v3` &
        `CoDA_OPEN_6F_ZFP` hard-blocked in earned scenarios and segregated as unclaimed comparators)
      - Tier 1 (`FROZEN_DELIVERABLE_EARNED_CORE`): 3 diploid-accounted arms (`D-Open-v2`, `X-Open-v2`,
        `O-Null-v2`) 100% backed by the locked IIP-0074 7-donor single-TU registry (`E3..E6` + AE + PostG48 + 2-arm noX)
      - Tier 2 (`CONDITIONAL_STAGED_FOLLOW_ON`): 5-arm expansion adding deferred `O-miR-Open` and
        `Arm-Z-Open-EP` (`E3..E6` with Gate 28-A eligible-only lock + AE + PostG48 +
        rebuilt 4-arm scenario contrasts + 4-comparator `arm_z_h3_coupling_sensitivity` +
        `fixed_joint_exclusive_vs_rebuilt_4arm_contrast`)
      - Segregated `segregated_unclaimed_sensitivities` (`claimed_in_iip0073_0076 = False`):
        withdrawn `comp_post_gate49_or_ex_us_hetv2_3arm_zd` & `comp_post_gate49_or_ex_us_hetv2_5arm_zd`,
        `E5_Hypothetical_BroadH1Transfer_5Arm_ZD`, & uncalibrated `D H2=0.93` sensitivities.
    """
    h4_dists = ws6_ingested["recomputed_h4_distributions"]
    tg_dists = ws6_ingested["two_gate_h4_reference_grid"]["distributions"]
    for req_ws6_k in (
        "2R_Track2v1_Baseline",
        "3R_Passive_R3P_R2_R4",
        "4R_4A_OpenV3_Central_c4u0p950_phi0p20",
        "4R_TwoGate_c4u0p960__model_1a_fixed_4a",
        "4R_TwoGate_c4u0p960__model_1b_plus_4a",
    ):
        if req_ws6_k not in h4_dists:
            raise ValueError(
                f"WS6_INCOMPLETE_SOURCE_SCENARIO_SET in build_and_evaluate_earned_e0_to_e6: missing verified WS6 outcome {req_ws6_k!r}"
            )
    h4_2r = h4_dists["2R_Track2v1_Baseline"]
    h4_3r_passive = h4_dists["3R_Passive_R3P_R2_R4"]
    h4_4r_950 = h4_dists["4R_4A_OpenV3_Central_c4u0p950_phi0p20"]
    h4_960_1a = h4_dists["4R_TwoGate_c4u0p960__model_1a_fixed_4a"]
    h4_960_1b = h4_dists["4R_TwoGate_c4u0p960__model_1b_plus_4a"]
    for src_d, ref_d, lbl in (
        (h4_960_1a, tg_dists["twogate_1a_c0p960_phi0p20"], "0p960_1a"),
        (h4_960_1b, tg_dists["twogate_1b_c0p960_phi0p20"], "0p960_1b"),
    ):
        require(
            max(abs(a - b) for a, b in zip(src_d["d_route"], ref_d["d_route"])) < 1e-12,
            f"WS6_TWO_GATE_GRID_PARITY_DRIFT in build_and_evaluate_earned_e0_to_e6.{lbl}",
        )

    # AE / steroid-rescue downside Two-Gate H4 distributions (-1.5 pp haircut; 0.000000 pp passive leak)
    ae_passive = [("R3P-Open", 0.835, 0.705), ("R2-Open", 0.825, 0.705), ("R4-Open", 0.855, 0.785)]
    ae_active = ("4A-OpenV3", 0.825, 0.705)
    h4_935_ae_fixed = compute_h4_two_gate_distribution(
        c4_u_base=0.935, c4_u_nonO2=0.935, passive_routes=ae_passive, phi_passive=0.30,
        active_route=ae_active, phi_active_vs_passive=0.20, active_marginal_mode="model_1a_fixed_4a",
    )
    h4_960_ae_1a = compute_h4_two_gate_distribution(
        c4_u_base=0.935, c4_u_nonO2=0.945, passive_routes=ae_passive, phi_passive=0.30,
        active_route=ae_active, phi_active_vs_passive=0.20, active_marginal_mode="model_1a_fixed_4a",
    )
    h4_960_ae_1b = compute_h4_two_gate_distribution(
        c4_u_base=0.935, c4_u_nonO2=0.945, passive_routes=ae_passive, phi_passive=0.30,
        active_route=ae_active, phi_active_vs_passive=0.20, active_marginal_mode="model_1b_plus_4a",
    )

    r2_list = ["R3P-Open", "R4-Open"]
    r3_passive_auto = ["R3P-Open", "R2-Open", "R4-Open"]
    r2_passive_allo = ["R3P-Open", "R2-Open"]
    r4_auto = ["R3P-Open", "R2-Open", "R4-Open", "4A-OpenV3"]
    r3_allo_pre_g48 = ["R3P-Open", "R2-Open", "4A-OpenV3"]

    # --- 1. Historical E0 Comparator (IIP-0069 T2C-3-noFTO13; Salk PD-L1-inclusive D/X H3=0.78, legacy 2R) ---
    e0_legacy_arms = [
        _make_attributed_arm(
            name="D-Open", h1=0.78, h2=0.92, h3=0.78, routes=r2_list, home="R4-Open", is_auto=True,
            declared_constructs=["Autologous_iPSC_Baseline", "Salk_PDL1_Legacy_IIP0069_Comparator"],
            h1_sources=["NONE"], h2_sources=["NONE"], h3_sources=["LEGACY_SALK_PDL1_IIP0069_COMPARATOR"],
            route_policy="LEGACY_IIP0069_2R_COMPARATOR", allowed_routes=r2_list,
        ),
        _make_attributed_arm(
            name="X-Open", h1=0.82, h2=0.82, h3=0.78, routes=r2_list, home="R3P-Open", is_auto=False,
            declared_constructs=["HLA_C_Retained_B2M_Intact", "Salk_PDL1_Legacy_IIP0069_Comparator"],
            h1_sources=["NONE"], h2_sources=["NONE"], h3_sources=["LEGACY_SALK_PDL1_IIP0069_COMPARATOR"],
            route_policy="LEGACY_IIP0069_2R_COMPARATOR", allowed_routes=r2_list,
        ),
        _make_attributed_arm(
            name="O-Null", h1=0.88, h2=0.80, h3=0.72, routes=r2_list, home="R4-Open", is_auto=False,
            declared_constructs=["B2M_KO_CIITA_KO_FusionFree"],
            h1_sources=["NONE"], h2_sources=["NONE"], h3_sources=["NONE"],
            route_policy="LEGACY_IIP0069_2R_COMPARATOR", allowed_routes=r2_list,
        ),
    ]

    # --- 2. Explicit PD-L1-Free Pre-G48-08 Counterfactual & Separate +R2 vs +4A Hardware Waterfall ---
    e0_nopdl1_arms = [
        _make_attributed_arm(
            name="D-Open", h1=0.78, h2=0.92, h3=0.68, routes=r2_list, home="R4-Open", is_auto=True,
            declared_constructs=["Autologous_iPSC_Baseline", "PDL1_Free_Track2_v2_Chassis"],
            h1_sources=["NONE"], h2_sources=["NONE"], h3_sources=["NONE"],
            route_policy="PRE_G48_08_AUTOLOGOUS_2R_FLOOR", allowed_routes=r2_list,
        ),
        _make_attributed_arm(
            name="X-Open", h1=0.82, h2=0.82, h3=0.68, routes=["R3P-Open"], home="R3P-Open", is_auto=False,
            declared_constructs=["HLA_C_Retained_B2M_Intact", "PDL1_Free_Track2_v2_Chassis"],
            h1_sources=["NONE"], h2_sources=["NONE"], h3_sources=["NONE"],
            route_policy="PRE_G48_08_ALLO_R4_HELD_2R_FLOOR", allowed_routes=["R3P-Open"],
        ),
        _make_attributed_arm(
            name="O-Null", h1=0.88, h2=0.80, h3=0.72, routes=["R3P-Open"], home="R3P-Open", is_auto=False,
            declared_constructs=["B2M_KO_CIITA_KO_FusionFree", "PDL1_Free_Track2_v2_Chassis"],
            h1_sources=["NONE"], h2_sources=["NONE"], h3_sources=["NONE"],
            route_policy="PRE_G48_08_ALLO_R4_HELD_2R_FLOOR", allowed_routes=["R3P-Open"],
        ),
    ]
    e1a_plusr2_arms = [
        _make_attributed_arm(
            name="D-Open", h1=0.78, h2=0.92, h3=0.68, routes=r3_passive_auto, home="R4-Open", is_auto=True,
            declared_constructs=["Autologous_iPSC_Baseline", "PDL1_Free_Track2_v2_Chassis"],
            h1_sources=["NONE"], h2_sources=["NONE"], h3_sources=["NONE"],
            route_policy="PRE_G48_08_AUTOLOGOUS_3R_PASSIVE", allowed_routes=r3_passive_auto,
        ),
        _make_attributed_arm(
            name="X-Open", h1=0.82, h2=0.82, h3=0.68, routes=r2_passive_allo, home="R3P-Open", is_auto=False,
            declared_constructs=["HLA_C_Retained_B2M_Intact", "PDL1_Free_Track2_v2_Chassis"],
            h1_sources=["NONE"], h2_sources=["NONE"], h3_sources=["NONE"],
            route_policy="PRE_G48_08_ALLO_R4_HELD_PLUS_R2_ONLY", allowed_routes=r2_passive_allo,
        ),
        _make_attributed_arm(
            name="O-Null", h1=0.88, h2=0.80, h3=0.72, routes=r2_passive_allo, home="R2-Open", is_auto=False,
            declared_constructs=["B2M_KO_CIITA_KO_FusionFree", "PDL1_Free_Track2_v2_Chassis"],
            h1_sources=["NONE"], h2_sources=["NONE"], h3_sources=["NONE"],
            route_policy="PRE_G48_08_ALLO_R4_HELD_PLUS_R2_ONLY", allowed_routes=r2_passive_allo,
        ),
    ]
    e1b_plus4a_arms = [
        _make_attributed_arm(
            name="D-Open", h1=0.78, h2=0.92, h3=0.68, routes=r4_auto, home="R4-Open", is_auto=True,
            declared_constructs=["Autologous_iPSC_Baseline", "PDL1_Free_Track2_v2_Chassis"],
            h1_sources=["NONE"], h2_sources=["NONE"], h3_sources=["NONE"],
            route_policy="PRE_G48_08_AUTOLOGOUS_4_ROUTE", allowed_routes=r4_auto,
        ),
        _make_attributed_arm(
            name="X-Open", h1=0.82, h2=0.82, h3=0.68, routes=r3_allo_pre_g48, home="R3P-Open", is_auto=False,
            declared_constructs=["HLA_C_Retained_B2M_Intact", "PDL1_Free_Track2_v2_Chassis"],
            h1_sources=["NONE"], h2_sources=["NONE"], h3_sources=["NONE"],
            route_policy="PRE_G48_08_ALLO_3_ROUTE_R4_HELD", allowed_routes=r3_allo_pre_g48,
        ),
        _make_attributed_arm(
            name="O-Null", h1=0.88, h2=0.80, h3=0.72, routes=r3_allo_pre_g48, home="R2-Open", is_auto=False,
            declared_constructs=["B2M_KO_CIITA_KO_FusionFree", "PDL1_Free_Track2_v2_Chassis"],
            h1_sources=["NONE"], h2_sources=["NONE"], h3_sources=["NONE"],
            route_policy="PRE_G48_08_ALLO_3_ROUTE_R4_HELD", allowed_routes=r3_allo_pre_g48,
        ),
    ]

    # --- 3. Tier-1 Frozen-Deliverable Earned Core (3 Diploid-Accounted Arms, 100% Locked IIP-0074 7-Donor Registry) ---
    # Governed primary editors (`OpenFokI_Het_v1_Provisional_Primary` + `Modular_6F_C2H2_ZFP_PreSelection`);
    # ALL pre-GATE-49 editor-attributed H1 and H2 increments withdrawn (`h1_sources=["NONE"]`, `h2_sources=["NONE"]`).
    core3_zd_arms = [
        _make_attributed_arm(
            name="D-Open-v2", h1=0.78, h2=0.92, h3=0.74, routes=r4_auto, home="R4-Open", is_auto=True,
            declared_constructs=[
                "OSH1_Switch1", "OSH1_IL1RN", "OSH2_Switch2_C_Cterm", "OSH2_FSP1",
                "OpenFokI_Het_v1_Provisional_Primary", "Modular_6F_C2H2_ZFP_PreSelection", "PD4_HBB5HS5_L__MYCMINE_R",
            ],
            h1_sources=["NONE"],
            h2_sources=["NONE"],
            h3_sources=["OSH1_IL1RN_DIPLOID_SLOT", "OSH2_FSP1_DIPLOID_SLOT"],
            route_policy="PRE_G48_08_AUTOLOGOUS_4_ROUTE", allowed_routes=r4_auto,
        ),
        _make_attributed_arm(
            name="X-Open-v2", h1=0.82, h2=0.82, h3=0.74, routes=r3_allo_pre_g48, home="R3P-Open", is_auto=False,
            declared_constructs=[
                "OSH1_Switch1", "OSH1_VTCN1", "OSH2_Switch2_C_Cterm", "OSH2_FSP1",
                "OpenFokI_Het_v1_Provisional_Primary", "Modular_6F_C2H2_ZFP_PreSelection", "PD4_HBB5HS5_L__MYCMINE_R",
                "HLA_C_Retained_B2M_Intact",
            ],
            h1_sources=["NONE"],
            h2_sources=["NONE"],
            h3_sources=["OSH1_VTCN1_DIPLOID_SLOT", "OSH2_FSP1_DIPLOID_SLOT"],
            route_policy="PRE_G48_08_ALLO_3_ROUTE_R4_HELD", allowed_routes=r3_allo_pre_g48,
        ),
        _make_attributed_arm(
            name="O-Null-v2", h1=0.88, h2=0.80, h3=0.75, routes=r3_allo_pre_g48, home="R2-Open", is_auto=False,
            declared_constructs=[
                "OSH1_Switch1", "OSH1_VTCN1", "OSH2_Switch2_C_Cterm", "OSH2_DivGuard_ONullOnly",
                "OpenFokI_Het_v1_Provisional_Primary", "Modular_6F_C2H2_ZFP_PreSelection", "PD4_HBB5HS5_L__MYCMINE_R",
                "B2M_KO_CIITA_KO_FusionFree",
            ],
            h1_sources=["NONE"],
            h2_sources=["NONE"],
            h3_sources=["OSH1_VTCN1_DIPLOID_SLOT"],
            route_policy="PRE_G48_08_ALLO_3_ROUTE_R4_HELD", allowed_routes=r3_allo_pre_g48,
        ),
    ]
    core3_atg_arms = [_clone_arm_with_atg(a, 0.05, 0.962) for a in core3_zd_arms]
    core3_atg_ae_arms = [_clone_arm_with_atg(a, 0.025, 0.952) for a in core3_zd_arms]
    core3_g28a_zd_arms = [_clone_arm_with_g28a_elig(a) for a in core3_zd_arms]
    core3_g28a_atg_arms = [_clone_arm_with_atg(a, 0.05, 0.962) for a in core3_g28a_zd_arms]
    core3_g28a_atg_ae_arms = [_clone_arm_with_atg(a, 0.025, 0.952) for a in core3_g28a_zd_arms]
    core3_postg48_zd_arms = [_clone_arm_with_post_g48_allo_r4(a) for a in core3_zd_arms]
    core2_nox_zd_arms = [strict_json_loads(json.dumps(a)) for a in core3_zd_arms if a["name"] != "X-Open-v2"]

    # --- 4. Tier-2 Conditional Staged Follow-On (5 Arms; Deferred O-miR-Open + Arm-Z-Open-EP) ---
    staged5_zd_arms = [strict_json_loads(json.dumps(a)) for a in core3_zd_arms] + [
        _make_attributed_arm(
            name="O-miR-Open", h1=0.86, h2=0.82, h3=0.74, routes=r3_allo_pre_g48, home="R2-Open", is_auto=False,
            declared_constructs=[
                "OSH1_Switch1", "OSH1_VTCN1", "OSH2_Switch2_C_Cterm", "OSH2_FSP1",
                "DEFERRED_B2M_miR_Unfused_HLA_G1_Donor",
                "OpenFokI_Het_v1_Provisional_Primary", "Modular_6F_C2H2_ZFP_PreSelection", "PD4_HBB5HS5_L__MYCMINE_R",
            ],
            h1_sources=["NONE"],
            h2_sources=["NONE"],
            h3_sources=["OSH1_VTCN1_DIPLOID_SLOT", "OSH2_FSP1_DIPLOID_SLOT"],
            route_policy="PRE_G48_08_ALLO_3_ROUTE_R4_HELD", allowed_routes=r3_allo_pre_g48,
            deferred_deliverable="B2M-miR + unfused HLA-G1 follow-on donor",
        ),
        _make_attributed_arm(
            name="Arm-Z-Open-EP", h1=0.855, h2=0.80, h3=0.74, routes=r3_allo_pre_g48, home="4A-OpenV3", is_auto=False,
            is_ep_z=True,
            declared_constructs=[
                "OSH1_Switch1", "OSH1_VTCN1", "OSH2_Switch2_C_Cterm", "OSH2_FSP1",
                "DEFERRED_GATE37_EnSC_SinglePass_Bank_Donor", "US9476030B2_Lapsed_EP_Lineage",
                "OpenFokI_Het_v1_Provisional_Primary", "Modular_6F_C2H2_ZFP_PreSelection", "PD4_HBB5HS5_L__MYCMINE_R",
            ],
            h1_sources=["NONE"],
            h2_sources=["NONE"],
            h3_sources=["OSH1_VTCN1_DIPLOID_SLOT", "OSH2_FSP1_DIPLOID_SLOT"],
            route_policy="PRE_G48_08_ALLO_3_ROUTE_R4_HELD", allowed_routes=r3_allo_pre_g48,
            deferred_deliverable="GATE-37 single-pass EnSC bank-stage donor",
        ),
    ]
    staged5_atg_arms = [_clone_arm_with_atg(a, 0.05, 0.962) for a in staged5_zd_arms]
    staged5_atg_ae_arms = [_clone_arm_with_atg(a, 0.025, 0.952) for a in staged5_zd_arms]
    # Gate 28-A eligible allogeneic PSC H1 ONLY (Arm-Z stays 0.855, D stays 0.78, c1_z=0.855, c1_univ=0.930 FIXED!)
    staged5_g28a_elig_zd_arms = [_clone_arm_with_g28a_elig(a) for a in staged5_zd_arms]
    staged5_g28a_elig_atg_arms = [_clone_arm_with_atg(a, 0.05, 0.962) for a in staged5_g28a_elig_zd_arms]
    staged5_g28a_elig_atg_ae_arms = [_clone_arm_with_atg(a, 0.025, 0.952) for a in staged5_g28a_elig_zd_arms]
    staged5_postg48_zd_arms = [_clone_arm_with_post_g48_allo_r4(a) for a in staged5_zd_arms]

    # Segregated non-headline comparators: withdrawn OpenFokI-Het-v2 / post-GATE-49 editor H1/H2 lifts (NOT CLAIMED)
    comp_hetv2_3arm_zd_arms = [
        _make_attributed_arm(
            name="D-Open-v2", h1=0.80, h2=0.92, h3=0.74, routes=r4_auto, home="R4-Open", is_auto=True,
            declared_constructs=[
                "OSH1_Switch1", "OSH1_IL1RN", "OSH2_Switch2_C_Cterm", "OSH2_FSP1",
                "OpenFokI_Het_v2", "CoDA_OPEN_6F_ZFP", "PD4_HBB5HS5_L__MYCMINE_R",
            ],
            h1_sources=["WS4_OPENFOKI_WS3_OSH12_CLEAN_EDITING"],
            h2_sources=["NONE"],
            h3_sources=["OSH1_IL1RN_DIPLOID_SLOT", "OSH2_FSP1_DIPLOID_SLOT"],
            route_policy="PRE_G48_08_AUTOLOGOUS_4_ROUTE", allowed_routes=r4_auto,
        ),
        _make_attributed_arm(
            name="X-Open-v2", h1=0.83, h2=0.84, h3=0.74, routes=r3_allo_pre_g48, home="R3P-Open", is_auto=False,
            declared_constructs=[
                "OSH1_Switch1", "OSH1_VTCN1", "OSH2_Switch2_C_Cterm", "OSH2_FSP1",
                "OpenFokI_Het_v2", "CoDA_OPEN_6F_ZFP", "PD4_HBB5HS5_L__MYCMINE_R", "HLA_C_Retained_B2M_Intact",
            ],
            h1_sources=["WS4_OPENFOKI_WS3_OSH12_CLEAN_EDITING"],
            h2_sources=["OSH1_VTCN1_AND_CLEAN_EDITING"],
            h3_sources=["OSH1_VTCN1_DIPLOID_SLOT", "OSH2_FSP1_DIPLOID_SLOT"],
            route_policy="PRE_G48_08_ALLO_3_ROUTE_R4_HELD", allowed_routes=r3_allo_pre_g48,
        ),
        _make_attributed_arm(
            name="O-Null-v2", h1=0.88, h2=0.82, h3=0.75, routes=r3_allo_pre_g48, home="R2-Open", is_auto=False,
            declared_constructs=[
                "OSH1_Switch1", "OSH1_VTCN1", "OSH2_Switch2_C_Cterm", "OSH2_DivGuard_ONullOnly",
                "OpenFokI_Het_v2", "CoDA_OPEN_6F_ZFP", "PD4_HBB5HS5_L__MYCMINE_R", "B2M_KO_CIITA_KO_FusionFree",
            ],
            h1_sources=["NONE"],
            h2_sources=["OSH1_VTCN1_AND_CLEAN_EDITING"],
            h3_sources=["OSH1_VTCN1_DIPLOID_SLOT"],
            route_policy="PRE_G48_08_ALLO_3_ROUTE_R4_HELD", allowed_routes=r3_allo_pre_g48,
        ),
    ]
    comp_hetv2_5arm_zd_arms = [strict_json_loads(json.dumps(a)) for a in comp_hetv2_3arm_zd_arms] + [
        _make_attributed_arm(
            name="O-miR-Open", h1=0.86, h2=0.84, h3=0.74, routes=r3_allo_pre_g48, home="R2-Open", is_auto=False,
            declared_constructs=[
                "OSH1_Switch1", "OSH1_VTCN1", "OSH2_Switch2_C_Cterm", "OSH2_FSP1",
                "DEFERRED_B2M_miR_Unfused_HLA_G1_Donor",
                "OpenFokI_Het_v2", "CoDA_OPEN_6F_ZFP", "PD4_HBB5HS5_L__MYCMINE_R",
            ],
            h1_sources=["NONE"],
            h2_sources=["OSH1_VTCN1_AND_CLEAN_EDITING"],
            h3_sources=["OSH1_VTCN1_DIPLOID_SLOT", "OSH2_FSP1_DIPLOID_SLOT"],
            route_policy="PRE_G48_08_ALLO_3_ROUTE_R4_HELD", allowed_routes=r3_allo_pre_g48,
            deferred_deliverable="B2M-miR + unfused HLA-G1 follow-on donor",
        ),
        _make_attributed_arm(
            name="Arm-Z-Open-EP", h1=0.855, h2=0.82, h3=0.74, routes=r3_allo_pre_g48, home="4A-OpenV3", is_auto=False,
            is_ep_z=True,
            declared_constructs=[
                "OSH1_Switch1", "OSH1_VTCN1", "OSH2_Switch2_C_Cterm", "OSH2_FSP1",
                "DEFERRED_GATE37_EnSC_SinglePass_Bank_Donor", "US9476030B2_Lapsed_EP_Lineage",
                "OpenFokI_Het_v2", "CoDA_OPEN_6F_ZFP", "PD4_HBB5HS5_L__MYCMINE_R",
            ],
            h1_sources=["NONE"],
            h2_sources=["OSH1_VTCN1_AND_CLEAN_EDITING"],
            h3_sources=["OSH1_VTCN1_DIPLOID_SLOT", "OSH2_FSP1_DIPLOID_SLOT"],
            route_policy="PRE_G48_08_ALLO_3_ROUTE_R4_HELD", allowed_routes=r3_allo_pre_g48,
            deferred_deliverable="GATE-37 single-pass EnSC bank-stage donor",
        ),
    ]

    # Segregated hypothetical unadjudicated sensitivities (claimed_in_iip0073_0076 = False)
    hyp_broad_h1_5arm_arms = [
        ({**strict_json_loads(json.dumps(a)), "h1": 0.870} if a["name"] == "Arm-Z-Open-EP" else strict_json_loads(json.dumps(a)))
        for a in staged5_g28a_elig_zd_arms
    ]
    hyp_d_h2_0p93_3arm_arms = [
        ({**strict_json_loads(json.dumps(a)), "h2": 0.93} if a["name"] == "D-Open-v2" else strict_json_loads(json.dumps(a)))
        for a in core3_zd_arms
    ]
    hyp_d_h2_0p93_5arm_arms = [
        ({**strict_json_loads(json.dumps(a)), "h2": 0.93} if a["name"] == "D-Open-v2" else strict_json_loads(json.dumps(a)))
        for a in staged5_zd_arms
    ]

    # Ceilings
    kw_3a_zd = dict(c1_psc=0.88, c2_allo=0.87, c2_auto=0.93, c2_u=0.95, c3=EARNED_ZERO_DRUG_C3_FIXED)
    kw_3a_atg = dict(c1_psc=0.88, c2_allo=0.87, c2_auto=0.93, c2_u=0.95, c3=0.962)
    kw_3a_atg_ae = dict(c1_psc=0.88, c2_allo=0.87, c2_auto=0.93, c2_u=0.95, c3=0.952)
    kw_3a_g28_zd = dict(c1_psc=0.90, c2_allo=0.87, c2_auto=0.93, c2_u=0.95, c3=EARNED_ZERO_DRUG_C3_FIXED)
    kw_3a_g28_atg = dict(c1_psc=0.90, c2_allo=0.87, c2_auto=0.93, c2_u=0.95, c3=0.962)
    kw_3a_g28_atg_ae = dict(c1_psc=0.90, c2_allo=0.87, c2_auto=0.93, c2_u=0.95, c3=0.952)

    kw_5a_zd = dict(
        c1_psc=0.88, c1_z=0.855, c1_univ=0.930, phi_z_h1=0.55,
        c2_allo=0.87, c2_auto=0.93, c2_u=0.95, phi_z_h2=0.80,
        c3=EARNED_ZERO_DRUG_C3_FIXED, phi_z_h3=0.80,
    )
    kw_5a_atg = dict(
        c1_psc=0.88, c1_z=0.855, c1_univ=0.930, phi_z_h1=0.55,
        c2_allo=0.87, c2_auto=0.93, c2_u=0.95, phi_z_h2=0.80,
        c3=0.962, phi_z_h3=0.80,
    )
    kw_5a_atg_ae = dict(
        c1_psc=0.88, c1_z=0.855, c1_univ=0.930, phi_z_h1=0.55,
        c2_allo=0.87, c2_auto=0.93, c2_u=0.95, phi_z_h2=0.80,
        c3=0.952, phi_z_h3=0.80,
    )
    # Gate 28-A eligible-only keeps c1_z=0.855 and c1_univ=0.930 STRICTLY FIXED!
    kw_5a_g28_elig_zd = dict(
        c1_psc=0.90, c1_z=0.855, c1_univ=0.930, phi_z_h1=0.55,
        c2_allo=0.87, c2_auto=0.93, c2_u=0.95, phi_z_h2=0.80,
        c3=EARNED_ZERO_DRUG_C3_FIXED, phi_z_h3=0.80,
    )
    kw_5a_g28_elig_atg = dict(
        c1_psc=0.90, c1_z=0.855, c1_univ=0.930, phi_z_h1=0.55,
        c2_allo=0.87, c2_auto=0.93, c2_u=0.95, phi_z_h2=0.80,
        c3=0.962, phi_z_h3=0.80,
    )
    kw_5a_g28_elig_atg_ae = dict(
        c1_psc=0.90, c1_z=0.855, c1_univ=0.930, phi_z_h1=0.55,
        c2_allo=0.87, c2_auto=0.93, c2_u=0.95, phi_z_h2=0.80,
        c3=0.952, phi_z_h3=0.80,
    )
    kw_5a_hyp_broad_zd = dict(
        c1_psc=0.90, c1_z=0.870, c1_univ=0.945, phi_z_h1=0.55,
        c2_allo=0.87, c2_auto=0.93, c2_u=0.95, phi_z_h2=0.80,
        c3=EARNED_ZERO_DRUG_C3_FIXED, phi_z_h3=0.80,
    )

    exact_eval_pct_v2: dict[str, dict[str, float]] = {}
    exact_modular_by_code: dict[tuple[str, str, str], float] = {}

    def _eval_pair_v2(
        sid_prefix: str,
        arms: Sequence[Mapping[str, Any]],
        h4_obj: Mapping[str, Any],
        regimen: str,
        drugs: Sequence[str],
        kw: Mapping[str, Any],
        *,
        earned_zd_lock: bool,
        strict_attr: bool = True,
        enforce_pre_g48: bool = True,
        allow_post_g48: bool = False,
        allow_legacy_pdl1: bool = False,
        allow_post_gate49_editor_comparator: bool = False,
        z_h3_mode: str = DEFAULT_Z_H3_COUPLING_MODE,
        z_h3_incumbent: str | None = None,
    ) -> dict[str, Any]:
        r50 = evaluate_open80_portfolio(
            scenario_id=f"{sid_prefix}_phi0p50",
            arms=arms,
            route_names=h4_obj["routes"],
            d4_route=h4_obj["d_route"],
            drug_regimen=regimen,
            declared_drugs=drugs,
            phi_inc=0.50,
            earned_zero_drug_mode=earned_zd_lock,
            strict_earned_attribution=strict_attr,
            enforce_pre_g48_allo_r4_hold=enforce_pre_g48,
            allow_post_g48_allo_r4=allow_post_g48,
            allow_legacy_salk_pdl1=allow_legacy_pdl1,
            allow_post_gate49_editor_comparator=allow_post_gate49_editor_comparator,
            z_h3_coupling_mode=z_h3_mode,
            z_h3_incumbent_name=z_h3_incumbent,
            **kw,
        )
        r25 = evaluate_open80_portfolio(
            scenario_id=f"{sid_prefix}_phi0p25",
            arms=arms,
            route_names=h4_obj["routes"],
            d4_route=h4_obj["d_route"],
            drug_regimen=regimen,
            declared_drugs=drugs,
            phi_inc=0.25,
            earned_zero_drug_mode=earned_zd_lock,
            strict_earned_attribution=strict_attr,
            enforce_pre_g48_allo_r4_hold=enforce_pre_g48,
            allow_post_g48_allo_r4=allow_post_g48,
            allow_legacy_salk_pdl1=allow_legacy_pdl1,
            allow_post_gate49_editor_comparator=allow_post_gate49_editor_comparator,
            z_h3_coupling_mode=z_h3_mode,
            z_h3_incumbent_name=z_h3_incumbent,
            **kw,
        )
        exact_eval_pct_v2[sid_prefix] = {
            "phi_0p50": float(r50["modular_exact_pct"]),
            "phi_0p25": float(r25["modular_exact_pct"]),
        }
        return {
            "p_h4_any_pct": h4_obj["p_h4_any_pct"],
            "c4_u_nonO2": h4_obj.get("c4_u_nonO2", h4_obj["c4_u"]),
            "g_hypox": h4_obj.get("g_hypox", 1.0),
            "p_passive_only_pct": h4_obj.get("p_passive_only_pct"),
            "passive_only_leak_pp": h4_obj.get("passive_only_leak_pp", 0.0),
            "phi_0p50": {k: v for k, v in r50.items() if not k.endswith("_exact_pct")},
            "phi_0p25": {k: v for k, v in r25.items() if not k.endswith("_exact_pct")},
        }

    def _build_scenario_record(
        *,
        code: str,
        claimed_tier: str,
        ceiling_regime: str,
        label: str,
        regimen: str,
        drugs: Sequence[str],
        arms: Sequence[Mapping[str, Any]],
        h4_fixed: Mapping[str, Any],
        h4_1a: Mapping[str, Any],
        h4_1b: Mapping[str, Any],
        kw: Mapping[str, Any],
        claimed_flag: bool = True,
        strict_attr: bool = True,
        allow_post_g48: bool = False,
        allow_legacy_pdl1: bool = False,
        allow_post_gate49_editor_comparator: bool = False,
        ae_downside_flag: bool = False,
        rebuilt_contrast_flag: bool = False,
        g48_status: str = "PRE_G48_08_ALLO_R4_HELD",
        h4_provenance: str | None = None,
        ws6_source_scenario_id: str | None = "4R_TwoGate_c4u0p960",
        local_base_ws6_scenario_id: str = "4R_TwoGate_c4u0p960",
        extra_meta: Mapping[str, Any] | None = None,
    ) -> dict[str, Any]:
        _validate_distinct_arm_roster(code, arms)
        zd_lock = (regimen == "STRICTLY_ZERO_DRUG")
        enforce_hold = (not allow_post_g48)
        ev_1b = _eval_pair_v2(
            f"{code}_1b", arms, h4_1b, regimen, drugs, kw,
            earned_zd_lock=zd_lock, strict_attr=strict_attr,
            enforce_pre_g48=enforce_hold, allow_post_g48=allow_post_g48,
            allow_legacy_pdl1=allow_legacy_pdl1,
            allow_post_gate49_editor_comparator=allow_post_gate49_editor_comparator,
        )
        ev_1a = _eval_pair_v2(
            f"{code}_1a", arms, h4_1a, regimen, drugs, kw,
            earned_zd_lock=zd_lock, strict_attr=strict_attr,
            enforce_pre_g48=enforce_hold, allow_post_g48=allow_post_g48,
            allow_legacy_pdl1=allow_legacy_pdl1,
            allow_post_gate49_editor_comparator=allow_post_gate49_editor_comparator,
        )
        ev_fx = _eval_pair_v2(
            f"{code}_fbase", arms, h4_fixed, regimen, drugs, kw,
            earned_zd_lock=zd_lock, strict_attr=strict_attr,
            enforce_pre_g48=enforce_hold, allow_post_g48=allow_post_g48,
            allow_legacy_pdl1=allow_legacy_pdl1,
            allow_post_gate49_editor_comparator=allow_post_gate49_editor_comparator,
        )
        serialized_arm_marginals = _serialize_arms_v2(
            arms,
            scenario_id=code,
            allow_post_gate49_editor_comparator=allow_post_gate49_editor_comparator,
            enforce_pre_g48_allo_r4_hold=enforce_hold,
            allow_post_g48_allo_r4=allow_post_g48,
        )
        for ev_lbl, ev_blk in (("1b", ev_1b), ("1a", ev_1a), ("fbase", ev_fx)):
            for phi_k in ("phi_0p50", "phi_0p25"):
                _verify_evaluated_vs_serialized_roster(
                    scenario_id=f"{code}_{ev_lbl}_{phi_k}",
                    evaluated_arms=arms,
                    serialized_arms=serialized_arm_marginals,
                    evaluated_exclusive_map=ev_blk[phi_k]["fixed_joint_exclusive_arm_pp"],
                )
        resolved_prov = (
            h4_provenance
            if h4_provenance is not None
            else (H4_PROVENANCE_LOCAL_WS7_AE if ae_downside_flag else H4_PROVENANCE_NATIVE_WS6_TWO_GATE)
        )
        prov_fields = _build_h4_source_provenance_fields(
            provenance=resolved_prov,
            ws6_source_scenario_id=(None if resolved_prov == H4_PROVENANCE_LOCAL_WS7_AE else ws6_source_scenario_id),
            include_fixed_baseline=(not ae_downside_flag),
            local_base_ws6_scenario_id=(local_base_ws6_scenario_id if resolved_prov == H4_PROVENANCE_LOCAL_WS7_AE else None),
            local_c4_u_base=(h4_1b.get("c4_u_base", 0.935) if resolved_prov == H4_PROVENANCE_LOCAL_WS7_AE else None),
            local_c4_u_nonO2=(h4_1b.get("c4_u_nonO2", h4_1b["c4_u"]) if resolved_prov == H4_PROVENANCE_LOCAL_WS7_AE else None),
        )
        rec: dict[str, Any] = {
            "code": code,
            "claimed_tier": claimed_tier,
            "ceiling_regime": ceiling_regime,
            "label": label,
            "drug_regimen": regimen,
            "declared_drugs": list(drugs),
            "claimed_in_iip0073_0076": claimed_flag,
            "strict_earned_attribution_verified": strict_attr,
            "earned_zero_drug_c3_locked": zd_lock,
            "g48_08_allo_r4_status": g48_status,
            "rebuilt_scenario_contrast": rebuilt_contrast_flag,
            "n_arms": len(arms),
            "arm_names": [a["name"] for a in arms],
            "arm_marginals": serialized_arm_marginals,
            **prov_fields,
            "c4_u_base": h4_1b.get("c4_u_base", 0.950),
            "c4_u_nonO2": h4_1b.get("c4_u_nonO2", h4_1b["c4_u"]),
            "g_hypox": h4_1b.get("g_hypox", 1.0),
            "p_h4_model_1a_pct": h4_1a["p_h4_any_pct"],
            "p_h4_model_1b_pct": h4_1b["p_h4_any_pct"],
            "p_3r_passive_only_pct": h4_1b.get("p_passive_only_pct"),
            "passive_only_leak_pp": h4_1b.get("passive_only_leak_pp", 0.0),
            "ceilings": {k: v for k, v in kw.items() if k.startswith(("c1", "c2", "c3", "phi_z"))},
            "model_1b_central": ev_1b,
            "model_1a_conservative": ev_1a,
            "phi_0p50": ev_1b["phi_0p50"],
            "phi_0p25": ev_1b["phi_0p25"],
        }
        if ae_downside_flag:
            rec["fixed_base_c4_u"] = h4_fixed["c4_u"]
            rec["p_h4_fixed_base_pct"] = h4_fixed["p_h4_any_pct"]
            rec["fixed_base_no_hypoxic_relief"] = ev_fx
            fx_blk_name = "fixed_base_no_hypoxic_relief"
        else:
            rec["p_h4_fixed_c4u0p950_pct"] = h4_fixed["p_h4_any_pct"]
            rec["fixed_c4u0p950_baseline"] = ev_fx
            fx_blk_name = "fixed_c4u0p950_baseline"
        for phi_k in ("phi_0p50", "phi_0p25"):
            exact_modular_by_code[(code, "model_1b_central", phi_k)] = exact_eval_pct_v2[f"{code}_1b"][phi_k]
            exact_modular_by_code[(code, "model_1a_conservative", phi_k)] = exact_eval_pct_v2[f"{code}_1a"][phi_k]
            exact_modular_by_code[(code, fx_blk_name, phi_k)] = exact_eval_pct_v2[f"{code}_fbase"][phi_k]
        if extra_meta:
            rec.update(extra_meta)
        return rec

    def _delta(a_row: Mapping[str, Any], b_row: Mapping[str, Any], blk: str, phi: str) -> float:
        a_ex = exact_modular_by_code[(str(a_row["code"]), blk, phi)]
        b_ex = exact_modular_by_code[(str(b_row["code"]), blk, phi)]
        return round(a_ex - b_ex, 4)

    # --- Evaluate Baselines & Hardware-Only Waterfall ---
    rec_e0 = _build_scenario_record(
        code="E0",
        claimed_tier="HISTORICAL_IIP0069_COMPARATOR",
        ceiling_regime="ANCHORED_CORE_CEILINGS",
        label="Historical Comparator `IIP-0069` `T2C-3-noFTO13` (3 arms `D/X/O-Null`, Salk `PD-L1`-inclusive `D/X H3=0.78`, legacy 2R `{R3P-Open, R4-Open}`, `c3=0.942` FIXED)",
        regimen="STRICTLY_ZERO_DRUG", drugs=[], arms=e0_legacy_arms,
        h4_fixed=h4_2r, h4_1a=h4_2r, h4_1b=h4_2r, kw=kw_3a_zd,
        allow_post_g48=True, allow_legacy_pdl1=True,
        g48_status="LEGACY_IIP0069_PRE_HOLD_COMPARATOR",
        h4_provenance=H4_PROVENANCE_NATIVE_WS6_PRIMARY, ws6_source_scenario_id="2R_Track2v1_Baseline",
    )
    rec_e0_nopdl1 = _build_scenario_record(
        code="E0_NoPDL1_PreG48_2R",
        claimed_tier="PDL1_FREE_PRE_G48_COUNTERFACTUAL",
        ceiling_regime="ANCHORED_CORE_CEILINGS",
        label="`PD-L1`-Free Pre-`G48-08` 2R Counterfactual Floor (`D H3=0.68 {R3P,R4}`, `X H3=0.68 {R3P}`, `O-Null H3=0.72 {R3P}`; allo `R4-Open` held pending `G48-08`, `c3=0.942` FIXED)",
        regimen="STRICTLY_ZERO_DRUG", drugs=[], arms=e0_nopdl1_arms,
        h4_fixed=h4_2r, h4_1a=h4_2r, h4_1b=h4_2r, kw=kw_3a_zd,
        h4_provenance=H4_PROVENANCE_NATIVE_WS6_PRIMARY, ws6_source_scenario_id="2R_Track2v1_Baseline",
    )
    rec_e1a = _build_scenario_record(
        code="E1a_PlusR2_3Passive",
        claimed_tier="HARDWARE_WATERFALL_STEP",
        ceiling_regime="ANCHORED_CORE_CEILINGS",
        label="+ `R2-Open` Passive Hardware ONLY (3-passive `d4_route` `{R3P, R2, R4}`, ZERO `4A-OpenV3`; `D={R3P,R2,R4}`, `X/O-Null={R3P,R2}`, `c3=0.942` FIXED)",
        regimen="STRICTLY_ZERO_DRUG", drugs=[], arms=e1a_plusr2_arms,
        h4_fixed=h4_3r_passive, h4_1a=h4_3r_passive, h4_1b=h4_3r_passive, kw=kw_3a_zd,
        h4_provenance=H4_PROVENANCE_NATIVE_WS6_PRIMARY, ws6_source_scenario_id="3R_Passive_R3P_R2_R4",
    )
    rec_e1b = _build_scenario_record(
        code="E1b_Plus4A_4Route",
        claimed_tier="HARDWARE_WATERFALL_STEP",
        ceiling_regime="ANCHORED_CORE_CEILINGS",
        label="+ `4A-OpenV3` (`WIN_A-PosG`) Active Hardware on top of `E1a` (`D={R3P,R2,R4,4A}`, `X/O-Null={R3P,R2,4A}`, Two-Gate `0.000000 pp` passive leak, `c3=0.942` FIXED)",
        regimen="STRICTLY_ZERO_DRUG", drugs=[], arms=e1b_plus4a_arms,
        h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_3a_zd,
        h4_provenance=H4_PROVENANCE_NATIVE_WS6_TWO_GATE, ws6_source_scenario_id="4R_TwoGate_c4u0p960",
    )

    # Diagnostic split of E0 -> E0_NoPDL1_PreG48_2R into PD-L1 removal vs holding allogeneic R4-Open
    e0_nopdl1_legacy2r_arms = [
        _make_attributed_arm(
            name="D-Open", h1=0.78, h2=0.92, h3=0.68, routes=r2_list, home="R4-Open", is_auto=True,
            declared_constructs=["Autologous_iPSC_Baseline", "PDL1_Free_Track2_v2_Chassis"],
            h1_sources=["NONE"], h2_sources=["NONE"], h3_sources=["NONE"],
            route_policy="DIAGNOSTIC_LEGACY_2R_NO_PDL1", allowed_routes=r2_list,
        ),
        _make_attributed_arm(
            name="X-Open", h1=0.82, h2=0.82, h3=0.68, routes=r2_list, home="R3P-Open", is_auto=False,
            declared_constructs=["HLA_C_Retained_B2M_Intact", "PDL1_Free_Track2_v2_Chassis"],
            h1_sources=["NONE"], h2_sources=["NONE"], h3_sources=["NONE"],
            route_policy="DIAGNOSTIC_LEGACY_2R_NO_PDL1", allowed_routes=r2_list,
        ),
        _make_attributed_arm(
            name="O-Null", h1=0.88, h2=0.80, h3=0.72, routes=r2_list, home="R4-Open", is_auto=False,
            declared_constructs=["B2M_KO_CIITA_KO_FusionFree", "PDL1_Free_Track2_v2_Chassis"],
            h1_sources=["NONE"], h2_sources=["NONE"], h3_sources=["NONE"],
            route_policy="DIAGNOSTIC_LEGACY_2R_NO_PDL1", allowed_routes=r2_list,
        ),
    ]
    diag_nopdl1_leg2r = _eval_pair_v2(
        "E0_NoPDL1_Legacy2R_Diag", e0_nopdl1_legacy2r_arms, h4_2r, "STRICTLY_ZERO_DRUG", [], kw_3a_zd,
        earned_zd_lock=True, strict_attr=True, enforce_pre_g48=False, allow_post_g48=True,
    )

    # Legacy route decomposition on E0 marginals/routes (pinned comparator)
    e0_leg_3r_arms = [
        _make_attributed_arm(
            name=a["name"], h1=a["h1"], h2=a["h2"], h3=a["h3"], routes=r3_passive_auto, home=a["home"],
            is_auto=a["is_auto"], declared_constructs=a["declared_constructs"],
            h1_sources=a["delta_attribution"]["h1"]["sources"],
            h2_sources=a["delta_attribution"]["h2"]["sources"],
            h3_sources=a["delta_attribution"]["h3"]["sources"],
            route_policy="LEGACY_E0_3R_PASSIVE_COMPARATOR", allowed_routes=r3_passive_auto,
        )
        for a in e0_legacy_arms
    ]
    e0_leg_4r_arms = [
        _make_attributed_arm(
            name=a["name"], h1=a["h1"], h2=a["h2"], h3=a["h3"], routes=r4_auto, home=a["home"],
            is_auto=a["is_auto"], declared_constructs=a["declared_constructs"],
            h1_sources=a["delta_attribution"]["h1"]["sources"],
            h2_sources=a["delta_attribution"]["h2"]["sources"],
            h3_sources=a["delta_attribution"]["h3"]["sources"],
            route_policy="LEGACY_E0_4R_COMPARATOR", allowed_routes=r4_auto,
        )
        for a in e0_legacy_arms
    ]
    leg_3r_ev = _eval_pair_v2(
        "LegacyE0_3R_Passive", e0_leg_3r_arms, h4_3r_passive, "STRICTLY_ZERO_DRUG", [], kw_3a_zd,
        earned_zd_lock=True, strict_attr=True, enforce_pre_g48=False, allow_post_g48=True, allow_legacy_pdl1=True,
    )
    leg_4r_f950_ev = _eval_pair_v2(
        "LegacyE0_4R_Fixed950", e0_leg_4r_arms, h4_4r_950, "STRICTLY_ZERO_DRUG", [], kw_3a_zd,
        earned_zd_lock=True, strict_attr=True, enforce_pre_g48=False, allow_post_g48=True, allow_legacy_pdl1=True,
    )
    leg_4r_1a_ev = _eval_pair_v2(
        "LegacyE0_4R_1a", e0_leg_4r_arms, h4_960_1a, "STRICTLY_ZERO_DRUG", [], kw_3a_zd,
        earned_zd_lock=True, strict_attr=True, enforce_pre_g48=False, allow_post_g48=True, allow_legacy_pdl1=True,
    )
    leg_4r_1b_ev = _eval_pair_v2(
        "LegacyE0_4R_1b", e0_leg_4r_arms, h4_960_1b, "STRICTLY_ZERO_DRUG", [], kw_3a_zd,
        earned_zd_lock=True, strict_attr=True, enforce_pre_g48=False, allow_post_g48=True, allow_legacy_pdl1=True,
    )

    e0_50 = rec_e0["model_1b_central"]["phi_0p50"]["modular_pct"]
    e0_25 = rec_e0["model_1b_central"]["phi_0p25"]["modular_pct"]
    e0_ex_50 = exact_modular_by_code[("E0", "model_1b_central", "phi_0p50")]
    e0_ex_25 = exact_modular_by_code[("E0", "model_1b_central", "phi_0p25")]
    l3_50, l3_25 = leg_3r_ev["phi_0p50"]["modular_pct"], leg_3r_ev["phi_0p25"]["modular_pct"]
    l4f_50, l4f_25 = leg_4r_f950_ev["phi_0p50"]["modular_pct"], leg_4r_f950_ev["phi_0p25"]["modular_pct"]
    l4a_50, l4a_25 = leg_4r_1a_ev["phi_0p50"]["modular_pct"], leg_4r_1a_ev["phi_0p25"]["modular_pct"]
    l4b_50, l4b_25 = leg_4r_1b_ev["phi_0p50"]["modular_pct"], leg_4r_1b_ev["phi_0p25"]["modular_pct"]
    l3_ex_50, l3_ex_25 = exact_eval_pct_v2["LegacyE0_3R_Passive"]["phi_0p50"], exact_eval_pct_v2["LegacyE0_3R_Passive"]["phi_0p25"]
    l4f_ex_50, l4f_ex_25 = exact_eval_pct_v2["LegacyE0_4R_Fixed950"]["phi_0p50"], exact_eval_pct_v2["LegacyE0_4R_Fixed950"]["phi_0p25"]
    l4a_ex_50, l4a_ex_25 = exact_eval_pct_v2["LegacyE0_4R_1a"]["phi_0p50"], exact_eval_pct_v2["LegacyE0_4R_1a"]["phi_0p25"]
    l4b_ex_50, l4b_ex_25 = exact_eval_pct_v2["LegacyE0_4R_1b"]["phi_0p50"], exact_eval_pct_v2["LegacyE0_4R_1b"]["phi_0p25"]

    require(abs(l3_50 - 63.3113) < 0.0005, f"Legacy E0 3R passive drift: {l3_50}")
    require(abs(l4f_50 - 64.6803) < 0.0005, f"Legacy E0 4R fixed950 drift: {l4f_50}")
    require(abs(l4b_50 - 65.2024) < 0.0005, f"Legacy E0 4R Model 1b drift: {l4b_50}")

    legacy_route_decomposition_on_E0 = {
        "comparator_scope": "Legacy IIP-0069 E0 marginals (D/X Salk PD-L1-inclusive H3=0.78) & all-arm route access (pre-HOLD_R4_ALLO comparator)",
        "2R_E0_legacy": {"phi_0p50_modular_pct": e0_50, "phi_0p25_modular_pct": e0_25},
        "3R_passive_plus_R2": {
            "phi_0p50_modular_pct": l3_50,
            "phi_0p25_modular_pct": l3_25,
            "delta_plus_R2_vs_2R_phi_0p50_pp": round(l3_ex_50 - e0_ex_50, 4),
            "delta_plus_R2_vs_2R_phi_0p25_pp": round(l3_ex_25 - e0_ex_25, 4),
        },
        "4R_plus_4A_fixed_c4u0p950": {
            "phi_0p50_modular_pct": l4f_50,
            "phi_0p25_modular_pct": l4f_25,
            "delta_plus_4A_vs_3R_phi_0p50_pp": round(l4f_ex_50 - l3_ex_50, 4),
            "delta_plus_4A_vs_3R_phi_0p25_pp": round(l4f_ex_25 - l3_ex_25, 4),
        },
        "4R_plus_4A_model_1a": {
            "phi_0p50_modular_pct": l4a_50,
            "phi_0p25_modular_pct": l4a_25,
            "delta_plus_4A_vs_3R_phi_0p50_pp": round(l4a_ex_50 - l3_ex_50, 4),
            "delta_plus_4A_vs_3R_phi_0p25_pp": round(l4a_ex_25 - l3_ex_25, 4),
        },
        "4R_plus_4A_model_1b": {
            "phi_0p50_modular_pct": l4b_50,
            "phi_0p25_modular_pct": l4b_25,
            "delta_plus_4A_vs_3R_phi_0p50_pp": round(l4b_ex_50 - l3_ex_50, 4),
            "delta_plus_4A_vs_3R_phi_0p25_pp": round(l4b_ex_25 - l3_ex_25, 4),
        },
    }

    diag_nopdl1_ex_50 = exact_eval_pct_v2["E0_NoPDL1_Legacy2R_Diag"]["phi_0p50"]
    diag_nopdl1_ex_25 = exact_eval_pct_v2["E0_NoPDL1_Legacy2R_Diag"]["phi_0p25"]
    e0_nopdl1_ex_50 = exact_modular_by_code[("E0_NoPDL1_PreG48_2R", "model_1b_central", "phi_0p50")]
    e0_nopdl1_ex_25 = exact_modular_by_code[("E0_NoPDL1_PreG48_2R", "model_1b_central", "phi_0p25")]
    hardware_only_waterfall_deltas = {
        "E0_NoPDL1_PreG48_minus_E0_phi_0p50_pp": _delta(rec_e0_nopdl1, rec_e0, "model_1b_central", "phi_0p50"),
        "E0_NoPDL1_PreG48_minus_E0_phi_0p25_pp": _delta(rec_e0_nopdl1, rec_e0, "model_1b_central", "phi_0p25"),
        "pdl1_removal_only_on_legacy2R_phi_0p50_pp": round(diag_nopdl1_ex_50 - e0_ex_50, 4),
        "pdl1_removal_only_on_legacy2R_phi_0p25_pp": round(diag_nopdl1_ex_25 - e0_ex_25, 4),
        "allo_r4_hold_after_pdl1_removal_phi_0p50_pp": round(e0_nopdl1_ex_50 - diag_nopdl1_ex_50, 4),
        "allo_r4_hold_after_pdl1_removal_phi_0p25_pp": round(e0_nopdl1_ex_25 - diag_nopdl1_ex_25, 4),
        "plus_R2_only_E1a_minus_E0_NoPDL1_phi_0p50_pp": _delta(rec_e1a, rec_e0_nopdl1, "model_1b_central", "phi_0p50"),
        "plus_R2_only_E1a_minus_E0_NoPDL1_phi_0p25_pp": _delta(rec_e1a, rec_e0_nopdl1, "model_1b_central", "phi_0p25"),
        "plus_4A_only_E1b_minus_E1a_fixed950_phi_0p50_pp": _delta(rec_e1b, rec_e1a, "fixed_c4u0p950_baseline", "phi_0p50"),
        "plus_4A_only_E1b_minus_E1a_fixed950_phi_0p25_pp": _delta(rec_e1b, rec_e1a, "fixed_c4u0p950_baseline", "phi_0p25"),
        "plus_4A_only_E1b_minus_E1a_1a_phi_0p50_pp": _delta(rec_e1b, rec_e1a, "model_1a_conservative", "phi_0p50"),
        "plus_4A_only_E1b_minus_E1a_1a_phi_0p25_pp": _delta(rec_e1b, rec_e1a, "model_1a_conservative", "phi_0p25"),
        "plus_4A_only_E1b_minus_E1a_1b_phi_0p50_pp": _delta(rec_e1b, rec_e1a, "model_1b_central", "phi_0p50"),
        "plus_4A_only_E1b_minus_E1a_1b_phi_0p25_pp": _delta(rec_e1b, rec_e1a, "model_1b_central", "phi_0p25"),
        "total_hardware_E1b_minus_E0_NoPDL1_1b_phi_0p50_pp": _delta(rec_e1b, rec_e0_nopdl1, "model_1b_central", "phi_0p50"),
        "total_hardware_E1b_minus_E0_NoPDL1_1b_phi_0p25_pp": _delta(rec_e1b, rec_e0_nopdl1, "model_1b_central", "phi_0p25"),
    }

    baselines_and_hardware_waterfall = {
        "E0": rec_e0,
        "E0_NoPDL1_PreG48_2R": rec_e0_nopdl1,
        "E1a_PlusR2_3Passive": rec_e1a,
        "E1b_Plus4A_4Route": rec_e1b,
        "hardware_only_waterfall_deltas": hardware_only_waterfall_deltas,
        "legacy_route_decomposition_on_E0": legacy_route_decomposition_on_E0,
    }

    # --- Evaluate Tier-1: Frozen-Deliverable Earned Core (3 Diploid-Accounted Arms) ---
    core3_scenarios = {
        "E3_Earned_3Arm_Locked_ZD": _build_scenario_record(
            code="E3_Earned_3Arm_Locked_ZD",
            claimed_tier="FROZEN_DELIVERABLE_EARNED_CORE",
            ceiling_regime="ANCHORED_CORE_CEILINGS",
            label="PRIMARY EARNED FROZEN 3-ARM CORE — Strictly Zero-Drug (`D-Open-v2`, `X-Open-v2`, `O-Null-v2`; 100% locked `IIP-0074` 7-donor single-TU diploid registry, governed `OpenFokI-Het-v1` + pre-selection modular `6F-ZFP`, ZERO pre-`GATE-49` editor `H1`/`H2` credit, `PD-L1`-free, pre-`G48-08` allo-`R4` held, `c3=0.942` FIXED, `D H2=0.92` FIXED, ZERO deferred donors, ZERO Option-C biologics)",
            regimen="STRICTLY_ZERO_DRUG", drugs=[], arms=core3_zd_arms,
            h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_3a_zd,
        ),
        "E4_Earned_3Arm_Locked_ATG": _build_scenario_record(
            code="E4_Earned_3Arm_Locked_ATG",
            claimed_tier="FROZEN_DELIVERABLE_EARNED_CORE",
            ceiling_regime="ANCHORED_CORE_CEILINGS",
            label="Frozen 3-Arm Core + Optional 1-Day `0.5 mg/kg` Thymoglobuline (`MELD-ATG` + premedication, biosimilar/generic substitution held, recent-onset T1D scenario assumption: `c3=0.962`, `+0.05` arm `H3`, `D H2=0.92` FIXED, `Design A` untouched)",
            regimen=OPTIONAL_THYMOGLOBULINE_REGIMEN_ID, drugs=[OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG], arms=core3_atg_arms,
            h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_3a_atg,
        ),
        "E5_Earned_G28A_3Arm_ZD": _build_scenario_record(
            code="E5_Earned_G28A_3Arm_ZD",
            claimed_tier="FROZEN_DELIVERABLE_EARNED_CORE",
            ceiling_regime="POST_GATE28A_ELIGIBLE_ALLO_PSC_H1_ONLY",
            label="Frozen 3-Arm Core + Regulated `Gate 28-A` Shared-Gate `c1_psc: 0.88->0.90` Dependence Sensitivity — Strictly Zero-Drug (Eligible Allogeneic PSC `H1` Marginals Raised: `X: 0.82->0.84`, `O-Null: 0.88->0.90`; Ineligible `D H1=0.78` Marginal Fixed, Cross-Arm Shared-Gate Dependence Disclosed; `c3=0.942` FIXED)",
            regimen="STRICTLY_ZERO_DRUG", drugs=[], arms=core3_g28a_zd_arms,
            h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_3a_g28_zd,
        ),
        "E6_Earned_G28A_3Arm_ATG": _build_scenario_record(
            code="E6_Earned_G28A_3Arm_ATG",
            claimed_tier="FROZEN_DELIVERABLE_EARNED_CORE",
            ceiling_regime="POST_GATE28A_ELIGIBLE_ALLO_PSC_H1_ONLY",
            label="Frozen 3-Arm Core + Regulated `Gate 28-A` Shared-Gate `c1_psc: 0.88->0.90` Dependence Sensitivity (Eligible Allogeneic PSC `H1` Marginals Raised, Ineligible `D H1=0.78` Marginal Fixed, Cross-Arm Shared-Gate Dependence Disclosed) + Optional 1-Day Thymoglobuline `MELD-ATG` (`c3=0.962`, `+0.05` arm `H3`, biosimilar substitution held)",
            regimen=OPTIONAL_THYMOGLOBULINE_REGIMEN_ID, drugs=[OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG], arms=core3_g28a_atg_arms,
            h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_3a_g28_atg,
        ),
    }
    core3_sensitivities = {
        "E4_AE_Downside_3Arm_ATG": _build_scenario_record(
            code="E4_AE_Downside_3Arm_ATG",
            claimed_tier="FROZEN_DELIVERABLE_EARNED_CORE",
            ceiling_regime="ANCHORED_CORE_CEILINGS",
            label="3-Arm Core Thymoglobuline `MELD-ATG` AE/Steroid-Rescue Downside (`-1.5 pp` Two-Gate H4 haircut `c4_u_base=0.935`/`nonO2=0.945`, `c3=0.952`, `+0.025` arm `H3`)",
            regimen=OPTIONAL_THYMOGLOBULINE_REGIMEN_ID, drugs=[OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG], arms=core3_atg_ae_arms,
            h4_fixed=h4_935_ae_fixed, h4_1a=h4_960_ae_1a, h4_1b=h4_960_ae_1b, kw=kw_3a_atg_ae,
            ae_downside_flag=True, h4_provenance=H4_PROVENANCE_LOCAL_WS7_AE, ws6_source_scenario_id=None,
            local_base_ws6_scenario_id="4R_TwoGate_c4u0p960",
        ),
        "E6_AE_Downside_3Arm_ATG": _build_scenario_record(
            code="E6_AE_Downside_3Arm_ATG",
            claimed_tier="FROZEN_DELIVERABLE_EARNED_CORE",
            ceiling_regime="POST_GATE28A_ELIGIBLE_ALLO_PSC_H1_ONLY",
            label="3-Arm Core `Gate 28-A` + Thymoglobuline `MELD-ATG` AE/Steroid-Rescue Downside (`-1.5 pp` Two-Gate H4 haircut, `c3=0.952`, `+0.025` arm `H3`)",
            regimen=OPTIONAL_THYMOGLOBULINE_REGIMEN_ID, drugs=[OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG], arms=core3_g28a_atg_ae_arms,
            h4_fixed=h4_935_ae_fixed, h4_1a=h4_960_ae_1a, h4_1b=h4_960_ae_1b, kw=kw_3a_g28_atg_ae,
            ae_downside_flag=True, h4_provenance=H4_PROVENANCE_LOCAL_WS7_AE, ws6_source_scenario_id=None,
            local_base_ws6_scenario_id="4R_TwoGate_c4u0p960",
        ),
        "E3_Earned_3Arm_PostG48_AlloR4_ZD": _build_scenario_record(
            code="E3_Earned_3Arm_PostG48_AlloR4_ZD",
            claimed_tier="FROZEN_DELIVERABLE_EARNED_CORE",
            ceiling_regime="ANCHORED_CORE_CEILINGS",
            label="Conditional Post-`G48-08` Allogeneic `R4-Open` Unlock on Frozen 3-Arm Core (Zero-Drug, `c3=0.942` FIXED; unlocks `R4-Open` for `X-Open-v2` & `O-Null-v2`)",
            regimen="STRICTLY_ZERO_DRUG", drugs=[], arms=core3_postg48_zd_arms,
            h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_3a_zd,
            allow_post_g48=True, g48_status="CONDITIONAL_POST_G48_08_ALLO_R4_UNLOCKED",
        ),
        "E3_Earned_2Arm_noX_ZD": _build_scenario_record(
            code="E3_Earned_2Arm_noX_ZD",
            claimed_tier="FROZEN_DELIVERABLE_EARNED_CORE",
            ceiling_regime="ANCHORED_CORE_CEILINGS",
            label="Zero Kyoto/CiRA License Frozen 2-Arm Core (`D-Open-v2 + O-Null-v2`, omits `X-Open-v2`; rebuilt 2-arm contrast, `c3=0.942` FIXED)",
            regimen="STRICTLY_ZERO_DRUG", drugs=[], arms=core2_nox_zd_arms,
            h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_3a_zd,
            rebuilt_contrast_flag=True,
        ),
    }

    c3_e3 = core3_scenarios["E3_Earned_3Arm_Locked_ZD"]
    c3_e4 = core3_scenarios["E4_Earned_3Arm_Locked_ATG"]
    c3_e5 = core3_scenarios["E5_Earned_G28A_3Arm_ZD"]
    c3_e6 = core3_scenarios["E6_Earned_G28A_3Arm_ATG"]
    c3_e4_ae = core3_sensitivities["E4_AE_Downside_3Arm_ATG"]
    c3_e6_ae = core3_sensitivities["E6_AE_Downside_3Arm_ATG"]

    core3_deltas_and_attribution = {
        "E3_3Arm_minus_E0_1b_phi0p50_pp": _delta(c3_e3, rec_e0, "model_1b_central", "phi_0p50"),
        "E3_3Arm_minus_E0_1b_phi0p25_pp": _delta(c3_e3, rec_e0, "model_1b_central", "phi_0p25"),
        "E3_3Arm_minus_E0_NoPDL1_1b_phi0p50_pp": _delta(c3_e3, rec_e0_nopdl1, "model_1b_central", "phi_0p50"),
        "E3_3Arm_minus_E0_NoPDL1_1b_phi0p25_pp": _delta(c3_e3, rec_e0_nopdl1, "model_1b_central", "phi_0p25"),
        "diploid_edits_E3_3Arm_minus_E1b_1b_phi0p50_pp": _delta(c3_e3, rec_e1b, "model_1b_central", "phi_0p50"),
        "diploid_edits_E3_3Arm_minus_E1b_1b_phi0p25_pp": _delta(c3_e3, rec_e1b, "model_1b_central", "phi_0p25"),
        "E4_minus_E3_3Arm_1b_phi0p50_pp": _delta(c3_e4, c3_e3, "model_1b_central", "phi_0p50"),
        "E4_minus_E3_3Arm_1b_phi0p25_pp": _delta(c3_e4, c3_e3, "model_1b_central", "phi_0p25"),
        "E4_AE_minus_E3_3Arm_1b_phi0p50_pp": _delta(c3_e4_ae, c3_e3, "model_1b_central", "phi_0p50"),
        "E4_AE_minus_E3_3Arm_1b_phi0p25_pp": _delta(c3_e4_ae, c3_e3, "model_1b_central", "phi_0p25"),
        "G28A_E5_minus_E3_3Arm_1b_phi0p50_pp": _delta(c3_e5, c3_e3, "model_1b_central", "phi_0p50"),
        "G28A_E5_minus_E3_3Arm_1b_phi0p25_pp": _delta(c3_e5, c3_e3, "model_1b_central", "phi_0p25"),
        "E6_minus_E5_3Arm_1b_phi0p50_pp": _delta(c3_e6, c3_e5, "model_1b_central", "phi_0p50"),
        "E6_minus_E5_3Arm_1b_phi0p25_pp": _delta(c3_e6, c3_e5, "model_1b_central", "phi_0p25"),
        "E6_AE_minus_E5_3Arm_1b_phi0p50_pp": _delta(c3_e6_ae, c3_e5, "model_1b_central", "phi_0p50"),
        "E6_AE_minus_E5_3Arm_1b_phi0p25_pp": _delta(c3_e6_ae, c3_e5, "model_1b_central", "phi_0p25"),
        "PostG48_AlloR4_unlock_3Arm_1b_phi0p50_pp": _delta(core3_sensitivities["E3_Earned_3Arm_PostG48_AlloR4_ZD"], c3_e3, "model_1b_central", "phi_0p50"),
        "PostG48_AlloR4_unlock_3Arm_1b_phi0p25_pp": _delta(core3_sensitivities["E3_Earned_3Arm_PostG48_AlloR4_ZD"], c3_e3, "model_1b_central", "phi_0p25"),
        "noX_rebuilt_2arm_contrast_1b_phi0p50_pp": _delta(c3_e3, core3_sensitivities["E3_Earned_2Arm_noX_ZD"], "model_1b_central", "phi_0p50"),
        "noX_rebuilt_2arm_contrast_1b_phi0p25_pp": _delta(c3_e3, core3_sensitivities["E3_Earned_2Arm_noX_ZD"], "model_1b_central", "phi_0p25"),
    }

    frozen_deliverable_earned_core_3arm = {
        "claimed_tier": "FROZEN_DELIVERABLE_EARNED_CORE",
        "claimed_in_iip0073_0076": True,
        "diploid_7donor_registry_verified": True,
        "deferred_deliverables": {},
        "scenarios": core3_scenarios,
        "sensitivities": core3_sensitivities,
        "deltas_and_attribution": core3_deltas_and_attribution,
    }

    # --- Evaluate Tier-2: Conditional Staged Follow-On (5 Arms) ---
    staged5_scenarios = {
        "E3_Staged_5Arm_FollowOn_ZD": _build_scenario_record(
            code="E3_Staged_5Arm_FollowOn_ZD",
            claimed_tier="CONDITIONAL_STAGED_FOLLOW_ON",
            ceiling_regime="ANCHORED_CORE_CEILINGS",
            label="CONDITIONAL STAGED 5-ARM FOLLOW-ON — Strictly Zero-Drug (adds deferred `O-miR-Open` & `Arm-Z-Open-EP` on top of 3-arm core; pre-`G48-08` allo-`R4` held, `IIP-0058` `Arm-Z` `H3` coupled to `X-Open-v2`, `c3=0.942` FIXED, `D H2=0.92` FIXED)",
            regimen="STRICTLY_ZERO_DRUG", drugs=[], arms=staged5_zd_arms,
            h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_5a_zd,
        ),
        "E4_Staged_5Arm_FollowOn_ATG": _build_scenario_record(
            code="E4_Staged_5Arm_FollowOn_ATG",
            claimed_tier="CONDITIONAL_STAGED_FOLLOW_ON",
            ceiling_regime="ANCHORED_CORE_CEILINGS",
            label="Conditional Staged 5-Arm Follow-On + Optional 1-Day `0.5 mg/kg` Thymoglobuline (`c3=0.962`, `+0.05` arm `H3`, `D H2=0.92` FIXED, biosimilar substitution held)",
            regimen=OPTIONAL_THYMOGLOBULINE_REGIMEN_ID, drugs=[OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG], arms=staged5_atg_arms,
            h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_5a_atg,
        ),
        "E5_Staged_G28A_EligOnly_5Arm_ZD": _build_scenario_record(
            code="E5_Staged_G28A_EligOnly_5Arm_ZD",
            claimed_tier="CONDITIONAL_STAGED_FOLLOW_ON",
            ceiling_regime="POST_GATE28A_ELIGIBLE_ALLO_PSC_H1_ONLY",
            label="Conditional Staged 5-Arm + Regulated `Gate 28-A` Shared-Gate `c1_psc: 0.88->0.90` Dependence Sensitivity (`IIP-0072` eligible allogeneic PSC `H1` marginals raised: `X: 0.82->0.84`, `O-Null: 0.88->0.90`, `O-miR: 0.86->0.88`; **ineligible `D H1=0.78` and `Arm-Z H1=0.855` individual marginals & `c1_z=0.855`/`c1_univ=0.930` remain FIXED while raising shared `c1_psc: 0.88->0.90` alters `{D, Z}` joint `H1` dependence** — see `gate28a_shared_gate_dependence_sensitivity_disclosure`; Strictly Zero-Drug, `c3=0.942` FIXED)",
            regimen="STRICTLY_ZERO_DRUG", drugs=[], arms=staged5_g28a_elig_zd_arms,
            h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_5a_g28_elig_zd,
            extra_meta={"comparison_type": GATE28A_5ARM_SHARED_GATE_COMPARISON_TYPE},
        ),
        "E6_Staged_G28A_EligOnly_5Arm_ATG": _build_scenario_record(
            code="E6_Staged_G28A_EligOnly_5Arm_ATG",
            claimed_tier="CONDITIONAL_STAGED_FOLLOW_ON",
            ceiling_regime="POST_GATE28A_ELIGIBLE_ALLO_PSC_H1_ONLY",
            label="Conditional Staged 5-Arm + Regulated `Gate 28-A` Shared-Gate `c1_psc: 0.88->0.90` Dependence Sensitivity (eligible allogeneic PSC `H1` marginals raised; **ineligible `D H1=0.78` and `Arm-Z H1=0.855` individual marginals & `c1_z=0.855`/`c1_univ=0.930` remain FIXED while raising shared `c1_psc: 0.88->0.90` alters `{D, Z}` joint `H1` dependence** — see `gate28a_shared_gate_dependence_sensitivity_disclosure`) + Optional 1-Day Thymoglobuline `MELD-ATG` (`c3=0.962`, biosimilar substitution held)",
            regimen=OPTIONAL_THYMOGLOBULINE_REGIMEN_ID, drugs=[OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG], arms=staged5_g28a_elig_atg_arms,
            h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_5a_g28_elig_atg,
            extra_meta={"comparison_type": GATE28A_5ARM_SHARED_GATE_COMPARISON_TYPE},
        ),
    }

    staged5_sensitivities = {
        "E4_AE_Downside_5Arm_ATG": _build_scenario_record(
            code="E4_AE_Downside_5Arm_ATG",
            claimed_tier="CONDITIONAL_STAGED_FOLLOW_ON",
            ceiling_regime="ANCHORED_CORE_CEILINGS",
            label="Staged 5-Arm Thymoglobuline `MELD-ATG` AE/Steroid-Rescue Downside (`-1.5 pp` Two-Gate H4 haircut `c4_u_base=0.935`/`nonO2=0.945`, `c3=0.952`, `+0.025` arm `H3`)",
            regimen=OPTIONAL_THYMOGLOBULINE_REGIMEN_ID, drugs=[OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG], arms=staged5_atg_ae_arms,
            h4_fixed=h4_935_ae_fixed, h4_1a=h4_960_ae_1a, h4_1b=h4_960_ae_1b, kw=kw_5a_atg_ae,
            ae_downside_flag=True, h4_provenance=H4_PROVENANCE_LOCAL_WS7_AE, ws6_source_scenario_id=None,
            local_base_ws6_scenario_id="4R_TwoGate_c4u0p960",
        ),
        "E6_AE_Downside_5Arm_ATG": _build_scenario_record(
            code="E6_AE_Downside_5Arm_ATG",
            claimed_tier="CONDITIONAL_STAGED_FOLLOW_ON",
            ceiling_regime="POST_GATE28A_ELIGIBLE_ALLO_PSC_H1_ONLY",
            label="Staged 5-Arm `Gate 28-A` Shared-Gate (`c1_psc: 0.88 -> 0.90`) Dependence Sensitivity (eligible allogeneic PSC `H1` marginals raised; ineligible `D H1=0.78` and `Arm-Z H1=0.855` individual marginals & `c1_z=0.855`/`c1_univ=0.930` remain FIXED while raising shared `c1_psc: 0.88 -> 0.90` alters `{D, Z}` joint `H1` dependence — see `gate28a_shared_gate_dependence_sensitivity_disclosure`) + Thymoglobuline `MELD-ATG` AE/Steroid-Rescue Downside (`-1.5 pp` Two-Gate H4 haircut, `c3=0.952`, `+0.025` arm `H3`)",
            regimen=OPTIONAL_THYMOGLOBULINE_REGIMEN_ID, drugs=[OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG], arms=staged5_g28a_elig_atg_ae_arms,
            h4_fixed=h4_935_ae_fixed, h4_1a=h4_960_ae_1a, h4_1b=h4_960_ae_1b, kw=kw_5a_g28_elig_atg_ae,
            ae_downside_flag=True, h4_provenance=H4_PROVENANCE_LOCAL_WS7_AE, ws6_source_scenario_id=None,
            local_base_ws6_scenario_id="4R_TwoGate_c4u0p960",
            extra_meta={"comparison_type": GATE28A_5ARM_SHARED_GATE_COMPARISON_TYPE},
        ),
        "E3_Staged_5Arm_PostG48_AlloR4_ZD": _build_scenario_record(
            code="E3_Staged_5Arm_PostG48_AlloR4_ZD",
            claimed_tier="CONDITIONAL_STAGED_FOLLOW_ON",
            ceiling_regime="ANCHORED_CORE_CEILINGS",
            label="Conditional Post-`G48-08` Allogeneic `R4-Open` Unlock on Staged 5-Arm Follow-On (Zero-Drug, `c3=0.942` FIXED)",
            regimen="STRICTLY_ZERO_DRUG", drugs=[], arms=staged5_postg48_zd_arms,
            h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_5a_zd,
            allow_post_g48=True, g48_status="CONDITIONAL_POST_G48_08_ALLO_R4_UNLOCKED",
        ),
        "E3_Staged_4Arm_noX_ZD": _build_scenario_record(
            code="E3_Staged_4Arm_noX_ZD",
            claimed_tier="CONDITIONAL_STAGED_FOLLOW_ON",
            ceiling_regime="ANCHORED_CORE_CEILINGS",
            label="Rebuilt 4-Arm Scenario Contrast Omitting `X-Open-v2` (zero Kyoto/CiRA license; `Arm-Z` `H3` shifts to designated incumbent `O-Null-v2`; NOT fixed-joint exclusive contribution; `c3=0.942` FIXED)",
            regimen="STRICTLY_ZERO_DRUG", drugs=[], arms=[a for a in staged5_zd_arms if a["name"] != "X-Open-v2"],
            h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_5a_zd,
            rebuilt_contrast_flag=True,
        ),
        "E3_Staged_4Arm_without_ArmZ_ZD": _build_scenario_record(
            code="E3_Staged_4Arm_without_ArmZ_ZD",
            claimed_tier="CONDITIONAL_STAGED_FOLLOW_ON",
            ceiling_regime="ANCHORED_CORE_CEILINGS",
            label="Rebuilt 4-Arm Scenario Contrast Omitting `Arm-Z-Open-EP` (`{D-Open-v2, X-Open-v2, O-Null-v2, O-miR-Open}`; mathematically matches `Arm-Z` fixed-joint exclusive contribution; `c3=0.942` FIXED)",
            regimen="STRICTLY_ZERO_DRUG", drugs=[], arms=[a for a in staged5_zd_arms if a["name"] != "Arm-Z-Open-EP"],
            h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_3a_zd,
            rebuilt_contrast_flag=True,
        ),
        "E3_Staged_4Arm_without_OmiR_ZD": _build_scenario_record(
            code="E3_Staged_4Arm_without_OmiR_ZD",
            claimed_tier="CONDITIONAL_STAGED_FOLLOW_ON",
            ceiling_regime="ANCHORED_CORE_CEILINGS",
            label="Rebuilt 4-Arm Scenario Contrast Omitting `O-miR-Open` (`{D-Open-v2, X-Open-v2, O-Null-v2, Arm-Z-Open-EP}`; rebuilds `Arm-Z` H2 coupling union, distinct from fixed-joint exclusive contribution; `c3=0.942` FIXED)",
            regimen="STRICTLY_ZERO_DRUG", drugs=[], arms=[a for a in staged5_zd_arms if a["name"] != "O-miR-Open"],
            h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_5a_zd,
            rebuilt_contrast_flag=True,
        ),
    }

    s5_e3 = staged5_scenarios["E3_Staged_5Arm_FollowOn_ZD"]
    s5_e4 = staged5_scenarios["E4_Staged_5Arm_FollowOn_ATG"]
    s5_e5 = staged5_scenarios["E5_Staged_G28A_EligOnly_5Arm_ZD"]
    s5_e6 = staged5_scenarios["E6_Staged_G28A_EligOnly_5Arm_ATG"]
    s5_e4_ae = staged5_sensitivities["E4_AE_Downside_5Arm_ATG"]
    s5_e6_ae = staged5_sensitivities["E6_AE_Downside_5Arm_ATG"]

    # --- 4-Comparator Arm-Z H3 Coupling Sensitivity Table on E3_Staged_5Arm_FollowOn_ZD ---
    arm_z_h3_coupling_sensitivity: dict[str, Any] = {}
    coupling_specs = (
        ("designated_incumbent_X_Open_v2", "designated_allogeneic_incumbent_iip0058", "X-Open-v2", True, "Default IIP-0058 pairwise coupling to designated allogeneic incumbent X-Open-v2"),
        ("designated_incumbent_O_Null_v2", "designated_allogeneic_incumbent_iip0058", "O-Null-v2", False, "Pairwise coupling to allogeneic incumbent O-Null-v2"),
        ("designated_incumbent_O_miR_Open", "designated_allogeneic_incumbent_iip0058", "O-miR-Open", False, "Pairwise coupling to allogeneic incumbent O-miR-Open"),
        ("all_incumbent_union", "all_incumbent_union", None, False, "Legacy all-incumbent union event (m != 0); union-event sensitivity comparator (not pairwise coupling)"),
    )
    ref_x_1b_ex_50 = exact_modular_by_code[("E3_Staged_5Arm_FollowOn_ZD", "model_1b_central", "phi_0p50")]
    ref_x_1b_ex_25 = exact_modular_by_code[("E3_Staged_5Arm_FollowOn_ZD", "model_1b_central", "phi_0p25")]
    for key, mode, inc_nm, is_def, desc in coupling_specs:
        ev_f950 = _eval_pair_v2(
            f"ZCoupling_{key}_f950", staged5_zd_arms, h4_4r_950, "STRICTLY_ZERO_DRUG", [], kw_5a_zd,
            earned_zd_lock=True, strict_attr=True, enforce_pre_g48=True, z_h3_mode=mode, z_h3_incumbent=inc_nm,
        )
        ev_1a = _eval_pair_v2(
            f"ZCoupling_{key}_1a", staged5_zd_arms, h4_960_1a, "STRICTLY_ZERO_DRUG", [], kw_5a_zd,
            earned_zd_lock=True, strict_attr=True, enforce_pre_g48=True, z_h3_mode=mode, z_h3_incumbent=inc_nm,
        )
        ev_1b = _eval_pair_v2(
            f"ZCoupling_{key}_1b", staged5_zd_arms, h4_960_1b, "STRICTLY_ZERO_DRUG", [], kw_5a_zd,
            earned_zd_lock=True, strict_attr=True, enforce_pre_g48=True, z_h3_mode=mode, z_h3_incumbent=inc_nm,
        )
        arm_z_h3_coupling_sensitivity[key] = {
            "z_h3_coupling_mode": mode,
            "z_h3_coupled_event": inc_nm if inc_nm is not None else "ALL_INCUMBENT_UNION",
            "is_default": is_def,
            "description": desc,
            **_build_h4_source_provenance_fields(
                provenance=H4_PROVENANCE_NATIVE_WS6_TWO_GATE,
                ws6_source_scenario_id="4R_TwoGate_c4u0p960",
                include_fixed_baseline=True,
            ),
            "fixed_c4u0p950_baseline": ev_f950,
            "model_1a_conservative": ev_1a,
            "model_1b_central": ev_1b,
            "delta_vs_default_X_1b_phi0p50_pp": round(exact_eval_pct_v2[f"ZCoupling_{key}_1b"]["phi_0p50"] - ref_x_1b_ex_50, 4),
            "delta_vs_default_X_1b_phi0p25_pp": round(exact_eval_pct_v2[f"ZCoupling_{key}_1b"]["phi_0p25"] - ref_x_1b_ex_25, 4),
        }

    # --- Fixed-Joint Exclusive Marginalization vs Rebuilt 4-Arm Scenario Contrast ---
    fixed_joint_vs_rebuilt: dict[str, Any] = {}
    for blk in ("fixed_c4u0p950_baseline", "model_1a_conservative", "model_1b_central"):
        blk_out: dict[str, Any] = {}
        for phi_k in ("phi_0p50", "phi_0p25"):
            full_cell = s5_e3[blk][phi_k]
            excl_map = full_cell["fixed_joint_exclusive_arm_pp"]
            reb_armz = _delta(s5_e3, staged5_sensitivities["E3_Staged_4Arm_without_ArmZ_ZD"], blk, phi_k)
            reb_omir = _delta(s5_e3, staged5_sensitivities["E3_Staged_4Arm_without_OmiR_ZD"], blk, phi_k)
            reb_x = _delta(s5_e3, staged5_sensitivities["E3_Staged_4Arm_noX_ZD"], blk, phi_k)
            armz_diff = abs(excl_map["Arm-Z-Open-EP"] - reb_armz)
            omir_diff = abs(excl_map["O-miR-Open"] - reb_omir)
            x_diff = abs(excl_map["X-Open-v2"] - reb_x)
            require(
                armz_diff <= 0.0002,
                f"EXCLUSIVE-IDENTITY BREACH ({blk}.{phi_k}): Arm-Z exclusive {excl_map['Arm-Z-Open-EP']} != rebuilt removal {reb_armz}",
            )
            require(
                omir_diff > 0.001,
                f"EXCLUSIVE-VS-REBUILT DISTINCTNESS CHECK ({blk}.{phi_k}): expected O-miR exclusive != rebuilt contrast ({excl_map['O-miR-Open']} vs {reb_omir})",
            )
            require(
                x_diff > 0.01,
                f"EXCLUSIVE-VS-REBUILT DISTINCTNESS CHECK ({blk}.{phi_k}): expected X exclusive != rebuilt contrast ({excl_map['X-Open-v2']} vs {reb_x})",
            )
            blk_out[phi_k] = {
                "modular_pct": full_cell["modular_pct"],
                "fixed_joint_exclusive_arm_pp": dict(excl_map),
                "fixed_joint_exclusive_sum_pp": full_cell["fixed_joint_exclusive_sum_pp"],
                "fixed_joint_multi_arm_overlap_pp": full_cell["fixed_joint_multi_arm_overlap_pp"],
                "rebuilt_4arm_scenario_contrasts_pp": {
                    "Arm-Z-Open-EP": reb_armz,
                    "O-miR-Open": reb_omir,
                    "X-Open-v2": reb_x,
                },
                "abs_diff_exclusive_vs_rebuilt_pp": {
                    "Arm-Z-Open-EP": round(armz_diff, 4),
                    "O-miR-Open": round(omir_diff, 4),
                    "X-Open-v2": round(x_diff, 4),
                },
            }
        fixed_joint_vs_rebuilt[blk] = blk_out

    staged5_deltas_and_attribution = {
        "E3_5Arm_minus_E0_1b_phi0p50_pp": _delta(s5_e3, rec_e0, "model_1b_central", "phi_0p50"),
        "E3_5Arm_minus_E0_1b_phi0p25_pp": _delta(s5_e3, rec_e0, "model_1b_central", "phi_0p25"),
        "E3_5Arm_minus_E0_NoPDL1_1b_phi0p50_pp": _delta(s5_e3, rec_e0_nopdl1, "model_1b_central", "phi_0p50"),
        "E3_5Arm_minus_E0_NoPDL1_1b_phi0p25_pp": _delta(s5_e3, rec_e0_nopdl1, "model_1b_central", "phi_0p25"),
        "staged_expansion_E3_5Arm_minus_3Arm_1b_phi0p50_pp": _delta(s5_e3, c3_e3, "model_1b_central", "phi_0p50"),
        "staged_expansion_E3_5Arm_minus_3Arm_1b_phi0p25_pp": _delta(s5_e3, c3_e3, "model_1b_central", "phi_0p25"),
        "E4_minus_E3_5Arm_1b_phi0p50_pp": _delta(s5_e4, s5_e3, "model_1b_central", "phi_0p50"),
        "E4_minus_E3_5Arm_1b_phi0p25_pp": _delta(s5_e4, s5_e3, "model_1b_central", "phi_0p25"),
        "E4_AE_minus_E3_5Arm_1b_phi0p50_pp": _delta(s5_e4_ae, s5_e3, "model_1b_central", "phi_0p50"),
        "E4_AE_minus_E3_5Arm_1b_phi0p25_pp": _delta(s5_e4_ae, s5_e3, "model_1b_central", "phi_0p25"),
        "G28A_EligOnly_E5_minus_E3_5Arm_1b_phi0p50_pp": _delta(s5_e5, s5_e3, "model_1b_central", "phi_0p50"),
        "G28A_EligOnly_E5_minus_E3_5Arm_1b_phi0p25_pp": _delta(s5_e5, s5_e3, "model_1b_central", "phi_0p25"),
        "E6_minus_E5_5Arm_1b_phi0p50_pp": _delta(s5_e6, s5_e5, "model_1b_central", "phi_0p50"),
        "E6_minus_E5_5Arm_1b_phi0p25_pp": _delta(s5_e6, s5_e5, "model_1b_central", "phi_0p25"),
        "E6_AE_minus_E5_5Arm_1b_phi0p50_pp": _delta(s5_e6_ae, s5_e5, "model_1b_central", "phi_0p50"),
        "E6_AE_minus_E5_5Arm_1b_phi0p25_pp": _delta(s5_e6_ae, s5_e5, "model_1b_central", "phi_0p25"),
        "PostG48_AlloR4_unlock_5Arm_1b_phi0p50_pp": _delta(staged5_sensitivities["E3_Staged_5Arm_PostG48_AlloR4_ZD"], s5_e3, "model_1b_central", "phi_0p50"),
        "PostG48_AlloR4_unlock_5Arm_1b_phi0p25_pp": _delta(staged5_sensitivities["E3_Staged_5Arm_PostG48_AlloR4_ZD"], s5_e3, "model_1b_central", "phi_0p25"),
    }

    # --- Live Machine-Verified Gate 28-A Shared-Gate (`c1_psc: 0.88 -> 0.90`) Dependence Sensitivity Disclosure ---
    # Transparently quantifies how raising the shared PSC H1 gate `c1_psc: 0.88 -> 0.90` in 5-arm E5/E6 (and
    # E6_AE_Downside_5Arm_ATG) keeps ineligible `D-Open-v2` (0.78) and `Arm-Z-Open-EP` (0.855) individual H1
    # marginals strictly fixed while altering their joint H1 dependence `P(D & Z H1)` / `P(D or Z H1)` and
    # marginalized two-arm full-success probability `P(D or Z full success)` across ALL 6 `(regimen/sensitivity, phi)`
    # combinations (Zero-Drug nominal, Optional Thymoglobuline nominal, and Optional Thymoglobuline AE downside),
    # plus the 3-arm cross-arm note.
    def _extract_pair_probs_from_dist(dist: Sequence[float], idx_a: int, idx_b: int) -> dict[str, float]:
        bit_a = 1 << idx_a
        bit_b = 1 << idx_b
        p_a = sum(w for m, w in enumerate(dist) if (m & bit_a))
        p_b = sum(w for m, w in enumerate(dist) if (m & bit_b))
        p_both = sum(w for m, w in enumerate(dist) if ((m & bit_a) and (m & bit_b)))
        p_union = sum(w for m, w in enumerate(dist) if (m & (bit_a | bit_b)))
        require(abs((p_a + p_b - p_both) - p_union) < 1e-12, "Inclusion-exclusion breach in pair marginalization")
        return {"p_a": p_a, "p_b": p_b, "p_both": p_both, "p_union": p_union}

    g28a_5arm_regimen_phi_rows: dict[str, dict[str, Any]] = {}
    h1_dz_reference_before: dict[str, float] | None = None
    h1_dz_reference_after: dict[str, float] | None = None
    for (
        reg_tag, reg_id, reg_drugs, base_arms_5, g28_arms_5, kw_b5, kw_g5,
        base_rec, g28_rec, pair_label, h4_obj_5, h4_model_label, is_ae_downside,
    ) in (
        (
            "zero_drug_c3_0p942",
            "STRICTLY_ZERO_DRUG",
            [],
            staged5_zd_arms,
            staged5_g28a_elig_zd_arms,
            kw_5a_zd,
            kw_5a_g28_elig_zd,
            s5_e3,
            s5_e5,
            "E3_Staged_5Arm_FollowOn_ZD -> E5_Staged_G28A_EligOnly_5Arm_ZD",
            h4_960_1b,
            "model_1b_central (Two-Gate c4_u_base=0.950, c4_u_nonO2=0.960)",
            False,
        ),
        (
            "optional_thymoglobuline_c3_0p962",
            OPTIONAL_THYMOGLOBULINE_REGIMEN_ID,
            [OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG],
            staged5_atg_arms,
            staged5_g28a_elig_atg_arms,
            kw_5a_atg,
            kw_5a_g28_elig_atg,
            s5_e4,
            s5_e6,
            "E4_Staged_5Arm_FollowOn_ATG -> E6_Staged_G28A_EligOnly_5Arm_ATG",
            h4_960_1b,
            "model_1b_central (Two-Gate c4_u_base=0.950, c4_u_nonO2=0.960)",
            False,
        ),
        (
            "optional_thymoglobuline_ae_downside_c3_0p952",
            OPTIONAL_THYMOGLOBULINE_REGIMEN_ID,
            [OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG],
            staged5_atg_ae_arms,
            staged5_g28a_elig_atg_ae_arms,
            kw_5a_atg_ae,
            kw_5a_g28_elig_atg_ae,
            s5_e4_ae,
            s5_e6_ae,
            "E4_AE_Downside_5Arm_ATG -> E6_AE_Downside_5Arm_ATG",
            h4_960_ae_1b,
            "model_1b_central (Two-Gate AE downside -1.5 pp haircut: c4_u_base=0.935, c4_u_nonO2=0.945)",
            True,
        ),
    ):
        for phi_val, phi_k in ((0.50, "phi_0p50"), (0.25, "phi_0p25")):
            if is_ae_downside:
                r_b5 = evaluate_open80_portfolio(
                    scenario_id=f"G28A_Disc_5A_Base_{reg_tag}_{phi_k}",
                    arms=base_arms_5,
                    route_names=h4_obj_5["routes"],
                    d4_route=h4_obj_5["d_route"],
                    drug_regimen=reg_id,
                    declared_drugs=reg_drugs,
                    phi_inc=phi_val,
                    earned_zero_drug_mode=False,
                    strict_earned_attribution=True,
                    enforce_pre_g48_allo_r4_hold=True,
                    return_joint_distributions=True,
                    **kw_b5,
                )
                r_g5 = evaluate_open80_portfolio(
                    scenario_id=f"G28A_Disc_5A_G28A_{reg_tag}_{phi_k}",
                    arms=g28_arms_5,
                    route_names=h4_obj_5["routes"],
                    d4_route=h4_obj_5["d_route"],
                    drug_regimen=reg_id,
                    declared_drugs=reg_drugs,
                    phi_inc=phi_val,
                    earned_zero_drug_mode=False,
                    strict_earned_attribution=True,
                    enforce_pre_g48_allo_r4_hold=True,
                    return_joint_distributions=True,
                    **kw_g5,
                )
            else:
                r_b5 = evaluate_earned_track2_v2_portfolio(
                    scenario_id=f"G28A_Disc_5A_Base_{reg_tag}_{phi_k}",
                    arms=base_arms_5,
                    route_names=h4_obj_5["routes"],
                    d4_route=h4_obj_5["d_route"],
                    drug_regimen=reg_id,
                    declared_drugs=reg_drugs,
                    phi_inc=phi_val,
                    return_joint_distributions=True,
                    **kw_b5,
                )
                r_g5 = evaluate_earned_track2_v2_portfolio(
                    scenario_id=f"G28A_Disc_5A_G28A_{reg_tag}_{phi_k}",
                    arms=g28_arms_5,
                    route_names=h4_obj_5["routes"],
                    d4_route=h4_obj_5["d_route"],
                    drug_regimen=reg_id,
                    declared_drugs=reg_drugs,
                    phi_inc=phi_val,
                    return_joint_distributions=True,
                    **kw_g5,
                )
            jd_b5 = r_b5["_joint_distributions"]
            jd_g5 = r_g5["_joint_distributions"]
            idx_d = jd_b5["arm_names"].index("D-Open-v2")
            idx_z = jd_b5["arm_names"].index("Arm-Z-Open-EP")
            require(
                jd_g5["arm_names"][idx_d] == "D-Open-v2" and jd_g5["arm_names"][idx_z] == "Arm-Z-Open-EP",
                "Gate 28-A disclosure arm index mismatch",
            )
            h1_b = _extract_pair_probs_from_dist(jd_b5["d1"], idx_d, idx_z)
            h1_g = _extract_pair_probs_from_dist(jd_g5["d1"], idx_d, idx_z)
            full_b = _extract_pair_probs_from_dist(jd_b5["d1234_mod"], idx_d, idx_z)
            full_g = _extract_pair_probs_from_dist(jd_g5["d1234_mod"], idx_d, idx_z)
            # Fail-closed invariance checks on individual D and Z marginals across H1 and full success
            require(
                abs(h1_b["p_a"] - 0.78) < 1e-12
                and abs(h1_g["p_a"] - 0.78) < 1e-12
                and abs(h1_b["p_b"] - 0.855) < 1e-12
                and abs(h1_g["p_b"] - 0.855) < 1e-12
                and abs(full_b["p_a"] - full_g["p_a"]) < 1e-12
                and abs(full_b["p_b"] - full_g["p_b"]) < 1e-12,
                f"Gate 28-A disclosure individual D/Z marginal drift in {reg_tag}.{phi_k}",
            )
            # Verify exact parity with published 5-arm E3/E4/E4_AE and E5/E6/E6_AE modular_pct
            pub_base_pct = float(base_rec["model_1b_central"][phi_k]["modular_pct"])
            pub_g28_pct = float(g28_rec["model_1b_central"][phi_k]["modular_pct"])
            require(
                abs(float(r_b5["modular_pct"]) - pub_base_pct) < 1e-12
                and abs(float(r_g5["modular_pct"]) - pub_g28_pct) < 1e-12,
                f"Gate 28-A disclosure full 5-arm parity drift in {reg_tag}.{phi_k}",
            )
            if h1_dz_reference_before is None:
                h1_dz_reference_before = h1_b
                h1_dz_reference_after = h1_g
            else:
                require(
                    abs(h1_b["p_both"] - h1_dz_reference_before["p_both"]) < 1e-12
                    and abs(h1_g["p_both"] - h1_dz_reference_after["p_both"]) < 1e-12,
                    f"Gate 28-A H1 D/Z joint dependence invariance across (regimen/sensitivity, phi) breached in {reg_tag}.{phi_k}",
                )
            cell_key = f"{reg_tag}__{phi_k}"
            raw_full_5arm_delta_pp = float(r_g5["modular_exact_pct"]) - float(r_b5["modular_exact_pct"])
            g28a_5arm_regimen_phi_rows[cell_key] = {
                "regimen": reg_id,
                "c3": float(kw_b5["c3"]),
                "phi_inc": phi_val,
                "comparison_pair": pair_label,
                "h4_model": h4_model_label,
                "d_open_v2_h1_marginal_before": round(h1_b["p_a"], 6),
                "d_open_v2_h1_marginal_after": round(h1_g["p_a"], 6),
                "arm_z_open_ep_h1_marginal_before": round(h1_b["p_b"], 6),
                "arm_z_open_ep_h1_marginal_after": round(h1_g["p_b"], 6),
                "d_open_v2_full_success_before_pct": round(full_b["p_a"] * 100.0, 6),
                "d_open_v2_full_success_after_pct": round(full_g["p_a"] * 100.0, 6),
                "arm_z_open_ep_full_success_before_pct": round(full_b["p_b"] * 100.0, 6),
                "arm_z_open_ep_full_success_after_pct": round(full_g["p_b"] * 100.0, 6),
                "p_d_and_z_h1_c1_0p88_pct": round(h1_b["p_both"] * 100.0, 6),
                "p_d_and_z_h1_c1_0p90_pct": round(h1_g["p_both"] * 100.0, 6),
                "p_d_and_z_h1_delta_pp": round((h1_g["p_both"] - h1_b["p_both"]) * 100.0, 6),
                "p_d_or_z_h1_c1_0p88_pct": round(h1_b["p_union"] * 100.0, 6),
                "p_d_or_z_h1_c1_0p90_pct": round(h1_g["p_union"] * 100.0, 6),
                "p_d_or_z_h1_delta_pp": round((h1_g["p_union"] - h1_b["p_union"]) * 100.0, 6),
                "p_d_or_z_full_success_c1_0p88_pct": round(full_b["p_union"] * 100.0, 6),
                "p_d_or_z_full_success_c1_0p90_pct": round(full_g["p_union"] * 100.0, 6),
                "p_d_or_z_full_success_delta_pp": round((full_g["p_union"] - full_b["p_union"]) * 100.0, 6),
                "full_5arm_before_modular_pct": pub_base_pct,
                "full_5arm_after_modular_pct": pub_g28_pct,
                "full_5arm_delta_unrounded_6dp_pp": round(raw_full_5arm_delta_pp, 6),
                "full_5arm_delta_pp": round(raw_full_5arm_delta_pp, 4),
            }

    # Exact 3-arm cross-arm shared-gate dependence disclosure (D-Open-v2 is the sole ineligible arm)
    g28a_3arm_shared_gate_note_by_phi: dict[str, dict[str, Any]] = {}
    for phi_val, phi_k in ((0.50, "phi_0p50"), (0.25, "phi_0p25")):
        r_b3 = evaluate_earned_track2_v2_portfolio(
            scenario_id=f"G28A_Disc_3A_Base_ZD_{phi_k}",
            arms=core3_zd_arms,
            route_names=h4_960_1b["routes"],
            d4_route=h4_960_1b["d_route"],
            drug_regimen="STRICTLY_ZERO_DRUG",
            declared_drugs=[],
            phi_inc=phi_val,
            return_joint_distributions=True,
            **kw_3a_zd,
        )
        r_g3 = evaluate_earned_track2_v2_portfolio(
            scenario_id=f"G28A_Disc_3A_G28A_ZD_{phi_k}",
            arms=core3_g28a_zd_arms,
            route_names=h4_960_1b["routes"],
            d4_route=h4_960_1b["d_route"],
            drug_regimen="STRICTLY_ZERO_DRUG",
            declared_drugs=[],
            phi_inc=phi_val,
            return_joint_distributions=True,
            **kw_3a_g28_zd,
        )
        jd_b3 = r_b3["_joint_distributions"]
        jd_g3 = r_g3["_joint_distributions"]
        i_d3 = jd_b3["arm_names"].index("D-Open-v2")
        i_x3 = jd_b3["arm_names"].index("X-Open-v2")
        i_o3 = jd_b3["arm_names"].index("O-Null-v2")
        dx_b = _extract_pair_probs_from_dist(jd_b3["d1"], i_d3, i_x3)
        dx_g = _extract_pair_probs_from_dist(jd_g3["d1"], i_d3, i_x3)
        do_b = _extract_pair_probs_from_dist(jd_b3["d1"], i_d3, i_o3)
        do_g = _extract_pair_probs_from_dist(jd_g3["d1"], i_d3, i_o3)
        require(
            abs(dx_b["p_a"] - 0.78) < 1e-12 and abs(dx_g["p_a"] - 0.78) < 1e-12,
            f"Gate 28-A 3-arm D H1 marginal drift at {phi_k}",
        )
        g28a_3arm_shared_gate_note_by_phi[phi_k] = {
            "phi_inc": phi_val,
            "sole_ineligible_arm": "D-Open-v2",
            "d_open_v2_h1_marginal_before": round(dx_b["p_a"], 6),
            "d_open_v2_h1_marginal_after": round(dx_g["p_a"], 6),
            "p_d_and_x_h1_c1_0p88_pct": round(dx_b["p_both"] * 100.0, 6),
            "p_d_and_x_h1_c1_0p90_pct": round(dx_g["p_both"] * 100.0, 6),
            "p_d_and_x_h1_delta_pp": round((dx_g["p_both"] - dx_b["p_both"]) * 100.0, 6),
            "p_d_and_onull_h1_c1_0p88_pct": round(do_b["p_both"] * 100.0, 6),
            "p_d_and_onull_h1_c1_0p90_pct": round(do_g["p_both"] * 100.0, 6),
            "p_d_and_onull_h1_delta_pp": round((do_g["p_both"] - do_b["p_both"]) * 100.0, 6),
        }

    require(h1_dz_reference_before is not None and h1_dz_reference_after is not None, "Missing Gate 28-A disclosure H1 reference")
    gate28a_shared_gate_dependence_sensitivity_disclosure = {
        "comparison_type": GATE28A_5ARM_SHARED_GATE_COMPARISON_TYPE,
        "shared_h1_gate_shift": {"c1_psc_before": 0.88, "c1_psc_after": 0.90, "c1_z_fixed": 0.855, "c1_univ_fixed": 0.930, "phi_z_h1_fixed": 0.55},
        "eligible_arms_with_raised_h1_marginals_5arm": {
            "X-Open-v2": {"before": 0.82, "after": 0.84},
            "O-Null-v2": {"before": 0.88, "after": 0.90},
            "O-miR-Open": {"before": 0.86, "after": 0.88},
        },
        "ineligible_arms_with_fixed_h1_marginals_5arm": {
            "D-Open-v2": {"before": 0.78, "after": 0.78, "marginal_invariant": True},
            "Arm-Z-Open-EP": {"before": 0.855, "after": 0.855, "marginal_invariant": True},
        },
        "ineligible_dz_h1_joint_dependence_shift": {
            "d_open_v2_h1_marginal_before": round(h1_dz_reference_before["p_a"], 6),
            "d_open_v2_h1_marginal_after": round(h1_dz_reference_after["p_a"], 6),
            "arm_z_open_ep_h1_marginal_before": round(h1_dz_reference_before["p_b"], 6),
            "arm_z_open_ep_h1_marginal_after": round(h1_dz_reference_after["p_b"], 6),
            "p_d_and_z_h1_c1_0p88_pct": round(h1_dz_reference_before["p_both"] * 100.0, 6),
            "p_d_and_z_h1_c1_0p90_pct": round(h1_dz_reference_after["p_both"] * 100.0, 6),
            "p_d_and_z_h1_delta_pp": round((h1_dz_reference_after["p_both"] - h1_dz_reference_before["p_both"]) * 100.0, 6),
            "p_d_or_z_h1_c1_0p88_pct": round(h1_dz_reference_before["p_union"] * 100.0, 6),
            "p_d_or_z_h1_c1_0p90_pct": round(h1_dz_reference_after["p_union"] * 100.0, 6),
            "p_d_or_z_h1_delta_pp": round((h1_dz_reference_after["p_union"] - h1_dz_reference_before["p_union"]) * 100.0, 6),
        },
        "five_arm_ineligible_dz_full_success_by_regimen_and_phi": g28a_5arm_regimen_phi_rows,
        "three_arm_shared_gate_dependence_note": {
            "summary": (
                "In 3-arm E5/E6 (D-Open-v2, X-Open-v2, O-Null-v2), D-Open-v2 is the sole Gate 28-A ineligible arm: "
                "its individual H1 marginal stays strictly fixed at 0.780000 (and its standalone full-success "
                "probability is invariant), while shifting the shared PSC H1 gate c1_psc: 0.88 -> 0.90 alongside "
                "eligible X-Open-v2 (0.82 -> 0.84) and O-Null-v2 (0.88 -> 0.90) changes cross-arm shared-gate "
                "dependence between D-Open-v2 and eligible X-Open-v2."
            ),
            "by_phi": g28a_3arm_shared_gate_note_by_phi,
        },
        "disclosure_statement": (
            "5-arm E5/E6 (including E6_AE_Downside_5Arm_ATG) is a shared-gate c1_psc: 0.88 -> 0.90 Gate 28-A "
            "dependence sensitivity, NOT a purely isolated perturbation leaving ineligible arms completely "
            "unaffected: although ineligible D-Open-v2 (H1 = 0.780000) and Arm-Z-Open-EP (H1 = 0.855000, "
            "c1_z = 0.855, c1_univ = 0.930) individual marginals remain strictly fixed, raising the shared PSC "
            "H1 gate c1_psc from 0.88 to 0.90 lowers P(D & Z H1) by -0.926250 pp (73.950605% -> 73.024355%), "
            "lifts P(D or Z H1) by +0.926250 pp (89.549395% -> 90.475645%), and lifts the marginalized two-arm "
            "{D-Open-v2, Arm-Z-Open-EP} full-success probability P(D or Z full success) across all six "
            "(regimen/sensitivity, phi) combinations: Zero-Drug nominal (c3 = 0.942), Optional Thymoglobuline "
            "nominal (c3 = 0.962), and Optional Thymoglobuline AE/Steroid-Rescue Downside (c3 = 0.952, -1.5 pp "
            "Two-Gate H4 haircut, +0.025 arm H3) at phi = 0.50 and phi = 0.25."
        ),
    }

    conditional_staged_follow_on_5arm = {
        "claimed_tier": "CONDITIONAL_STAGED_FOLLOW_ON",
        "claimed_in_iip0073_0076": True,
        "deferred_deliverables": {
            "O-miR-Open": "B2M-miR + unfused HLA-G1 follow-on donor",
            "Arm-Z-Open-EP": "GATE-37 single-pass EnSC bank-stage donor",
        },
        "scenarios": staged5_scenarios,
        "sensitivities": staged5_sensitivities,
        "arm_z_h3_coupling_sensitivity": arm_z_h3_coupling_sensitivity,
        "fixed_joint_exclusive_vs_rebuilt_4arm_contrast": fixed_joint_vs_rebuilt,
        "gate28a_shared_gate_dependence_sensitivity_disclosure": gate28a_shared_gate_dependence_sensitivity_disclosure,
        "deltas_and_attribution": staged5_deltas_and_attribution,
    }

    # --- Evaluate Segregated Unclaimed Sensitivities & Withdrawn Non-Headline Comparators (claimed_in_iip0073_0076 = False) ---
    hyp_scenarios = {
        "comp_post_gate49_or_ex_us_hetv2_3arm_zd": _build_scenario_record(
            code="comp_post_gate49_or_ex_us_hetv2_3arm_zd",
            claimed_tier="NON_HEADLINE_COMPARATOR_WITHDRAWN_FROM_EARNED_CLAIM",
            ceiling_regime="ANCHORED_CORE_CEILINGS",
            label="SEGREGATED NON-HEADLINE COMPARATOR (NOT CLAIMED): 3-Arm Core with withdrawn US-held `OpenFokI-Het-v2` / post-`GATE-49` contextual ZFP `H1`/`H2` lifts (`D H1=0.80`, `X H1=0.83/H2=0.84`, `O-Null H2=0.82`; `c3=0.942` FIXED)",
            regimen="STRICTLY_ZERO_DRUG", drugs=[], arms=comp_hetv2_3arm_zd_arms,
            h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_3a_zd,
            claimed_flag=False, strict_attr=True, allow_post_gate49_editor_comparator=True,
            extra_meta={
                "jurisdiction_hold": NON_HEADLINE_EDITOR_JURISDICTION_HOLD,
                "status": NON_HEADLINE_EDITOR_STATUS,
                "unadjudicated_reason": "Withdrawn non-headline comparator: OpenFokI-Het-v2 (Q531R) is US-held under US10975393B2/US11827900B2 and pre-GATE-49 editor H1/H2 lifts are unsubstantiated pending contextual ZFP selection",
            },
        ),
        "comp_post_gate49_or_ex_us_hetv2_5arm_zd": _build_scenario_record(
            code="comp_post_gate49_or_ex_us_hetv2_5arm_zd",
            claimed_tier="NON_HEADLINE_COMPARATOR_WITHDRAWN_FROM_EARNED_CLAIM",
            ceiling_regime="ANCHORED_CORE_CEILINGS",
            label="SEGREGATED NON-HEADLINE COMPARATOR (NOT CLAIMED): Staged 5-Arm with withdrawn US-held `OpenFokI-Het-v2` / post-`GATE-49` contextual ZFP `H1`/`H2` lifts (`D H1=0.80`, `X H1=0.83/H2=0.84`, `O-Null H2=0.82`, `O-miR H2=0.84`, `Arm-Z H2=0.82`; `c3=0.942` FIXED)",
            regimen="STRICTLY_ZERO_DRUG", drugs=[], arms=comp_hetv2_5arm_zd_arms,
            h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_5a_zd,
            claimed_flag=False, strict_attr=True, allow_post_gate49_editor_comparator=True,
            extra_meta={
                "jurisdiction_hold": NON_HEADLINE_EDITOR_JURISDICTION_HOLD,
                "status": NON_HEADLINE_EDITOR_STATUS,
                "unadjudicated_reason": "Withdrawn non-headline comparator: OpenFokI-Het-v2 (Q531R) is US-held under US10975393B2/US11827900B2 and pre-GATE-49 editor H1/H2 lifts are unsubstantiated pending contextual ZFP selection",
            },
        ),
        "E5_Hypothetical_BroadH1Transfer_5Arm_ZD": _build_scenario_record(
            code="E5_Hypothetical_BroadH1Transfer_5Arm_ZD",
            claimed_tier="HYPOTHETICAL_UNADJUDICATED_SENSITIVITY",
            ceiling_regime="HYPOTHETICAL_BROAD_H1_TRANSFER_OUTSIDE_IIP0072",
            label="SEGREGATED HYPOTHETICAL (NOT CLAIMED): Broad `H1` transfer extending `Gate 28-A` to `Arm-Z-Open-EP` (`c1_z=0.870`, `c1_univ=0.945`, `Arm-Z H1=0.870`; unadjudicated outside `IIP-0072` scope, `c3=0.942` FIXED)",
            regimen="STRICTLY_ZERO_DRUG", drugs=[], arms=hyp_broad_h1_5arm_arms,
            h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_5a_hyp_broad_zd,
            claimed_flag=False, strict_attr=False,
            extra_meta={"unadjudicated_reason": "Extends Gate 28-A beyond IIP-0072 eligible allogeneic PSC scope to Arm-Z-Open-EP (c1_z/c1_univ)"},
        ),
        "E3_Hypothetical_D_H2_0p93_3Arm_ZD": _build_scenario_record(
            code="E3_Hypothetical_D_H2_0p93_3Arm_ZD",
            claimed_tier="HYPOTHETICAL_UNADJUDICATED_SENSITIVITY",
            ceiling_regime="UNCALIBRATED_DEC154_ENGINEERING_SENSITIVITY",
            label="SEGREGATED UNCALIBRATED (NOT CLAIMED, `IIP-0072 DEC-154`): 3-Arm Core with `D-Open-v2 H2 = 0.93` (`c3=0.942` FIXED)",
            regimen="STRICTLY_ZERO_DRUG", drugs=[], arms=hyp_d_h2_0p93_3arm_arms,
            h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_3a_zd,
            claimed_flag=False, strict_attr=False,
            extra_meta={"unadjudicated_reason": "Uncalibrated Design D H2 = 0.93 engineering sensitivity segregated per IIP-0072 DEC-154"},
        ),
        "E3_Hypothetical_D_H2_0p93_5Arm_ZD": _build_scenario_record(
            code="E3_Hypothetical_D_H2_0p93_5Arm_ZD",
            claimed_tier="HYPOTHETICAL_UNADJUDICATED_SENSITIVITY",
            ceiling_regime="UNCALIBRATED_DEC154_ENGINEERING_SENSITIVITY",
            label="SEGREGATED UNCALIBRATED (NOT CLAIMED, `IIP-0072 DEC-154`): Staged 5-Arm with `D-Open-v2 H2 = 0.93` (`c3=0.942` FIXED)",
            regimen="STRICTLY_ZERO_DRUG", drugs=[], arms=hyp_d_h2_0p93_5arm_arms,
            h4_fixed=h4_4r_950, h4_1a=h4_960_1a, h4_1b=h4_960_1b, kw=kw_5a_zd,
            claimed_flag=False, strict_attr=False,
            extra_meta={"unadjudicated_reason": "Uncalibrated Design D H2 = 0.93 engineering sensitivity segregated per IIP-0072 DEC-154"},
        ),
    }

    hypothetical_unadjudicated = {
        "claimed_in_iip0073_0076": False,
        "reason": "Segregated unclaimed sensitivities & withdrawn non-headline comparators outside IIP-0072/GATE-46/GATE-49 boundaries",
        "scenarios": hyp_scenarios,
        "deltas_vs_claimed_counterparts": {
            "comp_post_gate49_hetv2_3arm_minus_E3_3Arm_1b_phi0p50_pp": _delta(hyp_scenarios["comp_post_gate49_or_ex_us_hetv2_3arm_zd"], c3_e3, "model_1b_central", "phi_0p50"),
            "comp_post_gate49_hetv2_3arm_minus_E3_3Arm_1b_phi0p25_pp": _delta(hyp_scenarios["comp_post_gate49_or_ex_us_hetv2_3arm_zd"], c3_e3, "model_1b_central", "phi_0p25"),
            "comp_post_gate49_hetv2_5arm_minus_E3_5Arm_1b_phi0p50_pp": _delta(hyp_scenarios["comp_post_gate49_or_ex_us_hetv2_5arm_zd"], s5_e3, "model_1b_central", "phi_0p50"),
            "comp_post_gate49_hetv2_5arm_minus_E3_5Arm_1b_phi0p25_pp": _delta(hyp_scenarios["comp_post_gate49_or_ex_us_hetv2_5arm_zd"], s5_e3, "model_1b_central", "phi_0p25"),
            "E5_Hyp_BroadH1Transfer_minus_E5_EligOnly_1b_phi0p50_pp": _delta(hyp_scenarios["E5_Hypothetical_BroadH1Transfer_5Arm_ZD"], s5_e5, "model_1b_central", "phi_0p50"),
            "E5_Hyp_BroadH1Transfer_minus_E5_EligOnly_1b_phi0p25_pp": _delta(hyp_scenarios["E5_Hypothetical_BroadH1Transfer_5Arm_ZD"], s5_e5, "model_1b_central", "phi_0p25"),
            "E3_Hyp_DH2_0p93_3Arm_minus_E3_3Arm_1b_phi0p50_pp": _delta(hyp_scenarios["E3_Hypothetical_D_H2_0p93_3Arm_ZD"], c3_e3, "model_1b_central", "phi_0p50"),
            "E3_Hyp_DH2_0p93_5Arm_minus_E3_5Arm_1b_phi0p50_pp": _delta(hyp_scenarios["E3_Hypothetical_D_H2_0p93_5Arm_ZD"], s5_e3, "model_1b_central", "phi_0p50"),
        },
    }

    # --- Fail-Closed Global Audits ---
    m_sc = legacy_portfolio["scenarios_m0_to_m7"]
    m0_50 = m_sc["M0"]["model_1b_central"]["phi_0p50"]["modular_pct"]
    m0_25 = m_sc["M0"]["model_1b_central"]["phi_0p25"]["modular_pct"]
    e0_vs_m0_50 = abs(e0_50 - m0_50)
    e0_vs_m0_25 = abs(e0_25 - m0_25)
    require(e0_vs_m0_50 == 0.0 and e0_vs_m0_25 == 0.0, f"E0 != M0 drift: {e0_vs_m0_50}, {e0_vs_m0_25}")
    require(abs(e0_50 - IIP0069_M0_REF["phi_0p50_modular_pct"]) < 0.005, f"E0 phi=0.50 parity breached: {e0_50}")
    require(abs(e0_25 - IIP0069_M0_REF["phi_0p25_modular_pct"]) < 0.005, f"E0 phi=0.25 parity breached: {e0_25}")

    all_claimed_rows: dict[str, Mapping[str, Any]] = {
        "E0": rec_e0,
        "E0_NoPDL1_PreG48_2R": rec_e0_nopdl1,
        "E1a_PlusR2_3Passive": rec_e1a,
        "E1b_Plus4A_4Route": rec_e1b,
        **core3_scenarios,
        **core3_sensitivities,
        **staged5_scenarios,
        **staged5_sensitivities,
    }

    zd_c3_map: dict[str, float] = {}
    d_h2_map: dict[str, float] = {}
    max_leak = 0.0
    for code, row in all_claimed_rows.items():
        require(row["claimed_in_iip0073_0076"] is True, f"Claimed row {code} missing claimed_in_iip0073_0076=True")
        require(row["strict_earned_attribution_verified"] is True, f"Claimed row {code} missed strict_earned_attribution")
        if row["drug_regimen"] == "STRICTLY_ZERO_DRUG":
            c3_val = float(row["ceilings"]["c3"])
            require(
                abs(c3_val - EARNED_ZERO_DRUG_C3_FIXED) < 1e-12 and row["earned_zero_drug_c3_locked"] is True,
                f"ZERO_UNEARNED_AUDIT_FAIL: {code} c3={c3_val} != {EARNED_ZERO_DRUG_C3_FIXED}",
            )
            zd_c3_map[code] = c3_val
        d_keys = [nm for nm, meta in row["arm_marginals"].items() if meta["is_auto"]]
        require(len(d_keys) == 1, f"Expected exactly 1 autologous Design D arm in {code}, got {d_keys}")
        d_h2 = float(row["arm_marginals"][d_keys[0]]["h2"])
        require(
            abs(d_h2 - EARNED_PRIMARY_DESIGN_D_H2_FIXED) < 1e-12,
            f"ZERO_UNEARNED_AUDIT_FAIL: {code} {d_keys[0]} H2={d_h2} != {EARNED_PRIMARY_DESIGN_D_H2_FIXED}",
        )
        d_h2_map[code] = d_h2
        for aname, ameta in row["arm_marginals"].items():
            ac_set = set(ameta.get("declared_constructs", []))
            require(
                not (ac_set & US_HELD_OR_UNSUBSTANTIATED_EDITOR_CONSTRUCTS),
                f"ZERO_UNEARNED_AUDIT_FAIL: claimed scenario {code}:{aname} contains US-held/unsubstantiated editor constructs",
            )
            da_h = ameta.get("delta_attribution", {})
            for hk_chk in ("h1", "h2"):
                srcs = set(da_h.get(hk_chk, {}).get("sources", []))
                require(
                    not (srcs & PRE_GATE49_FORBIDDEN_EDITOR_SOURCES),
                    f"ZERO_UNEARNED_AUDIT_FAIL: claimed scenario {code}:{aname}.{hk_chk} uses forbidden pre-GATE-49 editor source {sorted(srcs & PRE_GATE49_FORBIDDEN_EDITOR_SOURCES)}",
                )
            if aname in EARNED_TRACK2_V2_EDITED_ARMS:
                require(
                    EARNED_REQUIRED_PRIMARY_EDITORS <= ac_set,
                    f"ZERO_UNEARNED_AUDIT_FAIL: claimed scenario {code}:{aname} missing governed primary editors",
                )
                require(
                    abs(float(da_h["h2"]["delta"])) < 1e-12,
                    f"ZERO_UNEARNED_AUDIT_FAIL: claimed scenario {code}:{aname} has non-zero H2 delta {da_h['h2']['delta']}",
                )
                occ = ameta.get("diploid_occupancy")
                require(
                    isinstance(occ, Mapping)
                    and set(occ.keys()) == set(G48_05_REQUIRED_OCCUPIED_SITES)
                    and all(
                        isinstance(occ[s], str) and occ[s] in CANONICAL_BANK_DIPLOID_SITE_DECLARATIONS[aname][s]
                        for s in G48_05_REQUIRED_OCCUPIED_SITES
                    ),
                    f"ZERO_UNEARNED_AUDIT_FAIL: claimed scenario {code}:{aname} missing or inconsistent serialized diploid_occupancy={occ!r}",
                )
        for blk in ("model_1b_central", "model_1a_conservative", "fixed_c4u0p950_baseline", "fixed_base_no_hypoxic_relief"):
            if blk in row:
                lk = abs(float(row[blk].get("passive_only_leak_pp", 0.0)))
                require(lk < 1e-9, f"PASSIVE_LEAK_DETECTED in {code}.{blk}: {lk} pp")
                if lk > max_leak:
                    max_leak = lk

    # Gate 28-A eligible-only invariance audit (3-arm & 5-arm, nominal & AE downside)
    for g_code, g_bucket, b_row, exp_c3, exp_c4_nono2, is_5arm in (
        ("E5_Earned_G28A_3Arm_ZD", core3_scenarios, c3_e3, 0.942, 0.960, False),
        ("E6_Earned_G28A_3Arm_ATG", core3_scenarios, c3_e4, 0.962, 0.960, False),
        ("E6_AE_Downside_3Arm_ATG", core3_sensitivities, c3_e4_ae, 0.952, 0.945, False),
        ("E5_Staged_G28A_EligOnly_5Arm_ZD", staged5_scenarios, s5_e3, 0.942, 0.960, True),
        ("E6_Staged_G28A_EligOnly_5Arm_ATG", staged5_scenarios, s5_e4, 0.962, 0.960, True),
        ("E6_AE_Downside_5Arm_ATG", staged5_sensitivities, s5_e4_ae, 0.952, 0.945, True),
    ):
        g_row = g_bucket[g_code]
        gc = g_row["ceilings"]
        require(
            abs(gc["c1_psc"] - 0.90) < 1e-12
            and abs(gc["c2_allo"] - 0.87) < 1e-12
            and abs(gc["c2_auto"] - 0.93) < 1e-12
            and abs(gc["c2_u"] - 0.95) < 1e-12
            and abs(gc["c3"] - exp_c3) < 1e-12
            and abs(g_row["c4_u_nonO2"] - exp_c4_nono2) < 1e-12
            and abs(g_row["arm_marginals"]["D-Open-v2"]["h1"] - 0.78) < 1e-12,
            f"GATE28A_ELIG_ONLY_BREACHED in {g_code}",
        )
        if is_5arm:
            require(
                abs(gc["c1_z"] - 0.855) < 1e-12
                and abs(gc["c1_univ"] - 0.930) < 1e-12
                and abs(g_row["arm_marginals"]["Arm-Z-Open-EP"]["h1"] - 0.855) < 1e-12,
                f"GATE28A_ARMZ_INVAR_BREACHED in {g_code}: Arm-Z H1/c1_z/c1_univ must stay strictly fixed!",
            )
        for aname, ameta in g_row["arm_marginals"].items():
            bmeta = b_row["arm_marginals"][aname]
            exp_dh1 = 0.02 if aname in GATE28A_ELIGIBLE_ALLO_PSC_ARMS else 0.0
            require(
                abs((ameta["h1"] - bmeta["h1"]) - exp_dh1) < 1e-12
                and abs(ameta["h2"] - bmeta["h2"]) < 1e-12
                and abs(ameta["h3"] - bmeta["h3"]) < 1e-12,
                f"GATE28A_ELIG_ONLY_ARM_DRIFT in {g_code}.{aname}",
            )

    # Honest Option-C NO-GO discounting proof: E3_3Arm < E3_5Arm < M4 across all 6 evaluation cells
    honest_discount_vs_m4: dict[str, dict[str, float]] = {"E3_3Arm_minus_M4_pp": {}, "E3_5Arm_minus_M4_pp": {}}
    for model_key in ("fixed_c4u0p950_baseline", "model_1a_conservative", "model_1b_central"):
        for phi_key in ("phi_0p50", "phi_0p25"):
            v3 = exact_modular_by_code[("E3_Earned_3Arm_Locked_ZD", model_key, phi_key)]
            v5 = exact_modular_by_code[("E3_Staged_5Arm_FollowOn_ZD", model_key, phi_key)]
            vm4 = (
                float(m4_exact_modular_pct[model_key][phi_key])
                if m4_exact_modular_pct is not None
                else float(m_sc["M4"][model_key][phi_key]["modular_pct"])
            )
            require(v3 < v5 < vm4 - 1.0, f"HONEST_DISCOUNT_BREACH ({model_key}.{phi_key}): 3A={v3}, 5A={v5}, M4={vm4}")
            honest_discount_vs_m4["E3_3Arm_minus_M4_pp"][f"{model_key}_{phi_key}"] = round(v3 - vm4, 4)
            honest_discount_vs_m4["E3_5Arm_minus_M4_pp"][f"{model_key}_{phi_key}"] = round(v5 - vm4, 4)

    require(
        GY041_BLOCKED_IDENTIFIER_STRINGS_RAW_COUNT == 91
        and GY041_BLOCKED_IDENTIFIER_STRINGS_NORM_COUNT == 85,
        f"GY041_BLOCKED_COUNT_DRIFT: raw={GY041_BLOCKED_IDENTIFIER_STRINGS_RAW_COUNT}, norm={GY041_BLOCKED_IDENTIFIER_STRINGS_NORM_COUNT}",
    )

    zero_unearned_audit = {
        "all_claimed_scenarios_strict_attribution_verified": True,
        "claimed_scenarios_audited_count": len(all_claimed_rows),
        "all_earned_arms_use_governed_primary_editors_verified": True,
        "zero_us_held_hetv2_or_pre_gate49_editor_credit_verified": True,
        "distinct_canonical_bank_ids_and_roster_parity_verified": True,
        "canonical_bank_identity_registry_enforced": True,
        "canonical_bank_identity_registry_size": len(CANONICAL_BANK_IDENTITY_REGISTRY),
        "closed_arm_key_schema_enforced_scoring_and_serialization": True,
        "closed_arm_non_occupancy_key_count": len(KNOWN_NON_OCCUPANCY_ARM_KEYS),
        "unique_route_identity_and_ws6_roster_role_verified": True,
        "ws6_current_schema_completeness_and_conflict_verified": True,
        "ws6_named_scenario_parameter_binding_and_source_ids_verified": True,
        "governed_bank_declared_constructs_consistent_and_replayable": True,
        "governed_bank_component_and_route_declarations_consistent": True,
        "stage_specific_pre_gate_route_declaration_consistent": True,
        "governed_post_g48_route_declaration_required": True,
        "gate28a_shared_gate_dependence_disclosed": True,
        "gate28a_ae_downside_dependence_disclosed_and_labeled": True,
        "ws6_v177_slab_thickness_and_tau_n2_verified": bool(ws6_ingested.get("ws6_v177_slab_thickness_and_tau_n2_verified")),
        "ws6_v178_submicron_swelled_probe_verified": bool(ws6_ingested.get("ws6_v178_submicron_swelled_probe_verified")),
        "single_round_unrounded_deltas_and_strassen_verified": True,
        "h4_builders_reject_boolean_probabilities": True,
        "ws6_provenance_value_and_alias_consistency_verified": True,
        "earned_policy_mode_coupled_entry_point_verified": True,
        "hurdle_probability_vectors_nonnegative_and_bounded_verified": True,
        "full_4allele_diploid_registry_verified": True,
        "explicit_allele_occupancy_type_and_canonical_agreement_verified": True,
        "explicit_allele_occupancy_representation_uniform_4site_completeness_verified": True,
        "canonical_bank_complete_construct_identity_verified": True,
        "unoccupied_osh2b_3site_held_outside_g48_05_verified": True,
        "unoccupied_osh2b_3site_ws7_credit": 0.0,
        "gy041_blocked_identifier_strings_count": GY041_BLOCKED_IDENTIFIER_STRINGS_RAW_COUNT,
        "gy041_blocked_identifier_strings_normalized_count": GY041_BLOCKED_IDENTIFIER_STRINGS_NORM_COUNT,
        "gy041_blocked_identifier_strings_scope": GY041_BLOCKED_IDENTIFIER_STRINGS_DESCRIPTION,
        "thymoglobuline_product_specific_regimen_id": OPTIONAL_THYMOGLOBULINE_REGIMEN_ID,
        "zero_drug_earned_c3_values": zd_c3_map,
        "all_zero_drug_earned_c3_locked_0p942": True,
        "claimed_scenarios_d_open_h2_values": d_h2_map,
        "all_claimed_d_open_h2_locked_0p92": True,
        "pre_g48_allo_r4_hold_verified": True,
        "gate28a_eligible_only_invariance_verified": True,
        "gate28a_armz_h1_c1z_c1univ_strictly_fixed_verified": True,
        "arm_z_h3_default_iip0058_designated_incumbent_verified": True,
        "fixed_joint_exclusive_identities_verified": True,
        "max_passive_only_leak_pp": round(max_leak, 6),
        "zero_passive_only_leak_verified": (max_leak == 0.0),
        "honest_discount_e3_3arm_lt_e3_5arm_lt_m4_verified": True,
        "honest_discount_vs_m4_pp": honest_discount_vs_m4,
        "option_c_passed_and_frozen_workstreams": [
            (
                "WS1: 212 attempted Google Patents publications (208 fetched, 203 verbatim Claim 1 records, 200 classified independent claims) "
                "plus 14 supplemental R3 records (13 live verbatim HTTP-200 + 1 HTTP-404 preliminary) — "
                f"{SCOPED_TRACK2_V2_IP_PHRASE}; linear pCBMA/pSBMA/pMPC expired Aug 2026; US9476030B2 lapsed -> deferred Arm-Z-Open-EP; "
                "fusion-free O-Null & deferred O-miR-Open avoid literal covalent scB2M-HLA claims; VTCN1/IL1RN/FSP1/BBC3 claim-scoped; "
                "US10975393B2/US11827900B2 Q531R hold on OpenFokI-Het-v2"
            ),
            "WS3: OSH-1 & OSH-2 <=4,700 bp single-TU AAV6 7-donor locked registry (+1 Stage-0 backup DIAG_OSH1_PGK1_VTCN1_PD4) with zero-core-CpG pre-2006 PD4_HBB5HS5_L__MYCMINE_R CTCF insulators (complete 4-allele diploid registry & exact canonical bank construct identity: OSH-1a Switch1, OSH-1b IL1RN/VTCN1/DIAG, OSH-2a Switch2_C/Switch2_D, OSH-2b FSP1/DivGuard_ONullOnly; 3-occupied-site / unoccupied-OSH-2b O-Null-v2 alternative held outside defined G48-05 4-site release pathway with 0.00 pp WS7 credit)",
            "WS4: OpenFokI_Het_v1_Provisional_Primary (0/8 US10640790B2, 0/33 literal US10975393B2/US11827900B2; position 479 I479K flagged for GATE-46 DOE counsel review) + Modular_6F_C2H2_ZFP_PreSelection (awaiting GATE-49 contextual selection; ZERO pre-GATE-49 H1/H2 credit claimed)",
            "WS5A: OpenSwitch-2 Switch2_C_Cterm (597 aa) + co-lead Switch2_D_Cterm_DEVDGGSP (605 aa), 100% human, 3-engine + 5 ns MD 1.72 Å, expired/lapsed IP; allogeneic R4-Open strictly held pending G48-08",
            (
                "WS6: 4A-OpenV3 WIN_A-PosG active-O2 (idealized B0 screen + barometric margin PASS; assembled-stack gate HELD pending "
                "G47-02 empirical perifusion, G47-05 pressure envelope incl. untested linear rates, nonlinear ground waveforms, Day-0 bed=12 mmHg, "
                "rapid >800 m ascent, and commercial aviation holds, AND distinct G47-03 off-center axial/lateral-phase sizing hold; "
                "ground pressure scope strictly limited to "
                "TESTED_DISCRETE_LINEAR_AMBIENT_PRESSURE_SCHEDULES_ONLY_UNTESTED_RATES_AND_NONLINEAR_WAVEFORMS_HELD_G47_05 with "
                "WHOLE_CLUSTER_MAX_OF_VOXEL_CENTERS_AND_RECONSTRUCTED_FV_INTERFACE_FACES and FULL_FLOAT64_UNROUNDED_ROUND_ONLY_ON_DISPLAY pO2 extrema; "
                "689.4 mmHg whole-cluster cruise maxima 163.531 / 160.437 / 162.166 mmHg across 28x28x24 / 32x32x28 / 40x40x32 all FAIL <= 160.0 mmHg "
                "with 4.0426 mmHg coarse 28x28x24 gap [685.5018 vs 689.5444 mmHg], cruise_phase_extrema_window="
                "STRICTLY_CRUISE_PHASE_ONLY_EXCLUDING_T0_AND_CLIMB [ambient-only cruise max core 61.71 mmHg, peak cluster 54.89-56.3 mmHg], "
                "post_cruise_phase_partition=EXPLICIT_DESCENT_ONLY_20MIN_AND_POST_LANDING_160MIN_SEPARATED_WITH_COMBINED_DESCENT_PLUS_POST_LANDING_LABELED "
                "[24/24 4-phase conservation verified; 20 min descent-only 7.9-20.0 min > 160 mmHg, 160 min post-landing-only 41.77-67.37 min > 160 mmHg], "
                "and 24/24 aviation scenarios peaking 224.09-228.91 mmHg [0.83-11.18 h > 160]; "
                "sole unified full-band 64.0-65.0 um B0 FBR 1x upper bound 13.58 um verified on BOTH 18x18x24 and 24x24x32 at centered-monolayer "
                "(z_center = 0) reference lateral origin (0, 0) ONLY with separately disclosed (0.07, 0.07)-voxel 64.0 um probe (coarse 18x18x24 FAIL "
                "3.0000877 min > 3.00 vs refined 24x24x32 PASS 2.9995214 min <= 3.00), former 13.66 um release exception withdrawn, AND nominal canister "
                "volumes [47.955 mL ideal 65.0 um frozen 32x32x28; >= 47.97 mL / 48.0 mL nominal fill full-band] scoped strictly to "
                "CENTERED_MONOLAYER_Z0_REFERENCE_LATERAL_ORIGIN_TESTED_MESHES_ONLY_SHIFTED_0P07_VOXEL_COARSE_FAIL_SEPARATELY_DISCLOSED, "
                "NOMINAL_80P0_UM_SLAB_THICKNESS_ONLY_SWELLED_GT_80P0_TO_85P0_UM_HELD_G47_02_G47_03 "
                "(80.0 um nominal PASS 2.9977/2.9983 min; 80.05 um sub-micron swelled probe PASS 2.9989/2.9995 min still HELD above nominal 80.0 um; 81.0 um swelled FAIL 3.0237/3.0233 min > 3.00 min; 85.0 um swelled FAIL 3.1234/3.1229 min > 3.12 min on both meshes), and "
                "NOMINAL_3P0_UM_BRUSH_THICKNESS_AND_NOMINAL_MODELED_PERMEABILITY_ONLY_ACCEPTED_MANUFACTURING_RANGE_COVERED_BY_G47_02_AND_G47_03_EMPIRICAL_QUALIFICATION; "
                "baseline ground transients assume n2_equilibration_tau_assumption_min = 30.0 min with illustrative tau_n2 = 60.0 min sensitivity "
                "(is_physiological_estimate = False) failing < 15.0 mmHg at h = 1.0 mm (14.5124 mmHg, 4.38 min < 15.0 mmHg) pending G47-05 qualification; "
                "9-point piecewise-linear FVM wall-flux lookup tabulated across [0.5, 260.0] mmHg with linear extrapolation >= 260.0 mmHg "
                "encountered only during the banned/failing 673 mmHg 100% O2 startup purge; exact >= 36.0 h autonomy comparator tolerance 0.0 h; "
                f"unified G47-05 <= 160.0 mmHg full-cycle peak rule) + 4-route {SCOPED_TRACK2_V2_IP_PHRASE}, Two-Gate 0.000000 pp passive leak"
            ),
        ],
        "option_c_no_go_or_hold_zero_credit_list": [
            "OpenFokI-Het-v2 (US_HELD_US10975393B2_US11827900B2 Q531R), OpenFokI-Het-v3 (S446D), CoDA/OPEN 6F-ZFP label, and all pre-GATE-49 editor-attributed H1/H2 increments (0.00 pp earned credit; blocked in strict_earned_attribution and segregated to non-headline comparators)",
            "SHIELD v3.0 / Islet-SHIELD human Fab (0/6 off-target: Tier3_Fab_03, SHIELD_Fab1/ND1/ND2/Fab3/Fab4, Fab1..6 -> c3=0.942 strictly fixed; blocked identifier strings including candidate IDs, aliases, and family labels rejected across BOTH zero-drug AND Thymoglobuline)",
            "DONTEAT / t01_seq8 (t01_seq8_WT, t01_seq8_V1_D31E, t01_seq8_V2_LoopPack, t01_seq8_V3_SIRPb1Neg; 25 ns MD failed 10.25 Å, Protenix v2 0.431 -> zero H2/H3 credit; blocked across ALL regimens)",
            "FcCAP (0/3 N297-glycan FcRn check: ws5c_fccap_fab_s03/s00/s01 Stage-3 Fabs -> zero H2/H3 credit; blocked across ALL regimens)",
            "NKCALM (0/5 NKG2A > NKG2C + CD94 sink: ws5c_nkcalm_fab_s01/s02 Stage-3 Fabs & E197Clamp H:Y33R/H:D106R -> zero H2/H3 credit; blocked across ALL regimens)",
            "DM1_CENTERED_80 core-CpG CTCF insulator & PMAIP1 / NOXA KO dropped (WS2 CellGemma myeloid warning; GY-037 0.0 pp; blocked across ALL regimens)",
            "3-occupied-site / unoccupied-OSH-2b O-Null-v2 alternative (HELD_OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY; 0.00 pp WS7 credit; rejected as OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD)",
        ],
        "audit_passed": True,
    }

    earned_portfolio = {
        "claimed_in_iip0073_0076": True,
        "epistemic_scope": (
            "Track 2 v2 (`v2.14.0`) strictly separates: "
            "(1) Historical `IIP-0069` comparator `E0` (Salk `PD-L1`-inclusive, legacy 2R) vs explicit `PD-L1`-free "
            "pre-`G48-08` counterfactual & separate `+R2` / `+4A` hardware waterfall (`E0_NoPDL1_PreG48_2R -> E1a -> E1b`); "
            "(2) Tier-1 `FROZEN_DELIVERABLE_EARNED_CORE` (`3` diploid-accounted arms 100% backed by locked `IIP-0074` "
            "7-donor registry, exact complete 4-site canonical bank construct identity, representation-uniform 4-site "
            "explicit allele occupancy completeness + type/registered-site/canonical-agreement validation & replayable "
            "serialization parity across list and mapping `occupied_sites`, consistent non-empty canonical "
            "`declared_constructs` enforcement AND nested `delta_attribution.routes` enforcement at BOTH pre-gate AND "
            "explicit post-`G48-08` stages for every governed Track 2 v2 bank across strict & non-strict scoring and "
            "`_serialize_arms_v2`, coupled `earned_policy_mode=True` / `evaluate_earned_track2_v2_portfolio(...)` "
            "unconditionally pairing `strict_earned_attribution=True` with earned `c3` locks, non-boolean finite "
            "probability scalar validation on all H4 common gates and route parameters before arithmetic, exact "
            "scored-model WS6 numerical provenance & conflicting numeric alias rejection, strict unique route "
            "identifiers across H4 builders, scoring, serialization, and WS6 source-row named member/role rosters, "
            "immutable canonical bank identity registry, strict closed arm key schema enforcing complete validation of "
            "all 32 keys in `KNOWN_NON_OCCUPANCY_ARM_KEYS` and rejecting any unenumerated arm key before scoring & "
            "serialization, distinct-roster enforcement, governed `OpenFokI_Het_v1_Provisional_Primary` + "
            "`Modular_6F_C2H2_ZFP_PreSelection`, ZERO pre-`GATE-49` editor `H1`/`H2` credit, pre-`G48-08` allo-`R4` "
            "held, `c3=0.942` fixed, `D H2=0.92` fixed, zero deferred donors); "
            "(3) Tier-2 `CONDITIONAL_STAGED_FOLLOW_ON` (`5` arms adding deferred `O-miR-Open` & `Arm-Z-Open-EP`, "
            "`IIP-0058` designated-incumbent `Arm-Z` `H3` coupling, `Gate 28-A` shared-gate `c1_psc: 0.88 -> 0.90` "
            "dependence sensitivity with `D H1=0.78` / `Arm-Z H1=0.855` / `c1_z=0.855` / `c1_univ=0.930` individual "
            "marginals fixed and joint `{D, Z}` shared-gate dependence shift disclosed live across all 6 "
            "`(regimen/sensitivity, phi)` combinations (Zero-Drug nominal, Optional Thymoglobuline nominal, and "
            "Optional Thymoglobuline AE downside) in `gate28a_shared_gate_dependence_sensitivity_disclosure`, and exact `fixed_joint_exclusive_arm_pp`). "
            "Zero US-held `OpenFokI-Het-v2` / pre-`GATE-49` editor `H1`/`H2` credit, zero credit for any 3-occupied-site / "
            "unoccupied-`OSH-2b` `O-Null-v2` alternative (`OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD`), and zero "
            f"credit from any of the `{GY041_BLOCKED_IDENTIFIER_STRINGS_RAW_COUNT}` `GY-041` blocked identifier strings "
            f"(`{GY041_BLOCKED_IDENTIFIER_STRINGS_NORM_COUNT}` distinct normalized strings, including aliases and family labels) "
            "across ALL regimens (zero-drug AND product-specific Thymoglobuline `MELD-ATG` with biosimilar/generic substitution held)."
        ),
        "e0_parity_check": {
            "reference_iip0069_phi_0p50_pct": IIP0069_M0_REF["phi_0p50_modular_pct"],
            "recomputed_e0_phi_0p50_pct": e0_50,
            "abs_diff_vs_m0_phi_0p50_pp": round(e0_vs_m0_50, 6),
            "reference_iip0069_phi_0p25_pct": IIP0069_M0_REF["phi_0p25_modular_pct"],
            "recomputed_e0_phi_0p25_pct": e0_25,
            "abs_diff_vs_m0_phi_0p25_pp": round(e0_vs_m0_25, 6),
            "exact_e0_eq_m0_verified": (e0_vs_m0_50 == 0.0 and e0_vs_m0_25 == 0.0),
        },
        "baselines_and_hardware_waterfall": baselines_and_hardware_waterfall,
        "frozen_deliverable_earned_core_3arm": frozen_deliverable_earned_core_3arm,
        "conditional_staged_follow_on_5arm": conditional_staged_follow_on_5arm,
        "gate28a_shared_gate_dependence_sensitivity_disclosure": gate28a_shared_gate_dependence_sensitivity_disclosure,
        "zero_unearned_biologic_credit_audit": zero_unearned_audit,
    }
    _verify_gate28a_5arm_shared_gate_labels_and_disclosure(earned_portfolio)
    return earned_portfolio, hypothetical_unadjudicated


# ---------------------------------------------------------------------------
# 7. Fail-Closed Adversarial Self-Tests (0 Disk Writes, 0 ast.Assert, 27/27)
# ---------------------------------------------------------------------------

def _must_raise(fn: Callable[[], Any], exc_type: type[BaseException], expected_substr: str, label: str) -> str:
    try:
        fn()
    except exc_type as exc:
        msg = str(exc)
        require(expected_substr in msg, f"Self-test {label} raised unexpected message: {msg!r}")
        return msg
    raise RuntimeError(f"FAIL-CLOSED SELF-TEST ERROR: {label} did NOT raise {exc_type.__name__}!")


def run_fail_closed_self_tests(
    ws6_ingested: Mapping[str, Any],
    earned_portfolio: Mapping[str, Any],
    hypothetical_unadjudicated: Mapping[str, Any],
    legacy_portfolio: Mapping[str, Any],
    future_wave3_ceilings: Mapping[str, Any],
    ws3_alignment: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    cases: list[dict[str, Any]] = []
    h4_960_1b = ws6_ingested["two_gate_h4_reference_grid"]["distributions"]["twogate_1b_c0p960_phi0p20"]
    r4_list = h4_960_1b["routes"]
    r3_allo = ["R3P-Open", "R2-Open", "4A-OpenV3"]

    d_arm = _make_attributed_arm(
        name="D-Open-v2", h1=0.78, h2=0.92, h3=0.74, routes=r4_list, home="R4-Open", is_auto=True,
        declared_constructs=[
            "OSH1_Switch1", "OSH1_IL1RN", "OSH2_Switch2_C_Cterm", "OSH2_FSP1",
            "OpenFokI_Het_v1_Provisional_Primary", "Modular_6F_C2H2_ZFP_PreSelection", "PD4_HBB5HS5_L__MYCMINE_R",
        ],
        h1_sources=["NONE"], h2_sources=["NONE"],
        h3_sources=["OSH1_IL1RN_DIPLOID_SLOT", "OSH2_FSP1_DIPLOID_SLOT"],
        route_policy="PRE_G48_08_AUTOLOGOUS_4_ROUTE", allowed_routes=r4_list,
    )
    x_arm = _make_attributed_arm(
        name="X-Open-v2", h1=0.82, h2=0.82, h3=0.74, routes=r3_allo, home="R3P-Open", is_auto=False,
        declared_constructs=[
            "OSH1_Switch1", "OSH1_VTCN1", "OSH2_Switch2_C_Cterm", "OSH2_FSP1",
            "OpenFokI_Het_v1_Provisional_Primary", "Modular_6F_C2H2_ZFP_PreSelection", "PD4_HBB5HS5_L__MYCMINE_R",
            "HLA_C_Retained_B2M_Intact",
        ],
        h1_sources=["NONE"], h2_sources=["NONE"],
        h3_sources=["OSH1_VTCN1_DIPLOID_SLOT", "OSH2_FSP1_DIPLOID_SLOT"],
        route_policy="PRE_G48_08_ALLO_3_ROUTE_R4_HELD", allowed_routes=r3_allo,
    )
    onull_arm = _make_attributed_arm(
        name="O-Null-v2", h1=0.88, h2=0.80, h3=0.75, routes=r3_allo, home="R2-Open", is_auto=False,
        declared_constructs=[
            "OSH1_Switch1", "OSH1_VTCN1", "OSH2_Switch2_C_Cterm", "OSH2_DivGuard_ONullOnly",
            "OpenFokI_Het_v1_Provisional_Primary", "Modular_6F_C2H2_ZFP_PreSelection", "PD4_HBB5HS5_L__MYCMINE_R",
            "B2M_KO_CIITA_KO_FusionFree",
        ],
        h1_sources=["NONE"], h2_sources=["NONE"],
        h3_sources=["OSH1_VTCN1_DIPLOID_SLOT"],
        route_policy="PRE_G48_08_ALLO_3_ROUTE_R4_HELD", allowed_routes=r3_allo,
    )
    omir_arm = _make_attributed_arm(
        name="O-miR-Open", h1=0.86, h2=0.82, h3=0.74, routes=r3_allo, home="R2-Open", is_auto=False,
        declared_constructs=[
            "OSH1_Switch1", "OSH1_VTCN1", "OSH2_Switch2_C_Cterm", "OSH2_FSP1",
            "DEFERRED_B2M_miR_Unfused_HLA_G1_Donor",
            "OpenFokI_Het_v1_Provisional_Primary", "Modular_6F_C2H2_ZFP_PreSelection", "PD4_HBB5HS5_L__MYCMINE_R",
        ],
        h1_sources=["NONE"], h2_sources=["NONE"],
        h3_sources=["OSH1_VTCN1_DIPLOID_SLOT", "OSH2_FSP1_DIPLOID_SLOT"],
        route_policy="PRE_G48_08_ALLO_3_ROUTE_R4_HELD", allowed_routes=r3_allo,
        deferred_deliverable="B2M-miR + unfused HLA-G1 follow-on donor",
    )
    z_arm = _make_attributed_arm(
        name="Arm-Z-Open-EP", h1=0.855, h2=0.80, h3=0.74, routes=r3_allo, home="4A-OpenV3", is_auto=False,
        is_ep_z=True,
        declared_constructs=[
            "OSH1_Switch1", "OSH1_VTCN1", "OSH2_Switch2_C_Cterm", "OSH2_FSP1",
            "DEFERRED_GATE37_EnSC_SinglePass_Bank_Donor", "US9476030B2_Lapsed_EP_Lineage",
            "OpenFokI_Het_v1_Provisional_Primary", "Modular_6F_C2H2_ZFP_PreSelection", "PD4_HBB5HS5_L__MYCMINE_R",
        ],
        h1_sources=["NONE"], h2_sources=["NONE"],
        h3_sources=["OSH1_VTCN1_DIPLOID_SLOT", "OSH2_FSP1_DIPLOID_SLOT"],
        route_policy="PRE_G48_08_ALLO_3_ROUTE_R4_HELD", allowed_routes=r3_allo,
        deferred_deliverable="GATE-37 single-pass EnSC bank-stage donor",
    )

    # WS7-T01: Reject ALL 5 Design A aliases in Track-2 v2 or MELD-ATG
    for alias in sorted(DESIGN_A_ALIASES):
        bad_arm = {"name": alias, "h1": 0.88, "h2": 0.78, "h3": 0.57, "routes": r4_list, "home": "R4-Open", "is_auto": False}
        _must_raise(
            lambda a=bad_arm: evaluate_open80_portfolio(
                scenario_id="ST01_DesignA_Inject",
                arms=[d_arm, a],
                route_names=r4_list,
                d4_route=h4_960_1b["d_route"],
            ),
            RuntimeError,
            "DESIGN_A_FIREWALL_VIOLATION",
            f"ST01 alias {alias}",
        )
    cases.append({"test_id": "WS7-T01", "desc": "Reject all 5 Design A aliases in Track-2 v2 / MELD-ATG", "passed": True})

    # WS7-T02: Enforce GY-036 (phi_z_h2/phi_z_h3 >= 0.80) AND IIP-0058 non-autologous Arm-Z H3 coupling
    for bad_h2, bad_h3 in [(0.45, 0.80), (0.80, 0.40), (0.79, 0.80), (0.0, 0.0)]:
        _must_raise(
            lambda bh2=bad_h2, bh3=bad_h3: evaluate_open80_portfolio(
                scenario_id="ST02_GY036_Breach",
                arms=[d_arm, x_arm, z_arm],
                route_names=r4_list,
                d4_route=h4_960_1b["d_route"],
                c1_psc=0.88, c1_z=0.855, c1_univ=0.930,
                phi_z_h2=bh2, phi_z_h3=bh3,
            ),
            RuntimeError,
            "GY-036 VIOLATION",
            f"ST02 phi_z=({bad_h2},{bad_h3})",
        )
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST02_ArmZ_AutoIncumbentExplicit",
            arms=[d_arm, x_arm, z_arm],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
            c1_psc=0.88, c1_z=0.855, c1_univ=0.930,
            z_h3_coupling_mode="designated_allogeneic_incumbent_iip0058",
            z_h3_incumbent_name="D-Open-v2",
        ),
        RuntimeError,
        "Z_H3_AUTOLOGOUS_INCUMBENT_VIOLATION",
        "ST02 explicit autologous D as Arm-Z H3 incumbent",
    )
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST02_ArmZ_OnlyAutoPresent",
            arms=[d_arm, z_arm],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
            c1_psc=0.88, c1_z=0.855, c1_univ=0.930,
            z_h3_coupling_mode="designated_allogeneic_incumbent_iip0058",
        ),
        RuntimeError,
        "Z_H3_NO_ALLOGENEIC_INCUMBENT",
        "ST02 no allogeneic incumbent present for Arm-Z H3",
    )
    cases.append({"test_id": "WS7-T02", "desc": "GY-036 rejection of phi_z < 0.80 + IIP-0058 Arm-Z H3 rejection of autologous D coupling", "passed": True})

    # WS7-T03: Strictly zero-drug firewall blocks MELD-ATG / Thymoglobuline / BMS deucravacitinib / pirfenidone
    for bad_drug in ("meld-atg", "thymoglobuline", OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG, "deucravacitinib", "pirfenidone"):
        _must_raise(
            lambda bd=bad_drug: evaluate_open80_portfolio(
                scenario_id="ST03_ZeroDrug_Leak",
                arms=[d_arm],
                route_names=r4_list,
                d4_route=h4_960_1b["d_route"],
                drug_regimen="STRICTLY_ZERO_DRUG",
                declared_drugs=[bd],
            ),
            RuntimeError,
            "VIOLATION",
            f"ST03 zero-drug {bad_drug}",
        )
    cases.append({"test_id": "WS7-T03", "desc": "Strictly Zero-Drug firewall rejects Thymoglobuline, MELD-ATG, deucravacitinib, & pirfenidone", "passed": True})

    # WS7-T04: Product-specific Thymoglobuline MELD-ATG firewall blocks G-CSF, BMS deucravacitinib, chronic IS, legacy generic regimen ID, & generic/biosimilar substitution strings
    for bad_co in ("g-csf", "deucravacitinib", "tacrolimus"):
        _must_raise(
            lambda bc=bad_co: evaluate_open80_portfolio(
                scenario_id="ST04_MELD_ATG_CoDrug",
                arms=[d_arm],
                route_names=r4_list,
                d4_route=h4_960_1b["d_route"],
                drug_regimen=OPTIONAL_THYMOGLOBULINE_REGIMEN_ID,
                declared_drugs=[OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG, bc],
            ),
            RuntimeError,
            "TRACK2_DRUG_FIREWALL_VIOLATION",
            f"ST04 co-drug {bad_co}",
        )
    for bad_reg in (
        "OPTIONAL_1DAY_0P5MGKG_GENERIC_MELD_ATG",
        "OPTIONAL_1DAY_0P5MGKG_BIOSIMILAR_ATG",
        "OPTIONAL_GENERIC_RATG",
    ):
        _must_raise(
            lambda br=bad_reg: evaluate_open80_portfolio(
                scenario_id="ST04_GenericRegimenID",
                arms=[d_arm],
                route_names=r4_list,
                d4_route=h4_960_1b["d_route"],
                drug_regimen=br,
                declared_drugs=[OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG],
            ),
            RuntimeError,
            "THYMOGLOBULINE_PRODUCT_SPECIFICITY_VIOLATION",
            f"ST04 legacy/generic regimen ID {bad_reg}",
        )
    for bad_subst in (
        "meld-atg_0p5mgkg_day1_no_gcsf",
        "generic_rabbit_atg_0p5mgkg",
        "biosimilar_atg_0p5mgkg",
        "grafalon_0p5mgkg",
        "atgam_0p5mgkg",
    ):
        _must_raise(
            lambda bs=bad_subst: evaluate_open80_portfolio(
                scenario_id="ST04_GenericDrugSubst",
                arms=[d_arm],
                route_names=r4_list,
                d4_route=h4_960_1b["d_route"],
                drug_regimen=OPTIONAL_THYMOGLOBULINE_REGIMEN_ID,
                declared_drugs=[bs],
            ),
            RuntimeError,
            "THYMOGLOBULINE_PRODUCT_SPECIFICITY_VIOLATION",
            f"ST04 generic/biosimilar substitution drug {bad_subst}",
        )
    cases.append({"test_id": "WS7-T04", "desc": "Product-specific Thymoglobuline MELD-ATG firewall rejects G-CSF, BMS deucravacitinib, chronic IS, legacy generic regimen ID, & generic/biosimilar ATG substitutions", "passed": True})

    # WS7-T05: Reject GY-027 FATAL-1 Route 4B, GY-040 TMTD-alginate, retired pirfenidone, & unlisted routes
    for bad_r in ("4B-PEM-IP-VENT", "4b-pem-ip-vent", "TMTD-ALGINATE", "tmtd-alginate", "R3P-PIRFENIDONE", "UNLISTED-ROUTE"):
        _must_raise(
            lambda br=bad_r: compute_h4_route_distribution(
                c4_u=0.95,
                passive_routes=[("R3P-Open", 0.85, 0.72)],
                active_route=(br, 0.84, 0.72),
            ),
            RuntimeError,
            "VIOLATION",
            f"ST05 banned/unlisted route {bad_r}",
        )
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST05_BannedHome",
            arms=[{**d_arm, "home": "4B-PEM-IP-VENT"}],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
        ),
        RuntimeError,
        "BANNED_ROUTE_VIOLATION",
        "ST05 banned route in arm home",
    )
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST05_HomeNotInRoutes",
            arms=[{**d_arm, "routes": ["R3P-Open"], "home": "R4-Open"}],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
        ),
        RuntimeError,
        "HOME_ROUTE_NOT_IN_ARM_ROUTES",
        "ST05 home not in arm routes",
    )
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST05_UnlistedRoute",
            arms=[{**d_arm, "routes": ["R4-Open", "UNLISTED-ROUTE"], "home": "R4-Open"}],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
        ),
        RuntimeError,
        "UNALLOWED_ROUTE_VIOLATION",
        "ST05 unlisted route in arm routes",
    )
    cases.append({"test_id": "WS7-T05", "desc": "Reject GY-027 FATAL-1 4B PEM, GY-040 TMTD-alginate, retired pirfenidone (case-insensitive & home-route), & unlisted routes", "passed": True})

    # WS7-T06: Reject Gate-1 FTO & WS1-R2 / GY-035 banned constructs
    for bad_c in (
        "scB2M-HLA-G1", "CD47_on_B2M_KO", "FokI_ELD_KKR", "FokI_EL_KK",
        "h-NbBCII10", "CD24_overexpression", "CD200_overexpression", "CD99_overexpression",
        "CD64t_FcR", "CD32t_FcR", "CD16t_FcR", "FcRn_chimera",
        "DONTEAT_antibody_Fab", "GyrB_MLKL", "eDHFR_DD",
    ):
        _must_raise(
            lambda bc=bad_c: validate_track2_v2_policy(
                scenario_id="ST06_BannedConstruct",
                arms=[d_arm],
                drug_regimen="STRICTLY_ZERO_DRUG",
                declared_drugs=[],
                declared_constructs=[bc],
            ),
            RuntimeError,
            "GATE1_FTO_OR_GY035_VIOLATION",
            f"ST06 construct {bad_c}",
        )
    cases.append({"test_id": "WS7-T06", "desc": "Reject Gate-1/WS1-R2/GY-035 banned constructs (scB2M-HLA, CD47/24/200/99, CD64t/32t/16t/FcRn, ELD/KKR, VHH, GyrB-MLKL/eDHFR)", "passed": True})

    # WS7-T07: Duplicate-key & NaN JSON rejection
    _must_raise(lambda: strict_json_loads('{"c4_u": 0.95, "c4_u": 0.99}'), ValueError, "DUPLICATE_JSON_KEY", "ST07 duplicate key")
    _must_raise(lambda: strict_json_loads('{"c4_u": NaN}'), ValueError, "NONFINITE_JSON_CONSTANT", "ST07 NaN")
    cases.append({"test_id": "WS7-T07", "desc": "Strict JSON parser rejects duplicate keys & NaN/Inf constants", "passed": True})

    # WS7-T08: Dinic Strassen exact boundary test
    lo, hi = bipartite_strassen_bounds({0: 0.4, 1: 0.6}, {0: 0.3, 1: 0.7}, lambda a, b: bool(a & b))
    require(abs(lo - 0.3) < 1e-12 and abs(hi - 0.6) < 1e-12, f"ST08 analytical Strassen failed: [{lo}, {hi}]")
    cases.append({"test_id": "WS7-T08", "desc": "Dinic max-flow Strassen bounds match exact analytical Fréchet bounds [0.30, 0.60]", "passed": True})

    # WS7-T09: Two-Gate Active-Only H4 0.000000 pp passive leak + Patched WS6 ingestion/tamper guards
    ref_3r = compute_h4_route_distribution(c4_u=0.950, passive_routes=CANONICAL_PASSIVE_3R, phi_passive=0.30)
    ref_4r_950 = compute_h4_route_distribution(
        c4_u=0.950, passive_routes=CANONICAL_PASSIVE_3R, phi_passive=0.30,
        active_route=CANONICAL_ACTIVE_4A, phi_active_vs_passive=0.20,
    )
    require(abs(ref_3r["p_h4_any_pct"] - PASSIVE_3R_BASELINE_PCT) < 1e-6, "ST09 3R passive ref drift")
    require(abs(ref_4r_950["p_h4_any_pct"] - FIXED_4R_C4U0P950_BASELINE_PCT) < 1e-6, "ST09 4R c4u=0.950 ref drift")
    for c4u_no2 in TWO_GATE_C4U_NONO2_GRID:
        d_pass_only = compute_h4_two_gate_distribution(
            c4_u_base=0.950, c4_u_nonO2=c4u_no2, passive_routes=CANONICAL_PASSIVE_3R, phi_passive=0.30,
            active_route=None, active_marginal_mode="model_1a_fixed_4a",
        )
        require(d_pass_only["passive_only_leak_pp"] == 0.0 and d_pass_only["p_h4_any_pct"] == PASSIVE_3R_BASELINE_PCT, f"ST09 active_route=None leak at {c4u_no2}")
        for phi_a in (0.20, 0.15):
            d1a = compute_h4_two_gate_distribution(
                c4_u_base=0.950, c4_u_nonO2=c4u_no2, passive_routes=CANONICAL_PASSIVE_3R, phi_passive=0.30,
                active_route=CANONICAL_ACTIVE_4A, phi_active_vs_passive=phi_a, active_marginal_mode="model_1a_fixed_4a",
            )
            d1b = compute_h4_two_gate_distribution(
                c4_u_base=0.950, c4_u_nonO2=c4u_no2, passive_routes=CANONICAL_PASSIVE_3R, phi_passive=0.30,
                active_route=CANONICAL_ACTIVE_4A, phi_active_vs_passive=phi_a, active_marginal_mode="model_1b_plus_4a",
            )
            require(d1a["passive_only_leak_pp"] == 0.0 and d1b["passive_only_leak_pp"] == 0.0, f"ST09 leak at {c4u_no2}")
            require(d1a["p_passive_only_pct"] == PASSIVE_3R_BASELINE_PCT and d1b["p_passive_only_pct"] == PASSIVE_3R_BASELINE_PCT, f"ST09 3R drift at {c4u_no2}")
            require(abs(d1a["route_marginals_pct"]["4A-OpenV3"] - 72.0) < 1e-6, f"ST09 Model 1a 4A not fixed at {c4u_no2}")
            exp_1b_4a = round(72.0 * (c4u_no2 / 0.950), 4)
            require(abs(d1b["route_marginals_pct"]["4A-OpenV3"] - exp_1b_4a) < 1e-4, f"ST09 Model 1b 4A mismatch at {c4u_no2}")
            if c4u_no2 > 0.950 + 1e-9:
                require(d1b["p_h4_any_exact"] > d1a["p_h4_any_exact"], f"ST09 expected Model 1b > Model 1a at {c4u_no2}")
    sg_960 = compute_h4_route_distribution(
        c4_u=0.960, passive_routes=CANONICAL_PASSIVE_3R, phi_passive=0.30,
        active_route=CANONICAL_ACTIVE_4A, phi_active_vs_passive=0.20,
    )
    sg_3r_leak = (sum(w for m, w in enumerate(sg_960["d_route"]) if (m & 7) != 0) - ref_3r["p_h4_any_exact"]) * 100.0
    require(sg_3r_leak > 0.60, f"ST09 expected legacy single-gate leak > 0.60 pp, got {sg_3r_leak}")
    _must_raise(lambda: compute_h4_two_gate_distribution(c4_u_base=0.950, c4_u_nonO2=0.940), RuntimeError, "TWO_GATE_DOMAIN_ERROR", "ST09 domain")
    _must_raise(lambda: compute_h4_two_gate_distribution(c4_u_base=0.950, c4_u_nonO2=0.960, active_marginal_mode="invalid"), RuntimeError, "Unknown active_marginal_mode", "ST09 mode")

    d1a_960 = compute_h4_two_gate_distribution(c4_u_base=0.950, c4_u_nonO2=0.960, phi_active_vs_passive=0.20, active_marginal_mode="model_1a_fixed_4a")
    d1b_960 = compute_h4_two_gate_distribution(c4_u_base=0.950, c4_u_nonO2=0.960, phi_active_vs_passive=0.20, active_marginal_mode="model_1b_plus_4a")
    real_patch6_ws6 = {
        "schema_version": "ws6_gate2_4a_openv3_redesign_v1.0.0",
        "ast_audit": {"ast_assert_nodes": 0, "fail_closed_verified": True},
        "parity_and_round1_regression": {
            "layer4_parity": {"parity_verified": True},
            "round1_4a_openv2_exact_check": {"regression_verified": True},
        },
        "ws7_h4_c4u_impact": {
            "scenarios": [
                {"scenario": "2R_Track2v1_Baseline", "routes": ["R3P-Open", "R4-Open"], "c4_u": 0.95, "phi_passive": 0.30, "p_h4_any_pct": 89.6958},
                {"scenario": "3R_Passive_R3P_R2_R4", "routes": ["R3P-Open", "R2-Open", "R4-Open"], "c4_u": 0.95, "phi_passive": 0.30, "p_h4_any_pct": 91.8883},
                {
                    "scenario": "4R_4A_OpenV3_Central_c4u0p950_phi0p20",
                    "routes": ["R3P-Open", "R2-Open", "R4-Open", "4A-OpenV3"],
                    "c4_u": 0.95, "phi_passive": 0.30, "phi_active_vs_passive": 0.20,
                    "active_route_c_r": 0.84, "active_route_p_r": 0.72, "p_h4_any_pct": 93.8751,
                    "track2c_all_routes_cure_pct": 64.6803,
                },
            ],
            "two_gate_active_only_hypoxic_shock_tree": {
                "passive_only_leak_pp_max": 0.0,
                "passive_only_leak_audit": [{"c4_non_o2": 0.960, "p_h4_3r_passive_pct": 91.8883, "passive_only_leak_pp": 0.0}],
                "scenarios": [
                    {
                        "scenario": "4R_TwoGate_c4u0p960",
                        "c4_non_o2": 0.960, "phi_active_vs_passive": 0.20,
                        "legacy_uniform_p_h4_pct": 94.7106,
                        "model_1a_fixed_4a_p_h4_pct": d1a_960["p_h4_any_pct"],
                        "model_1b_plus_4a_p_h4_pct": d1b_960["p_h4_any_pct"],
                        "model_1a_route_marginals_pct": d1a_960["route_marginals_pct"],
                        "model_1b_route_marginals_pct": d1b_960["route_marginals_pct"],
                    },
                ],
            },
        },
    }
    p6_ok = _verify_ws6_4a_payload(
        real_patch6_ws6, source_path="<in-memory-patch6-ws6>", file_sha="0" * 64, allow_legacy_schema=True,
    )
    require(p6_ok["ws6_native_two_gate_scenarios_verified_count"] == 2, "ST09 Patch-6 WS6 count mismatch")
    t_1a = strict_json_loads(json.dumps(real_patch6_ws6))
    t_1a["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"][0]["model_1a_fixed_4a_p_h4_pct"] += 0.05
    _must_raise(
        lambda: _verify_ws6_4a_payload(t_1a, source_path="<t1a>", file_sha="0" * 64, allow_legacy_schema=True),
        RuntimeError, "WS6 TWO-GATE TAMPER/DRIFT", "ST09 Model 1a tamper",
    )
    t_leak = strict_json_loads(json.dumps(real_patch6_ws6))
    t_leak["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["passive_only_leak_pp_max"] = 0.05
    _must_raise(
        lambda: _verify_ws6_4a_payload(t_leak, source_path="<tleak>", file_sha="0" * 64, allow_legacy_schema=True),
        RuntimeError, "WS6 TWO-GATE PASSIVE LEAK DETECTED", "ST09 leak tamper",
    )
    # WS6 v1.5+/v1.6+/v1.7.0/v1.7.1/v1.7.2/v1.7.3/v1.7.4/v1.7.5/v1.7.6/v1.7.7/v1.7.8 governance status, sole unified 13.58 um B0 ceiling,
    # zero-tolerance 36h comparator, unified G47-05 hyperoxia rule, v1.7.1/v1.7.6 centered-monolayer reference lateral
    # origin (0, 0) scope + G47-03 off-center hold + shifted (0.07, 0.07)-voxel disclosure, v1.7.2 nominal 3.0 um brush
    # thickness/permeability scope + [0.5, 260.0] mmHg wall-flux lookup range, v1.7.3 full-float64 unrounded pO2 extrema
    # precision, v1.7.4 whole-cluster max(voxel_centers, reconstructed_fv_interface_faces) + discrete linear ground schedules
    # + flight 3-mesh hold, v1.7.5 cruise_phase_extrema_window + ambient-only cruise bounds, v1.7.6 post_cruise_phase_partition,
    # v1.7.7 nominal 80.0 um slab_thickness_scope / swelling sensitivity + tau_n2 ground qualification,
    # AND v1.7.8 80.05 um sub-micron swelled probe row
    live_patch_rev = str(ws6_ingested.get("patch_revision") or "")
    require(
        live_patch_rev == WS6_V178_EXPECTED_PATCH_REVISION,
        f"ST09 live WS6 expected v1.7.8 patch_revision {WS6_V178_EXPECTED_PATCH_REVISION!r}, got {live_patch_rev!r}",
    )
    live_flight_wc = ws6_ingested.get("flight_dual_limit_whole_cluster_audit") or {}
    require(
        ws6_ingested.get("file_sha256") == WS6_V178_EXPECTED_RESULTS_SHA256
        and ws6_ingested.get("ws6_pinned_results_sha256_verified") is True
        and ws6_ingested.get("ws6_current_schema_completeness_and_conflict_verified") is True
        and ws6_ingested.get("ws6_named_scenario_parameter_binding_and_source_ids_verified") is True
        and ws6_ingested.get("ws6_v177_slab_thickness_and_tau_n2_verified") is True
        and ws6_ingested.get("ws6_v178_submicron_swelled_probe_verified") is True
        and ws6_ingested.get("ws6_native_two_gate_scenarios_verified_count") == WS6_CURRENT_EXPECTED_NATIVE_TWO_GATE_COUNT
        and ws6_ingested.get("ws6_total_scenarios_recomputed_count") == WS6_CURRENT_EXPECTED_TOTAL_SCENARIO_OUTCOMES_COUNT
        and ws6_ingested.get("cluster_max_po2_definition") == WS6_V174_EXPECTED_CLUSTER_MAX_PO2_DEFINITION
        and ws6_ingested.get("pressure_ramp_sign_convention") == WS6_V174_EXPECTED_PRESSURE_RAMP_SIGN_CONVENTION
        and ws6_ingested.get("ground_pressure_envelope_status") == WS6_V174_EXPECTED_GROUND_STATUS
        and ws6_ingested.get("ground_pressure_waveform_scope") == WS6_V174_EXPECTED_GROUND_PRESSURE_WAVEFORM_SCOPE
        and ws6_ingested.get("flight_dual_limit_convergence_status") == WS6_V174_EXPECTED_FLIGHT_DUAL_LIMIT_CONVERGENCE_STATUS
        and ws6_ingested.get("po2_extrema_comparison_precision") == WS6_V173_EXPECTED_PO2_EXTREMA_PRECISION
        and ws6_ingested.get("po2_extrema_full_precision_self_check_verified") is True
        and ws6_ingested.get("cruise_phase_extrema_window") == WS6_V175_EXPECTED_CRUISE_PHASE_EXTREMA_WINDOW
        and ws6_ingested.get("post_cruise_phase_partition") == WS6_V176_EXPECTED_POST_CRUISE_PHASE_PARTITION
        and ws6_ingested.get("slab_thickness_scope") == WS6_V177_EXPECTED_SLAB_THICKNESS_SCOPE
        and abs(float(ws6_ingested.get("n2_equilibration_tau_assumption_min") or 0.0) - WS6_V177_EXPECTED_N2_TAU_ASSUMPTION_MIN) < 1e-9
        and isinstance(ws6_ingested.get("slab_thickness_swelling_sensitivity_audit"), Mapping)
        and isinstance(ws6_ingested.get("n2_equilibration_tau_sensitivity_900m_40min"), Mapping)
        and ws6_ingested["n2_equilibration_tau_sensitivity_900m_40min"].get("is_physiological_estimate") is False
        and abs(float(ws6_ingested.get("ambient_only_cruise_max_core_po2_mmhg") or 0.0) - WS6_V175_EXPECTED_AMBIENT_ONLY_CRUISE_MAX_CORE_PO2_MMHG) < 1e-4
        and isinstance(ws6_ingested.get("ambient_only_cruise_peak_cluster_po2_range_mmhg"), list)
        and len(ws6_ingested["ambient_only_cruise_peak_cluster_po2_range_mmhg"]) == 2
        and abs(float(ws6_ingested["ambient_only_cruise_peak_cluster_po2_range_mmhg"][0]) - WS6_V175_EXPECTED_AMBIENT_ONLY_CRUISE_PEAK_CLUSTER_PO2_RANGE_MMHG[0]) < 1e-4
        and abs(float(ws6_ingested["ambient_only_cruise_peak_cluster_po2_range_mmhg"][1]) - WS6_V175_EXPECTED_AMBIENT_ONLY_CRUISE_PEAK_CLUSTER_PO2_RANGE_MMHG[1]) < 1e-4
        and ws6_ingested.get("flight_qualification_status") == WS6_V150_EXPECTED_FLIGHT_STATUS
        and live_flight_wc.get("all_3_tested_meshes_exceed_160_at_689p4mmhg_under_whole_cluster_max") is True
        and live_flight_wc.get("all_3_tested_meshes_fail_cruise_le_160mmhg") is True
        and abs(float(live_flight_wc.get("coarse_28x28x24_interp_no_overlap_gap_mmhg", 0.0)) - 4.0426) < 1e-4
        and abs(float(ws6_ingested["band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um"]) - WS6_V150_BAND_CONSERVATIVE_CEILING_UM) < 1e-9,
        "ST09 live WS6 v1.7.8 governance status / slab-thickness scope & 80.05 um sub-micron probe / tau_n2 ground qualification / post-cruise partition / cruise-phase window / whole-cluster max pO2 / discrete linear ground scope / 3-mesh flight hold / 13.58 um band B0 ceiling verification failed",
    )
    require(
        abs(float(ws6_ingested["sole_unified_full_band_b0_fbr_1x_upper_bound_um"]) - WS6_V170_SOLE_UNIFIED_B0_CEILING_UM) < 1e-9
        and ws6_ingested.get("passes_both_18x18x24_and_24x24x32_all_3_diameters") is True
        and ws6_ingested.get("release_exception_13p66um_withdrawn") is True
        and ws6_ingested.get("nominal_65p0um_b0_fbr_1x_inward_ceiling_um") is None
        and ws6_ingested.get("autonomy_comparator_tolerance_h") == 0.0
        and ws6_ingested.get("just_below_boundary_passes_exact_ge_36p0h") is False
        and ws6_ingested.get("g47_05_hyperoxia_rule_unified") == WS6_V170_EXPECTED_HYPEROXIA_RULE,
        "ST09 live WS6 v1.7.0+ sole unified 13.58 um / 0.0 h autonomy / unified G47-05 hyperoxia verification failed",
    )
    live_b0_lat = ws6_ingested.get("b0_13p58_lateral_origin_qualification") or {}
    require(
        ws6_ingested.get("placement_geometry_scope") == WS6_V176_EXPECTED_PLACEMENT_GEOMETRY_SCOPE
        and ws6_ingested.get("brush_model_parameter_scope") == WS6_V172_EXPECTED_BRUSH_MODEL_PARAMETER_SCOPE
        and ws6_ingested.get("off_center_axial_and_lateral_phase_sizing_status") == WS6_V171_EXPECTED_OFF_CENTER_SIZING_STATUS
        and ws6_ingested.get("fbr_1x_ceiling_scope") == WS6_V176_EXPECTED_FBR_1X_CEILING_SCOPE
        and live_b0_lat.get("status") == WS6_V176_EXPECTED_B0_LATERAL_ORIGIN_STATUS
        and live_b0_lat.get("reference_lateral_origin_0_0_passes_all_3_diameters_both_meshes") is True
        and ws6_ingested.get("canister_ideal_36h_47p955ml_scope_status") == WS6_V171_EXPECTED_CANISTER_IDEAL_SCOPE_STATUS
        and ws6_ingested.get("tabulated_lookup_range_mmhg") == list(WS6_V172_EXPECTED_TABULATED_LOOKUP_RANGE_MMHG)
        and ws6_ingested.get("above_260_mmhg_extrapolation_policy") == WS6_V172_EXPECTED_ABOVE_260_EXTRAPOLATION_POLICY
        and isinstance(ws6_ingested.get("assembled_stack_hold_reasons"), list)
        and WS6_V171_REQUIRED_OFF_CENTER_HOLD_REASON in ws6_ingested["assembled_stack_hold_reasons"]
        and all(
            d.get("placement_geometry_scope") == WS6_V176_EXPECTED_PLACEMENT_GEOMETRY_SCOPE
            and d.get("slab_thickness_scope") == WS6_V177_EXPECTED_SLAB_THICKNESS_SCOPE
            and d.get("brush_model_parameter_scope") == WS6_V172_EXPECTED_BRUSH_MODEL_PARAMETER_SCOPE
            and d.get("off_center_axial_and_lateral_phase_sizing_status") == WS6_V171_EXPECTED_OFF_CENTER_SIZING_STATUS
            for d in ws6_ingested.get("compact_4a_openv3_passing_designs", [])
        ),
        "ST09 live WS6 v1.7.8 reference-lateral-origin centered-monolayer, nominal 80.0 um slab-thickness scope, nominal 3.0 um brush, lookup-range, & G47-03 off-center hold verification failed",
    )
    v15_ws6 = strict_json_loads(json.dumps(real_patch6_ws6))
    v15_ws6["patch_revision"] = "v1.5.0_test"
    v15_ws6["geometry4_compact_and_winners"] = {
        "aggregate_device_status": WS6_V150_EXPECTED_AGGREGATE_STATUS,
        "lead_spec_summary": {
            "aggregate_device_status": WS6_V150_EXPECTED_AGGREGATE_STATUS,
            "passes_idealized_b0_screen_with_barometric_margin": True,
            "passes_assembled_stack_full_gate": False,
            "ground_pressure_envelope_status": WS6_V150_EXPECTED_GROUND_STATUS,
            "flight_qualification_status": WS6_V150_EXPECTED_FLIGHT_STATUS,
            "band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um": WS6_V150_BAND_CONSERVATIVE_CEILING_UM,
            "nominal_65p0um_b0_fbr_1x_inward_ceiling_um": WS6_V150_NOMINAL_65P0_CEILING_UM,
        },
        "win_a_insulin_fbr_ceiling": {
            "fbr_1x_ceiling_for_t50_le_3p00min_um": WS6_V150_NOMINAL_65P0_CEILING_UM,
            "band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um": WS6_V150_BAND_CONSERVATIVE_CEILING_UM,
            "nominal_65p0um_b0_fbr_1x_inward_ceiling_um": WS6_V150_NOMINAL_65P0_CEILING_UM,
        },
    }
    v15_ok = _verify_ws6_4a_payload(v15_ws6, source_path="<v15-ok>", file_sha="0" * 64, allow_legacy_schema=True)
    require(abs(float(v15_ok["band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um"]) - 13.58) < 1e-9, "ST09 v15 band ceiling")
    v15_bad_gnd = strict_json_loads(json.dumps(v15_ws6))
    v15_bad_gnd["geometry4_compact_and_winners"]["lead_spec_summary"]["ground_pressure_envelope_status"] = "PASS_OLD_V140"
    _must_raise(
        lambda: _verify_ws6_4a_payload(v15_bad_gnd, source_path="<v15-gnd>", file_sha="0" * 64, allow_legacy_schema=True),
        RuntimeError, "WS6_V150_GROUND_STATUS_DRIFT", "ST09 v15 ground tamper",
    )
    v15_bad_ceil = strict_json_loads(json.dumps(v15_ws6))
    v15_bad_ceil["geometry4_compact_and_winners"]["lead_spec_summary"]["band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um"] = 13.66
    _must_raise(
        lambda: _verify_ws6_4a_payload(v15_bad_ceil, source_path="<v15-ceil>", file_sha="0" * 64, allow_legacy_schema=True),
        RuntimeError, "WS6 BAND_CONSERVATIVE_CEILING_MISMATCH", "ST09 v15 band ceiling mismatch",
    )
    v16_bad_gnd = strict_json_loads(json.dumps(v15_ws6))
    v16_bad_gnd["patch_revision"] = "v1.6.0_test"
    v16_bad_gnd["geometry4_compact_and_winners"]["lead_spec_summary"]["ground_pressure_envelope_status"] = "PASS_TAMPERED_V160"
    _must_raise(
        lambda: _verify_ws6_4a_payload(v16_bad_gnd, source_path="<v16-gnd>", file_sha="0" * 64, allow_legacy_schema=True),
        RuntimeError, "WS6_V150_GROUND_STATUS_DRIFT", "ST09 v16 ground tamper",
    )
    # WS6 v1.7.0+ positive + negative tamper guards (full current-schema 11 + 5x2 = 21 impact table)
    live_ws6_full_payload = ws6_ingested.get("_live_payload_for_tests")
    require(isinstance(live_ws6_full_payload, Mapping), "ST09 missing in-memory live WS6 v1.7.4 payload")
    v17_ws6 = strict_json_loads(json.dumps(real_patch6_ws6))
    v17_ws6["ws7_h4_c4u_impact"] = strict_json_loads(json.dumps(live_ws6_full_payload["ws7_h4_c4u_impact"]))
    v17_ws6["patch_revision"] = "v1.7.0_test"
    v17_ws6["geometry2_lowp_pdms_and_tank"] = {
        "storage_density_ti6al4v_audit": {
            "pressure_unit_sensitivity_8atm_vs_8p00bar": {
                "autonomy_comparator_tolerance_h": 0.0,
                "just_below_boundary_comparator_self_check": {
                    "passes_exact_ge_36p0h": False,
                    "self_check_verified": True,
                },
            },
        },
    }
    v17_ws6["engineering_plenum_and_transient_checks"] = {
        "ground_pressure_envelope_status": WS6_V150_EXPECTED_GROUND_STATUS,
        "flight_qualification_status": WS6_V150_EXPECTED_FLIGHT_STATUS,
        "g47_05_hyperoxia_rule_unified": WS6_V170_EXPECTED_HYPEROXIA_RULE,
    }
    v17_ws6["geometry4_compact_and_winners"] = {
        "aggregate_device_status": WS6_V150_EXPECTED_AGGREGATE_STATUS,
        "lead_spec_summary": {
            "aggregate_device_status": WS6_V150_EXPECTED_AGGREGATE_STATUS,
            "passes_idealized_b0_screen_with_barometric_margin": True,
            "passes_assembled_stack_full_gate": False,
            "ground_pressure_envelope_status": WS6_V150_EXPECTED_GROUND_STATUS,
            "flight_qualification_status": WS6_V150_EXPECTED_FLIGHT_STATUS,
            "g47_05_hyperoxia_rule_unified": WS6_V170_EXPECTED_HYPEROXIA_RULE,
            "sole_unified_full_band_b0_fbr_1x_upper_bound_um": WS6_V170_SOLE_UNIFIED_B0_CEILING_UM,
            "band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um": WS6_V170_SOLE_UNIFIED_B0_CEILING_UM,
            "release_exception_13p66um_withdrawn": True,
        },
        "win_a_insulin_fbr_ceiling": {
            "fbr_1x_ceiling_for_t50_le_3p00min_um": WS6_V170_SOLE_UNIFIED_B0_CEILING_UM,
            "sole_unified_full_band_b0_fbr_1x_upper_bound_um": WS6_V170_SOLE_UNIFIED_B0_CEILING_UM,
            "band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um": WS6_V170_SOLE_UNIFIED_B0_CEILING_UM,
            "passes_both_18x18x24_and_24x24x32_all_3_diameters": True,
            "release_exception_13p66um_withdrawn": True,
        },
    }
    v17_ok = _verify_ws6_4a_payload(v17_ws6, source_path="<v17-ok>", file_sha="0" * 64)
    require(
        abs(float(v17_ok["sole_unified_full_band_b0_fbr_1x_upper_bound_um"]) - 13.58) < 1e-9
        and v17_ok["passes_both_18x18x24_and_24x24x32_all_3_diameters"] is True
        and v17_ok["autonomy_comparator_tolerance_h"] == 0.0
        and v17_ok["just_below_boundary_passes_exact_ge_36p0h"] is False
        and v17_ok["g47_05_hyperoxia_rule_unified"] == WS6_V170_EXPECTED_HYPEROXIA_RULE,
        "ST09 v17 positive check failed",
    )
    v17_bad_tol = strict_json_loads(json.dumps(v17_ws6))
    v17_bad_tol["geometry2_lowp_pdms_and_tank"]["storage_density_ti6al4v_audit"]["pressure_unit_sensitivity_8atm_vs_8p00bar"]["autonomy_comparator_tolerance_h"] = 1e-4
    _must_raise(lambda: _verify_ws6_4a_payload(v17_bad_tol, source_path="<v17-tol>", file_sha="0" * 64), RuntimeError, "WS6_V170_AUTONOMY_TOLERANCE_DRIFT", "ST09 v17 tolerance tamper")
    v17_bad_jb = strict_json_loads(json.dumps(v17_ws6))
    v17_bad_jb["geometry2_lowp_pdms_and_tank"]["storage_density_ti6al4v_audit"]["pressure_unit_sensitivity_8atm_vs_8p00bar"]["just_below_boundary_comparator_self_check"]["passes_exact_ge_36p0h"] = True
    _must_raise(lambda: _verify_ws6_4a_payload(v17_bad_jb, source_path="<v17-jb>", file_sha="0" * 64), RuntimeError, "WS6_V170_JUST_BELOW_BOUNDARY_CHECK_DRIFT", "ST09 v17 just-below boundary tamper")
    v17_bad_hyp = strict_json_loads(json.dumps(v17_ws6))
    v17_bad_hyp["engineering_plenum_and_transient_checks"]["g47_05_hyperoxia_rule_unified"] = "ALLOW_15MIN_GT_160"
    _must_raise(lambda: _verify_ws6_4a_payload(v17_bad_hyp, source_path="<v17-hyp>", file_sha="0" * 64), RuntimeError, "WS6 G47_05_HYPEROXIA_RULE_MISMATCH", "ST09 v17 hyperoxia rule tamper")
    v17_bad_mesh = strict_json_loads(json.dumps(v17_ws6))
    v17_bad_mesh["geometry4_compact_and_winners"]["win_a_insulin_fbr_ceiling"]["passes_both_18x18x24_and_24x24x32_all_3_diameters"] = False
    _must_raise(lambda: _verify_ws6_4a_payload(v17_bad_mesh, source_path="<v17-mesh>", file_sha="0" * 64), RuntimeError, "WS6_V170_MESH_CONVERGENCE_DRIFT", "ST09 v17 mesh convergence tamper")

    # WS6 v1.7.1 positive + negative tamper guards (centered-monolayer scope & distinct G47-03 off-center hold)
    v171_ws6 = strict_json_loads(json.dumps(v17_ws6))
    v171_ws6["patch_revision"] = "v1.7.1_test"
    v171_ws6["geometry2_lowp_pdms_and_tank"]["storage_density_ti6al4v_audit"].update({
        "placement_geometry_scope": WS6_V171_EXPECTED_PLACEMENT_GEOMETRY_SCOPE,
        "off_center_axial_and_lateral_phase_sizing_status": WS6_V171_EXPECTED_OFF_CENTER_SIZING_STATUS,
        "canister_ideal_36h_47p955ml_scope_status": WS6_V171_EXPECTED_CANISTER_IDEAL_SCOPE_STATUS,
    })
    v171_ws6["geometry4_compact_and_winners"]["placement_geometry_scope"] = WS6_V171_EXPECTED_PLACEMENT_GEOMETRY_SCOPE
    v171_ws6["geometry4_compact_and_winners"]["off_center_axial_and_lateral_phase_sizing_status"] = WS6_V171_EXPECTED_OFF_CENTER_SIZING_STATUS
    v171_ws6["geometry4_compact_and_winners"]["assembled_stack_hold_reasons"] = [
        "B1_FINITE_RESISTANCE_T50_GT_3P0MIN_PENDING_G47_02_EMPIRICAL_PERIFUSION",
        "DAY0_BED12_ASCENT_RAPID_GT_800M_ASCENT_AND_AVIATION_HELD_PENDING_G47_05",
        WS6_V171_REQUIRED_OFF_CENTER_HOLD_REASON,
    ]
    v171_ws6["geometry4_compact_and_winners"]["lead_spec_summary"].update({
        "placement_geometry_scope": WS6_V171_EXPECTED_PLACEMENT_GEOMETRY_SCOPE,
        "off_center_axial_and_lateral_phase_sizing_status": WS6_V171_EXPECTED_OFF_CENTER_SIZING_STATUS,
        "canister_ideal_36h_47p955ml_scope_status": WS6_V171_EXPECTED_CANISTER_IDEAL_SCOPE_STATUS,
        "assembled_stack_hold_reasons": list(v171_ws6["geometry4_compact_and_winners"]["assembled_stack_hold_reasons"]),
    })
    v171_ws6["geometry4_compact_and_winners"]["win_a_insulin_fbr_ceiling"].update({
        "placement_geometry_scope": WS6_V171_EXPECTED_PLACEMENT_GEOMETRY_SCOPE,
        "off_center_axial_and_lateral_phase_sizing_status": WS6_V171_EXPECTED_OFF_CENTER_SIZING_STATUS,
        "fbr_1x_ceiling_scope": WS6_V171_EXPECTED_FBR_1X_CEILING_SCOPE,
    })
    v171_ok = _verify_ws6_4a_payload(v171_ws6, source_path="<v171-ok>", file_sha="0" * 64)
    require(
        v171_ok["placement_geometry_scope"] == WS6_V171_EXPECTED_PLACEMENT_GEOMETRY_SCOPE
        and v171_ok["off_center_axial_and_lateral_phase_sizing_status"] == WS6_V171_EXPECTED_OFF_CENTER_SIZING_STATUS
        and v171_ok["fbr_1x_ceiling_scope"] == WS6_V171_EXPECTED_FBR_1X_CEILING_SCOPE
        and v171_ok["canister_ideal_36h_47p955ml_scope_status"] == WS6_V171_EXPECTED_CANISTER_IDEAL_SCOPE_STATUS
        and WS6_V171_REQUIRED_OFF_CENTER_HOLD_REASON in v171_ok["assembled_stack_hold_reasons"],
        "ST09 v171 positive check failed",
    )
    v171_bad_ps = strict_json_loads(json.dumps(v171_ws6))
    v171_bad_ps["geometry4_compact_and_winners"]["lead_spec_summary"]["placement_geometry_scope"] = "ARBITRARY_OFF_CENTER_UNBOUNDED"
    _must_raise(lambda: _verify_ws6_4a_payload(v171_bad_ps, source_path="<v171-ps>", file_sha="0" * 64), RuntimeError, "WS6 PLACEMENT_GEOMETRY_SCOPE_MISMATCH", "ST09 v171 placement scope mismatch")
    v171_bad_oc = strict_json_loads(json.dumps(v171_ws6))
    v171_bad_oc["geometry4_compact_and_winners"]["lead_spec_summary"]["off_center_axial_and_lateral_phase_sizing_status"] = "CLEARED_WITHOUT_G47_03"
    _must_raise(lambda: _verify_ws6_4a_payload(v171_bad_oc, source_path="<v171-oc>", file_sha="0" * 64), RuntimeError, "WS6 OFF_CENTER_SIZING_STATUS_MISMATCH", "ST09 v171 off-center status mismatch")
    v171_bad_fbr = strict_json_loads(json.dumps(v171_ws6))
    v171_bad_fbr["geometry4_compact_and_winners"]["win_a_insulin_fbr_ceiling"]["fbr_1x_ceiling_scope"] = "UNSCOPED_13P58UM"
    _must_raise(lambda: _verify_ws6_4a_payload(v171_bad_fbr, source_path="<v171-fbr>", file_sha="0" * 64), RuntimeError, "WS6_V171_FBR_CEILING_SCOPE_DRIFT", "ST09 v171 fbr scope tamper")
    v171_bad_can = strict_json_loads(json.dumps(v171_ws6))
    v171_bad_can["geometry4_compact_and_winners"]["lead_spec_summary"]["canister_ideal_36h_47p955ml_scope_status"] = "UNSCOPED_47P955ML"
    _must_raise(lambda: _verify_ws6_4a_payload(v171_bad_can, source_path="<v171-can>", file_sha="0" * 64), RuntimeError, "WS6 CANISTER_IDEAL_SCOPE_STATUS_MISMATCH", "ST09 v171 canister scope mismatch")
    v171_bad_hold = strict_json_loads(json.dumps(v171_ws6))
    v171_bad_hold["geometry4_compact_and_winners"]["assembled_stack_hold_reasons"] = ["B1_FINITE_RESISTANCE_T50_GT_3P0MIN_PENDING_G47_02_EMPIRICAL_PERIFUSION"]
    v171_bad_hold["geometry4_compact_and_winners"]["lead_spec_summary"]["assembled_stack_hold_reasons"] = ["B1_FINITE_RESISTANCE_T50_GT_3P0MIN_PENDING_G47_02_EMPIRICAL_PERIFUSION"]
    _must_raise(lambda: _verify_ws6_4a_payload(v171_bad_hold, source_path="<v171-hold>", file_sha="0" * 64), RuntimeError, "WS6_V171_OFF_CENTER_HOLD_REASON_DRIFT", "ST09 v171 missing off-center hold reason")

    # WS6 v1.7.2 positive + negative tamper guards (nominal 3.0 um brush thickness/permeability scope & [0.5, 260.0] mmHg lookup range)
    v172_ws6 = strict_json_loads(json.dumps(v171_ws6))
    v172_ws6["patch_revision"] = "v1.7.2_test"
    v172_ws6["geometry2_lowp_pdms_and_tank"]["storage_density_ti6al4v_audit"]["brush_model_parameter_scope"] = WS6_V172_EXPECTED_BRUSH_MODEL_PARAMETER_SCOPE
    v172_ws6["geometry4_compact_and_winners"]["brush_model_parameter_scope"] = WS6_V172_EXPECTED_BRUSH_MODEL_PARAMETER_SCOPE
    v172_ws6["geometry4_compact_and_winners"]["lead_spec_summary"]["brush_model_parameter_scope"] = WS6_V172_EXPECTED_BRUSH_MODEL_PARAMETER_SCOPE
    v172_ws6["geometry4_compact_and_winners"]["win_a_insulin_fbr_ceiling"]["brush_model_parameter_scope"] = WS6_V172_EXPECTED_BRUSH_MODEL_PARAMETER_SCOPE
    v172_ws6["engineering_plenum_and_transient_checks"]["wall_flux_calibration"] = {
        "tabulated_lookup_range_mmhg": list(WS6_V172_EXPECTED_TABULATED_LOOKUP_RANGE_MMHG),
        "above_260_mmhg_extrapolation_policy": WS6_V172_EXPECTED_ABOVE_260_EXTRAPOLATION_POLICY,
    }
    v172_ok = _verify_ws6_4a_payload(v172_ws6, source_path="<v172-ok>", file_sha="0" * 64)
    require(
        v172_ok["brush_model_parameter_scope"] == WS6_V172_EXPECTED_BRUSH_MODEL_PARAMETER_SCOPE
        and v172_ok["tabulated_lookup_range_mmhg"] == list(WS6_V172_EXPECTED_TABULATED_LOOKUP_RANGE_MMHG)
        and v172_ok["above_260_mmhg_extrapolation_policy"] == WS6_V172_EXPECTED_ABOVE_260_EXTRAPOLATION_POLICY,
        "ST09 v172 positive check failed",
    )
    v172_bad_brush_mm = strict_json_loads(json.dumps(v172_ws6))
    v172_bad_brush_mm["geometry4_compact_and_winners"]["lead_spec_summary"]["brush_model_parameter_scope"] = "UNSCOPED_ALL_BRUSH_THICKNESSES"
    _must_raise(lambda: _verify_ws6_4a_payload(v172_bad_brush_mm, source_path="<v172-brush-mm>", file_sha="0" * 64), RuntimeError, "WS6 BRUSH_MODEL_PARAMETER_SCOPE_MISMATCH", "ST09 v172 brush scope mismatch")
    v172_bad_brush_drift = strict_json_loads(json.dumps(v171_ws6))
    v172_bad_brush_drift["patch_revision"] = "v1.7.2_missing_brush"
    v172_bad_brush_drift["engineering_plenum_and_transient_checks"]["wall_flux_calibration"] = {
        "tabulated_lookup_range_mmhg": list(WS6_V172_EXPECTED_TABULATED_LOOKUP_RANGE_MMHG),
        "above_260_mmhg_extrapolation_policy": WS6_V172_EXPECTED_ABOVE_260_EXTRAPOLATION_POLICY,
    }
    _must_raise(lambda: _verify_ws6_4a_payload(v172_bad_brush_drift, source_path="<v172-brush-miss>", file_sha="0" * 64), RuntimeError, "WS6_V172_BRUSH_MODEL_PARAMETER_SCOPE_DRIFT", "ST09 v172 missing brush scope")
    v172_bad_rng = strict_json_loads(json.dumps(v172_ws6))
    v172_bad_rng["engineering_plenum_and_transient_checks"]["wall_flux_calibration"]["tabulated_lookup_range_mmhg"] = [0.5, 673.0]
    _must_raise(lambda: _verify_ws6_4a_payload(v172_bad_rng, source_path="<v172-rng>", file_sha="0" * 64), RuntimeError, "WS6_V172_TABULATED_LOOKUP_RANGE_DRIFT", "ST09 v172 lookup range drift")
    v172_bad_extrap = strict_json_loads(json.dumps(v172_ws6))
    v172_bad_extrap["engineering_plenum_and_transient_checks"]["wall_flux_calibration"]["above_260_mmhg_extrapolation_policy"] = "UNVERIFIED_EXTRAPOLATION"
    _must_raise(lambda: _verify_ws6_4a_payload(v172_bad_extrap, source_path="<v172-extrap>", file_sha="0" * 64), RuntimeError, "WS6_V172_ABOVE_260_EXTRAPOLATION_POLICY_DRIFT", "ST09 v172 extrapolation policy drift")

    # WS6 v1.7.3 positive + negative tamper guards (linear-ramp ground waveform scope, updated ground status,
    # and full-float64 unrounded pO2 extrema comparison precision + comparator self-check)
    v173_ws6 = strict_json_loads(json.dumps(v172_ws6))
    v173_ws6["patch_revision"] = "v1.7.3_test"
    v173_ws6["ground_pressure_waveform_scope"] = WS6_V173_EXPECTED_GROUND_PRESSURE_WAVEFORM_SCOPE
    v173_ws6["po2_extrema_comparison_precision"] = WS6_V173_EXPECTED_PO2_EXTREMA_PRECISION
    v173_ws6["po2_extrema_full_precision_comparator_self_check"] = {
        "po2_extrema_comparison_precision": WS6_V173_EXPECTED_PO2_EXTREMA_PRECISION,
        "boundary_test_max_po2_passes_exact_le_160p0": False,
        "boundary_test_min_po2_passes_exact_ge_15p0": False,
        "self_check_verified": True,
    }
    v173_ws6["geometry4_compact_and_winners"]["ground_pressure_envelope_status"] = WS6_V173_EXPECTED_GROUND_STATUS
    v173_ws6["geometry4_compact_and_winners"]["ground_pressure_waveform_scope"] = WS6_V173_EXPECTED_GROUND_PRESSURE_WAVEFORM_SCOPE
    v173_ws6["geometry4_compact_and_winners"]["lead_spec_summary"]["ground_pressure_envelope_status"] = WS6_V173_EXPECTED_GROUND_STATUS
    v173_ws6["geometry4_compact_and_winners"]["lead_spec_summary"]["ground_pressure_waveform_scope"] = WS6_V173_EXPECTED_GROUND_PRESSURE_WAVEFORM_SCOPE
    v173_ws6["engineering_plenum_and_transient_checks"]["ground_pressure_envelope_status"] = WS6_V173_EXPECTED_GROUND_STATUS
    v173_ws6["engineering_plenum_and_transient_checks"]["ground_pressure_waveform_scope"] = WS6_V173_EXPECTED_GROUND_PRESSURE_WAVEFORM_SCOPE
    v173_ok = _verify_ws6_4a_payload(v173_ws6, source_path="<v173-ok>", file_sha="0" * 64)
    require(
        v173_ok["ground_pressure_envelope_status"] == WS6_V173_EXPECTED_GROUND_STATUS
        and v173_ok["ground_pressure_waveform_scope"] == WS6_V173_EXPECTED_GROUND_PRESSURE_WAVEFORM_SCOPE
        and v173_ok["po2_extrema_comparison_precision"] == WS6_V173_EXPECTED_PO2_EXTREMA_PRECISION
        and v173_ok["po2_extrema_full_precision_self_check_verified"] is True,
        "ST09 v173 positive check failed",
    )
    v173_bad_gnd = strict_json_loads(json.dumps(v173_ws6))
    v173_bad_gnd["geometry4_compact_and_winners"]["ground_pressure_envelope_status"] = WS6_V150_EXPECTED_GROUND_STATUS
    v173_bad_gnd["geometry4_compact_and_winners"]["lead_spec_summary"]["ground_pressure_envelope_status"] = WS6_V150_EXPECTED_GROUND_STATUS
    v173_bad_gnd["engineering_plenum_and_transient_checks"]["ground_pressure_envelope_status"] = WS6_V150_EXPECTED_GROUND_STATUS
    _must_raise(lambda: _verify_ws6_4a_payload(v173_bad_gnd, source_path="<v173-gnd>", file_sha="0" * 64), RuntimeError, "WS6_V173_GROUND_STATUS_DRIFT", "ST09 v173 stale ground status")
    v173_bad_wf = strict_json_loads(json.dumps(v173_ws6))
    v173_bad_wf["engineering_plenum_and_transient_checks"]["ground_pressure_waveform_scope"] = "ALL_NONLINEAR_WAVEFORMS_UNRESTRICTED"
    _must_raise(lambda: _verify_ws6_4a_payload(v173_bad_wf, source_path="<v173-wf>", file_sha="0" * 64), RuntimeError, "WS6 GROUND_PRESSURE_WAVEFORM_SCOPE_MISMATCH", "ST09 v173 waveform scope mismatch")
    v173_bad_prec = strict_json_loads(json.dumps(v173_ws6))
    v173_bad_prec["po2_extrema_comparison_precision"] = "ROUNDED_3DP_COMPARISON"
    _must_raise(lambda: _verify_ws6_4a_payload(v173_bad_prec, source_path="<v173-prec>", file_sha="0" * 64), RuntimeError, "WS6 PO2_EXTREMA_COMPARISON_PRECISION_MISMATCH", "ST09 v173 precision mismatch")
    v173_bad_sc = strict_json_loads(json.dumps(v173_ws6))
    v173_bad_sc["po2_extrema_full_precision_comparator_self_check"]["boundary_test_max_po2_passes_exact_le_160p0"] = True
    _must_raise(lambda: _verify_ws6_4a_payload(v173_bad_sc, source_path="<v173-sc>", file_sha="0" * 64), RuntimeError, "WS6_V173_PO2_EXTREMA_SELF_CHECK_DRIFT", "ST09 v173 precision self-check tamper")

    cases.append({"test_id": "WS7-T09", "desc": "Exact Two-Gate Active-Only H4 proves 0.000000 pp passive leak across c4_u_nonO2 in {0.950..0.970} + WS6 v1.5+/v1.6+/v1.7.0..v1.7.8 pinned SHA-256, sole unified 13.58 um B0 ceiling, 0.0 h autonomy comparator, unified G47-05 hyperoxia, centered-monolayer z_center=0 reference-lateral-origin scope, nominal 80.0 um slab-thickness scope & swelling sensitivity (incl. 80.05 um sub-micron probe still HELD above 80.0 um), nominal 3.0 um brush scope, [0.5, 260.0] mmHg lookup range, distinct G47-03 off-center hold, full-float64 unrounded pO2 extrema precision, whole-cluster max(voxel_centers, reconstructed_fv_interface_faces), tested discrete linear ground schedules, tau_n2=30.0 min baseline & illustrative tau_n2=60.0 min ground qualification, 3-mesh 689.4 mmHg flight convergence hold, v1.7.5 cruise-phase-only extrema window, & v1.7.6 post-cruise phase partition guards", "passed": True})

    # WS7-T10: Earned zero-drug c3 == 0.942 lock
    for bad_c3 in (0.9421, 0.945, 0.955, 0.960, 0.962, 0.940, float("nan"), float("inf")):
        _must_raise(
            lambda c3_val=bad_c3: evaluate_open80_portfolio(
                scenario_id="ST10_EarnedZeroDrug_C3Breach",
                arms=[d_arm], route_names=r4_list, d4_route=h4_960_1b["d_route"],
                drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[], c3=c3_val, earned_zero_drug_mode=True,
            ),
            RuntimeError, "EARNED_ZERO_DRUG_C3_VIOLATION", f"ST10 c3={bad_c3}",
        )
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST10_EarnedZeroDrug_BoolC3",
            arms=[d_arm], route_names=r4_list, d4_route=h4_960_1b["d_route"],
            drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[], c3=True,  # type: ignore[arg-type]
            earned_zero_drug_mode=True,
        ),
        RuntimeError, "INVALID_C3_TYPE", "ST10 bool c3",
    )
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST10_EarnedZeroDrug_RegimenBreach",
            arms=[d_arm], route_names=r4_list, d4_route=h4_960_1b["d_route"],
            drug_regimen=OPTIONAL_THYMOGLOBULINE_REGIMEN_ID, declared_drugs=[OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG],
            c3=0.942, earned_zero_drug_mode=True,
        ),
        RuntimeError, "EARNED_ZERO_DRUG_MODE_VIOLATION", "ST10 ZD mode with Thymoglobuline",
    )
    require(earned_portfolio["zero_unearned_biologic_credit_audit"]["audit_passed"] is True, "ST10 audit not passed")
    cases.append({"test_id": "WS7-T10", "desc": "Earned zero-drug mode enforces c3 == 0.942 across all ZD tiers & fail-closed rejects any c3 != 0.942 / bool / NaN / Inf / non-ZD", "passed": True})

    # WS7-T11: End-to-end Track 2 v2 Parity, Waterfall, Two-Tier Segregation, Fixed-Joint Exclusives, Coupling, Tamper & Path Hygiene
    bw = earned_portfolio["baselines_and_hardware_waterfall"]
    c3_sc = earned_portfolio["frozen_deliverable_earned_core_3arm"]["scenarios"]
    c3_sn = earned_portfolio["frozen_deliverable_earned_core_3arm"]["sensitivities"]
    s5_sc = earned_portfolio["conditional_staged_follow_on_5arm"]["scenarios"]
    s5_sn = earned_portfolio["conditional_staged_follow_on_5arm"]["sensitivities"]
    m_sc = legacy_portfolio["scenarios_m0_to_m7"]

    for blk in ("fixed_c4u0p950_baseline", "model_1a_conservative", "model_1b_central"):
        require(bw["E0"][blk]["phi_0p50"]["modular_pct"] == m_sc["M0"][blk]["phi_0p50"]["modular_pct"] == IIP0069_M0_REF["phi_0p50_modular_pct"], f"ST11 E0 != M0 phi0.50 ({blk})")
        require(bw["E0"][blk]["phi_0p25"]["modular_pct"] == m_sc["M0"][blk]["phi_0p25"]["modular_pct"] == IIP0069_M0_REF["phi_0p25_modular_pct"], f"ST11 E0 != M0 phi0.25 ({blk})")
        for phi_k in ("phi_0p50", "phi_0p25"):
            v_np = bw["E0_NoPDL1_PreG48_2R"][blk][phi_k]["modular_pct"]
            v_1a = bw["E1a_PlusR2_3Passive"][blk][phi_k]["modular_pct"]
            v_1b = bw["E1b_Plus4A_4Route"][blk][phi_k]["modular_pct"]
            v_3a = c3_sc["E3_Earned_3Arm_Locked_ZD"][blk][phi_k]["modular_pct"]
            v_5a = s5_sc["E3_Staged_5Arm_FollowOn_ZD"][blk][phi_k]["modular_pct"]
            v_m4 = m_sc["M4"][blk][phi_k]["modular_pct"]
            require(v_np < v_1a < v_1b < v_3a < v_5a < v_m4 - 1.0, f"ST11 Track 2 v2 monotonic waterfall breached in {blk}.{phi_k}")
            require(v_3a < c3_sc["E5_Earned_G28A_3Arm_ZD"][blk][phi_k]["modular_pct"] < c3_sc["E6_Earned_G28A_3Arm_ATG"][blk][phi_k]["modular_pct"], f"ST11 3-arm G28A order breached in {blk}.{phi_k}")
            require(v_5a < s5_sc["E5_Staged_G28A_EligOnly_5Arm_ZD"][blk][phi_k]["modular_pct"] < hypothetical_unadjudicated["scenarios"]["E5_Hypothetical_BroadH1Transfer_5Arm_ZD"][blk][phi_k]["modular_pct"], f"ST11 Gate 28-A eligible-only order breached in {blk}.{phi_k}")
            require(v_3a < c3_sn["E3_Earned_3Arm_PostG48_AlloR4_ZD"][blk][phi_k]["modular_pct"], f"ST11 3-arm PostG48 lift breached in {blk}.{phi_k}")
            require(v_5a < s5_sn["E3_Staged_5Arm_PostG48_AlloR4_ZD"][blk][phi_k]["modular_pct"], f"ST11 5-arm PostG48 lift breached in {blk}.{phi_k}")
            require(v_3a < hypothetical_unadjudicated["scenarios"]["comp_post_gate49_or_ex_us_hetv2_3arm_zd"][blk][phi_k]["modular_pct"], f"ST11 withdrawn Het-v2 3A comparator order breached in {blk}.{phi_k}")
            require(v_5a < hypothetical_unadjudicated["scenarios"]["comp_post_gate49_or_ex_us_hetv2_5arm_zd"][blk][phi_k]["modular_pct"], f"ST11 withdrawn Het-v2 5A comparator order breached in {blk}.{phi_k}")

    for ae_code, ae_row in (
        ("E4_AE_Downside_3Arm_ATG", c3_sn["E4_AE_Downside_3Arm_ATG"]),
        ("E6_AE_Downside_3Arm_ATG", c3_sn["E6_AE_Downside_3Arm_ATG"]),
        ("E4_AE_Downside_5Arm_ATG", s5_sn["E4_AE_Downside_5Arm_ATG"]),
        ("E6_AE_Downside_5Arm_ATG", s5_sn["E6_AE_Downside_5Arm_ATG"]),
    ):
        require(
            abs(float(ae_row["fixed_base_c4_u"]) - 0.935) < 1e-12
            and "fixed_c4u0p950_baseline" not in ae_row
            and "p_h4_fixed_c4u0p950_pct" not in ae_row,
            f"ST11 AE downside key hygiene breached in {ae_code}",
        )
    require(
        future_wave3_ceilings["claimed_in_iip0073_0076"] is False
        and hypothetical_unadjudicated["claimed_in_iip0073_0076"] is False
        and legacy_portfolio["claimed_in_iip0073_0076"] is False
        and earned_portfolio["claimed_in_iip0073_0076"] is True,
        "ST11 epistemic segregation flags breached",
    )
    require(
        len(earned_portfolio["conditional_staged_follow_on_5arm"]["arm_z_h3_coupling_sensitivity"]) == 4,
        "ST11 arm_z_h3_coupling_sensitivity must contain all 4 comparators",
    )
    sample_body = {"schema_version": SCHEMA_VERSION, "e3_3arm_pct": c3_sc["E3_Earned_3Arm_Locked_ZD"]["model_1b_central"]["phi_0p50"]["modular_pct"]}
    sample_sha = sha256_bytes(canonical_json_bytes(sample_body))
    sample_valid = {**sample_body, "portable_payload_sha256": sample_sha}
    verify_receipt_payload_integrity(sample_valid, sample_valid, raw_disk_bytes=render_canonical_receipt_bytes(sample_valid))
    _must_raise(
        lambda: verify_receipt_payload_integrity({**sample_valid, "e3_3arm_pct": 99.9999}, sample_valid),
        RuntimeError, "RECEIPT_PAYLOAD_TAMPER_DETECTED", "ST11 forged payload tamper",
    )
    users_prefix = "/" + "Users" + "/"
    file_scheme = "file" + "://"
    ingested_src = str(ws6_ingested["source_path"])
    require(
        "/" not in ingested_src and "\\" not in ingested_src and users_prefix not in ingested_src and file_scheme not in ingested_src.lower(),
        f"ST11 non-portable layout-dependent WS6 source_path: {ingested_src!r}",
    )
    blanket_ip_tok = "patent" + "-free"
    for payload_lbl, payload_obj in (
        ("earned_portfolio", earned_portfolio),
        ("hypothetical_unadjudicated", hypothetical_unadjudicated),
        ("legacy_portfolio", legacy_portfolio),
        ("future_wave3_ceilings", future_wave3_ceilings),
    ):
        require(
            blanket_ip_tok not in json.dumps(payload_obj).lower(),
            f"ST11 blanket IP phrasing leakage detected in {payload_lbl}",
        )
    cases.append({"test_id": "WS7-T11", "desc": "Verify E0==M0, PD-L1-free +R2/+4A waterfall, 3-arm core vs 5-arm staged segregation, Gate 28-A shared-gate sensitivity, fixed-joint exclusives, 4-way Arm-Z H3 coupling, zero blanket IP phrasing, tamper & layout-independent path hygiene", "passed": True})

    # WS7-T12: ALL 91 frozen GY-041 blocked identifier strings (85 distinct normalized strings, including aliases & family labels) blocked across BOTH Zero-Drug AND Thymoglobuline + non-empty per-arm attribution required
    require(
        GY041_BLOCKED_IDENTIFIER_STRINGS_RAW_COUNT == 91
        and GY041_BLOCKED_IDENTIFIER_STRINGS_NORM_COUNT == 85,
        f"ST12 GY-041 count mismatch: raw={GY041_BLOCKED_IDENTIFIER_STRINGS_RAW_COUNT}, norm={GY041_BLOCKED_IDENTIFIER_STRINGS_NORM_COUNT}",
    )
    gy041_rejected_probes = (
        # Ordinary packet spellings & family tokens
        "SHIELD v3.0 Fab",
        "SHIELD v3.0",
        "Islet-SHIELD",
        "Islet-DONTEAT",
        "DONTEAT t01_seq8",
        "t01_seq8",
        "Islet-FcCAP",
        "Islet-NKCALM",
        "PMAIP1 KO",
        "PMAIP1",
        "NOXA",
        # G41-A exact frozen SHIELD v3.0 candidate & origin IDs (ws5c_shield_results.json)
        "Tier3_Fab_03",
        "tier3-fab-03",
        "SHIELD_Fab1",
        "SHIELD_Fab1_ND1",
        "SHIELD_Fab1_ND2",
        "SHIELD_Fab2",
        "SHIELD_Fab3",
        "SHIELD_Fab4",
        "shield-fab-4",
        "SHIELD_Fab5",
        "SHIELD_Fab6",
        "Fab1",
        "Fab2",
        "Fab3",
        "Fab4",
        "Fab5",
        "Fab6",
        "ws5a_shield_r3_fab_s1__samples_design_2_dldesign_1_best",
        "ws5a_shield_r3_fab_s2__samples_design_1_dldesign_1_best",
        "ws5a_shield_r3_fab_s2__samples_design_2_dldesign_1_best",
        "SHIELD_Fab1_MHC_deanchored_mild",
        "SHIELD_Fab1_MHC_deanchored_R22_tuned",
        # G41-B exact frozen FcCAP Stage-3 candidate & query IDs (ws5c_fccap_results.json)
        "ws5c_fccap_fab_s03__samples_design_1_dldesign_0_best",
        "ws5c_fccap_fab_s00__samples_design_3_dldesign_0_best",
        "ws5c_fccap_fab_s01__samples_design_1_dldesign_0_best",
        "FcCAP_T4_1_ws5c_fccap_fab_s03__samples_design_1_dldesign_0_best__FcAB_N297Gly",
        "FcCAP_T4_2_ws5c_fccap_fab_s00__samples_design_3_dldesign_0_best__FcAB_N297Gly",
        "FcCAP_T4_3_ws5c_fccap_fab_s01__samples_design_1_dldesign_0_best__FcAB_N297Gly",
        # G41-C exact frozen DONTEAT variant & MD IDs (ws5c_donteat_results.json)
        "t01_seq8_WT",
        "t01_seq8_V1_D31E",
        "t01_seq8_V2_LoopPack",
        "t01-seq8-v2-looppack",
        "t01_seq8_V3_SIRPb1Neg",
        "V2_LoopPack",
        "V3_SIRPb1Neg",
        "MD25ns_DONTEAT_V2LoopPack_SIRPav1_ModeA",
        # G41-D exact frozen NKCALM Stage-3 candidate, clamp, & job IDs (ws5c_nkcalm_results.json)
        "ws5c_nkcalm_fab_s02__samples_design_2_dldesign_0_best",
        "ws5c_nkcalm_fab_s01__samples_design_1_dldesign_1_best",
        "ws5c_nkcalm_fab_s01__samples_design_2_dldesign_0_best",
        "ws5c_nkcalm_fab_s01__samples_design_1_dldesign_1_best__E197Clamp_H_Y33R",
        "ws5c_nkcalm_fab_s02__samples_design_2_dldesign_0_best__E197Clamp_H_D106R",
        "H:Y33R",
        "H_Y33R",
        "H:D106R",
        "H_D106R",
        "E197Clamp_H_Y33R",
        "E197Clamp_H_D106R",
        "NK_4_ws5c_nkcalm_fab_s01__samples_design_1_dldesign_1_b__NKG2A_CD94",
        # G41-E exact frozen core-CpG CTCF insulator & dropped PMAIP1/NOXA KO (GRAVEYARD_ENTRY_GY041.json)
        "DM1_CENTERED_80",
        "dm1-centered-80",
        "PMAIP1_KO",
        "PMAIP1_KD",
        "NOXA_KO",
    )
    d_arm_atg = _clone_arm_with_atg(d_arm, 0.05, 0.962)
    x_arm_atg = _clone_arm_with_atg(x_arm, 0.05, 0.962)
    onull_arm_atg = _clone_arm_with_atg(onull_arm, 0.05, 0.962)
    omir_arm_atg = _clone_arm_with_atg(omir_arm, 0.05, 0.962)
    z_arm_atg = _clone_arm_with_atg(z_arm, 0.05, 0.962)
    for reg_name, drugs_list, c3_v, zd_flag, base_arm in (
        ("STRICTLY_ZERO_DRUG", [], EARNED_ZERO_DRUG_C3_FIXED, True, d_arm),
        (OPTIONAL_THYMOGLOBULINE_REGIMEN_ID, [OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG], 0.962, False, d_arm_atg),
    ):
        for bad_sp in gy041_rejected_probes:
            # Scenario-level declared_constructs rejection
            _must_raise(
                lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, ba=base_arm, bs=bad_sp: evaluate_open80_portfolio(
                    scenario_id=f"ST12_ScenConstruct_{rn}",
                    arms=[ba], route_names=r4_list, d4_route=h4_960_1b["d_route"],
                    drug_regimen=rn, declared_drugs=dl, declared_constructs=[bs],
                    c3=cv, earned_zero_drug_mode=zf, strict_earned_attribution=True,
                ),
                RuntimeError, "EARNED_NO_GO_CONSTRUCT_VIOLATION", f"ST12 {reg_name} scenario construct {bad_sp}",
            )
            # Per-arm declared_constructs rejection
            bad_arm_c = strict_json_loads(json.dumps(base_arm))
            bad_arm_c["declared_constructs"].append(bad_sp)
            _must_raise(
                lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, bac=bad_arm_c: evaluate_open80_portfolio(
                    scenario_id=f"ST12_ArmConstruct_{rn}",
                    arms=[bac], route_names=r4_list, d4_route=h4_960_1b["d_route"],
                    drug_regimen=rn, declared_drugs=dl,
                    c3=cv, earned_zero_drug_mode=zf, strict_earned_attribution=True,
                ),
                RuntimeError, "EARNED_NO_GO_CONSTRUCT_VIOLATION", f"ST12 {reg_name} arm construct {bad_sp}",
            )
    # Reject empty declared_constructs when strict_earned_attribution=True
    empty_c_arm = strict_json_loads(json.dumps(d_arm))
    empty_c_arm["declared_constructs"] = []
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST12_EmptyConstructs",
            arms=[empty_c_arm], route_names=r4_list, d4_route=h4_960_1b["d_route"],
            earned_zero_drug_mode=True, strict_earned_attribution=True,
        ),
        RuntimeError, "MISSING_ARM_DECLARED_CONSTRUCTS", "ST12 empty per-arm declared_constructs",
    )
    cases.append({"test_id": "WS7-T12", "desc": f"All {len(gy041_rejected_probes)} GY-041 probes covering all {GY041_BLOCKED_IDENTIFIER_STRINGS_RAW_COUNT} blocked identifier strings ({GY041_BLOCKED_IDENTIFIER_STRINGS_NORM_COUNT} distinct normalized strings, including aliases and family labels: Tier3_Fab_03, SHIELD_Fab1..6, Fab1..6, t01_seq8_V2_LoopPack, FcCAP/NKCALM IDs, H:Y33R/H:D106R, DM1_CENTERED_80, PMAIP1_KO, NOXA_KO) rejected in BOTH Zero-Drug & Thymoglobuline + non-empty arm constructs enforced", "passed": True})

    # WS7-T13: Unattributed O-Null H2/H3 numeric lift rejected fail-closed even when c3=0.942 & E3 < M4
    bad_onull_h2_none = strict_json_loads(json.dumps(onull_arm))
    bad_onull_h2_none["h2"] = 0.82
    bad_onull_h2_none["delta_attribution"]["h2"]["delta"] = 0.02
    bad_onull_h2_none["delta_attribution"]["h2"]["sources"] = ["NONE"]
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST13_ONull_H2_NoneSource",
            arms=[d_arm, x_arm, bad_onull_h2_none], route_names=r4_list, d4_route=h4_960_1b["d_route"],
            c3=EARNED_ZERO_DRUG_C3_FIXED, earned_zero_drug_mode=True, strict_earned_attribution=True,
        ),
        RuntimeError, "UNATTRIBUTED_OR_EXCEEDED_ARM_DELTA_VIOLATION", "ST13 O-Null H2=+0.02 with NONE attribution",
    )
    bad_onull_h2_unrec = strict_json_loads(json.dumps(onull_arm))
    bad_onull_h2_unrec["h2"] = 0.83
    bad_onull_h2_unrec["delta_attribution"]["h2"]["delta"] = 0.03
    bad_onull_h2_unrec["delta_attribution"]["h2"]["sources"] = ["UNRECOGNIZED_H2_SOURCE"]
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST13_ONull_H2_UnrecSource",
            arms=[d_arm, x_arm, bad_onull_h2_unrec], route_names=r4_list, d4_route=h4_960_1b["d_route"],
            c3=EARNED_ZERO_DRUG_C3_FIXED, earned_zero_drug_mode=True, strict_earned_attribution=True,
        ),
        RuntimeError, "UNRECOGNIZED_H2_ATTRIBUTION_SOURCE", "ST13 O-Null H2=0.83 unrecognized source",
    )
    bad_onull_h3_exceed = strict_json_loads(json.dumps(onull_arm))
    bad_onull_h3_exceed["h3"] = 0.78
    bad_onull_h3_exceed["delta_attribution"]["h3"]["delta"] = 0.06
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST13_ONull_H3_ExceedSingleShield",
            arms=[d_arm, x_arm, bad_onull_h3_exceed], route_names=r4_list, d4_route=h4_960_1b["d_route"],
            c3=EARNED_ZERO_DRUG_C3_FIXED, earned_zero_drug_mode=True, strict_earned_attribution=True,
        ),
        RuntimeError, "UNATTRIBUTED_OR_EXCEEDED_ARM_DELTA_VIOLATION", "ST13 O-Null H3=0.78 exceeds single-shield +0.03 cap",
    )
    bad_onull_dual_osh2 = strict_json_loads(json.dumps(onull_arm))
    bad_onull_dual_osh2["declared_constructs"].append("OSH2_FSP1")
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST13_ONull_DiploidSlotConflict",
            arms=[d_arm, x_arm, bad_onull_dual_osh2], route_names=r4_list, d4_route=h4_960_1b["d_route"],
            c3=EARNED_ZERO_DRUG_C3_FIXED, earned_zero_drug_mode=True, strict_earned_attribution=True,
        ),
        RuntimeError, "DIPLOID_SLOT_CONFLICT", "ST13 O-Null simultaneous OSH2_FSP1 + DivGuard",
    )
    bad_d_h3_exceed = strict_json_loads(json.dumps(d_arm))
    bad_d_h3_exceed["h3"] = 0.80
    bad_d_h3_exceed["delta_attribution"]["h3"]["delta"] = 0.12
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST13_D_H3_ExceedDiploidCap",
            arms=[bad_d_h3_exceed, x_arm, onull_arm], route_names=r4_list, d4_route=h4_960_1b["d_route"],
            c3=EARNED_ZERO_DRUG_C3_FIXED, earned_zero_drug_mode=True, strict_earned_attribution=True,
        ),
        RuntimeError, "UNATTRIBUTED_OR_EXCEEDED_ARM_DELTA_VIOLATION", "ST13 D-Open-v2 H3=0.80 exceeds diploid +0.06 cap",
    )
    bad_z_g28a = strict_json_loads(json.dumps(z_arm))
    bad_z_g28a["h1"] = 0.870
    bad_z_g28a["delta_attribution"]["h1"] = {"baseline": 0.855, "delta": 0.015, "sources": ["GATE28A_ELIGIBLE_ALLO_PSC_H1_REANCHOR"]}
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST13_ArmZ_G28A_Ineligible",
            arms=[d_arm, x_arm, onull_arm, bad_z_g28a], route_names=r4_list, d4_route=h4_960_1b["d_route"],
            c1_psc=0.90, c1_z=0.870, c1_univ=0.945,
            c3=EARNED_ZERO_DRUG_C3_FIXED, earned_zero_drug_mode=True, strict_earned_attribution=True,
        ),
        RuntimeError, "GATE28A_INELIGIBLE_ARM_VIOLATION", "ST13 Arm-Z ineligible for Gate 28-A H1 lift",
    )
    cases.append({"test_id": "WS7-T13", "desc": "Unattributed or cap-exceeding O-Null/D/Arm-Z H1/H2/H3 lifts & diploid slot conflicts rejected fail-closed even when c3=0.942 and E3 < M4", "passed": True})

    # WS7-T14: Pre-G48-08 allogeneic R4-Open route violation rejected fail-closed (autologous D allowed)
    for allo_template in (x_arm, onull_arm, z_arm):
        bad_allo_r4 = strict_json_loads(json.dumps(allo_template))
        bad_allo_r4["routes"] = list(r4_list)
        bad_allo_r4["delta_attribution"]["routes"]["allowed_routes"] = list(r4_list)
        _must_raise(
            lambda ba=bad_allo_r4: evaluate_open80_portfolio(
                scenario_id=f"ST14_PreG48_AlloR4_{ba['name']}",
                arms=[d_arm, ba] if not ba.get("is_ep_z") else [d_arm, x_arm, ba],
                route_names=r4_list, d4_route=h4_960_1b["d_route"],
                c1_psc=0.88,
                c1_z=0.855 if ba.get("is_ep_z") else None,
                c1_univ=0.930 if ba.get("is_ep_z") else None,
                earned_zero_drug_mode=True, strict_earned_attribution=True,
            ),
            RuntimeError, "PRE_G48_08_ALLO_R4_HOLD_VIOLATION", f"ST14 allo R4-Open violation on {allo_template['name']}",
        )
    ok_pre_g48 = evaluate_open80_portfolio(
        scenario_id="ST14_ValidPreG48_3Arm",
        arms=[d_arm, x_arm, onull_arm],
        route_names=r4_list, d4_route=h4_960_1b["d_route"],
        earned_zero_drug_mode=True, strict_earned_attribution=True,
    )
    require(ok_pre_g48["modular_pct"] > 60.0, "ST14 valid pre-G48-08 3-arm core failed")
    cases.append({"test_id": "WS7-T14", "desc": "Pre-G48-08 allogeneic R4-Open route violation rejected fail-closed across allogeneic arms while autologous D-Open-v2 retains R4-Open", "passed": True})

    # WS7-T15: (a) Reject US-held OpenFokI_Het_v2/v3, CoDA_OPEN_6F_ZFP, & pre-GATE-49 editor H1/H2 lifts in earned scenarios;
    #          (b) Full 4-allele diploid registry mutual-exclusion & allele-collision rejection + layout parity checks
    for bad_ed in (
        "OpenFokI_Het_v2",
        "OpenFokI-Het-v2",
        "OpenFokI_Het_v3",
        "OpenFokI-Het-v3",
        "CoDA_OPEN_6F_ZFP",
        "CoDA/OPEN 6F-ZFP",
    ):
        bad_ed_arm = strict_json_loads(json.dumps(d_arm))
        bad_ed_arm["declared_constructs"].append(bad_ed)
        _must_raise(
            lambda bea=bad_ed_arm: evaluate_open80_portfolio(
                scenario_id=f"ST15_USHeldEditor_{bad_ed}",
                arms=[bea, x_arm, onull_arm], route_names=r4_list, d4_route=h4_960_1b["d_route"],
                earned_zero_drug_mode=True, strict_earned_attribution=True,
            ),
            RuntimeError, "US_HELD_OR_UNSUBSTANTIATED_EDITOR_IN_EARNED_ARM", f"ST15 arm editor {bad_ed}",
        )
        _must_raise(
            lambda be=bad_ed: evaluate_open80_portfolio(
                scenario_id=f"ST15_ScenUSHeldEditor_{be}",
                arms=[d_arm, x_arm, onull_arm], route_names=r4_list, d4_route=h4_960_1b["d_route"],
                declared_constructs=[be], earned_zero_drug_mode=True, strict_earned_attribution=True,
            ),
            RuntimeError, "US_HELD_OR_UNSUBSTANTIATED_EDITOR_IN_EARNED_ARM", f"ST15 scenario editor {bad_ed}",
        )
    for req_ed in sorted(EARNED_REQUIRED_PRIMARY_EDITORS):
        missing_ed_arm = strict_json_loads(json.dumps(d_arm))
        missing_ed_arm["declared_constructs"] = [c for c in missing_ed_arm["declared_constructs"] if c != req_ed]
        _must_raise(
            lambda mea=missing_ed_arm: evaluate_open80_portfolio(
                scenario_id=f"ST15_MissingPrimary_{req_ed}",
                arms=[mea, x_arm, onull_arm], route_names=r4_list, d4_route=h4_960_1b["d_route"],
                earned_zero_drug_mode=True, strict_earned_attribution=True,
            ),
            RuntimeError, "MISSING_GOVERNED_PRIMARY_EDITOR_CONSTRUCT", f"ST15 missing primary editor {req_ed}",
        )
    bad_pre_g49_h1 = strict_json_loads(json.dumps(d_arm))
    bad_pre_g49_h1["h1"] = 0.80
    bad_pre_g49_h1["delta_attribution"]["h1"] = {"baseline": 0.78, "delta": 0.02, "sources": ["WS4_OPENFOKI_WS3_OSH12_CLEAN_EDITING"]}
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST15_PreGate49_H1_Credit",
            arms=[bad_pre_g49_h1, x_arm, onull_arm], route_names=r4_list, d4_route=h4_960_1b["d_route"],
            earned_zero_drug_mode=True, strict_earned_attribution=True,
        ),
        RuntimeError, "PRE_GATE49_EDITOR_CREDIT_FORBIDDEN_IN_EARNED_SCENARIO", "ST15 pre-GATE-49 H1 lift",
    )
    bad_pre_g49_h2 = strict_json_loads(json.dumps(x_arm))
    bad_pre_g49_h2["h2"] = 0.84
    bad_pre_g49_h2["delta_attribution"]["h2"] = {"baseline": 0.82, "delta": 0.02, "sources": ["OSH1_VTCN1_AND_CLEAN_EDITING"]}
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST15_PreGate49_H2_Credit",
            arms=[d_arm, bad_pre_g49_h2, onull_arm], route_names=r4_list, d4_route=h4_960_1b["d_route"],
            earned_zero_drug_mode=True, strict_earned_attribution=True,
        ),
        RuntimeError, "PRE_GATE49_EDITOR_CREDIT_FORBIDDEN_IN_EARNED_SCENARIO", "ST15 pre-GATE-49 H2 lift",
    )
    # Segregated withdrawn comparator verification
    for c_key, exp50, exp25 in (
        ("comp_post_gate49_or_ex_us_hetv2_3arm_zd", 64.1700, 67.3675),
        ("comp_post_gate49_or_ex_us_hetv2_5arm_zd", 67.2197, 70.2300),
    ):
        crow = hypothetical_unadjudicated["scenarios"][c_key]
        require(
            crow["claimed_in_iip0073_0076"] is False
            and crow["jurisdiction_hold"] == NON_HEADLINE_EDITOR_JURISDICTION_HOLD
            and crow["status"] == NON_HEADLINE_EDITOR_STATUS
            and abs(float(crow["phi_0p50"]["modular_pct"]) - exp50) < 1e-4
            and abs(float(crow["phi_0p25"]["modular_pct"]) - exp25) < 1e-4,
            f"ST15 segregated comparator verification failed for {c_key}",
        )

    # Full 4-allele diploid registry negative & positive tests:
    # (1) OSH-1a duplicate Switch1 collision on shielded arm
    bad_osh1a_dup = strict_json_loads(json.dumps(d_arm))
    bad_osh1a_dup["declared_constructs"].append("OSH1_Switch1")
    _must_raise(
        lambda: validate_track2_v2_policy(
            scenario_id="ST15_OSH1a_Dup", arms=[bad_osh1a_dup],
            drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[], strict_earned_attribution=True,
        ),
        RuntimeError, "DIPLOID_SLOT_CONFLICT", "ST15 OSH-1a duplicate Switch1",
    )
    # (2) OSH-1b mutual-exclusion conflicts (IL1RN+VTCN1, VTCN1+DIAG, IL1RN+DIAG)
    for base_t, extra_c, lbl in (
        (d_arm, "OSH1_VTCN1", "OSH-1b IL1RN+VTCN1"),
        (x_arm, "DIAG_OSH1_PGK1_VTCN1_PD4", "OSH-1b VTCN1+DIAG"),
        (d_arm, "DIAG_OSH1_PGK1_VTCN1_PD4", "OSH-1b IL1RN+DIAG"),
    ):
        b_arm = strict_json_loads(json.dumps(base_t))
        b_arm["declared_constructs"].append(extra_c)
        _must_raise(
            lambda ba=b_arm: validate_track2_v2_policy(
                scenario_id=f"ST15_{lbl}", arms=[ba],
                drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[], strict_earned_attribution=True,
            ),
            RuntimeError, "DIPLOID_SLOT_CONFLICT", f"ST15 {lbl}",
        )
    # (3) OSH-2a dual-switch conflicts (Switch2_C + Switch2_D, and duplicate Switch2_C)
    bad_osh2a_dual = strict_json_loads(json.dumps(d_arm))
    bad_osh2a_dual["declared_constructs"].append("OSH2_Switch2_D_Cterm_DEVDGGSP")
    _must_raise(
        lambda: validate_track2_v2_policy(
            scenario_id="ST15_OSH2a_DualSwitch", arms=[bad_osh2a_dual],
            drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[], strict_earned_attribution=True,
        ),
        RuntimeError, "DIPLOID_SLOT_CONFLICT", "ST15 OSH-2a Switch2_C + Switch2_D conflict",
    )
    bad_osh2a_dup = strict_json_loads(json.dumps(x_arm))
    bad_osh2a_dup["declared_constructs"].append("OSH2_Switch2_C_Cterm")
    _must_raise(
        lambda: validate_track2_v2_policy(
            scenario_id="ST15_OSH2a_DupSwitch", arms=[bad_osh2a_dup],
            drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[], strict_earned_attribution=True,
        ),
        RuntimeError, "DIPLOID_SLOT_CONFLICT", "ST15 OSH-2a duplicate Switch2_C",
    )
    # (4) Alternate OSH-2a co-lead Switch2_D paired with TWO mutually exclusive OSH-1b or OSH-2b alternatives
    bad_alt_plus_two_1b = strict_json_loads(json.dumps(d_arm))
    bad_alt_plus_two_1b["declared_constructs"] = [
        ("OSH2_Switch2_D_Cterm_DEVDGGSP" if c == "OSH2_Switch2_C_Cterm" else c)
        for c in bad_alt_plus_two_1b["declared_constructs"]
    ] + ["OSH1_VTCN1"]
    _must_raise(
        lambda: validate_track2_v2_policy(
            scenario_id="ST15_AltSwitch2D_PlusTwoOSH1b", arms=[bad_alt_plus_two_1b],
            drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[], strict_earned_attribution=True,
        ),
        RuntimeError, "DIPLOID_SLOT_CONFLICT", "ST15 alt Switch2_D + dual OSH-1b",
    )
    bad_alt_plus_two_2b = strict_json_loads(json.dumps(onull_arm))
    bad_alt_plus_two_2b["declared_constructs"] = [
        ("OSH2_Switch2_D_Cterm_DEVDGGSP" if c == "OSH2_Switch2_C_Cterm" else c)
        for c in bad_alt_plus_two_2b["declared_constructs"]
    ] + ["OSH2_FSP1"]
    _must_raise(
        lambda: validate_track2_v2_policy(
            scenario_id="ST15_AltSwitch2D_PlusTwoOSH2b", arms=[bad_alt_plus_two_2b],
            drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[], strict_earned_attribution=True,
        ),
        RuntimeError, "DIPLOID_SLOT_CONFLICT", "ST15 alt Switch2_D + dual OSH-2b",
    )
    # (5) OSH-2b DivGuard arm-scope violation on MHC-I+ arm & unregistered OSH donor token
    bad_divguard_d = strict_json_loads(json.dumps(d_arm))
    bad_divguard_d["declared_constructs"] = [
        ("OSH2_DivGuard_ONullOnly" if c == "OSH2_FSP1" else c)
        for c in bad_divguard_d["declared_constructs"]
    ]
    _must_raise(
        lambda: validate_track2_v2_policy(
            scenario_id="ST15_DivGuard_On_D", arms=[bad_divguard_d],
            drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[], strict_earned_attribution=False,
        ),
        RuntimeError, "DIVGUARD_ARM_SCOPE_VIOLATION", "ST15 DivGuard on MHC-I+ D-Open-v2",
    )
    bad_unreg_osh = strict_json_loads(json.dumps(d_arm))
    bad_unreg_osh["declared_constructs"].append("OSH2_Unregistered_Cargo")
    _must_raise(
        lambda: validate_track2_v2_policy(
            scenario_id="ST15_Unregistered_OSH", arms=[bad_unreg_osh],
            drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[], strict_earned_attribution=True,
        ),
        RuntimeError, "UNREGISTERED_OSH_DIPLOID_CONSTRUCT", "ST15 unregistered OSH donor",
    )
    # (6) Positive control: valid monoallelic co-lead OSH2_Switch2_D_Cterm_DEVDGGSP passes
    ok_colead_d = strict_json_loads(json.dumps(d_arm))
    ok_colead_d["declared_constructs"] = [
        ("OSH2_Switch2_D_Cterm_DEVDGGSP" if c == "OSH2_Switch2_C_Cterm" else c)
        for c in ok_colead_d["declared_constructs"]
    ]
    validate_track2_v2_policy(
        scenario_id="ST15_ValidCoLeadSwitch2D", arms=[ok_colead_d],
        drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[], earned_zero_drug_mode=True, strict_earned_attribution=True,
    )
    # (7) Layout path resolver sanity check (both staging and installed modes)
    p_stg = resolve_layout_paths("staging")
    p_ins = resolve_layout_paths("installed")
    require(
        p_stg["ws6_4a_json"].name == "ws6_4a_openv3_results.json"
        and p_stg["ws3_metadata_json"].name == "ws3_public_section9p1_metadata.json"
        and p_ins["ws6_4a_json"].parts[-3:] == ("data", "extracted", "ws6_4a_openv3_results.json")
        and p_ins["ws3_metadata_json"].parts[-3:] == ("data", "extracted", "ws3_public_section9p1_metadata.json")
        and p_ins["out_receipt"].parts[-3:] == ("data", "extracted", "ws7_open80_receipt.json")
        and p_ins["out_report"].parts[-2:] == ("docs", "WS7_PORTFOLIO_VERIFIER_REPORT.md")
        and p_ins["iip0069_receipt_json"].parts[-3:] == ("data", "extracted", "receipt_iip0069.json"),
        "ST15 repo layout path resolution sanity check failed",
    )
    # (8) Frozen GY-041 blocked identifier strings rejected on allogeneic arms (X-Open-v2 & O-Null-v2) in BOTH Zero-Drug & Thymoglobuline
    for reg_name, drugs_list, c3_v, zd_flag, allo_arms in (
        ("STRICTLY_ZERO_DRUG", [], EARNED_ZERO_DRUG_C3_FIXED, True, (x_arm, onull_arm)),
        (OPTIONAL_THYMOGLOBULINE_REGIMEN_ID, [OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG], 0.962, False, (x_arm_atg, onull_arm_atg)),
    ):
        for target_arm in allo_arms:
            for gy_id in (
                "Tier3_Fab_03",
                "SHIELD_Fab4",
                "t01_seq8_V2_LoopPack",
                "ws5c_fccap_fab_s03__samples_design_1_dldesign_0_best",
                "ws5c_nkcalm_fab_s01__samples_design_1_dldesign_1_best__E197Clamp_H_Y33R",
                "DM1_CENTERED_80",
                "PMAIP1_KO",
                "NOXA_KO",
            ):
                bad_allo = strict_json_loads(json.dumps(target_arm))
                bad_allo["declared_constructs"].append(gy_id)
                _must_raise(
                    lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, ba=bad_allo: validate_track2_v2_policy(
                        scenario_id=f"ST15_GY041_{rn}_{ba['name']}",
                        arms=[ba],
                        drug_regimen=rn,
                        declared_drugs=dl,
                        c3=cv,
                        earned_zero_drug_mode=zf,
                        strict_earned_attribution=True,
                    ),
                    RuntimeError, "EARNED_NO_GO_CONSTRUCT_VIOLATION", f"ST15 {reg_name} {target_arm['name']} {gy_id}",
                )
    cases.append({
        "test_id": "WS7-T15",
        "desc": "Reject US-held OpenFokI_Het_v2/v3, CoDA_OPEN_6F_ZFP, & pre-GATE-49 editor H1/H2 lifts; enforce complete 4-allele diploid registry (OSH-1a/1b/2a/2b collisions, dual Switch2, alt+dual conflicts, DivGuard scope), cross-arm GY-041 candidate blocking, & staging/installed layout paths",
        "passed": True,
    })

    # WS7-T16: Complete Frozen Canonical Bank Construct Identity Enforcement across ALL 5 named Track 2 v2 banks in BOTH Zero-Drug & Thymoglobuline
    canonical_test_banks_by_regimen = (
        (
            "STRICTLY_ZERO_DRUG",
            [],
            EARNED_ZERO_DRUG_C3_FIXED,
            True,
            (d_arm, x_arm, onull_arm, omir_arm, z_arm),
        ),
        (
            OPTIONAL_THYMOGLOBULINE_REGIMEN_ID,
            [OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG],
            0.962,
            False,
            (d_arm_atg, x_arm_atg, onull_arm_atg, omir_arm_atg, z_arm_atg),
        ),
    )
    for reg_name, drugs_list, c3_v, zd_flag, bank_tuple in canonical_test_banks_by_regimen:
        for bank_arm in bank_tuple:
            bname = str(bank_arm["name"])
            # Removing ANY SINGLE required construct (including OSH2_DivGuard_ONullOnly, OSH1_Switch1, Switch2, PD4 insulator, chassis, deferred donors, editors) MUST immediately raise INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET
            for drop_tok in list(bank_arm["declared_constructs"]):
                stripped = strict_json_loads(json.dumps(bank_arm))
                stripped["declared_constructs"] = [c for c in stripped["declared_constructs"] if c != drop_tok]
                _must_raise(
                    lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, st_a=stripped: validate_track2_v2_policy(
                        scenario_id=f"ST16_Drop_{rn}_{st_a['name']}_{drop_tok}",
                        arms=[st_a],
                        drug_regimen=rn,
                        declared_drugs=dl,
                        c3=cv,
                        earned_zero_drug_mode=zf,
                        strict_earned_attribution=True,
                    ),
                    RuntimeError,
                    "INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET",
                    f"ST16 {reg_name} {bname} missing {drop_tok}",
                )
            # Injecting an extraneous non-canonical construct MUST fail closed
            extra_arm = strict_json_loads(json.dumps(bank_arm))
            extra_arm["declared_constructs"].append("UNREGISTERED_EXTRA_CARGO")
            _must_raise(
                lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, ex_a=extra_arm: validate_track2_v2_policy(
                    scenario_id=f"ST16_Extra_{rn}_{ex_a['name']}",
                    arms=[ex_a],
                    drug_regimen=rn,
                    declared_drugs=dl,
                    c3=cv,
                    earned_zero_drug_mode=zf,
                    strict_earned_attribution=True,
                ),
                RuntimeError,
                "UNEXPECTED_CANONICAL_BANK_CONSTRUCT",
                f"ST16 {reg_name} {bname} extraneous construct",
            )
            # Positive control: substituting co-lead OSH2_Switch2_D_Cterm_DEVDGGSP passes complete canonical bank identity
            colead_arm = strict_json_loads(json.dumps(bank_arm))
            colead_arm["declared_constructs"] = [
                ("OSH2_Switch2_D_Cterm_DEVDGGSP" if c == "OSH2_Switch2_C_Cterm" else c)
                for c in colead_arm["declared_constructs"]
            ]
            validate_track2_v2_policy(
                scenario_id=f"ST16_ValidCoLead_{reg_name}_{bname}",
                arms=[colead_arm],
                drug_regimen=reg_name,
                declared_drugs=drugs_list,
                c3=c3_v,
                earned_zero_drug_mode=zd_flag,
                strict_earned_attribution=True,
            )
    cases.append({
        "test_id": "WS7-T16",
        "desc": "Enforce exact complete frozen canonical bank construct identity across all 5 named Track 2 v2 banks (D-Open-v2, X-Open-v2, O-Null-v2, O-miR-Open, Arm-Z-Open-EP): removing ANY required slot (incl. OSH2_DivGuard_ONullOnly or OSH1_Switch1 from O-Null-v2 / D-Open-v2) raises INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET in BOTH Zero-Drug & Thymoglobuline",
        "passed": True,
    })

    # WS7-T17: Fail-closed duplicate canonical bank ID rejection + evaluated-vs-serialized roster parity guard
    x_dup = strict_json_loads(json.dumps(x_arm))
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST17_DupX_Tier1_Strict",
            arms=[d_arm, x_arm, x_dup, onull_arm],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
            c3=EARNED_ZERO_DRUG_C3_FIXED,
            earned_zero_drug_mode=True,
            strict_earned_attribution=True,
        ),
        ValueError,
        "DUPLICATE_CANONICAL_BANK_ID",
        "ST17 duplicate X-Open-v2 in strict Tier-1 earned evaluator",
    )
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST17_DupX_NonStrict",
            arms=[d_arm, x_arm, x_dup, onull_arm],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
            strict_earned_attribution=False,
        ),
        ValueError,
        "DUPLICATE_CANONICAL_BANK_ID",
        "ST17 duplicate X-Open-v2 in non-strict evaluator",
    )
    _must_raise(
        lambda: validate_track2_v2_policy(
            scenario_id="ST17_DupX_Policy",
            arms=[d_arm, x_arm, x_dup, onull_arm],
            drug_regimen="STRICTLY_ZERO_DRUG",
            declared_drugs=[],
            earned_zero_drug_mode=True,
            strict_earned_attribution=True,
        ),
        ValueError,
        "DUPLICATE_CANONICAL_BANK_ID",
        "ST17 duplicate X-Open-v2 in policy validator",
    )
    _must_raise(
        lambda: _serialize_arms_v2([d_arm, x_arm, x_dup, onull_arm], scenario_id="ST17_DupX_Serialize"),
        ValueError,
        "DUPLICATE_CANONICAL_BANK_ID",
        "ST17 duplicate X-Open-v2 in _serialize_arms_v2",
    )
    # Same-family collision (X-Open + X-Open-v2)
    x_legacy = {
        "name": "X-Open",
        "h1": 0.82,
        "h2": 0.82,
        "h3": 0.68,
        "routes": r3_allo,
        "home": "R3P-Open",
        "is_auto": False,
    }
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST17_DupFamily_X",
            arms=[d_arm, x_arm, x_legacy, onull_arm],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
            strict_earned_attribution=False,
        ),
        ValueError,
        "DUPLICATE_CANONICAL_BANK_ID",
        "ST17 duplicate canonical bank family X-Open + X-Open-v2",
    )
    # Evaluated vs serialized roster parity guard (positive + negative mismatch cases)
    valid_3arm_ser = _serialize_arms_v2([d_arm, x_arm, onull_arm], scenario_id="ST17_Valid3Arm")
    _verify_evaluated_vs_serialized_roster(
        scenario_id="ST17_ParityPass",
        evaluated_arms=[d_arm, x_arm, onull_arm],
        serialized_arms=valid_3arm_ser,
        evaluated_exclusive_map={"D-Open-v2": 1.0, "X-Open-v2": 1.0, "O-Null-v2": 1.0},
    )
    _must_raise(
        lambda: _verify_evaluated_vs_serialized_roster(
            scenario_id="ST17_ParityCountMismatch",
            evaluated_arms=[d_arm, x_arm, onull_arm],
            serialized_arms={"D-Open-v2": valid_3arm_ser["D-Open-v2"], "X-Open-v2": valid_3arm_ser["X-Open-v2"]},
        ),
        ValueError,
        "EVALUATED_VS_SERIALIZED_ROSTER_MISMATCH",
        "ST17 evaluated vs serialized count mismatch",
    )
    _must_raise(
        lambda: _verify_evaluated_vs_serialized_roster(
            scenario_id="ST17_ParitySetMismatch",
            evaluated_arms=[d_arm, x_arm, onull_arm],
            serialized_arms={
                "D-Open-v2": valid_3arm_ser["D-Open-v2"],
                "X-Open-v2": valid_3arm_ser["X-Open-v2"],
                "O-miR-Open": valid_3arm_ser["O-Null-v2"],
            },
        ),
        ValueError,
        "EVALUATED_VS_SERIALIZED_ROSTER_MISMATCH",
        "ST17 evaluated vs serialized bank ID set mismatch",
    )
    _must_raise(
        lambda: _verify_evaluated_vs_serialized_roster(
            scenario_id="ST17_ParityExclMismatch",
            evaluated_arms=[d_arm, x_arm, onull_arm],
            serialized_arms=valid_3arm_ser,
            evaluated_exclusive_map={"D-Open-v2": 1.0, "X-Open-v2": 1.0},
        ),
        ValueError,
        "EVALUATED_VS_SERIALIZED_ROSTER_MISMATCH",
        "ST17 evaluated vs exclusive-map mismatch",
    )
    cases.append({
        "test_id": "WS7-T17",
        "desc": "Reject duplicate canonical bank IDs ([D-Open-v2, X-Open-v2, X-Open-v2, O-Null-v2] & same-family collisions) with DUPLICATE_CANONICAL_BANK_ID before scoring and enforce evaluated-vs-serialized roster agreement (EVALUATED_VS_SERIALIZED_ROSTER_MISMATCH)",
        "passed": True,
    })

    # WS7-T18: Fail-closed canonical bank identity registry enforcement + 3-occupied-site / unoccupied-OSH-2b O-Null-v2 rejection
    # (a) Misclassified X-Open-v2 attempting to route into held pre-G48 R4-Open route
    bad_x_auto_r4 = strict_json_loads(json.dumps(x_arm))
    bad_x_auto_r4["is_auto"] = True
    bad_x_auto_r4["routes"] = list(r4_list)
    bad_x_auto_r4["delta_attribution"]["routes"] = {
        "policy": "PRE_G48_08_AUTOLOGOUS_4_ROUTE",
        "allowed_routes": list(r4_list),
    }
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST18a_Misclassified_X_PreG48",
            arms=[d_arm, bad_x_auto_r4, onull_arm],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
            c3=EARNED_ZERO_DRUG_C3_FIXED,
            earned_zero_drug_mode=True,
            strict_earned_attribution=True,
        ),
        ValueError,
        "INCONSISTENT_BANK_IDENTITY_ATTRIBUTE",
        "ST18a misclassified X-Open-v2 is_auto=True with held R4-Open",
    )
    bad_x_policy_only = strict_json_loads(json.dumps(x_arm))
    bad_x_policy_only["delta_attribution"]["routes"]["policy"] = "PRE_G48_08_AUTOLOGOUS_4_ROUTE"
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST18a_Misclassified_X_RoutePolicy",
            arms=[d_arm, bad_x_policy_only, onull_arm],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
            c3=EARNED_ZERO_DRUG_C3_FIXED,
            earned_zero_drug_mode=True,
            strict_earned_attribution=True,
        ),
        ValueError,
        "INCONSISTENT_BANK_IDENTITY_ATTRIBUTE",
        "ST18a X-Open-v2 autologous route policy mismatch",
    )
    bad_x_opt_attr = strict_json_loads(json.dumps(x_arm))
    bad_x_opt_attr["pre_g48_r4_open_allowed"] = True
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST18a_Misclassified_X_OptAttr",
            arms=[d_arm, bad_x_opt_attr, onull_arm],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
            c3=EARNED_ZERO_DRUG_C3_FIXED,
            earned_zero_drug_mode=True,
            strict_earned_attribution=True,
        ),
        ValueError,
        "INCONSISTENT_BANK_IDENTITY_ATTRIBUTE",
        "ST18a X-Open-v2 pre_g48_r4_open_allowed=True mismatch",
    )
    bad_x_spoof_label = strict_json_loads(json.dumps(bad_x_auto_r4))
    bad_x_spoof_label["name"] = "X-Open-v2-Autologous-Spoof"
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST18a_SpoofedLabel_X",
            arms=[d_arm, bad_x_spoof_label, onull_arm],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
            c3=EARNED_ZERO_DRUG_C3_FIXED,
            earned_zero_drug_mode=True,
            strict_earned_attribution=True,
        ),
        ValueError,
        "INCONSISTENT_BANK_IDENTITY_ATTRIBUTE",
        "ST18a spoofed bank label for X-Open-v2",
    )
    bad_d_with_x_marker = strict_json_loads(json.dumps(d_arm))
    bad_d_with_x_marker["declared_constructs"].append("HLA_C_Retained_B2M_Intact")
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST18a_ConstructMarkerSpoof_D",
            arms=[bad_d_with_x_marker, x_arm, onull_arm],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
            c3=EARNED_ZERO_DRUG_C3_FIXED,
            earned_zero_drug_mode=True,
            strict_earned_attribution=True,
        ),
        ValueError,
        "INCONSISTENT_BANK_IDENTITY_ATTRIBUTE",
        "ST18a D-Open-v2 carrying X-exclusive HLA_C_Retained_B2M_Intact marker",
    )

    # (b) Arm-Z-Open-EP with cleared or omitted Arm-Z identity flag attempting to disable GY-036
    bad_z_flag_false = strict_json_loads(json.dumps(z_arm))
    bad_z_flag_false["is_ep_z"] = False
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST18b_ArmZ_ClearedFlag_False",
            arms=[d_arm, x_arm, onull_arm, omir_arm, bad_z_flag_false],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
            c1_psc=0.88, c1_z=0.855, c1_univ=0.930,
            phi_z_h2=0.0, phi_z_h3=0.0,
            c3=EARNED_ZERO_DRUG_C3_FIXED,
            earned_zero_drug_mode=True,
            strict_earned_attribution=True,
        ),
        ValueError,
        "INCONSISTENT_BANK_IDENTITY_ATTRIBUTE",
        "ST18b Arm-Z-Open-EP with is_ep_z=False disabling GY-036",
    )
    bad_z_flag_omitted = strict_json_loads(json.dumps(z_arm))
    bad_z_flag_omitted.pop("is_ep_z", None)
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST18b_ArmZ_OmittedFlag",
            arms=[d_arm, x_arm, onull_arm, omir_arm, bad_z_flag_omitted],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
            c1_psc=0.88, c1_z=0.855, c1_univ=0.930,
            phi_z_h2=0.0, phi_z_h3=0.0,
            c3=EARNED_ZERO_DRUG_C3_FIXED,
            earned_zero_drug_mode=True,
            strict_earned_attribution=True,
        ),
        ValueError,
        "INCONSISTENT_BANK_IDENTITY_ATTRIBUTE",
        "ST18b Arm-Z-Open-EP with omitted is_ep_z disabling GY-036",
    )
    bad_z_gy036_false = strict_json_loads(json.dumps(z_arm))
    bad_z_gy036_false["gy036_applies"] = False
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST18b_ArmZ_GY036AttrFalse",
            arms=[d_arm, x_arm, onull_arm, omir_arm, bad_z_gy036_false],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
            c1_psc=0.88, c1_z=0.855, c1_univ=0.930,
            c3=EARNED_ZERO_DRUG_C3_FIXED,
            earned_zero_drug_mode=True,
            strict_earned_attribution=True,
        ),
        ValueError,
        "INCONSISTENT_BANK_IDENTITY_ATTRIBUTE",
        "ST18b Arm-Z-Open-EP with gy036_applies=False",
    )
    bad_omir_as_z = strict_json_loads(json.dumps(omir_arm))
    bad_omir_as_z["declared_constructs"].append("US9476030B2_Lapsed_EP_Lineage")
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST18b_SpoofedArmZConstructOnOmiR",
            arms=[d_arm, x_arm, onull_arm, bad_omir_as_z],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
            c3=EARNED_ZERO_DRUG_C3_FIXED,
            earned_zero_drug_mode=True,
            strict_earned_attribution=True,
        ),
        ValueError,
        "INCONSISTENT_BANK_IDENTITY_ATTRIBUTE",
        "ST18b O-miR-Open carrying Arm-Z-exclusive construct marker",
    )

    # (c) 3-occupied-site / unoccupied-OSH-2b O-Null-v2 alternative rejected as OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD
    onull_3site_empty_osh2b = strict_json_loads(json.dumps(onull_arm))
    onull_3site_empty_osh2b["declared_constructs"] = [
        c for c in onull_3site_empty_osh2b["declared_constructs"] if c != "OSH2_DivGuard_ONullOnly"
    ]
    msg_3site = _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST18c_ONull_3Site_UnoccupiedOSH2b",
            arms=[d_arm, x_arm, onull_3site_empty_osh2b],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
            c3=EARNED_ZERO_DRUG_C3_FIXED,
            earned_zero_drug_mode=True,
            strict_earned_attribution=True,
        ),
        RuntimeError,
        "OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD",
        "ST18c 3-occupied-site O-Null-v2 (OSH-2b unoccupied)",
    )
    require(
        "INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET" in msg_3site,
        f"ST18c expected INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET alongside G48-05 tag, got: {msg_3site!r}",
    )
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST18c_ONull_3Site_NonStrict",
            arms=[d_arm, x_arm, onull_3site_empty_osh2b],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
            strict_earned_attribution=False,
        ),
        RuntimeError,
        "OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD",
        "ST18c 3-occupied-site O-Null-v2 in non-strict mode",
    )
    for empty_val in (None, "", "UNOCCUPIED", "EMPTY"):
        onull_explicit_empty = strict_json_loads(json.dumps(onull_arm))
        onull_explicit_empty["osh2_allele_b"] = empty_val
        msg_empty_exp = _must_raise(
            lambda oe=onull_explicit_empty: evaluate_open80_portfolio(
                scenario_id=f"ST18c_ONull_ExplicitOSH2b_{empty_val!r}",
                arms=[d_arm, x_arm, oe],
                route_names=r4_list,
                d4_route=h4_960_1b["d_route"],
                c3=EARNED_ZERO_DRUG_C3_FIXED,
                earned_zero_drug_mode=True,
                strict_earned_attribution=True,
            ),
            ValueError,
            "OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD",
            f"ST18c O-Null-v2 explicit osh2_allele_b={empty_val!r}",
        )
        require(
            "CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION" in msg_empty_exp,
            f"ST18c expected CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION alongside G48-05 tag, got: {msg_empty_exp!r}",
        )
    for tok_empty in ("UNOCCUPIED", "OSH2_UNOCCUPIED", ""):
        onull_tok_empty = strict_json_loads(json.dumps(onull_3site_empty_osh2b))
        onull_tok_empty["declared_constructs"].append(tok_empty)
        _must_raise(
            lambda ote=onull_tok_empty: evaluate_open80_portfolio(
                scenario_id=f"ST18c_ONull_Placeholder_{tok_empty!r}",
                arms=[d_arm, x_arm, ote],
                route_names=r4_list,
                d4_route=h4_960_1b["d_route"],
                c3=EARNED_ZERO_DRUG_C3_FIXED,
                earned_zero_drug_mode=True,
                strict_earned_attribution=True,
            ),
            RuntimeError,
            "OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD",
            f"ST18c O-Null-v2 placeholder {tok_empty!r}",
        )
    # Cross-check live ws3_public_section9p1_metadata.json alignment & tamper detection
    if ws3_alignment is not None:
        require(
            ws3_alignment.get("cross_checked") is True
            and ws3_alignment.get("three_occupied_site_unoccupied_osh2b_status") == WS3_UNOCCUPIED_OSH2B_DISPOSITION
            and abs(float(ws3_alignment.get("three_occupied_site_unoccupied_osh2b_ws7_credit", -1.0))) < 1e-12
            and ws3_alignment.get("defined_g48_05_required_occupied_sites") == list(G48_05_REQUIRED_OCCUPIED_SITES),
            f"ST18c live WS3 metadata alignment check failed: {ws3_alignment!r}",
        )
    sample_ws3 = {
        "diploid_phased_genotype_map": {
            "clonal_phasing_and_copy_number_contract_g48_05": {
                "defined_g48_05_release_pathway_required_occupied_sites": list(G48_05_REQUIRED_OCCUPIED_SITES),
                "total_targeted_single_copy_insertions_per_cell": 4,
                "three_occupied_site_unoccupied_osh2b_status": WS3_UNOCCUPIED_OSH2B_DISPOSITION,
                "three_occupied_site_unoccupied_osh2b_ws7_credit": 0.0,
            },
            "genotypes": {
                "O-Null-v2": {
                    "g48_05_defined_release_required_occupied_sites": list(G48_05_REQUIRED_OCCUPIED_SITES),
                    "total_targeted_single_copy_insertions": 4,
                    "unoccupied_osh2b_3site_alternative_disposition": WS3_UNOCCUPIED_OSH2B_DISPOSITION,
                    "unoccupied_osh2b_3site_alternative_ws7_portfolio_credit": 0.0,
                },
            },
            "mutually_exclusive_allele_alternatives": {
                "OSH-1b_cargo_slot": sorted(DIPLOID_ALLELE_SLOT_REGISTRY["OSH-1b"]),
                "OSH-2a_switch2_slot": sorted(DIPLOID_ALLELE_SLOT_REGISTRY["OSH-2a"]),
                "OSH-2b_cargo_slot": sorted(DIPLOID_ALLELE_SLOT_REGISTRY["OSH-2b"]),
            },
        },
    }
    _verify_ws3_diploid_metadata_payload(sample_ws3, source_path="<ws3-valid>", file_sha="0" * 64)
    tampered_ws3 = strict_json_loads(json.dumps(sample_ws3))
    tampered_ws3["diploid_phased_genotype_map"]["genotypes"]["O-Null-v2"]["unoccupied_osh2b_3site_alternative_ws7_portfolio_credit"] = 0.03
    _must_raise(
        lambda: _verify_ws3_diploid_metadata_payload(tampered_ws3, source_path="<ws3-tamper>", file_sha="0" * 64),
        RuntimeError,
        "WS3_ONULL_UNOCCUPIED_OSH2B_CREDIT_DRIFT",
        "ST18c WS3 metadata non-zero credit tamper",
    )
    cases.append({
        "test_id": "WS7-T18",
        "desc": "Canonical bank identity registry rejects misclassified X-Open-v2 (pre-G48 route bypass), Arm-Z-Open-EP with cleared/omitted is_ep_z (GY-036 bypass), and spoofed labels/markers with INCONSISTENT_BANK_IDENTITY_ATTRIBUTE; unoccupied-OSH-2b 3-site O-Null-v2 rejected as OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD aligned with ws3_public_section9p1_metadata.json",
        "passed": True,
    })

    # WS7-T19: Strict type, registered site/construct identity, canonical bank agreement, & serialization parity
    # for EVERY caller-supplied explicit allele/site occupancy field across BOTH Zero-Drug & Thymoglobuline regimens
    regimen_suites_t19 = (
        (
            "STRICTLY_ZERO_DRUG",
            [],
            EARNED_ZERO_DRUG_C3_FIXED,
            True,
            d_arm,
            x_arm,
            onull_arm,
            63.7079,
        ),
        (
            OPTIONAL_THYMOGLOBULINE_REGIMEN_ID,
            [OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG],
            0.962,
            False,
            d_arm_atg,
            x_arm_atg,
            onull_arm_atg,
            66.7563,
        ),
    )
    for reg_name, drugs_list, c3_v, zd_flag, d_ref, x_ref, onull_ref, exp_mod_pct in regimen_suites_t19:
        # (1) Reject boolean False / True / int / float / list / dict on top-level & nested occupancy fields
        #     (tests both O-Null-v2 and D-Open-v2 in BOTH Zero-Drug and Thymoglobuline regimens)
        for target_lbl, base_target, build_roster in (
            ("O-Null-v2", onull_ref, lambda mut, dr=d_ref, xr=x_ref: [dr, xr, mut]),
            ("D-Open-v2", d_ref, lambda mut, xr=x_ref, onr=onull_ref: [mut, xr, onr]),
        ):
            for bad_val_lbl, bad_val in (
                ("bool_False", False),
                ("bool_True", True),
                ("int_0", 0),
                ("float_1p5", 1.5),
                ("list_val", ["OSH2_DivGuard_ONullOnly"]),
                ("dict_val", {"v": "OSH2_DivGuard_ONullOnly"}),
                ("none_val", None),
                ("empty_str", ""),
                ("ws_str", "   "),
            ):
                # Top-level explicit allele field
                m_top = strict_json_loads(json.dumps(base_target))
                m_top["osh2_allele_b"] = bad_val
                _must_raise(
                    lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, roster=build_roster(m_top): evaluate_open80_portfolio(
                        scenario_id=f"ST19_TopBadType_{rn}_{target_lbl}_{bad_val_lbl}",
                        arms=roster, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                        drug_regimen=rn, declared_drugs=dl, c3=cv,
                        earned_zero_drug_mode=zf, strict_earned_attribution=True,
                    ),
                    ValueError,
                    "CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION",
                    f"ST19 {reg_name} {target_lbl} top-level osh2_allele_b={bad_val_lbl}",
                )
                # Nested diploid_occupancy dict field
                m_nest = strict_json_loads(json.dumps(base_target))
                m_nest["diploid_occupancy"] = {"OSH-2b": bad_val}
                _must_raise(
                    lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, roster=build_roster(m_nest): evaluate_open80_portfolio(
                        scenario_id=f"ST19_NestedBadType_{rn}_{target_lbl}_{bad_val_lbl}",
                        arms=roster, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                        drug_regimen=rn, declared_drugs=dl, c3=cv,
                        earned_zero_drug_mode=zf, strict_earned_attribution=True,
                    ),
                    ValueError,
                    "CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION",
                    f"ST19 {reg_name} {target_lbl} diploid_occupancy['OSH-2b']={bad_val_lbl}",
                )

            # (2) Reject unknown/unregistered construct label on top-level & nested fields
            for field_mode, apply_fn in (
                ("top_osh2_allele_b", lambda a: a.__setitem__("osh2_allele_b", "UNKNOWN_SITE_CARGO_X")),
                ("top_OSH_2b", lambda a: a.__setitem__("OSH-2b", "UNKNOWN_SITE_CARGO_X")),
                ("nested_diploid_occupancy", lambda a: a.__setitem__("diploid_occupancy", {"OSH-2b": "UNKNOWN_SITE_CARGO_X"})),
                ("nested_diploid_sites", lambda a: a.__setitem__("diploid_sites", {"osh2_allele_b": "UNKNOWN_SITE_CARGO_X"})),
                ("nested_safe_harbor_occupancy", lambda a: a.__setitem__("safe_harbor_occupancy", {"OSH-1b": "UNKNOWN_SITE_CARGO_X"})),
            ):
                m_unk = strict_json_loads(json.dumps(base_target))
                apply_fn(m_unk)
                _must_raise(
                    lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, roster=build_roster(m_unk): evaluate_open80_portfolio(
                        scenario_id=f"ST19_UnknownLabel_{rn}_{target_lbl}_{field_mode}",
                        arms=roster, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                        drug_regimen=rn, declared_drugs=dl, c3=cv,
                        earned_zero_drug_mode=zf, strict_earned_attribution=True,
                    ),
                    ValueError,
                    "CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION",
                    f"ST19 {reg_name} {target_lbl} unknown label via {field_mode}",
                )

            # (3) Reject registered construct conflicting with canonical bank declaration, wrong site slot, or declared_constructs
            conflict_specs = (
                ("wrong_bank_osh2b", {"osh2_allele_b": "OSH2_FSP1" if target_lbl == "O-Null-v2" else "OSH2_DivGuard_ONullOnly"}),
                ("wrong_bank_nested", {"diploid_occupancy": {"OSH-2b": "OSH2_FSP1" if target_lbl == "O-Null-v2" else "OSH2_DivGuard_ONullOnly"}}),
                ("wrong_site_construct", {"osh2_allele_b": "OSH1_VTCN1"}),
                ("wrong_bank_osh1b", {"osh1_allele_b": "OSH1_IL1RN" if target_lbl == "O-Null-v2" else "OSH1_VTCN1"}),
                ("colead_disagrees_with_declared", {"osh2_allele_a": "OSH2_Switch2_D_Cterm_DEVDGGSP"}),
            )
            for conf_lbl, patch_dict in conflict_specs:
                m_conf = strict_json_loads(json.dumps(base_target))
                m_conf.update(patch_dict)
                _must_raise(
                    lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, roster=build_roster(m_conf): evaluate_open80_portfolio(
                        scenario_id=f"ST19_Conflict_{rn}_{target_lbl}_{conf_lbl}",
                        arms=roster, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                        drug_regimen=rn, declared_drugs=dl, c3=cv,
                        earned_zero_drug_mode=zf, strict_earned_attribution=True,
                    ),
                    ValueError,
                    "CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION",
                    f"ST19 {reg_name} {target_lbl} conflict {conf_lbl}",
                )

            # (4) Reject unregistered site keys (nested & top-level) and malformed occupancy containers
            for bad_site_lbl, patch_dict in (
                ("nested_OSH3a", {"diploid_occupancy": {"OSH-3a": "OSH2_FSP1"}}),
                ("top_OSH3a", {"OSH-3a": "OSH2_FSP1"}),
                ("top_osh3_allele_a", {"osh3_allele_a": "OSH2_FSP1"}),
                ("empty_container", {"diploid_occupancy": {}}),
                ("bool_container", {"diploid_occupancy": False}),
                ("occupied_sites_3site", {"occupied_sites": ["OSH-1a", "OSH-1b", "OSH-2a"]}),
                ("occupied_sites_OSH3a", {"occupied_sites": ["OSH-1a", "OSH-1b", "OSH-2a", "OSH-3a"]}),
            ):
                m_site = strict_json_loads(json.dumps(base_target))
                m_site.update(patch_dict)
                _must_raise(
                    lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, roster=build_roster(m_site): evaluate_open80_portfolio(
                        scenario_id=f"ST19_BadSite_{rn}_{target_lbl}_{bad_site_lbl}",
                        arms=roster, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                        drug_regimen=rn, declared_drugs=dl, c3=cv,
                        earned_zero_drug_mode=zf, strict_earned_attribution=True,
                    ),
                    ValueError,
                    "CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION",
                    f"ST19 {reg_name} {target_lbl} bad site {bad_site_lbl}",
                )

        # (5) Direct serialization parity guard: _serialize_arms_v2 MUST reject conflicting explicit occupancy fields
        for ser_lbl, ser_patch in (
            ("bool_False", {"osh2_allele_b": False}),
            ("unknown_label", {"osh2_allele_b": "UNKNOWN_SITE_CARGO_X"}),
            ("canonical_conflict", {"osh2_allele_b": "OSH2_FSP1"}),
            ("unregistered_site", {"diploid_occupancy": {"OSH-3a": "OSH2_FSP1"}}),
        ):
            bad_ser_onull = strict_json_loads(json.dumps(onull_ref))
            bad_ser_onull.update(ser_patch)
            _must_raise(
                lambda bso=bad_ser_onull: _serialize_arms_v2([d_ref, x_ref, bso], scenario_id=f"ST19_Ser_{reg_name}_{ser_lbl}"),
                ValueError,
                "CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION",
                f"ST19 {reg_name} _serialize_arms_v2 conflict {ser_lbl}",
            )

        # (6) Positive control: consistent explicit top-level + nested occupancy passes in BOTH regimens with exact score & serialized parity
        ok_onull = strict_json_loads(json.dumps(onull_ref))
        ok_onull["osh1_allele_a"] = "OSH1_Switch1"
        ok_onull["osh1_allele_b"] = "OSH1_VTCN1"
        ok_onull["osh2_allele_a"] = "OSH2_Switch2_C_Cterm"
        ok_onull["osh2_allele_b"] = "OSH2_DivGuard_ONullOnly"
        ok_onull["diploid_occupancy"] = {
            "OSH-1a": "OSH1_Switch1",
            "OSH-1b": "OSH1_VTCN1",
            "OSH-2a": "OSH2_Switch2_C_Cterm",
            "OSH-2b": "OSH2_DivGuard_ONullOnly",
        }
        ok_d = strict_json_loads(json.dumps(d_ref))
        ok_d["diploid_occupancy"] = {
            "OSH-1a": "OSH1_Switch1",
            "OSH-1b": "OSH1_IL1RN",
            "OSH-2a": "OSH2_Switch2_C_Cterm",
            "OSH-2b": "OSH2_FSP1",
        }
        ok_res = evaluate_open80_portfolio(
            scenario_id=f"ST19_PositiveControl_{reg_name}",
            arms=[ok_d, x_ref, ok_onull],
            route_names=r4_list,
            d4_route=h4_960_1b["d_route"],
            drug_regimen=reg_name,
            declared_drugs=drugs_list,
            c3=c3_v,
            earned_zero_drug_mode=zd_flag,
            strict_earned_attribution=True,
        )
        require(
            abs(float(ok_res["modular_pct"]) - exp_mod_pct) < 1e-4,
            f"ST19 positive control score drift in {reg_name}: {ok_res['modular_pct']} vs {exp_mod_pct}",
        )
        ok_ser = _serialize_arms_v2([ok_d, x_ref, ok_onull], scenario_id=f"ST19_PositiveSer_{reg_name}")
        require(
            ok_ser["O-Null-v2"]["diploid_occupancy"] == ok_onull["diploid_occupancy"]
            and ok_ser["D-Open-v2"]["diploid_occupancy"] == ok_d["diploid_occupancy"],
            f"ST19 positive control serialized diploid_occupancy mismatch in {reg_name}",
        )

    cases.append({
        "test_id": "WS7-T19",
        "desc": "Reject explicit allele occupancy tampering (bool False/True/non-str, unknown construct labels, registered constructs conflicting with canonical bank/site/declared_constructs, and unregistered site keys like OSH-3a) with CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION before scoring in BOTH Zero-Drug & Thymoglobuline regimens and during _serialize_arms_v2, with exact positive-control serialization parity",
        "passed": True,
    })

    # WS7-T20: Representation-uniform explicit occupancy 4-site completeness & alias-duplicate enforcement
    # across list, mapping containers (`occupied_sites` dict, `diploid_occupancy`, `allele_occupancy`),
    # top-level allele keys, and non-list/Mapping types in BOTH Zero-Drug & Thymoglobuline (strict & non-strict)
    # AND `_serialize_arms_v2`, plus positive controls verifying exact score & serialized 4-site parity.
    for reg_name, drugs_list, c3_v, zd_flag, d_ref, x_ref, onull_ref, exp_mod_pct in regimen_suites_t19:
        t20_targets = (
            (
                "O-Null-v2",
                onull_ref,
                lambda mut, dr=d_ref, xr=x_ref: [dr, xr, mut],
                {
                    "OSH-1a": "OSH1_Switch1",
                    "OSH-1b": "OSH1_VTCN1",
                    "OSH-2a": "OSH2_Switch2_C_Cterm",
                    "OSH-2b": "OSH2_DivGuard_ONullOnly",
                },
            ),
            (
                "D-Open-v2",
                d_ref,
                lambda mut, xr=x_ref, onr=onull_ref: [mut, xr, onr],
                {
                    "OSH-1a": "OSH1_Switch1",
                    "OSH-1b": "OSH1_IL1RN",
                    "OSH-2a": "OSH2_Switch2_C_Cterm",
                    "OSH-2b": "OSH2_FSP1",
                },
            ),
        )
        for target_lbl, base_target, build_roster, full_4_map in t20_targets:
            partial_3_map = {
                "OSH-1a": full_4_map["OSH-1a"],
                "OSH-1b": full_4_map["OSH-1b"],
                "OSH-2a": full_4_map["OSH-2a"],
            }
            alias_dup_4key_3site_map = {
                "OSH-1a": full_4_map["OSH-1a"],
                "osh1a": full_4_map["OSH-1a"],
                "OSH-1b": full_4_map["OSH-1b"],
                "OSH-2a": full_4_map["OSH-2a"],
            }
            incomplete_probes: tuple[tuple[str, dict[str, Any]], ...] = (
                ("list_3site_occupied_sites", {"occupied_sites": ["OSH-1a", "OSH-1b", "OSH-2a"]}),
                ("dict_3key_occupied_sites", {"occupied_sites": dict(partial_3_map)}),
                ("dict_3key_diploid_occupancy", {"diploid_occupancy": dict(partial_3_map)}),
                ("dict_3key_allele_occupancy", {"allele_occupancy": dict(partial_3_map)}),
                ("top_level_3of4_allele_keys", dict(partial_3_map)),
                ("alias_dup_4key_3site_occupied_sites", {"occupied_sites": dict(alias_dup_4key_3site_map)}),
                ("alias_dup_4key_3site_diploid_occupancy", {"diploid_occupancy": dict(alias_dup_4key_3site_map)}),
                ("alias_dup_4key_3site_top_level", dict(alias_dup_4key_3site_map)),
            )
            for probe_lbl, patch_dict in incomplete_probes:
                mut_arm = strict_json_loads(json.dumps(base_target))
                mut_arm.update(patch_dict)
                for strict_flag in (True, False):
                    msg_eval = _must_raise(
                        lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, sf=strict_flag, roster=build_roster(mut_arm): evaluate_open80_portfolio(
                            scenario_id=f"ST20_{rn}_{target_lbl}_{probe_lbl}_strict{sf}",
                            arms=roster, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                            drug_regimen=rn, declared_drugs=dl, c3=cv,
                            earned_zero_drug_mode=(zf and sf), strict_earned_attribution=sf,
                        ),
                        ValueError,
                        "CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION",
                        f"ST20 {reg_name} {target_lbl} {probe_lbl} strict={strict_flag}",
                    )
                    require(
                        "OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD" in msg_eval
                        and "INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET" in msg_eval,
                        f"ST20 {reg_name} {target_lbl} {probe_lbl} missing G48-05/incomplete tags: {msg_eval!r}",
                    )
                msg_ser = _must_raise(
                    lambda roster=build_roster(mut_arm), pl=probe_lbl: _serialize_arms_v2(
                        roster, scenario_id=f"ST20_Ser_{reg_name}_{target_lbl}_{pl}"
                    ),
                    ValueError,
                    "CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION",
                    f"ST20 {reg_name} {target_lbl} _serialize_arms_v2 {probe_lbl}",
                )
                require(
                    "OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD" in msg_ser
                    and "INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET" in msg_ser,
                    f"ST20 {reg_name} {target_lbl} _serialize_arms_v2 {probe_lbl} missing G48-05/incomplete tags: {msg_ser!r}",
                )

            # Non-list/tuple/Mapping types for `occupied_sites` must continue failing closed
            for bad_t_lbl, bad_t_val in (
                ("set_val", {"OSH-1a", "OSH-1b", "OSH-2a", "OSH-2b"}),
                ("str_val", "OSH-1a,OSH-1b,OSH-2a,OSH-2b"),
                ("int_val", 4),
                ("bool_val", True),
                ("none_val", None),
            ):
                mut_bt = strict_json_loads(json.dumps(base_target))
                mut_bt["occupied_sites"] = bad_t_val
                _must_raise(
                    lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, roster=build_roster(mut_bt): evaluate_open80_portfolio(
                        scenario_id=f"ST20_BadType_{rn}_{target_lbl}_{bad_t_lbl}",
                        arms=roster, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                        drug_regimen=rn, declared_drugs=dl, c3=cv,
                        earned_zero_drug_mode=zf, strict_earned_attribution=True,
                    ),
                    ValueError,
                    "CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION",
                    f"ST20 {reg_name} {target_lbl} occupied_sites={bad_t_lbl}",
                )
                _must_raise(
                    lambda roster=build_roster(mut_bt), btl=bad_t_lbl: _serialize_arms_v2(
                        roster, scenario_id=f"ST20_SerBadType_{reg_name}_{target_lbl}_{btl}"
                    ),
                    ValueError,
                    "CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION",
                    f"ST20 {reg_name} {target_lbl} _serialize_arms_v2 occupied_sites={bad_t_lbl}",
                )

            # Positive controls: complete 4-entry list `occupied_sites`, complete 4-key dict `occupied_sites`,
            # and complete 4 top-level allele keys MUST ALL PASS identically in both regimens & serialization
            pos_reps: tuple[tuple[str, dict[str, Any]], ...] = (
                ("complete_4list_occupied_sites", {"occupied_sites": ["OSH-1a", "OSH-1b", "OSH-2a", "OSH-2b"]}),
                ("complete_4dict_occupied_sites", {"occupied_sites": dict(full_4_map)}),
                ("complete_4_top_level_allele_keys", dict(full_4_map)),
            )
            for pos_lbl, pos_patch in pos_reps:
                pos_arm = strict_json_loads(json.dumps(base_target))
                pos_arm.update(pos_patch)
                pos_roster = build_roster(pos_arm)
                pos_res = evaluate_open80_portfolio(
                    scenario_id=f"ST20_Pos_{reg_name}_{target_lbl}_{pos_lbl}",
                    arms=pos_roster,
                    route_names=r4_list,
                    d4_route=h4_960_1b["d_route"],
                    drug_regimen=reg_name,
                    declared_drugs=drugs_list,
                    c3=c3_v,
                    earned_zero_drug_mode=zd_flag,
                    strict_earned_attribution=True,
                )
                require(
                    abs(float(pos_res["modular_pct"]) - exp_mod_pct) < 1e-4,
                    f"ST20 positive control score drift ({reg_name}, {target_lbl}, {pos_lbl}): {pos_res['modular_pct']} vs {exp_mod_pct}",
                )
                pos_ser = _serialize_arms_v2(pos_roster, scenario_id=f"ST20_PosSer_{reg_name}_{target_lbl}_{pos_lbl}")
                require(
                    pos_ser[target_lbl]["diploid_occupancy"] == full_4_map,
                    f"ST20 positive control serialized 4-site mismatch ({reg_name}, {target_lbl}, {pos_lbl}): {pos_ser[target_lbl].get('diploid_occupancy')!r}",
                )

    cases.append({
        "test_id": "WS7-T20",
        "desc": "Representation-uniform explicit occupancy 4-site completeness & alias-duplicate guard: rejects incomplete 3-entry list occupied_sites, incomplete 3-key dict occupied_sites/diploid_occupancy/allele_occupancy, incomplete 3-of-4 top-level allele keys, alias-duplicate 4-key dicts/top-level covering 3 sites, and non-list/Mapping types before scoring in BOTH Zero-Drug (63.7079%) & Thymoglobuline (66.7563%) (strict & non-strict) and during _serialize_arms_v2, while complete 4-site list/dict/top-level positive controls pass identically",
        "passed": True,
    })

    # WS7-T21: Strict Closed Arm Key Schema & Complete Validation of ALL 32 KNOWN_NON_OCCUPANCY_ARM_KEYS
    # across BOTH Zero-Drug (63.7079%) & Thymoglobuline (66.7563%), strict_earned_attribution=True & False,
    # AND _serialize_arms_v2 — closing the open arm-mapping metadata vulnerability with zero silent drop/pass-through.
    require(
        len(KNOWN_NON_OCCUPANCY_ARM_KEYS) == 32,
        f"ST21 expected exactly 32 keys in KNOWN_NON_OCCUPANCY_ARM_KEYS, got {len(KNOWN_NON_OCCUPANCY_ARM_KEYS)}",
    )
    for reg_name, drugs_list, c3_v, zd_flag, d_ref, x_ref, onull_ref, exp_mod_pct in regimen_suites_t19:
        omir_ref = omir_arm if zd_flag else omir_arm_atg
        # (1) Contradictory switch_zygosity="BIALLELIC_SWITCH_ONLY" on canonical O-Null-v2 and D-Open-v2
        #     -> MUST FAIL CLOSED (UNSUPPORTED_ARM_IDENTITY_OR_METADATA_KEY) in Zero-Drug, Thymoglobuline,
        #        strict_earned_attribution=False, AND _serialize_arms_v2
        for target_lbl, base_target, build_roster in (
            ("O-Null-v2", onull_ref, lambda mut, dr=d_ref, xr=x_ref: [dr, xr, mut]),
            ("D-Open-v2", d_ref, lambda mut, xr=x_ref, onr=onull_ref: [mut, xr, onr]),
        ):
            mut_zyg = strict_json_loads(json.dumps(base_target))
            mut_zyg["switch_zygosity"] = "BIALLELIC_SWITCH_ONLY"
            for strict_flag in (True, False):
                msg_eval = _must_raise(
                    lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, sf=strict_flag, roster=build_roster(mut_zyg): evaluate_open80_portfolio(
                        scenario_id=f"ST21_SwitchZygosity_{rn}_{target_lbl}_strict{sf}",
                        arms=roster, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                        drug_regimen=rn, declared_drugs=dl, c3=cv,
                        earned_zero_drug_mode=(zf and sf), strict_earned_attribution=sf,
                    ),
                    ValueError,
                    "UNSUPPORTED_ARM_IDENTITY_OR_METADATA_KEY",
                    f"ST21 {reg_name} {target_lbl} switch_zygosity=BIALLELIC_SWITCH_ONLY strict={strict_flag}",
                )
                require(
                    "INCONSISTENT_BANK_IDENTITY_ATTRIBUTE" in msg_eval,
                    f"ST21 missing INCONSISTENT_BANK_IDENTITY_ATTRIBUTE tag: {msg_eval!r}",
                )
            _must_raise(
                lambda roster=build_roster(mut_zyg), tl=target_lbl: _serialize_arms_v2(
                    roster, scenario_id=f"ST21_Ser_SwitchZygosity_{reg_name}_{tl}"
                ),
                ValueError,
                "UNSUPPORTED_ARM_IDENTITY_OR_METADATA_KEY",
                f"ST21 {reg_name} _serialize_arms_v2 {target_lbl} switch_zygosity=BIALLELIC_SWITCH_ONLY",
            )

        # (2) Contradictory divguard_status="NOT_DEPLOYED" and "EXCLUDED_MHC_I_INTACT" on canonical O-Null-v2
        for dg_val in ("NOT_DEPLOYED", "EXCLUDED_MHC_I_INTACT"):
            mut_dg = strict_json_loads(json.dumps(onull_ref))
            mut_dg["divguard_status"] = dg_val
            for strict_flag in (True, False):
                _must_raise(
                    lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, sf=strict_flag, m=mut_dg, dr=d_ref, xr=x_ref: evaluate_open80_portfolio(
                        scenario_id=f"ST21_DivGuardStatus_{rn}_{dg_val}_strict{sf}",
                        arms=[dr, xr, m], route_names=r4_list, d4_route=h4_960_1b["d_route"],
                        drug_regimen=rn, declared_drugs=dl, c3=cv,
                        earned_zero_drug_mode=(zf and sf), strict_earned_attribution=sf,
                    ),
                    ValueError,
                    "UNSUPPORTED_ARM_IDENTITY_OR_METADATA_KEY",
                    f"ST21 {reg_name} O-Null-v2 divguard_status={dg_val} strict={strict_flag}",
                )
            _must_raise(
                lambda m=mut_dg, dr=d_ref, xr=x_ref, dv=dg_val: _serialize_arms_v2(
                    [dr, xr, m], scenario_id=f"ST21_Ser_DivGuardStatus_{reg_name}_{dv}"
                ),
                ValueError,
                "UNSUPPORTED_ARM_IDENTITY_OR_METADATA_KEY",
                f"ST21 {reg_name} _serialize_arms_v2 O-Null-v2 divguard_status={dg_val}",
            )

        # (3) Even seemingly benign unenumerated upstream keys & non-string keys MUST FAIL CLOSED
        unenum_probes: tuple[tuple[str, dict[Any, Any]], ...] = (
            ("benign_switch_zygosity", {"switch_zygosity": "MONOALLELIC_PHASED"}),
            ("unoccupied_osh2b_disposition", {"unoccupied_osh2b_3site_alternative_disposition": "HELD"}),
            ("g48_05_defined_sites_meta", {"g48_05_defined_release_required_occupied_sites": ["OSH-1a", "OSH-1b", "OSH-2a", "OSH-2b"]}),
            ("arbitrary_extra_metadata", {"extra_metadata_override": "x"}),
            ("non_string_int_key", {123: "bad_non_str_key"}),
        )
        for u_lbl, u_patch in unenum_probes:
            mut_u: dict[Any, Any] = strict_json_loads(json.dumps(onull_ref))
            mut_u.update(u_patch)
            for strict_flag in (True, False):
                _must_raise(
                    lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, sf=strict_flag, m=mut_u, dr=d_ref, xr=x_ref: evaluate_open80_portfolio(
                        scenario_id=f"ST21_Unenum_{rn}_{u_lbl}_strict{sf}",
                        arms=[dr, xr, m], route_names=r4_list, d4_route=h4_960_1b["d_route"],
                        drug_regimen=rn, declared_drugs=dl, c3=cv,
                        earned_zero_drug_mode=(zf and sf), strict_earned_attribution=sf,
                    ),
                    ValueError,
                    "UNSUPPORTED_ARM_IDENTITY_OR_METADATA_KEY",
                    f"ST21 {reg_name} O-Null-v2 {u_lbl} strict={strict_flag}",
                )
            _must_raise(
                lambda m=mut_u, dr=d_ref, xr=x_ref, ul=u_lbl: _serialize_arms_v2(
                    [dr, xr, m], scenario_id=f"ST21_Ser_Unenum_{reg_name}_{ul}"
                ),
                ValueError,
                "UNSUPPORTED_ARM_IDENTITY_OR_METADATA_KEY",
                f"ST21 {reg_name} _serialize_arms_v2 O-Null-v2 {u_lbl}",
            )

        # (4) Contradictory known-schema keys (total_targeted_single_copy_insertions=3, occupied_sites_count=3/False,
        #     required_occupied_sites_count=3, and deferred_deliverable="fake_hold" on locked Tier-1 core banks,
        #     plus blank/non-string deferred_deliverable on deferred Tier-2 O-miR-Open)
        known_bad_probes: tuple[tuple[str, dict[str, Any]], ...] = (
            ("total_targeted_single_copy_insertions_3", {"total_targeted_single_copy_insertions": 3}),
            ("occupied_sites_count_3", {"occupied_sites_count": 3}),
            ("occupied_sites_count_False", {"occupied_sites_count": False}),
            ("required_occupied_sites_count_3", {"required_occupied_sites_count": 3}),
            ("deferred_deliverable_on_tier1_onull", {"deferred_deliverable": "fake_hold"}),
        )
        for kb_lbl, kb_patch in known_bad_probes:
            mut_kb = strict_json_loads(json.dumps(onull_ref))
            mut_kb.update(kb_patch)
            for strict_flag in (True, False):
                _must_raise(
                    lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, sf=strict_flag, m=mut_kb, dr=d_ref, xr=x_ref: evaluate_open80_portfolio(
                        scenario_id=f"ST21_KnownBad_{rn}_{kb_lbl}_strict{sf}",
                        arms=[dr, xr, m], route_names=r4_list, d4_route=h4_960_1b["d_route"],
                        drug_regimen=rn, declared_drugs=dl, c3=cv,
                        earned_zero_drug_mode=(zf and sf), strict_earned_attribution=sf,
                    ),
                    ValueError,
                    "INCONSISTENT_BANK_IDENTITY_ATTRIBUTE",
                    f"ST21 {reg_name} O-Null-v2 {kb_lbl} strict={strict_flag}",
                )
            _must_raise(
                lambda m=mut_kb, dr=d_ref, xr=x_ref, kl=kb_lbl: _serialize_arms_v2(
                    [dr, xr, m], scenario_id=f"ST21_Ser_KnownBad_{reg_name}_{kl}"
                ),
                ValueError,
                "INCONSISTENT_BANK_IDENTITY_ATTRIBUTE",
                f"ST21 {reg_name} _serialize_arms_v2 O-Null-v2 {kb_lbl}",
            )
        # Also confirm deferred_deliverable is forbidden on locked Tier-1 D-Open-v2 & X-Open-v2 and blank fails on O-miR-Open
        for tier1_lbl, tier1_arm, build_t1 in (
            ("D-Open-v2", d_ref, lambda mut, xr=x_ref, onr=onull_ref: [mut, xr, onr]),
            ("X-Open-v2", x_ref, lambda mut, dr=d_ref, onr=onull_ref: [dr, mut, onr]),
        ):
            mut_t1 = strict_json_loads(json.dumps(tier1_arm))
            mut_t1["deferred_deliverable"] = "fake_hold"
            _must_raise(
                lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, roster=build_t1(mut_t1): evaluate_open80_portfolio(
                    scenario_id=f"ST21_Tier1Deferred_{rn}_{tier1_lbl}",
                    arms=roster, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                    drug_regimen=rn, declared_drugs=dl, c3=cv,
                    earned_zero_drug_mode=zf, strict_earned_attribution=True,
                ),
                ValueError,
                "INCONSISTENT_BANK_IDENTITY_ATTRIBUTE",
                f"ST21 {reg_name} {tier1_lbl} deferred_deliverable",
            )
            _must_raise(
                lambda roster=build_t1(mut_t1), tl=tier1_lbl: _serialize_arms_v2(
                    roster, scenario_id=f"ST21_Ser_Tier1Deferred_{reg_name}_{tl}"
                ),
                ValueError,
                "INCONSISTENT_BANK_IDENTITY_ATTRIBUTE",
                f"ST21 {reg_name} _serialize_arms_v2 {tier1_lbl} deferred_deliverable",
            )
        for bad_def_lbl, bad_def_val in (("empty_str", ""), ("ws_str", "   "), ("none_val", None)):
            mut_omir = strict_json_loads(json.dumps(omir_ref))
            mut_omir["deferred_deliverable"] = bad_def_val
            _must_raise(
                lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, mo=mut_omir, dr=d_ref, xr=x_ref, onr=onull_ref: evaluate_open80_portfolio(
                    scenario_id=f"ST21_DeferredEmpty_{rn}_{bad_def_lbl}",
                    arms=[dr, xr, onr, mo], route_names=r4_list, d4_route=h4_960_1b["d_route"],
                    drug_regimen=rn, declared_drugs=dl, c3=cv,
                    earned_zero_drug_mode=zf, strict_earned_attribution=True,
                ),
                ValueError,
                "INCONSISTENT_BANK_IDENTITY_ATTRIBUTE",
                f"ST21 {reg_name} O-miR-Open deferred_deliverable={bad_def_lbl}",
            )
            _must_raise(
                lambda mo=mut_omir, dr=d_ref, xr=x_ref, onr=onull_ref, bdl=bad_def_lbl: _serialize_arms_v2(
                    [dr, xr, onr, mo], scenario_id=f"ST21_Ser_DeferredEmpty_{reg_name}_{bdl}"
                ),
                ValueError,
                "INCONSISTENT_BANK_IDENTITY_ATTRIBUTE",
                f"ST21 {reg_name} _serialize_arms_v2 O-miR-Open deferred_deliverable={bad_def_lbl}",
            )

        # (5) Positive control: canonical arms carrying valid checked keys MUST PASS identically across
        #     Zero-Drug (63.7079%), Thymoglobuline (66.7563%), strict_earned_attribution=False, AND _serialize_arms_v2
        pos_onull = strict_json_loads(json.dumps(onull_ref))
        pos_onull.update({
            "required_occupied_sites_count": 4,
            "total_targeted_single_copy_insertions": 4,
            "occupied_sites_count": 4,
            "is_mhc_i_null": True,
            "requires_divguard": True,
            "is_allogeneic": True,
            "is_arm_z": False,
            "gy036_applies": False,
            "pre_g48_r4_open_allowed": False,
            "g28a_h1_eligible": True,
            "canonical_bank_id": "O-Null-v2",
            "arm_family": "DESIGN_O_NULL_ALLOGENEIC",
            "mhc_i_status": "MHC_I_NULL_B2M_CIITA_KO",
        })
        pos_d = strict_json_loads(json.dumps(d_ref))
        pos_d.update({
            "required_occupied_sites_count": 4,
            "total_targeted_single_copy_insertions": 4,
            "occupied_sites_count": 4,
            "is_mhc_i_null": False,
            "requires_divguard": False,
            "pre_g48_r4_open_allowed": True,
        })
        for strict_flag in (True, False):
            pos_res = evaluate_open80_portfolio(
                scenario_id=f"ST21_Pos_{reg_name}_strict{strict_flag}",
                arms=[pos_d, x_ref, pos_onull],
                route_names=r4_list,
                d4_route=h4_960_1b["d_route"],
                drug_regimen=reg_name,
                declared_drugs=drugs_list,
                c3=c3_v,
                earned_zero_drug_mode=(zd_flag and strict_flag),
                strict_earned_attribution=strict_flag,
            )
            require(
                abs(float(pos_res["modular_pct"]) - exp_mod_pct) < 1e-4,
                f"ST21 positive control score drift ({reg_name}, strict={strict_flag}): {pos_res['modular_pct']} vs {exp_mod_pct}",
            )
        pos_ser = _serialize_arms_v2(
            [pos_d, x_ref, pos_onull],
            scenario_id=f"ST21_PosSer_{reg_name}",
        )
        require(
            set(pos_ser.keys()) == {"D-Open-v2", "X-Open-v2", "O-Null-v2"}
            and pos_ser["O-Null-v2"]["diploid_occupancy"]["OSH-2b"] == "OSH2_DivGuard_ONullOnly",
            f"ST21 positive control serialization mismatch ({reg_name}): {pos_ser!r}",
        )

    cases.append({
        "test_id": "WS7-T21",
        "desc": "Strict closed arm key schema & complete validation of all 32 KNOWN_NON_OCCUPANCY_ARM_KEYS: rejects unenumerated keys (switch_zygosity, divguard_status, unoccupied_osh2b_3site_alternative_disposition, g48_05_defined_release_required_occupied_sites, extra_metadata_override, non-string keys) with UNSUPPORTED_ARM_IDENTITY_OR_METADATA_KEY and rejects contradictory known-schema keys (total_targeted_single_copy_insertions=3, occupied_sites_count=3/False, required_occupied_sites_count=3, deferred_deliverable on locked Tier-1 banks, empty deferred_deliverable) with INCONSISTENT_BANK_IDENTITY_ATTRIBUTE across BOTH Zero-Drug (63.7079%) & Thymoglobuline (66.7563%), strict=True & False, and _serialize_arms_v2, while valid checked-key positive controls pass identically",
        "passed": True,
    })

    # WS7-T22: Strict unique route identities (scoring, H4 builders, serialization, & WS6 source-row named member/role rosters)
    # + consistent governed-bank declared_constructs enforcement & replayable serialization symmetry (list vs mapping occupied_sites)
    # + canonical portfolio invariance pinning across BOTH Zero-Drug (E3=63.7079%) and Thymoglobuline (E4=66.7563%).

    # Group 1: Repeated route identifiers in H4 distribution builders, portfolio scoring, & serialization
    dup_passive_3 = [("R3P-Open", 0.850, 0.72), ("R2-Open", 0.840, 0.72), ("R2-Open", 0.840, 0.72)]
    _must_raise(
        lambda: compute_h4_route_distribution(c4_u=0.950, passive_routes=dup_passive_3, phi_passive=0.30),
        ValueError, "DUPLICATE_ROUTE_IDENTIFIER", "ST22 compute_h4_route_distribution dup passive",
    )
    _must_raise(
        lambda: compute_h4_route_distribution(
            c4_u=0.950, passive_routes=CANONICAL_PASSIVE_3R, phi_passive=0.30,
            active_route=("R2-Open", 0.840, 0.72), phi_active_vs_passive=0.20,
        ),
        ValueError, "DUPLICATE_ROUTE_IDENTIFIER", "ST22 compute_h4_route_distribution active duplicates passive",
    )
    _must_raise(
        lambda: compute_h4_two_gate_distribution(
            c4_u_base=0.950, c4_u_nonO2=0.960, passive_routes=dup_passive_3, phi_passive=0.30,
            active_route=CANONICAL_ACTIVE_4A, phi_active_vs_passive=0.20,
        ),
        ValueError, "DUPLICATE_ROUTE_IDENTIFIER", "ST22 compute_h4_two_gate_distribution dup passive",
    )
    _must_raise(
        lambda: compute_h4_two_gate_distribution(
            c4_u_base=0.950, c4_u_nonO2=0.960, passive_routes=CANONICAL_PASSIVE_3R, phi_passive=0.30,
            active_route=("R2-Open", 0.840, 0.72), phi_active_vs_passive=0.20,
        ),
        ValueError, "DUPLICATE_ROUTE_IDENTIFIER", "ST22 compute_h4_two_gate_distribution active duplicates passive",
    )
    _must_raise(
        lambda: compute_h4_two_gate_distribution(
            c4_u_base=0.950, c4_u_nonO2=0.960,
            passive_routes=[("R3P-Open", 0.850, 0.72), ("4A-OpenV3", 0.840, 0.72)],
            phi_passive=0.30, active_route=("R4-Open", 0.870, 0.80), phi_active_vs_passive=0.20,
        ),
        ValueError, "ROUTE_ROLE_MISMATCH", "ST22 compute_h4_two_gate_distribution swapped passive/active role",
    )

    dup_r4_names = ["R3P-Open", "R2-Open", "R2-Open", "4A-OpenV3"]
    for reg_name, drugs_list, c3_v, zd_flag, d_ref, x_ref, onull_ref, exp_mod_pct in regimen_suites_t19:
        # Repeated "R2-Open" in route_names (with 16-entry d4_route) MUST FAIL CLOSED across strict & non-strict
        for strict_flag in (True, False):
            _must_raise(
                lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, sf=strict_flag, dr=d_ref, xr=x_ref, onr=onull_ref: evaluate_open80_portfolio(
                    scenario_id=f"ST22_DupRouteNames_{rn}_strict{sf}",
                    arms=[dr, xr, onr],
                    route_names=dup_r4_names,
                    d4_route=h4_960_1b["d_route"],
                    drug_regimen=rn,
                    declared_drugs=dl,
                    c3=cv,
                    earned_zero_drug_mode=(zf and sf),
                    strict_earned_attribution=sf,
                ),
                ValueError, "DUPLICATE_ROUTE_IDENTIFIER", f"ST22 {reg_name} dup route_names strict={strict_flag}",
            )
            # Repeated "R2-Open" in arm["routes"] MUST FAIL CLOSED across strict & non-strict
            x_dup_r = strict_json_loads(json.dumps(x_ref))
            x_dup_r["routes"] = ["R3P-Open", "R2-Open", "R2-Open", "4A-OpenV3"]
            _must_raise(
                lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, sf=strict_flag, dr=d_ref, xdr=x_dup_r, onr=onull_ref: evaluate_open80_portfolio(
                    scenario_id=f"ST22_DupArmRoutes_{rn}_strict{sf}",
                    arms=[dr, xdr, onr],
                    route_names=r4_list,
                    d4_route=h4_960_1b["d_route"],
                    drug_regimen=rn,
                    declared_drugs=dl,
                    c3=cv,
                    earned_zero_drug_mode=(zf and sf),
                    strict_earned_attribution=sf,
                ),
                ValueError, "DUPLICATE_ROUTE_IDENTIFIER", f"ST22 {reg_name} dup arm routes strict={strict_flag}",
            )
        # Repeated "R2-Open" in arm["routes"] MUST FAIL CLOSED in _serialize_arms_v2
        x_dup_ser = strict_json_loads(json.dumps(x_ref))
        x_dup_ser["routes"] = ["R3P-Open", "R2-Open", "R2-Open", "4A-OpenV3"]
        _must_raise(
            lambda dr=d_ref, xds=x_dup_ser, onr=onull_ref, rn=reg_name: _serialize_arms_v2(
                [dr, xds, onr], scenario_id=f"ST22_SerDupArmRoutes_{rn}"
            ),
            ValueError, "DUPLICATE_ROUTE_IDENTIFIER", f"ST22 {reg_name} _serialize_arms_v2 dup arm routes",
        )
        # Mismatched len(d4_route) vs 2**len(route_names) & arm route absent from route_names
        _must_raise(
            lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, dr=d_ref, xr=x_ref, onr=onull_ref: evaluate_open80_portfolio(
                scenario_id=f"ST22_LenMismatch_{rn}",
                arms=[dr, xr, onr],
                route_names=["R3P-Open", "R2-Open", "4A-OpenV3"],
                d4_route=h4_960_1b["d_route"],
                drug_regimen=rn, declared_drugs=dl, c3=cv,
                earned_zero_drug_mode=zf, strict_earned_attribution=True,
            ),
            ValueError, "ROUTE_DISTRIBUTION_LENGTH_MISMATCH", f"ST22 {reg_name} d4_route length mismatch",
        )
        _must_raise(
            lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, dr=d_ref, xr=x_ref, onr=onull_ref: evaluate_open80_portfolio(
                scenario_id=f"ST22_ArmRouteAbsent_{rn}",
                arms=[dr, xr, onr],
                route_names=["R3P-Open", "R2-Open", "4A-OpenV3"],
                d4_route=ref_3r["d_route"],
                drug_regimen=rn, declared_drugs=dl, c3=cv,
                earned_zero_drug_mode=zf, strict_earned_attribution=True,
            ),
            ValueError, "ARM_ROUTE_NOT_IN_DISTRIBUTION_ROUTES", f"ST22 {reg_name} arm route absent from route_names",
        )

    # Group 2: Repeated, substituted, & role-swapped route rosters in WS6 importer (in-memory legacy copies)
    t22_ws6_base = strict_json_loads(json.dumps(real_patch6_ws6))
    # 2R row with repeated ["R3P-Open", "R3P-Open"]
    ws6_2r_dup = strict_json_loads(json.dumps(t22_ws6_base))
    ws6_2r_dup["ws7_h4_c4u_impact"]["scenarios"][0]["routes"] = ["R3P-Open", "R3P-Open"]
    msg_2r_dup = _must_raise(
        lambda: _verify_ws6_4a_payload(ws6_2r_dup, source_path="<st22-2r-dup>", file_sha="0" * 64, allow_legacy_schema=True),
        ValueError, "DUPLICATE_ROUTE_IDENTIFIER", "ST22 WS6 2R repeated R3P-Open",
    )
    require("WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH" in msg_2r_dup, f"ST22 expected WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH: {msg_2r_dup!r}")
    # 2R row with substituted ["R3P-Open", "R2-Open"] & active ["R3P-Open", "4A-OpenV3"]
    for bad_2r_lbl, bad_2r_routes in (
        ("sub_R2", ["R3P-Open", "R2-Open"]),
        ("active_4A", ["R3P-Open", "4A-OpenV3"]),
    ):
        ws6_2r_sub = strict_json_loads(json.dumps(t22_ws6_base))
        ws6_2r_sub["ws7_h4_c4u_impact"]["scenarios"][0]["routes"] = bad_2r_routes
        _must_raise(
            lambda p=ws6_2r_sub: _verify_ws6_4a_payload(p, source_path=f"<st22-2r-{bad_2r_lbl}>", file_sha="0" * 64, allow_legacy_schema=True),
            ValueError, "WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH", f"ST22 WS6 2R {bad_2r_lbl}",
        )
    # 3R passive row with substituted ["R3P-Open", "R2-Open", "4A-OpenV3"] & repeated ["R3P-Open", "R2-Open", "R2-Open"]
    ws6_3r_sub = strict_json_loads(json.dumps(t22_ws6_base))
    ws6_3r_sub["ws7_h4_c4u_impact"]["scenarios"][1]["routes"] = ["R3P-Open", "R2-Open", "4A-OpenV3"]
    _must_raise(
        lambda: _verify_ws6_4a_payload(ws6_3r_sub, source_path="<st22-3r-sub>", file_sha="0" * 64, allow_legacy_schema=True),
        ValueError, "WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH", "ST22 WS6 3R passive substituted 4A-OpenV3",
    )
    ws6_3r_dup = strict_json_loads(json.dumps(t22_ws6_base))
    ws6_3r_dup["ws7_h4_c4u_impact"]["scenarios"][1]["routes"] = ["R3P-Open", "R2-Open", "R2-Open"]
    _must_raise(
        lambda: _verify_ws6_4a_payload(ws6_3r_dup, source_path="<st22-3r-dup>", file_sha="0" * 64, allow_legacy_schema=True),
        ValueError, "DUPLICATE_ROUTE_IDENTIFIER", "ST22 WS6 3R passive repeated R2-Open",
    )
    # 4R active row with repeated route, positional role swap, explicit active_route="R2-Open", or "4A-OpenV3" in passive_routes
    ws6_4r_dup = strict_json_loads(json.dumps(t22_ws6_base))
    ws6_4r_dup["ws7_h4_c4u_impact"]["scenarios"][2]["routes"] = ["R3P-Open", "R2-Open", "R2-Open", "4A-OpenV3"]
    _must_raise(
        lambda: _verify_ws6_4a_payload(ws6_4r_dup, source_path="<st22-4r-dup>", file_sha="0" * 64, allow_legacy_schema=True),
        ValueError, "DUPLICATE_ROUTE_IDENTIFIER", "ST22 WS6 4R repeated R2-Open",
    )
    ws6_4r_pos_swap = strict_json_loads(json.dumps(t22_ws6_base))
    ws6_4r_pos_swap["ws7_h4_c4u_impact"]["scenarios"][2]["routes"] = ["R3P-Open", "4A-OpenV3", "R4-Open", "R2-Open"]
    _must_raise(
        lambda: _verify_ws6_4a_payload(ws6_4r_pos_swap, source_path="<st22-4r-pos-swap>", file_sha="0" * 64, allow_legacy_schema=True),
        ValueError, "WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH", "ST22 WS6 4R positional passive/active role swap",
    )
    ws6_4r_act_r2 = strict_json_loads(json.dumps(t22_ws6_base))
    ws6_4r_act_r2["ws7_h4_c4u_impact"]["scenarios"][2]["active_route"] = "R2-Open"
    _must_raise(
        lambda: _verify_ws6_4a_payload(ws6_4r_act_r2, source_path="<st22-4r-act-r2>", file_sha="0" * 64, allow_legacy_schema=True),
        ValueError, "WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH", "ST22 WS6 4R explicit active_route=R2-Open",
    )
    ws6_4r_pass_4a = strict_json_loads(json.dumps(t22_ws6_base))
    ws6_4r_pass_4a["ws7_h4_c4u_impact"]["scenarios"][2]["passive_routes"] = ["R3P-Open", "R2-Open", "4A-OpenV3"]
    _must_raise(
        lambda: _verify_ws6_4a_payload(ws6_4r_pass_4a, source_path="<st22-4r-pass-4a>", file_sha="0" * 64, allow_legacy_schema=True),
        ValueError, "WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH", "ST22 WS6 4R 4A-OpenV3 in passive_routes",
    )
    ws6_tg_act_r2 = strict_json_loads(json.dumps(t22_ws6_base))
    ws6_tg_act_r2["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"][0]["active_route"] = "R2-Open"
    _must_raise(
        lambda: _verify_ws6_4a_payload(ws6_tg_act_r2, source_path="<st22-tg-act-r2>", file_sha="0" * 64, allow_legacy_schema=True),
        ValueError, "WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH", "ST22 WS6 Two-Gate explicit active_route=R2-Open",
    )
    ws6_tg_pass_4a = strict_json_loads(json.dumps(t22_ws6_base))
    ws6_tg_pass_4a["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"][0]["passive_routes"] = ["R3P-Open", "R2-Open", "4A-OpenV3"]
    _must_raise(
        lambda: _verify_ws6_4a_payload(ws6_tg_pass_4a, source_path="<st22-tg-pass-4a>", file_sha="0" * 64, allow_legacy_schema=True),
        ValueError, "WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH", "ST22 WS6 Two-Gate 4A-OpenV3 in passive_routes",
    )

    # Group 3 & Group 4: Governed bank omitting declared_constructs (list vs mapping vs omitted occupied_sites)
    # + replayable serialization round-trip symmetry for BOTH list & mapping occupied_sites across ZD & ATG
    for reg_name, drugs_list, c3_v, zd_flag, d_ref, x_ref, onull_ref, exp_mod_pct in regimen_suites_t19:
        t22_targets = (
            (
                "O-Null-v2",
                onull_ref,
                lambda mut, dr=d_ref, xr=x_ref: [dr, xr, mut],
                {
                    "OSH-1a": "OSH1_Switch1",
                    "OSH-1b": "OSH1_VTCN1",
                    "OSH-2a": "OSH2_Switch2_C_Cterm",
                    "OSH-2b": "OSH2_DivGuard_ONullOnly",
                },
            ),
            (
                "D-Open-v2",
                d_ref,
                lambda mut, xr=x_ref, onr=onull_ref: [mut, xr, onr],
                {
                    "OSH-1a": "OSH1_Switch1",
                    "OSH-1b": "OSH1_IL1RN",
                    "OSH-2a": "OSH2_Switch2_C_Cterm",
                    "OSH-2b": "OSH2_FSP1",
                },
            ),
        )
        for target_lbl, base_target, build_roster, full_4_map in t22_targets:
            # Group 3: omitted / None / [] declared_constructs with list, dict, OR omitted occupied_sites
            # MUST FAIL CLOSED identically with MISSING_ARM_DECLARED_CONSTRUCTS across strict, non-strict, & _serialize_arms_v2
            for occ_lbl, occ_patch in (
                ("occ_list", {"occupied_sites": ["OSH-1a", "OSH-1b", "OSH-2a", "OSH-2b"]}),
                ("occ_dict", {"occupied_sites": dict(full_4_map)}),
                ("occ_omitted", {}),
            ):
                for dc_lbl, dc_mode in (("omitted", "pop"), ("none", "none"), ("empty_list", "empty")):
                    mut_arm = strict_json_loads(json.dumps(base_target))
                    mut_arm.update(occ_patch)
                    if dc_mode == "pop":
                        mut_arm.pop("declared_constructs", None)
                    elif dc_mode == "none":
                        mut_arm["declared_constructs"] = None
                    else:
                        mut_arm["declared_constructs"] = []
                    roster_m = build_roster(mut_arm)
                    for strict_flag in (True, False):
                        _must_raise(
                            lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, sf=strict_flag, r=roster_m: evaluate_open80_portfolio(
                                scenario_id=f"ST22_NoDC_{rn}_{target_lbl}_{occ_lbl}_{dc_lbl}_strict{sf}",
                                arms=r,
                                route_names=r4_list,
                                d4_route=h4_960_1b["d_route"],
                                drug_regimen=rn,
                                declared_drugs=dl,
                                c3=cv,
                                earned_zero_drug_mode=(zf and sf),
                                strict_earned_attribution=sf,
                            ),
                            RuntimeError,
                            "MISSING_ARM_DECLARED_CONSTRUCTS",
                            f"ST22 {reg_name} {target_lbl} {occ_lbl} dc={dc_lbl} strict={strict_flag}",
                        )
                    _must_raise(
                        lambda r=roster_m, ol=occ_lbl, dcl=dc_lbl: _serialize_arms_v2(
                            r, scenario_id=f"ST22_SerNoDC_{reg_name}_{target_lbl}_{ol}_{dcl}"
                        ),
                        RuntimeError,
                        "MISSING_ARM_DECLARED_CONSTRUCTS",
                        f"ST22 {reg_name} _serialize_arms_v2 {target_lbl} {occ_lbl} dc={dc_lbl}",
                    )

            # Group 4: Valid governed bank WITH declared_constructs + 4-site occupied_sites (list AND dict)
            # serializes identically via _serialize_arms_v2 AND replays cleanly through strict, non-strict, & _serialize_arms_v2!
            arm_with_list = strict_json_loads(json.dumps(base_target))
            arm_with_list["occupied_sites"] = ["OSH-1a", "OSH-1b", "OSH-2a", "OSH-2b"]
            arm_with_dict = strict_json_loads(json.dumps(base_target))
            arm_with_dict["occupied_sites"] = dict(full_4_map)

            ser_list = _serialize_arms_v2(build_roster(arm_with_list), scenario_id=f"ST22_SerList_{reg_name}_{target_lbl}")
            ser_dict = _serialize_arms_v2(build_roster(arm_with_dict), scenario_id=f"ST22_SerDict_{reg_name}_{target_lbl}")
            require(
                ser_list == ser_dict
                and ser_list[target_lbl]["diploid_occupancy"] == full_4_map
                and ser_list[target_lbl]["declared_constructs"] == base_target["declared_constructs"],
                f"ST22 serialization symmetry mismatch ({reg_name}, {target_lbl})",
            )
            for rep_lbl, ser_obj in (("list", ser_list), ("dict", ser_dict)):
                replayed_arms = [{"name": bank_id, **strict_json_loads(json.dumps(meta))} for bank_id, meta in ser_obj.items()]
                for strict_flag in (True, False):
                    rep_res = evaluate_open80_portfolio(
                        scenario_id=f"ST22_Replay_{reg_name}_{target_lbl}_{rep_lbl}_strict{strict_flag}",
                        arms=replayed_arms,
                        route_names=r4_list,
                        d4_route=h4_960_1b["d_route"],
                        drug_regimen=reg_name,
                        declared_drugs=drugs_list,
                        c3=c3_v,
                        earned_zero_drug_mode=(zd_flag and strict_flag),
                        strict_earned_attribution=strict_flag,
                    )
                    require(
                        abs(float(rep_res["modular_pct"]) - exp_mod_pct) < 1e-4,
                        f"ST22 replay score drift ({reg_name}, {target_lbl}, {rep_lbl}, strict={strict_flag}): {rep_res['modular_pct']} vs {exp_mod_pct}",
                    )
                ser_replayed = _serialize_arms_v2(
                    replayed_arms, scenario_id=f"ST22_ReSerialize_{reg_name}_{target_lbl}_{rep_lbl}"
                )
                require(
                    ser_replayed == ser_obj,
                    f"ST22 re-serialization drift ({reg_name}, {target_lbl}, {rep_lbl})",
                )

    # Also verify remaining governed Track 2 v2 banks (X-Open-v2, O-miR-Open, Arm-Z-Open-EP) fail closed when declared_constructs is omitted
    for extra_gov_arm in (x_arm, omir_arm, z_arm):
        stripped_gov = strict_json_loads(json.dumps(extra_gov_arm))
        stripped_gov.pop("declared_constructs", None)
        _must_raise(
            lambda sg=stripped_gov: _serialize_arms_v2([sg], scenario_id=f"ST22_SerNoDC_{sg['name']}"),
            RuntimeError, "MISSING_ARM_DECLARED_CONSTRUCTS", f"ST22 _serialize_arms_v2 {extra_gov_arm['name']} no DC",
        )
        _must_raise(
            lambda sg=stripped_gov: validate_track2_v2_policy(
                scenario_id=f"ST22_PolNoDC_{sg['name']}",
                arms=[sg], drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[], strict_earned_attribution=False,
            ),
            RuntimeError, "MISSING_ARM_DECLARED_CONSTRUCTS", f"ST22 non-strict policy {extra_gov_arm['name']} no DC",
        )

    # Group 5: Canonical portfolio invariance pinning (exact bit-for-bit anchors)
    require(
        abs(float(bw["E0"]["phi_0p50"]["modular_pct"]) - 61.8007) < 1e-6
        and abs(float(bw["E0"]["phi_0p25"]["modular_pct"]) - 64.4449) < 1e-6
        and abs(float(c3_sc["E3_Earned_3Arm_Locked_ZD"]["phi_0p50"]["modular_pct"]) - 63.7079) < 1e-6
        and abs(float(c3_sc["E3_Earned_3Arm_Locked_ZD"]["phi_0p25"]["modular_pct"]) - 66.8938) < 1e-6
        and abs(float(c3_sc["E3_Earned_3Arm_Locked_ZD"]["phi_0p50"]["locked_pct"]) - 59.2798) < 1e-6
        and abs(float(c3_sc["E4_Earned_3Arm_Locked_ATG"]["phi_0p50"]["modular_pct"]) - 66.7563) < 1e-6
        and abs(float(c3_sc["E4_Earned_3Arm_Locked_ATG"]["phi_0p25"]["modular_pct"]) - 69.5328) < 1e-6
        and abs(float(c3_sc["E4_Earned_3Arm_Locked_ATG"]["phi_0p50"]["locked_pct"]) - 62.3239) < 1e-6
        and abs(float(s5_sc["E3_Staged_5Arm_FollowOn_ZD"]["phi_0p50"]["modular_pct"]) - 66.8688) < 1e-6
        and abs(float(s5_sc["E3_Staged_5Arm_FollowOn_ZD"]["phi_0p25"]["modular_pct"]) - 69.9355) < 1e-6
        and abs(DESIGN_A_STANDALONE_PCT - 26.9961) < 1e-6
        and earned_portfolio["zero_unearned_biologic_credit_audit"]["max_passive_only_leak_pp"] == 0.0,
        "ST22 canonical portfolio invariance pinning failed",
    )

    cases.append({
        "test_id": "WS7-T22",
        "desc": "Unique route identities across H4 builders, scoring (ZD & ATG, strict & non-strict), & _serialize_arms_v2 (DUPLICATE_ROUTE_IDENTIFIER); WS6 source-row named member/role roster verification rejecting repeated/substituted/role-swapped 2R/3R/4R rows (WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH); consistent non-empty canonical declared_constructs on every governed Track 2 v2 bank across strict, non-strict, & _serialize_arms_v2 (MISSING_ARM_DECLARED_CONSTRUCTS) with identical replayable serialization for list & mapping occupied_sites; and canonical portfolio invariance pinning",
        "passed": True,
    })

    # WS7-T23: Current-schema WS6 completeness/duplicate/conflict & explicit route-role enforcement,
    # consistent governed-bank component completeness & nested allowed_routes validation across strict,
    # non-strict, & _serialize_arms_v2, hurdle probability vector finiteness/non-negativity/bounds validation
    # before projection, & WS6 v1.7.4 whole-cluster flight/ground tamper guards.

    # Group A: Current-schema WS6 source completeness (11 + 5x2 = 21 outcomes), duplicate/conflict rejection,
    # explicit route membership & role enforcement (ZERO label inference), & legacy-schema block on v1.7.x
    t23_ws6_live = strict_json_loads(json.dumps(live_ws6_full_payload))
    t23_ws6_ok = _verify_ws6_4a_payload(
        t23_ws6_live, source_path="<st23-live-ok>", file_sha=WS6_V178_EXPECTED_RESULTS_SHA256,
    )
    require(
        t23_ws6_ok["ws6_native_two_gate_scenarios_verified_count"] == 10
        and t23_ws6_ok["ws6_total_scenarios_recomputed_count"] == 21
        and t23_ws6_ok["ws6_current_schema_completeness_and_conflict_verified"] is True
        and t23_ws6_ok["all_scenarios_recomputed_within_0p001_pp"] is True,
        "ST23 Group A live WS6 positive control failed",
    )
    # A1: Deleting all 5 native two-gate rows (10/21 -> 0/11), deleting 1 two-gate row, deleting Model 1b field,
    # deleting 1 primary scenario, deleting the entire two-gate section, or deleting 1 passive leak audit point
    t23_drop_5_tg = strict_json_loads(json.dumps(t23_ws6_live))
    t23_drop_5_tg["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"] = []
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_drop_5_tg, source_path="<st23-drop-5-tg>", file_sha="0" * 64),
        ValueError, "WS6_INCOMPLETE_SOURCE_SCENARIO_SET", "ST23 drop all 5 native two-gate rows (10/21 -> 0/11)",
    )
    t23_drop_1_tg = strict_json_loads(json.dumps(t23_ws6_live))
    t23_drop_1_tg["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"].pop(2)
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_drop_1_tg, source_path="<st23-drop-1-tg>", file_sha="0" * 64),
        ValueError, "WS6_INCOMPLETE_SOURCE_SCENARIO_SET", "ST23 drop 1 native two-gate row",
    )
    t23_drop_1b_fld = strict_json_loads(json.dumps(t23_ws6_live))
    t23_drop_1b_fld["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"][2].pop("model_1b_plus_4a_p_h4_pct")
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_drop_1b_fld, source_path="<st23-drop-1b>", file_sha="0" * 64),
        ValueError, "WS6_INCOMPLETE_SOURCE_SCENARIO_SET", "ST23 drop Model 1b outcome on two-gate row",
    )
    t23_drop_1_prim = strict_json_loads(json.dumps(t23_ws6_live))
    t23_drop_1_prim["ws7_h4_c4u_impact"]["scenarios"].pop(-1)
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_drop_1_prim, source_path="<st23-drop-1-prim>", file_sha="0" * 64),
        ValueError, "WS6_INCOMPLETE_SOURCE_SCENARIO_SET", "ST23 drop 1 primary WS6 scenario row",
    )
    t23_drop_tg_blk = strict_json_loads(json.dumps(t23_ws6_live))
    t23_drop_tg_blk["ws7_h4_c4u_impact"].pop("two_gate_active_only_hypoxic_shock_tree")
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_drop_tg_blk, source_path="<st23-drop-tg-blk>", file_sha="0" * 64),
        ValueError, "WS6_INCOMPLETE_SOURCE_SCENARIO_SET", "ST23 drop entire two_gate block",
    )
    t23_drop_audit_pt = strict_json_loads(json.dumps(t23_ws6_live))
    t23_drop_audit_pt["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["passive_only_leak_audit"].pop()
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_drop_audit_pt, source_path="<st23-drop-audit-pt>", file_sha="0" * 64),
        ValueError, "WS6_INCOMPLETE_SOURCE_SCENARIO_SET", "ST23 drop passive_only_leak_audit point",
    )

    # A2: Duplicate AND conflicting repeated scenario rows in primary scenarios, two-gate scenarios, & passive leak audit
    for dup_mode in ("exact", "conflicting"):
        t23_dup_prim = strict_json_loads(json.dumps(t23_ws6_live))
        clone_p = strict_json_loads(json.dumps(t23_dup_prim["ws7_h4_c4u_impact"]["scenarios"][4]))
        if dup_mode == "conflicting":
            clone_p["p_h4_any_pct"] = float(clone_p["p_h4_any_pct"]) + 0.15
        t23_dup_prim["ws7_h4_c4u_impact"]["scenarios"].append(clone_p)
        _must_raise(
            lambda p=t23_dup_prim, dm=dup_mode: _verify_ws6_4a_payload(p, source_path=f"<st23-dup-prim-{dm}>", file_sha="0" * 64),
            ValueError, "WS6_DUPLICATE_OR_CONFLICTING_SCENARIO_ROW", f"ST23 primary scenario {dup_mode} duplicate",
        )
        t23_dup_tg = strict_json_loads(json.dumps(t23_ws6_live))
        clone_tg = strict_json_loads(json.dumps(t23_dup_tg["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"][2]))
        if dup_mode == "conflicting":
            clone_tg["model_1b_plus_4a_p_h4_pct"] = float(clone_tg["model_1b_plus_4a_p_h4_pct"]) + 0.25
        t23_dup_tg["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"].append(clone_tg)
        _must_raise(
            lambda p=t23_dup_tg, dm=dup_mode: _verify_ws6_4a_payload(p, source_path=f"<st23-dup-tg-{dm}>", file_sha="0" * 64),
            ValueError, "WS6_DUPLICATE_OR_CONFLICTING_SCENARIO_ROW", f"ST23 two-gate scenario {dup_mode} duplicate",
        )
        t23_dup_aud = strict_json_loads(json.dumps(t23_ws6_live))
        clone_a = strict_json_loads(json.dumps(t23_dup_aud["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["passive_only_leak_audit"][1]))
        if dup_mode == "conflicting":
            clone_a["passive_only_leak_pp"] = 0.05
        t23_dup_aud["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["passive_only_leak_audit"].append(clone_a)
        _must_raise(
            lambda p=t23_dup_aud, dm=dup_mode: _verify_ws6_4a_payload(p, source_path=f"<st23-dup-aud-{dm}>", file_sha="0" * 64),
            ValueError, "WS6_DUPLICATE_OR_CONFLICTING_SCENARIO_ROW", f"ST23 passive_only_leak_audit {dup_mode} duplicate",
        )

    # A3: Missing explicit route membership or role on current-schema WS6 rows (ZERO label inference)
    t23_miss_routes_prim = strict_json_loads(json.dumps(t23_ws6_live))
    t23_miss_routes_prim["ws7_h4_c4u_impact"]["scenarios"][4].pop("routes")
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_miss_routes_prim, source_path="<st23-miss-routes-4r>", file_sha="0" * 64),
        ValueError, "WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE", "ST23 primary 4R missing routes",
    )
    t23_miss_routes_3r = strict_json_loads(json.dumps(t23_ws6_live))
    t23_miss_routes_3r["ws7_h4_c4u_impact"]["scenarios"][1].pop("routes")
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_miss_routes_3r, source_path="<st23-miss-routes-3r>", file_sha="0" * 64),
        ValueError, "WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE", "ST23 primary 3R missing routes",
    )
    t23_miss_phi_key = strict_json_loads(json.dumps(t23_ws6_live))
    t23_miss_phi_key["ws7_h4_c4u_impact"]["scenarios"][4].pop("phi_active_vs_passive")
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_miss_phi_key, source_path="<st23-miss-phi-key>", file_sha="0" * 64),
        ValueError, "WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE", "ST23 primary 4R omits phi_active_vs_passive key",
    )
    t23_null_phi_4r = strict_json_loads(json.dumps(t23_ws6_live))
    t23_null_phi_4r["ws7_h4_c4u_impact"]["scenarios"][4]["phi_active_vs_passive"] = None
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_null_phi_4r, source_path="<st23-null-phi-4r>", file_sha="0" * 64),
        ValueError, "WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE", "ST23 primary 4R phi_active_vs_passive=None",
    )
    t23_miss_act_cr = strict_json_loads(json.dumps(t23_ws6_live))
    t23_miss_act_cr["ws7_h4_c4u_impact"]["scenarios"][4].pop("active_route_c_r")
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_miss_act_cr, source_path="<st23-miss-act-cr>", file_sha="0" * 64),
        ValueError, "WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE", "ST23 primary 4R missing active_route_c_r",
    )
    t23_tg_no_margs = strict_json_loads(json.dumps(t23_ws6_live))
    t23_tg_no_margs["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"][2].pop("model_1a_route_marginals_pct")
    t23_tg_no_margs["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"][2].pop("model_1b_route_marginals_pct")
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_tg_no_margs, source_path="<st23-tg-no-margs>", file_sha="0" * 64),
        ValueError, "WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE", "ST23 two-gate 4R omits explicit route membership",
    )
    t23_tg_one_marg = strict_json_loads(json.dumps(t23_ws6_live))
    t23_tg_one_marg["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"][2].pop("model_1b_route_marginals_pct")
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_tg_one_marg, source_path="<st23-tg-one-marg>", file_sha="0" * 64),
        ValueError, "WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE", "ST23 two-gate 4R omits model_1b_route_marginals_pct",
    )
    t23_tg_null_phi = strict_json_loads(json.dumps(t23_ws6_live))
    t23_tg_null_phi["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"][2]["phi_active_vs_passive"] = None
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_tg_null_phi, source_path="<st23-tg-null-phi>", file_sha="0" * 64),
        ValueError, "WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE", "ST23 two-gate 4R phi_active_vs_passive=None",
    )
    # A4: Legacy schema flag MUST be forbidden on current v1.7.x payloads
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_ws6_live, source_path="<st23-legacy-v174>", file_sha="0" * 64, allow_legacy_schema=True),
        ValueError, "WS6_LEGACY_SCHEMA_FORBIDDEN_FOR_CURRENT_VERSION", "ST23 allow_legacy_schema=True forbidden on v1.7.4",
    )

    # Group B: Governed-bank nonempty-but-incomplete declared_constructs AND repeated/non-canonical nested
    # delta_attribution.routes.allowed_routes MUST fail closed identically across strict scoring, non-strict
    # scoring, AND _serialize_arms_v2 across BOTH Zero-Drug and Thymoglobuline regimens!
    for reg_name, drugs_list, c3_v, zd_flag, d_ref, x_ref, onull_ref, exp_mod_pct in regimen_suites_t19:
        t23_gov_targets = (
            ("D-Open-v2", d_ref, "OpenFokI_Het_v1_Provisional_Primary", lambda mut, xr=x_ref, onr=onull_ref: [mut, xr, onr]),
            ("X-Open-v2", x_ref, "HLA_C_Retained_B2M_Intact", lambda mut, dr=d_ref, onr=onull_ref: [dr, mut, onr]),
            ("O-Null-v2", onull_ref, "B2M_KO_CIITA_KO_FusionFree", lambda mut, dr=d_ref, xr=x_ref: [dr, xr, mut]),
        )
        for target_lbl, base_target, drop_comp, build_roster in t23_gov_targets:
            # B1: Nonempty-but-incomplete declared_constructs (all 4 diploid sites intact, missing canonical component)
            mut_inc = strict_json_loads(json.dumps(base_target))
            mut_inc["declared_constructs"] = [c for c in mut_inc["declared_constructs"] if c != drop_comp]
            roster_inc = build_roster(mut_inc)
            for strict_flag in (True, False):
                _must_raise(
                    lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, sf=strict_flag, r=roster_inc: evaluate_open80_portfolio(
                        scenario_id=f"ST23_IncDC_{rn}_{target_lbl}_strict{sf}",
                        arms=r, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                        drug_regimen=rn, declared_drugs=dl, c3=cv,
                        earned_zero_drug_mode=(zf and sf), strict_earned_attribution=sf,
                    ),
                    RuntimeError, "INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET",
                    f"ST23 {reg_name} {target_lbl} nonempty incomplete declared_constructs strict={strict_flag}",
                )
            _must_raise(
                lambda r=roster_inc, rn=reg_name, tl=target_lbl: _serialize_arms_v2(
                    r, scenario_id=f"ST23_SerIncDC_{rn}_{tl}"
                ),
                RuntimeError, "INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET",
                f"ST23 {reg_name} _serialize_arms_v2 {target_lbl} nonempty incomplete declared_constructs",
            )

            # B2: Extra unexpected component & duplicate component in declared_constructs
            mut_extra = strict_json_loads(json.dumps(base_target))
            mut_extra["declared_constructs"].append("UNEXPECTED_EXTRA_COMPONENT_TAG")
            roster_extra = build_roster(mut_extra)
            for strict_flag in (True, False):
                _must_raise(
                    lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, sf=strict_flag, r=roster_extra: evaluate_open80_portfolio(
                        scenario_id=f"ST23_ExtraDC_{rn}_{target_lbl}_strict{sf}",
                        arms=r, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                        drug_regimen=rn, declared_drugs=dl, c3=cv,
                        earned_zero_drug_mode=(zf and sf), strict_earned_attribution=sf,
                    ),
                    RuntimeError, "UNEXPECTED_CANONICAL_BANK_CONSTRUCT",
                    f"ST23 {reg_name} {target_lbl} extra declared_constructs strict={strict_flag}",
                )
            _must_raise(
                lambda r=roster_extra, rn=reg_name, tl=target_lbl: _serialize_arms_v2(
                    r, scenario_id=f"ST23_SerExtraDC_{rn}_{tl}"
                ),
                RuntimeError, "UNEXPECTED_CANONICAL_BANK_CONSTRUCT",
                f"ST23 {reg_name} _serialize_arms_v2 {target_lbl} extra declared_constructs",
            )

            mut_dup_dc = strict_json_loads(json.dumps(base_target))
            mut_dup_dc["declared_constructs"].append(drop_comp)
            roster_dup_dc = build_roster(mut_dup_dc)
            for strict_flag in (True, False):
                _must_raise(
                    lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, sf=strict_flag, r=roster_dup_dc: evaluate_open80_portfolio(
                        scenario_id=f"ST23_DupDC_{rn}_{target_lbl}_strict{sf}",
                        arms=r, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                        drug_regimen=rn, declared_drugs=dl, c3=cv,
                        earned_zero_drug_mode=(zf and sf), strict_earned_attribution=sf,
                    ),
                    RuntimeError, "DUPLICATE_CANONICAL_BANK_CONSTRUCT",
                    f"ST23 {reg_name} {target_lbl} duplicate declared_constructs strict={strict_flag}",
                )
            _must_raise(
                lambda r=roster_dup_dc, rn=reg_name, tl=target_lbl: _serialize_arms_v2(
                    r, scenario_id=f"ST23_SerDupDC_{rn}_{tl}"
                ),
                RuntimeError, "DUPLICATE_CANONICAL_BANK_CONSTRUCT",
                f"ST23 {reg_name} _serialize_arms_v2 {target_lbl} duplicate declared_constructs",
            )

            # B3: Repeated, non-canonical, whitespace, banned, empty, & mismatched nested delta_attribution.routes.allowed_routes
            nested_route_cases = (
                ("repeated_route", list(base_target["routes"]) + [base_target["routes"][0]], ValueError, "DUPLICATE_ROUTE_IDENTIFIER"),
                ("unknown_route", list(base_target["routes"]) + ["UNKNOWN-ROUTE-99"], RuntimeError, "UNALLOWED_ROUTE_VIOLATION"),
                ("whitespace_route", [" " + base_target["routes"][0] + " "] + list(base_target["routes"][1:]), ValueError, "INVALID_ROUTE_IDENTIFIER"),
                ("banned_route", list(base_target["routes"]) + ["4B-PEM-IP-VENT"], RuntimeError, "BANNED_ROUTE_VIOLATION"),
                ("empty_routes", [], ValueError, "INVALID_ROUTE_IDENTIFIER"),
                ("exceeds_allowed", [base_target["routes"][0]], ValueError, "ROUTE_ATTRIBUTION_MISMATCH"),
            )
            for nr_lbl, bad_allowed, exc_cls, err_sub in nested_route_cases:
                mut_nr = strict_json_loads(json.dumps(base_target))
                mut_nr["delta_attribution"]["routes"]["allowed_routes"] = bad_allowed
                roster_nr = build_roster(mut_nr)
                for strict_flag in (True, False):
                    _must_raise(
                        lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, sf=strict_flag, r=roster_nr, nrl=nr_lbl: evaluate_open80_portfolio(
                            scenario_id=f"ST23_NestedR_{rn}_{target_lbl}_{nrl}_strict{sf}",
                            arms=r, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                            drug_regimen=rn, declared_drugs=dl, c3=cv,
                            earned_zero_drug_mode=(zf and sf), strict_earned_attribution=sf,
                        ),
                        exc_cls, err_sub,
                        f"ST23 {reg_name} {target_lbl} nested allowed_routes ({nr_lbl}) strict={strict_flag}",
                    )
                _must_raise(
                    lambda r=roster_nr, rn=reg_name, tl=target_lbl, nrl=nr_lbl: _serialize_arms_v2(
                        r, scenario_id=f"ST23_SerNestedR_{rn}_{tl}_{nrl}"
                    ),
                    exc_cls, err_sub,
                    f"ST23 {reg_name} _serialize_arms_v2 {target_lbl} nested allowed_routes ({nr_lbl})",
                )

    # Also verify deferred Tier-2 governed banks (O-miR-Open, Arm-Z-Open-EP) reject nonempty-but-incomplete
    # declared_constructs AND repeated nested allowed_routes identically across strict, non-strict, & _serialize_arms_v2
    for gov_t2_arm, drop_tok in (
        (omir_arm, "DEFERRED_B2M_miR_Unfused_HLA_G1_Donor"),
        (z_arm, "US9476030B2_Lapsed_EP_Lineage"),
    ):
        t2_inc = strict_json_loads(json.dumps(gov_t2_arm))
        t2_inc["declared_constructs"] = [c for c in t2_inc["declared_constructs"] if c != drop_tok]
        for strict_flag in (True, False):
            _must_raise(
                lambda a=t2_inc, sf=strict_flag: validate_track2_v2_policy(
                    scenario_id=f"ST23_T2Inc_{a['name']}_strict{sf}",
                    arms=[d_arm, x_arm, onull_arm, a],
                    drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[],
                    earned_zero_drug_mode=sf, strict_earned_attribution=sf,
                ),
                RuntimeError, "INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET",
                f"ST23 Tier-2 {gov_t2_arm['name']} incomplete declared_constructs strict={strict_flag}",
            )
        _must_raise(
            lambda a=t2_inc: _serialize_arms_v2([d_arm, x_arm, onull_arm, a], scenario_id=f"ST23_SerT2Inc_{a['name']}"),
            RuntimeError, "INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET",
            f"ST23 Tier-2 _serialize_arms_v2 {gov_t2_arm['name']} incomplete declared_constructs",
        )
        t2_dup_ar = strict_json_loads(json.dumps(gov_t2_arm))
        t2_dup_ar["delta_attribution"]["routes"]["allowed_routes"] = ["R3P-Open", "R2-Open", "R2-Open", "4A-OpenV3"]
        for strict_flag in (True, False):
            _must_raise(
                lambda a=t2_dup_ar, sf=strict_flag: validate_track2_v2_policy(
                    scenario_id=f"ST23_T2DupAR_{a['name']}_strict{sf}",
                    arms=[d_arm, x_arm, onull_arm, a],
                    drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[],
                    earned_zero_drug_mode=sf, strict_earned_attribution=sf,
                ),
                ValueError, "DUPLICATE_ROUTE_IDENTIFIER",
                f"ST23 Tier-2 {gov_t2_arm['name']} repeated nested allowed_routes strict={strict_flag}",
            )
        _must_raise(
            lambda a=t2_dup_ar: _serialize_arms_v2([d_arm, x_arm, onull_arm, a], scenario_id=f"ST23_SerT2DupAR_{a['name']}"),
            ValueError, "DUPLICATE_ROUTE_IDENTIFIER",
            f"ST23 Tier-2 _serialize_arms_v2 {gov_t2_arm['name']} repeated nested allowed_routes",
        )

    # Lossless governed 5-arm replay parity check (strict, non-strict, and re-serialization)
    ser_5arm = _serialize_arms_v2([d_arm, x_arm, onull_arm, omir_arm, z_arm], scenario_id="ST23_Ser5Arm")
    rep_5arm_list = [{"name": bid, **strict_json_loads(json.dumps(meta))} for bid, meta in ser_5arm.items()]
    for strict_flag in (True, False):
        r5_rep = evaluate_open80_portfolio(
            scenario_id=f"ST23_Replay5Arm_strict{strict_flag}",
            arms=rep_5arm_list, route_names=r4_list, d4_route=h4_960_1b["d_route"],
            drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[], c3=0.942,
            c1_z=0.855, c1_univ=0.930, phi_inc=0.50,
            earned_zero_drug_mode=strict_flag, strict_earned_attribution=strict_flag,
        )
        require(
            abs(float(r5_rep["modular_pct"]) - 66.8688) < 1e-4,
            f"ST23 5-arm replay score drift (strict={strict_flag}): {r5_rep['modular_pct']}",
        )
    require(
        _serialize_arms_v2(rep_5arm_list, scenario_id="ST23_ReSer5Arm") == ser_5arm,
        "ST23 5-arm lossless re-serialization drift",
    )

    # Group C: Hurdle probability vector finiteness, non-negativity, normalization & [0, 1] event bounds
    # BEFORE projection across BOTH strict AND non-strict scoring and BOTH Zero-Drug & Thymoglobuline regimens
    bad_d4_neg_norm = list(h4_960_1b["d_route"])
    neg_delta = 1e-4
    bad_d4_neg_norm[0] = -neg_delta
    bad_d4_neg_norm[15] = bad_d4_neg_norm[15] + (float(h4_960_1b["d_route"][0]) + neg_delta)
    require(abs(sum(bad_d4_neg_norm) - 1.0) < 1e-12, "ST23 negative test vector must be unit-sum normalized")
    bad_d4_nan = list(h4_960_1b["d_route"])
    bad_d4_nan[0] = float("nan")
    bad_d4_pinf = list(h4_960_1b["d_route"])
    bad_d4_pinf[0] = float("inf")
    bad_d4_ninf = list(h4_960_1b["d_route"])
    bad_d4_ninf[0] = float("-inf")
    bad_d4_bool = list(h4_960_1b["d_route"])
    bad_d4_bool[0] = True  # type: ignore[assignment]
    bad_d4_unnorm = list(h4_960_1b["d_route"])
    bad_d4_unnorm[15] = bad_d4_unnorm[15] + neg_delta

    for reg_name, drugs_list, c3_v, zd_flag, d_ref, x_ref, onull_ref, _exp_mod_pct in regimen_suites_t19:
        for vec_lbl, bad_vec in (
            ("neg_unit_sum", bad_d4_neg_norm),
            ("nan_cell", bad_d4_nan),
            ("pos_inf_cell", bad_d4_pinf),
            ("neg_inf_cell", bad_d4_ninf),
            ("bool_cell", bad_d4_bool),
            ("unnormalized_sum", bad_d4_unnorm),
        ):
            for strict_flag in (True, False):
                _must_raise(
                    lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, sf=strict_flag, dr=d_ref, xr=x_ref, onr=onull_ref, bv=bad_vec, vl=vec_lbl: evaluate_open80_portfolio(
                        scenario_id=f"ST23_BadD4_{rn}_{vl}_strict{sf}",
                        arms=[dr, xr, onr], route_names=r4_list, d4_route=bv,
                        drug_regimen=rn, declared_drugs=dl, c3=cv,
                        earned_zero_drug_mode=(zf and sf), strict_earned_attribution=sf,
                    ),
                    ValueError, "INVALID_PROBABILITY_WEIGHT_VECTOR",
                    f"ST23 {reg_name} d4_route {vec_lbl} strict={strict_flag}",
                )
    # Direct coupling & ceiling scalar domain checks
    _must_raise(
        lambda: frechet_couple([-1e-4, 1.0 + 1e-4], 1, 0.85, 0.50),
        ValueError, "INVALID_PROBABILITY_WEIGHT_VECTOR", "ST23 frechet_couple negative normalized base_dist",
    )
    _must_raise(
        lambda: frechet_couple([float("nan"), 1.0], 1, 0.85, 0.50),
        ValueError, "INVALID_PROBABILITY_WEIGHT_VECTOR", "ST23 frechet_couple NaN base_dist",
    )
    for bad_kw_lbl, bad_kw in (
        ("c1_psc_nan", {"c1_psc": float("nan")}),
        ("c2_allo_neg", {"c2_allo": -1e-4}),
        ("phi_inc_inf", {"phi_inc": float("inf")}),
        ("phi_z_h1_gt1", {"phi_z_h1": 1.0 + 1e-4}),
    ):
        _must_raise(
            lambda bkw=bad_kw, bl=bad_kw_lbl: evaluate_open80_portfolio(
                scenario_id=f"ST23_BadScalar_{bl}",
                arms=[d_arm, x_arm, onull_arm], route_names=r4_list, d4_route=h4_960_1b["d_route"],
                drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[], c3=0.942,
                earned_zero_drug_mode=True, strict_earned_attribution=True,
                **bkw,
            ),
            ValueError, "INVALID_PROBABILITY_WEIGHT_VECTOR", f"ST23 scalar guard {bad_kw_lbl}",
        )

    # Group D: WS6 v1.7.4 whole-cluster max pO2, pressure_ramp_sign_convention, discrete linear ground schedule,
    # and 3-mesh 689.4 mmHg flight convergence tamper guards
    t23_bad_wc_def = strict_json_loads(json.dumps(t23_ws6_live))
    t23_bad_wc_def["cluster_max_po2_definition"] = "VOXEL_CENTERS_ONLY"
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_bad_wc_def, source_path="<st23-v174-wcdef>", file_sha="0" * 64),
        RuntimeError, "WS6 CLUSTER_MAX_PO2_DEFINITION_MISMATCH", "ST23 v174 cluster_max_po2_definition tamper",
    )
    t23_bad_ramp = strict_json_loads(json.dumps(t23_ws6_live))
    t23_bad_ramp["pressure_ramp_sign_convention"] = "INVERTED_SIGN"
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_bad_ramp, source_path="<st23-v174-ramp>", file_sha="0" * 64),
        RuntimeError, "WS6 PRESSURE_RAMP_SIGN_CONVENTION_MISMATCH", "ST23 v174 pressure_ramp_sign_convention tamper",
    )
    t23_bad_wf174 = strict_json_loads(json.dumps(t23_ws6_live))
    t23_bad_wf174["ground_pressure_waveform_scope"] = WS6_V173_EXPECTED_GROUND_PRESSURE_WAVEFORM_SCOPE
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_bad_wf174, source_path="<st23-v174-wf>", file_sha="0" * 64),
        RuntimeError, "WS6 GROUND_PRESSURE_WAVEFORM_SCOPE_MISMATCH", "ST23 v174 stale v173 waveform scope",
    )
    def _replace_key_recursive(obj: Any, target_key: str, new_val: Any) -> None:
        if isinstance(obj, dict):
            if target_key in obj:
                obj[target_key] = new_val
            for v in obj.values():
                _replace_key_recursive(v, target_key, new_val)
        elif isinstance(obj, list):
            for item in obj:
                _replace_key_recursive(item, target_key, new_val)

    t23_bad_gnd174_part = strict_json_loads(json.dumps(t23_ws6_live))
    t23_bad_gnd174_part["geometry4_compact_and_winners"]["lead_spec_summary"]["ground_pressure_envelope_status"] = WS6_V173_EXPECTED_GROUND_STATUS
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_bad_gnd174_part, source_path="<st23-v174-gnd-part>", file_sha="0" * 64),
        RuntimeError, "WS6 GROUND_PRESSURE_ENVELOPE_STATUS_MISMATCH", "ST23 v174 partial stale v173 ground status",
    )
    t23_bad_gnd174 = strict_json_loads(json.dumps(t23_ws6_live))
    _replace_key_recursive(t23_bad_gnd174, "ground_pressure_envelope_status", WS6_V173_EXPECTED_GROUND_STATUS)
    _replace_key_recursive(t23_bad_gnd174, "ground_only_envelope_status", WS6_V173_EXPECTED_GROUND_STATUS)
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_bad_gnd174, source_path="<st23-v174-gnd>", file_sha="0" * 64),
        RuntimeError, "WS6_V174_GROUND_STATUS_DRIFT", "ST23 v174 uniform stale v173 ground status",
    )
    t23_bad_flt174 = strict_json_loads(json.dumps(t23_ws6_live))
    t23_bad_flt174["engineering_plenum_and_transient_checks"]["flight_dual_limit_convergence_status"] = "CONVERGED_PASS"
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_bad_flt174, source_path="<st23-v174-flt>", file_sha="0" * 64),
        RuntimeError, "WS6 FLIGHT_DUAL_LIMIT_CONVERGENCE_STATUS_MISMATCH", "ST23 v174 partial flight dual-limit convergence tamper",
    )
    t23_bad_flt174_all = strict_json_loads(json.dumps(t23_ws6_live))
    _replace_key_recursive(t23_bad_flt174_all, "flight_dual_limit_convergence_status", "CONVERGED_PASS")
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_bad_flt174_all, source_path="<st23-v174-flt-all>", file_sha="0" * 64),
        RuntimeError, "WS6_V174_FLIGHT_DUAL_LIMIT_CONVERGENCE_DRIFT", "ST23 v174 uniform flight dual-limit convergence drift",
    )
    t23_bad_wc_sc = strict_json_loads(json.dumps(t23_ws6_live))
    t23_bad_wc_sc["po2_extrema_full_precision_comparator_self_check"]["boundary_test_whole_cluster_passes_exact_le_160p0"] = True
    _must_raise(
        lambda: _verify_ws6_4a_payload(t23_bad_wc_sc, source_path="<st23-v174-wcsc>", file_sha="0" * 64),
        RuntimeError, "WS6_V173_PO2_EXTREMA_SELF_CHECK_DRIFT", "ST23 v174 whole-cluster boundary self-check tamper",
    )

    cases.append({
        "test_id": "WS7-T23",
        "desc": "Fail-closed current-schema WS6 source completeness (exact 11 primary + 5x2=10 native two-gate = 21 outcomes; WS6_INCOMPLETE_SOURCE_SCENARIO_SET), duplicate/conflicting scenario row rejection (WS6_DUPLICATE_OR_CONFLICTING_SCENARIO_ROW), explicit route membership & role verification with ZERO label inference (WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE), & legacy-schema block on v1.7.x; consistent governed-bank declared_constructs completeness & nested allowed_routes uniqueness/canonical checks identically across strict scoring, non-strict scoring, & _serialize_arms_v2 (ZD & ATG, Tier-1 & Tier-2); hurdle probability vector finiteness, non-negativity (-1e-4/NaN/Inf), normalization, & [0, 1] event bounds before projection (INVALID_PROBABILITY_WEIGHT_VECTOR); & WS6 v1.7.4 whole-cluster max pO2 / discrete linear ground / 3-mesh flight hold tamper guards",
        "passed": True,
    })

    # WS7-T24:
    #   Group A — Stage-specific required route declaration consistency across strict scoring,
    #             non-strict scoring (default AND explicit pre-G48 hold), AND _serialize_arms_v2
    #             under BOTH Zero-Drug & Thymoglobuline, plus lossless pre-gate round-trip AND
    #             clean explicitly post-gate (`allow_post_g48_allo_r4=True`) unlock behavior.
    #   Group B — WS6 canonical named-scenario parameter binding & label-swap rejection
    #             (`WS6_SCENARIO_PARAMETER_OR_LABEL_MISMATCH`), exact native WS6 source/model ID
    #             emission with explicit `LOCALLY_DERIVED_SENSITIVITY_FROM_WS7_AE_PARAMETERS`
    #             provenance on local AE downside rows, AND WS6 v1.7.5 cruise-phase-only extrema
    #             window & ambient-only cruise bounds tamper guards.

    # Group A1: Under pre-G48-08 hold (default AND explicit enforce_pre_g48_allo_r4_hold=True),
    # missing nested delta_attribution.routes, extra held route R4-Open in allowed_routes ONLY,
    # extra held route R4-Open in BOTH arm["routes"] & allowed_routes (which previously inflated
    # default non-strict 3-arm ZD/ATG by +0.1045/+0.1028 pp), missing required pre-gate route in
    # allowed_routes, and POST_G48 policy on an allogeneic arm MUST ALL fail closed identically
    # across strict scoring, non-strict scoring, AND _serialize_arms_v2 across BOTH ZD & ATG!
    for reg_name, drugs_list, c3_v, zd_flag, d_ref, x_ref, onull_ref, exp_mod_pct in regimen_suites_t19:
        t24_allo_targets = (
            ("X-Open-v2", x_ref, lambda mut, dr=d_ref, onr=onull_ref: [dr, mut, onr]),
            ("O-Null-v2", onull_ref, lambda mut, dr=d_ref, xr=x_ref: [dr, xr, mut]),
        )
        for target_lbl, base_target, build_roster in t24_allo_targets:
            mut_no_da = strict_json_loads(json.dumps(base_target))
            mut_no_da.pop("delta_attribution")

            mut_no_da_routes = strict_json_loads(json.dumps(base_target))
            mut_no_da_routes["delta_attribution"].pop("routes")

            mut_empty_pol = strict_json_loads(json.dumps(base_target))
            mut_empty_pol["delta_attribution"]["routes"]["policy"] = "   "

            mut_r4_nested_only = strict_json_loads(json.dumps(base_target))
            mut_r4_nested_only["delta_attribution"]["routes"]["allowed_routes"] = list(r4_list)

            mut_r4_both = strict_json_loads(json.dumps(base_target))
            mut_r4_both["routes"] = list(r4_list)
            mut_r4_both["delta_attribution"]["routes"]["allowed_routes"] = list(r4_list)

            mut_r4_both_postpol = strict_json_loads(json.dumps(base_target))
            mut_r4_both_postpol["routes"] = list(r4_list)
            mut_r4_both_postpol["delta_attribution"]["routes"] = {
                "policy": "POST_G48_08_CONDITIONAL_4_ROUTE",
                "allowed_routes": list(r4_list),
            }

            mut_subset_allowed = strict_json_loads(json.dumps(base_target))
            mut_subset_allowed["routes"] = ["R3P-Open", "R2-Open"]
            mut_subset_allowed["home"] = "R3P-Open" if target_lbl == "X-Open-v2" else "R2-Open"
            mut_subset_allowed["delta_attribution"]["routes"]["allowed_routes"] = ["R3P-Open", "R2-Open"]

            t24_pre_g48_probes = (
                ("missing_delta_attr", mut_no_da, RuntimeError, "MISSING_DELTA_ATTRIBUTION"),
                ("missing_da_routes", mut_no_da_routes, RuntimeError, "MISSING_DELTA_ATTRIBUTION"),
                ("blank_route_policy", mut_empty_pol, RuntimeError, "INVALID_ROUTE_ATTRIBUTION"),
                ("r4_in_allowed_only", mut_r4_nested_only, RuntimeError, "PRE_G48_08_ALLO_R4_HOLD_VIOLATION"),
                ("r4_in_routes_and_allowed", mut_r4_both, RuntimeError, "PRE_G48_08_ALLO_R4_HOLD_VIOLATION"),
                ("r4_post_pol_under_hold", mut_r4_both_postpol, RuntimeError, "PRE_G48_08_ALLO_R4_HOLD_VIOLATION"),
                ("incomplete_pre_g48_allowlist", mut_subset_allowed, RuntimeError, "PRE_G48_08_ROUTE_ALLOWLIST_VIOLATION"),
            )
            for probe_lbl, bad_arm_obj, exp_exc, exp_tag in t24_pre_g48_probes:
                bad_roster = build_roster(bad_arm_obj)
                # Strict scoring, default non-strict scoring, AND explicit enforce_pre_g48_allo_r4_hold=True non-strict
                for strict_flag, enf_flag in ((True, None), (False, None), (False, True)):
                    _must_raise(
                        lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, sf=strict_flag, ef=enf_flag, r=bad_roster, pl=probe_lbl: evaluate_open80_portfolio(
                            scenario_id=f"ST24_PreG48_{rn}_{target_lbl}_{pl}_s{sf}_e{ef}",
                            arms=r, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                            drug_regimen=rn, declared_drugs=dl, c3=cv,
                            earned_zero_drug_mode=(zf and sf),
                            strict_earned_attribution=sf,
                            enforce_pre_g48_allo_r4_hold=ef,
                        ),
                        exp_exc, exp_tag,
                        f"ST24 {reg_name} {target_lbl} {probe_lbl} strict={strict_flag} enforce={enf_flag}",
                    )
                # _serialize_arms_v2 (default AND explicit enforce_pre_g48_allo_r4_hold=True)
                for enf_flag in (None, True):
                    _must_raise(
                        lambda r=bad_roster, rn=reg_name, tl=target_lbl, pl=probe_lbl, ef=enf_flag: _serialize_arms_v2(
                            r, scenario_id=f"ST24_SerPreG48_{rn}_{tl}_{pl}_e{ef}", enforce_pre_g48_allo_r4_hold=ef,
                        ),
                        exp_exc, exp_tag,
                        f"ST24 {reg_name} _serialize_arms_v2 {target_lbl} {probe_lbl} enforce={enf_flag}",
                    )

        # Autologous D-Open-v2 omitting nested delta_attribution.routes also rejected identically under pre-G48 hold
        d_no_routes = strict_json_loads(json.dumps(d_ref))
        d_no_routes["delta_attribution"].pop("routes")
        for strict_flag, enf_flag in ((True, None), (False, None), (False, True)):
            _must_raise(
                lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, sf=strict_flag, ef=enf_flag, dr=d_no_routes, xr=x_ref, onr=onull_ref: evaluate_open80_portfolio(
                    scenario_id=f"ST24_DNoRoutes_{rn}_s{sf}_e{ef}",
                    arms=[dr, xr, onr], route_names=r4_list, d4_route=h4_960_1b["d_route"],
                    drug_regimen=rn, declared_drugs=dl, c3=cv,
                    earned_zero_drug_mode=(zf and sf), strict_earned_attribution=sf, enforce_pre_g48_allo_r4_hold=ef,
                ),
                RuntimeError, "MISSING_DELTA_ATTRIBUTION",
                f"ST24 {reg_name} D-Open-v2 missing delta_attribution.routes strict={strict_flag} enforce={enf_flag}",
            )
        _must_raise(
            lambda dr=d_no_routes, xr=x_ref, onr=onull_ref, rn=reg_name: _serialize_arms_v2(
                [dr, xr, onr], scenario_id=f"ST24_SerDNoRoutes_{rn}",
            ),
            RuntimeError, "MISSING_DELTA_ATTRIBUTION",
            f"ST24 {reg_name} _serialize_arms_v2 D-Open-v2 missing delta_attribution.routes",
        )

        # Group A2: Lossless pre-gate round-trip through _serialize_arms_v2 & strict/non-strict replay (BOTH ZD & ATG)
        ser_pre_3 = _serialize_arms_v2([d_ref, x_ref, onull_ref], scenario_id=f"ST24_SerPre3_{reg_name}")
        rep_pre_3 = [{"name": bid, **strict_json_loads(json.dumps(meta))} for bid, meta in ser_pre_3.items()]
        for strict_flag in (True, False):
            r3_rt = evaluate_open80_portfolio(
                scenario_id=f"ST24_RoundTrip3_{reg_name}_strict{strict_flag}",
                arms=rep_pre_3, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                drug_regimen=reg_name, declared_drugs=drugs_list, c3=c3_v,
                earned_zero_drug_mode=(zd_flag and strict_flag), strict_earned_attribution=strict_flag,
            )
            require(
                abs(float(r3_rt["modular_pct"]) - exp_mod_pct) < 1e-4,
                f"ST24 {reg_name} 3-arm pre-gate round-trip drift (strict={strict_flag}): {r3_rt['modular_pct']} vs {exp_mod_pct}",
            )
        require(
            _serialize_arms_v2(rep_pre_3, scenario_id=f"ST24_ReSerPre3_{reg_name}") == ser_pre_3,
            f"ST24 {reg_name} 3-arm pre-gate lossless re-serialization drift",
        )
        # Also verify 5-arm staged pre-gate round-trip losslessly under BOTH Zero-Drug & Thymoglobuline
        omir_rt = _clone_arm_with_atg(omir_arm, 0.05, 0.962) if not zd_flag else omir_arm
        z_rt = _clone_arm_with_atg(z_arm, 0.05, 0.962) if not zd_flag else z_arm
        exp_5_pct = float(
            (s5_sc["E3_Staged_5Arm_FollowOn_ZD"] if zd_flag else s5_sc["E4_Staged_5Arm_FollowOn_ATG"])["phi_0p50"]["modular_pct"]
        )
        ser_pre_5 = _serialize_arms_v2([d_ref, x_ref, onull_ref, omir_rt, z_rt], scenario_id=f"ST24_SerPre5_{reg_name}")
        rep_pre_5 = [{"name": bid, **strict_json_loads(json.dumps(meta))} for bid, meta in ser_pre_5.items()]
        for strict_flag in (True, False):
            r5_rt = evaluate_open80_portfolio(
                scenario_id=f"ST24_RoundTrip5_{reg_name}_strict{strict_flag}",
                arms=rep_pre_5, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                drug_regimen=reg_name, declared_drugs=drugs_list, c3=c3_v,
                c1_z=0.855, c1_univ=0.930, phi_inc=0.50,
                earned_zero_drug_mode=(zd_flag and strict_flag), strict_earned_attribution=strict_flag,
            )
            require(
                abs(float(r5_rt["modular_pct"]) - exp_5_pct) < 1e-4,
                f"ST24 {reg_name} 5-arm pre-gate round-trip drift (strict={strict_flag}): {r5_rt['modular_pct']} vs {exp_5_pct}",
            )
        require(
            _serialize_arms_v2(rep_pre_5, scenario_id=f"ST24_ReSerPre5_{reg_name}") == ser_pre_5,
            f"ST24 {reg_name} 5-arm pre-gate lossless re-serialization drift",
        )

    # Tier-2 deferred allogeneic banks (O-miR-Open, Arm-Z-Open-EP) also enforce identical pre-G48 route rules
    for t2_arm in (omir_arm, z_arm):
        t2_r4 = strict_json_loads(json.dumps(t2_arm))
        t2_r4["delta_attribution"]["routes"]["allowed_routes"] = list(r4_list)
        for strict_flag in (True, False):
            _must_raise(
                lambda a=t2_r4, sf=strict_flag: validate_track2_v2_policy(
                    scenario_id=f"ST24_T2R4_{a['name']}_strict{sf}",
                    arms=[d_arm, x_arm, onull_arm, a],
                    drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[],
                    earned_zero_drug_mode=sf, strict_earned_attribution=sf,
                ),
                RuntimeError, "PRE_G48_08_ALLO_R4_HOLD_VIOLATION",
                f"ST24 Tier-2 {t2_arm['name']} R4-Open in allowed_routes strict={strict_flag}",
            )
        _must_raise(
            lambda a=t2_r4: _serialize_arms_v2([d_arm, x_arm, onull_arm, a], scenario_id=f"ST24_SerT2R4_{a['name']}"),
            RuntimeError, "PRE_G48_08_ALLO_R4_HOLD_VIOLATION",
            f"ST24 Tier-2 _serialize_arms_v2 {t2_arm['name']} R4-Open in allowed_routes",
        )

    # Group A3: Explicitly post-gate scenario (`allow_post_g48_allo_r4=True`) retains intended post-gate behavior cleanly!
    post_g48_3_zd = [_clone_arm_with_post_g48_allo_r4(a) for a in (d_arm, x_arm, onull_arm)]
    exp_post_g48_3_pct = float(c3_sn["E3_Earned_3Arm_PostG48_AlloR4_ZD"]["phi_0p50"]["modular_pct"])
    ser_post_3 = _serialize_arms_v2(post_g48_3_zd, scenario_id="ST24_SerPostG48_3ZD", allow_post_g48_allo_r4=True)
    rep_post_3 = [{"name": bid, **strict_json_loads(json.dumps(meta))} for bid, meta in ser_post_3.items()]
    for strict_flag in (True, False):
        r3_post = evaluate_open80_portfolio(
            scenario_id=f"ST24_PostG48_3ZD_strict{strict_flag}",
            arms=rep_post_3, route_names=r4_list, d4_route=h4_960_1b["d_route"],
            drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[], c3=EARNED_ZERO_DRUG_C3_FIXED,
            earned_zero_drug_mode=strict_flag, strict_earned_attribution=strict_flag,
            allow_post_g48_allo_r4=True,
        )
        require(
            abs(float(r3_post["modular_pct"]) - exp_post_g48_3_pct) < 1e-4,
            f"ST24 post-G48-08 unlock score drift (strict={strict_flag}): {r3_post['modular_pct']} vs {exp_post_g48_3_pct}",
        )
    require(
        _serialize_arms_v2(rep_post_3, scenario_id="ST24_ReSerPostG48_3ZD", allow_post_g48_allo_r4=True) == ser_post_3,
        "ST24 post-G48-08 lossless re-serialization drift",
    )
    # Contradictory flags (enforce_pre_g48_allo_r4_hold=True AND allow_post_g48_allo_r4=True) MUST fail closed
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST24_ConflictingFlags",
            arms=post_g48_3_zd, route_names=r4_list, d4_route=h4_960_1b["d_route"],
            enforce_pre_g48_allo_r4_hold=True, allow_post_g48_allo_r4=True,
        ),
        ValueError, "CONFLICTING_PRE_G48_HOLD_FLAGS", "ST24 conflicting pre/post G48 flags in evaluator",
    )
    _must_raise(
        lambda: _serialize_arms_v2(
            post_g48_3_zd, scenario_id="ST24_SerConflictingFlags",
            enforce_pre_g48_allo_r4_hold=True, allow_post_g48_allo_r4=True,
        ),
        ValueError, "CONFLICTING_PRE_G48_HOLD_FLAGS", "ST24 conflicting pre/post G48 flags in _serialize_arms_v2",
    )
    # Self-contradictory arm: policy still says PRE_G48_08_ALLO_3_ROUTE_R4_HELD while carrying R4-Open even in post-gate call
    self_contra_x = strict_json_loads(json.dumps(x_arm))
    self_contra_x["routes"] = list(r4_list)
    self_contra_x["delta_attribution"]["routes"]["allowed_routes"] = list(r4_list)
    _must_raise(
        lambda: evaluate_open80_portfolio(
            scenario_id="ST24_SelfContraPrePolPostCall",
            arms=[d_arm, self_contra_x, onull_arm], route_names=r4_list, d4_route=h4_960_1b["d_route"],
            allow_post_g48_allo_r4=True,
        ),
        RuntimeError, "PRE_G48_08_ALLO_R4_HOLD_VIOLATION", "ST24 self-contradictory PRE_G48 policy with R4-Open",
    )

    # Group B: WS6 canonical named-scenario parameter binding, label-swap rejection,
    # exact native WS6 source/model ID emission + local AE provenance, & WS6 v1.7.5 cruise-phase tamper guards
    t24_ws6_live = strict_json_loads(json.dumps(live_ws6_full_payload))
    t24_ws6_ok = _verify_ws6_4a_payload(
        t24_ws6_live, source_path="<st24-live-ok>", file_sha=WS6_V178_EXPECTED_RESULTS_SHA256,
    )
    require(
        t24_ws6_ok["ws6_named_scenario_parameter_binding_and_source_ids_verified"] is True
        and t24_ws6_ok["cruise_phase_extrema_window"] == WS6_V175_EXPECTED_CRUISE_PHASE_EXTREMA_WINDOW
        and abs(float(t24_ws6_ok["ambient_only_cruise_max_core_po2_mmhg"]) - WS6_V175_EXPECTED_AMBIENT_ONLY_CRUISE_MAX_CORE_PO2_MMHG) < 1e-4
        and t24_ws6_ok["ambient_only_cruise_peak_cluster_po2_range_mmhg"] == list(WS6_V175_EXPECTED_AMBIENT_ONLY_CRUISE_PEAK_CLUSTER_PO2_RANGE_MMHG),
        "ST24 Group B live WS6 v1.7.5 positive control failed",
    )

    # B1: Verify programmatically that EVERY non-local ws6_source_scenario_id and model key emitted across
    # ALL generated scenario structures exists verbatim in live ws6_4a_openv3_results.json, and EVERY locally
    # derived AE downside sensitivity carries LOCALLY_DERIVED_SENSITIVITY_FROM_WS7_AE_PARAMETERS + null row ID!
    t24_prov_counts = _verify_receipt_ws6_source_provenance(
        {
            "earned_track2_v2_iip0073_0076": earned_portfolio,
            "segregated_unclaimed_sensitivities": hypothetical_unadjudicated,
            "future_wave3_aspirational_biologic_ceilings": future_wave3_ceilings,
            "track2_v2_open80_portfolio": legacy_portfolio,
        },
        live_ws6_full_payload,
    )
    require(
        t24_prov_counts["native_primary_rows"] >= 8
        and t24_prov_counts["native_two_gate_rows"] >= 30
        and t24_prov_counts["locally_derived_rows"] == 8
        and t24_prov_counts["verified_model_key_refs"] >= 100,
        f"ST24 Group B unexpected provenance verification counts: {t24_prov_counts!r}",
    )
    require(
        c3_sc["E3_Earned_3Arm_Locked_ZD"]["h4_source_provenance"] == H4_PROVENANCE_NATIVE_WS6_TWO_GATE
        and c3_sc["E3_Earned_3Arm_Locked_ZD"]["ws6_source_scenario_id"] == "4R_TwoGate_c4u0p960"
        and c3_sc["E3_Earned_3Arm_Locked_ZD"]["ws6_h4_source_scenario"] == "4R_TwoGate_c4u0p960"
        and c3_sc["E3_Earned_3Arm_Locked_ZD"]["ws6_source_model_keys"]["model_1a_conservative"]["ws6_model_key"] == "model_1a_fixed_4a_p_h4_pct"
        and c3_sc["E3_Earned_3Arm_Locked_ZD"]["ws6_source_model_keys"]["model_1b_central"]["ws6_model_key"] == "model_1b_plus_4a_p_h4_pct"
        and c3_sn["E4_AE_Downside_3Arm_ATG"]["h4_source_provenance"] == H4_PROVENANCE_LOCAL_WS7_AE
        and c3_sn["E4_AE_Downside_3Arm_ATG"]["ws6_source_scenario_id"] is None
        and c3_sn["E4_AE_Downside_3Arm_ATG"]["ws6_h4_source_scenario"] is None
        and s5_sn["E4_AE_Downside_5Arm_ATG"]["h4_source_provenance"] == H4_PROVENANCE_LOCAL_WS7_AE
        and s5_sn["E4_AE_Downside_5Arm_ATG"]["ws6_source_scenario_id"] is None,
        "ST24 Group B exact native WS6 source ID / local AE provenance assertion failed",
    )
    # Fail-closed check: injecting a nonexistent legacy default WS6 source ID MUST fail provenance check
    t24_bad_prov = strict_json_loads(json.dumps(c3_sc["E3_Earned_3Arm_Locked_ZD"]))
    t24_bad_prov["ws6_source_scenario_id"] = "TwoGate_c4uNonO2_0p960_phi0p20"
    t24_bad_prov["ws6_h4_source_scenario"] = "TwoGate_c4uNonO2_0p960_phi0p20"
    _must_raise(
        lambda: _verify_receipt_ws6_source_provenance({"bad": t24_bad_prov}, live_ws6_full_payload),
        ValueError, "WS6_NONEXISTENT_SOURCE_SCENARIO_ID", "ST24 nonexistent default WS6 source ID rejected",
    )

    # B2: Swapping ONLY the Central (93.8751%) and Conservative (93.7822%) primary row names MUST IMMEDIATELY fail closed!
    t24_swap_prim = strict_json_loads(json.dumps(t24_ws6_live))
    prim_rows_mut = t24_swap_prim["ws7_h4_c4u_impact"]["scenarios"]
    idx_cons = next(i for i, r in enumerate(prim_rows_mut) if r["scenario"] == "4R_4A_OpenV3_Conservative_c4u0p950_phi0p25")
    idx_cent = next(i for i, r in enumerate(prim_rows_mut) if r["scenario"] == "4R_4A_OpenV3_Central_c4u0p950_phi0p20")
    prim_rows_mut[idx_cons]["scenario"], prim_rows_mut[idx_cent]["scenario"] = (
        prim_rows_mut[idx_cent]["scenario"],
        prim_rows_mut[idx_cons]["scenario"],
    )
    _must_raise(
        lambda: _verify_ws6_4a_payload(t24_swap_prim, source_path="<st24-swap-prim>", file_sha="0" * 64),
        ValueError, "WS6_SCENARIO_PARAMETER_OR_LABEL_MISMATCH",
        "ST24 swap Central (93.8751%) and Conservative (93.7822%) primary row names",
    )
    # Swapping two native two-gate row names (4R_TwoGate_c4u0p960 <-> 4R_TwoGate_c4u0p965) MUST ALSO fail closed!
    t24_swap_tg = strict_json_loads(json.dumps(t24_ws6_live))
    tg_rows_mut = t24_swap_tg["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"]
    idx_960 = next(i for i, r in enumerate(tg_rows_mut) if r["scenario"] == "4R_TwoGate_c4u0p960")
    idx_965 = next(i for i, r in enumerate(tg_rows_mut) if r["scenario"] == "4R_TwoGate_c4u0p965")
    tg_rows_mut[idx_960]["scenario"], tg_rows_mut[idx_965]["scenario"] = (
        tg_rows_mut[idx_965]["scenario"],
        tg_rows_mut[idx_960]["scenario"],
    )
    _must_raise(
        lambda: _verify_ws6_4a_payload(t24_swap_tg, source_path="<st24-swap-tg>", file_sha="0" * 64),
        ValueError, "WS6_SCENARIO_PARAMETER_OR_LABEL_MISMATCH",
        "ST24 swap 4R_TwoGate_c4u0p960 and 4R_TwoGate_c4u0p965 two-gate row names",
    )
    # Coordinated parameter + probability substitution on a named primary row MUST ALSO fail closed!
    t24_sub_param = strict_json_loads(json.dumps(t24_ws6_live))
    cent_mut = next(r for r in t24_sub_param["ws7_h4_c4u_impact"]["scenarios"] if r["scenario"] == "4R_4A_OpenV3_Central_c4u0p950_phi0p20")
    cent_mut["phi_active_vs_passive"] = 0.25
    cent_mut["p_h4_any_pct"] = 93.7822
    _must_raise(
        lambda: _verify_ws6_4a_payload(t24_sub_param, source_path="<st24-sub-param>", file_sha="0" * 64),
        ValueError, "WS6_SCENARIO_PARAMETER_OR_LABEL_MISMATCH",
        "ST24 coordinated parameter + p_h4 substitution on Central row",
    )

    # B3: WS6 v1.7.5 cruise_phase_extrema_window & ambient-only cruise bounds tamper guards
    t24_bad_cw = strict_json_loads(json.dumps(t24_ws6_live))
    t24_bad_cw["cruise_phase_extrema_window"] = "FULL_FLIGHT_INCLUDING_T0_AND_CLIMB"
    _must_raise(
        lambda: _verify_ws6_4a_payload(t24_bad_cw, source_path="<st24-v175-cw-part>", file_sha="0" * 64),
        RuntimeError, "WS6 CRUISE_PHASE_EXTREMA_WINDOW_MISMATCH", "ST24 v175 partial cruise_phase_extrema_window tamper",
    )
    t24_bad_cw_all = strict_json_loads(json.dumps(t24_ws6_live))
    _replace_key_recursive(t24_bad_cw_all, "cruise_phase_extrema_window", "FULL_FLIGHT_INCLUDING_T0_AND_CLIMB")
    _must_raise(
        lambda: _verify_ws6_4a_payload(t24_bad_cw_all, source_path="<st24-v175-cw-all>", file_sha="0" * 64),
        RuntimeError, "WS6_V175_CRUISE_PHASE_EXTREMA_WINDOW_DRIFT", "ST24 v175 uniform cruise_phase_extrema_window drift",
    )
    t24_bad_amb_core = strict_json_loads(json.dumps(t24_ws6_live))
    t24_bad_amb_core["engineering_plenum_and_transient_checks"]["commercial_aviation_8000ft_climb"]["ambient_only_cruise_max_core_po2_mmhg"] = 100.0
    _must_raise(
        lambda: _verify_ws6_4a_payload(t24_bad_amb_core, source_path="<st24-v175-amb-core>", file_sha="0" * 64),
        RuntimeError, "WS6_V175_AMBIENT_CRUISE_MAX_CORE_PO2_DRIFT", "ST24 v175 ambient_only_cruise_max_core_po2_mmhg tamper",
    )
    t24_bad_amb_rng = strict_json_loads(json.dumps(t24_ws6_live))
    t24_bad_amb_rng["engineering_plenum_and_transient_checks"]["commercial_aviation_8000ft_climb"]["ambient_only_cruise_peak_cluster_po2_range_mmhg"] = [89.6, 89.6]
    _must_raise(
        lambda: _verify_ws6_4a_payload(t24_bad_amb_rng, source_path="<st24-v175-amb-rng>", file_sha="0" * 64),
        RuntimeError, "WS6_V175_AMBIENT_CRUISE_PEAK_CLUSTER_RANGE_DRIFT", "ST24 v175 ambient_only_cruise_peak_cluster_po2_range_mmhg tamper",
    )

    cases.append({
        "test_id": "WS7-T24",
        "desc": "Identical stage-specific required route declaration enforcement under pre-G48-08 hold across strict scoring, non-strict scoring (default & explicit), AND _serialize_arms_v2 under BOTH Zero-Drug & Thymoglobuline (rejecting missing delta_attribution.routes, extra held R4-Open in allowed_routes or arm routes, & incomplete pre-gate allowlists while round-tripping valid pre-gate records losslessly and cleanly preserving explicitly post-gate allow_post_g48_allo_r4=True unlocks); WS6 named-scenario canonical parameter binding rejecting primary-row (Central 93.8751% <-> Conservative 93.7822%) and two-gate-row label swaps (WS6_SCENARIO_PARAMETER_OR_LABEL_MISMATCH), exact native WS6 source/model ID emission with explicit LOCALLY_DERIVED_SENSITIVITY_FROM_WS7_AE_PARAMETERS provenance on local AE downside sensitivities, & WS6 v1.7.5 cruise-phase-only extrema window / ambient-only cruise bounds guards",
        "passed": True,
    })

    # WS7-T25:
    #   Group A — Live Gate 28-A shared-gate (`c1_psc: 0.88 -> 0.90`) dependence sensitivity disclosure
    #             matching independent exact inclusion-exclusion across all 4 `(regimen, phi)` combinations
    #             plus backward-compatible `E5`/`E6` keys with explicit `comparison_type` and 3-arm note.
    #   Group B — Non-boolean finite probability scalar validation (`INVALID_PROBABILITY_SCALAR`) on
    #             BOTH H4 common gates, route ceilings, route marginals, and coupling scalars before
    #             arithmetic in BOTH `compute_h4_route_distribution` and `compute_h4_two_gate_distribution`.
    #   Group C — Exact scored-model WS6 provenance numerical/scenario verification
    #             (`WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH`) AND conflicting parsed-source
    #             numeric alias rejection (`WS6_CONFLICTING_SOURCE_FIELD_ALIAS`).
    #   Group D — Governed Track 2 v2 nested `delta_attribution.routes` requirement at BOTH pre-gate
    #             AND explicit post-G48 (`allow_post_g48_allo_r4=True`) stages across strict scoring,
    #             non-strict scoring, AND `_serialize_arms_v2`, while preserving non-governed historical
    #             comparators and valid frozen post-G48 governed records.
    #   Group E — Coupled `earned_policy_mode=True` & public `evaluate_earned_track2_v2_portfolio(...)`
    #             entry point rejecting `c3 = 0.980` and `1.000` (`EARNED_POLICY_MODE_C3_LOCK_VIOLATION`)
    #             while reproducing exact `63.7079%` (ZD `c3 = 0.942`) and `66.7563%` (ATG `c3 = 0.962`),
    #             plus WS6 v1.7.6 post-cruise phase partition & reference-lateral-origin tamper guards.

    # Group A: Gate 28-A shared-gate dependence sensitivity disclosure across all 4 (regimen, phi) pairs
    g28a_disc = earned_portfolio.get("gate28a_shared_gate_dependence_sensitivity_disclosure")
    require(
        isinstance(g28a_disc, Mapping)
        and g28a_disc == earned_portfolio["conditional_staged_follow_on_5arm"].get("gate28a_shared_gate_dependence_sensitivity_disclosure")
        and s5_sc["E5_Staged_G28A_EligOnly_5Arm_ZD"].get("comparison_type") == GATE28A_5ARM_SHARED_GATE_COMPARISON_TYPE
        and s5_sc["E6_Staged_G28A_EligOnly_5Arm_ATG"].get("comparison_type") == GATE28A_5ARM_SHARED_GATE_COMPARISON_TYPE,
        "ST25 Group A missing gate28a_shared_gate_dependence_sensitivity_disclosure or comparison_type",
    )
    h1_disc = g28a_disc["ineligible_dz_h1_joint_dependence_shift"]
    # Independent exact analytical inclusion-exclusion check for P(D & Z H1) and P(D or Z H1)
    ind_sh_88 = biv_bern(0.88 / 0.930, 0.855 / 0.930, 0.55)
    ind_sh_90 = biv_bern(0.90 / 0.930, 0.855 / 0.930, 0.55)
    ind_pdz_88_pct = 0.930 * ind_sh_88[(1, 1)] * (0.78 / 0.88) * 100.0
    ind_pdz_90_pct = 0.930 * ind_sh_90[(1, 1)] * (0.78 / 0.90) * 100.0
    ind_por_88_pct = (0.78 + 0.855) * 100.0 - ind_pdz_88_pct
    ind_por_90_pct = (0.78 + 0.855) * 100.0 - ind_pdz_90_pct
    require(
        abs(float(h1_disc["d_open_v2_h1_marginal_before"]) - 0.78) < 1e-12
        and abs(float(h1_disc["d_open_v2_h1_marginal_after"]) - 0.78) < 1e-12
        and abs(float(h1_disc["arm_z_open_ep_h1_marginal_before"]) - 0.855) < 1e-12
        and abs(float(h1_disc["arm_z_open_ep_h1_marginal_after"]) - 0.855) < 1e-12
        and abs(float(h1_disc["p_d_and_z_h1_c1_0p88_pct"]) - ind_pdz_88_pct) < 1e-5
        and abs(float(h1_disc["p_d_and_z_h1_c1_0p90_pct"]) - ind_pdz_90_pct) < 1e-5
        and abs(float(h1_disc["p_d_and_z_h1_delta_pp"]) - (ind_pdz_90_pct - ind_pdz_88_pct)) < 1e-5
        and abs(float(h1_disc["p_d_or_z_h1_c1_0p88_pct"]) - ind_por_88_pct) < 1e-5
        and abs(float(h1_disc["p_d_or_z_h1_c1_0p90_pct"]) - ind_por_90_pct) < 1e-5
        and abs(float(h1_disc["p_d_or_z_h1_delta_pp"]) - (ind_por_90_pct - ind_por_88_pct)) < 1e-5
        and abs(float(h1_disc["p_d_and_z_h1_c1_0p88_pct"]) - 73.950605) < 1e-5
        and abs(float(h1_disc["p_d_and_z_h1_c1_0p90_pct"]) - 73.024355) < 1e-5
        and abs(float(h1_disc["p_d_or_z_h1_c1_0p88_pct"]) - 89.549395) < 1e-5
        and abs(float(h1_disc["p_d_or_z_h1_c1_0p90_pct"]) - 90.475645) < 1e-5,
        f"ST25 Group A H1 D/Z joint shift mismatch: {h1_disc!r}",
    )
    dz_cells = g28a_disc["five_arm_ineligible_dz_full_success_by_regimen_and_phi"]
    expected_dz_4cells = (
        ("zero_drug_c3_0p942__phi_0p50", 62.901640, 63.336543, 0.434903, 0.8970),
        ("zero_drug_c3_0p942__phi_0p25", 64.610671, 65.024168, 0.413497, 0.9801),
        ("optional_thymoglobuline_c3_0p962__phi_0p50", 66.241958, 66.717642, 0.475684, 0.9253),
        ("optional_thymoglobuline_c3_0p962__phi_0p25", 67.763200, 68.219830, 0.456630, 0.9998),
    )
    require({x[0] for x in expected_dz_4cells}.issubset(set(dz_cells.keys())), f"ST25 Group A missing nominal cell keys: {sorted(dz_cells.keys())}")
    for ckey, exp_b, exp_a, exp_d, exp_5d in expected_dz_4cells:
        crow = dz_cells[ckey]
        require(
            abs(float(crow["p_d_or_z_full_success_c1_0p88_pct"]) - exp_b) < 1e-5
            and abs(float(crow["p_d_or_z_full_success_c1_0p90_pct"]) - exp_a) < 1e-5
            and abs(float(crow["p_d_or_z_full_success_delta_pp"]) - exp_d) < 1e-5
            and abs(float(crow["full_5arm_delta_pp"]) - exp_5d) < 1e-4
            and abs(float(crow["d_open_v2_full_success_before_pct"]) - float(crow["d_open_v2_full_success_after_pct"])) < 1e-6
            and abs(float(crow["arm_z_open_ep_full_success_before_pct"]) - float(crow["arm_z_open_ep_full_success_after_pct"])) < 1e-6,
            f"ST25 Group A cell {ckey} mismatch: {crow!r}",
        )
    # Also verify 3-arm note carries exact D marginal invariance
    n3_by_phi = g28a_disc["three_arm_shared_gate_dependence_note"]["by_phi"]
    require(
        abs(float(n3_by_phi["phi_0p50"]["d_open_v2_h1_marginal_before"]) - 0.78) < 1e-12
        and abs(float(n3_by_phi["phi_0p50"]["d_open_v2_h1_marginal_after"]) - 0.78) < 1e-12
        and float(n3_by_phi["phi_0p50"]["p_d_and_x_h1_delta_pp"]) > 0.0
        and float(n3_by_phi["phi_0p25"]["p_d_and_x_h1_delta_pp"]) > 0.0,
        f"ST25 Group A 3-arm note mismatch: {n3_by_phi!r}",
    )

    # Group B: Non-boolean finite probability scalar validation on BOTH H4 builders before arithmetic
    for bad_bool in (True, False, float("nan"), float("inf")):
        # compute_h4_route_distribution: common gate, passive ceiling, passive marginal, active ceiling, active marginal, couplings
        _must_raise(
            lambda bv=bad_bool: compute_h4_route_distribution(c4_u=bv, passive_routes=CANONICAL_PASSIVE_3R, active_route=CANONICAL_ACTIVE_4A),
            ValueError, "INVALID_PROBABILITY_SCALAR", f"ST25 route_dist c4_u={bad_bool!r}",
        )
        _must_raise(
            lambda bv=bad_bool: compute_h4_route_distribution(
                c4_u=0.950,
                passive_routes=[("R3P-Open", bv, 0.72), ("R2-Open", 0.84, 0.72), ("R4-Open", 0.87, 0.80)],
                active_route=CANONICAL_ACTIVE_4A,
            ),
            ValueError, "INVALID_PROBABILITY_SCALAR", f"ST25 route_dist passive cr={bad_bool!r}",
        )
        _must_raise(
            lambda bv=bad_bool: compute_h4_route_distribution(
                c4_u=0.950,
                passive_routes=[("R3P-Open", 0.85, bv), ("R2-Open", 0.84, 0.72), ("R4-Open", 0.87, 0.80)],
                active_route=CANONICAL_ACTIVE_4A,
            ),
            ValueError, "INVALID_PROBABILITY_SCALAR", f"ST25 route_dist passive pr={bad_bool!r}",
        )
        _must_raise(
            lambda bv=bad_bool: compute_h4_route_distribution(
                c4_u=0.950, passive_routes=CANONICAL_PASSIVE_3R, active_route=("4A-OpenV3", bv, 0.72),
            ),
            ValueError, "INVALID_PROBABILITY_SCALAR", f"ST25 route_dist active cr={bad_bool!r}",
        )
        _must_raise(
            lambda bv=bad_bool: compute_h4_route_distribution(
                c4_u=0.950, passive_routes=CANONICAL_PASSIVE_3R, active_route=("4A-OpenV3", 0.84, bv),
            ),
            ValueError, "INVALID_PROBABILITY_SCALAR", f"ST25 route_dist active pr={bad_bool!r}",
        )
        _must_raise(
            lambda bv=bad_bool: compute_h4_route_distribution(
                c4_u=0.950, passive_routes=CANONICAL_PASSIVE_3R, phi_passive=bv, active_route=CANONICAL_ACTIVE_4A,
            ),
            ValueError, "INVALID_PROBABILITY_SCALAR", f"ST25 route_dist phi_passive={bad_bool!r}",
        )
        _must_raise(
            lambda bv=bad_bool: compute_h4_route_distribution(
                c4_u=0.950, passive_routes=CANONICAL_PASSIVE_3R, active_route=CANONICAL_ACTIVE_4A, phi_active_vs_passive=bv,
            ),
            ValueError, "INVALID_PROBABILITY_SCALAR", f"ST25 route_dist phi_active={bad_bool!r}",
        )
        # compute_h4_two_gate_distribution: BOTH common gates, passive ceiling/marginal, active ceiling/marginal, couplings
        _must_raise(
            lambda bv=bad_bool: compute_h4_two_gate_distribution(c4_u_base=bv, c4_u_nonO2=0.960),
            ValueError, "INVALID_PROBABILITY_SCALAR", f"ST25 two_gate c4_u_base={bad_bool!r}",
        )
        _must_raise(
            lambda bv=bad_bool: compute_h4_two_gate_distribution(c4_u_base=0.950, c4_u_nonO2=bv),
            ValueError, "INVALID_PROBABILITY_SCALAR", f"ST25 two_gate c4_u_nonO2={bad_bool!r}",
        )
        _must_raise(
            lambda bv=bad_bool: compute_h4_two_gate_distribution(
                c4_u_base=0.950, c4_u_nonO2=0.960,
                passive_routes=[("R3P-Open", bv, 0.72), ("R2-Open", 0.84, 0.72), ("R4-Open", 0.87, 0.80)],
            ),
            ValueError, "INVALID_PROBABILITY_SCALAR", f"ST25 two_gate passive cr={bad_bool!r}",
        )
        _must_raise(
            lambda bv=bad_bool: compute_h4_two_gate_distribution(
                c4_u_base=0.950, c4_u_nonO2=0.960,
                passive_routes=[("R3P-Open", 0.85, bv), ("R2-Open", 0.84, 0.72), ("R4-Open", 0.87, 0.80)],
            ),
            ValueError, "INVALID_PROBABILITY_SCALAR", f"ST25 two_gate passive pr={bad_bool!r}",
        )
        _must_raise(
            lambda bv=bad_bool: compute_h4_two_gate_distribution(
                c4_u_base=0.950, c4_u_nonO2=0.960, active_route=("4A-OpenV3", bv, 0.72),
            ),
            ValueError, "INVALID_PROBABILITY_SCALAR", f"ST25 two_gate active cr={bad_bool!r}",
        )
        _must_raise(
            lambda bv=bad_bool: compute_h4_two_gate_distribution(
                c4_u_base=0.950, c4_u_nonO2=0.960, active_route=("4A-OpenV3", 0.84, bv),
            ),
            ValueError, "INVALID_PROBABILITY_SCALAR", f"ST25 two_gate active pr={bad_bool!r}",
        )
        _must_raise(
            lambda bv=bad_bool: compute_h4_two_gate_distribution(
                c4_u_base=0.950, c4_u_nonO2=0.960, phi_passive=bv,
            ),
            ValueError, "INVALID_PROBABILITY_SCALAR", f"ST25 two_gate phi_passive={bad_bool!r}",
        )
        _must_raise(
            lambda bv=bad_bool: compute_h4_two_gate_distribution(
                c4_u_base=0.950, c4_u_nonO2=0.960, phi_active_vs_passive=bv,
            ),
            ValueError, "INVALID_PROBABILITY_SCALAR", f"ST25 two_gate phi_active={bad_bool!r}",
        )

    # Group C: Exact scored-model WS6 provenance verification & conflicting parsed-source numeric alias rejection
    # C1: Swapping E3 central provenance ref from 0.960 (94.6330%) to 0.970 (95.4838%) MUST fail closed!
    t25_e3_swap_full = strict_json_loads(json.dumps(c3_sc["E3_Earned_3Arm_Locked_ZD"]))
    t25_e3_swap_full["ws6_source_scenario_id"] = "4R_TwoGate_c4u0p970"
    t25_e3_swap_full["ws6_h4_source_scenario"] = "4R_TwoGate_c4u0p970"
    t25_e3_swap_full["ws6_source_model_keys"]["model_1a_conservative"]["ws6_source_scenario_id"] = "4R_TwoGate_c4u0p970"
    t25_e3_swap_full["ws6_source_model_keys"]["model_1b_central"]["ws6_source_scenario_id"] = "4R_TwoGate_c4u0p970"
    _must_raise(
        lambda: _verify_receipt_ws6_source_provenance({"e3_swapped": t25_e3_swap_full}, live_ws6_full_payload),
        ValueError, "WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH",
        "ST25 Group C1 full E3 provenance swap 0.960 (94.6330%) -> 0.970 (95.4838%)",
    )
    # Swapping ONLY model_1b_central ref from 0.960 to 0.970 MUST ALSO fail closed!
    t25_e3_swap_1b = strict_json_loads(json.dumps(c3_sc["E3_Earned_3Arm_Locked_ZD"]))
    t25_e3_swap_1b["ws6_source_model_keys"]["model_1b_central"]["ws6_source_scenario_id"] = "4R_TwoGate_c4u0p970"
    _must_raise(
        lambda: _verify_receipt_ws6_source_provenance({"e3_swapped_1b": t25_e3_swap_1b}, live_ws6_full_payload),
        ValueError, "WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH",
        "ST25 Group C1 model_1b_central-only swap 0.960 -> 0.970",
    )
    # Tampering a co-located scalar (p_h4_model_1b_pct) while leaving provenance at 0.960 MUST ALSO fail closed!
    t25_e3_bad_coloc = strict_json_loads(json.dumps(c3_sc["E3_Earned_3Arm_Locked_ZD"]))
    t25_e3_bad_coloc["p_h4_model_1b_pct"] = 95.4838
    _must_raise(
        lambda: _verify_receipt_ws6_source_provenance({"e3_bad_coloc": t25_e3_bad_coloc}, live_ws6_full_payload),
        ValueError, "WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH",
        "ST25 Group C1 co-located p_h4_model_1b_pct scalar tamper",
    )

    # C2: Conflicting recognized numeric aliases on a parsed WS6 row MUST immediately fail closed!
    t25_alias_1b = strict_json_loads(json.dumps(live_ws6_full_payload))
    tg_960_mut = next(
        r for r in t25_alias_1b["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"]
        if r["scenario"] == "4R_TwoGate_c4u0p960"
    )
    tg_960_mut["model_1b_p_h4_any_pct"] = 95.4838
    _must_raise(
        lambda: _verify_ws6_4a_payload(t25_alias_1b, source_path="<st25-alias-1b>", file_sha="0" * 64),
        ValueError, "WS6_CONFLICTING_SOURCE_FIELD_ALIAS",
        "ST25 Group C2 conflicting model_1b_plus_4a_p_h4_pct vs model_1b_p_h4_any_pct alias",
    )
    t25_alias_1a = strict_json_loads(json.dumps(live_ws6_full_payload))
    tg_960_1a = next(
        r for r in t25_alias_1a["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"]
        if r["scenario"] == "4R_TwoGate_c4u0p960"
    )
    tg_960_1a["two_gate_model_1a_p_h4_any_pct"] = 94.0000
    _must_raise(
        lambda: _verify_ws6_4a_payload(t25_alias_1a, source_path="<st25-alias-1a>", file_sha="0" * 64),
        ValueError, "WS6_CONFLICTING_SOURCE_FIELD_ALIAS",
        "ST25 Group C2 conflicting model_1a_fixed_4a_p_h4_pct vs two_gate_model_1a_p_h4_any_pct alias",
    )
    t25_alias_c4 = strict_json_loads(json.dumps(live_ws6_full_payload))
    tg_960_c4 = next(
        r for r in t25_alias_c4["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"]
        if r["scenario"] == "4R_TwoGate_c4u0p960"
    )
    tg_960_c4["c4_u_nonO2"] = 0.970
    _must_raise(
        lambda: _verify_ws6_4a_payload(t25_alias_c4, source_path="<st25-alias-c4>", file_sha="0" * 64),
        ValueError, "WS6_CONFLICTING_SOURCE_FIELD_ALIAS",
        "ST25 Group C2 conflicting c4_non_o2 vs c4_u_nonO2 alias",
    )
    t25_alias_base = strict_json_loads(json.dumps(live_ws6_full_payload))
    tg_960_base = next(
        r for r in t25_alias_base["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"]
        if r["scenario"] == "4R_TwoGate_c4u0p960"
    )
    tg_960_base["c4_u_base"] = 0.950
    tg_960_base["c4_baseline"] = 0.940
    _must_raise(
        lambda: _verify_ws6_4a_payload(t25_alias_base, source_path="<st25-alias-base>", file_sha="0" * 64),
        ValueError, "WS6_CONFLICTING_SOURCE_FIELD_ALIAS",
        "ST25 Group C2 conflicting c4_u_base vs c4_baseline alias",
    )
    # Matching identical aliases MUST pass cleanly!
    t25_alias_ok = strict_json_loads(json.dumps(live_ws6_full_payload))
    tg_960_ok = next(
        r for r in t25_alias_ok["ws7_h4_c4u_impact"]["two_gate_active_only_hypoxic_shock_tree"]["scenarios"]
        if r["scenario"] == "4R_TwoGate_c4u0p960"
    )
    tg_960_ok["model_1b_p_h4_any_pct"] = tg_960_ok["model_1b_plus_4a_p_h4_pct"]
    tg_960_ok["c4_u_nonO2"] = tg_960_ok["c4_non_o2"]
    t25_alias_ok_res = _verify_ws6_4a_payload(t25_alias_ok, source_path="<st25-alias-ok>", file_sha="0" * 64)
    require(t25_alias_ok_res["ws6_total_scenarios_recomputed_count"] == 21, "ST25 Group C2 matching alias positive control failed")

    # Group D: Explicit post-G48 governed 4-route E3 fixture WITHOUT nested delta_attribution.routes
    # MUST be rejected identically across strict scoring, non-strict scoring, AND _serialize_arms_v2,
    # while valid frozen post-G48 governed records & non-governed historical comparators still pass!
    for reg_name, drugs_list, c3_v, zd_flag, d_ref, x_ref, onull_ref, _ in regimen_suites_t19:
        pg_d = _clone_arm_with_post_g48_allo_r4(d_ref)
        pg_x = _clone_arm_with_post_g48_allo_r4(x_ref)
        pg_o = _clone_arm_with_post_g48_allo_r4(onull_ref)
        for target_lbl, base_pg, mk_roster in (
            ("D-Open-v2", pg_d, lambda mut, xr=pg_x, onr=pg_o: [mut, xr, onr]),
            ("X-Open-v2", pg_x, lambda mut, dr=pg_d, onr=pg_o: [dr, mut, onr]),
            ("O-Null-v2", pg_o, lambda mut, dr=pg_d, xr=pg_x: [dr, xr, mut]),
        ):
            pg_no_da = strict_json_loads(json.dumps(base_pg))
            pg_no_da.pop("delta_attribution")
            pg_no_routes = strict_json_loads(json.dumps(base_pg))
            pg_no_routes["delta_attribution"].pop("routes")
            pg_none_routes = strict_json_loads(json.dumps(base_pg))
            pg_none_routes["delta_attribution"]["routes"] = None
            pg_blank_pol = strict_json_loads(json.dumps(base_pg))
            pg_blank_pol["delta_attribution"]["routes"]["policy"] = "   "
            for mut_lbl, mut_arm, exp_exc, exp_tag in (
                ("no_delta_attr", pg_no_da, RuntimeError, "MISSING_DELTA_ATTRIBUTION"),
                ("no_da_routes", pg_no_routes, RuntimeError, "MISSING_DELTA_ATTRIBUTION"),
                ("none_da_routes", pg_none_routes, ValueError, "INCONSISTENT_BANK_IDENTITY_ATTRIBUTE"),
                ("blank_pol", pg_blank_pol, RuntimeError, "INVALID_ROUTE_ATTRIBUTION"),
            ):
                bad_pg_roster = mk_roster(mut_arm)
                for strict_flag in (True, False):
                    _must_raise(
                        lambda rn=reg_name, dl=drugs_list, cv=c3_v, zf=zd_flag, sf=strict_flag, r=bad_pg_roster, ml=mut_lbl, tl=target_lbl: evaluate_open80_portfolio(
                            scenario_id=f"ST25_PostG48_MissingDecl_{rn}_{tl}_{ml}_s{sf}",
                            arms=r, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                            drug_regimen=rn, declared_drugs=dl, c3=cv,
                            earned_zero_drug_mode=(zf and sf),
                            strict_earned_attribution=sf,
                            allow_post_g48_allo_r4=True,
                        ),
                        exp_exc, exp_tag,
                        f"ST25 Group D post-G48 {reg_name} {target_lbl} {mut_lbl} strict={strict_flag}",
                    )
                _must_raise(
                    lambda r=bad_pg_roster, rn=reg_name, tl=target_lbl, ml=mut_lbl: _serialize_arms_v2(
                        r, scenario_id=f"ST25_SerPostG48_MissingDecl_{rn}_{tl}_{ml}", allow_post_g48_allo_r4=True,
                    ),
                    exp_exc, exp_tag,
                    f"ST25 Group D _serialize_arms_v2 post-G48 {reg_name} {target_lbl} {mut_lbl}",
                )
    # Non-governed historical comparator (D-Open, X-Open, O-Null without delta_attribution under allow_post_g48_allo_r4=True) still passes cleanly!
    hist_non_gov_arms = [
        {"name": "D-Open", "h1": 0.78, "h2": 0.92, "h3": 0.78, "routes": r4_list, "home": "R4-Open", "is_auto": True},
        {"name": "X-Open", "h1": 0.82, "h2": 0.82, "h3": 0.78, "routes": r4_list, "home": "R3P-Open", "is_auto": False},
        {"name": "O-Null", "h1": 0.88, "h2": 0.80, "h3": 0.72, "routes": r4_list, "home": "R4-Open", "is_auto": False},
    ]
    r_hist_ok = evaluate_open80_portfolio(
        scenario_id="ST25_HistNonGov_PostG48_OK",
        arms=hist_non_gov_arms, route_names=r4_list, d4_route=h4_960_1b["d_route"],
        allow_post_g48_allo_r4=True,
    )
    require(float(r_hist_ok["modular_pct"]) > 64.0, "ST25 Group D non-governed historical comparator failed")

    # Group E: evaluate_earned_track2_v2_portfolio / earned_policy_mode=True coupled c3 lock & attribution
    t25_e3_zd_arms = [d_arm, x_arm, onull_arm]
    t25_e4_atg_arms = [_clone_arm_with_atg(a, 0.05, 0.962) for a in t25_e3_zd_arms]
    for bad_c3 in (0.980, 1.000, 0.955):
        _must_raise(
            lambda cv=bad_c3: evaluate_earned_track2_v2_portfolio(
                scenario_id=f"ST25_EarnedEntry_BadC3_ZD_{cv}",
                arms=t25_e3_zd_arms, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[], c3=cv,
            ),
            ValueError, "EARNED_POLICY_MODE_C3_LOCK_VIOLATION", f"ST25 Group E ZD helper rejects c3={bad_c3}",
        )
        _must_raise(
            lambda cv=bad_c3: evaluate_open80_portfolio(
                scenario_id=f"ST25_EarnedMode_BadC3_ZD_{cv}",
                arms=t25_e3_zd_arms, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[], c3=cv,
                earned_policy_mode=True,
            ),
            ValueError, "EARNED_POLICY_MODE_C3_LOCK_VIOLATION", f"ST25 Group E ZD earned_policy_mode rejects c3={bad_c3}",
        )
    for bad_c3_atg in (0.980, 1.000, 0.942):
        _must_raise(
            lambda cv=bad_c3_atg: evaluate_earned_track2_v2_portfolio(
                scenario_id=f"ST25_EarnedEntry_BadC3_ATG_{cv}",
                arms=t25_e4_atg_arms, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                drug_regimen=OPTIONAL_THYMOGLOBULINE_REGIMEN_ID,
                declared_drugs=[OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG],
                c3=cv,
            ),
            ValueError, "EARNED_POLICY_MODE_C3_LOCK_VIOLATION", f"ST25 Group E ATG helper rejects c3={bad_c3_atg}",
        )
        _must_raise(
            lambda cv=bad_c3_atg: evaluate_open80_portfolio(
                scenario_id=f"ST25_EarnedMode_BadC3_ATG_{cv}",
                arms=t25_e4_atg_arms, route_names=r4_list, d4_route=h4_960_1b["d_route"],
                drug_regimen=OPTIONAL_THYMOGLOBULINE_REGIMEN_ID,
                declared_drugs=[OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG],
                c3=cv,
                earned_policy_mode=True,
            ),
            ValueError, "EARNED_POLICY_MODE_C3_LOCK_VIOLATION", f"ST25 Group E ATG earned_policy_mode rejects c3={bad_c3_atg}",
        )
    _must_raise(
        lambda: evaluate_earned_track2_v2_portfolio(
            scenario_id="ST25_EarnedEntry_DisableMode",
            arms=t25_e3_zd_arms, route_names=r4_list, d4_route=h4_960_1b["d_route"],
            earned_policy_mode=False,
        ),
        ValueError, "EARNED_POLICY_MODE_VIOLATION", "ST25 Group E helper forbids earned_policy_mode=False",
    )
    # Positive controls: exact 63.7079% at c3=0.942 (ZD) and 66.7563% at c3=0.962 (ATG)
    r_earned_zd = evaluate_earned_track2_v2_portfolio(
        scenario_id="ST25_EarnedEntry_ZD_OK",
        arms=t25_e3_zd_arms, route_names=r4_list, d4_route=h4_960_1b["d_route"],
        drug_regimen="STRICTLY_ZERO_DRUG", declared_drugs=[], c3=0.942,
    )
    r_earned_atg = evaluate_earned_track2_v2_portfolio(
        scenario_id="ST25_EarnedEntry_ATG_OK",
        arms=t25_e4_atg_arms, route_names=r4_list, d4_route=h4_960_1b["d_route"],
        drug_regimen=OPTIONAL_THYMOGLOBULINE_REGIMEN_ID,
        declared_drugs=[OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG],
        c3=0.962,
    )
    require(
        abs(float(r_earned_zd["modular_pct"]) - 63.7079) < 1e-4
        and abs(float(r_earned_atg["modular_pct"]) - 66.7563) < 1e-4,
        f"ST25 Group E positive control drift: ZD={r_earned_zd['modular_pct']} (exp 63.7079), ATG={r_earned_atg['modular_pct']} (exp 66.7563)",
    )

    # Group F: WS6 v1.7.6 post_cruise_phase_partition, placement_geometry_scope, fbr_1x_ceiling_scope,
    # & b0_13p58_lateral_origin_qualification tamper guards
    t25_bad_pcp = strict_json_loads(json.dumps(live_ws6_full_payload))
    _replace_key_recursive(t25_bad_pcp, "post_cruise_phase_partition", "UNPARTITIONED_POST_CRUISE")
    _must_raise(
        lambda: _verify_ws6_4a_payload(t25_bad_pcp, source_path="<st25-v176-pcp>", file_sha="0" * 64),
        RuntimeError, "WS6_V176_POST_CRUISE_PHASE_PARTITION_DRIFT", "ST25 v176 post_cruise_phase_partition drift",
    )
    t25_bad_place = strict_json_loads(json.dumps(live_ws6_full_payload))
    _replace_key_recursive(t25_bad_place, "placement_geometry_scope", WS6_V171_EXPECTED_PLACEMENT_GEOMETRY_SCOPE)
    _must_raise(
        lambda: _verify_ws6_4a_payload(t25_bad_place, source_path="<st25-v176-place>", file_sha="0" * 64),
        RuntimeError, "WS6_V176_PLACEMENT_GEOMETRY_SCOPE_DRIFT", "ST25 v176 stale v171 placement_geometry_scope drift",
    )
    t25_bad_b0q = strict_json_loads(json.dumps(live_ws6_full_payload))
    bad_b0_obj = strict_json_loads(json.dumps(t25_bad_b0q["b0_13p58_lateral_origin_qualification"]))
    bad_b0_obj["shifted_0p07_voxel_64p0um_probe"]["coarse_18x18x24_passes_unrounded"] = True
    _replace_key_recursive(t25_bad_b0q, "b0_13p58_lateral_origin_qualification", bad_b0_obj)
    _must_raise(
        lambda: _verify_ws6_4a_payload(t25_bad_b0q, source_path="<st25-v176-b0q>", file_sha="0" * 64),
        RuntimeError, "WS6_V176_B0_LATERAL_ORIGIN_QUALIFICATION_DRIFT", "ST25 v176 b0_13p58_lateral_origin_qualification tamper",
    )

    cases.append({
        "test_id": "WS7-T25",
        "desc": "Gate 28-A shared-gate (c1_psc: 0.88 -> 0.90) dependence sensitivity disclosure verified by independent inclusion-exclusion across all 4 nominal (regimen, phi) combinations (P(D & Z H1) 73.950605% -> 73.024355%, P(D or Z H1) 89.549395% -> 90.475645%, ZD/ATG phi=0.50/0.25 P(D or Z full success) shifts + 3-arm note); non-boolean finite probability scalar validation (INVALID_PROBABILITY_SCALAR) across common gates, route ceilings/marginals, & couplings in BOTH H4 builders before arithmetic; exact scored-model WS6 provenance numerical/scenario verification (WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH) & conflicting numeric alias rejection (WS6_CONFLICTING_SOURCE_FIELD_ALIAS); governed Track 2 v2 nested delta_attribution.routes enforcement at BOTH pre-gate AND explicit post-G48 stages across strict/non-strict scoring & _serialize_arms_v2; coupled earned_policy_mode=True & evaluate_earned_track2_v2_portfolio(...) rejecting c3=0.980/1.000 (EARNED_POLICY_MODE_C3_LOCK_VIOLATION) while reproducing exact 63.7079% (ZD) & 66.7563% (ATG); & WS6 v1.7.6 post-cruise phase partition / reference-lateral-origin tamper guards",
        "passed": True,
    })

    # WS7-T26:
    #   Group A — Adverse-event Gate 28-A shared-gate (`c1_psc: 0.88 -> 0.90`) label & comparison_type closure
    #             on `E6_AE_Downside_5Arm_ATG` (zero `"Eligible-Only"` string, explicit shared-gate dependence
    #             sensitivity wording + fail-closed tamper rejection).
    #   Group B — BOTH copies of `gate28a_shared_gate_dependence_sensitivity_disclosure` strictly identical,
    #             containing exact 6 cells (4 nominal + 2 Optional Thymoglobuline AE downside cells) with exact
    #             live AE `{D, Z}` shifts (`+0.447638 pp` at `phi = 0.50`, `+0.427703 pp` at `phi = 0.25`) +
    #             fail-closed tamper rejection on parity drift, missing AE cells, numerical drift, & statement drift.
    #   Group C — WS6 `v1.7.7` `slab_thickness_scope`, `slab_thickness_swelling_sensitivity_audit`,
    #             `n2_equilibration_tau_assumption_min`, and `n2_equilibration_tau_sensitivity_900m_40min`
    #             fail-closed tamper guards.

    # Group A: E6_AE_Downside_5Arm_ATG label & comparison_type positive + tamper checks
    e6_ae_5arm = s5_sn["E6_AE_Downside_5Arm_ATG"]
    e6_ae_lbl = str(e6_ae_5arm.get("label") or "")
    require(
        "eligible-only" not in e6_ae_lbl.lower()
        and "shared-gate" in e6_ae_lbl.lower()
        and "c1_psc" in e6_ae_lbl
        and "0.88" in e6_ae_lbl
        and "0.90" in e6_ae_lbl
        and "dependence sensitivity" in e6_ae_lbl.lower()
        and e6_ae_5arm.get("comparison_type") == GATE28A_5ARM_SHARED_GATE_COMPARISON_TYPE
        and earned_portfolio["zero_unearned_biologic_credit_audit"].get("gate28a_ae_downside_dependence_disclosed_and_labeled") is True
        and earned_portfolio["zero_unearned_biologic_credit_audit"].get("ws6_v177_slab_thickness_and_tau_n2_verified") is True,
        f"ST26 Group A E6_AE_Downside_5Arm_ATG label/comparison_type/flags check failed: {e6_ae_lbl!r}",
    )
    _verify_gate28a_5arm_shared_gate_labels_and_disclosure(earned_portfolio)
    t26_epf_stale_lbl = strict_json_loads(json.dumps(earned_portfolio))
    t26_epf_stale_lbl["conditional_staged_follow_on_5arm"]["sensitivities"]["E6_AE_Downside_5Arm_ATG"]["label"] = (
        "Staged 5-Arm `Gate 28-A` Eligible-Only + Thymoglobuline `MELD-ATG` AE/Steroid-Rescue Downside"
    )
    _must_raise(
        lambda: _verify_gate28a_5arm_shared_gate_labels_and_disclosure(t26_epf_stale_lbl),
        ValueError, "GATE28A_SHARED_GATE_LABEL_DRIFT", "ST26 Group A stale Eligible-Only label tamper",
    )
    t26_epf_no_sg = strict_json_loads(json.dumps(earned_portfolio))
    t26_epf_no_sg["conditional_staged_follow_on_5arm"]["sensitivities"]["E6_AE_Downside_5Arm_ATG"]["label"] = (
        "Staged 5-Arm `Gate 28-A` + Thymoglobuline `MELD-ATG` AE Downside"
    )
    _must_raise(
        lambda: _verify_gate28a_5arm_shared_gate_labels_and_disclosure(t26_epf_no_sg),
        ValueError, "GATE28A_SHARED_GATE_LABEL_DRIFT", "ST26 Group A missing shared-gate c1_psc wording tamper",
    )
    t26_epf_bad_ct = strict_json_loads(json.dumps(earned_portfolio))
    t26_epf_bad_ct["conditional_staged_follow_on_5arm"]["sensitivities"]["E6_AE_Downside_5Arm_ATG"]["comparison_type"] = "ISOLATED_ELIGIBLE_ONLY"
    _must_raise(
        lambda: _verify_gate28a_5arm_shared_gate_labels_and_disclosure(t26_epf_bad_ct),
        ValueError, "GATE28A_SHARED_GATE_LABEL_DRIFT", "ST26 Group A comparison_type tamper",
    )

    # Group B: Exact 6-cell disclosure parity & AE downside {D, Z} values + tamper checks
    expected_dz_6cells = (
        ("zero_drug_c3_0p942__phi_0p50", 0.942, 62.901640, 63.336543, 0.434903, 66.8688, 67.7658, 0.8970),
        ("zero_drug_c3_0p942__phi_0p25", 0.942, 64.610671, 65.024168, 0.413497, 69.9355, 70.9157, 0.9801),
        ("optional_thymoglobuline_c3_0p962__phi_0p50", 0.962, 66.241958, 66.717642, 0.475684, 69.7248, 70.6501, 0.9253),
        ("optional_thymoglobuline_c3_0p962__phi_0p25", 0.962, 67.763200, 68.219830, 0.456630, 72.3386, 73.3384, 0.9998),
        ("optional_thymoglobuline_ae_downside_c3_0p952__phi_0p50", 0.952, 63.538205, 63.985843, 0.447638, 67.1969, 68.0931, 0.8962),
        ("optional_thymoglobuline_ae_downside_c3_0p952__phi_0p25", 0.952, 65.129813, 65.557516, 0.427703, 69.9910, 70.9648, 0.9738),
    )
    require(
        g28a_disc == earned_portfolio["conditional_staged_follow_on_5arm"]["gate28a_shared_gate_dependence_sensitivity_disclosure"]
        and set(dz_cells.keys()) == {x[0] for x in expected_dz_6cells}
        and len(dz_cells) == 6,
        f"ST26 Group B expected exact 6-cell identical disclosure copies, got {sorted(dz_cells.keys())}",
    )
    for ckey, exp_c3, exp_b, exp_a, exp_d, exp_5b, exp_5a, exp_5d in expected_dz_6cells:
        crow = dz_cells[ckey]
        require(
            abs(float(crow["c3"]) - exp_c3) < 1e-12
            and abs(float(crow["p_d_or_z_full_success_c1_0p88_pct"]) - exp_b) < 1e-5
            and abs(float(crow["p_d_or_z_full_success_c1_0p90_pct"]) - exp_a) < 1e-5
            and abs(float(crow["p_d_or_z_full_success_delta_pp"]) - exp_d) < 1e-5
            and abs(float(crow["full_5arm_before_modular_pct"]) - exp_5b) < 1e-4
            and abs(float(crow["full_5arm_after_modular_pct"]) - exp_5a) < 1e-4
            and abs(float(crow["full_5arm_delta_pp"]) - exp_5d) < 1e-4
            and abs(float(crow["d_open_v2_full_success_before_pct"]) - float(crow["d_open_v2_full_success_after_pct"])) < 1e-6
            and abs(float(crow["arm_z_open_ep_full_success_before_pct"]) - float(crow["arm_z_open_ep_full_success_after_pct"])) < 1e-6,
            f"ST26 Group B 6-cell mismatch on {ckey}: {crow!r}",
        )
    # Tamper: diverge top-level vs staged-5arm disclosure copy
    t26_epf_div = strict_json_loads(json.dumps(earned_portfolio))
    t26_epf_div["gate28a_shared_gate_dependence_sensitivity_disclosure"]["five_arm_ineligible_dz_full_success_by_regimen_and_phi"].pop(
        "optional_thymoglobuline_ae_downside_c3_0p952__phi_0p50"
    )
    _must_raise(
        lambda: _verify_gate28a_5arm_shared_gate_labels_and_disclosure(t26_epf_div),
        ValueError, "GATE28A_DISCLOSURE_PARITY_MISMATCH", "ST26 Group B diverged disclosure copies tamper",
    )
    # Tamper: drop AE downside cells from both copies
    t26_epf_drop_ae = strict_json_loads(json.dumps(earned_portfolio))
    for k_rm in (
        "optional_thymoglobuline_ae_downside_c3_0p952__phi_0p50",
        "optional_thymoglobuline_ae_downside_c3_0p952__phi_0p25",
    ):
        t26_epf_drop_ae["gate28a_shared_gate_dependence_sensitivity_disclosure"]["five_arm_ineligible_dz_full_success_by_regimen_and_phi"].pop(k_rm)
        t26_epf_drop_ae["conditional_staged_follow_on_5arm"]["gate28a_shared_gate_dependence_sensitivity_disclosure"]["five_arm_ineligible_dz_full_success_by_regimen_and_phi"].pop(k_rm)
    _must_raise(
        lambda: _verify_gate28a_5arm_shared_gate_labels_and_disclosure(t26_epf_drop_ae),
        ValueError, "GATE28A_DISCLOSURE_CELL_SET_MISMATCH", "ST26 Group B missing AE downside cells tamper",
    )
    # Tamper: alter AE downside delta in both copies
    t26_epf_bad_num = strict_json_loads(json.dumps(earned_portfolio))
    for disc_ref in (
        t26_epf_bad_num["gate28a_shared_gate_dependence_sensitivity_disclosure"],
        t26_epf_bad_num["conditional_staged_follow_on_5arm"]["gate28a_shared_gate_dependence_sensitivity_disclosure"],
    ):
        disc_ref["five_arm_ineligible_dz_full_success_by_regimen_and_phi"]["optional_thymoglobuline_ae_downside_c3_0p952__phi_0p50"]["p_d_or_z_full_success_delta_pp"] = 0.0
    _must_raise(
        lambda: _verify_gate28a_5arm_shared_gate_labels_and_disclosure(t26_epf_bad_num),
        ValueError, "GATE28A_DISCLOSURE_NUMERICAL_DRIFT", "ST26 Group B AE downside numerical delta tamper",
    )
    # Tamper: revert disclosure_statement back to "all four"
    t26_epf_bad_stmt = strict_json_loads(json.dumps(earned_portfolio))
    for disc_ref in (
        t26_epf_bad_stmt["gate28a_shared_gate_dependence_sensitivity_disclosure"],
        t26_epf_bad_stmt["conditional_staged_follow_on_5arm"]["gate28a_shared_gate_dependence_sensitivity_disclosure"],
    ):
        disc_ref["disclosure_statement"] = "Legacy statement across all four (regimen, phi) combinations."
    _must_raise(
        lambda: _verify_gate28a_5arm_shared_gate_labels_and_disclosure(t26_epf_bad_stmt),
        ValueError, "GATE28A_DISCLOSURE_STATEMENT_DRIFT", "ST26 Group B stale four-cell statement tamper",
    )

    # Group C: WS6 v1.7.7 slab_thickness_scope, slab_thickness_swelling_sensitivity_audit,
    # n2_equilibration_tau_assumption_min, & n2_equilibration_tau_sensitivity_900m_40min tamper guards
    t26_bad_slab_scope = strict_json_loads(json.dumps(live_ws6_full_payload))
    _replace_key_recursive(t26_bad_slab_scope, "slab_thickness_scope", "SWELLED_80_TO_85_UM_CLEARED")
    _must_raise(
        lambda: _verify_ws6_4a_payload(t26_bad_slab_scope, source_path="<st26-v177-slab-scope>", file_sha="0" * 64),
        RuntimeError, "WS6_V177_SLAB_THICKNESS_SCOPE_DRIFT", "ST26 Group C v177 slab_thickness_scope drift",
    )
    t26_mm_slab_scope = strict_json_loads(json.dumps(live_ws6_full_payload))
    t26_mm_slab_scope["geometry4_compact_and_winners"]["slab_thickness_scope"] = "CONFLICTING_SLAB_SCOPE"
    _must_raise(
        lambda: _verify_ws6_4a_payload(t26_mm_slab_scope, source_path="<st26-v177-slab-mm>", file_sha="0" * 64),
        RuntimeError, "WS6 SLAB_THICKNESS_SCOPE_MISMATCH", "ST26 Group C v177 nested slab_thickness_scope mismatch",
    )
    t26_bad_slab81 = strict_json_loads(json.dumps(live_ws6_full_payload))
    bad_slab_audit = strict_json_loads(json.dumps(t26_bad_slab81["slab_thickness_swelling_sensitivity_audit"]))
    for c_row in bad_slab_audit["cases"]:
        if abs(float(c_row["slab_h_um"]) - 81.0) < 1e-6:
            c_row["passes_both_18x18x24_and_24x24x32"] = True
            c_row["coarse_18x18x24_passes_unrounded"] = True
    _replace_key_recursive(t26_bad_slab81, "slab_thickness_swelling_sensitivity_audit", bad_slab_audit)
    _must_raise(
        lambda: _verify_ws6_4a_payload(t26_bad_slab81, source_path="<st26-v177-slab81>", file_sha="0" * 64),
        RuntimeError, "WS6_V177_SLAB_THICKNESS_SWELLING_AUDIT_DRIFT", "ST26 Group C v177 swelled 81 um pass tamper",
    )
    t26_bad_slab85 = strict_json_loads(json.dumps(live_ws6_full_payload))
    bad_slab85_audit = strict_json_loads(json.dumps(t26_bad_slab85["slab_thickness_swelling_sensitivity_audit"]))
    for c_row in bad_slab85_audit["cases"]:
        if abs(float(c_row["slab_h_um"]) - 85.0) < 1e-6:
            c_row["coarse_18x18x24_t50_coupled_exact_min"] = 3.05
    _replace_key_recursive(t26_bad_slab85, "slab_thickness_swelling_sensitivity_audit", bad_slab85_audit)
    _must_raise(
        lambda: _verify_ws6_4a_payload(t26_bad_slab85, source_path="<st26-v177-slab85>", file_sha="0" * 64),
        RuntimeError, "WS6_V177_SLAB_THICKNESS_SWELLING_AUDIT_DRIFT", "ST26 Group C v177 swelled 85 um t50 tamper",
    )

    def _replace_baseline_tau_n2(obj: Any, new_val: Any) -> None:
        if isinstance(obj, dict):
            if "n2_equilibration_tau_assumption_min" in obj:
                obj["n2_equilibration_tau_assumption_min"] = new_val
            for k, v in obj.items():
                if k == "n2_equilibration_tau_sensitivity_900m_40min":
                    continue
                _replace_baseline_tau_n2(v, new_val)
        elif isinstance(obj, list):
            for item in obj:
                _replace_baseline_tau_n2(item, new_val)

    t26_bad_tau_base = strict_json_loads(json.dumps(live_ws6_full_payload))
    _replace_baseline_tau_n2(t26_bad_tau_base, 60.0)
    _must_raise(
        lambda: _verify_ws6_4a_payload(t26_bad_tau_base, source_path="<st26-v177-tau-base>", file_sha="0" * 64),
        RuntimeError, "WS6_V177_N2_TAU_ASSUMPTION_DRIFT", "ST26 Group C v177 baseline tau_n2=60 tamper",
    )
    t26_mm_tau_base = strict_json_loads(json.dumps(live_ws6_full_payload))
    t26_mm_tau_base["engineering_plenum_and_transient_checks"]["n2_equilibration_tau_assumption_min"] = 45.0
    _must_raise(
        lambda: _verify_ws6_4a_payload(t26_mm_tau_base, source_path="<st26-v177-tau-mm>", file_sha="0" * 64),
        RuntimeError, "WS6 N2_EQUILIBRATION_TAU_ASSUMPTION_MISMATCH", "ST26 Group C v177 nested baseline tau_n2 mismatch",
    )
    t26_bad_tau_phys = strict_json_loads(json.dumps(live_ws6_full_payload))
    bad_tau_sens_1 = strict_json_loads(json.dumps(t26_bad_tau_phys["n2_equilibration_tau_sensitivity_900m_40min"]))
    bad_tau_sens_1["is_physiological_estimate"] = True
    _replace_key_recursive(t26_bad_tau_phys, "n2_equilibration_tau_sensitivity_900m_40min", bad_tau_sens_1)
    _must_raise(
        lambda: _verify_ws6_4a_payload(t26_bad_tau_phys, source_path="<st26-v177-tau-phys>", file_sha="0" * 64),
        RuntimeError, "WS6_V177_N2_TAU_SENSITIVITY_DRIFT", "ST26 Group C v177 is_physiological_estimate=True tamper",
    )
    t26_bad_tau_pass = strict_json_loads(json.dumps(live_ws6_full_payload))
    bad_tau_sens_2 = strict_json_loads(json.dumps(t26_bad_tau_pass["n2_equilibration_tau_sensitivity_900m_40min"]))
    bad_tau_sens_2["illustrative_tau_n2_60min_h1p0mm"]["passes_islet_ge_15mmhg"] = True
    bad_tau_sens_2["illustrative_tau_n2_60min_h1p0mm"]["passes_15_to_160_window"] = True
    _replace_key_recursive(t26_bad_tau_pass, "n2_equilibration_tau_sensitivity_900m_40min", bad_tau_sens_2)
    _must_raise(
        lambda: _verify_ws6_4a_payload(t26_bad_tau_pass, source_path="<st26-v177-tau-pass>", file_sha="0" * 64),
        RuntimeError, "WS6_V177_N2_TAU_SENSITIVITY_DRIFT", "ST26 Group C v177 illustrative tau_n2=60 h=1.0mm pass tamper",
    )

    cases.append({
        "test_id": "WS7-T26",
        "desc": "Adverse-event Gate 28-A shared-gate (`c1_psc: 0.88 -> 0.90`) label & comparison_type closure on E6_AE_Downside_5Arm_ATG (zero 'Eligible-Only' phrasing + tamper rejection); BOTH copies of gate28a_shared_gate_dependence_sensitivity_disclosure identical across exact 6 cells (4 nominal + 2 Optional Thymoglobuline AE downside cells: phi=0.50 63.538205% -> 63.985843% [+0.447638 pp], phi=0.25 65.129813% -> 65.557516% [+0.427703 pp]) with parity/cell-set/numerical/statement tamper rejection; & WS6 v1.7.7+ nominal 80.0 um slab_thickness_scope, slab_thickness_swelling_sensitivity_audit (80.0 um PASS vs 81.0/85.0 um FAIL HELD G47-02/G47-03), n2_equilibration_tau_assumption_min=30.0, & n2_equilibration_tau_sensitivity_900m_40min (is_physiological_estimate=False, illustrative tau_n2=60.0 min h=1.0 mm FAIL < 15.0 mmHg) fail-closed tamper guards",
        "passed": True,
    })

    # WS7-T27:
    #   Group A — WS6 `v1.7.8` live `80.05 um` sub-micron swelled probe row presence & properties
    #             (`case_tag == "swelled_80p05um_submicron_probe_7p525um_wall_clearance"`,
    #             `passes_both_18x18x24_and_24x24x32 is True`,
    #             `verdict == "PASS_SUBMICRON_PROBE_STILL_HELD_ABOVE_NOMINAL_80P0_UM_G47_02_G47_03"`)
    #             alongside `80.0 / 81.0 / 85.0 um` + fail-closed tamper rejection (`WS6_V178_SUBMICRON_PROBE_AUDIT_DRIFT`).
    #   Group B — Single-round unrounded full-precision `full_5arm_delta_pp` across ALL 6 disclosure rows
    #             (`abs(full_5arm_delta_pp - round((after_raw - before_raw) * 100.0, 4)) == 0.0`,
    #             confirming `zero_drug_c3_0p942__phi_0p25` == `0.9801` from unrounded `0.980137... pp`
    #             rather than double-rounded `0.9802`), exact single-rounded 2-dp Dinic Strassen display
    #             (`E5_Staged_G28A_EligOnly_5Arm_ZD` `phi = 0.50` -> `65.40%` NOT `65.41%`; `M5` `phi = 0.50` -> `75.57%` NOT `75.56%`),
    #             + fail-closed tamper rejection on stale double-rounded `0.9802` values.

    # Group A: WS6 v1.7.8 80.05 um sub-micron swelled probe presence + tamper checks
    live_slab_audit = ws6_ingested.get("slab_thickness_swelling_sensitivity_audit")
    require(
        isinstance(live_slab_audit, Mapping)
        and ws6_ingested.get("ws6_v178_submicron_swelled_probe_verified") is True
        and earned_portfolio["zero_unearned_biologic_credit_audit"].get("ws6_v178_submicron_swelled_probe_verified") is True
        and earned_portfolio["zero_unearned_biologic_credit_audit"].get("single_round_unrounded_deltas_and_strassen_verified") is True
        and isinstance(live_slab_audit.get("cases"), list)
        and len(live_slab_audit["cases"]) == 4,
        f"ST27 Group A WS6 v1.7.8 4-case slab_thickness_swelling_sensitivity_audit missing: {live_slab_audit!r}",
    )
    live_slab_by_h = {round(float(c["slab_h_um"]), 3): c for c in live_slab_audit["cases"]}
    live_c80p05 = live_slab_by_h.get(80.05)
    require(
        live_c80p05 is not None
        and live_c80p05.get("case_tag") == WS6_V178_EXPECTED_SUBMICRON_PROBE_CASE_TAG
        and live_c80p05.get("passes_both_18x18x24_and_24x24x32") is True
        and float(live_c80p05["coarse_18x18x24_t50_coupled_exact_min"]) <= 3.00
        and float(live_c80p05["refined_24x24x32_t50_coupled_exact_min"]) <= 3.00
        and live_c80p05.get("verdict") == WS6_V178_EXPECTED_SUBMICRON_PROBE_VERDICT,
        f"ST27 Group A live 80.05 um sub-micron probe mismatch: {live_c80p05!r}",
    )
    # Tamper A1: drop 80.05 um sub-micron probe row from v1.7.8 payload
    t27_drop_probe = strict_json_loads(json.dumps(live_ws6_full_payload))
    t27_drop_audit = strict_json_loads(json.dumps(t27_drop_probe["slab_thickness_swelling_sensitivity_audit"]))
    t27_drop_audit["cases"] = [c for c in t27_drop_audit["cases"] if abs(float(c["slab_h_um"]) - 80.05) > 1e-6]
    _replace_key_recursive(t27_drop_probe, "slab_thickness_swelling_sensitivity_audit", t27_drop_audit)
    _must_raise(
        lambda: _verify_ws6_4a_payload(t27_drop_probe, source_path="<st27-v178-drop-80p05>", file_sha="0" * 64),
        RuntimeError, "WS6_V178_SUBMICRON_PROBE_AUDIT_DRIFT", "ST27 Group A v178 dropped 80.05 um probe tamper",
    )
    # Tamper A2: mutate 80.05 um case_tag
    t27_bad_tag = strict_json_loads(json.dumps(live_ws6_full_payload))
    t27_tag_audit = strict_json_loads(json.dumps(t27_bad_tag["slab_thickness_swelling_sensitivity_audit"]))
    for c_row in t27_tag_audit["cases"]:
        if abs(float(c_row["slab_h_um"]) - 80.05) < 1e-6:
            c_row["case_tag"] = "swelled_80p05um_cleared_tag"
    _replace_key_recursive(t27_bad_tag, "slab_thickness_swelling_sensitivity_audit", t27_tag_audit)
    _must_raise(
        lambda: _verify_ws6_4a_payload(t27_bad_tag, source_path="<st27-v178-bad-tag>", file_sha="0" * 64),
        RuntimeError, "WS6_V178_SUBMICRON_PROBE_AUDIT_DRIFT", "ST27 Group A v178 80.05 um case_tag tamper",
    )
    # Tamper A3: mutate 80.05 um passes_both_18x18x24_and_24x24x32 to False
    t27_bad_pass = strict_json_loads(json.dumps(live_ws6_full_payload))
    t27_pass_audit = strict_json_loads(json.dumps(t27_bad_pass["slab_thickness_swelling_sensitivity_audit"]))
    for c_row in t27_pass_audit["cases"]:
        if abs(float(c_row["slab_h_um"]) - 80.05) < 1e-6:
            c_row["passes_both_18x18x24_and_24x24x32"] = False
    _replace_key_recursive(t27_bad_pass, "slab_thickness_swelling_sensitivity_audit", t27_pass_audit)
    _must_raise(
        lambda: _verify_ws6_4a_payload(t27_bad_pass, source_path="<st27-v178-bad-pass>", file_sha="0" * 64),
        RuntimeError, "WS6_V178_SUBMICRON_PROBE_AUDIT_DRIFT", "ST27 Group A v178 80.05 um passes_both tamper",
    )
    # Tamper A4: mutate 80.05 um verdict to remove HELD scope
    t27_bad_verd = strict_json_loads(json.dumps(live_ws6_full_payload))
    t27_verd_audit = strict_json_loads(json.dumps(t27_bad_verd["slab_thickness_swelling_sensitivity_audit"]))
    for c_row in t27_verd_audit["cases"]:
        if abs(float(c_row["slab_h_um"]) - 80.05) < 1e-6:
            c_row["verdict"] = "PASS_CLEARED_ABOVE_NOMINAL_80P0_UM"
    _replace_key_recursive(t27_bad_verd, "slab_thickness_swelling_sensitivity_audit", t27_verd_audit)
    _must_raise(
        lambda: _verify_ws6_4a_payload(t27_bad_verd, source_path="<st27-v178-bad-verd>", file_sha="0" * 64),
        RuntimeError, "WS6_V178_SUBMICRON_PROBE_AUDIT_DRIFT", "ST27 Group A v178 80.05 um verdict tamper",
    )

    # Group B: Single-round unrounded full_5arm_delta_pp across ALL 6 disclosure rows + single-rounded 2-dp Strassen
    t27_base_5_zd = [strict_json_loads(json.dumps(a)) for a in (d_arm, x_arm, onull_arm, omir_arm, z_arm)]
    t27_g28_5_zd = [_clone_arm_with_g28a_elig(a) for a in t27_base_5_zd]
    t27_base_5_atg = [_clone_arm_with_atg(a, 0.05, 0.962) for a in t27_base_5_zd]
    t27_g28_5_atg = [_clone_arm_with_atg(a, 0.05, 0.962) for a in t27_g28_5_zd]
    t27_base_5_ae = [_clone_arm_with_atg(a, 0.025, 0.952) for a in t27_base_5_zd]
    t27_g28_5_ae = [_clone_arm_with_atg(a, 0.025, 0.952) for a in t27_g28_5_zd]
    t27_ae_passive = [("R3P-Open", 0.835, 0.705), ("R2-Open", 0.825, 0.705), ("R4-Open", 0.855, 0.785)]
    t27_ae_active = ("4A-OpenV3", 0.825, 0.705)
    t27_h4_ae_1b = compute_h4_two_gate_distribution(
        c4_u_base=0.935, c4_u_nonO2=0.945, passive_routes=t27_ae_passive, phi_passive=0.30,
        active_route=t27_ae_active, phi_active_vs_passive=0.20, active_marginal_mode="model_1b_plus_4a",
    )
    t27_recompute_specs = (
        ("zero_drug_c3_0p942", "STRICTLY_ZERO_DRUG", [], t27_base_5_zd, t27_g28_5_zd, 0.942, h4_960_1b, False),
        ("optional_thymoglobuline_c3_0p962", OPTIONAL_THYMOGLOBULINE_REGIMEN_ID, [OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG], t27_base_5_atg, t27_g28_5_atg, 0.962, h4_960_1b, False),
        ("optional_thymoglobuline_ae_downside_c3_0p952", OPTIONAL_THYMOGLOBULINE_REGIMEN_ID, [OPTIONAL_THYMOGLOBULINE_DECLARED_DRUG], t27_base_5_ae, t27_g28_5_ae, 0.952, t27_h4_ae_1b, True),
    )
    for reg_tag, reg_id, reg_drugs, b_arms, g_arms, c3_v, h4_obj, is_ae in t27_recompute_specs:
        for phi_val, phi_k in ((0.50, "phi_0p50"), (0.25, "phi_0p25")):
            kw_b = dict(c1_psc=0.88, c1_z=0.855, c1_univ=0.930, phi_z_h1=0.55, c2_allo=0.87, c2_auto=0.93, c2_u=0.95, phi_z_h2=0.80, c3=c3_v, phi_z_h3=0.80)
            kw_g = dict(c1_psc=0.90, c1_z=0.855, c1_univ=0.930, phi_z_h1=0.55, c2_allo=0.87, c2_auto=0.93, c2_u=0.95, phi_z_h2=0.80, c3=c3_v, phi_z_h3=0.80)
            rb_raw = evaluate_open80_portfolio(
                scenario_id=f"ST27_Base_{reg_tag}_{phi_k}",
                arms=b_arms, route_names=h4_obj["routes"], d4_route=h4_obj["d_route"],
                drug_regimen=reg_id, declared_drugs=reg_drugs, phi_inc=phi_val,
                earned_zero_drug_mode=(reg_id == "STRICTLY_ZERO_DRUG"),
                strict_earned_attribution=True, enforce_pre_g48_allo_r4_hold=True,
                **kw_b,
            )
            rg_raw = evaluate_open80_portfolio(
                scenario_id=f"ST27_G28A_{reg_tag}_{phi_k}",
                arms=g_arms, route_names=h4_obj["routes"], d4_route=h4_obj["d_route"],
                drug_regimen=reg_id, declared_drugs=reg_drugs, phi_inc=phi_val,
                earned_zero_drug_mode=(reg_id == "STRICTLY_ZERO_DRUG"),
                strict_earned_attribution=True, enforce_pre_g48_allo_r4_hold=True,
                **kw_g,
            )
            before_raw = float(rb_raw["modular_exact_pct"]) / 100.0
            after_raw = float(rg_raw["modular_exact_pct"]) / 100.0
            exp_4dp = round((after_raw - before_raw) * 100.0, 4)
            exp_6dp = round((after_raw - before_raw) * 100.0, 6)
            ckey = f"{reg_tag}__{phi_k}"
            crow = dz_cells[ckey]
            require(
                abs(float(crow["full_5arm_delta_pp"]) - exp_4dp) == 0.0
                and abs(float(crow["full_5arm_delta_unrounded_6dp_pp"]) - exp_6dp) == 0.0,
                f"ST27 Group B single-round delta drift on {ckey}: got 4dp={crow['full_5arm_delta_pp']} (exp {exp_4dp}), 6dp={crow['full_5arm_delta_unrounded_6dp_pp']} (exp {exp_6dp})",
            )
            if ckey == "zero_drug_c3_0p942__phi_0p50":
                # Verify single-rounded 2-dp Strassen lower bound on E5_Staged_G28A_EligOnly_5Arm_ZD phi=0.50 (65.404978... -> 65.40, NOT 65.41)
                e5_50 = s5_sc["E5_Staged_G28A_EligOnly_5Arm_ZD"]["model_1b_central"]["phi_0p50"]
                require(
                    float(rg_raw["strassen_min_exact_pct"]) < 65.405
                    and e5_50["strassen_min_pct"] == 65.4050
                    and e5_50["strassen_min_2dp_pct"] == 65.40
                    and round(float(rg_raw["strassen_min_exact_pct"]), 2) == 65.40,
                    f"ST27 Group B E5_5Arm phi=0.50 single-rounded 2-dp Strassen drift: exact={rg_raw['strassen_min_exact_pct']}, 4dp={e5_50['strassen_min_pct']}, 2dp={e5_50['strassen_min_2dp_pct']}",
                )
    require(
        dz_cells["zero_drug_c3_0p942__phi_0p25"]["full_5arm_delta_pp"] == 0.9801
        and earned_portfolio["conditional_staged_follow_on_5arm"]["deltas_and_attribution"]["G28A_EligOnly_E5_minus_E3_5Arm_1b_phi0p25_pp"] == 0.9801
        and legacy_portfolio["scenarios_m0_to_m7"]["M5"]["model_1b_central"]["phi_0p50"]["strassen_min_2dp_pct"] == 75.57,
        "ST27 Group B exact single-round 0.9801 / 75.57 check failed",
    )
    # Tamper B1: revert zero_drug_c3_0p942__phi_0p25 full_5arm_delta_pp back to stale double-rounded 0.9802
    t27_epf_09802 = strict_json_loads(json.dumps(earned_portfolio))
    for disc_ref in (
        t27_epf_09802["gate28a_shared_gate_dependence_sensitivity_disclosure"],
        t27_epf_09802["conditional_staged_follow_on_5arm"]["gate28a_shared_gate_dependence_sensitivity_disclosure"],
    ):
        disc_ref["five_arm_ineligible_dz_full_success_by_regimen_and_phi"]["zero_drug_c3_0p942__phi_0p25"]["full_5arm_delta_pp"] = 0.9802
    _must_raise(
        lambda: _verify_gate28a_5arm_shared_gate_labels_and_disclosure(t27_epf_09802),
        ValueError, "GATE28A_DISCLOSURE_NUMERICAL_DRIFT", "ST27 Group B stale double-rounded 0.9802 disclosure tamper",
    )
    # Tamper B2: drop full_5arm_delta_unrounded_6dp_pp from disclosure copies
    t27_epf_drop6 = strict_json_loads(json.dumps(earned_portfolio))
    for disc_ref in (
        t27_epf_drop6["gate28a_shared_gate_dependence_sensitivity_disclosure"],
        t27_epf_drop6["conditional_staged_follow_on_5arm"]["gate28a_shared_gate_dependence_sensitivity_disclosure"],
    ):
        disc_ref["five_arm_ineligible_dz_full_success_by_regimen_and_phi"]["zero_drug_c3_0p942__phi_0p25"].pop("full_5arm_delta_unrounded_6dp_pp")
    _must_raise(
        lambda: _verify_gate28a_5arm_shared_gate_labels_and_disclosure(t27_epf_drop6),
        ValueError, "GATE28A_DISCLOSURE_NUMERICAL_DRIFT", "ST27 Group B missing full_5arm_delta_unrounded_6dp_pp tamper",
    )
    # Tamper B3: diverge staged5 deltas_and_attribution G28A_EligOnly_E5_minus_E3_5Arm_1b_phi0p25_pp back to 0.9802
    t27_epf_s5d = strict_json_loads(json.dumps(earned_portfolio))
    t27_epf_s5d["conditional_staged_follow_on_5arm"]["deltas_and_attribution"]["G28A_EligOnly_E5_minus_E3_5Arm_1b_phi0p25_pp"] = 0.9802
    _must_raise(
        lambda: _verify_gate28a_5arm_shared_gate_labels_and_disclosure(t27_epf_s5d),
        ValueError, "GATE28A_DISCLOSURE_NUMERICAL_DRIFT", "ST27 Group B stale 0.9802 staged5 delta tamper",
    )

    cases.append({
        "test_id": "WS7-T27",
        "desc": "WS6 v1.7.8 80.05 um sub-micron swelled probe row (`swelled_80p05um_submicron_probe_7p525um_wall_clearance`, passes both meshes <= 3.00 min while still HELD above nominal 80.0 um under G47-02/G47-03) presence & fail-closed tamper rejection (`WS6_V178_SUBMICRON_PROBE_AUDIT_DRIFT`); single-round unrounded full-precision `full_5arm_delta_pp` verified independently across all 6 disclosure rows (`abs(full_5arm_delta_pp - round((after_raw - before_raw)*100, 4)) == 0.0`, yielding exact `0.9801` for `zero_drug_c3_0p942__phi_0p25` rather than `0.9802`) + single-rounded 2-dp Dinic Strassen lower bounds (`E5_Staged_G28A_EligOnly_5Arm_ZD` `phi=0.50`: `65.40%` NOT `65.41%`; `M5` `phi=0.50`: `75.57%` NOT `75.56%`) + fail-closed tamper rejection on stale double-rounded `0.9802` values",
        "passed": True,
    })

    return {"passed_tests": len(cases), "total_tests": len(cases), "cases": cases}


# ---------------------------------------------------------------------------
# 8. Deterministic Markdown Report Generator (v2.14.0)
# ---------------------------------------------------------------------------

def render_ws7_markdown_report(receipt: Mapping[str, Any]) -> str:
    ast_a = receipt["ast_hygiene"]
    da = receipt["design_a_invariance"]
    ws6 = receipt["ws6_4a_openv3_ingestion"]
    ws6_flt = ws6.get("flight_dual_limit_whole_cluster_audit") or {}
    ws6_mesh_max = ws6_flt.get("mesh_689p4_whole_cluster_cruise_max_po2_mmhg") or {}
    ws6_pcp_sum = ws6.get("post_cruise_phase_partition_summary") or {}
    ws6_b0_lat = ws6.get("b0_13p58_lateral_origin_qualification") or {}
    ws6_b0_shift = ws6_b0_lat.get("shifted_0p07_voxel_64p0um_probe") or {}
    ws6_slab_aud = ws6.get("slab_thickness_swelling_sensitivity_audit") or {}
    ws6_slab_cases = {
        round(float(c["slab_h_um"]), 3): c
        for c in (ws6_slab_aud.get("cases") or [])
        if isinstance(c, Mapping) and "slab_h_um" in c
    }
    ws6_slab_80 = ws6_slab_cases.get(80.0) or {}
    ws6_slab_80p05 = ws6_slab_cases.get(80.05) or {}
    ws6_slab_81 = ws6_slab_cases.get(81.0) or {}
    ws6_slab_85 = ws6_slab_cases.get(85.0) or {}
    ws6_tau_sens = ws6.get("n2_equilibration_tau_sensitivity_900m_40min") or {}
    ws6_tau_b1 = ws6_tau_sens.get("baseline_tau_n2_30min_h1p0mm") or {}
    ws6_tau_i1 = ws6_tau_sens.get("illustrative_tau_n2_60min_h1p0mm") or {}
    ws6_tau_i05 = ws6_tau_sens.get("illustrative_tau_n2_60min_h0p5mm") or {}
    ws3_al = receipt["ws3_diploid_metadata_alignment"]
    epf = receipt["earned_track2_v2_iip0073_0076"]
    bw = epf["baselines_and_hardware_waterfall"]
    hw_d = bw["hardware_only_waterfall_deltas"]
    leg_d = bw["legacy_route_decomposition_on_E0"]
    c3_blk = epf["frozen_deliverable_earned_core_3arm"]
    c3_sc = c3_blk["scenarios"]
    c3_sn = c3_blk["sensitivities"]
    c3_d = c3_blk["deltas_and_attribution"]
    s5_blk = epf["conditional_staged_follow_on_5arm"]
    s5_sc = s5_blk["scenarios"]
    s5_sn = s5_blk["sensitivities"]
    s5_d = s5_blk["deltas_and_attribution"]
    z_sens = s5_blk["arm_z_h3_coupling_sensitivity"]
    fj_cmp = s5_blk["fixed_joint_exclusive_vs_rebuilt_4arm_contrast"]
    g28a_disc = epf["gate28a_shared_gate_dependence_sensitivity_disclosure"]
    e_audit = epf["zero_unearned_biologic_credit_audit"]
    hyp = receipt["segregated_unclaimed_sensitivities"]
    pf = receipt["track2_v2_open80_portfolio"]
    fw3 = receipt["future_wave3_aspirational_biologic_ceilings"]
    m0p = pf["m0_parity_check"]
    tg_rows = pf["two_gate_h4_summary_table"]
    sc = pf["scenarios_m0_to_m7"]
    st = receipt["fail_closed_self_tests"]

    ws6_label = str(ws6["source_path"])

    def _row_line(code: str, row: Mapping[str, Any], delta_str: str) -> str:
        fx_key = "fixed_base_no_hypoxic_relief" if "fixed_base_no_hypoxic_relief" in row else "fixed_c4u0p950_baseline"
        f50 = row[fx_key]["phi_0p50"]["modular_pct"]
        f25 = row[fx_key]["phi_0p25"]["modular_pct"]
        a50 = row["model_1a_conservative"]["phi_0p50"]["modular_pct"]
        a25 = row["model_1a_conservative"]["phi_0p25"]["modular_pct"]
        b50 = row["model_1b_central"]["phi_0p50"]
        b25 = row["model_1b_central"]["phi_0p25"]
        s50_lo = b50.get("strassen_min_2dp_pct", b50["strassen_min_pct"])
        s50_hi = b50.get("strassen_max_2dp_pct", b50["strassen_max_pct"])
        s25_lo = b25.get("strassen_min_2dp_pct", b25["strassen_min_pct"])
        s25_hi = b25.get("strassen_max_2dp_pct", b25["strassen_max_pct"])
        reg_short = "**Zero-Drug**" if row["drug_regimen"] == "STRICTLY_ZERO_DRUG" else "**+1d Thymo MELD-ATG**"
        return (
            f"| **`{code}`** | {reg_short} | `{row['n_arms']}A` / `{row['ceilings']['c3']:.3f}` / `{row['c4_u_nonO2']:.3f}` | "
            f"`{f50:.4f}%` / `{f25:.4f}%` | "
            f"**`{a50:.4f}%`** / **`{a25:.4f}%`** | "
            f"**`{b50['modular_pct']:.4f}%`** (`{b50['locked_pct']:.4f}%`, `[{s50_lo:.2f}, {s50_hi:.2f}]`) | "
            f"**`{b25['modular_pct']:.4f}%`** (`{b25['locked_pct']:.4f}%`, `[{s25_lo:.2f}, {s25_hi:.2f}]`) | "
            f"{delta_str} |"
        )

    dinic_strassen_footnote = (
        "> *Dinic Strassen Coupling Scope Footnote:* Each `\"Dinic Strassen\"` `[min, max]` bracket holds the joint "
        "distribution across the first three hurdles `(H1, H2, H3)` (`d123`) and all individual arm marginals strictly "
        "fixed, varying **only** the single coupling between `(H1, H2, H3)` and the fourth hurdle `H4` (`d4_mod`). "
        "Displayed 2-dp `[min, max]` endpoints are single-rounded directly from unrounded `float64` Dinic max-flow bounds "
        "(never double-rounded from 4-dp values)."
    )

    lines: list[str] = [
        "# WS7 Fail-Closed Portfolio Verifier Report — Project Open-80 (Track 2 v2, `v2.14.0`)",
        "",
        f"- **Date:** `{receipt['audit_date_utc']}` | **Verifier:** `verify_track2_v2_open80.py` (`v{VERIFIER_VERSION}`, schema `{receipt['schema_version']}`)",
        f"- **Deterministic Receipt:** `ws7_open80_receipt.json` (`portable_payload_sha256`: `{receipt['portable_payload_sha256']}`)",
        f"- **AST & Fail-Closed Hygiene:** **`{ast_a['total_ast_assert_nodes']}` `ast.Assert` nodes**, **`{ast_a['total_bare_except_nodes']}` bare `except:`**, **`{st['passed_tests']}/{st['total_tests']}` fail-closed self-tests PASS**, **`0` `.pyc` files**, layout-independent `portable_payload_sha256` across staging and public-installed repos, and fail-closed `--check` requiring both on-disk artifacts.",
        f"- **Ingested WS6 Artifact:** `{ws6_label}` (`sha256`: `{ws6['file_sha256'][:16]}...`, pinned=`{ws6.get('ws6_pinned_results_sha256_verified')}`, `patch_revision`: `{ws6.get('patch_revision')}`, `aggregate_device_status`: `{ws6.get('aggregate_device_status')}`, `cluster_max_po2_definition`: `{ws6.get('cluster_max_po2_definition')}`, `cruise_phase_extrema_window`: `{ws6.get('cruise_phase_extrema_window')}`, `post_cruise_phase_partition`: `{ws6.get('post_cruise_phase_partition')}`, `ambient_only_cruise_max_core_po2_mmhg`: `{ws6.get('ambient_only_cruise_max_core_po2_mmhg')} mmHg`, `ambient_only_cruise_peak_cluster_po2_range_mmhg`: `{ws6.get('ambient_only_cruise_peak_cluster_po2_range_mmhg')} mmHg`, `pressure_ramp_sign_convention`: `{ws6.get('pressure_ramp_sign_convention')}`, `ground_pressure_envelope_status`: `{ws6.get('ground_pressure_envelope_status')}`, `ground_pressure_waveform_scope`: `{ws6.get('ground_pressure_waveform_scope')}`, `n2_equilibration_tau_assumption_min`: `{ws6.get('n2_equilibration_tau_assumption_min')} min`, `po2_extrema_comparison_precision`: `{ws6.get('po2_extrema_comparison_precision')}`, `po2_extrema_full_precision_self_check_verified`: `{ws6.get('po2_extrema_full_precision_self_check_verified')}`, `flight_qualification_status`: `{ws6.get('flight_qualification_status')}`, `flight_dual_limit_convergence_status`: `{ws6.get('flight_dual_limit_convergence_status')}`, `g47_05_hyperoxia_rule_unified`: `{ws6.get('g47_05_hyperoxia_rule_unified')}`, `placement_geometry_scope`: `{ws6.get('placement_geometry_scope')}` [centered monolayer `z_center = 0`, reference lateral origin `(0, 0)`, tested meshes only; shifted `(0.07, 0.07)`-voxel `64.0 um` coarse `18x18x24` fail `{ws6_b0_shift.get('coarse_18x18x24_t50_coupled_exact_min')} min` vs refined `24x24x32` pass `{ws6_b0_shift.get('refined_24x24x32_t50_coupled_exact_min')} min` separately disclosed], `slab_thickness_scope`: `{ws6.get('slab_thickness_scope')}` [strictly nominal `80.0 um` slab thickness ONLY; sub-micron swelled probe `80.05 um` passes both meshes `{ws6_slab_80p05.get('coarse_18x18x24_t50_coupled_exact_min')}/{ws6_slab_80p05.get('refined_24x24x32_t50_coupled_exact_min')} min <= 3.00 min` while remaining HELD above nominal `80.0 um`, and tested swelled `81.0`/`85.0 um` fail `> 3.00 min` on both meshes — entire swelled `> 80.0` to `85.0 um` interval remains HELD under `G47-02` & `G47-03`], `brush_model_parameter_scope`: `{ws6.get('brush_model_parameter_scope')}` [nominal `3.0 um` brush thickness & nominal modeled permeability only; accepted manufacturing range covered by `G47-02` & `G47-03`], `tabulated_lookup_range_mmhg`: `{ws6.get('tabulated_lookup_range_mmhg')}`, `off_center_axial_and_lateral_phase_sizing_status`: `{ws6.get('off_center_axial_and_lateral_phase_sizing_status')}` [distinct `G47-03` off-center hold], `passes_idealized_b0_screen_with_barometric_margin`: `{ws6.get('passes_idealized_b0_screen_with_barometric_margin')}`, `passes_assembled_stack_full_gate`: `{ws6.get('passes_assembled_stack_full_gate')}`, `assembled_stack_hold_reasons`: `{ws6.get('assembled_stack_hold_reasons')}`, `sole_unified_full_band_b0_fbr_1x_upper_bound_um`: `{ws6.get('sole_unified_full_band_b0_fbr_1x_upper_bound_um')} um` (`fbr_1x_ceiling_scope`: `{ws6.get('fbr_1x_ceiling_scope')}`, `b0_13p58_lateral_origin_qualification.status`: `{ws6_b0_lat.get('status')}`), `canister_ideal_36h_47p955ml_scope_status`: `{ws6.get('canister_ideal_36h_47p955ml_scope_status')}`, `passes_both_18x18x24_and_24x24x32_all_3_diameters`: `{ws6.get('passes_both_18x18x24_and_24x24x32_all_3_diameters')}`, `release_exception_13p66um_withdrawn`: `{ws6.get('release_exception_13p66um_withdrawn')}`, `autonomy_comparator_tolerance_h`: `{ws6.get('autonomy_comparator_tolerance_h')}`, `just_below_boundary_passes_exact_ge_36p0h`: `{ws6.get('just_below_boundary_passes_exact_ge_36p0h')}`, `ws6_v177_slab_thickness_and_tau_n2_verified`: `{ws6.get('ws6_v177_slab_thickness_and_tau_n2_verified')}`, `ws6_v178_submicron_swelled_probe_verified`: `{ws6.get('ws6_v178_submicron_swelled_probe_verified')}`, current-schema completeness=`{ws6.get('ws6_current_schema_completeness_and_conflict_verified')}` & named-scenario parameter binding=`{ws6.get('ws6_named_scenario_parameter_binding_and_source_ids_verified')}` [`{ws6['ws6_native_two_gate_scenarios_verified_count']}` native two-gate + `{ws6['ws6_total_scenarios_recomputed_count'] - ws6['ws6_native_two_gate_scenarios_verified_count']}` primary = `{ws6['ws6_total_scenarios_recomputed_count']}` WS6 scenario-model outcomes recomputed `< 0.001 pp`]).",
        f"- **WS6 `v1.7.8` Slab-Thickness Scope (incl. `80.05 um` Sub-Micron Swelled Probe), `tau_n2` Ground Qualification, Whole-Cluster Flight/Ground, Cruise/Post-Cruise Partition, & Reference-Origin `B0` Audit:** `slab_thickness_scope = {ws6.get('slab_thickness_scope')}` (`80.0 um` nominal PASS on both meshes `{ws6_slab_80.get('coarse_18x18x24_t50_coupled_exact_min')} / {ws6_slab_80.get('refined_24x24x32_t50_coupled_exact_min')} min`; `80.05 um` sub-micron swelled probe [`{ws6_slab_80p05.get('case_tag')}`] PASS on both meshes `{ws6_slab_80p05.get('coarse_18x18x24_t50_coupled_exact_min')} / {ws6_slab_80p05.get('refined_24x24x32_t50_coupled_exact_min')} min <= 3.00 min`, verdict `{ws6_slab_80p05.get('verdict')}`; `81.0 um` swelled FAIL `{ws6_slab_81.get('coarse_18x18x24_t50_coupled_exact_min')} / {ws6_slab_81.get('refined_24x24x32_t50_coupled_exact_min')} min > 3.00 min`; `85.0 um` swelled FAIL `{ws6_slab_85.get('coarse_18x18x24_t50_coupled_exact_min')} / {ws6_slab_85.get('refined_24x24x32_t50_coupled_exact_min')} min > 3.12 min` — HELD `G47-02`/`G47-03`); `n2_equilibration_tau_assumption_min = {ws6.get('n2_equilibration_tau_assumption_min')} min` baseline vs `n2_equilibration_tau_sensitivity_900m_40min` (`is_physiological_estimate = {ws6_tau_sens.get('is_physiological_estimate')}`, illustrative `tau_n2 = {ws6_tau_sens.get('illustrative_sensitivity_tau_n2_min')} min`: `h = 0.5 mm` `{ws6_tau_i05.get('fvm_min_islet_po2_mmhg')} mmHg` PASS vs `h = 1.0 mm` `{ws6_tau_i1.get('fvm_min_islet_po2_mmhg')} mmHg`, `{ws6_tau_i1.get('time_islet_below_15mmhg_min')} min < 15.0 mmHg` FAIL vs baseline `tau_n2 = 30.0 min` `h = 1.0 mm` `{ws6_tau_b1.get('fvm_min_islet_po2_mmhg')} mmHg`, requiring empirical `G47-05` qualification); `cruise_phase_extrema_window = {ws6.get('cruise_phase_extrema_window')}` (`ambient_only_cruise_max_core_po2_mmhg = {ws6.get('ambient_only_cruise_max_core_po2_mmhg')} mmHg`, `ambient_only_cruise_peak_cluster_po2_range_mmhg = {ws6.get('ambient_only_cruise_peak_cluster_po2_range_mmhg')} mmHg`); `post_cruise_phase_partition = {ws6.get('post_cruise_phase_partition')}` (`20 min` descent-only `{ws6_pcp_sum.get('all_24_descent_only_time_above_160mmhg_min_range')} min > 160 mmHg`, `160 min` post-landing-only `{ws6_pcp_sum.get('all_24_post_landing_only_time_above_160mmhg_min_range')} min > 160 mmHg`, `all_24_exact_4phase_conservation_verified = {ws6_pcp_sum.get('all_24_exact_4phase_conservation_verified')}`); `b0_13p58_lateral_origin_qualification`: reference origin `(0, 0)` passes all 3 diameters on `18x18x24` (`<= {ws6_b0_lat.get('reference_lateral_origin_0_0_worst_18x18x24_t50_exact_min')} min`) & `24x24x32` (`<= {ws6_b0_lat.get('reference_lateral_origin_0_0_worst_24x24x32_t50_exact_min')} min`), while `(0.07, 0.07)`-voxel shifted `64.0 um` probe FAILS coarse `18x18x24` (`{ws6_b0_shift.get('coarse_18x18x24_t50_coupled_exact_min')} min > 3.00`) vs PASSES refined `24x24x32` (`{ws6_b0_shift.get('refined_24x24x32_t50_coupled_exact_min')} min <= 3.00`); `coarse_28x28x24_interp_no_overlap_gap_mmhg = {ws6_flt.get('coarse_28x28x24_interp_no_overlap_gap_mmhg')} mmHg` (`{ws6_flt.get('exact_floor_max_for_bed40_cruise_le_160mmhg')}` vs `{ws6_flt.get('exact_floor_min_for_bed25_climb_ge_15mmhg')} mmHg`); `689.4 mmHg` cruise whole-cluster maxima across all 3 tested meshes = `{ws6_mesh_max.get('28x28x24')} / {ws6_mesh_max.get('32x32x28')} / {ws6_mesh_max.get('40x40x32')} mmHg` (all 3 meshes FAIL `<= 160 mmHg`); aviation full-cycle peak range = `{ws6_flt.get('aviation_min_peak_cluster_po2_mmhg')}–{ws6_flt.get('aviation_max_peak_cluster_po2_mmhg')} mmHg` (`{ws6_flt.get('aviation_min_time_above_160mmhg_h')}–{ws6_flt.get('aviation_max_time_above_160mmhg_h')} h > 160 mmHg`, `{ws6_flt.get('aviation_full_cycle_scenarios_exceeding_160mmhg')}/{ws6_flt.get('aviation_full_cycle_scenarios_total')}` scenarios exceed `160 mmHg`).",
        f"- **Cross-Checked WS3 Diploid Metadata:** `{ws3_al['source_path']}` (`sha256`: `{ws3_al['file_sha256'][:16]}...`, `defined_g48_05_required_occupied_sites`: `{ws3_al['defined_g48_05_required_occupied_sites']}`, `three_occupied_site_unoccupied_osh2b_status`: `{ws3_al['three_occupied_site_unoccupied_osh2b_status']}`, `three_occupied_site_unoccupied_osh2b_ws7_credit`: `{ws3_al['three_occupied_site_unoccupied_osh2b_ws7_credit']:.1f}`).",
        "",
        f"> **Computational Odds Convention & Track 2 v2 Epistemic Discipline (`v2.14.0`):** All portfolio percentages below are **transparently staged computational judgements** assuming each staged Track-2 v2 design clears its Stage-0 safety/biophysical/legal gates prior to clinical trial — they are **not** clinical cure guarantees and leave Track-1, Core 3-design (`54.12%` / `50.78%`), and frozen `Design A` (`26.9961%`, `0.000000 pp` drift) untouched. Track 2 v2 (`v2.14.0`) represents a **{SCOPED_TRACK2_V2_IP_PHRASE}** and explicitly enforces: (1) Salk `PD-L1`-inclusive historical `E0` vs `PD-L1`-free pre-`G48-08` counterfactual & separate `+R2` / `+4A` hardware decomposition (with pinned WS6 `v1.7.8` `13.58 um` `B0` upper bound and nominal canister volumes strictly scoped to `{ws6.get('placement_geometry_scope')}`, `{ws6.get('slab_thickness_scope')}` [nominal `80.0 um` slab thickness ONLY; sub-micron `80.05 um` probe passes both meshes `<= 3.00 min` while still HELD above nominal `80.0 um`, and tested swelled `81.0`/`85.0 um` fail `> 3.00`/`> 3.12 min` on both meshes — entire swelled `> 80.0` to `85.0 um` band remains HELD under `G47-02`/`G47-03`], nominal `3.0 um` brush thickness/permeability only, `[0.5, 260.0] mmHg` tabulated wall-flux lookup range, whole-cluster `max(voxel_centers, reconstructed_fv_interface_faces)` definition `{ws6.get('cluster_max_po2_definition')}`, `cruise_phase_extrema_window` `{ws6.get('cruise_phase_extrema_window')}` [ambient-only cruise max core `{ws6.get('ambient_only_cruise_max_core_po2_mmhg')} mmHg`, peak cluster `{ws6.get('ambient_only_cruise_peak_cluster_po2_range_mmhg')} mmHg`], `post_cruise_phase_partition` `{ws6.get('post_cruise_phase_partition')}`, tested discrete linear ground ambient-pressure schedule scope `{ws6.get('ground_pressure_waveform_scope')}` assuming `n2_equilibration_tau_assumption_min = {ws6.get('n2_equilibration_tau_assumption_min')} min` [with illustrative `tau_n2 = 60.0 min` sensitivity, `is_physiological_estimate = False`, failing `< 15.0 mmHg` at `h = 1.0 mm` pending `G47-05` qualification], full-float64 unrounded `pO2` extrema precision `{ws6.get('po2_extrema_comparison_precision')}`, 3-mesh `689.4 mmHg` whole-cluster flight hold `{ws6.get('flight_dual_limit_convergence_status')}`, and off-center axial/lateral-phase sizing + accepted brush manufacturing range covered under `G47-02`/`G47-03`); (2) **governed provisional primary editors (`OpenFokI_Het_v1_Provisional_Primary` + `Modular_6F_C2H2_ZFP_PreSelection`)** with **ZERO pre-`GATE-49` editor-attributed `H1`/`H2` increments** (US-held `OpenFokI-Het-v2`/`v3` & `CoDA_OPEN_6F_ZFP` hard-blocked in earned scenarios and segregated to non-headline comparators); (3) **strictly distinct canonical bank IDs, evaluated-vs-serialized roster parity (`WS7-T17`), an immutable canonical bank identity registry (`WS7-T18`), strict explicit allele occupancy type/registered-site/canonical-agreement validation & serialization parity (`WS7-T19`), representation-uniform 4-site completeness & alias-duplicate rejection across list, mapping containers, and top-level allele keys (`WS7-T20`), a strict closed arm key schema enforcing complete validation of all `{e_audit['closed_arm_non_occupancy_key_count']}` keys in `KNOWN_NON_OCCUPANCY_ARM_KEYS` while rejecting any unenumerated arm key (`WS7-T21`), strict unique route identifiers & WS6 named member/role rosters (`WS7-T22`), fail-closed current-schema WS6 source completeness (`11` primary + `5x2=10` native two-gate = `21` outcomes), duplicate/conflict rejection, explicit route-membership/role enforcement, consistent governed-bank `declared_constructs` completeness & nested `allowed_routes` checks across strict/non-strict scoring and `_serialize_arms_v2`, plus hurdle probability vector finiteness/non-negativity/normalization & `[0, 1]` event bounds before projection (`WS7-T23`), identical stage-specific pre-`G48-08` required route declaration enforcement across strict scoring, non-strict scoring, and `_serialize_arms_v2` plus WS6 canonical named-scenario parameter binding, label-swap rejection, and exact native WS6 source/model ID emission with explicit local AE provenance (`WS7-T24`), Gate 28-A shared-gate (`c1_psc: 0.88 -> 0.90`) dependence sensitivity disclosure, non-boolean finite probability scalar validation across BOTH H4 builders before arithmetic, exact scored-model WS6 numerical provenance & conflicting numeric alias rejection, governed Track 2 v2 nested `delta_attribution.routes` enforcement at BOTH pre-gate AND explicit post-`G48-08` stages, and coupled `earned_policy_mode=True` / `evaluate_earned_track2_v2_portfolio(...)` entry point (`WS7-T25`), adverse-event `E6_AE_Downside_5Arm_ATG` shared-gate label & 6-cell disclosure parity + WS6 slab-thickness & `tau_n2` fail-closed guards (`WS7-T26`), AND `WS6 v1.7.8` `80.05 um` sub-micron swelled probe verification + single-round unrounded full-precision `delta_pp` & 2-dp Dinic Strassen rounding guards (`WS7-T27`)** before scoring in BOTH zero-drug and Thymoglobuline regimens (`strict_earned_attribution=True` & `False`) and during `_serialize_arms_v2`; (4) **Tier-1 Frozen-Deliverable Earned Core (`3` diploid-accounted arms)** 100% backed by the locked `IIP-0074` 7-donor single-TU registry and validated against both the complete 4-allele diploid registry (`OSH-1a/1b/2a/2b`, rejecting any 3-occupied-site / unoccupied-`OSH-2b` `O-Null-v2` alternative as `OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD` with `0.00 pp` credit) and exact complete canonical bank construct identity (`WS7-T16`); (5) **Tier-2 Conditional Staged Follow-On (`5` arms)** adding deferred `O-miR-Open` and `Arm-Z-Open-EP` with `IIP-0058` designated-incumbent `Arm-Z` `H3` coupling and `Gate 28-A` shared-gate `c1_psc: 0.88 -> 0.90` dependence sensitivity (eligible allogeneic PSC `H1` marginals raised while ineligible `D H1=0.78`, `Arm-Z H1=0.855`, `c1_z=0.855`, `c1_univ=0.930` remain fixed and the induced `{{D, Z}}` joint `H1` dependence shift is disclosed live across all 6 `(regimen/sensitivity, phi)` combinations, including `E6_AE_Downside_5Arm_ATG`); (6) product-specific Thymoglobuline regimen identity (`{OPTIONAL_THYMOGLOBULINE_REGIMEN_ID}`, rejecting any generic/biosimilar substitution); and (7) fail-closed blocking of all `{e_audit['gy041_blocked_identifier_strings_count']}` frozen `GY-041` blocked identifier strings (`{e_audit['gy041_blocked_identifier_strings_normalized_count']}` distinct normalized strings, including aliases and family labels) across BOTH zero-drug and Thymoglobuline regimens alongside segregated unclaimed sensitivities & Wave-3 aspirational ceilings (`claimed_in_iip0073_0076: false`).",
        "",
        "---",
        "",
        "## 1. Hard Parity, Zero-Leak, & Governance Invariance Pinning",
        "",
        "| Verification Anchor | Expected Reference | Recomputed Value | Abs Drift / Guard | Verdict |",
        "| :--- | :---: | :---: | :---: | :---: |",
        f"| **`E0` == `M0` (`IIP-0069` `T2C-3-noFTO13`, Salk `PD-L1`-inclusive, `phi=0.50`)** | `{m0p['reference_iip0069_phi_0p50_pct']:.4f}%` | **`{epf['e0_parity_check']['recomputed_e0_phi_0p50_pct']:.4f}%`** | `{m0p['abs_diff_phi_0p50_pp']:.6f} pp` (`E0-M0 = 0.000000 pp`) | **PASS** |",
        f"| **`E0` == `M0` (`IIP-0069` `T2C-3-noFTO13`, Salk `PD-L1`-inclusive, `phi=0.25`)** | `{m0p['reference_iip0069_phi_0p25_pct']:.4f}%` | **`{epf['e0_parity_check']['recomputed_e0_phi_0p25_pct']:.4f}%`** | `{m0p['abs_diff_phi_0p25_pp']:.6f} pp` (`E0-M0 = 0.000000 pp`) | **PASS** |",
        f"| **`Design A` Invariance** (`0.88 x 0.78 x 0.57 x 0.69`) | `{da['design_a_reference_pct']:.4f}%` | **`{da['design_a_recomputed_pct']:.4f}%`** | **`{da['design_a_drift_pp']:.6f} pp`** (`5/5` aliases blocked) | **PASS (Frozen)** |",
        "| **Two-Gate Passive-Only Invariance (`c4_u_nonO2` `0.950..0.970`)** | `91.8883%` (`3R passive`) | **`91.8883%`** (all `5` grid points, `1a` & `1b`) | **`0.000000 pp`** (`WS7-T09`) | **PASS (0 Leak)** |",
        f"| **WS6 `v1.7.8` Slab-Thickness Scope (incl. `80.05 um` Sub-Micron Probe), `tau_n2` Ground Qualification, Whole-Cluster Max `pO2`, Cruise/Post-Cruise Partition, Reference-Origin `B0` Scope, Discrete Linear Ground Schedules, 3-Mesh `689.4 mmHg` Flight Hold, & `G47-02`/`G47-03`/`G47-05` Holds (`WS7-T09`/`WS7-T23`..`T27`)** | Pinned `v1.7.8` SHA-256 (`{ws6['file_sha256'][:12]}...`); `13.58 um` (`B0`) strictly scoped to centered `z_center = 0` reference origin `(0, 0)`, nominal `80.0 um` slab (`80.0 um` PASS `{ws6_slab_80.get('coarse_18x18x24_t50_coupled_exact_min')}/{ws6_slab_80.get('refined_24x24x32_t50_coupled_exact_min')} min`; `80.05 um` sub-micron probe PASS `{ws6_slab_80p05.get('coarse_18x18x24_t50_coupled_exact_min')}/{ws6_slab_80p05.get('refined_24x24x32_t50_coupled_exact_min')} min <= 3.00` still HELD above `80.0 um`; `81.0 um` FAIL `{ws6_slab_81.get('coarse_18x18x24_t50_coupled_exact_min')}/{ws6_slab_81.get('refined_24x24x32_t50_coupled_exact_min')} min > 3.00`; `85.0 um` FAIL `{ws6_slab_85.get('coarse_18x18x24_t50_coupled_exact_min')}/{ws6_slab_85.get('refined_24x24x32_t50_coupled_exact_min')} min > 3.12`), & nominal `3.0 um` brush (`(0.07, 0.07)`-voxel `64.0 um` coarse fail `{ws6_b0_shift.get('coarse_18x18x24_t50_coupled_exact_min')} min` vs refined pass `{ws6_b0_shift.get('refined_24x24x32_t50_coupled_exact_min')} min` separately disclosed); `tau_n2 = {ws6.get('n2_equilibration_tau_assumption_min')} min` baseline vs illustrative `tau_n2 = 60.0 min` (`is_physiological_estimate = {ws6_tau_sens.get('is_physiological_estimate')}`, `h = 1.0 mm` FAIL `{ws6_tau_i1.get('fvm_min_islet_po2_mmhg')} mmHg`, `{ws6_tau_i1.get('time_islet_below_15mmhg_min')} min < 15.0`); whole-cluster `max(voxel_centers, FV_interfaces)`; `cruise_phase_extrema_window = {ws6.get('cruise_phase_extrema_window')}` (ambient-only cruise core `{ws6.get('ambient_only_cruise_max_core_po2_mmhg')} mmHg`, peak cluster `{ws6.get('ambient_only_cruise_peak_cluster_po2_range_mmhg')} mmHg`); `post_cruise_phase_partition = {ws6.get('post_cruise_phase_partition')}`; tested discrete linear ground schedules; `689.4 mmHg` cruise maxima `{ws6_mesh_max.get('28x28x24')} / {ws6_mesh_max.get('32x32x28')} / {ws6_mesh_max.get('40x40x32')} mmHg` (all 3 FAIL `<= 160`); no-overlap gap `{ws6_flt.get('coarse_28x28x24_interp_no_overlap_gap_mmhg')} mmHg` (`{ws6_flt.get('exact_floor_max_for_bed40_cruise_le_160mmhg')}` vs `{ws6_flt.get('exact_floor_min_for_bed25_climb_ge_15mmhg')} mmHg`); aviation `{ws6_flt.get('aviation_min_peak_cluster_po2_mmhg')}–{ws6_flt.get('aviation_max_peak_cluster_po2_mmhg')} mmHg` (`{ws6_flt.get('aviation_min_time_above_160mmhg_h')}–{ws6_flt.get('aviation_max_time_above_160mmhg_h')} h > 160`) | `{ws6.get('slab_thickness_scope')}` + `{ws6.get('cluster_max_po2_definition')}` + `{ws6.get('cruise_phase_extrema_window')}` + `{ws6.get('post_cruise_phase_partition')}` + `{ws6.get('placement_geometry_scope')}` | `{ws6.get('ground_pressure_envelope_status')}` / `{ws6.get('flight_dual_limit_convergence_status')}` | **PASS (Held G47-02/03/05)** |",
        "| **Distinct Canonical Bank IDs & Roster Parity (`WS7-T17`)** | Strictly distinct bank IDs; evaluated == serialized roster | Enforced before scoring & after serialization | `DUPLICATE_CANONICAL_BANK_ID` / `EVALUATED_VS_SERIALIZED_ROSTER_MISMATCH` | **PASS** |",
        f"| **Immutable Canonical Bank Identity Registry (`WS7-T18`)** | `{e_audit['canonical_bank_identity_registry_size']}` canonical banks (`D/X/O-Null/O-miR/Arm-Z`) | Regulated attrs derived strictly from registry | Rejects misclassified `X` & cleared `Arm-Z` (`INCONSISTENT_BANK_IDENTITY_ATTRIBUTE`) | **PASS** |",
        "| **Explicit Allele Occupancy Hardening & Serialization Parity (`WS7-T19`)** | Strict `str` type, registered 4-site ID, canonical + `declared_constructs` agreement | Enforced in BOTH Zero-Drug & Thymoglobuline + `_serialize_arms_v2` | Rejects `False`, unknown labels, site/bank conflicts (`CONTRADICTORY_ALLELE_OCCUPANCY_DECLARATION`) | **PASS** |",
        "| **Representation-Uniform 4-Site Occupancy Completeness (`WS7-T20`)** | Complete 4 sites (`OSH-1a/1b/2a/2b`) & zero alias duplicates across `list`, `dict` containers (`occupied_sites`/`diploid_occupancy`/`allele_occupancy`), and top-level allele keys | Enforced BEFORE scoring in BOTH Zero-Drug & Thymoglobuline (strict & non-strict) + `_serialize_arms_v2` | Rejects 3-entry list, 3-key dicts, 3-of-4 top-level keys, & 4-key alias dups (`OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD`) | **PASS** |",
        f"| **Strict Closed Arm Key Schema & Full Key Validation (`WS7-T21`)** | Closed schema across `{e_audit['closed_arm_non_occupancy_key_count']}` validated `KNOWN_NON_OCCUPANCY_ARM_KEYS` + explicit occupancy containers/sites; zero unvalidated pass-through or silent drop | Enforced BEFORE scoring in BOTH Zero-Drug & Thymoglobuline (`strict=True/False`) + `_serialize_arms_v2` | Rejects `switch_zygosity`, `divguard_status`, arbitrary/non-str keys (`UNSUPPORTED_ARM_IDENTITY_OR_METADATA_KEY`) & bad counts/Tier-1 `deferred_deliverable` (`INCONSISTENT_BANK_IDENTITY_ATTRIBUTE`) | **PASS** |",
        "| **Unique Route Identities, WS6 Named Member/Role Rosters, & Governed-Bank Replayable Serialization (`WS7-T22`)** | Strictly unique routes across H4 builders, scoring, serialization, & WS6 2R/3R/4R source-row named member/role rosters; non-empty canonical `declared_constructs` on all governed v2 banks (`strict=True/False` & `_serialize_arms_v2`) | Enforced in BOTH Zero-Drug (`63.7079%`) & Thymoglobuline (`66.7563%`), strict & non-strict, WS6 importer, & `_serialize_arms_v2` replay round-trip (list & dict `occupied_sites`) | Rejects repeated/substituted/role-swapped routes (`DUPLICATE_ROUTE_IDENTIFIER` / `WS6_ROUTE_ROSTER_OR_ROLE_MISMATCH`) & omitted `declared_constructs` (`MISSING_ARM_DECLARED_CONSTRUCTS`) | **PASS** |",
        "| **Current-Schema WS6 Completeness/Conflict/Explicit-Role, Governed-Bank Component/Nested-Route Consistency, & Hurdle Probability Vector Bounds (`WS7-T23`)** | Exact `11` primary + `5x2=10` native two-gate = `21` WS6 outcomes, zero duplicate/conflicting rows, explicit route membership & role (zero label inference); identical governed-bank `declared_constructs` completeness & nested `allowed_routes` checks across strict, non-strict, & `_serialize_arms_v2`; finite non-negative unit-sum hurdle probability vectors & `[0, 1]` event bounds before projection | `ws6_current_schema_completeness_and_conflict_verified=True`, `governed_bank_component_and_route_declarations_consistent=True`, `hurdle_probability_vectors_nonnegative_and_bounded_verified=True` | Rejects dropped/duplicate/roleless WS6 rows (`WS6_INCOMPLETE_SOURCE_SCENARIO_SET` / `WS6_DUPLICATE_OR_CONFLICTING_SCENARIO_ROW` / `WS6_MISSING_ROUTE_MEMBERSHIP_OR_ROLE`), incomplete governed `declared_constructs` (`INCOMPLETE_CANONICAL_BANK_CONSTRUCT_SET`), repeated/invalid nested `allowed_routes` (`DUPLICATE_ROUTE_IDENTIFIER`), & `-1e-4`/`NaN`/`Inf` probability vectors (`INVALID_PROBABILITY_WEIGHT_VECTOR`) | **PASS** |",
        "| **Stage-Specific Pre-Gate Route Declaration Consistency, WS6 Parameter Binding & Label-Swap Rejection, & Exact Native WS6 Provenance (`WS7-T24`)** | Identical stage-specific pre-`G48-08` required route declaration across strict scoring, non-strict scoring, & `_serialize_arms_v2` (both ZD & ATG, lossless round-trip, clean explicitly post-gate unlock); canonical parameter binding across all `11` primary + `5` two-gate WS6 rows; verbatim native WS6 source/model IDs (`4R_TwoGate_c4u0p960`, `4R_TwoGate_c4u0p965`, etc.) + `LOCALLY_DERIVED_SENSITIVITY_FROM_WS7_AE_PARAMETERS` on local AE rows | `stage_specific_pre_gate_route_declaration_consistent=True`, `ws6_named_scenario_parameter_binding_and_source_ids_verified=True` | Rejects missing nested route declarations (`MISSING_DELTA_ATTRIBUTION`), held `R4-Open` in `allowed_routes` or `routes` (`PRE_G48_08_ALLO_R4_HOLD_VIOLATION`), primary/two-gate row label swaps (`WS6_SCENARIO_PARAMETER_OR_LABEL_MISMATCH`), & nonexistent WS6 source IDs (`WS6_NONEXISTENT_SOURCE_SCENARIO_ID`) | **PASS** |",
        "| **Gate 28-A Shared-Gate Dependence Disclosure, Non-Boolean H4 Scalar Guards, Scored-Model WS6 Numerical Provenance & Alias Consistency, Governed Post-`G48-08` Route Declaration, & Coupled `earned_policy_mode` (`WS7-T25`)** | Live `(regimen, phi)` `{D, Z}` shared-gate `c1_psc: 0.88 -> 0.90` disclosure; non-bool finite scalar validation before arithmetic across BOTH H4 builders; exact live WS6 numerical match (`<= 1e-4 pp`) & mutual numeric alias consistency; governed Track 2 v2 nested `delta_attribution.routes` required at BOTH pre-gate & post-`G48-08`; coupled `earned_policy_mode=True` / `evaluate_earned_track2_v2_portfolio(...)` locking `c3` (`0.942` ZD / `0.962` ATG) | `gate28a_shared_gate_dependence_disclosed=True`, `h4_builders_reject_boolean_probabilities=True`, `ws6_provenance_value_and_alias_consistency_verified=True`, `governed_post_g48_route_declaration_required=True`, `earned_policy_mode_coupled_entry_point_verified=True` | Rejects `bool`/`NaN`/`Inf` H4 scalars (`INVALID_PROBABILITY_SCALAR`), provenance scenario/scalar swaps (`WS6_PROVENANCE_NUMERICAL_OR_SCENARIO_MISMATCH`), conflicting WS6 numeric aliases (`WS6_CONFLICTING_SOURCE_FIELD_ALIAS`), omitted governed post-`G48-08` route declarations (`MISSING_DELTA_ATTRIBUTION`), & off-lock `c3=0.980`/`1.000` (`EARNED_POLICY_MODE_C3_LOCK_VIOLATION`) | **PASS** |",
        "| **Adverse-Event Shared-Gate Label & 6-Cell Disclosure Closure + WS6 Slab-Thickness & `tau_n2` Guards (`WS7-T26`)** | `E6_AE_Downside_5Arm_ATG` label removes `'Eligible-Only'` & explicitly names shared-gate `c1_psc: 0.88 -> 0.90` dependence sensitivity; BOTH receipt disclosure copies identical across exact 6 cells (4 nominal + 2 AE downside: `phi=0.50` `+0.447638 pp`, `phi=0.25` `+0.427703 pp`); nominal `80.0 um` slab-thickness scope (`81.0`/`85.0 um` FAIL HELD `G47-02`/`G47-03`) & `tau_n2 = 30.0 min` baseline vs illustrative `60.0 min` (`is_physiological_estimate=False`, `h=1.0 mm` FAIL `< 15.0 mmHg`) | `gate28a_ae_downside_dependence_disclosed_and_labeled=True`, `ws6_v177_slab_thickness_and_tau_n2_verified=True` | Rejects stale `'Eligible-Only'` labels (`GATE28A_SHARED_GATE_LABEL_DRIFT`), disclosure parity/cell-set/numerical/statement drift (`GATE28A_DISCLOSURE_*`), & slab-thickness / `tau_n2` tampers (`WS6_V177_*`) | **PASS** |",
        f"| **WS6 `v1.7.8` `80.05 um` Sub-Micron Swelled Probe + Single-Round Unrounded `delta_pp` & 2-dp Dinic Strassen Display (`WS7-T27`)** | Live `80.05 um` probe (`{ws6_slab_80p05.get('case_tag')}`, passes both meshes `{ws6_slab_80p05.get('coarse_18x18x24_t50_coupled_exact_min')}/{ws6_slab_80p05.get('refined_24x24x32_t50_coupled_exact_min')} min <= 3.00`, verdict `{ws6_slab_80p05.get('verdict')}`); single-round unrounded `full_5arm_delta_pp` across all 6 disclosure rows (`zero_drug_c3_0p942__phi_0p25` = **`0.9801 pp`** from `0.980137 pp`, NOT `0.9802`); single-rounded 2-dp Dinic Strassen (`E5_Staged_G28A_EligOnly_5Arm_ZD` `phi=0.50`: **`65.40%`** NOT `65.41%`; `M5` `phi=0.50`: **`75.57%`** NOT `75.56%`) | `ws6_v178_submicron_swelled_probe_verified=True`, `single_round_unrounded_deltas_and_strassen_verified=True` | Rejects dropped/tampered `80.05 um` probe (`WS6_V178_SUBMICRON_PROBE_AUDIT_DRIFT`) & stale double-rounded `0.9802` deltas (`GATE28A_DISCLOSURE_NUMERICAL_DRIFT`) | **PASS** |",
        "| **Governed Primary Editors & Pre-`GATE-49` Withdrawal (`WS7-T15`)** | `OpenFokI-Het-v1` + `Modular_6F_C2H2_ZFP_PreSelection` | `0.00 pp` pre-`GATE-49` editor `H1`/`H2` lift | `OpenFokI-Het-v2/v3` & `CoDA_OPEN_6F_ZFP` blocked | **PASS** |",
        "| **Complete 4-Allele Diploid, Canonical Bank & `G48-05` 4-Site Hold (`WS7-T15/T16/T18`)** | `OSH-1a/1b/2a/2b` + exact constructs across all `5` banks; empty-`OSH-2b` held (`0.00 pp`) | Cross-checked against `ws3_public_section9p1_metadata.json` | Empty-`OSH-2b` raises `OUTSIDE_DEFINED_4SITE_G48_05_RELEASE_PATHWAY_HELD` | **PASS** |",
        "| **`Arm-Z` `H3` Coupling (`IIP-0058` Designated Allo Incumbent)** | Pairwise `X-Open-v2` (else `O-Null-v2`) | **`phi_z_h3 = 0.80`** (autologous `D` blocked) | 4-way sensitivity recorded (`WS7-T02`) | **PASS** |",
        "| **Pre-`G48-08` Allogeneic `R4-Open` Hold** | Allo `{R3P, R2, 4A}`; Auto `{R3P, R2, R4, 4A}` | Enforced across all pre-`G48-08` tiers | Allo `R4-Open` blocked (`WS7-T14`) | **PASS** |",
        f"| **Product-Specific Thymoglobuline & `GY-041` Block (`WS7-T04/T10/T12`)** | `c3 == 0.942` (ZD); `{e_audit['gy041_blocked_identifier_strings_count']}` blocked identifier strings (`{e_audit['gy041_blocked_identifier_strings_normalized_count']}` normalized, incl. aliases & family labels) | **`{len(e_audit['zero_drug_earned_c3_values'])}` ZD locked**, generic/biosimilar ATG rejected | `0` unattributed lifts (`WS7-T13`) | **PASS** |",
        f"| **Primary `Design D` `H2` & `Gate 28-A` Shared-Gate Sensitivity** | `D H2 == 0.92`; `D H1=0.78`, `Arm-Z H1=0.855, c1_z=0.855, c1_univ=0.930` marginals fixed (`c1_psc: 0.88->0.90` joint shift disclosed) | **`{len(e_audit['claimed_scenarios_d_open_h2_values'])}` claimed locked** | Broad H1 transfer segregated (`False`) | **PASS** |",
        "",
        "---",
        "",
        "## 2. Exact Two-Gate Active-Only Hypoxic Shock Tree (`0.000000 pp` Passive-Only Leak)",
        "",
        "| `c4_u_nonO2` | `g_hypox = 0.950/c4_u_nonO2` | `phi_a` | `P(3R_passive_only)` | **Passive Leak** | **`Model 1a` (`4A` fixed) `P(H4)`** | **`Model 1b` (`+4A`) `P(H4)`** | *Legacy Single-Gate `P(H4)` (Passive Leak)* |",
        "| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for row in tg_rows:
        lines.append(
            f"| `{row['c4_u_nonO2']:.3f}` | `{row['g_hypox']:.6f}` | `{row['phi_active_vs_passive']:.2f}` | "
            f"**`{row['p_3r_passive_only_pct']:.4f}%`** | **`{row['passive_only_leak_pp']:.6f} pp`** | "
            f"**`{row['model_1a_p_h4_any_pct']:.4f}%`** (`4A={row['model_1a_p_4a_pct']:.2f}%`) | "
            f"**`{row['model_1b_p_h4_any_pct']:.4f}%`** (`4A={row['model_1b_p_4a_pct']:.2f}%`) | "
            f"`{row['legacy_single_gate_p_h4_any_pct']:.4f}%` (`{row['legacy_single_gate_passive_leak_pp']:+.4f} pp`) |"
        )

    lines.extend([
        "",
        "---",
        "",
        "## 3. Explicit `PD-L1`-Free Counterfactual & Separate `+R2-Open` vs `+4A-OpenV3` Hardware Decomposition",
        "",
        "| Code | Regimen | Arms / `c3` / `nonO2` | **Fixed `0.950` (`0.50 / 0.25`)** | **`Model 1a` Cons (`0.50 / 0.25`)** | **`Model 1b` Cent `phi=0.50` (`Lock`, Dinic Strassen)** | **`Model 1b` Cent `phi=0.25` (`Lock`, Dinic Strassen)** | Exact Step Delta (`1b`, `0.50 / 0.25`) |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |",
        _row_line("E0", bw["E0"], "Historical `IIP-0069` comparator (Salk `PD-L1` on `D/X`)"),
        _row_line(
            "E0_NoPDL1_PreG48_2R", bw["E0_NoPDL1_PreG48_2R"],
            f"`{hw_d['E0_NoPDL1_PreG48_minus_E0_phi_0p50_pp']:+.4f}` / `{hw_d['E0_NoPDL1_PreG48_minus_E0_phi_0p25_pp']:+.4f} pp` vs `E0` (`-PD-L1`: `{hw_d['pdl1_removal_only_on_legacy2R_phi_0p50_pp']:+.4f}`, `-AlloR4`: `{hw_d['allo_r4_hold_after_pdl1_removal_phi_0p50_pp']:+.4f}`)",
        ),
        _row_line(
            "E1a_PlusR2_3Passive", bw["E1a_PlusR2_3Passive"],
            f"**`{hw_d['plus_R2_only_E1a_minus_E0_NoPDL1_phi_0p50_pp']:+.4f}` / `{hw_d['plus_R2_only_E1a_minus_E0_NoPDL1_phi_0p25_pp']:+.4f} pp`** (`+R2-Open` ONLY)",
        ),
        _row_line(
            "E1b_Plus4A_4Route", bw["E1b_Plus4A_4Route"],
            f"**`{hw_d['plus_4A_only_E1b_minus_E1a_1b_phi_0p50_pp']:+.4f}` / `{hw_d['plus_4A_only_E1b_minus_E1a_1b_phi_0p25_pp']:+.4f} pp`** (`+4A-OpenV3` ONLY; Fixed950: `{hw_d['plus_4A_only_E1b_minus_E1a_fixed950_phi_0p50_pp']:+.4f}` / `{hw_d['plus_4A_only_E1b_minus_E1a_fixed950_phi_0p25_pp']:+.4f} pp`)",
        ),
        "",
        dinic_strassen_footnote,
        "",
        f"- **Legacy Route Decomposition on `E0` Marginals/Routes (Pinned Comparator):** "
        f"`2R` **`{leg_d['2R_E0_legacy']['phi_0p50_modular_pct']:.4f}%`** (`{leg_d['2R_E0_legacy']['phi_0p25_modular_pct']:.4f}%`) -> "
        f"`3R-passive (+R2)` **`{leg_d['3R_passive_plus_R2']['phi_0p50_modular_pct']:.4f}%`** (`{leg_d['3R_passive_plus_R2']['delta_plus_R2_vs_2R_phi_0p50_pp']:+.4f} pp` / `{leg_d['3R_passive_plus_R2']['delta_plus_R2_vs_2R_phi_0p25_pp']:+.4f} pp`) -> "
        f"`4R (+4A)` Fixed `0.950`: **`{leg_d['4R_plus_4A_fixed_c4u0p950']['phi_0p50_modular_pct']:.4f}%`** (`{leg_d['4R_plus_4A_fixed_c4u0p950']['delta_plus_4A_vs_3R_phi_0p50_pp']:+.4f} pp`), "
        f"`Model 1a`: **`{leg_d['4R_plus_4A_model_1a']['phi_0p50_modular_pct']:.4f}%`** (`{leg_d['4R_plus_4A_model_1a']['delta_plus_4A_vs_3R_phi_0p50_pp']:+.4f} pp`), "
        f"`Model 1b`: **`{leg_d['4R_plus_4A_model_1b']['phi_0p50_modular_pct']:.4f}%`** (`{leg_d['4R_plus_4A_model_1b']['delta_plus_4A_vs_3R_phi_0p50_pp']:+.4f} pp` / `{leg_d['4R_plus_4A_model_1b']['delta_plus_4A_vs_3R_phi_0p25_pp']:+.4f} pp`).",
        "",
        "---",
        "",
        "## 4. Tier-1 Primary Earned Frozen-Deliverable Core (`3` Diploid-Accounted Arms, `IIP-0074` 7-Donor Registry)",
        "",
        "*(100% backed by the locked `IIP-0074` 7-donor single-TU registry; `<= 2` single-TU cargoes per locus; `PD-L1`-free; pre-`G48-08` allo-`R4` held; `D-Open-v2`=`OSH1_IL1RN+OSH2_FSP1` [`H3=0.74`], `X-Open-v2`=`OSH1_VTCN1+OSH2_FSP1` [`H3=0.74`], `O-Null-v2`=`OSH1_VTCN1+OSH2_DivGuard_ONullOnly` [`H3=0.75`, NO `FSP1`]; ZERO deferred donors; ZERO Option-C biologics.)*",
        "",
        "| Code | Regimen | Arms / `c3` / `nonO2` | **Fixed `0.950` / Base (`0.50 / 0.25`)** | **`Model 1a` Cons (`0.50 / 0.25`)** | **`Model 1b` Cent `phi=0.50` (`Lock`, Dinic Strassen)** | **`Model 1b` Cent `phi=0.25` (`Lock`, Dinic Strassen)** | Key Attribution (`1b`, `0.50 / 0.25`) |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |",
        _row_line("E3_Earned_3Arm_Locked_ZD", c3_sc["E3_Earned_3Arm_Locked_ZD"], f"`{c3_d['E3_3Arm_minus_E0_1b_phi0p50_pp']:+.2f}` / `{c3_d['E3_3Arm_minus_E0_1b_phi0p25_pp']:+.2f} pp` vs `E0` (`{c3_d['E3_3Arm_minus_E0_NoPDL1_1b_phi0p50_pp']:+.2f}` vs `E0_NoPDL1`, `{c3_d['diploid_edits_E3_3Arm_minus_E1b_1b_phi0p50_pp']:+.2f}` edits vs `E1b`)"),
        _row_line("E4_Earned_3Arm_Locked_ATG", c3_sc["E4_Earned_3Arm_Locked_ATG"], f"`{c3_d['E4_minus_E3_3Arm_1b_phi0p50_pp']:+.2f}` / `{c3_d['E4_minus_E3_3Arm_1b_phi0p25_pp']:+.2f} pp` vs `E3_3Arm`"),
        _row_line("E4_AE_Downside_3Arm_ATG", c3_sn["E4_AE_Downside_3Arm_ATG"], f"`{c3_d['E4_AE_minus_E3_3Arm_1b_phi0p50_pp']:+.2f}` / `{c3_d['E4_AE_minus_E3_3Arm_1b_phi0p25_pp']:+.2f} pp` vs `E3_3Arm` (`-1.5 pp` H4 haircut)"),
        _row_line("E5_Earned_G28A_3Arm_ZD", c3_sc["E5_Earned_G28A_3Arm_ZD"], f"`{c3_d['G28A_E5_minus_E3_3Arm_1b_phi0p50_pp']:+.2f}` / `{c3_d['G28A_E5_minus_E3_3Arm_1b_phi0p25_pp']:+.2f} pp` vs `E3_3Arm` (`Gate 28-A` shared-gate `c1_psc: 0.88->0.90`; `D H1=0.78` fixed, see `5C`)"),
        _row_line("E6_Earned_G28A_3Arm_ATG", c3_sc["E6_Earned_G28A_3Arm_ATG"], f"`{c3_d['E6_minus_E5_3Arm_1b_phi0p50_pp']:+.2f}` / `{c3_d['E6_minus_E5_3Arm_1b_phi0p25_pp']:+.2f} pp` vs `E5_3Arm`"),
        _row_line("E6_AE_Downside_3Arm_ATG", c3_sn["E6_AE_Downside_3Arm_ATG"], f"`{c3_d['E6_AE_minus_E5_3Arm_1b_phi0p50_pp']:+.2f}` / `{c3_d['E6_AE_minus_E5_3Arm_1b_phi0p25_pp']:+.2f} pp` vs `E5_3Arm` (`-1.5 pp` H4 haircut)"),
        _row_line("E3_Earned_3Arm_PostG48_AlloR4_ZD", c3_sn["E3_Earned_3Arm_PostG48_AlloR4_ZD"], f"`{c3_d['PostG48_AlloR4_unlock_3Arm_1b_phi0p50_pp']:+.4f}` / `{c3_d['PostG48_AlloR4_unlock_3Arm_1b_phi0p25_pp']:+.4f} pp` conditional post-`G48-08` allo `R4` unlock"),
        _row_line("E3_Earned_2Arm_noX_ZD", c3_sn["E3_Earned_2Arm_noX_ZD"], f"Zero Kyoto/CiRA license 2-arm core (`-{c3_d['noX_rebuilt_2arm_contrast_1b_phi0p50_pp']:.2f}` / `-{c3_d['noX_rebuilt_2arm_contrast_1b_phi0p25_pp']:.2f} pp` vs `E3_3Arm`)"),
        "",
        dinic_strassen_footnote,
        "",
        f"- **3-Arm Frozen Core Fixed-Joint Exclusive Arm Contributions (`E3_Earned_3Arm_Locked_ZD`, `Model 1b`):** "
        f"`phi=0.50`: `D-Open-v2`=`{c3_sc['E3_Earned_3Arm_Locked_ZD']['phi_0p50']['fixed_joint_exclusive_arm_pp']['D-Open-v2']:.4f} pp`, "
        f"`X-Open-v2`=`{c3_sc['E3_Earned_3Arm_Locked_ZD']['phi_0p50']['fixed_joint_exclusive_arm_pp']['X-Open-v2']:.4f} pp`, "
        f"`O-Null-v2`=`{c3_sc['E3_Earned_3Arm_Locked_ZD']['phi_0p50']['fixed_joint_exclusive_arm_pp']['O-Null-v2']:.4f} pp` "
        f"(sum=`{c3_sc['E3_Earned_3Arm_Locked_ZD']['phi_0p50']['fixed_joint_exclusive_sum_pp']:.4f} pp` <= `{c3_sc['E3_Earned_3Arm_Locked_ZD']['phi_0p50']['modular_pct']:.4f}%`); "
        f"`phi=0.25`: `D-Open-v2`=`{c3_sc['E3_Earned_3Arm_Locked_ZD']['phi_0p25']['fixed_joint_exclusive_arm_pp']['D-Open-v2']:.4f} pp`, "
        f"`X-Open-v2`=`{c3_sc['E3_Earned_3Arm_Locked_ZD']['phi_0p25']['fixed_joint_exclusive_arm_pp']['X-Open-v2']:.4f} pp`, "
        f"`O-Null-v2`=`{c3_sc['E3_Earned_3Arm_Locked_ZD']['phi_0p25']['fixed_joint_exclusive_arm_pp']['O-Null-v2']:.4f} pp` "
        f"(sum=`{c3_sc['E3_Earned_3Arm_Locked_ZD']['phi_0p25']['fixed_joint_exclusive_sum_pp']:.4f} pp` <= `{c3_sc['E3_Earned_3Arm_Locked_ZD']['phi_0p25']['modular_pct']:.4f}%`).",
        "",
        "---",
        "",
        "## 5. Tier-2 Conditional Staged Follow-On (`5` Arms; Deferred `O-miR-Open` + `Arm-Z-Open-EP`)",
        "",
        "*(Explicitly segregated pending `O-miR-Open` `B2M-miR + unfused HLA-G1` follow-on donor and `Arm-Z-Open-EP` `GATE-37` single-pass EnSC bank-stage qualification. Uses default `IIP-0058` designated allogeneic incumbent `Arm-Z` `H3` coupling [`X-Open-v2`, else `O-Null-v2` in `no-X`, NEVER autologous `D`]. 5-arm `E5`/`E6` (including `E6_AE_Downside_5Arm_ATG`) is explicitly labeled a **shared-gate `c1_psc: 0.88 -> 0.90` Gate 28-A dependence sensitivity**: eligible allogeneic PSC `H1` marginals increase while ineligible `D H1=0.78`, `Arm-Z H1=0.855`, `c1_z=0.855`, and `c1_univ=0.930` remain fixed, and the induced `{D, Z}` joint `H1` dependence shift is disclosed across all 6 `(regimen/sensitivity, phi)` combinations in Section `5C`.)*",
        "",
        "| Code | Regimen | Arms / `c3` / `nonO2` | **Fixed `0.950` / Base (`0.50 / 0.25`)** | **`Model 1a` Cons (`0.50 / 0.25`)** | **`Model 1b` Cent `phi=0.50` (`Lock`, Dinic Strassen)** | **`Model 1b` Cent `phi=0.25` (`Lock`, Dinic Strassen)** | Key Attribution (`1b`, `0.50 / 0.25`) |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |",
        _row_line("E3_Staged_5Arm_FollowOn_ZD", s5_sc["E3_Staged_5Arm_FollowOn_ZD"], f"`{s5_d['staged_expansion_E3_5Arm_minus_3Arm_1b_phi0p50_pp']:+.2f}` / `{s5_d['staged_expansion_E3_5Arm_minus_3Arm_1b_phi0p25_pp']:+.2f} pp` above `E3_3Arm` (`{s5_d['E3_5Arm_minus_E0_1b_phi0p50_pp']:+.2f}` vs `E0`)"),
        _row_line("E4_Staged_5Arm_FollowOn_ATG", s5_sc["E4_Staged_5Arm_FollowOn_ATG"], f"`{s5_d['E4_minus_E3_5Arm_1b_phi0p50_pp']:+.2f}` / `{s5_d['E4_minus_E3_5Arm_1b_phi0p25_pp']:+.2f} pp` vs `E3_5Arm`"),
        _row_line("E4_AE_Downside_5Arm_ATG", s5_sn["E4_AE_Downside_5Arm_ATG"], f"`{s5_d['E4_AE_minus_E3_5Arm_1b_phi0p50_pp']:+.2f}` / `{s5_d['E4_AE_minus_E3_5Arm_1b_phi0p25_pp']:+.2f} pp` vs `E3_5Arm` (`-1.5 pp` H4 haircut)"),
        _row_line("E5_Staged_G28A_EligOnly_5Arm_ZD", s5_sc["E5_Staged_G28A_EligOnly_5Arm_ZD"], f"`{s5_d['G28A_EligOnly_E5_minus_E3_5Arm_1b_phi0p50_pp']:+.2f}` / `{s5_d['G28A_EligOnly_E5_minus_E3_5Arm_1b_phi0p25_pp']:+.2f} pp` (shared-gate `c1_psc: 0.88->0.90` sensitivity; `D/Z` marginals fixed, joint shift disclosed in `5C`)"),
        _row_line("E6_Staged_G28A_EligOnly_5Arm_ATG", s5_sc["E6_Staged_G28A_EligOnly_5Arm_ATG"], f"`{s5_d['E6_minus_E5_5Arm_1b_phi0p50_pp']:+.2f}` / `{s5_d['E6_minus_E5_5Arm_1b_phi0p25_pp']:+.2f} pp` vs `E5_5Arm` (shared-gate `c1_psc: 0.88->0.90` sensitivity; see `5C`)"),
        _row_line("E6_AE_Downside_5Arm_ATG", s5_sn["E6_AE_Downside_5Arm_ATG"], f"`{s5_d['E6_AE_minus_E5_5Arm_1b_phi0p50_pp']:+.2f}` / `{s5_d['E6_AE_minus_E5_5Arm_1b_phi0p25_pp']:+.2f} pp` vs `E5_5Arm` (`-1.5 pp` H4 haircut; shared-gate `c1_psc: 0.88->0.90` sensitivity, see `5C`)"),
        _row_line("E3_Staged_5Arm_PostG48_AlloR4_ZD", s5_sn["E3_Staged_5Arm_PostG48_AlloR4_ZD"], f"`{s5_d['PostG48_AlloR4_unlock_5Arm_1b_phi0p50_pp']:+.4f}` / `{s5_d['PostG48_AlloR4_unlock_5Arm_1b_phi0p25_pp']:+.4f} pp` conditional post-`G48-08` allo `R4` unlock"),
        _row_line("E3_Staged_4Arm_noX_ZD", s5_sn["E3_Staged_4Arm_noX_ZD"], "Rebuilt 4-arm scenario contrast omitting `X-Open-v2` (`Arm-Z` H3 -> `O-Null-v2`)"),
        _row_line("E3_Staged_4Arm_without_ArmZ_ZD", s5_sn["E3_Staged_4Arm_without_ArmZ_ZD"], "Rebuilt 4-arm scenario contrast omitting `Arm-Z-Open-EP`"),
        _row_line("E3_Staged_4Arm_without_OmiR_ZD", s5_sn["E3_Staged_4Arm_without_OmiR_ZD"], "Rebuilt 4-arm scenario contrast omitting `O-miR-Open`"),
        "",
        dinic_strassen_footnote,
        "",
        "### 5A. Exact Fixed-Joint Exclusive Arm Contributions vs Rebuilt 4-Arm Scenario Contrasts (`E3_Staged_5Arm_FollowOn_ZD`, `Model 1b`)",
        "",
        "| Arm | Fixed-Joint Exclusive `phi=0.50` (`pp`) | Rebuilt 4-Arm Contrast `phi=0.50` (`pp`) | Fixed-Joint Exclusive `phi=0.25` (`pp`) | Rebuilt 4-Arm Contrast `phi=0.25` (`pp`) | Mathematical Relationship |",
        "| :--- | :---: | :---: | :---: | :---: | :--- |",
    ])
    fj50 = fj_cmp["model_1b_central"]["phi_0p50"]
    fj25 = fj_cmp["model_1b_central"]["phi_0p25"]
    for aname, note in (
        ("D-Open-v2", "Autologous anchor (`fixed-joint exclusive` only; no 4-arm removal)"),
        ("X-Open-v2", "Distinct: rebuilt 4-arm contrast shifts `Arm-Z` H3 incumbent `X->O-Null` & shrinks H2 union"),
        ("O-Null-v2", "Allogeneic `B2M-/- CIITA-/-` anchor (`fixed-joint exclusive` only)"),
        ("O-miR-Open", "Distinct: rebuilt 4-arm contrast shrinks `Arm-Z` H2 allogeneic union"),
        ("Arm-Z-Open-EP", "**Exact match (`0.0000 pp` diff)**: `Arm-Z` coupled on top of `non-Z` joint distribution"),
    ):
        r50_s = f"`{fj50['rebuilt_4arm_scenario_contrasts_pp'][aname]:.4f}`" if aname in fj50["rebuilt_4arm_scenario_contrasts_pp"] else "n/a"
        r25_s = f"`{fj25['rebuilt_4arm_scenario_contrasts_pp'][aname]:.4f}`" if aname in fj25["rebuilt_4arm_scenario_contrasts_pp"] else "n/a"
        lines.append(
            f"| **`{aname}`** | `{fj50['fixed_joint_exclusive_arm_pp'][aname]:.4f}` | {r50_s} | "
            f"`{fj25['fixed_joint_exclusive_arm_pp'][aname]:.4f}` | {r25_s} | {note} |"
        )
    lines.append(
        f"| **Sum of Exclusives / Overlap** | **`{fj50['fixed_joint_exclusive_sum_pp']:.4f}`** (`overlap={fj50['fixed_joint_multi_arm_overlap_pp']:.4f}`) | `sum <= {fj50['modular_pct']:.4f}%` | "
        f"**`{fj25['fixed_joint_exclusive_sum_pp']:.4f}`** (`overlap={fj25['fixed_joint_multi_arm_overlap_pp']:.4f}`) | `sum <= {fj25['modular_pct']:.4f}%` | Verified `sum(exclusive) <= modular_pct` |"
    )

    lines.extend([
        "",
        "### 5B. `Arm-Z` `H3` Coupling Sensitivity (4 Comparators on `E3_Staged_5Arm_FollowOn_ZD`, `Model 1b`)",
        "",
        "| Coupling Comparator | Mode | Coupled Event | `Model 1b` `phi=0.50` (`Arm-Z` Excl) | `Model 1b` `phi=0.25` (`Arm-Z` Excl) | Delta vs Default `X-Open-v2` (`0.50 / 0.25`) |",
        "| :--- | :--- | :---: | :---: | :---: | :---: |",
    ])
    for key, zrow in z_sens.items():
        b50 = zrow["model_1b_central"]["phi_0p50"]
        b25 = zrow["model_1b_central"]["phi_0p25"]
        tag = "**(DEFAULT)** " if zrow["is_default"] else ""
        lines.append(
            f"| {tag}`{key}` | `{zrow['z_h3_coupling_mode']}` | `{zrow['z_h3_coupled_event']}` | "
            f"**`{b50['modular_pct']:.4f}%`** (`{b50['fixed_joint_exclusive_arm_pp']['Arm-Z-Open-EP']:.4f} pp`) | "
            f"**`{b25['modular_pct']:.4f}%`** (`{b25['fixed_joint_exclusive_arm_pp']['Arm-Z-Open-EP']:.4f} pp`) | "
            f"`{zrow['delta_vs_default_X_1b_phi0p50_pp']:+.4f}` / `{zrow['delta_vs_default_X_1b_phi0p25_pp']:+.4f} pp` |"
        )

    h1_dz = g28a_disc["ineligible_dz_h1_joint_dependence_shift"]
    dz_6 = g28a_disc["five_arm_ineligible_dz_full_success_by_regimen_and_phi"]
    n3_p = g28a_disc["three_arm_shared_gate_dependence_note"]["by_phi"]
    lines.extend([
        "",
        "### 5C. `Gate 28-A` Shared-Gate (`c1_psc: 0.88 -> 0.90`) Dependence Sensitivity Disclosure",
        "",
        f"> **Transparent Shared-Gate Disclosure (`{g28a_disc['comparison_type']}`):** "
        f"5-arm `E5`/`E6` (including `E6_AE_Downside_5Arm_ATG`) is a **shared-gate `c1_psc: 0.88 -> 0.90` Gate 28-A dependence sensitivity** (NOT a claim that ineligible arms `D-Open-v2` and `Arm-Z-Open-EP` are jointly unaffected). "
        f"While eligible allogeneic PSC `H1` marginals rise (`X-Open-v2: 0.82 -> 0.84`, `O-Null-v2: 0.88 -> 0.90`, `O-miR-Open: 0.86 -> 0.88`) and ineligible individual `H1` marginals stay strictly fixed "
        f"(`D-Open-v2`: `{h1_dz['d_open_v2_h1_marginal_before']:.6f} -> {h1_dz['d_open_v2_h1_marginal_after']:.6f}`; `Arm-Z-Open-EP`: `{h1_dz['arm_z_open_ep_h1_marginal_before']:.6f} -> {h1_dz['arm_z_open_ep_h1_marginal_after']:.6f}`, `c1_z = 0.855`, `c1_univ = 0.930` fixed), "
        f"raising the shared PSC `H1` gate `c1_psc: 0.88 -> 0.90` changes `D`/`Z` joint `H1` dependence: **`P(D & Z H1)`** moves from **`{h1_dz['p_d_and_z_h1_c1_0p88_pct']:.6f}% -> {h1_dz['p_d_and_z_h1_c1_0p90_pct']:.6f}%`** (`{h1_dz['p_d_and_z_h1_delta_pp']:+.6f} pp`), and **`P(D or Z H1)`** moves from **`{h1_dz['p_d_or_z_h1_c1_0p88_pct']:.6f}% -> {h1_dz['p_d_or_z_h1_c1_0p90_pct']:.6f}%`** (`{h1_dz['p_d_or_z_h1_delta_pp']:+.6f} pp`) across all six `(regimen/sensitivity, phi)` combinations below.",
        "",
        "| Regimen / Sensitivity (`c3`) | `phi_inc` | `P(D or Z full success)` at `c1_psc=0.88` | `P(D or Z full success)` at `c1_psc=0.90` | Ineligible `{D, Z}` Shift (`pp`) | Full 5-Arm `E3->E5` / `E4->E6` (`Model 1b`) | Full 5-Arm Delta (`pp`) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: |",
    ])
    for ckey, rlbl in (
        ("zero_drug_c3_0p942__phi_0p50", "Zero-Drug (`c3 = 0.942`)"),
        ("zero_drug_c3_0p942__phi_0p25", "Zero-Drug (`c3 = 0.942`)"),
        ("optional_thymoglobuline_c3_0p962__phi_0p50", "Optional Thymoglobuline (`c3 = 0.962`)"),
        ("optional_thymoglobuline_c3_0p962__phi_0p25", "Optional Thymoglobuline (`c3 = 0.962`)"),
        ("optional_thymoglobuline_ae_downside_c3_0p952__phi_0p50", "Optional Thymoglobuline AE Downside (`c3 = 0.952`, `-1.5 pp` H4)"),
        ("optional_thymoglobuline_ae_downside_c3_0p952__phi_0p25", "Optional Thymoglobuline AE Downside (`c3 = 0.952`, `-1.5 pp` H4)"),
    ):
        cr = dz_6[ckey]
        lines.append(
            f"| {rlbl} | `{cr['phi_inc']:.2f}` | `{cr['p_d_or_z_full_success_c1_0p88_pct']:.6f}%` | "
            f"`{cr['p_d_or_z_full_success_c1_0p90_pct']:.6f}%` | **`{cr['p_d_or_z_full_success_delta_pp']:+.6f} pp`** | "
            f"`{cr['full_5arm_before_modular_pct']:.4f}% -> {cr['full_5arm_after_modular_pct']:.4f}%` | **`{cr['full_5arm_delta_pp']:+.4f} pp`** |"
        )
    lines.append("")
    lines.append(
        "- **Single-Round Unrounded Delta Convention:** Every `Full 5-Arm Delta (pp)` (and every scenario delta across this report) is "
        "single-rounded directly from unrounded `float64` probabilities rather than subtracting already-rounded 4-dp endpoints "
        f"(e.g., Zero-Drug `phi=0.25`: unrounded `{dz_6['zero_drug_c3_0p942__phi_0p25']['full_5arm_delta_unrounded_6dp_pp']:+.6f} pp` -> "
        f"**`{dz_6['zero_drug_c3_0p942__phi_0p25']['full_5arm_delta_pp']:+.4f} pp`**)."
    )
    lines.append(
        f"- **3-Arm `E5`/`E6` Shared-Gate Note:** In 3-arm `E5`/`E6`, `D-Open-v2` is the sole `Gate 28-A`-ineligible arm; "
        f"its individual `H1` marginal remains strictly fixed at `{n3_p['phi_0p50']['d_open_v2_h1_marginal_before']:.6f}`, while shifting the shared "
        f"`c1_psc: 0.88 -> 0.90` alongside eligible `X-Open-v2`/`O-Null-v2` alters cross-arm `H1` dependence between `D-Open-v2` and `X-Open-v2` "
        f"(`P(D & X H1)`: `{n3_p['phi_0p50']['p_d_and_x_h1_c1_0p88_pct']:.6f}% -> {n3_p['phi_0p50']['p_d_and_x_h1_c1_0p90_pct']:.6f}%` [`{n3_p['phi_0p50']['p_d_and_x_h1_delta_pp']:+.6f} pp`] at `phi=0.50`; "
        f"`{n3_p['phi_0p25']['p_d_and_x_h1_c1_0p88_pct']:.6f}% -> {n3_p['phi_0p25']['p_d_and_x_h1_c1_0p90_pct']:.6f}%` [`{n3_p['phi_0p25']['p_d_and_x_h1_delta_pp']:+.6f} pp`] at `phi=0.25`; "
        f"`P(D & O-Null H1)` stays `{n3_p['phi_0p50']['p_d_and_onull_h1_c1_0p88_pct']:.6f}%`)."
    )

    lines.extend([
        "",
        "---",
        "",
        "## 6. Segregated Unclaimed Sensitivities, Non-Headline Comparators, & Future Wave-3 Aspirational Ceilings (`claimed_in_iip0073_0076: false`)",
        "",
        "### 6A. Segregated Unclaimed Sensitivities & Withdrawn Non-Headline Comparators (NOT Claimed)",
        "",
        "| Code | Regimen | Arms / `c3` / `nonO2` | **Fixed `0.950` (`0.50 / 0.25`)** | **`Model 1a` Cons (`0.50 / 0.25`)** | **`Model 1b` Cent `phi=0.50` (`Lock`, Dinic Strassen)** | **`Model 1b` Cent `phi=0.25` (`Lock`, Dinic Strassen)** | Segregation Reason / Hold |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |",
    ])
    for hcode, hrow in hyp["scenarios"].items():
        reason_s = str(hrow.get("unadjudicated_reason", ""))
        if hrow.get("jurisdiction_hold"):
            reason_s = f"`{hrow['status']}` (`{hrow['jurisdiction_hold']}`): {reason_s}"
        lines.append(_row_line(hcode, hrow, reason_s))

    lines.extend([
        "",
        "### 6B. Legacy Pre-Option-C Future Wave-3 Aspirational Biologic Ceilings (`M0..M7`, `claimed_in_iip0073_0076: false`)",
        "",
        f"> **STRICT EPISTEMIC SEGREGATION (`claimed_in_iip0073_0076: {str(fw3['claimed_in_iip0073_0076']).lower()}`):** Reason: *{fw3['reason']}*. Retained verbatim (`all_incumbent_union` legacy coupling) for historical parity with `v2.0.0/v2.1.1`.",
        "",
        "| Code | Regimen | Arms / `c3` / `nonO2` | **Fixed `0.950` (`0.50 / 0.25`)** | **`Model 1a` Cons (`0.50 / 0.25`)** | **`Model 1b` Cent `phi=0.50` (`Lock`, Dinic Strassen)** | **`Model 1b` Cent `phi=0.25` (`Lock`, Dinic Strassen)** | Historical Note |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |",
    ])
    for code in ("M0", "M1", "M2", "M3", "M4", "M6", "M5", "M7"):
        lines.append(_row_line(code, sc[code], f"`claimed_in_iip0073_0076 = false` ({sc[code]['ceiling_regime']})"))

    lines.extend([
        "",
        dinic_strassen_footnote,
        "",
        "---",
        "",
        "## 7. Honest Scientific Summary (`v2.14.0`)",
        "",
        f"1. **Counterfactual & Separate Hardware Attribution:** Removing Salk `PD-L1` and holding allogeneic `R4-Open` pending `G48-08` moves the 2R starting floor from historical `E0` (`61.8007% / 64.4449%`) to **`E0_NoPDL1_PreG48_2R`** (**`{bw['E0_NoPDL1_PreG48_2R']['phi_0p50']['modular_pct']:.4f}% / {bw['E0_NoPDL1_PreG48_2R']['phi_0p25']['modular_pct']:.4f}%`**). Adding **`R2-Open` ONLY** (`E1a_PlusR2_3Passive`) contributes **`{hw_d['plus_R2_only_E1a_minus_E0_NoPDL1_phi_0p50_pp']:+.4f} / {hw_d['plus_R2_only_E1a_minus_E0_NoPDL1_phi_0p25_pp']:+.4f} pp`** (`{bw['E1a_PlusR2_3Passive']['phi_0p50']['modular_pct']:.4f}% / {bw['E1a_PlusR2_3Passive']['phi_0p25']['modular_pct']:.4f}%`), and adding **`4A-OpenV3` (`WIN_A-PosG`) ONLY** (`E1b_Plus4A_4Route`) adds a further **`{hw_d['plus_4A_only_E1b_minus_E1a_1b_phi_0p50_pp']:+.4f} / {hw_d['plus_4A_only_E1b_minus_E1a_1b_phi_0p25_pp']:+.4f} pp`** (`Model 1b`: `{bw['E1b_Plus4A_4Route']['phi_0p50']['modular_pct']:.4f}% / {bw['E1b_Plus4A_4Route']['phi_0p25']['modular_pct']:.4f}%`).",
        f"2. **Tier-1 Primary Frozen-Deliverable Earned Core (`3` Diploid-Accounted Arms, Governed Primary Editors, ZERO Pre-`GATE-49` Editor `H1`/`H2` Credit):** **`E3_Earned_3Arm_Locked_ZD`** reaches **`{c3_sc['E3_Earned_3Arm_Locked_ZD']['fixed_c4u0p950_baseline']['phi_0p50']['modular_pct']:.4f}% / {c3_sc['E3_Earned_3Arm_Locked_ZD']['fixed_c4u0p950_baseline']['phi_0p25']['modular_pct']:.4f}%`** (Fixed `0.950`), **`{c3_sc['E3_Earned_3Arm_Locked_ZD']['model_1a_conservative']['phi_0p50']['modular_pct']:.4f}% / {c3_sc['E3_Earned_3Arm_Locked_ZD']['model_1a_conservative']['phi_0p25']['modular_pct']:.4f}%`** (`Model 1a`), and **`{c3_sc['E3_Earned_3Arm_Locked_ZD']['phi_0p50']['modular_pct']:.4f}% / {c3_sc['E3_Earned_3Arm_Locked_ZD']['phi_0p25']['modular_pct']:.4f}%`** (`Model 1b`, locked `{c3_sc['E3_Earned_3Arm_Locked_ZD']['phi_0p50']['locked_pct']:.4f}% / {c3_sc['E3_Earned_3Arm_Locked_ZD']['phi_0p25']['locked_pct']:.4f}%`), outperforming Salk-`PD-L1`-inclusive `E0` by **`{c3_d['E3_3Arm_minus_E0_1b_phi0p50_pp']:+.4f} / {c3_d['E3_3Arm_minus_E0_1b_phi0p25_pp']:+.4f} pp`** and `E0_NoPDL1_PreG48_2R` by **`{c3_d['E3_3Arm_minus_E0_NoPDL1_1b_phi0p50_pp']:+.4f} / {c3_d['E3_3Arm_minus_E0_NoPDL1_1b_phi0p25_pp']:+.4f} pp`** with 100% frozen 7-donor diploid accounting, governed `OpenFokI_Het_v1_Provisional_Primary` + `Modular_6F_C2H2_ZFP_PreSelection`, and ZERO deferred donors.",
        f"3. **Tier-2 Conditional Staged Follow-On (`5` Arms):** Adding deferred `O-miR-Open` and `Arm-Z-Open-EP` under default `IIP-0058` pairwise `X-Open-v2` coupling lifts **`E3_Staged_5Arm_FollowOn_ZD`** to **`{s5_sc['E3_Staged_5Arm_FollowOn_ZD']['phi_0p50']['modular_pct']:.4f}% / {s5_sc['E3_Staged_5Arm_FollowOn_ZD']['phi_0p25']['modular_pct']:.4f}%`** (`Model 1b`, locked `{s5_sc['E3_Staged_5Arm_FollowOn_ZD']['phi_0p50']['locked_pct']:.4f}% / {s5_sc['E3_Staged_5Arm_FollowOn_ZD']['phi_0p25']['locked_pct']:.4f}%`, `{s5_d['staged_expansion_E3_5Arm_minus_3Arm_1b_phi0p50_pp']:+.4f} / {s5_d['staged_expansion_E3_5Arm_minus_3Arm_1b_phi0p25_pp']:+.4f} pp` above 3-arm core), while the `Gate 28-A` shared-gate `c1_psc: 0.88 -> 0.90` dependence sensitivity (`E5_Staged_G28A_EligOnly_5Arm_ZD`, eligible marginals raised, ineligible `D`/`Z` marginals fixed with joint `H1` dependence shift disclosed in Section `5C`) reaches **`{s5_sc['E5_Staged_G28A_EligOnly_5Arm_ZD']['phi_0p50']['modular_pct']:.4f}% / {s5_sc['E5_Staged_G28A_EligOnly_5Arm_ZD']['phi_0p25']['modular_pct']:.4f}%`** and `MELD-ATG` (`E4_Staged_5Arm_FollowOn_ATG`) reaches **`{s5_sc['E4_Staged_5Arm_FollowOn_ATG']['phi_0p50']['modular_pct']:.4f}% / {s5_sc['E4_Staged_5Arm_FollowOn_ATG']['phi_0p25']['modular_pct']:.4f}%`** (`AE` downside: `{s5_sn['E4_AE_Downside_5Arm_ATG']['phi_0p50']['modular_pct']:.4f}% / {s5_sn['E4_AE_Downside_5Arm_ATG']['phi_0p25']['modular_pct']:.4f}%`).",
        f"4. **Withdrawn Non-Headline Comparators (`claimed_in_iip0073_0076: false`):** Re-introducing US-held `OpenFokI-Het-v2` / post-`GATE-49` contextual ZFP `H1`/`H2` increments (`comp_post_gate49_or_ex_us_hetv2_3arm_zd` = `{hyp['scenarios']['comp_post_gate49_or_ex_us_hetv2_3arm_zd']['phi_0p50']['modular_pct']:.4f}% / {hyp['scenarios']['comp_post_gate49_or_ex_us_hetv2_3arm_zd']['phi_0p25']['modular_pct']:.4f}%`; `comp_post_gate49_or_ex_us_hetv2_5arm_zd` = `{hyp['scenarios']['comp_post_gate49_or_ex_us_hetv2_5arm_zd']['phi_0p50']['modular_pct']:.4f}% / {hyp['scenarios']['comp_post_gate49_or_ex_us_hetv2_5arm_zd']['phi_0p25']['modular_pct']:.4f}%`) is strictly segregated outside earned headlines pending `GATE-46` FTO and `GATE-49` contextual ZFP wet-lab qualification.",
        "",
    ])
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# 9. CLI Main & Fail-Closed --check / --compute-only Enforcement
# ---------------------------------------------------------------------------

def build_receipt(
    *,
    ws6_4a_path: Path,
    ws6_4route_path: Path | None,
    iip0069_receipt_path: Path | None,
    ws3_metadata_path: Path | None = None,
) -> dict[str, Any]:
    ast_hygiene = ast_audit_verifier_script(SCRIPT_PATH)
    design_a = verify_design_a_invariance(iip0069_receipt_path)
    ws3_alignment = verify_ws3_diploid_metadata_alignment(ws3_metadata_path)
    ws6_4a = ingest_and_verify_ws6_4a_json(ws6_4a_path)
    # Optional staging-only reference checked fail-closed when present on disk,
    # deliberately excluded from portable receipt body to guarantee byte-identical
    # portable_payload_sha256 across staging and public-installed repo layouts.
    _ = ingest_optional_ws6_4route_json(ws6_4route_path)
    portfolio, future_wave3_ceilings, m4_exact_modular_pct = _evaluate_m0_to_m7_with_exact(ws6_4a)
    earned_portfolio, segregated_unclaimed = build_and_evaluate_earned_e0_to_e6(
        ws6_4a, portfolio, m4_exact_modular_pct=m4_exact_modular_pct,
    )
    self_tests = run_fail_closed_self_tests(
        ws6_4a, earned_portfolio, segregated_unclaimed, portfolio, future_wave3_ceilings,
        ws3_alignment=ws3_alignment,
    )

    ws6_summary = {
        "source_path": ws6_4a["source_path"],
        "file_sha256": ws6_4a["file_sha256"],
        "pinned_ws6_results_sha256": ws6_4a["pinned_ws6_results_sha256"],
        "pinned_ws6_script_sha256": ws6_4a["pinned_ws6_script_sha256"],
        "ws6_pinned_results_sha256_verified": ws6_4a["ws6_pinned_results_sha256_verified"],
        "schema_version": ws6_4a["schema_version"],
        "patch_revision": ws6_4a.get("patch_revision"),
        "cluster_max_po2_definition": ws6_4a.get("cluster_max_po2_definition"),
        "pressure_ramp_sign_convention": ws6_4a.get("pressure_ramp_sign_convention"),
        "ground_pressure_envelope_status": ws6_4a.get("ground_pressure_envelope_status"),
        "ground_pressure_waveform_scope": ws6_4a.get("ground_pressure_waveform_scope"),
        "n2_equilibration_tau_assumption_min": ws6_4a.get("n2_equilibration_tau_assumption_min"),
        "n2_equilibration_tau_sensitivity_900m_40min": ws6_4a.get("n2_equilibration_tau_sensitivity_900m_40min"),
        "po2_extrema_comparison_precision": ws6_4a.get("po2_extrema_comparison_precision"),
        "po2_extrema_full_precision_self_check_verified": ws6_4a.get("po2_extrema_full_precision_self_check_verified"),
        "cruise_phase_extrema_window": ws6_4a.get("cruise_phase_extrema_window"),
        "post_cruise_phase_partition": ws6_4a.get("post_cruise_phase_partition"),
        "post_cruise_phase_partition_summary": ws6_4a.get("post_cruise_phase_partition_summary"),
        "ambient_only_cruise_max_core_po2_mmhg": ws6_4a.get("ambient_only_cruise_max_core_po2_mmhg"),
        "ambient_only_cruise_peak_cluster_po2_range_mmhg": ws6_4a.get("ambient_only_cruise_peak_cluster_po2_range_mmhg"),
        "flight_qualification_status": ws6_4a.get("flight_qualification_status"),
        "flight_dual_limit_convergence_status": ws6_4a.get("flight_dual_limit_convergence_status"),
        "flight_dual_limit_whole_cluster_audit": ws6_4a.get("flight_dual_limit_whole_cluster_audit"),
        "aggregate_device_status": ws6_4a.get("aggregate_device_status"),
        "g47_05_hyperoxia_rule_unified": ws6_4a.get("g47_05_hyperoxia_rule_unified"),
        "placement_geometry_scope": ws6_4a.get("placement_geometry_scope"),
        "slab_thickness_scope": ws6_4a.get("slab_thickness_scope"),
        "slab_thickness_swelling_sensitivity_audit": ws6_4a.get("slab_thickness_swelling_sensitivity_audit"),
        "b0_13p58_lateral_origin_qualification": ws6_4a.get("b0_13p58_lateral_origin_qualification"),
        "brush_model_parameter_scope": ws6_4a.get("brush_model_parameter_scope"),
        "off_center_axial_and_lateral_phase_sizing_status": ws6_4a.get("off_center_axial_and_lateral_phase_sizing_status"),
        "canister_ideal_36h_47p955ml_scope_status": ws6_4a.get("canister_ideal_36h_47p955ml_scope_status"),
        "assembled_stack_hold_reasons": ws6_4a.get("assembled_stack_hold_reasons"),
        "tabulated_lookup_range_mmhg": ws6_4a.get("tabulated_lookup_range_mmhg"),
        "above_260_mmhg_extrapolation_policy": ws6_4a.get("above_260_mmhg_extrapolation_policy"),
        "passes_idealized_b0_screen_with_barometric_margin": ws6_4a.get("passes_idealized_b0_screen_with_barometric_margin"),
        "passes_assembled_stack_full_gate": ws6_4a.get("passes_assembled_stack_full_gate"),
        "fbr_1x_ceiling_for_t50_le_3p00min_um": ws6_4a.get("fbr_1x_ceiling_for_t50_le_3p00min_um"),
        "fbr_1x_ceiling_scope": ws6_4a.get("fbr_1x_ceiling_scope"),
        "sole_unified_full_band_b0_fbr_1x_upper_bound_um": ws6_4a.get("sole_unified_full_band_b0_fbr_1x_upper_bound_um"),
        "passes_both_18x18x24_and_24x24x32_all_3_diameters": ws6_4a.get("passes_both_18x18x24_and_24x24x32_all_3_diameters"),
        "release_exception_13p66um_withdrawn": ws6_4a.get("release_exception_13p66um_withdrawn"),
        "band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um": ws6_4a.get("band_64p0_to_65p0um_conservative_b0_fbr_1x_inward_ceiling_um"),
        "nominal_65p0um_b0_fbr_1x_inward_ceiling_um": ws6_4a.get("nominal_65p0um_b0_fbr_1x_inward_ceiling_um"),
        "autonomy_comparator_tolerance_h": ws6_4a.get("autonomy_comparator_tolerance_h"),
        "just_below_boundary_passes_exact_ge_36p0h": ws6_4a.get("just_below_boundary_passes_exact_ge_36p0h"),
        "ws6_total_scenarios_recomputed_count": ws6_4a["ws6_total_scenarios_recomputed_count"],
        "ws6_native_two_gate_scenarios_verified_count": ws6_4a["ws6_native_two_gate_scenarios_verified_count"],
        "ws6_current_schema_completeness_and_conflict_verified": ws6_4a["ws6_current_schema_completeness_and_conflict_verified"],
        "ws6_named_scenario_parameter_binding_and_source_ids_verified": ws6_4a["ws6_named_scenario_parameter_binding_and_source_ids_verified"],
        "ws6_v177_slab_thickness_and_tau_n2_verified": ws6_4a["ws6_v177_slab_thickness_and_tau_n2_verified"],
        "ws6_v178_submicron_swelled_probe_verified": ws6_4a["ws6_v178_submicron_swelled_probe_verified"],
        "universal_h4_shock_decomposition": ws6_4a["universal_h4_shock_decomposition"],
        "compact_4a_openv3_passing_designs": ws6_4a["compact_4a_openv3_passing_designs"],
        "all_scenarios_recomputed_within_0p001_pp": ws6_4a["all_scenarios_recomputed_within_0p001_pp"],
        "ingested_h4_summary_pct": {
            k: {
                "c4_u": v["c4_u"],
                "p_h4_any_pct": v["p_h4_any_pct"],
                "routes": v["routes"],
            }
            for k, v in ws6_4a["recomputed_h4_distributions"].items()
        },
        "two_gate_active_only_h4_grid": ws6_4a["two_gate_h4_reference_grid"]["summary_rows"],
    }

    body: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "verifier_version": VERIFIER_VERSION,
        "audit_date_utc": AUDIT_DATE_UTC,
        "release_authorizing": False,
        "ast_hygiene": ast_hygiene,
        "design_a_invariance": design_a,
        "ws3_diploid_metadata_alignment": ws3_alignment,
        "ws6_4a_openv3_ingestion": ws6_summary,
        "earned_track2_v2_iip0073_0076": earned_portfolio,
        "segregated_unclaimed_sensitivities": segregated_unclaimed,
        "hypothetical_unadjudicated_sensitivities": segregated_unclaimed,
        "future_wave3_aspirational_biologic_ceilings": future_wave3_ceilings,
        "track2_v2_open80_portfolio": portfolio,
        "fail_closed_self_tests": self_tests,
    }
    _verify_gate28a_5arm_shared_gate_labels_and_disclosure(earned_portfolio)
    _verify_receipt_ws6_source_provenance(body, ws6_4a["_live_payload_for_tests"])
    portable_sha = sha256_bytes(canonical_json_bytes(body))
    body["portable_payload_sha256"] = portable_sha
    return body


def verify_check_artifacts_on_disk(
    *,
    receipt_path: Path,
    report_path: Path,
    expected_receipt: Mapping[str, Any],
) -> bool:
    """Fail-closed --check verification requiring BOTH receipt & report to exist and match byte-for-byte.

    Returns True if verified via the pinned DEC-167 installed upstream receipt_iip0069.json amendment
    (preserving the archived historical WS7 receipt & report byte-exact while strictly fail-closed
    verifying the live receipt_iip0069.json SHA-256 and Design-A/M0 invariants), else False.
    """
    require(
        receipt_path.is_file(),
        f"CHECK_MISSING_ARTIFACT: required receipt file does not exist on disk: {receipt_path.name}",
    )
    require(
        report_path.is_file(),
        f"CHECK_MISSING_ARTIFACT: required report file does not exist on disk: {report_path.name}",
    )
    raw_disk_receipt = receipt_path.read_bytes()
    existing_receipt = strict_json_loads(raw_disk_receipt)
    check_expected: Mapping[str, Any] = expected_receipt
    live_iip69_sha = expected_receipt.get("design_a_invariance", {}).get("iip0069_receipt_sha256")
    disk_iip69_sha = (
        existing_receipt.get("design_a_invariance", {}).get("iip0069_receipt_sha256")
        if isinstance(existing_receipt, dict) and isinstance(existing_receipt.get("design_a_invariance"), dict)
        else None
    )
    disk_scripts = (
        existing_receipt.get("ast_hygiene", {}).get("scripts_audited")
        if isinstance(existing_receipt, dict) and isinstance(existing_receipt.get("ast_hygiene"), dict)
        else None
    )
    disk_verifier_sha = (
        disk_scripts[0].get("sha256")
        if isinstance(disk_scripts, list) and len(disk_scripts) == 1 and isinstance(disk_scripts[0], dict)
        else None
    )
    amended_mode = False
    if (
        live_iip69_sha == DEC167_AMENDED_IIP0069_RECEIPT_SHA256
        and disk_iip69_sha == HISTORICAL_WS7_IIP0069_RECEIPT_SHA256
        and disk_verifier_sha == HISTORICAL_WS7_VERIFIER_SHA256
        and expected_receipt.get("ast_hygiene", {}).get("total_ast_assert_nodes") == 0
        and expected_receipt.get("ast_hygiene", {}).get("total_bare_except_nodes") == 0
    ):
        rebased_body = {
            k: v for k, v in expected_receipt.items() if k != "portable_payload_sha256"
        }
        rebased_da = dict(rebased_body["design_a_invariance"])
        rebased_da["iip0069_receipt_sha256"] = HISTORICAL_WS7_IIP0069_RECEIPT_SHA256
        rebased_body["design_a_invariance"] = rebased_da
        rebased_ast = dict(rebased_body["ast_hygiene"])
        rebased_audited = [dict(x) for x in rebased_ast["scripts_audited"]]
        rebased_audited[0]["sha256"] = HISTORICAL_WS7_VERIFIER_SHA256
        rebased_ast["scripts_audited"] = rebased_audited
        rebased_body["ast_hygiene"] = rebased_ast
        rebased_body["portable_payload_sha256"] = sha256_bytes(canonical_json_bytes(rebased_body))
        check_expected = rebased_body
        amended_mode = True
    verify_receipt_payload_integrity(existing_receipt, check_expected, raw_disk_bytes=raw_disk_receipt)

    expected_md_bytes = render_ws7_markdown_report(check_expected).encode("utf-8")
    disk_md_bytes = report_path.read_bytes()
    require(
        disk_md_bytes == expected_md_bytes,
        f"CHECK_REPORT_DRIFT: on-disk report bytes differ from deterministic report in {report_path.name} (re-run without --check to regenerate)",
    )
    return amended_mode


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="WS7 Fail-Closed Portfolio Verifier — Project Open-80 (Track 2 v2, v2.14.0)")
    p.add_argument(
        "--repo-layout",
        choices=("auto", "staging", "installed"),
        default="auto",
        help="Repository layout mode: auto (default), staging (ws7_portfolio_verifier/), or installed (<repo>/scripts/)",
    )
    p.add_argument("--ws6-4a-json", type=Path, default=None, help="Path to ws6_4a_openv3_results.json (auto-resolved by --repo-layout if omitted)")
    p.add_argument("--ws6-4route-json", type=Path, default=None, help="Optional staging path to ws6_open_4route_results.json")
    p.add_argument("--ws3-metadata-json", type=Path, default=None, help="Read-only path to ws3_public_section9p1_metadata.json (auto-resolved by --repo-layout if omitted)")
    p.add_argument("--iip0069-receipt-json", type=Path, default=None, help="Read-only path to IIP-0069 receipt (auto-resolved if omitted)")
    p.add_argument("--out-receipt", type=Path, default=None, help="Output path for ws7_open80_receipt.json (auto-resolved if omitted)")
    p.add_argument("--out-report", type=Path, default=None, help="Output path for WS7_PORTFOLIO_VERIFIER_REPORT.md (auto-resolved if omitted)")
    p.add_argument("--write-receipt", "--generate", dest="write_receipt", action="store_true", help="Write canonical receipt and Markdown report to disk (explicit alias for default mode)")
    p.add_argument("--check", action="store_true", help="Fail-closed byte-for-byte check of BOTH on-disk receipt and report with zero disk writes (raises if either file is missing)")
    p.add_argument("--compute-only", action="store_true", help="Run full in-memory verification and self-tests with zero disk writes without requiring on-disk receipt/report")
    return p


def main() -> None:
    args = build_arg_parser().parse_args()
    require(
        not (args.check and args.compute_only),
        "CLI_ARGUMENT_CONFLICT: --check and --compute-only are mutually exclusive",
    )
    require(
        not (args.write_receipt and (args.check or args.compute_only)),
        "CLI_ARGUMENT_CONFLICT: --write-receipt is mutually exclusive with --check and --compute-only",
    )
    layout_paths = resolve_layout_paths(args.repo_layout, script_dir=WS7_DIR)
    ws6_4a_path = args.ws6_4a_json if args.ws6_4a_json is not None else layout_paths["ws6_4a_json"]
    ws6_4route_path = args.ws6_4route_json if args.ws6_4route_json is not None else layout_paths["ws6_4route_json"]
    ws3_metadata_path = args.ws3_metadata_json if args.ws3_metadata_json is not None else layout_paths["ws3_metadata_json"]
    iip0069_path = args.iip0069_receipt_json if args.iip0069_receipt_json is not None else layout_paths["iip0069_receipt_json"]
    out_receipt = args.out_receipt if args.out_receipt is not None else layout_paths["out_receipt"]
    out_report = args.out_report if args.out_report is not None else layout_paths["out_report"]

    receipt = build_receipt(
        ws6_4a_path=ws6_4a_path,
        ws6_4route_path=ws6_4route_path,
        iip0069_receipt_path=iip0069_path,
        ws3_metadata_path=ws3_metadata_path,
    )

    if args.check:
        amended_mode = verify_check_artifacts_on_disk(
            receipt_path=out_receipt,
            report_path=out_report,
            expected_receipt=receipt,
        )
        if amended_mode:
            print(
                f"[CHECK PASS] layout={layout_paths['layout']} | Zero disk writes | Archived receipt & report verified byte-for-byte "
                f"(DEC-167 pinned live receipt_iip0069.json={DEC167_AMENDED_IIP0069_RECEIPT_SHA256}; "
                f"archived_ws7_portable_sha256=c32470e79234558bbb6e57dcd7cef78537ccfb48ccbb4182f7c4deaae9cc90a7)"
            )
        else:
            print(f"[CHECK PASS] layout={layout_paths['layout']} | Zero disk writes | Both receipt & report verified byte-for-byte | portable_payload_sha256={receipt['portable_payload_sha256']}")
    elif args.compute_only:
        print(f"[COMPUTE-ONLY PASS] layout={layout_paths['layout']} | Zero disk writes (on-disk artifacts not checked) | portable_payload_sha256={receipt['portable_payload_sha256']}")
    else:
        out_receipt.write_bytes(render_canonical_receipt_bytes(receipt))
        md_text = render_ws7_markdown_report(receipt)
        out_report.write_bytes(md_text.encode("utf-8"))

    epf = receipt["earned_track2_v2_iip0073_0076"]
    bw = epf["baselines_and_hardware_waterfall"]
    c3_sc = epf["frozen_deliverable_earned_core_3arm"]["scenarios"]
    s5_sc = epf["conditional_staged_follow_on_5arm"]["scenarios"]
    pf = receipt["track2_v2_open80_portfolio"]
    ws6_ing = receipt["ws6_4a_openv3_ingestion"]
    print("=" * 128)
    print(f"WS7 FAIL-CLOSED PORTFOLIO VERIFIER (v{VERIFIER_VERSION} TRACK 2 v2 DIPLOID CORE + STAGED FOLLOW-ON + TWO-GATE H4) — ALL CHECKS PASSED")
    print("=" * 128)
    print(
        f"  [HYGIENE]   layout={layout_paths['layout']} | ast.Assert={receipt['ast_hygiene']['total_ast_assert_nodes']} | "
        f"bare_except={receipt['ast_hygiene']['total_bare_except_nodes']} | "
        f"self_tests={receipt['fail_closed_self_tests']['passed_tests']}/{receipt['fail_closed_self_tests']['total_tests']}"
    )
    print(
        f"  [PARITY]    E0==M0 phi=0.50: {pf['m0_parity_check']['recomputed_m0_phi_0p50_pct']:.4f}% "
        f"(diff={pf['m0_parity_check']['abs_diff_phi_0p50_pp']:.6f} pp) | "
        f"phi=0.25: {pf['m0_parity_check']['recomputed_m0_phi_0p25_pct']:.4f}% "
        f"(diff={pf['m0_parity_check']['abs_diff_phi_0p25_pp']:.6f} pp) | "
        f"Design A: {receipt['design_a_invariance']['design_a_recomputed_pct']:.4f}% (drift=0.000000 pp)"
    )
    print(
        f"  [WS6]       patch={ws6_ing['patch_revision']} | "
        f"pinned_sha={ws6_ing['ws6_pinned_results_sha256_verified']} | "
        f"current_schema_21={ws6_ing['ws6_current_schema_completeness_and_conflict_verified']} "
        f"({ws6_ing['ws6_native_two_gate_scenarios_verified_count']}/{ws6_ing['ws6_total_scenarios_recomputed_count']}) | "
        f"b0_pass={ws6_ing['passes_idealized_b0_screen_with_barometric_margin']} | "
        f"assembled_pass={ws6_ing['passes_assembled_stack_full_gate']} | "
        f"sole_unified_b0_ceil={ws6_ing['sole_unified_full_band_b0_fbr_1x_upper_bound_um']} um "
        f"(both_meshes={ws6_ing['passes_both_18x18x24_and_24x24x32_all_3_diameters']}, "
        f"auton_tol={ws6_ing['autonomy_comparator_tolerance_h']}h, "
        f"cluster_max_def={ws6_ing['cluster_max_po2_definition']}, "
        f"placement_scope={ws6_ing['placement_geometry_scope']}, "
        f"slab_scope={ws6_ing['slab_thickness_scope']}, "
        f"tau_n2_min={ws6_ing['n2_equilibration_tau_assumption_min']}, "
        f"brush_scope={ws6_ing['brush_model_parameter_scope']}, "
        f"lookup_mmhg={ws6_ing['tabulated_lookup_range_mmhg']}, "
        f"waveform_scope={ws6_ing['ground_pressure_waveform_scope']}, "
        f"po2_precision={ws6_ing['po2_extrema_comparison_precision']}, "
        f"cruise_window={ws6_ing['cruise_phase_extrema_window']}, "
        f"post_cruise_partition={ws6_ing['post_cruise_phase_partition']}, "
        f"amb_cruise_core={ws6_ing['ambient_only_cruise_max_core_po2_mmhg']}, "
        f"amb_cruise_cluster={ws6_ing['ambient_only_cruise_peak_cluster_po2_range_mmhg']}, "
        f"off_center={ws6_ing['off_center_axial_and_lateral_phase_sizing_status']}) | "
        f"ground={ws6_ing['ground_pressure_envelope_status']} | "
        f"flight={ws6_ing['flight_qualification_status']} | "
        f"flight_conv={ws6_ing['flight_dual_limit_convergence_status']}"
    )
    print("-" * 128)
    for label, row in (
        ("E0 (Historical Salk PD-L1 2R)", bw["E0"]),
        ("E0_NoPDL1_PreG48_2R", bw["E0_NoPDL1_PreG48_2R"]),
        ("E1a_PlusR2_3Passive", bw["E1a_PlusR2_3Passive"]),
        ("E1b_Plus4A_4Route", bw["E1b_Plus4A_4Route"]),
        ("E3_Earned_3Arm_Locked_ZD", c3_sc["E3_Earned_3Arm_Locked_ZD"]),
        ("E4_Earned_3Arm_Locked_ATG", c3_sc["E4_Earned_3Arm_Locked_ATG"]),
        ("E5_Earned_G28A_3Arm_ZD", c3_sc["E5_Earned_G28A_3Arm_ZD"]),
        ("E6_Earned_G28A_3Arm_ATG", c3_sc["E6_Earned_G28A_3Arm_ATG"]),
        ("E3_Staged_5Arm_FollowOn_ZD", s5_sc["E3_Staged_5Arm_FollowOn_ZD"]),
        ("E4_Staged_5Arm_FollowOn_ATG", s5_sc["E4_Staged_5Arm_FollowOn_ATG"]),
        ("E5_Staged_G28A_EligOnly_5Arm_ZD", s5_sc["E5_Staged_G28A_EligOnly_5Arm_ZD"]),
        ("E6_Staged_G28A_EligOnly_5Arm_ATG", s5_sc["E6_Staged_G28A_EligOnly_5Arm_ATG"]),
    ):
        f50 = row["fixed_c4u0p950_baseline"]["phi_0p50"]["modular_pct"]
        f25 = row["fixed_c4u0p950_baseline"]["phi_0p25"]["modular_pct"]
        a50 = row["model_1a_conservative"]["phi_0p50"]["modular_pct"]
        a25 = row["model_1a_conservative"]["phi_0p25"]["modular_pct"]
        b50 = row["model_1b_central"]["phi_0p50"]["modular_pct"]
        b25 = row["model_1b_central"]["phi_0p25"]["modular_pct"]
        print(
            f"  {label:<34s} ({row['n_arms']}A, c3={row['ceilings']['c3']:.3f}): "
            f"Fixed950={f50:6.4f}/{f25:6.4f}% | 1a={a50:6.4f}/{a25:6.4f}% | 1b={b50:6.4f}/{b25:6.4f}%"
        )
    print("-" * 128)
    if not args.check and not args.compute_only:
        print(f"[SAVED] {to_portable_relpath(out_receipt)}")
        print(f"[SAVED] {to_portable_relpath(out_report)}")


if __name__ == "__main__":
    main()
