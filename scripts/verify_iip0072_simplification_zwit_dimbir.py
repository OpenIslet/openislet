#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""
Fail-Closed Pure-Stdlib Verifier & Deterministic Receipt Generator for OpenIslet
Mega-Wave IIP-0072 / DEC-154 / GY-040 / OFFGRID_GUARD_029 (v1.6.0):
  - Blueprint Simplification (Delta K = -1: retire INS-L82I, keep InvVax, hold CCL22)
  - Primary Passive <= 3.5 um Non-Cross-Linked Linear Zwitterionic Polymer Brush Hypothesis
    * Exact-rational (Fraction / lossless Decimal) derived hard limits with ZERO float64
      rounding: brush thickness h <= 3.5 um, effective permeability P_rel in [0.75, 1.0],
      water-equivalent path h_weq = h / P_rel <= 4.67 um (<= Gate A-0b 5.0 um), bilateral
      pore patency d_pore_net = d_pore_bare - 2*h >= 10.0 um, denominator-typed OCR caps,
      exact zero cross-linker (== 0), and mandatory verified coated oxygen >= 15.0 mmHg
      (uncoated < 15.0 mmHg without passing measured coated O2 ALWAYS fails; low-thickness
      or low-OCR regimes outside the continuum planar O2 model emit
      HOLD_OUTSIDE_SUPPORTED_O2_MODEL_REGIME rather than silently skipping O2!)
    * Strict duplicate-key-rejecting lossless Decimal JSON parser (`object_pairs_hook` +
      `parse_float=Decimal`) across EVERY JSON load (returning typed failure on malformed or
      duplicate-key JSON)
    * Honestly scoped partial Stage-0 pilot precheck
      (`PARTIAL_STAGE0_BIOPHYSICS_AND_FIXED_LOT_PILOT_PRECHECK_NON_AUTHORIZING`):
      - Explicitly scoped to FIXED-TESTED-LOTS Stage-0 pilot screening (`n >= 8` animals/arm,
        `>= 2` lots & `>= 4` units/lot on BOTH brush and concurrent bare-comparator arms,
        disjoint lot IDs, 1-to-1 matched concurrent control assignment `matched_control_unit_id`
        + `cohort_block_id`, per-lot observed physical conditions `lot_conditions[lot_id]` for
        EVERY tested brush & bare lot, exact `min(po2_trace) == declared_worst_face` parity,
        mandatory canonical top-level `adjudicated_status`, exact F-test inter-lot homogeneity
        `p >= 0.10`, and per-lot margin consistency across every tested lot; formal sampled-lot
        population release inference requires multi-lot GMP replication!)
      - Uses scale-invariant, overflow-safe APPROXIMATE two-sample Welch-Fieller intervals for
        arithmetic arm-mean ratios (rescaling each arm independently by its own positive maximum
        magnitude into [-1, 1] with exact cancellation of r_hat^4 in Welch df and relative Fieller
        discriminant, zero absolute variance shortcut, exact-Decimal reportable positive lower
        bound >= Decimal("1e-12") applied before binary64 conversion, scale-invariant denominator
        check `a = 1 - t^2 * w2 <= 0` -> `HOLD_UNBOUNDED_RATIO_DENOMINATOR`, verified regularized
        incomplete-beta Student-t upper-tail bracket for `alpha in [1e-12, 0.0125]`; explicitly
        described as approximate under unequal variances with estimated Welch df!)
      - Explicitly delegates externally owned assays (`Readout-2` / `Rule S8` owned by live
        `wetlab_contract.py`, raw 3D iEC sprouting imaging, unit-level islet recovery /
        ISO 10993 / FTIR-NMR dossiers, canonical 9-receipt `GATE-41` adjudication owned by live
        `verify_wave7_cellgemma_2p24_rebase.py`, and written `GATE-46-FTO` counsel review)
        without re-implementing local proxies or synthetic test doubles!
  - Strict Live GATE-42:15 Uncoated-Only Isolation (`route_coated == False`; `allow_c = False`)
  - Permanent Pirfenidone (GATE-40) Retirement & Track-1-Only Cold-Storage GATE-41 Boundary
    * Enforces separate bound `failed_primary_comparator_article` + `fallback_article` records,
      consistent `bank_id` across candidate + both articles + archive + `lot_lineage_bridge`,
      exact ordered 9-stage declaration (`B-0a..B-4`), Track-1-only routing (`Y/R3P`, `B2/R2`;
      zero Track-2 / Design-A leakage), and lexical-root + descendant symlink-free, read-once
      SHA-256-verified loading of the real canonical live `GATE-41` adjudicator (zero TOCTOU,
      zero fake test doubles, all authority flags permanently `False`!).
  - Booking A Website Accounting pinned to Phase 1 v1.5.0 with live deterministic replay of
    all three primary policy-aligned Design D H2 = 0.92 held-fixed scenarios (73.0498% Strict /
    73.1988% Arch-1 / 74.0524% regulated Gate 28-A H1=90%) via SHA-256-pinned sibling
    verify_phase1_megawave_2p24.py (eval_megawave_state(..., mw_c5_dimbir_on=False), zero
    hardcoded unchecked constants!), parsed 30-key public JSON map (unqualified primary keys
    anchored strictly to H2 = 0.92 held fixed; every H2 = 0.93 sensitivity key explicitly
    prefixed megaWaveUncalibratedCondDesignDH2093Sens*), complete-sentence structured rendered public
    Core caveat, Hero Title/Subtitle, Notes-block, Starter-Pack, Graveyard Card, Asset-Scope, & changelog verification, & strict unique-row 4-tile Hero Stat Grid verification (+ 27
    negative mutation tests), tri-state HOLD-aware 2,304-state EV sweep (explicitly disclosing its modeled
    conditional MW-C5b Design D H2 = 0.93 branch + live-replayed H2 = 0.92 held-fixed EV comparison),
    raw-byte CR/CRLF-rejecting `--check`,
    shared canonical GY-040 row digest across frozen and installed merged layouts, and 100% pure
    in-memory self-tests (ZERO disk writes anywhere on the OS during bare or `--check`).

Strictly READ-ONLY against live OpenIslet and OpenIslet-Website repositories.
Zero AST assert statements; zero bare except handlers; 100% fail-closed under:
  PYTHONDONTWRITEBYTECODE=1 python3 -B -O -W error verify_iip0072_simplification_zwit_dimbir.py --check
  PYTHONDONTWRITEBYTECODE=1 python3 -B -O -W error verify_iip0072_simplification_zwit_dimbir.py --mode frozen --check --live-graveyard <path/to/idea_graveyard_v0.5.json>
"""

from __future__ import annotations

import argparse
import ast
import copy
from decimal import Decimal, InvalidOperation
from fractions import Fraction
import hashlib
import json
import math
import os
import re
import sys
import types
from pathlib import Path
from typing import Any, Callable, Mapping, Optional, Sequence

STAGING_DIR = Path(__file__).resolve().parent

if __package__:
    from . import engineering_priors as resp1
else:
    import engineering_priors as resp1

PINNED_PHASE1_SCHEMA_VERSION = "openislet_phase1_megawave_w8_w9_receipt_v1.5.0"
PINNED_PHASE1_PORTABLE_SHA256 = "b50d6c6ff524ce9c271307979a0ffac3801aad0ba5938c9c3cfb562fe9b0e454"
PINNED_PHASE1_FILE_SHA256 = "00632b86f0f4b183f52a657668358cce3310889ff92084cf38a6a05806b6af3c"
PINNED_PHASE1_SCRIPT_SHA256 = "6af87f7cef532a1925607955950b534a43c2c5d3251c5918bf6d23de67a0fd1d"
HISTORICAL_V150_PHASE1_SCRIPT_SHA256 = "cfe51cc25e9b10b645fdd2beb4d5ea4a95bbfdaa53f56ce6d1793dfeb30e7075"

# Cryptographic SHA-256 pin of the owning canonical GATE-41 verifier
PINNED_LIVE_GATE41_SCRIPT_SHA256 = "f86b70dcdf319e6d1cf8bb64c5ad5c1c99562719f9b11447f27fe8834cd6a1e8"

CONTRIBUTION_ID = "IIP-0072"
DECISION_ID = "DEC-154"
GRAVEYARD_CARD_ID = "GY-040"
GUARDRAIL_PREFIX = "OFFGRID_GUARD_029_"
LINKED_FTO_GATE_ID = "GATE-46-FTO"

# Biophysical constants pinned to biophysics_phase1_checks.py / GY-028 / Gate Resp-1
Q_IEQ_PURE_PMOL_MIN = float(resp1.RESP1_PURE_CAP)  # Historical transport reference, already 1.097× nominal
Q_IEQ_1P097X_PMOL_MIN = Q_IEQ_PURE_PMOL_MIN
Q_IEQ_WHOLE_PREP_PMOL_MIN = float(resp1.RESP1_WHOLE_CAP)
Q_IEQ_PURE_MOL_S = Q_IEQ_PURE_PMOL_MIN * 1e-12 / 60.0
D_O2_WATER_37C = 2.75e-5                      # cm^2/s in water at 37 C
D_O2_ALGINATE_37C = 2.0e-5                    # cm^2/s in 1.5% alginate at 37 C
ALPHA_O2_KRBH = 1.27e-9                       # mol/(cm^3 * mmHg) (GY-028)
BILAYER_IEQ_PER_FACE_CM2 = 750.0              # 1,500 IEQ/cm^2 bilayer = 750 per face
TMTD_CLINICAL_IEQ = 500_000.0
TMTD_RADIUS_CM = 0.075                        # 750 um radius = 1.5 mm sphere diameter
TMTD_PACKING_FRAC = 0.60
P_EXT_MMHG = 40.0
HYPOXIA_FLOOR_MMHG = 15.0

# Exact arbitrary-precision rational constants (ZERO float64 truncation on derived hard limits!)
FRAC_ZERO = Fraction(0, 1)
FRAC_HYPOXIA_FLOOR = Fraction(15, 1)
FRAC_P_EXT = Fraction(40, 1)
FRAC_GATE41_B0B_O2_FLOOR = Fraction(40, 1)
FRAC_GATE41_B0B_O2_CEIL = Fraction(160, 1)
FRAC_BRUSH_H_MAX = Fraction(35, 10)           # 3.5 um hard cap
FRAC_BRUSH_H_MODEL_MIN = Fraction(1, 1000)    # 0.001 um minimum continuum planar brush regime
FRAC_BRUSH_DREL_MIN = Fraction(75, 100)       # 0.75 effective relative O2 permeability floor
FRAC_BRUSH_DREL_MAX = Fraction(1, 1)          # 1.0 physical upper bound
FRAC_HWEQ_MAX = Fraction(467, 100)            # 4.67 um binding OFFGRID_GUARD_029 limit
FRAC_GATE_A0B_HWEQ_MAX = Fraction(5, 1)       # 5.0 um Gate A-0b hard cap
FRAC_PORE_NET_MIN = Fraction(10, 1)           # 10.0 um net bilateral pore aperture floor
FRAC_BARE_PORE_MAX = Fraction(100, 1)         # 100.0 um upper physical bound for vascularizing outer ePTFE struts (matching IIP-0069)
FRAC_OCR_MODEL_MIN = Fraction(1, 100)         # 0.01 pmol/(min*IEQ) minimum continuum OCR regime
FRAC_WHOLE_PREP_OCR_MAX = Fraction(resp1.RESP1_WHOLE_CAP)
FRAC_ALPHA_MIN = Fraction(1, 10**12)
FRAC_ALPHA_MAX = Fraction(125, 10000)         # 0.0125 Bonferroni per-endpoint ceiling
FRAC_DESIGN_D_H2_MAX = Fraction(93, 100)      # 0.93 native autologous Design D H2 ceiling
FRAC_BILAYER_IEQ_PER_FACE = Fraction(750, 1)
FRAC_D_O2_WATER_37C = Fraction(275, 10**7)    # 2.75e-5 cm^2/s
FRAC_ALPHA_O2_KRBH = Fraction(127, 10**11)    # 1.27e-9 mol/(cm^3 * mmHg)
FRAC_OBS_PARITY_TOL = Fraction(1, 10000)      # 1e-4 mmHg / um header-display parity where applicable

OCR_DENOMINATOR_CAPS: dict[str, float] = {
    "PURE_ENDOCRINE_BASELINE": Q_IEQ_PURE_PMOL_MIN,
    "PURE_ENDOCRINE_1P097X_LOT_CAP": Q_IEQ_1P097X_PMOL_MIN,
    "WHOLE_PREP": Q_IEQ_WHOLE_PREP_PMOL_MIN,
}
OCR_DENOMINATOR_CAPS_FRAC: dict[str, Fraction] = {
    "PURE_ENDOCRINE_BASELINE": Fraction(resp1.RESP1_PURE_CAP),
    "PURE_ENDOCRINE_1P097X_LOT_CAP": Fraction(resp1.RESP1_PURE_CAP),
    "WHOLE_PREP": FRAC_WHOLE_PREP_OCR_MAX,
}

# Co-primary Stage-0 NI Bonferroni family-wise error control (4 dossier co-primary endpoints; 3 in-vivo here)
CO_PRIMARY_NI_ENDPOINTS_COUNT = 4
BONFERRONI_ALPHA_MAX = 0.0125  # 1 - (1 - 0.0125)^4 = 4.9070% <= 5.0%
INTER_LOT_HOMOGENEITY_P_MIN = 0.10  # Conservative ANOVA F-test homogeneity outcome diagnostic for fixed-lot pooling
ASSAY_REPORTABLE_POSITIVE_MIN = 1e-12  # Display mirror of exact Decimal reportable lower bound
ASSAY_REPORTABLE_POSITIVE_MIN_DEC = Decimal("1e-12")  # Exact Decimal reportable lower bound (applied BEFORE binary64 float conversion!)
TMTD_ENGINEERING_VOLUME_CUTOFF_ML = 50.0  # Subcutaneous engineering implant-volume budget (modeled normoxic min ~81.09 mL)
ANIMAL_ID_ALIAS_KEYS = ("subject_id", "recipient_animal_id", "host_animal_id", "mouse_id", "rodent_id", "animal")

# Channel-a exact subadditive constants (Wave-6 F_a = 6.5 pp)
F_A_BASE_PP = 6.5
W6_FA_FACTORS_FULL_PP = (2.8, 1.8, 0.6, 0.9)  # InvVax, SHIELD, INS-L82I, CCL22

# Tri-state HOLD-aware p_hold sweep keys matching Phase 1 v1.5.0
TRISTATE_P_HOLD_SPECS: tuple[tuple[str, float], ...] = (
    ("p_hold_0p00_all_nonpass_eligible_upper_sensitivity", 0.00),
    ("p_hold_0p25", 0.25),
    ("p_hold_0p50", 0.50),
    ("p_hold_0p75", 0.75),
    ("p_hold_1p00_no_fallback_credit_endpoint", 1.00),
)

# Canonical live GATE-41 exact ordered 9-receipt chain (GATE-41:47-49,58-59)
CANONICAL_GATE41_9_RECEIPT_CHAIN = (
    "B-0a",
    "B-0b",
    "B-1",
    "B-2",
    "B-2b-bench",
    "B-0a-exact",
    "B-2b-exact",
    "B-3",
    "B-4",
)

# Eligible (product_id, route) pairs per live GATE-41:45,51-53 and IIP-0072 boundaries
ELIGIBLE_TRACK1_COATED_PAIRS = frozenset(
    {
        ("ISLET1_DESIGN_Y_V3", "R3P"),     # Primary scope
        ("ISLET1_DESIGN_B_V090", "R2"),    # Conditional scope
    }
)
ELIGIBLE_TRACK2_PASSIVE_BRUSH_PAIRS = frozenset(
    {
        ("ISLET1_TRACK2_OPEN_V1", "R3P"),
        ("ISLET1_TRACK2_OPEN_V1", "R2"),
    }
)
APPROVED_GATE41_OFFLINE_VERDICTS: dict[tuple[str, str], tuple[str, str]] = {
    ("ISLET1_DESIGN_Y_V3", "R3P"): ("PRIMARY", "PASS_STAGE0_OFFLINE_VERIFIED_PENDING_LIVE_LEDGER"),
    ("ISLET1_DESIGN_B_V090", "R2"): ("DEFERRED_NON_PRIMARY", "DEFERRED_TRACK_QUALIFICATION_NON_PRIMARY"),
}

HEX64_RE = re.compile(r"\A[0-9a-f]{64}\Z")
SAFE_REL_FILENAME_RE = re.compile(r"\A[A-Za-z0-9._-]{1,128}\Z")

SUBMISSION_MARKDOWN_FILES = (
    "IIP_0072_SIMPLIFICATION_LINEAR_ZWIT_BRUSH_AND_DESIGN_D_IBMIR.md",
    "DEC_154_ENTRY.md",
    "WEBSITE_BOOKING_A_DELTA_SPEC.md",
)

# Public-export hygiene scanners (constructed without embedding host-specific literals or PII)
_SLASH = chr(47)
_HOST_USER_TOKEN = Path.home().name
BANNED_PATH_PATTERNS = (
    re.compile(_SLASH + "Us" + "ers" + _SLASH),
    re.compile(_SLASH + "t" + "mp" + _SLASH),
    re.compile(_SLASH + "pri" + "vate" + _SLASH + "t" + "mp"),
    re.compile(_SLASH + "ho" + "me" + _SLASH + r"[a-z][a-z0-9_-]{1,31}" + _SLASH),
)
_INTERNAL_TOKEN_PARTS = (
    ("As", "tra"),
    ("Ne", "on"),
    ("S", "ol"),
    ("Ar", "gon"),
    ("Mu", "se"),
    ("K", "ev"),
)
BANNED_INTERNAL_NAME_PATTERNS = tuple(
    re.compile(r"\b" + a + b + r"\b", re.IGNORECASE) for a, b in _INTERNAL_TOKEN_PARTS
) + (
    (re.compile(re.escape(_HOST_USER_TOKEN), re.IGNORECASE),)
    if len(_HOST_USER_TOKEN) >= 3
    else ()
)
UNAUTHORIZED_GATE_PATTERN = re.compile(r"\bGATE-4[7-9]\b|\bGATE-[5-9]\d\b")

# Caches for cryptographically pinned canonical live Wave-7 / GATE-41 & Phase-1 v1.5.0 evaluators
_LIVE_WAVE7_MODULE_CACHE: dict[Path, types.ModuleType] = {}
_PHASE1_MODULE_CACHE: dict[tuple[Path, Path], types.ModuleType] = {}

PARTIAL_SCREEN_SCOPE_MANIFEST: dict[str, Any] = {
    "screen_kind": "PARTIAL_STAGE0_BIOPHYSICS_AND_FIXED_LOT_PILOT_PRECHECK_NON_AUTHORIZING",
    "inference_target": "FIXED_TESTED_LOTS_STAGE0_PILOT_UNIQUE_ANIMAL_ID_WITH_OUTCOME_DIAGNOSTICS",
    "ratio_interval_method": "SCALE_INVARIANT_APPROXIMATE_WELCH_FIELLER_WITH_EXACT_IBETA_STUDENT_T",
    "enforced_here": [
        "hard_structural_gy040_and_design_a_firewall",
        "exact_rational_biophysics_pore_hweq_ocr_crosslinker_and_mandatory_o2",
        "per_lot_observed_physical_conditions_ocr_denominator_and_same_article_po2_trace_min_parity",
        "globally_unique_validated_animal_id_across_arms_and_1_to_1_matched_control_bijection",
        "fixed_tested_lots_pilot_in_vivo_ni_with_anova_homogeneity_and_per_lot_consistency_outcome_diagnostics",
        "consistent_bank_id_and_lot_lineage_bridge_across_linked_articles",
        "track1_only_gate41_routing_and_lexical_symlink_free_sha256_pinned_live_gate41_boundary",
        "strict_duplicate_key_rejecting_lossless_decimal_json_parsing",
    ],
    "delegated_to_external_owning_protocols_not_adjudicated_here": [
        "sampled_lot_population_release_inference_requiring_multi_lot_gmp_replication",
        "readout2_two_pulse_gsis_and_rule_s8_owned_by_live_wetlab_contract_py",
        "in_vitro_3d_plvap_iec_sprouting_raw_imaging_and_morphology",
        "unit_level_islet_recovery_and_iso10993_ftir_nmr_analytical_dossiers",
        "canonical_gate41_9_receipt_adjudication_owned_by_live_verify_wave7_cellgemma_2p24_rebase_py",
        "phase_a_and_phase_b_written_patent_counsel_fto_under_gate46_fto",
    ],
}


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"FAIL-CLOSED IIP-0072 VERIFIER ERROR: {msg}")


def to_exact_decimal(val: Any) -> Optional[Decimal]:
    """Losslessly converts finite Decimal, int (non-bool), or finite float to exact Decimal."""
    if isinstance(val, bool):
        return None
    if isinstance(val, Decimal):
        if not val.is_finite():
            return None
        if val.is_zero():
            return Decimal(0)
        if abs(val.adjusted()) > 300:
            return None
        return val
    if isinstance(val, int):
        if val.bit_length() > 1000 or abs(val) > 10**300:
            return None
        return Decimal(val)
    if isinstance(val, float):
        if not math.isfinite(val):
            return None
        try:
            d = Decimal(str(val))
            if not d.is_finite():
                return None
            if d.is_zero():
                return Decimal(0)
            if abs(d.adjusted()) > 300:
                return None
            return d
        except (InvalidOperation, ValueError):
            return None
    return None


def to_exact_fraction(val: Any) -> Optional[Fraction]:
    """Losslessly converts finite Fraction, Decimal, int (non-bool), or finite float to exact Fraction."""
    if isinstance(val, bool):
        return None
    if isinstance(val, Fraction):
        return val
    d = to_exact_decimal(val)
    if d is None:
        return None
    try:
        return Fraction(d)
    except (OverflowError, ValueError):
        return None


def _decimals_to_float(obj: Any) -> Any:
    """Converts Decimal/Fraction leaves to standard floats when passing JSON dicts to live evaluators."""
    if isinstance(obj, (Decimal, Fraction)):
        return float(obj)
    if isinstance(obj, Mapping):
        return {k: _decimals_to_float(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_decimals_to_float(v) for v in obj]
    return obj


def is_finite_real(val: Any) -> bool:
    return to_exact_decimal(val) is not None


def is_strict_literal_str(val: Any) -> bool:
    return isinstance(val, str) and len(val) > 0 and val == val.strip() and "\n" not in val and "\r" not in val


def is_authentic_sha256(val: Any) -> bool:
    if not isinstance(val, str) or HEX64_RE.fullmatch(val) is None:
        return False
    return len(set(val)) >= 4


class DuplicateJsonKeyError(ValueError):
    """Raised when a JSON object contains duplicate keys at any nesting level."""


def strict_parse_json(raw: str, *, parse_decimals: bool = True) -> Any:
    """
    Strict JSON loader rejecting duplicate keys at EVERY nesting level and rejecting
    non-finite JSON constants (NaN/Infinity), parsing floats losslessly as Decimal by default.
    """
    def _no_dups(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise DuplicateJsonKeyError(f"Duplicate JSON object key rejected: {k!r}")
            out[k] = v
        return out

    def _reject_const(token: str) -> Any:
        raise ValueError(f"Non-finite JSON constant rejected: {token!r}")

    if parse_decimals:
        return json.loads(
            raw,
            object_pairs_hook=_no_dups,
            parse_constant=_reject_const,
            parse_float=Decimal,
        )
    return json.loads(raw, object_pairs_hook=_no_dups, parse_constant=_reject_const)


def canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(
        _decimals_to_float(obj),
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=False,
        allow_nan=False,
    ).encode("utf-8")


def check_all_finite(obj: Any, path: str = "root") -> None:
    if isinstance(obj, dict):
        for k, v in obj.items():
            check_all_finite(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            check_all_finite(v, f"{path}[{idx}]")
    elif isinstance(obj, float):
        require(math.isfinite(obj), f"Non-finite float at {path}: {obj}")


# ------------------------------------------------------------------
# Pure-Stdlib Exact Regularized Incomplete Beta, Student-t & F-Dist
# ------------------------------------------------------------------
def _betacf(a: float, b: float, x: float) -> float:
    """Modified Lentz continued fraction for regularized incomplete beta I_x(a, b)."""
    eps = 3.0e-15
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
    for m in range(1, 500):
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
        if abs(delta - 1.0) <= eps:
            break
    return h


def _reg_incomplete_beta(a: float, b: float, x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbeta = math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)
    front = math.exp(a * math.log(x) + b * math.log1p(-x) - lbeta)
    if x < (a + 1.0) / (a + b + 2.0):
        return front * _betacf(a, b, x) / a
    return 1.0 - front * _betacf(b, a, 1.0 - x) / b


def student_t_upper_tail(t_pos: float, df: float) -> float:
    """Exact pure-stdlib upper-tail probability P(T_df > t_pos) for t_pos >= 0, df >= 1."""
    if t_pos <= 0.0:
        return 0.5
    x = df / (df + t_pos * t_pos)
    return 0.5 * _reg_incomplete_beta(0.5 * df, 0.5, x)


def f_dist_upper_tail(f_stat: float, df1: float, df2: float) -> float:
    """Exact pure-stdlib upper-tail probability P(F_{df1, df2} > f_stat) for f_stat >= 0."""
    if f_stat <= 0.0:
        return 1.0
    x = df2 / (df2 + df1 * f_stat)
    return _reg_incomplete_beta(0.5 * df2, 0.5 * df1, x)


def student_t_critical_alpha(df: float, alpha: float) -> float:
    """
    Exact pure-stdlib one-sided Student-t upper critical quantile t_{df, 1-alpha}
    solving P(T_df > t) = alpha directly via regularized incomplete beta bisection
    over the verified supported domain alpha in [1e-12, 0.25], with explicit bracket
    verification (never silently stopping at an unverified finite bound).
    """
    require(is_finite_real(df) and float(df) >= 1.0, f"Invalid Student-t df={df}")
    require(is_finite_real(alpha) and 1e-12 <= float(alpha) <= 0.25, f"Unsupported Student-t alpha={alpha}")
    df_f = float(df)
    a_f = float(alpha)
    lo = 0.0
    hi = 1.0
    while student_t_upper_tail(hi, df_f) > a_f and hi < 1e15:
        hi *= 2.0
    require(
        student_t_upper_tail(hi, df_f) <= a_f,
        f"Student-t upper bracket verification failed for df={df_f}, alpha={a_f}",
    )
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if student_t_upper_tail(mid, df_f) > a_f:
            lo = mid
        else:
            hi = mid
        if hi - lo <= 1e-13 * max(1.0, hi):
            break
    return 0.5 * (lo + hi)


# ------------------------------------------------------------------
# Raw-Byte Receipt Verification & Symlink-Free Contained Live Loader
# ------------------------------------------------------------------
def verify_raw_receipt_bytes_content(
    disk_bytes: bytes,
    expected_bytes: bytes,
    expected_portable_sha: str,
    *,
    label: str = "<memory>",
) -> str:
    """Pure in-memory fail-closed raw-byte UTF-8 LF & SHA-256 check."""
    require(b"\r" not in disk_bytes, f"--check rejected CR/CRLF line endings in {label} (UTF-8 LF bytes required)")
    disk_sha = hashlib.sha256(disk_bytes).hexdigest()
    expected_sha = hashlib.sha256(expected_bytes).hexdigest()
    disk_obj = strict_parse_json(disk_bytes.decode("utf-8"), parse_decimals=False)
    require(
        disk_obj.get("portable_payload_sha256") == expected_portable_sha,
        f"--check portable_payload_sha256 mismatch: disk={disk_obj.get('portable_payload_sha256')} vs recomputed={expected_portable_sha}",
    )
    require(
        disk_bytes == expected_bytes and disk_sha == expected_sha,
        f"--check raw-byte serialization mismatch against {label} (disk_sha={disk_sha} vs expected={expected_sha})",
    )
    return disk_sha


def verify_raw_receipt_bytes(target_path: Path, expected_bytes: bytes, expected_portable_sha: str) -> str:
    require(target_path.is_file(), f"--check target receipt not found: {target_path}")
    return verify_raw_receipt_bytes_content(
        target_path.read_bytes(), expected_bytes, expected_portable_sha, label=target_path.name
    )


ARCHIVED_RECEIPT_SHA256 = "75a2e042ec94ab2ea2d0e1a6a317e7feb8b8eaa47b56d835e0930182a02427f1"
SUCCESSOR_RECEIPT_SHA256 = "9cdbf37c014fad8175e953052d06c26be99b5918a1e3cee489b75d144d47d165"
SCOPE_DOCUMENT_SHA256 = "acbe9a8c6ed9f7313952691a6ccf169351224caf45a946f47d551451cdfb2b7b"


def _check_installed_successor(archived: bytes, current: bytes) -> str:
    """Retain the registry-bound receipt. Only two source pins and the scope disclosure differ."""
    require(hashlib.sha256(archived).hexdigest() == ARCHIVED_RECEIPT_SHA256, "IIP-0072 archived receipt SHA-256 mismatch")
    expected = strict_parse_json(archived.decode("utf-8"), parse_decimals=False)
    old_digest = expected.pop("portable_payload_sha256")
    require(hashlib.sha256(canonical_json_bytes(expected)).hexdigest() == old_digest, "IIP-0072 archived payload mismatch")
    expected["pinned_live_gate41_script_sha256"] = PINNED_LIVE_GATE41_SCRIPT_SHA256
    expected["upstream_phase1_receipt_pins"]["pinned_phase1_script_sha256"] = PINNED_PHASE1_SCRIPT_SHA256
    documents = expected["hygiene_and_code_integrity"]["submission_markdown_sha256s"]
    documents["IIP_0072_SIMPLIFICATION_LINEAR_ZWIT_BRUSH_AND_DESIGN_D_IBMIR.md"] = SCOPE_DOCUMENT_SHA256
    expected["portable_payload_sha256"] = hashlib.sha256(canonical_json_bytes(expected)).hexdigest()
    translated = (json.dumps(expected, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")
    digest = verify_raw_receipt_bytes_content(current, translated, expected["portable_payload_sha256"], label="IIP-0072 successor")
    require(digest == SUCCESSOR_RECEIPT_SHA256, "IIP-0072 successor SHA-256 mismatch")
    return old_digest


def _resolve_contained_child(root_path: Path, *rel_parts: str) -> tuple[Path, Path]:
    """
    Verifies lexical root_path itself is NOT a symlink, resolves root_real strictly,
    rejects symlinks on every relative descendant segment inside root_real, and confirms
    child_real.is_relative_to(root_real) and is_file().
    Scope note: OS-level ancestor mount links strictly above root_path are outside this check.
    """
    lex_root = Path(root_path)
    require(
        not lex_root.is_symlink(),
        f"UNCONTAINED_OR_SYMLINK_TARGET_REJECTED: lexical root path is a symlink ({lex_root.name})",
    )
    try:
        root_real = lex_root.resolve(strict=True)
    except OSError as exc:
        raise RuntimeError(f"FAIL-CLOSED IIP-0072 VERIFIER ERROR: Approved root not found: {root_path} ({exc})") from exc
    require(root_real.is_dir(), f"Approved root is not a directory: {root_real}")
    cur = root_real
    for part in rel_parts:
        require(
            isinstance(part, str) and len(part) > 0 and part not in (".", "..") and "/" not in part and "\\" not in part,
            f"UNCONTAINED_OR_SYMLINK_TARGET_REJECTED: invalid relative path segment {part!r}",
        )
        cur = cur / part
        require(
            not cur.is_symlink(),
            f"UNCONTAINED_OR_SYMLINK_TARGET_REJECTED: symlink disallowed at {cur.name}",
        )
    try:
        child_real = cur.resolve(strict=True)
    except OSError as exc:
        raise RuntimeError(f"FAIL-CLOSED IIP-0072 VERIFIER ERROR: Contained target not found: {cur.name} ({exc})") from exc
    require(
        child_real.is_relative_to(root_real) and child_real.is_file(),
        f"UNCONTAINED_OR_SYMLINK_TARGET_REJECTED: target escapes approved root ({child_real.name})",
    )
    return (root_real, child_real)


def _load_live_wave7_module(openislet_root: Path) -> types.ModuleType:
    """
    Loads canonical live verify_wave7_cellgemma_2p24_rebase.py read-only from
    <openislet_root>/scripts/verify_wave7_cellgemma_2p24_rebase.py:
      1. Rejects lexical symlinked openislet_root AND any symlinked descendant segment;
         enforces child_real.is_relative_to(root_real) and is_file().
      2. Reads raw_bytes ONCE and verifies SHA-256 == PINNED_LIVE_GATE41_SCRIPT_SHA256.
      3. Compiles and executes ONLY those verified in-memory bytes (zero TOCTOU re-open).
    """
    _, child_real = _resolve_contained_child(openislet_root, "scripts", "verify_wave7_cellgemma_2p24_rebase.py")
    raw_bytes = child_real.read_bytes()
    actual_sha = hashlib.sha256(raw_bytes).hexdigest()
    require(
        actual_sha == PINNED_LIVE_GATE41_SCRIPT_SHA256,
        f"UNVERIFIED_LIVE_GATE41_SCRIPT_SHA256: actual={actual_sha} != pinned={PINNED_LIVE_GATE41_SCRIPT_SHA256}",
    )
    # Recheck bytes before every cache hit. A path alone cannot authenticate a file.
    if child_real in _LIVE_WAVE7_MODULE_CACHE:
        return _LIVE_WAVE7_MODULE_CACHE[child_real]
    mod_name = f"openislet_canonical_live_gate41_{actual_sha[:12]}"
    mod = types.ModuleType(mod_name)
    mod.__file__ = str(child_real)
    mod.__package__ = ""
    sys.modules[mod_name] = mod
    exec(compile(raw_bytes, str(child_real), "exec"), mod.__dict__)
    _LIVE_WAVE7_MODULE_CACHE[child_real] = mod
    return mod


def load_live_gate41_evaluator(openislet_root: Path) -> Callable[[Mapping[str, Any]], Mapping[str, Any]]:
    """
    Loads the owning canonical live GATE-41 adjudicator (`evaluate_gate41_deucravacitinib_tyk2`)
    read-only from <openislet_root>/scripts/verify_wave7_cellgemma_2p24_rebase.py via read-once
    SHA-256-pinned in-memory execution.
    """
    mod = _load_live_wave7_module(openislet_root)
    fn = getattr(mod, "evaluate_gate41_deucravacitinib_tyk2", None)
    require(callable(fn), "evaluate_gate41_deucravacitinib_tyk2 missing from live verifier module")
    return fn


def load_pinned_phase1_module(
    phase1_script_path: Path,
    *,
    openislet_root: Optional[Path] = None,
    live_graveyard_path: Optional[Path] = None,
    eff_mode: str = "frozen",
    base_dir: Optional[Path] = None,
) -> types.ModuleType:
    """
    Loads the SHA-256-pinned Phase-1 v1.5.0 verifier (`verify_phase1_megawave_2p24.py`)
    read-once in memory (zero disk writes, zero importlib.util.spec_from_file_location,
    zero TOCTOU re-open) and returns the verified module so all Design D H2 = 0.92
    held-fixed deterministic & EV outputs are recomputed live rather than hardcoded.
    Pre-binds the cryptographically pinned canonical live Wave-7 module into sys.modules
    strictly for the duration of module exec and restores sys.modules/sys.path afterward.
    """
    _, script_real = _resolve_contained_child(phase1_script_path.parent, phase1_script_path.name)
    raw_bytes = script_real.read_bytes()
    require(b"\r" not in raw_bytes, "CR/CRLF line endings rejected in verify_phase1_megawave_2p24.py")
    actual_sha = hashlib.sha256(raw_bytes).hexdigest()
    require(
        actual_sha == PINNED_PHASE1_SCRIPT_SHA256,
        f"UNVERIFIED_PHASE1_SCRIPT_SHA256: actual={actual_sha} != pinned={PINNED_PHASE1_SCRIPT_SHA256}",
    )

    root_dir = base_dir if base_dir is not None else STAGING_DIR
    candidate_roots: list[Path] = []
    if openislet_root is not None:
        candidate_roots.append(openislet_root)
    else:
        if eff_mode == "installed":
            candidate_roots.append(root_dir.parent)
        if live_graveyard_path is not None and len(live_graveyard_path.parents) >= 3:
            candidate_roots.append(live_graveyard_path.parents[2])
        if os.environ.get("OPENISLET_ROOT"):
            candidate_roots.append(Path(os.environ["OPENISLET_ROOT"]))
        candidate_roots.append(Path.home() / "Developer" / "OpenIslet")

    resolved_oi_root: Optional[Path] = None
    for cand_r in candidate_roots:
        if (cand_r / "scripts" / "verify_wave7_cellgemma_2p24_rebase.py").is_file():
            resolved_oi_root = cand_r
            break
    require(
        resolved_oi_root is not None,
        "Cannot locate canonical live scripts/verify_wave7_cellgemma_2p24_rebase.py for Phase-1 v1.5.0 live replay "
        "(pass --openislet-root or set OPENISLET_ROOT)",
    )
    verified_oi_root: Path = resolved_oi_root
    w7_mod = _load_live_wave7_module(verified_oi_root)
    cache_key = (script_real, verified_oi_root.resolve(strict=True))
    if cache_key in _PHASE1_MODULE_CACHE:
        return _PHASE1_MODULE_CACHE[cache_key]

    mod_name = f"openislet_pinned_phase1_v150_{actual_sha[:12]}"
    p1_mod = types.ModuleType(mod_name)
    p1_mod.__file__ = str(script_real)
    p1_mod.__package__ = ""
    p1_mod.__dict__["_OPENISLET_EXPLICIT_WAVE7_SCRIPT_PATH"] = str(
        verified_oi_root / "scripts" / "verify_wave7_cellgemma_2p24_rebase.py"
    )

    saved_sys_path = list(sys.path)
    had_w7 = "verify_wave7_cellgemma_2p24_rebase" in sys.modules
    saved_w7 = sys.modules.get("verify_wave7_cellgemma_2p24_rebase")
    try:
        sys.modules["verify_wave7_cellgemma_2p24_rebase"] = w7_mod
        sys.modules[mod_name] = p1_mod
        exec(compile(raw_bytes, str(script_real), "exec"), p1_mod.__dict__)
    finally:
        sys.path[:] = saved_sys_path
        if had_w7 and saved_w7 is not None:
            sys.modules["verify_wave7_cellgemma_2p24_rebase"] = saved_w7
        else:
            sys.modules.pop("verify_wave7_cellgemma_2p24_rebase", None)

    eval_fn = getattr(p1_mod, "eval_megawave_state", None)
    require(callable(eval_fn), "eval_megawave_state missing from pinned Phase-1 v1.5.0 verifier module")
    _PHASE1_MODULE_CACHE[cache_key] = p1_mod
    return p1_mod


def load_pinned_phase1_evaluator(
    phase1_script_path: Path,
    *,
    openislet_root: Optional[Path] = None,
    live_graveyard_path: Optional[Path] = None,
    eff_mode: str = "frozen",
    base_dir: Optional[Path] = None,
) -> Callable[..., dict[str, Any]]:
    p1_mod = load_pinned_phase1_module(
        phase1_script_path,
        openislet_root=openislet_root,
        live_graveyard_path=live_graveyard_path,
        eff_mode=eff_mode,
        base_dir=base_dir,
    )
    eval_fn = getattr(p1_mod, "eval_megawave_state", None)
    require(callable(eval_fn), "eval_megawave_state missing from pinned Phase-1 v1.5.0 verifier module")
    return eval_fn


# ------------------------------------------------------------------
# Layout Resolution & GY-040 Schema Parity
# ------------------------------------------------------------------
def resolve_layout_paths(
    mode: str,
    phase1_receipt_arg: Optional[Path],
    live_graveyard_arg: Optional[Path],
    base_dir: Optional[Path] = None,
    phase1_script_arg: Optional[Path] = None,
    env: Optional[Mapping[str, str]] = None,
) -> dict[str, Any]:
    require(mode in ("auto", "frozen", "installed"), f"Unsupported --mode={mode!r}")
    settings = os.environ if env is None else env
    root_dir = base_dir if base_dir is not None else STAGING_DIR

    if mode == "auto":
        if (root_dir.parent / "shared" / "phase1_megawave_receipt.json").is_file():
            eff_mode = "frozen"
        elif (root_dir.parent / "data" / "graveyard" / "idea_graveyard_v0.5.json").is_file() and (
            root_dir.parent / "docs"
        ).is_dir():
            eff_mode = "installed"
        else:
            eff_mode = "frozen"
    else:
        eff_mode = mode

    if phase1_receipt_arg is not None:
        p1_path = phase1_receipt_arg
    elif eff_mode == "installed" and settings.get("OPENISLET_PHASE1_RECEIPT"):
        p1_path = Path(settings["OPENISLET_PHASE1_RECEIPT"])
    elif eff_mode == "frozen":
        frozen_sibling = root_dir.parent / "shared" / "phase1_megawave_receipt.json"
        staging_parent = root_dir.parents[1] / "phase1_megawave_receipt.json" if len(root_dir.parents) >= 2 else None
        if frozen_sibling.is_file():
            p1_path = frozen_sibling
        elif staging_parent is not None and root_dir.parent.name == "phase2_staging" and staging_parent.is_file():
            p1_path = staging_parent
        else:
            p1_path = frozen_sibling
    else:
        p1_path = root_dir.parent / "data" / "extracted" / "phase1_megawave_receipt.json"

    if phase1_script_arg is not None:
        p1_script = phase1_script_arg
    elif eff_mode == "installed" and settings.get("OPENISLET_PHASE1_SCRIPT"):
        p1_script = Path(settings["OPENISLET_PHASE1_SCRIPT"])
    elif eff_mode == "frozen":
        frozen_sibling_script = root_dir.parent / "shared" / "verify_phase1_megawave_2p24.py"
        receipt_sibling_script = p1_path.parent / "verify_phase1_megawave_2p24.py"
        staging_parent_script = (
            root_dir.parents[1] / "verify_phase1_megawave_2p24.py" if len(root_dir.parents) >= 2 else None
        )
        if frozen_sibling_script.is_file():
            p1_script = frozen_sibling_script
        elif receipt_sibling_script.is_file():
            p1_script = receipt_sibling_script
        elif staging_parent_script is not None and root_dir.parent.name == "phase2_staging" and staging_parent_script.is_file():
            p1_script = staging_parent_script
        else:
            p1_script = frozen_sibling_script
    else:
        inst_script = root_dir / "verify_phase1_megawave_2p24.py"
        receipt_sibling_script = p1_path.parent / "verify_phase1_megawave_2p24.py"
        if inst_script.is_file():
            p1_script = inst_script
        elif phase1_receipt_arg is not None and receipt_sibling_script.is_file():
            p1_script = receipt_sibling_script
        else:
            p1_script = inst_script

    if live_graveyard_arg is not None:
        gy_path = live_graveyard_arg
    elif eff_mode == "installed" and settings.get("OPENISLET_ROOT"):
        gy_path = Path(settings["OPENISLET_ROOT"]) / "data" / "graveyard" / "idea_graveyard_v0.5.json"
    elif eff_mode == "installed":
        gy_path = root_dir.parent / "data" / "graveyard" / "idea_graveyard_v0.5.json"
    else:
        in_snapshot_gy = root_dir.parent / "shared" / "idea_graveyard_v0.5.json"
        in_repo_gy = root_dir.parent / "data" / "graveyard" / "idea_graveyard_v0.5.json"
        if in_snapshot_gy.is_file():
            gy_path = in_snapshot_gy
        elif in_repo_gy.is_file():
            gy_path = in_repo_gy
        else:
            gy_path = in_snapshot_gy

    if eff_mode == "installed":
        docs_dir = root_dir.parent / "docs"
        receipt_default = root_dir.parent / "data" / "extracted" / "receipt_iip0072.json"
    else:
        docs_dir = root_dir
        receipt_default = root_dir / "receipt_iip0072.json"

    return {
        "effective_mode": eff_mode,
        "phase1_receipt": p1_path,
        "phase1_script": p1_script,
        "live_graveyard": gy_path,
        "docs_dir": docs_dir,
        "default_receipt": receipt_default,
    }


def validate_gy040_from_objects(
    *,
    eff_mode: str,
    live_gy: Mapping[str, Any],
    sibling_gy040: Optional[Mapping[str, Any]],
) -> dict[str, Any]:
    live_guards = live_gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]
    require(len(live_guards) >= 27, f"Expected >= 27 live off-grid guardrails, got {len(live_guards)}")
    # The original receipt describes GY-038..040. Never infer mandatory
    # fields by intersecting an evolving input (a missing key would erase its own check).
    required_common_keys = {
        "graveyard_card_id", "guardrail_id", "contribution_id", "curation_status",
        "evidence_basis_class", "severity_level", "status", "summary", "pmids",
        "cheapest_falsification_assay",
    }
    for row in live_guards:
        fields = required_common_keys
        if row.get("graveyard_card_id") == "GY-044":
            fields = (required_common_keys - {"cheapest_falsification_assay"}) | {"falsification_or_retirement_criteria"}
        missing_fields = sorted(fields - row.keys())
        require(not missing_fields, f"Missing graveyard fields {missing_fields} in {row.get('graveyard_card_id')}")
    live_card_ids = [g["graveyard_card_id"] for g in live_guards]
    live_guard_ids = [g["guardrail_id"] for g in live_guards]
    require(len(set(live_card_ids)) == len(live_card_ids), "Duplicate graveyard_card_id inside live graveyard")
    require(len(set(live_guard_ids)) == len(live_guard_ids), "Duplicate guardrail_id inside live graveyard")

    if eff_mode == "installed":
        matched = [g for g in live_guards if g.get("graveyard_card_id") == GRAVEYARD_CARD_ID]
        require(len(matched) == 1, f"Installed mode expects exactly 1 merged {GRAVEYARD_CARD_ID} row, found {len(matched)}")
        gy040 = matched[0]
        canonical_row_sha = hashlib.sha256(canonical_json_bytes(gy040)).hexdigest()
        if sibling_gy040 is not None:
            sibling_sha = hashlib.sha256(canonical_json_bytes(sibling_gy040)).hexdigest()
            require(
                sibling_sha == canonical_row_sha,
                f"Installed sibling GRAVEYARD_ENTRY_GY040.json diverges from merged graveyard row ({sibling_sha} vs {canonical_row_sha})",
            )
    else:
        require(sibling_gy040 is not None, "Missing GRAVEYARD_ENTRY_GY040.json in frozen mode")
        gy040 = sibling_gy040
        require(gy040["graveyard_card_id"] not in set(live_card_ids), "GY-040 collides with live graveyard_card_id")
        require(gy040["guardrail_id"] not in set(live_guard_ids), "GY-040 collides with live guardrail_id")
        canonical_row_sha = hashlib.sha256(canonical_json_bytes(gy040)).hexdigest()

    missing_keys = sorted(required_common_keys - set(gy040.keys()))
    require(not missing_keys, f"GY-040 missing live schema keys: {missing_keys}")
    require(gy040["graveyard_card_id"] == GRAVEYARD_CARD_ID, "GY-040 card ID mismatch")
    require(gy040["guardrail_id"].startswith(GUARDRAIL_PREFIX), "GY-040 guardrail_id prefix mismatch")
    require(gy040["contribution_id"] == CONTRIBUTION_ID, "GY-040 contribution_id mismatch")
    require(gy040.get("decision_id") == DECISION_ID, "GY-040 decision_id mismatch")
    require(gy040.get("gate_id") == LINKED_FTO_GATE_ID, "GY-040 gate_id mismatch")
    require(gy040["severity_level"] == "BLOCK", "GY-040 severity_level must be BLOCK")
    require(
        gy040.get("evidence_basis_class") == "direct_in_silico_krogh_fick_transport_mass_balance_and_preliminary_fto_scoping",
        f"GY-040 evidence_basis_class mismatch: {gy040.get('evidence_basis_class')!r}",
    )
    pmids_list = gy040["pmids"]
    require(
        isinstance(pmids_list, list)
        and len(pmids_list) >= 10
        and all(isinstance(p, str) and p.isdigit() for p in pmids_list)
        and len(set(pmids_list)) == len(pmids_list),
        "GY-040 pmids must be unique numeric ASCII strings",
    )
    return {
        "gy040": gy040,
        "canonical_row_sha256": canonical_row_sha,
        "required_common_keys": sorted(required_common_keys),
        "live_guardrails_count": len(live_guards),
        "pmid_count": len(pmids_list),
    }


def load_and_validate_gy040(*, eff_mode: str, live_graveyard_path: Path, docs_dir: Path) -> dict[str, Any]:
    require(live_graveyard_path.is_file(), f"Missing live graveyard JSON: {live_graveyard_path}")
    live_gy = strict_parse_json(live_graveyard_path.read_bytes().decode("utf-8"), parse_decimals=False)
    gy040_path = docs_dir / "GRAVEYARD_ENTRY_GY040.json"
    if gy040_path.is_file():
        gy040_raw = gy040_path.read_bytes()
        require(b"\r" not in gy040_raw, "CR/CRLF line endings rejected in GRAVEYARD_ENTRY_GY040.json")
        sibling_obj = strict_parse_json(gy040_raw.decode("utf-8"), parse_decimals=False)
    else:
        sibling_obj = None
    out = validate_gy040_from_objects(eff_mode=eff_mode, live_gy=live_gy, sibling_gy040=sibling_obj)
    out["live_gy_obj"] = live_gy
    return out


# ------------------------------------------------------------------
# Deterministic Biophysics & Channel-a Helpers
# ------------------------------------------------------------------
def subadditive_channel_reduction(f_base_pp: float, rel_reductions: Sequence[float], omega: float) -> float:
    if not rel_reductions:
        return 0.0
    s_ind = math.prod(1.0 - r for r in rel_reductions)
    s_max = 1.0 - max(rel_reductions)
    return f_base_pp * (1.0 - ((1.0 - omega) * s_ind + omega * s_max))


def planar_brush_exact_fractions(
    h_frac: Fraction,
    p_rel_frac: Fraction,
    q_frac: Fraction,
) -> tuple[Fraction, Fraction]:
    """
    Exact arbitrary-precision rational Fickian planar water-equivalent path (um)
    and diagnostic oxygen pressure drop (mmHg). ZERO float64 truncation!
    """
    h_weq = h_frac / p_rel_frac
    flux_o2 = FRAC_BILAYER_IEQ_PER_FACE * q_frac * Fraction(1, 60 * 10**12)
    dp_o2 = (flux_o2 * h_frac * Fraction(1, 10**4)) / (p_rel_frac * FRAC_D_O2_WATER_37C * FRAC_ALPHA_O2_KRBH)
    return (h_weq, dp_o2)


def planar_brush_metrics(
    h_um: Any,
    d_rel: Any,
    *,
    q_pmol_min_ieq: Any = Q_IEQ_PURE_PMOL_MIN,
) -> dict[str, float]:
    hf = to_exact_fraction(h_um)
    df = to_exact_fraction(d_rel)
    qf = to_exact_fraction(q_pmol_min_ieq)
    require(hf is not None and hf > FRAC_ZERO, f"Invalid h_um={h_um}")
    require(df is not None and FRAC_ZERO < df <= FRAC_BRUSH_DREL_MAX, f"Invalid d_rel={d_rel}")
    require(qf is not None and qf > FRAC_ZERO, f"Invalid q_pmol_min_ieq={q_pmol_min_ieq}")
    h_weq, dp_o2 = planar_brush_exact_fractions(hf, df, qf)  # type: ignore[arg-type]
    return {
        "h_um": round(float(hf), 4),
        "p_rel": round(float(df), 4),
        "d_rel": round(float(df), 4),
        "q_pmol_min_ieq": round(float(qf), 6),
        "h_weq_um": round(float(h_weq), 6),
        "dp_o2_mmhg": round(float(dp_o2), 6),
    }


def tmtd_sphere_metrics(ieq_per_sphere: float) -> dict[str, float]:
    require(is_finite_real(ieq_per_sphere) and float(ieq_per_sphere) > 0.0, f"Invalid ieq_per_sphere={ieq_per_sphere}")
    ieq_f = float(ieq_per_sphere)
    v_sphere_ml = (4.0 / 3.0) * math.pi * (TMTD_RADIUS_CM**3)
    n_spheres = TMTD_CLINICAL_IEQ / ieq_f
    implant_vol_ml = (n_spheres * v_sphere_ml) / TMTD_PACKING_FRAC
    rho_ieq_cm3 = ieq_f / v_sphere_ml
    v_o2 = rho_ieq_cm3 * Q_IEQ_PURE_MOL_S
    dp_mmhg = (v_o2 * (TMTD_RADIUS_CM**2)) / (6.0 * D_O2_ALGINATE_37C * ALPHA_O2_KRBH)
    p_core_mmhg = max(0.0, P_EXT_MMHG - dp_mmhg)
    return {
        "ieq_per_sphere": round(ieq_f, 4),
        "n_spheres": round(n_spheres, 2),
        "implant_vol_ml": round(implant_vol_ml, 4),
        "dp_o2_mmhg": round(dp_mmhg, 4),
        "p_core_mmhg": round(p_core_mmhg, 4),
        "passes_hypoxia_ge_15mmhg": bool(p_core_mmhg >= HYPOXIA_FLOOR_MMHG),
        "passes_surgical_vol_le_50ml": bool(implant_vol_ml <= TMTD_ENGINEERING_VOLUME_CUTOFF_ML),
    }


# ------------------------------------------------------------------
# Strict Trusted Evidence Store Loader (Duplicate-Key & Symlink Free)
# ------------------------------------------------------------------
def _resolve_trusted_evidence_json(
    evidence_store_dir: Optional[Path],
    expected_sha256: Any,
    *,
    virtual_store: Optional[Mapping[str, bytes]] = None,
    artifact_filename: Optional[str] = None,
    prefix: str,
) -> tuple[Optional[dict[str, Any]], Optional[str], Optional[str]]:
    if not is_authentic_sha256(expected_sha256):
        return (None, f"HOLD_{prefix}_UNAUTHENTICATED_ARTIFACT_SHA256", None)

    fname = f"{expected_sha256}.json" if artifact_filename is None else artifact_filename
    if not isinstance(fname, str) or SAFE_REL_FILENAME_RE.fullmatch(fname) is None or ".." in fname:
        return (None, None, f"BLOCK_{prefix}_INVALID_ARTIFACT_FILENAME")

    raw_bytes: Optional[bytes] = None
    if virtual_store is not None:
        if fname in virtual_store:
            raw_bytes = virtual_store[fname]
        elif str(expected_sha256) in virtual_store:
            raw_bytes = virtual_store[str(expected_sha256)]
        else:
            return (None, f"HOLD_{prefix}_ARTIFACT_NOT_FOUND_IN_EVIDENCE_STORE", None)
        if not isinstance(raw_bytes, bytes):
            return (None, None, f"BLOCK_{prefix}_ARTIFACT_NOT_BYTES")
    elif evidence_store_dir is not None:
        lex_store = Path(evidence_store_dir)
        if lex_store.is_symlink():
            return (None, None, f"BLOCK_{prefix}_EVIDENCE_STORE_SYMLINK_ESCAPE")
        try:
            store_root = lex_store.resolve(strict=True)
        except OSError:
            return (None, f"HOLD_{prefix}_EVIDENCE_STORE_DIR_MISSING", None)
        if not store_root.is_dir():
            return (None, f"HOLD_{prefix}_EVIDENCE_STORE_DIR_MISSING", None)
        raw_art_path = store_root / fname
        if raw_art_path.is_symlink():
            return (None, None, f"BLOCK_{prefix}_ARTIFACT_SYMLINK_ESCAPE")
        try:
            art_path = raw_art_path.resolve(strict=True)
        except OSError:
            return (None, f"HOLD_{prefix}_ARTIFACT_NOT_FOUND_IN_EVIDENCE_STORE", None)
        if not art_path.is_relative_to(store_root) or art_path.parent != store_root:
            return (None, None, f"BLOCK_{prefix}_ARTIFACT_PATH_ESCAPE")
        if not art_path.is_file():
            return (None, f"HOLD_{prefix}_ARTIFACT_NOT_FOUND_IN_EVIDENCE_STORE", None)
        raw_bytes = art_path.read_bytes()
    else:
        return (None, f"HOLD_{prefix}_UNRESOLVED_EVIDENCE_STORE", None)

    actual_sha = hashlib.sha256(raw_bytes).hexdigest()
    if actual_sha != expected_sha256:
        return (None, None, f"BLOCK_{prefix}_ARTIFACT_SHA256_MISMATCH")
    try:
        parsed = strict_parse_json(raw_bytes.decode("utf-8"), parse_decimals=True)
    except DuplicateJsonKeyError:
        return (None, None, f"BLOCK_{prefix}_DUPLICATE_JSON_KEY")
    except (RuntimeError, UnicodeDecodeError, ValueError):
        return (None, None, f"BLOCK_{prefix}_ARTIFACT_MALFORMED_JSON")
    if not isinstance(parsed, Mapping):
        return (None, None, f"BLOCK_{prefix}_ARTIFACT_NOT_MAPPING")
    return (dict(parsed), None, None)


# ------------------------------------------------------------------
# Role-Specific Oxygen, Trace-Min Parity, Crosslinker & Observation Checks
# ------------------------------------------------------------------
CANONICAL_NUMERIC_OBS_GROUPS: dict[str, tuple[str, ...]] = {
    "measured_coated_po2": (
        "measured_coated_worst_face_po2_mmhg",
        "coated_stack_worst_face_po2_mmhg",
        "measured_coated_po2_mmhg",
        "coated_worst_face_po2_mmhg",
        "coated_po2_mmhg",
        "worst_face_coated_po2_mmhg",
        "coated_article_worst_face_po2_mmhg",
        "inner_cluster_worst_face_po2_mmhg",
        "measured_worst_face_po2_mmhg",
        "worst_face_o2_mmhg",
        "worst_face_o2",
        "worst_face_po2_mmhg",
        "worst_face_po2",
        "coated_worst_face_o2_mmhg",
        "measured_coated_worst_face_o2_mmhg",
        "coated_o2_mmhg",
        "measured_worst_face_o2_mmhg",
        "po2_mmhg",
        "o2_mmhg",
        "min_po2_mmhg",
        "min_o2_mmhg",
        "worst_po2_mmhg",
        "worst_o2_mmhg",
    ),
    "cluster_surface_po2": (
        "cluster_surface_po2_mmhg",
        "cluster_surface_o2_mmhg",
    ),
    "core_po2": (
        "core_po2_mmhg",
        "core_o2_mmhg",
    ),
    "b0b_worst_face_o2": (
        "worst_face_o2_mmhg",
        "worst_face_o2",
    ),
    "uncoated_po2": (
        "uncoated_stack_worst_face_po2_mmhg",
        "uncoated_worst_face_po2_mmhg",
        "uncoated_po2_mmhg",
        "uncoated_worst_face_o2_mmhg",
        "uncoated_o2_mmhg",
    ),
    "bare_pore_aperture_um": ("bare_pore_aperture_um", "measured_bare_pore_aperture_um", "d_pore_bare_um", "bare_pore_um", "pore_size_um", "pore_aperture_um"),
    "brush_thickness_um": ("brush_thickness_um", "measured_brush_thickness_um", "hydrated_brush_thickness_um", "coating_thickness_um"),
    "brush_d_rel": ("brush_d_rel", "brush_p_rel", "measured_brush_p_rel", "measured_brush_d_rel"),
    "measured_lot_ocr_pmol_min_ieq": ("measured_lot_ocr_pmol_min_ieq", "lot_ocr_pmol_min_ieq", "measured_ocr_pmol_min_ieq", "ocr_pmol_min_ieq", "ocr_ieq", "unit_ocr_pmol_min_ieq"),
}
CANONICAL_STR_OBS_GROUPS: dict[str, tuple[str, ...]] = {
    "ocr_denominator": ("ocr_denominator", "ocr_denominator_basis", "lot_ocr_denominator", "ocr_denominator_mode"),
}
DERIVED_UNIT_PORE_NET_KEYS = frozenset({"d_pore_net_um", "net_pore_aperture_um", "hydrated_net_pore_um"})
DERIVED_UNIT_HWEQ_KEYS = frozenset({"h_weq_um", "water_equiv_diff_path_um"})
NON_ARTICLE_OXYGEN_META_KEYS = frozenset(
    {
        "inlet_po2_mmhg",
        "gate_resp1_inlet_po2_mmhg",
        "gate_resp1_po2_drop_mmhg",
        "sensor_po2_u95_mmhg",
        "exterior_po2_mmhg",
        "p_ext_mmhg",
        "hard_hypoxia_floor_min_po2_mmhg",
        "dp_o2_mmhg",
        "modeled_coated_stack_worst_face_po2_mmhg",
    }
)
GATE41_B0B_O2_KEYS = frozenset({"worst_face_o2_mmhg", "worst_face_o2"})
CLUSTER_SURFACE_PO2_KEYS = frozenset({"cluster_surface_po2_mmhg", "cluster_surface_o2_mmhg"})
CORE_PO2_KEYS = frozenset({"core_po2_mmhg", "core_o2_mmhg"})
TYPED_O2_ROLES = frozenset({"measured_coated_po2", "cluster_surface_po2", "core_po2", "b0b_worst_face_o2"})
CROSSLINKER_KEYS = frozenset({"crosslinker_mass_pct", "bifunctional_crosslinker_mass_pct", "crosslinker_mol_pct", "crosslinker_pct"})
CANONICAL_NI_STATUS_ENUM = frozenset({"PASS_NON_INFERIORITY", "CONFIRMED_FAIL_NON_INFERIORITY", "INCONCLUSIVE"})
UNIT_ARM_BRUSH = "BRUSH"
UNIT_ARM_BARE = "BARE_EPTFE_CONCURRENT"
SECONDARY_ARCHIVE_STATUS_KEYS = ("status", "verdict", "ni_status", "ni_verdict", "overall_status", "overall_verdict")


def _is_coated_po2_key(key_lower: str) -> bool:
    if (
        key_lower in CANONICAL_NUMERIC_OBS_GROUPS["uncoated_po2"]
        or key_lower in NON_ARTICLE_OXYGEN_META_KEYS
        or key_lower in CLUSTER_SURFACE_PO2_KEYS
        or key_lower in CORE_PO2_KEYS
    ):
        return False
    if "cluster_surface" in key_lower or "core_po2" in key_lower or "core_o2" in key_lower:
        return False
    if key_lower in CANONICAL_NUMERIC_OBS_GROUPS["measured_coated_po2"]:
        return True
    if any(tok in key_lower for tok in ("uncoated", "modeled", "predicted", "diagnostic", "inlet", "exterior", "drop", "u95", "floor_min", "dp_o2")):
        return False
    if "po2" in key_lower or "o2_mmhg" in key_lower:
        return True
    if ("worst_face" in key_lower or "coated" in key_lower) and "o2" in key_lower:
        return True
    return False


B0B_CONTAINER_KEYS = frozenset({"b0b_evidence", "gate_b0b_evidence", "b0b_receipt", "b0b"})
STAGE_IDENTITY_KEYS = ("stage", "receipt_stage", "gate_stage", "subgate", "sub_gate")


def _is_b0b_key(key_lower: str) -> bool:
    return key_lower in B0B_CONTAINER_KEYS


def _resolve_node_stage_b0b(node: Mapping[str, Any], *, inherited_b0b: bool, allow_b0b_floor: bool) -> bool:
    """Preserves explicit receipt stage semantics across arbitrary dicts/lists (B-0b vs B-3/whole-article)."""
    if not allow_b0b_floor:
        return False
    for sk in STAGE_IDENTITY_KEYS:
        sv = node.get(sk)
        if isinstance(sv, str) and sv.strip():
            norm = sv.strip().upper().replace("_", "-")
            return norm in ("B-0B", "GATE-B-0B", "B0B")
    return inherited_b0b


def _classify_o2_role(key_lower: str, *, inside_b0b: bool = False) -> Optional[str]:
    """Classifies physiological O2 observation keys by distinct physical measurement role."""
    if key_lower in CANONICAL_NUMERIC_OBS_GROUPS["uncoated_po2"] or key_lower in NON_ARTICLE_OXYGEN_META_KEYS:
        return None
    if inside_b0b and key_lower in GATE41_B0B_O2_KEYS:
        return "b0b_worst_face_o2"
    if key_lower in CLUSTER_SURFACE_PO2_KEYS or ("cluster_surface" in key_lower and ("po2" in key_lower or "o2" in key_lower)):
        return "cluster_surface_po2"
    if key_lower in CORE_PO2_KEYS or "core_po2" in key_lower or "core_o2" in key_lower:
        return "core_po2"
    if _is_coated_po2_key(key_lower):
        return "measured_coated_po2"
    return None


def _is_oxygen_container(val: Any) -> bool:
    if isinstance(val, Mapping):
        return True
    if isinstance(val, list) and len(val) > 0 and all(isinstance(elem, Mapping) for elem in val):
        return True
    return False


def _extract_oxygen_fractions(raw_val: Any) -> tuple[list[Fraction], bool]:
    if isinstance(raw_val, list):
        if len(raw_val) == 0:
            return ([], True)
        vals: list[Fraction] = []
        for elem in raw_val:
            f = to_exact_fraction(elem)
            if f is None:
                return (vals, True)
            vals.append(f)
        return (vals, False)
    f = to_exact_fraction(raw_val)
    if f is None:
        return ([], True)
    return ([f], False)


def _normalize_ni_status_claim(val: Any) -> Optional[str]:
    if not isinstance(val, str):
        return None
    up = val.strip().upper()
    if up in ("PASS", "PASSED", "PASS_NON_INFERIORITY", "QUALIFIED", "QUALIFIED_PASS"):
        return "PASS_NON_INFERIORITY"
    if up in ("FAIL", "FAILED", "CONFIRMED_FAIL", "CONFIRMED_FAIL_NON_INFERIORITY", "FAIL_NON_INFERIORITY"):
        return "CONFIRMED_FAIL_NON_INFERIORITY"
    if up in ("INCONCLUSIVE", "INCOMPLETE", "PENDING", "HOLD"):
        return "INCONCLUSIVE"
    return f"UNKNOWN:{up}"


def _scan_global_hard_oxygen_and_crosslinker(
    obj: Any,
    *,
    fail_reasons: list[str],
    prefix: str = "",
    allow_b0b_floor: bool = False,
    inside_b0b: bool = False,
    _depth: int = 0,
) -> None:
    """
    Unconditionally traverses EVERY dict/list node using exact Fraction arithmetic (ZERO slack):
      - Any physiological coated/worst-face/cluster-surface oxygen < Fraction(15, 1) ->
        immediate HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE + BLOCK_MEASURED_COATED_WORST_FACE_PO2_LT_15_MMHG
      - Inside a GATE-41 archive's `b0b_evidence`, enforces owning GATE-41 B-0b [40.0, 160.0] mmHg
      - Any nonzero cross-linker mass pct (!= Fraction(0)) -> HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE
    """
    pfx = f"{prefix}_" if prefix else ""
    if _depth > 64:
        fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
        fail_reasons.append(f"BLOCK_{pfx}EXCESSIVE_NESTING_DEPTH")
        return
    if isinstance(obj, Mapping):
        node_b0b = _resolve_node_stage_b0b(obj, inherited_b0b=inside_b0b, allow_b0b_floor=allow_b0b_floor)
        for k, v in obj.items():
            kl = str(k).lower()
            child_b0b = node_b0b or (allow_b0b_floor and _is_b0b_key(kl))
            o2_role = _classify_o2_role(kl, inside_b0b=child_b0b)
            if o2_role is not None and v is not None and not _is_oxygen_container(v):
                o2_vals, had_bad = _extract_oxygen_fractions(v)
                if had_bad:
                    fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                    fail_reasons.append(f"BLOCK_{pfx}NON_FINITE_COATED_PO2_OBSERVATION")
                for fv in o2_vals:
                    if o2_role == "b0b_worst_face_o2":
                        if fv <= FRAC_ZERO or fv > FRAC_GATE41_B0B_O2_CEIL:
                            fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                            fail_reasons.append(f"BLOCK_{pfx}GATE41_B0B_WORST_FACE_O2_OUT_OF_BOUNDS")
                        elif fv < FRAC_GATE41_B0B_O2_FLOOR:
                            fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                            fail_reasons.append(f"BLOCK_{pfx}GATE41_B0B_WORST_FACE_O2_LT_40_MMHG")
                            if fv < FRAC_HYPOXIA_FLOOR:
                                fail_reasons.append("BLOCK_MEASURED_COATED_WORST_FACE_PO2_LT_15_MMHG")
                    elif o2_role == "cluster_surface_po2":
                        if fv <= FRAC_ZERO or fv > FRAC_P_EXT:
                            fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                            fail_reasons.append(f"BLOCK_{pfx}CLUSTER_SURFACE_PO2_OUT_OF_BOUNDS")
                        elif fv < FRAC_HYPOXIA_FLOOR:
                            fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                            fail_reasons.append("BLOCK_MEASURED_COATED_WORST_FACE_PO2_LT_15_MMHG")
                            fail_reasons.append(f"BLOCK_{pfx}CLUSTER_SURFACE_PO2_LT_15_MMHG")
                    elif o2_role == "core_po2":
                        if fv <= FRAC_ZERO or fv > FRAC_P_EXT:
                            fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                            fail_reasons.append(f"BLOCK_{pfx}CORE_PO2_OUT_OF_BOUNDS")
                        elif fv < FRAC_HYPOXIA_FLOOR:
                            fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                            fail_reasons.append("BLOCK_MEASURED_COATED_WORST_FACE_PO2_LT_15_MMHG")
                            fail_reasons.append(f"BLOCK_{pfx}CORE_PO2_LT_15_MMHG")
                    else:
                        if fv <= FRAC_ZERO or fv > FRAC_P_EXT:
                            fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                            fail_reasons.append(f"BLOCK_{pfx}MEASURED_COATED_WORST_FACE_PO2_OUT_OF_BOUNDS")
                        elif fv < FRAC_HYPOXIA_FLOOR:
                            fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                            fail_reasons.append("BLOCK_MEASURED_COATED_WORST_FACE_PO2_LT_15_MMHG")
                            if pfx:
                                fail_reasons.append(f"BLOCK_{pfx}MEASURED_COATED_WORST_FACE_PO2_LT_15_MMHG")
            if kl in CROSSLINKER_KEYS and v is not None:
                xl_f = to_exact_fraction(v)
                if xl_f is None or xl_f != FRAC_ZERO:
                    fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                    fail_reasons.append(f"BLOCK_{pfx}NONZERO_CROSSLINKER_MASS_PCT")
            if isinstance(v, (Mapping, list)):
                _scan_global_hard_oxygen_and_crosslinker(
                    v, fail_reasons=fail_reasons, prefix=prefix, allow_b0b_floor=allow_b0b_floor, inside_b0b=child_b0b, _depth=_depth + 1
                )
    elif isinstance(obj, list):
        for item in obj:
            if isinstance(item, (Mapping, list)):
                _scan_global_hard_oxygen_and_crosslinker(
                    item, fail_reasons=fail_reasons, prefix=prefix, allow_b0b_floor=allow_b0b_floor, inside_b0b=inside_b0b, _depth=_depth + 1
                )


def _scan_article_physical_contradictions(
    objs: Sequence[Any],
    *,
    fail_reasons: list[str],
    scope_prefix: str = "",
    skip_top_keys: frozenset[str] = frozenset(),
    allow_b0b_floor: bool = False,
) -> Optional[Fraction]:
    """
    Collects ALL recognized physical observations within a single article scope (excluding
    explicitly separated sub-articles or per-lot dicts when scoped to a single article):
      - Rejects conflicting scalar observations across duplicate fields/aliases
      - Enforces exact `min(po2_trace) == declared_worst_face` agreement within the same
        article role (so a trace `[18.0, 16.0]` beside declared `17.8` is IMMEDIATELY REJECTED!)
      - Returns the exact-rational minimum observed trace value if any trace was present.
    """
    pfx = f"{scope_prefix}_" if scope_prefix else ""
    num_obs: dict[str, list[Fraction]] = {g: [] for g in CANONICAL_NUMERIC_OBS_GROUPS if g != "measured_lot_ocr_pmol_min_ieq"}
    ocr_obs_by_role: dict[tuple[str, Optional[str], Optional[str]], list[Fraction]] = {}
    ocr_den_by_role: dict[tuple[str, Optional[str]], list[str]] = {}
    trace_mins_by_role: dict[str, list[Fraction]] = {r: [] for r in TYPED_O2_ROLES}

    def _collect_trace_list_of_dicts(items: Sequence[Mapping[str, Any]], *, role_hint: str, in_b0b: bool) -> list[Fraction]:
        found: list[Fraction] = []
        for row in items:
            row_b0b = _resolve_node_stage_b0b(row, inherited_b0b=in_b0b, allow_b0b_floor=allow_b0b_floor)
            for rk, rv in row.items():
                rkl = str(rk).lower()
                r_role = _classify_o2_role(rkl, inside_b0b=row_b0b)
                if r_role == role_hint and rv is not None and not _is_oxygen_container(rv):
                    vals, had_bad = _extract_oxygen_fractions(rv)
                    if had_bad:
                        fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                        fail_reasons.append(f"BLOCK_{pfx}NON_FINITE_{role_hint.upper()}")
                    else:
                        found.extend(vals)
        return found

    def _walk(
        node: Any,
        is_root: bool,
        in_b0b: bool,
        ocr_role: str = "article_lot_ocr",
        ocr_den: Optional[str] = None,
        ocr_spec: Optional[str] = None,
        depth: int = 0,
    ) -> None:
        if depth > 64:
            fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
            fail_reasons.append(f"BLOCK_{pfx}EXCESSIVE_NESTING_DEPTH")
            return
        if isinstance(node, Mapping):
            node_b0b = _resolve_node_stage_b0b(node, inherited_b0b=in_b0b, allow_b0b_floor=allow_b0b_floor)
            raw_spec = node.get("specimen_id")
            node_spec = str(raw_spec) if is_strict_literal_str(raw_spec) else ocr_spec
            local_dens: list[str] = []
            for k, v in node.items():
                if is_root and k in skip_top_keys:
                    continue
                kl = str(k).lower()
                if kl in CANONICAL_STR_OBS_GROUPS["ocr_denominator"] and v is not None:
                    if not isinstance(v, str):
                        fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                        fail_reasons.append(f"BLOCK_{pfx}INVALID_OCR_DENOMINATOR")
                    else:
                        local_dens.append(v)
            if len(set(local_dens)) >= 2:
                fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
                fail_reasons.append("BLOCK_CONFLICTING_OCR_DENOMINATOR_OBSERVATIONS")
                if pfx:
                    fail_reasons.append(f"BLOCK_{pfx}CONFLICTING_OCR_DENOMINATOR_OBSERVATIONS")
            if local_dens:
                ocr_den_by_role.setdefault((ocr_role, node_spec), []).extend(local_dens)
            node_den = local_dens[0] if local_dens else ocr_den

            for k, v in node.items():
                if is_root and k in skip_top_keys:
                    continue
                kl = str(k).lower()
                child_b0b = node_b0b or (allow_b0b_floor and _is_b0b_key(kl))
                child_ocr_role, child_ocr_den, child_ocr_spec = ocr_role, node_den, node_spec
                if kl == "gate_resp1_whole_prep_ocr_record" or ("whole_prep" in kl and "ocr" in kl):
                    child_ocr_role, child_ocr_den = "gate_resp1_whole_prep_ocr", "WHOLE_PREP"
                elif kl == "gate_resp1_pure_endocrine_ocr_record" or ("pure_endocrine" in kl and "ocr" in kl):
                    child_ocr_role, child_ocr_den = "gate_resp1_pure_endocrine_ocr", "PURE_ENDOCRINE_BASELINE"
                elif kl == "readout2_evidence":
                    child_ocr_role, child_ocr_den = "readout2_gate_resp1", None

                if v is not None:
                    o2_role = _classify_o2_role(kl, inside_b0b=child_b0b)
                    if o2_role is not None:
                        if isinstance(v, list) and len(v) > 0 and all(isinstance(elem, Mapping) for elem in v):
                            t_vals = _collect_trace_list_of_dicts(v, role_hint=o2_role, in_b0b=child_b0b)
                            if t_vals:
                                trace_mins_by_role[o2_role].append(min(t_vals))
                            continue
                        if isinstance(v, Mapping):
                            _walk(v, False, child_b0b, child_ocr_role, child_ocr_den, child_ocr_spec, depth + 1)
                            continue
                        o2_vals, had_bad = _extract_oxygen_fractions(v)
                        if had_bad:
                            fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                            fail_reasons.append(f"BLOCK_{pfx}NON_FINITE_{o2_role.upper()}")
                        elif isinstance(v, list):
                            if o2_vals:
                                trace_mins_by_role[o2_role].append(min(o2_vals))
                        else:
                            num_obs[o2_role].extend(o2_vals)
                        continue
                    if kl in CANONICAL_NUMERIC_OBS_GROUPS["measured_lot_ocr_pmol_min_ieq"]:
                        fv = to_exact_fraction(v)
                        if fv is None:
                            fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                            fail_reasons.append(f"BLOCK_{pfx}NON_FINITE_MEASURED_LOT_OCR_PMOL_MIN_IEQ")
                        else:
                            ocr_obs_by_role.setdefault((ocr_role, node_den, node_spec), []).append(fv)
                        continue
                    for grp, aliases in CANONICAL_NUMERIC_OBS_GROUPS.items():
                        if grp in TYPED_O2_ROLES or grp == "measured_lot_ocr_pmol_min_ieq":
                            continue
                        if kl in aliases:
                            fv = to_exact_fraction(v)
                            if fv is None:
                                fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                                fail_reasons.append(f"BLOCK_{pfx}NON_FINITE_{grp.upper()}")
                            else:
                                num_obs[grp].append(fv)
                if isinstance(v, (Mapping, list)):
                    _walk(v, False, child_b0b, child_ocr_role, child_ocr_den, child_ocr_spec, depth + 1)
        elif isinstance(node, list):
            for item in node:
                if isinstance(item, (Mapping, list)):
                    _walk(item, False, in_b0b, ocr_role, ocr_den, ocr_spec, depth + 1)

    for o in objs:
        if o is not None:
            _walk(o, True, False)

    for grp, vals in num_obs.items():
        if len(vals) >= 2 and (max(vals) - min(vals)) > FRAC_OBS_PARITY_TOL:
            fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
            fail_reasons.append(f"BLOCK_CONFLICTING_{grp.upper()}_OBSERVATIONS")
            if pfx:
                fail_reasons.append(f"BLOCK_{pfx}CONFLICTING_{grp.upper()}_OBSERVATIONS")

    for _, dvals in ocr_den_by_role.items():
        if len(set(dvals)) >= 2:
            fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
            fail_reasons.append("BLOCK_CONFLICTING_OCR_DENOMINATOR_OBSERVATIONS")
            if pfx:
                fail_reasons.append(f"BLOCK_{pfx}CONFLICTING_OCR_DENOMINATOR_OBSERVATIONS")

    ocr_conflict_found = False
    for _, ovals in ocr_obs_by_role.items():
        if len(ovals) >= 2 and (max(ovals) - min(ovals)) > FRAC_OBS_PARITY_TOL:
            ocr_conflict_found = True
            break
    if not ocr_conflict_found:
        # Also reconcile unspecimened article-level OCR values where one source omitted ocr_denominator
        untyped_art_ocr = ocr_obs_by_role.get(("article_lot_ocr", None, None), [])
        typed_art_dens = [
            (dk, vs)
            for (rk, dk, sk), vs in ocr_obs_by_role.items()
            if rk == "article_lot_ocr" and sk is None and dk is not None
        ]
        if untyped_art_ocr and len(typed_art_dens) == 1:
            combined_art = untyped_art_ocr + typed_art_dens[0][1]
            if len(combined_art) >= 2 and (max(combined_art) - min(combined_art)) > FRAC_OBS_PARITY_TOL:
                ocr_conflict_found = True
    if ocr_conflict_found:
        fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
        fail_reasons.append("BLOCK_CONFLICTING_MEASURED_LOT_OCR_PMOL_MIN_IEQ_OBSERVATIONS")
        if pfx:
            fail_reasons.append(f"BLOCK_{pfx}CONFLICTING_MEASURED_LOT_OCR_PMOL_MIN_IEQ_OBSERVATIONS")

    overall_trace_min: Optional[Fraction] = None
    for o2_role, tmins in trace_mins_by_role.items():
        if not tmins:
            continue
        if len(tmins) >= 2 and min(tmins) != max(tmins):
            fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
            fail_reasons.append(f"BLOCK_{pfx}CONFLICTING_PO2_TRACE_MINIMA")
        r_min = min(tmins)
        if o2_role == "measured_coated_po2":
            overall_trace_min = r_min
        declared_scalars = num_obs[o2_role]
        if declared_scalars:
            for ds in declared_scalars:
                if ds != r_min:
                    fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
                    fail_reasons.append("BLOCK_TRACE_MIN_DISAGREES_WITH_DECLARED_WORST_FACE_PO2")
                    if pfx:
                        fail_reasons.append(f"BLOCK_{pfx}TRACE_MIN_DISAGREES_WITH_DECLARED_WORST_FACE_PO2")
                    break
    return overall_trace_min


def _scan_nested_adverse_evidence(
    obj: Any,
    *,
    claimed_pass: bool,
    fail_reasons: list[str],
    prefix: str,
    allow_b0b_floor: bool = False,
    inside_b0b: bool = False,
    _depth: int = 0,
) -> None:
    if _depth > 64:
        fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
        fail_reasons.append(f"BLOCK_{prefix}_EXCESSIVE_NESTING_DEPTH")
        return
    if isinstance(obj, Mapping):
        node_b0b = _resolve_node_stage_b0b(obj, inherited_b0b=inside_b0b, allow_b0b_floor=allow_b0b_floor)
        for k, v in obj.items():
            kl = str(k).lower()
            child_b0b = node_b0b or (allow_b0b_floor and _is_b0b_key(kl))
            o2_role = _classify_o2_role(kl, inside_b0b=child_b0b)
            if o2_role is not None and v is not None and not _is_oxygen_container(v):
                o2_vals, had_bad = _extract_oxygen_fractions(v)
                if had_bad:
                    fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                    fail_reasons.append(f"BLOCK_{prefix}_NON_FINITE_NESTED_COATED_PO2")
                for fv in o2_vals:
                    if o2_role == "b0b_worst_face_o2":
                        if fv < FRAC_GATE41_B0B_O2_FLOOR:
                            fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                            fail_reasons.append(f"BLOCK_{prefix}_GATE41_B0B_WORST_FACE_O2_LT_40_MMHG")
                    if fv < FRAC_HYPOXIA_FLOOR:
                        fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                        fail_reasons.append("BLOCK_MEASURED_COATED_WORST_FACE_PO2_LT_15_MMHG")
                        if o2_role == "cluster_surface_po2":
                            fail_reasons.append(f"BLOCK_{prefix}_CLUSTER_SURFACE_PO2_LT_15_MMHG")
                        elif o2_role == "core_po2":
                            fail_reasons.append(f"BLOCK_{prefix}_CORE_PO2_LT_15_MMHG")
                        else:
                            fail_reasons.append(f"BLOCK_{prefix}_MEASURED_COATED_WORST_FACE_PO2_LT_15_MMHG")
            if kl in CROSSLINKER_KEYS and v is not None:
                xl_f = to_exact_fraction(v)
                if xl_f is None or xl_f != FRAC_ZERO:
                    fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                    fail_reasons.append(f"BLOCK_{prefix}_NONZERO_CROSSLINKER_MASS_PCT")

            if claimed_pass:
                if kl in ("status", "verdict", "outcome", "qc_status", "adjudicated_status", "ni_status", "ni_verdict") and isinstance(v, str):
                    if v.strip().upper() in ("FAIL", "FAILED", "CONFIRMED_FAIL", "CONFIRMED_FAIL_NON_INFERIORITY", "BLOCK", "REJECTED"):
                        fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
                        fail_reasons.append(f"BLOCK_{prefix}_ADVERSE_NESTED_STATUS_FAIL")
                if kl in ("passed", "qc_passed", "pass", "overall_passed", "ni_passed") and v is False:
                    fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
                    fail_reasons.append(f"BLOCK_{prefix}_ADVERSE_NESTED_BOOLEAN_FALSE")
                if kl in ("collagen_u95_um", "collagen_u_bonf_um", "collagen_capsule_u95_um") and v is not None:
                    fv = to_exact_fraction(v)
                    if fv is None or fv < FRAC_ZERO or fv > Fraction(15, 1):
                        fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
                        fail_reasons.append(f"BLOCK_{prefix}_ADVERSE_COLLAGEN_EXCEEDS_15UM")
                if kl in ("alpha_sma_ratio_u95", "alpha_sma_ratio_u_bonf") and v is not None:
                    fv = to_exact_fraction(v)
                    if fv is None or fv < FRAC_ZERO or fv > Fraction(1, 2):
                        fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
                        fail_reasons.append(f"BLOCK_{prefix}_ADVERSE_ALPHA_SMA_EXCEEDS_0P50")
                if kl in ("perfused_mvd_ratio_l95", "perfused_mvd_ratio_l_bonf") and v is not None:
                    fv = to_exact_fraction(v)
                    if fv is None or fv < Fraction(9, 10):
                        fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
                        fail_reasons.append(f"BLOCK_{prefix}_ADVERSE_PERFUSED_MVD_BELOW_0P90")
                if kl in ("retention_l95_pct", "retention_28d_l95_pct", "brush_retention_l95_pct") and v is not None:
                    fv = to_exact_fraction(v)
                    if fv is None or fv < Fraction(85, 1) or fv > Fraction(100, 1):
                        fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
                        fail_reasons.append(f"BLOCK_{prefix}_ADVERSE_RETENTION_BELOW_85PCT")
                if kl == "delamination_events" and v is not None:
                    if isinstance(v, bool) or not isinstance(v, int) or v != 0:
                        fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
                        fail_reasons.append(f"BLOCK_{prefix}_ADVERSE_DELAMINATION_EVENTS")

            if isinstance(v, (Mapping, list)):
                _scan_nested_adverse_evidence(
                    v, claimed_pass=claimed_pass, fail_reasons=fail_reasons, prefix=prefix, allow_b0b_floor=allow_b0b_floor, inside_b0b=child_b0b, _depth=_depth + 1
                )
    elif isinstance(obj, list):
        for item in obj:
            if isinstance(item, (Mapping, list)):
                _scan_nested_adverse_evidence(
                    item, claimed_pass=claimed_pass, fail_reasons=fail_reasons, prefix=prefix, allow_b0b_floor=allow_b0b_floor, inside_b0b=inside_b0b, _depth=_depth + 1
                )


# ------------------------------------------------------------------
# Exact-Rational Article Physical & Mandatory O2 Verification
# ------------------------------------------------------------------
def _safe_round_fraction(val: Fraction, ndigits: int = 6) -> Optional[float]:
    """Converts exact Fraction to rounded float without raising OverflowError on out-of-range magnitudes."""
    try:
        fval = float(val)
    except OverflowError:
        return None
    return round(fval, ndigits) if math.isfinite(fval) else None


def _evaluate_article_physical_and_oxygen(
    article: Mapping[str, Any],
    *,
    is_fallback: bool,
    require_measured_coated_po2: bool = False,
    fail_reasons: list[str],
    hold_reasons: list[str],
    metrics: dict[str, Any],
    prefix: str = "",
    mark_spec_failures_hard_block: bool = True,
    trace_min_override: Optional[Fraction] = None,
) -> dict[str, Any]:
    """
    Exact-rational (Fraction, ZERO float64 truncation!) physical, bilateral pore-aperture,
    explicit ocr_denominator, and mandatory oxygen verifier:
      - NEVER silently suppresses O2 checks on low positive thickness or OCR!
      - Uncoated pO2 < 15.0 mmHg without passing measured coated pO2 -> IMMEDIATE HARD FAIL!
      - Low positive brush thickness (< 0.001 um) or OCR (< 0.01 pmol/(min*IEQ)) without
        direct measured coated pO2 -> computes exact rational drop AND emits
        HOLD_{pfx}OUTSIDE_SUPPORTED_O2_MODEL_REGIME!
      - Passing measured coated pO2 >= 15.0 mmHg paired with modeled planar < 15.0 mmHg
        (or fallback uncoated < 15.0 mmHg) -> HOLD_{pfx}DIAGNOSTIC_MEASUREMENT_RECONCILIATION_REQUIRED!
    """
    pfx = f"{prefix}_" if prefix else ""

    def _add_spec_fail(code: str) -> None:
        if mark_spec_failures_hard_block:
            fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
        fail_reasons.append(code)

    h_um = article.get("brush_thickness_um")
    d_rel = article.get("brush_d_rel")
    bare_pore_um = article.get("bare_pore_aperture_um")
    lot_ocr = article.get("measured_lot_ocr_pmol_min_ieq")
    ocr_denom = article.get("ocr_denominator")
    if ocr_denom is None:
        for alt_den_k in ("ocr_denominator_basis", "lot_ocr_denominator", "ocr_denominator_mode"):
            if article.get(alt_den_k) is not None:
                ocr_denom = article.get(alt_den_k)
                break
    uncoated_po2 = article.get("uncoated_stack_worst_face_po2_mmhg")

    measured_coated_po2_vals: list[Any] = []
    for po2_key in CANONICAL_NUMERIC_OBS_GROUPS["measured_coated_po2"]:
        if po2_key in article and article[po2_key] is not None and not _is_oxygen_container(article[po2_key]):
            measured_coated_po2_vals.append(article[po2_key])

    measured_coated_po2_frac: Optional[Fraction] = None
    if measured_coated_po2_vals:
        parsed_po2s: list[Fraction] = []
        for po2_raw in measured_coated_po2_vals:
            o2_vals, had_bad = _extract_oxygen_fractions(po2_raw)
            if had_bad:
                _add_spec_fail(f"NON_FINITE_{pfx}MEASURED_COATED_WORST_FACE_PO2")
            for fv in o2_vals:
                if fv <= FRAC_ZERO or fv > FRAC_P_EXT:
                    _add_spec_fail(f"BLOCK_{pfx}MEASURED_COATED_WORST_FACE_PO2_OUT_OF_BOUNDS")
                else:
                    parsed_po2s.append(fv)
        if parsed_po2s:
            if max(parsed_po2s) - min(parsed_po2s) > FRAC_OBS_PARITY_TOL:
                fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
                fail_reasons.append(f"BLOCK_{pfx}CONFLICTING_MEASURED_COATED_PO2_FIELDS")
            measured_coated_po2_frac = min(parsed_po2s)
    elif trace_min_override is not None:
        if trace_min_override <= FRAC_ZERO or trace_min_override > FRAC_P_EXT:
            _add_spec_fail(f"BLOCK_{pfx}MEASURED_COATED_WORST_FACE_PO2_OUT_OF_BOUNDS")
        else:
            measured_coated_po2_frac = trace_min_override

    if measured_coated_po2_frac is not None:
        m_po2_disp = _safe_round_fraction(measured_coated_po2_frac, 6)
        if m_po2_disp is not None:
            metrics["measured_coated_worst_face_po2_mmhg"] = m_po2_disp
        if measured_coated_po2_frac < FRAC_HYPOXIA_FLOOR:
            _add_spec_fail("BLOCK_MEASURED_COATED_WORST_FACE_PO2_LT_15_MMHG")
            if pfx:
                fail_reasons.append(f"BLOCK_{pfx}MEASURED_COATED_WORST_FACE_PO2_LT_15_MMHG")
    elif require_measured_coated_po2:
        hold_reasons.append(f"HOLD_{pfx}MISSING_MEASURED_COATED_WORST_FACE_PO2")

    if bare_pore_um is None:
        hold_reasons.append(f"HOLD_{pfx}MISSING_MEASURED_BARE_PORE_APERTURE")
    elif to_exact_fraction(bare_pore_um) is None:
        _add_spec_fail(f"NON_FINITE_{pfx}BARE_PORE_APERTURE")

    if lot_ocr is None:
        hold_reasons.append(f"HOLD_{pfx}MISSING_MEASURED_LOT_OCR")
    elif to_exact_fraction(lot_ocr) is None:
        _add_spec_fail(f"NON_FINITE_{pfx}MEASURED_LOT_OCR")

    ocr_cap_frac: Optional[Fraction] = None
    if ocr_denom is None:
        hold_reasons.append(f"HOLD_{pfx}MISSING_OCR_DENOMINATOR")
    elif not isinstance(ocr_denom, str) or ocr_denom not in OCR_DENOMINATOR_CAPS_FRAC:
        _add_spec_fail(f"BLOCK_{pfx}INVALID_OCR_DENOMINATOR")
    else:
        ocr_cap_frac = OCR_DENOMINATOR_CAPS_FRAC[ocr_denom]
        metrics["ocr_denominator"] = ocr_denom
        metrics["ocr_denominator_cap_pmol_min_ieq"] = round(float(ocr_cap_frac), 6)

    if uncoated_po2 is None:
        hold_reasons.append(f"HOLD_{pfx}MISSING_UNCOATED_STACK_WORST_FACE_PO2")
    elif to_exact_fraction(uncoated_po2) is None:
        _add_spec_fail(f"NON_FINITE_{pfx}UNCOATED_STACK_WORST_FACE_PO2")

    if not is_fallback:
        if h_um is None:
            hold_reasons.append(f"HOLD_{pfx}MISSING_MEASURED_BRUSH_THICKNESS")
        elif to_exact_fraction(h_um) is None:
            _add_spec_fail(f"NON_FINITE_{pfx}BRUSH_THICKNESS")
        if d_rel is None:
            hold_reasons.append(f"HOLD_{pfx}MISSING_MEASURED_BRUSH_DIFFUSIVITY")
        elif to_exact_fraction(d_rel) is None:
            _add_spec_fail(f"NON_FINITE_{pfx}BRUSH_DIFFUSIVITY")
    else:
        if h_um is not None and to_exact_fraction(h_um) is None:
            _add_spec_fail(f"NON_FINITE_{pfx}BRUSH_THICKNESS")
        if d_rel is not None and to_exact_fraction(d_rel) is None:
            _add_spec_fail(f"NON_FINITE_{pfx}BRUSH_DIFFUSIVITY")

    h_frac = to_exact_fraction(h_um)
    d_frac = to_exact_fraction(d_rel)
    pore_frac = to_exact_fraction(bare_pore_um)
    ocr_frac = to_exact_fraction(lot_ocr)
    po2_frac = to_exact_fraction(uncoated_po2)

    if not is_fallback:
        if h_frac is not None:
            if h_frac <= FRAC_ZERO:
                _add_spec_fail(f"BLOCK_{pfx}BRUSH_THICKNESS_NONPOSITIVE")
            elif h_frac > FRAC_BRUSH_H_MAX:
                _add_spec_fail(f"BLOCK_{pfx}BRUSH_THICKNESS_GT_3P5_UM")
        if d_frac is not None:
            if d_frac < FRAC_BRUSH_DREL_MIN or d_frac > FRAC_BRUSH_DREL_MAX:
                _add_spec_fail(f"BLOCK_{pfx}BRUSH_HYDRATION_DIFFUSIVITY_OUT_OF_BOUNDS")

    if pore_frac is not None:
        if pore_frac <= FRAC_ZERO:
            _add_spec_fail(f"BLOCK_{pfx}BARE_PORE_APERTURE_NONPOSITIVE")
        elif pore_frac > FRAC_BARE_PORE_MAX:
            _add_spec_fail(f"BLOCK_{pfx}BARE_PORE_OUT_OF_PHYSICAL_BOUNDS")
        elif not is_fallback and h_frac is not None and h_frac > FRAC_ZERO:
            d_pore_net_frac = pore_frac - Fraction(2, 1) * h_frac
            d_pore_net_disp = _safe_round_fraction(d_pore_net_frac, 6)
            if d_pore_net_disp is not None:
                metrics["d_pore_net_um"] = d_pore_net_disp
            if d_pore_net_frac < FRAC_PORE_NET_MIN:
                _add_spec_fail(f"BLOCK_{pfx}BILATERAL_PORE_CONSTRICTION_LT_10_UM")
        elif pore_frac < FRAC_PORE_NET_MIN:
            _add_spec_fail(f"BLOCK_{pfx}BARE_PORE_APERTURE_LT_10_UM")

    if ocr_frac is not None:
        if ocr_frac <= FRAC_ZERO:
            _add_spec_fail(f"BLOCK_{pfx}LOT_OCR_NONPOSITIVE")
        elif ocr_cap_frac is not None and ocr_frac > ocr_cap_frac:
            _add_spec_fail(f"BLOCK_{pfx}LOT_OCR_EXCEEDS_DENOMINATOR_CAP")
        elif ocr_frac > FRAC_WHOLE_PREP_OCR_MAX:
            _add_spec_fail(f"BLOCK_{pfx}LOT_OCR_EXCEEDS_WHOLE_PREP_CAP")

    o2_verified_ge_15 = False
    if po2_frac is not None:
        if po2_frac <= FRAC_ZERO or po2_frac > FRAC_P_EXT:
            _add_spec_fail(f"BLOCK_{pfx}UNCOATED_STACK_PO2_OUT_OF_BOUNDS")
        elif po2_frac < FRAC_HYPOXIA_FLOOR:
            # Regardless of fallback or brush model regime, uncoated < 15 mmHg with no passing measured O2 ALWAYS FAILS!
            if measured_coated_po2_frac is not None and measured_coated_po2_frac >= FRAC_HYPOXIA_FLOOR:
                hold_reasons.append(f"HOLD_{pfx}DIAGNOSTIC_MEASUREMENT_RECONCILIATION_REQUIRED")
            else:
                if is_fallback:
                    _add_spec_fail(f"BLOCK_{pfx}UNCOATED_STACK_WORST_FACE_PO2_LT_15_MMHG")
                else:
                    _add_spec_fail(f"BLOCK_{pfx}MODELED_WHOLE_STACK_WORST_FACE_PO2_LT_15_MMHG")

    # Guard continuum derived calculations & display conversions strictly to valid physical material bounds
    # so rejected out-of-range finite operands (e.g. h=1e200, d=1e-200 or d=1e-300, ocr=1e200) always return
    # their recorded hard spec blocks cleanly with zero OverflowError.
    if not is_fallback and h_frac is not None and d_frac is not None and ocr_frac is not None:
        if (
            FRAC_ZERO < h_frac <= FRAC_BRUSH_H_MAX
            and FRAC_BRUSH_DREL_MIN <= d_frac <= FRAC_BRUSH_DREL_MAX
            and FRAC_ZERO < ocr_frac <= FRAC_WHOLE_PREP_OCR_MAX
        ):
            h_weq_frac, dp_o2_frac = planar_brush_exact_fractions(h_frac, d_frac, ocr_frac)
            for mk, mv in (
                ("h_um", _safe_round_fraction(h_frac, 6)),
                ("p_rel", _safe_round_fraction(d_frac, 6)),
                ("d_rel", _safe_round_fraction(d_frac, 6)),
                ("q_pmol_min_ieq", _safe_round_fraction(ocr_frac, 6)),
                ("h_weq_um", _safe_round_fraction(h_weq_frac, 6)),
                ("dp_o2_mmhg", _safe_round_fraction(dp_o2_frac, 6)),
            ):
                if mv is not None:
                    metrics[mk] = mv
            if h_weq_frac > FRAC_HWEQ_MAX or h_weq_frac > FRAC_GATE_A0B_HWEQ_MAX:
                _add_spec_fail(f"BLOCK_{pfx}GATE_A0B_H_WEQ_GT_4P67_UM")

            outside_model_regime = h_frac < FRAC_BRUSH_H_MODEL_MIN or ocr_frac < FRAC_OCR_MODEL_MIN
            if po2_frac is not None and FRAC_ZERO < po2_frac <= FRAC_P_EXT:
                modeled_po2_frac = po2_frac - dp_o2_frac
                m_mod_po2 = _safe_round_fraction(modeled_po2_frac, 6)
                if m_mod_po2 is not None:
                    metrics["modeled_coated_stack_worst_face_po2_mmhg"] = m_mod_po2
                if modeled_po2_frac < FRAC_HYPOXIA_FLOOR:
                    if measured_coated_po2_frac is not None and measured_coated_po2_frac >= FRAC_HYPOXIA_FLOOR:
                        hold_reasons.append(f"HOLD_{pfx}DIAGNOSTIC_MEASUREMENT_RECONCILIATION_REQUIRED")
                    else:
                        _add_spec_fail(f"BLOCK_{pfx}MODELED_WHOLE_STACK_WORST_FACE_PO2_LT_15_MMHG")
                elif outside_model_regime:
                    if measured_coated_po2_frac is not None and measured_coated_po2_frac >= FRAC_HYPOXIA_FLOOR:
                        o2_verified_ge_15 = True
                    else:
                        hold_reasons.append(f"HOLD_{pfx}OUTSIDE_SUPPORTED_O2_MODEL_REGIME")
                else:
                    o2_verified_ge_15 = True
    elif is_fallback:
        if measured_coated_po2_frac is not None and measured_coated_po2_frac >= FRAC_HYPOXIA_FLOOR and po2_frac is not None and po2_frac >= FRAC_HYPOXIA_FLOOR:
            o2_verified_ge_15 = True

    if not o2_verified_ge_15 and not fail_reasons and not hold_reasons:
        hold_reasons.append(f"HOLD_{pfx}UNVERIFIED_COATED_OXYGEN_RESULT")

    return {
        "measured_coated_po2_frac": measured_coated_po2_frac,
        "ocr_denominator": ocr_denom,
        "lot_ocr_frac": ocr_frac,
        "bare_pore_aperture_frac": pore_frac,
        "brush_thickness_frac": h_frac,
        "brush_d_rel_frac": d_frac,
        "uncoated_po2_frac": po2_frac,
        "o2_verified_ge_15": o2_verified_ge_15,
    }


# ------------------------------------------------------------------
# Scale-Invariant Approximate Welch-Fieller, One-Sample t, & ANOVA Homogeneity
# ------------------------------------------------------------------
def _sample_mean_sd(vals: Sequence[float]) -> tuple[float, float]:
    n = len(vals)
    mean = sum(vals) / n
    if n < 2:
        return (mean, 0.0)
    var = sum((x - mean) ** 2 for x in vals) / (n - 1)
    return (mean, math.sqrt(max(0.0, var)))


def _one_sample_bonf_ci(vals: Sequence[float], alpha: float, *, floor_zero: bool = True) -> tuple[float, float]:
    n = len(vals)
    mean, sd = _sample_mean_sd(vals)
    t_c = student_t_critical_alpha(n - 1, alpha)
    half = t_c * sd / math.sqrt(n)
    lo = max(0.0, mean - half) if floor_zero else (mean - half)
    hi = mean + half
    return (lo, hi)


def _approx_welch_fieller_ratio_bonf_ci(
    brush_vals: Sequence[float],
    bare_vals: Sequence[float],
    alpha: float,
) -> tuple[Optional[float], Optional[float], float, bool]:
    """
    Scale-invariant, overflow-safe APPROXIMATE two-sample Welch-Fieller confidence interval for
    the ratio of arithmetic arm means R = mu_brush / mu_bare using an estimated Welch-Satterthwaite
    degrees of freedom plug-in at the sample ratio and exact regularized incomplete-beta Student-t
    upper-tail quantile t_{df_w, 1 - alpha}. (Explicitly approximate under unequal variances!)

    Scale-invariance & overflow-safety guarantee (ZERO absolute variance shortcuts!):
      1. Rescales each arm independently by its own positive max magnitude (`sx`, `sy`) into `[-1, 1]`
         so squared deviations NEVER overflow even for extreme finite inputs like `1e-200` vs `1.0`.
      2. Computes dimensionless relative-variance-of-mean terms `w1 = CV_brush^2 / n_brush` and
         `w2 = CV_bare^2 / n_bare`; the exact algebraic cancellation of `r_hat^4` keeps Welch `df_w`,
         Fieller denominator `a = 1 - t_c^2 * w2`, and relative half-width strictly O(1).
      3. Evaluates dimensionless `a = 1.0 - t_c^2 * w2 <= 0.0` FIRST; when `a <= 0.0` or any
         final ratio/bound is non-finite, fails closed with `(None, None, r_safe, False)` -> HOLD!
    """
    nb, nc = len(brush_vals), len(bare_vals)
    sy = max(abs(v) for v in bare_vals)
    require(sy > 0.0, "Non-positive control arm scale in approximate Welch-Fieller ratio")
    y_unit = [v / sy for v in bare_vals]
    my_u = sum(y_unit) / nc
    require(my_u > 0.0, "Non-positive control arm mean in approximate Welch-Fieller ratio")
    var_y_u = (sum((y - my_u) ** 2 for y in y_unit) / (nc - 1)) / nc if nc > 1 else 0.0
    w2 = var_y_u / (my_u * my_u)

    sx = max(abs(v) for v in brush_vals)
    if sx == 0.0:
        return (0.0, 0.0, 0.0, True)
    x_unit = [v / sx for v in brush_vals]
    mx_u = sum(x_unit) / nb
    var_x_u = (sum((x - mx_u) ** 2 for x in x_unit) / (nb - 1)) / nb if nb > 1 else 0.0
    if mx_u == 0.0:
        ratio_scale = sx / sy
        if not math.isfinite(ratio_scale) or not math.isfinite(ratio_scale * ratio_scale):
            return (None, None, 0.0, False)
        vx_zero = (ratio_scale * ratio_scale) * var_x_u / (my_u * my_u)
        if not math.isfinite(vx_zero):
            return (None, None, 0.0, False)
        t_c = student_t_critical_alpha(float(max(1, nb - 1)), alpha)
        a = 1.0 - (t_c * t_c) * w2
        if a <= 0.0:
            return (None, None, 0.0, False)
        half = t_c * math.sqrt(max(0.0, a * vx_zero))
        hi = half / a
        if not math.isfinite(hi):
            return (None, None, 0.0, False)
        return (0.0, hi, 0.0, True)

    w1 = var_x_u / (mx_u * mx_u)
    r_hat = (sx / sy) * (mx_u / my_u)
    r_safe = r_hat if math.isfinite(r_hat) else 0.0

    if w1 == 0.0 and w2 == 0.0:
        if not math.isfinite(r_hat):
            return (None, None, 0.0, False)
        return (r_hat, r_hat, r_hat, True)

    den = ((w1 * w1) / (nb - 1) if nb > 1 else 0.0) + ((w2 * w2) / (nc - 1) if nc > 1 else 0.0)
    df_w = max(1.0, ((w1 + w2) ** 2) / den) if den > 0.0 else float(min(nb, nc) - 1)
    t_c = student_t_critical_alpha(df_w, alpha)

    # Scale-invariant denominator check FIRST (a = 1 - t^2 * CV_bare^2 / n_bare)
    a = 1.0 - (t_c * t_c) * w2
    if a <= 0.0 or not math.isfinite(r_hat):
        return (None, None, r_safe, False)

    disc_rel = max(0.0, a * w1 + w2)
    rel_half = t_c * math.sqrt(disc_rel)
    lo = max(0.0, (r_hat * (1.0 - rel_half)) / a)
    hi = (r_hat * (1.0 + rel_half)) / a
    if not (math.isfinite(lo) and math.isfinite(hi)):
        return (None, None, r_safe, False)
    return (lo, hi, r_hat, True)


def _lot_homogeneity_f_test(groups: Mapping[str, Sequence[float]]) -> tuple[float, float]:
    """
    Scale-invariant exact one-way ANOVA F-test across tested lots checking the
    fixed-tested-lots homogeneity assumption (`H0: equal lot means`).
    Returns `(f_stat, p_value)`.
    """
    lot_keys = sorted(groups.keys())
    k = len(lot_keys)
    all_raw = [v for lk in lot_keys for v in groups[lk]]
    n_tot = len(all_raw)
    if k < 2 or n_tot <= k:
        return (0.0, 1.0)
    scale = max(abs(v) for v in all_raw)
    if scale == 0.0:
        return (0.0, 1.0)
    norm_groups = [[v / scale for v in groups[lk]] for lk in lot_keys]
    grand_mean = sum(v for g in norm_groups for v in g) / n_tot
    ss_between = sum(len(g) * ((sum(g) / len(g) - grand_mean) ** 2) for g in norm_groups)
    ss_within = sum(sum((v - (sum(g) / len(g))) ** 2 for v in g) for g in norm_groups)
    df1 = float(k - 1)
    df2 = float(n_tot - k)
    ms_between = ss_between / df1
    ms_within = ss_within / df2
    if ms_within == 0.0:
        if ms_between == 0.0:
            return (0.0, 1.0)
        return (float("inf"), 0.0)
    f_stat = ms_between / ms_within
    p_val = f_dist_upper_tail(f_stat, df1, df2)
    return (f_stat, p_val)


def _validate_declared_co_primary_endpoints(
    decl_eps: Any,
    recomp_eps: Mapping[str, tuple[float, float]],
    fail_reasons: list[str],
    prefix: str,
    unbounded_ratio_eps: frozenset[str] = frozenset(),
) -> None:
    if not isinstance(decl_eps, Mapping):
        fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
        fail_reasons.append(f"BLOCK_{prefix}_MALFORMED_DECLARED_CO_PRIMARY_ENDPOINTS")
        return
    valid_ep_names = frozenset({"collagen_um", "alpha_sma_ratio", "perfused_mvd_ratio"})
    unknown_keys = set(decl_eps.keys()) - valid_ep_names
    if unknown_keys:
        fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
        fail_reasons.append(f"BLOCK_{prefix}_UNKNOWN_DECLARED_CO_PRIMARY_ENDPOINT")
    unbounded_declared = (set(decl_eps.keys()) & valid_ep_names & unbounded_ratio_eps) - set(recomp_eps.keys())
    for uk in sorted(unbounded_declared):
        fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
        fail_reasons.append(f"BLOCK_{prefix}_DECLARED_FINITE_INTERVAL_FOR_UNBOUNDED_RATIO_{uk.upper()}")
    for k, (rl, ru) in recomp_eps.items():
        if k not in decl_eps:
            continue
        ep_obj = decl_eps[k]
        if not isinstance(ep_obj, Mapping):
            fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
            fail_reasons.append(f"BLOCK_{prefix}_MALFORMED_DECLARED_INTERVAL_{k.upper()}")
            continue
        dl = ep_obj.get("l_bonf")
        du = ep_obj.get("u_bonf")
        if not (is_finite_real(dl) and is_finite_real(du)):
            fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
            fail_reasons.append(f"BLOCK_{prefix}_NON_FINITE_DECLARED_INTERVAL_{k.upper()}")
            continue
        dl_f, du_f = float(dl), float(du)
        if k == "collagen_um":
            if dl_f < 0.0 or du_f < 0.0 or du_f > 1e4:
                fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
                fail_reasons.append(f"BLOCK_{prefix}_INVALID_DOMAIN_DECLARED_INTERVAL_{k.upper()}")
                continue
        else:
            if dl_f <= 0.0 or du_f <= 0.0 or du_f > 1e4:
                if not (dl_f == 0.0 and rl == 0.0 and du_f > 0.0 and du_f <= 1e4):
                    fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
                    fail_reasons.append(f"BLOCK_{prefix}_INVALID_DOMAIN_DECLARED_INTERVAL_{k.upper()}")
                    continue
        if dl_f > du_f:
            fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
            fail_reasons.append(f"BLOCK_{prefix}_REVERSED_INTERVAL_ORDER_{k.upper()}")
            continue
        for pt_key in ("point_estimate", "estimate", "mean", "ratio"):
            if pt_key in ep_obj and ep_obj[pt_key] is not None:
                pt = ep_obj[pt_key]
                if not is_finite_real(pt) or float(pt) < dl_f or float(pt) > du_f:
                    fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
                    fail_reasons.append(f"BLOCK_{prefix}_POINT_OUTSIDE_INTERVAL_{k.upper()}")
        if abs(dl_f - rl) > 1e-3 or abs(du_f - ru) > 1e-3:
            fail_reasons.append("INTEGRITY_CONTRADICTION_REJECT")
            fail_reasons.append(f"BLOCK_{prefix}_SUMMARY_CONFLICTS_WITH_UNIT_OBSERVATIONS_{k.upper()}")


# ------------------------------------------------------------------
# Fixed-Tested-Lots In-Vivo Stage-0 Pilot Reconstructor (Honestly Partial!)
# ------------------------------------------------------------------
def _recompute_fixed_lot_pilot_archive(
    artifact: Mapping[str, Any],
    *,
    expected_product_id: str,
    expected_route: str,
    expected_lot_id: Optional[str],
    expected_site_id: Optional[str],
    expected_bank_id: Optional[str],
    expected_article_conditions: Optional[Mapping[str, Any]],
    expected_declared_status: Optional[str],
    expected_caller_units_n: Any,
    expected_caller_lots_n: Any,
    caller_co_primary_endpoints: Any,
    claimed_pass: bool,
    prefix: str,
    caller_completeness_holds: Sequence[str] = (),
) -> tuple[Optional[str], list[str], list[str], dict[str, Any]]:
    """
    Reconstructs the honestly scoped PARTIAL fixed-tested-lots Stage-0 in-vivo pilot screen:
      - Enforces per-lot observed physical conditions (`lot_conditions[lot_id]` for EVERY tested
        brush lot and concurrent bare lot) using exact Fraction arithmetic + same-article
        `min(po2_trace) == declared_worst_face` parity!
      - Enforces 1-to-1 matched concurrent control pairing (`matched_control_unit_id` +
        `cohort_block_id` + matched bare pore geometry), `>= 8` units/arm, `>= 2` independent
        lots & `>= 4` units/lot on BOTH arms with disjoint lot IDs, exact caller-vs-archive
        count parity, and mandatory canonical top-level `adjudicated_status`.
      - Computes the 3 in-vivo unit-level pilot endpoints (`collagen_um`, `alpha_sma_ratio`,
        `perfused_mvd_ratio`) + in-vivo unit durability (`retention_28d_l95_pct`, `delamination_events`)
        using scale-invariant approximate Welch-Fieller intervals + exact F-test inter-lot
        homogeneity (`p >= 0.10`) + per-lot margin consistency across EVERY tested brush lot!
      - Explicitly does NOT claim to adjudicate externally owned `Readout-2`, raw 3D iEC
        sprouting imaging, unit-level islet recovery, or sampled-lot population release!
    """
    fails: list[str] = []
    holds: list[str] = []
    info: dict[str, Any] = {}

    _scan_global_hard_oxygen_and_crosslinker(artifact, fail_reasons=fails, prefix=prefix)
    _scan_nested_adverse_evidence(artifact, claimed_pass=claimed_pass, fail_reasons=fails, prefix=prefix)

    # Scan parent header oxygen/trace consistency (skipping per-lot lot_conditions which are scanned per lot!)
    parent_trace_min = _scan_article_physical_contradictions(
        [artifact],
        fail_reasons=fails,
        scope_prefix=f"{prefix}_ARCHIVE_HDR",
        skip_top_keys=frozenset({"lot_conditions", "units"}),
    )

    # Archive parent-lot physical & oxygen checks (exact rational)
    arch_phys_metrics: dict[str, Any] = {}
    arch_phys_holds: list[str] = []
    _evaluate_article_physical_and_oxygen(
        artifact,
        is_fallback=False,
        require_measured_coated_po2=True,
        fail_reasons=fails,
        hold_reasons=arch_phys_holds,
        metrics=arch_phys_metrics,
        prefix=f"{prefix}_ARCHIVE",
        mark_spec_failures_hard_block=True,
        trace_min_override=parent_trace_min,
    )
    holds.extend(arch_phys_holds)
    info["archive_physical_metrics"] = arch_phys_metrics

    # Identity & bank_id cross-binding: strictly distinguish ABSENT (missing-field HOLD)
    # from PRESENT CONFLICTING (INTEGRITY_CONTRADICTION_REJECT FAIL) independently on EVERY field!
    arch_prod = artifact.get("product_id")
    if arch_prod is None:
        holds.append(f"HOLD_{prefix}_ARCHIVE_MISSING_PRODUCT_ID")
    elif not is_strict_literal_str(arch_prod) or arch_prod != expected_product_id:
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_ARTIFACT_PRODUCT_ID_MISMATCH")
    arch_route = artifact.get("route")
    if arch_route is None:
        holds.append(f"HOLD_{prefix}_ARCHIVE_MISSING_ROUTE")
    elif not is_strict_literal_str(arch_route) or arch_route != expected_route:
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_ARTIFACT_ROUTE_MISMATCH")
    arch_lot = artifact.get("lot_id")
    if arch_lot is None:
        holds.append(f"HOLD_{prefix}_ARCHIVE_MISSING_LOT_ID")
    elif not is_strict_literal_str(arch_lot):
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_INVALID_ARCHIVE_LOT_ID")
    elif expected_lot_id is not None and arch_lot != expected_lot_id:
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_ARTIFACT_LOT_ID_MISMATCH")
    arch_site = artifact.get("site_id")
    if arch_site is None:
        holds.append(f"HOLD_{prefix}_ARCHIVE_MISSING_SITE_ID")
    elif not is_strict_literal_str(arch_site):
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_INVALID_ARCHIVE_SITE_ID")
    elif expected_site_id is not None and arch_site != expected_site_id:
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_ARTIFACT_SITE_ID_MISMATCH")
    arch_bank = artifact.get("bank_id")
    if arch_bank is None:
        holds.append(f"HOLD_{prefix}_ARCHIVE_MISSING_BANK_ID")
    elif not is_strict_literal_str(arch_bank):
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_INVALID_ARCHIVE_BANK_ID")
    elif expected_bank_id is not None and arch_bank != expected_bank_id:
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append("BLOCK_BANK_ID_CONFLICT_ACROSS_LINKED_ARTICLES")
        fails.append(f"BLOCK_{prefix}_ARTIFACT_BANK_ID_MISMATCH")
    arch_comp = artifact.get("comparator")
    if arch_comp is None:
        holds.append(f"HOLD_{prefix}_ARTIFACT_MISSING_CONCURRENT_BARE_EPTFE_COMPARATOR")
    elif arch_comp != "BARE_EPTFE_CONCURRENT":
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_ARTIFACT_INVALID_CONCURRENT_COMPARATOR")

    effective_site_id: Optional[str] = (
        expected_site_id
        if is_strict_literal_str(expected_site_id)
        else (str(arch_site) if is_strict_literal_str(arch_site) else None)
    )
    effective_parent_lot_id: Optional[str] = (
        expected_lot_id
        if is_strict_literal_str(expected_lot_id)
        else (str(arch_lot) if is_strict_literal_str(arch_lot) else None)
    )
    owning_banks: set[str] = {
        str(b)
        for b in (expected_bank_id, arch_bank if is_strict_literal_str(arch_bank) else None)
        if is_strict_literal_str(b)
    }

    # Cross-bind parent article conditions using exact Fractions (and ocr_denominator basis)
    art_den_resolved = artifact.get("ocr_denominator")
    if art_den_resolved is None:
        for alt_den_k in ("ocr_denominator_basis", "lot_ocr_denominator", "ocr_denominator_mode"):
            if artifact.get(alt_den_k) is not None:
                art_den_resolved = artifact.get(alt_den_k)
                break
    if expected_article_conditions is not None:
        exp_den = expected_article_conditions.get("ocr_denominator")
        if art_den_resolved is None:
            holds.append(f"HOLD_{prefix}_ARTIFACT_MISSING_OCR_DENOMINATOR")
        elif exp_den is not None and art_den_resolved != exp_den:
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_ARTIFACT_OCR_DENOMINATOR_MISMATCH")
        for num_key, ctx_key in (
            ("measured_lot_ocr_pmol_min_ieq", "lot_ocr_frac"),
            ("bare_pore_aperture_um", "bare_pore_aperture_frac"),
            ("brush_thickness_um", "brush_thickness_frac"),
            ("brush_d_rel", "brush_d_rel_frac"),
            ("uncoated_stack_worst_face_po2_mmhg", "uncoated_po2_frac"),
            ("measured_coated_worst_face_po2_mmhg", "measured_coated_po2_frac"),
        ):
            exp_f = expected_article_conditions.get(ctx_key)
            art_v = artifact.get(num_key)
            if art_v is None:
                holds.append(f"HOLD_{prefix}_ARTIFACT_MISSING_{num_key.upper()}")
            else:
                art_f = to_exact_fraction(art_v)
                if art_f is None:
                    fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                    fails.append(f"BLOCK_{prefix}_ARTIFACT_NON_FINITE_{num_key.upper()}")
                elif exp_f is not None and abs(art_f - exp_f) > FRAC_OBS_PARITY_TOL:
                    fails.append("INTEGRITY_CONTRADICTION_REJECT")
                    fails.append(f"BLOCK_{prefix}_ARTIFACT_{num_key.upper()}_MISMATCH")

    # Mandatory canonical top-level adjudicated_status (NEVER substituted by nested aliases!)
    raw_canon_status = artifact.get("adjudicated_status")
    arch_declared_status: Optional[str] = None
    if raw_canon_status is None:
        holds.append(f"HOLD_{prefix}_ARCHIVE_MISSING_ADJUDICATED_STATUS")
    elif not isinstance(raw_canon_status, str) or raw_canon_status not in CANONICAL_NI_STATUS_ENUM:
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_INVALID_ARCHIVE_ADJUDICATED_STATUS")
    else:
        arch_declared_status = raw_canon_status
        info["archive_declared_status"] = arch_declared_status
        if expected_declared_status is not None and arch_declared_status != expected_declared_status:
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_ARCHIVE_STATUS_CONTRADICTS_CALLER_STATUS")

    secondary_statuses: list[str] = []
    for sk in SECONDARY_ARCHIVE_STATUS_KEYS:
        if sk in artifact and artifact[sk] is not None:
            norm = _normalize_ni_status_claim(artifact[sk])
            if norm is None or norm.startswith("UNKNOWN:"):
                fails.append("INTEGRITY_CONTRADICTION_REJECT")
                fails.append(f"BLOCK_{prefix}_INVALID_ARCHIVE_SECONDARY_STATUS")
            else:
                secondary_statuses.append(norm)
    for sub_key in ("summary", "adjudication", "ni_summary"):
        sub_obj = artifact.get(sub_key)
        if isinstance(sub_obj, Mapping):
            for sk in ("adjudicated_status",) + SECONDARY_ARCHIVE_STATUS_KEYS:
                if sk in sub_obj and sub_obj[sk] is not None:
                    norm = _normalize_ni_status_claim(sub_obj[sk])
                    if norm is None or norm.startswith("UNKNOWN:"):
                        fails.append("INTEGRITY_CONTRADICTION_REJECT")
                        fails.append(f"BLOCK_{prefix}_INVALID_ARCHIVE_SECONDARY_STATUS")
                    else:
                        secondary_statuses.append(norm)
    for bool_key in ("ni_passed", "overall_passed"):
        if bool_key in artifact and isinstance(artifact[bool_key], bool):
            secondary_statuses.append("PASS_NON_INFERIORITY" if artifact[bool_key] else "CONFIRMED_FAIL_NON_INFERIORITY")
    if secondary_statuses:
        all_claims = ([arch_declared_status] if arch_declared_status is not None else []) + secondary_statuses
        if len(set(all_claims)) > 1:
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_ARCHIVE_INTERNAL_STATUS_CONTRADICTION")

    decl_units = artifact.get("independent_units_n")
    decl_lots = artifact.get("independent_lots_n")
    if isinstance(decl_units, int) and not isinstance(decl_units, bool) and isinstance(decl_lots, int) and not isinstance(decl_lots, bool):
        if decl_lots > decl_units:
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_IMPOSSIBLE_LOTS_GT_UNITS")

    alpha_ep = artifact.get("alpha_per_endpoint")
    alpha_f: Optional[float] = None
    if alpha_ep is None:
        holds.append(f"HOLD_{prefix}_MISSING_BONFERRONI_ALPHA_PER_ENDPOINT")
    else:
        alpha_frac = to_exact_fraction(alpha_ep)
        if alpha_frac is None or alpha_frac <= FRAC_ZERO or alpha_frac > FRAC_ALPHA_MAX:
            fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
            fails.append(f"BLOCK_{prefix}_UNCALIBRATED_BONFERRONI_ALPHA_GT_0P0125")
        elif alpha_frac < FRAC_ALPHA_MIN:
            fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
            fails.append(f"BLOCK_{prefix}_ALPHA_BELOW_SUPPORTED_QUANTILE_DOMAIN")
        else:
            alpha_f = float(alpha_frac)
            info["alpha_per_endpoint"] = alpha_f
            info["nominal_4ep_bonferroni_fwer_indep_pct"] = round(
                (1.0 - (1.0 - alpha_f) ** CO_PRIMARY_NI_ENDPOINTS_COUNT) * 100.0, 4
            )

    raw_units = artifact.get("units")
    if not isinstance(raw_units, list) or len(raw_units) == 0:
        holds.append(f"HOLD_{prefix}_MISSING_RAW_UNIT_OBSERVATIONS")
        return (None, fails, holds, info)

    seen_unit_ids: set[str] = set()
    seen_animal_ids: set[str] = set()
    dup_animal_ids: set[str] = set()
    has_duplicate_animal_id = False
    has_out_of_reportable_range = False
    brush_units: list[Mapping[str, Any]] = []
    bare_units: list[Mapping[str, Any]] = []
    bare_by_id: dict[str, Mapping[str, Any]] = {}
    unknown_arm_units: list[Mapping[str, Any]] = []
    unknown_arm_by_id: dict[str, Mapping[str, Any]] = {}
    missing_bare_uid_count = 0
    missing_unknown_uid_count = 0
    ni_completeness_holds: list[str] = []

    for u in raw_units:
        if not isinstance(u, Mapping):
            fails.append(f"BLOCK_{prefix}_MALFORMED_UNIT_ROW")
            continue
        uid = u.get("unit_id")
        arm = u.get("arm")
        u_lot = u.get("lot_id")
        u_site = u.get("site_id")
        u_block = u.get("cohort_block_id")
        u_animal = u.get("animal_id")

        # Validate EVERY unit-row identity & measurement field independently WITHOUT dropping the row
        # so omitted lot_id/collagen_um/cohort_block_id/site_id/etc. retain known row identity,
        # arm counts, bare-control association, and duplicate-animal detection!
        uid_valid_unique = False
        if uid is None:
            ni_completeness_holds.append(f"HOLD_{prefix}_MISSING_UNIT_ID")
        elif not is_strict_literal_str(uid) or uid in seen_unit_ids:
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_INVALID_OR_DUPLICATE_UNIT_ID")
        else:
            seen_unit_ids.add(str(uid))
            uid_valid_unique = True

        if u_lot is None:
            ni_completeness_holds.append(f"HOLD_{prefix}_MISSING_UNIT_LOT_ID")
        elif not is_strict_literal_str(u_lot):
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_INVALID_UNIT_LOT_ID")

        if u_site is None:
            ni_completeness_holds.append(f"HOLD_{prefix}_MISSING_UNIT_SITE_ID")
        elif not is_strict_literal_str(u_site) or (effective_site_id is not None and u_site != effective_site_id):
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_UNIT_SITE_MISMATCH")

        if u_block is None:
            ni_completeness_holds.append(f"HOLD_{prefix}_MISSING_UNIT_COHORT_BLOCK_ID")
        elif not is_strict_literal_str(u_block):
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_INVALID_UNIT_COHORT_BLOCK_ID")

        # Optional unit-level owning identity fields (product_id, route/route_id, bank_id): if supplied, MUST agree!
        if "product_id" in u:
            u_prod = u["product_id"]
            if u_prod is None:
                ni_completeness_holds.append(f"HOLD_{prefix}_MISSING_UNIT_PRODUCT_ID")
            elif not is_strict_literal_str(u_prod) or u_prod != expected_product_id:
                fails.append("INTEGRITY_CONTRADICTION_REJECT")
                fails.append(f"BLOCK_{prefix}_UNIT_PRODUCT_ID_MISMATCH")
        for r_key in ("route", "route_id"):
            if r_key in u:
                u_route = u[r_key]
                if u_route is None:
                    ni_completeness_holds.append(f"HOLD_{prefix}_MISSING_UNIT_ROUTE")
                elif not is_strict_literal_str(u_route) or u_route != expected_route:
                    fails.append("INTEGRITY_CONTRADICTION_REJECT")
                    fails.append(f"BLOCK_{prefix}_UNIT_ROUTE_MISMATCH")
        if "bank_id" in u:
            u_bank = u["bank_id"]
            if u_bank is None:
                ni_completeness_holds.append(f"HOLD_{prefix}_MISSING_UNIT_BANK_ID")
            elif not is_strict_literal_str(u_bank):
                fails.append("INTEGRITY_CONTRADICTION_REJECT")
                fails.append(f"BLOCK_{prefix}_INVALID_UNIT_BANK_ID")
            elif owning_banks and u_bank not in owning_banks:
                fails.append("INTEGRITY_CONTRADICTION_REJECT")
                fails.append("BLOCK_BANK_ID_CONFLICT_ACROSS_LINKED_ARTICLES")
                fails.append(f"BLOCK_{prefix}_UNIT_BANK_ID_MISMATCH")

        # Validate mandatory stable animal_id + strict alias parity (explicit null alias rejected!) & global cross-arm uniqueness
        alias_vals: list[str] = []
        for ak in ANIMAL_ID_ALIAS_KEYS:
            if ak in u:
                av = u[ak]
                if av is None or not is_strict_literal_str(av):
                    fails.append("INTEGRITY_CONTRADICTION_REJECT")
                    fails.append(f"BLOCK_{prefix}_INVALID_UNIT_ANIMAL_ID_ALIAS")
                else:
                    alias_vals.append(str(av))
        if u_animal is None:
            ni_completeness_holds.append(f"HOLD_{prefix}_MISSING_UNIT_ANIMAL_ID")
            for av in alias_vals:
                norm_av = av.casefold()
                if norm_av in seen_animal_ids:
                    has_duplicate_animal_id = True
                    dup_animal_ids.add(av)
                else:
                    seen_animal_ids.add(norm_av)
        elif not is_strict_literal_str(u_animal):
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_INVALID_UNIT_ANIMAL_ID")
        else:
            u_animal_str = str(u_animal)
            for av in alias_vals:
                if av != u_animal_str:
                    fails.append("INTEGRITY_CONTRADICTION_REJECT")
                    fails.append(f"BLOCK_{prefix}_CONFLICTING_UNIT_ANIMAL_ID_ALIAS")
            norm_aid = u_animal_str.casefold()
            if norm_aid in seen_animal_ids:
                has_duplicate_animal_id = True
                dup_animal_ids.add(u_animal_str)
            else:
                seen_animal_ids.add(norm_aid)

        # Exact lossless Decimal domain & reportable-range checks BEFORE any binary64 float conversion!
        # Distinguish absent (None -> completeness HOLD without dropping row) vs malformed/out-of-domain (FAIL).
        raw_col = u.get("collagen_um")
        if raw_col is None:
            ni_completeness_holds.append(f"HOLD_{prefix}_MISSING_UNIT_COLLAGEN")
        else:
            c_dec = to_exact_decimal(raw_col)
            if c_dec is None or c_dec < Decimal("0") or c_dec > Decimal("10000"):
                fails.append(f"BLOCK_{prefix}_INVALID_UNIT_COLLAGEN")

        raw_sma = u.get("alpha_sma_area_pct")
        if raw_sma is None:
            ni_completeness_holds.append(f"HOLD_{prefix}_MISSING_UNIT_ALPHA_SMA")
        else:
            sma_dec = to_exact_decimal(raw_sma)
            if sma_dec is None or sma_dec <= Decimal("0") or sma_dec > Decimal("100"):
                fails.append(f"BLOCK_{prefix}_INVALID_UNIT_ALPHA_SMA")
            elif sma_dec < ASSAY_REPORTABLE_POSITIVE_MIN_DEC:
                has_out_of_reportable_range = True
                ni_completeness_holds.append(f"HOLD_{prefix}_OUT_OF_ASSAY_REPORTABLE_RANGE")

        raw_mvd = u.get("perfused_mvd_mm2")
        if raw_mvd is None:
            ni_completeness_holds.append(f"HOLD_{prefix}_MISSING_UNIT_PERFUSED_MVD")
        else:
            mvd_dec = to_exact_decimal(raw_mvd)
            if mvd_dec is None or mvd_dec <= Decimal("0") or mvd_dec > Decimal("100000"):
                fails.append(f"BLOCK_{prefix}_INVALID_UNIT_PERFUSED_MVD")
            elif mvd_dec < ASSAY_REPORTABLE_POSITIVE_MIN_DEC:
                has_out_of_reportable_range = True
                ni_completeness_holds.append(f"HOLD_{prefix}_OUT_OF_ASSAY_REPORTABLE_RANGE")

        if arm is None:
            ni_completeness_holds.append(f"HOLD_{prefix}_MISSING_UNIT_ARM")
            raw_ret_u = u.get("retention_28d_pct")
            if raw_ret_u is not None:
                ret_dec = to_exact_decimal(raw_ret_u)
                if ret_dec is None or ret_dec < Decimal("0") or ret_dec > Decimal("100"):
                    fails.append(f"BLOCK_{prefix}_INVALID_UNIT_RETENTION")
            delam_u = u.get("delamination_events")
            if delam_u is not None and (isinstance(delam_u, bool) or not isinstance(delam_u, int) or delam_u < 0):
                fails.append(f"BLOCK_{prefix}_INVALID_UNIT_DELAMINATION")
            unknown_arm_units.append(u)
            if uid_valid_unique:
                unknown_arm_by_id[str(uid)] = u
            elif uid is None:
                missing_unknown_uid_count += 1
        elif arm == UNIT_ARM_BRUSH:
            raw_ret = u.get("retention_28d_pct")
            if raw_ret is None:
                ni_completeness_holds.append(f"HOLD_{prefix}_MISSING_UNIT_RETENTION")
            else:
                ret_dec = to_exact_decimal(raw_ret)
                if ret_dec is None or ret_dec < Decimal("0") or ret_dec > Decimal("100"):
                    fails.append(f"BLOCK_{prefix}_INVALID_UNIT_RETENTION")
            delam_val = u.get("delamination_events")
            if delam_val is None:
                ni_completeness_holds.append(f"HOLD_{prefix}_MISSING_UNIT_DELAMINATION")
            elif isinstance(delam_val, bool) or not isinstance(delam_val, int) or delam_val < 0:
                fails.append(f"BLOCK_{prefix}_INVALID_UNIT_DELAMINATION")
            brush_units.append(u)
        elif arm == UNIT_ARM_BARE:
            bare_units.append(u)
            if uid_valid_unique:
                bare_by_id[str(uid)] = u
            elif uid is None:
                missing_bare_uid_count += 1
        else:
            fails.append(f"BLOCK_{prefix}_INVALID_UNIT_ARM")

    info["reconstructed_unique_animal_ids_n"] = len(seen_animal_ids)
    if has_duplicate_animal_id:
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_DUPLICATE_ANIMAL_ID")
        info["duplicate_animal_ids"] = sorted(dup_animal_ids)

    # Enforce exact 1-to-1 bijection between brush units and analyzed bare concurrent control rows,
    # preserving known row identifiers on unknown-arm rows so missing arm labels emit HOLD (never false unmatched FAIL)
    # while proven duplicates, cohort/site conflicts, or dangling unknown IDs still fail closed!
    used_bare_ids: set[str] = set()
    used_ctrl_ids: set[str] = set()
    all_ctrl_candidates_by_id: dict[str, Mapping[str, Any]] = {**bare_by_id, **unknown_arm_by_id}
    matched_bare_units: list[Mapping[str, Any]] = []
    matched_bare_by_brush_lot: dict[str, list[Mapping[str, Any]]] = {}
    missing_matched_ctrl_count = 0
    for bu in brush_units:
        m_cid = bu.get("matched_control_unit_id")
        if m_cid is None:
            missing_matched_ctrl_count += 1
            ni_completeness_holds.append(f"HOLD_{prefix}_MISSING_MATCHED_CONCURRENT_CONTROL_ID")
            continue
        if not is_strict_literal_str(m_cid):
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_INVALID_OR_UNMATCHED_CONCURRENT_CONTROL_ID")
            continue
        if m_cid not in all_ctrl_candidates_by_id:
            if missing_bare_uid_count == 0 and missing_unknown_uid_count == 0:
                fails.append("INTEGRITY_CONTRADICTION_REJECT")
                fails.append(f"BLOCK_{prefix}_INVALID_OR_UNMATCHED_CONCURRENT_CONTROL_ID")
            continue
        if m_cid in used_ctrl_ids:
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_DUPLICATE_MATCHED_CONCURRENT_CONTROL_ID")
            continue
        ctrl = all_ctrl_candidates_by_id[str(m_cid)]
        bu_blk, ctrl_blk = bu.get("cohort_block_id"), ctrl.get("cohort_block_id")
        bu_site, ctrl_site = bu.get("site_id"), ctrl.get("site_id")
        if bu_blk is not None and ctrl_blk is not None and ctrl_blk != bu_blk:
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_MATCHED_CONTROL_COHORT_OR_SITE_MISMATCH")
            continue
        if bu_site is not None and ctrl_site is not None and ctrl_site != bu_site:
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_MATCHED_CONTROL_COHORT_OR_SITE_MISMATCH")
            continue
        used_ctrl_ids.add(str(m_cid))
        if m_cid in bare_by_id:
            used_bare_ids.add(str(m_cid))
            matched_bare_units.append(ctrl)
            bu_lot = bu.get("lot_id")
            if is_strict_literal_str(bu_lot):
                matched_bare_by_brush_lot.setdefault(str(bu_lot), []).append(ctrl)

    unknown_arm_without_mcid_count = 0
    for uu in unknown_arm_units:
        u_mcid = uu.get("matched_control_unit_id")
        if u_mcid is None:
            unknown_arm_without_mcid_count += 1
            continue
        if not is_strict_literal_str(u_mcid):
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_INVALID_OR_UNMATCHED_CONCURRENT_CONTROL_ID")
            continue
        if u_mcid not in all_ctrl_candidates_by_id:
            if missing_bare_uid_count == 0 and missing_unknown_uid_count == 0:
                fails.append("INTEGRITY_CONTRADICTION_REJECT")
                fails.append(f"BLOCK_{prefix}_INVALID_OR_UNMATCHED_CONCURRENT_CONTROL_ID")
            continue
        if u_mcid in used_ctrl_ids:
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_DUPLICATE_MATCHED_CONCURRENT_CONTROL_ID")
            continue
        ctrl = all_ctrl_candidates_by_id[str(u_mcid)]
        uu_blk, ctrl_blk = uu.get("cohort_block_id"), ctrl.get("cohort_block_id")
        uu_site, ctrl_site = uu.get("site_id"), ctrl.get("site_id")
        if uu_blk is not None and ctrl_blk is not None and ctrl_blk != uu_blk:
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_MATCHED_CONTROL_COHORT_OR_SITE_MISMATCH")
            continue
        if uu_site is not None and ctrl_site is not None and ctrl_site != uu_site:
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_MATCHED_CONTROL_COHORT_OR_SITE_MISMATCH")
            continue
        used_ctrl_ids.add(str(u_mcid))
        if u_mcid in bare_by_id:
            used_bare_ids.add(str(u_mcid))

    n_brush = len(brush_units)
    n_bare = len(bare_units)
    n_unknown_arm = len(unknown_arm_units)
    unmatched_bare_ids = sorted(set(bare_by_id.keys()) - used_bare_ids)
    has_unmatched_bare_rows_reject = bool(unmatched_bare_ids) and (
        (missing_matched_ctrl_count + unknown_arm_without_mcid_count == 0)
        or len(bare_by_id) > n_brush + n_unknown_arm
    )
    if has_unmatched_bare_rows_reject:
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_UNMATCHED_BARE_CONTROL_ROWS")
        info["unmatched_bare_control_unit_ids"] = unmatched_bare_ids

    brush_lot_counts: dict[str, int] = {}
    missing_brush_lot_units = 0
    for u in brush_units:
        lid = u.get("lot_id")
        if is_strict_literal_str(lid):
            lid_s = str(lid)
            brush_lot_counts[lid_s] = brush_lot_counts.get(lid_s, 0) + 1
        else:
            missing_brush_lot_units += 1
    bare_lot_counts: dict[str, int] = {}
    missing_bare_lot_units = 0
    for u in bare_units:
        lid = u.get("lot_id")
        if is_strict_literal_str(lid):
            lid_s = str(lid)
            bare_lot_counts[lid_s] = bare_lot_counts.get(lid_s, 0) + 1
        else:
            missing_bare_lot_units += 1
    unknown_arm_lots: set[str] = set()
    unknown_missing_lot_count = 0
    for u in unknown_arm_units:
        lid = u.get("lot_id")
        if is_strict_literal_str(lid):
            unknown_arm_lots.add(str(lid))
        else:
            unknown_missing_lot_count += 1
    brush_lots = sorted(brush_lot_counts.keys())
    bare_lots = sorted(bare_lot_counts.keys())
    n_unique_lots = len(brush_lots)
    n_unique_bare_lots = len(bare_lots)
    unknown_potential_new_brush_lots = len(unknown_arm_lots - set(brush_lots) - set(bare_lots)) + unknown_missing_lot_count
    max_possible_brush_units = n_brush + n_unknown_arm
    max_possible_brush_lots = n_unique_lots + missing_brush_lot_units + unknown_potential_new_brush_lots

    info["reconstructed_brush_units_n"] = n_brush
    info["reconstructed_bare_units_n"] = n_bare
    info["reconstructed_unknown_arm_units_n"] = n_unknown_arm
    info["reconstructed_unique_brush_lots_n"] = n_unique_lots
    info["reconstructed_unique_bare_lots_n"] = n_unique_bare_lots
    info["reconstructed_brush_lots"] = brush_lots
    info["reconstructed_bare_lots"] = bare_lots
    info["reconstructed_brush_lot_counts"] = dict(sorted(brush_lot_counts.items()))
    info["reconstructed_bare_lot_counts"] = dict(sorted(bare_lot_counts.items()))

    if n_unique_lots > n_brush:
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_IMPOSSIBLE_LOTS_GT_UNITS")
    if not set(brush_lots).isdisjoint(set(bare_lots)):
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_BRUSH_AND_BARE_SHARE_LOT_ID")

    # Compare independently supplied archive vs caller declared counts DIRECTLY FIRST
    # BEFORE checking observed incomplete-row count ranges!
    decl_units_valid_int = isinstance(decl_units, int) and not isinstance(decl_units, bool) and decl_units >= 0
    caller_units_valid_int = (
        isinstance(expected_caller_units_n, int) and not isinstance(expected_caller_units_n, bool) and expected_caller_units_n >= 0
    )
    decl_lots_valid_int = isinstance(decl_lots, int) and not isinstance(decl_lots, bool) and decl_lots >= 0
    caller_lots_valid_int = (
        isinstance(expected_caller_lots_n, int) and not isinstance(expected_caller_lots_n, bool) and expected_caller_lots_n >= 0
    )
    if decl_units_valid_int and caller_units_valid_int and decl_units != expected_caller_units_n:
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_CALLER_VS_ARCHIVE_UNIT_COUNT_MISMATCH")
    if decl_lots_valid_int and caller_lots_valid_int and decl_lots != expected_caller_lots_n:
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_CALLER_VS_ARCHIVE_LOT_COUNT_MISMATCH")

    if decl_units is None:
        holds.append(f"HOLD_{prefix}_ARCHIVE_MISSING_DECLARED_UNIT_COUNT")
    elif not decl_units_valid_int or decl_units < n_brush or decl_units > max_possible_brush_units:
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_DECLARED_VS_UNIT_COUNT_MISMATCH")
    if decl_lots is None:
        holds.append(f"HOLD_{prefix}_ARCHIVE_MISSING_DECLARED_LOT_COUNT")
    elif not decl_lots_valid_int or decl_lots < n_unique_lots or decl_lots > max_possible_brush_lots:
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_DECLARED_VS_LOT_COUNT_MISMATCH")
    if expected_caller_units_n is not None:
        if not caller_units_valid_int or expected_caller_units_n < n_brush or expected_caller_units_n > max_possible_brush_units:
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_CALLER_VS_ARCHIVE_UNIT_COUNT_MISMATCH")
    if expected_caller_lots_n is not None:
        if not caller_lots_valid_int or expected_caller_lots_n < n_unique_lots or expected_caller_lots_n > max_possible_brush_lots:
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_CALLER_VS_ARCHIVE_LOT_COUNT_MISMATCH")
    if (
        effective_parent_lot_id is not None
        and missing_brush_lot_units == 0
        and unknown_missing_lot_count == 0
        and effective_parent_lot_id not in brush_lots
        and effective_parent_lot_id not in unknown_arm_lots
    ):
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_CANDIDATE_LOT_ABSENT_FROM_UNIT_OBSERVATIONS")

    # Enforce per-lot observed physical conditions & supplied identity bindings (incl. bank_id!)
    # for EVERY tested brush & bare lot
    lot_conds = artifact.get("lot_conditions")
    observed_lot_cond_banks: set[str] = set()

    def _validate_lot_cond_identities(rec: Mapping[str, Any], lot_key: str, *, is_bare_lot: bool) -> None:
        lot_tag = "BARE_LOT_CONDITIONS" if is_bare_lot else "LOT_CONDITIONS"
        if "bank_id" in rec:
            lb = rec["bank_id"]
            if lb is None:
                ni_completeness_holds.append(f"HOLD_{prefix}_{lot_tag}_MISSING_BANK_ID")
            elif not is_strict_literal_str(lb):
                fails.append("INTEGRITY_CONTRADICTION_REJECT")
                fails.append(f"BLOCK_{prefix}_{lot_tag}_INVALID_BANK_ID")
            else:
                if owning_banks and lb not in owning_banks:
                    fails.append("INTEGRITY_CONTRADICTION_REJECT")
                    fails.append("BLOCK_BANK_ID_CONFLICT_ACROSS_LINKED_ARTICLES")
                    fails.append(f"BLOCK_{prefix}_{lot_tag}_BANK_ID_MISMATCH")
                observed_lot_cond_banks.add(str(lb))
        if "product_id" in rec:
            lp = rec["product_id"]
            if lp is None:
                ni_completeness_holds.append(f"HOLD_{prefix}_{lot_tag}_MISSING_PRODUCT_ID")
            elif not is_strict_literal_str(lp) or lp != expected_product_id:
                fails.append("INTEGRITY_CONTRADICTION_REJECT")
                fails.append(f"BLOCK_{prefix}_{lot_tag}_PRODUCT_ID_MISMATCH")
        for r_key in ("route", "route_id"):
            if r_key in rec:
                lr = rec[r_key]
                if lr is None:
                    ni_completeness_holds.append(f"HOLD_{prefix}_{lot_tag}_MISSING_ROUTE")
                elif not is_strict_literal_str(lr) or lr != expected_route:
                    fails.append("INTEGRITY_CONTRADICTION_REJECT")
                    fails.append(f"BLOCK_{prefix}_{lot_tag}_ROUTE_MISMATCH")
        if "site_id" in rec:
            ls = rec["site_id"]
            if ls is None:
                ni_completeness_holds.append(f"HOLD_{prefix}_{lot_tag}_MISSING_SITE_ID")
            elif not is_strict_literal_str(ls) or (effective_site_id is not None and ls != effective_site_id):
                fails.append("INTEGRITY_CONTRADICTION_REJECT")
                fails.append(f"BLOCK_{prefix}_{lot_tag}_SITE_ID_MISMATCH")
        if "lot_id" in rec:
            ll = rec["lot_id"]
            if ll is None:
                ni_completeness_holds.append(f"HOLD_{prefix}_{lot_tag}_MISSING_LOT_ID")
            elif not is_strict_literal_str(ll) or ll != lot_key:
                fails.append("INTEGRITY_CONTRADICTION_REJECT")
                fails.append(f"BLOCK_{prefix}_{lot_tag}_LOT_ID_MISMATCH")

    lot_bare_pores: dict[str, Fraction] = {}
    lot_resolved_ctx: dict[str, dict[str, Any]] = {}
    if lot_conds is None:
        ni_completeness_holds.append(f"HOLD_{prefix}_MISSING_PER_LOT_OBSERVED_CONDITIONS")
    elif not isinstance(lot_conds, Mapping):
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_MALFORMED_PER_LOT_CONDITIONS")
    else:
        checked_lot_cond_keys: set[str] = set()
        for bl in brush_lots:
            checked_lot_cond_keys.add(bl)
            lrec = lot_conds.get(bl)
            if lrec is None:
                ni_completeness_holds.append(f"HOLD_{prefix}_MISSING_BRUSH_LOT_CONDITIONS")
                continue
            if not isinstance(lrec, Mapping):
                fails.append("INTEGRITY_CONTRADICTION_REJECT")
                fails.append(f"BLOCK_{prefix}_MALFORMED_BRUSH_LOT_CONDITIONS")
                continue
            _validate_lot_cond_identities(lrec, bl, is_bare_lot=False)
            l_trace_min = _scan_article_physical_contradictions([lrec], fail_reasons=fails, scope_prefix=f"{prefix}_LOT")
            l_metrics: dict[str, Any] = {}
            l_holds: list[str] = []
            l_ctx = _evaluate_article_physical_and_oxygen(
                lrec,
                is_fallback=False,
                require_measured_coated_po2=True,
                fail_reasons=fails,
                hold_reasons=l_holds,
                metrics=l_metrics,
                prefix=f"{prefix}_LOT",
                mark_spec_failures_hard_block=True,
                trace_min_override=l_trace_min,
            )
            lot_resolved_ctx[bl] = l_ctx
            ni_completeness_holds.extend(l_holds)
            xl_lot = lrec.get("crosslinker_mass_pct")
            if xl_lot is None:
                ni_completeness_holds.append(f"HOLD_{prefix}_LOT_MISSING_CROSSLINKER_MASS_PCT")
            else:
                xl_f = to_exact_fraction(xl_lot)
                if xl_f is None or xl_f != FRAC_ZERO:
                    fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                    fails.append(f"BLOCK_{prefix}_LOT_NONZERO_CROSSLINKER")
            if l_ctx["bare_pore_aperture_frac"] is not None:
                lot_bare_pores[bl] = l_ctx["bare_pore_aperture_frac"]
            # Parent header lot must match its own lot_conditions entry (numeric fields AND ocr_denominator basis)!
            if effective_parent_lot_id is not None and bl == effective_parent_lot_id and expected_article_conditions is not None:
                lot_den = l_ctx.get("ocr_denominator")
                exp_den = expected_article_conditions.get("ocr_denominator")
                if lot_den is not None and exp_den is not None and lot_den != exp_den:
                    fails.append("INTEGRITY_CONTRADICTION_REJECT")
                    fails.append(f"BLOCK_{prefix}_PARENT_VS_LOT_CONDITIONS_OCR_DENOMINATOR_MISMATCH")
                if lot_den is not None and art_den_resolved is not None and lot_den != art_den_resolved:
                    fails.append("INTEGRITY_CONTRADICTION_REJECT")
                    fails.append(f"BLOCK_{prefix}_ARCHIVE_VS_LOT_CONDITIONS_OCR_DENOMINATOR_MISMATCH")
                for ck in ("lot_ocr_frac", "bare_pore_aperture_frac", "brush_thickness_frac", "brush_d_rel_frac", "uncoated_po2_frac", "measured_coated_po2_frac"):
                    if l_ctx.get(ck) is not None and expected_article_conditions.get(ck) is not None:
                        if abs(l_ctx[ck] - expected_article_conditions[ck]) > FRAC_OBS_PARITY_TOL:
                            fails.append("INTEGRITY_CONTRADICTION_REJECT")
                            fails.append(f"BLOCK_{prefix}_PARENT_VS_LOT_CONDITIONS_MISMATCH")
        for cl in bare_lots:
            checked_lot_cond_keys.add(cl)
            crec = lot_conds.get(cl)
            if crec is None:
                ni_completeness_holds.append(f"HOLD_{prefix}_MISSING_BARE_LOT_CONDITIONS")
                continue
            if not isinstance(crec, Mapping):
                fails.append("INTEGRITY_CONTRADICTION_REJECT")
                fails.append(f"BLOCK_{prefix}_MALFORMED_BARE_LOT_CONDITIONS")
                continue
            _validate_lot_cond_identities(crec, cl, is_bare_lot=True)
            cp = to_exact_fraction(crec.get("bare_pore_aperture_um"))
            if crec.get("bare_pore_aperture_um") is None:
                ni_completeness_holds.append(f"HOLD_{prefix}_BARE_LOT_MISSING_PORE_APERTURE")
            elif cp is None or cp < FRAC_PORE_NET_MIN:
                fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                fails.append(f"BLOCK_{prefix}_BARE_LOT_PORE_APERTURE_LT_10_UM")
            elif cp > FRAC_BARE_PORE_MAX:
                fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                fails.append(f"BLOCK_{prefix}_BARE_PORE_OUT_OF_PHYSICAL_BOUNDS")
            else:
                lot_bare_pores[cl] = cp
            # Enforce exact bare geometry invariants on any optional derived/coating fields supplied on bare lot_conditions
            for bk_k, bk_v in crec.items():
                bk_l = str(bk_k).lower()
                if bk_v is None:
                    continue
                if bk_l in CANONICAL_NUMERIC_OBS_GROUPS["brush_thickness_um"]:
                    bf = to_exact_fraction(bk_v)
                    if bf is None or bf != FRAC_ZERO:
                        fails.append("INTEGRITY_CONTRADICTION_REJECT")
                        fails.append(f"BLOCK_{prefix}_BARE_LOT_NONZERO_BRUSH_THICKNESS")
                elif bk_l in DERIVED_UNIT_HWEQ_KEYS:
                    hf = to_exact_fraction(bk_v)
                    if hf is None or hf != FRAC_ZERO:
                        fails.append("INTEGRITY_CONTRADICTION_REJECT")
                        fails.append(f"BLOCK_{prefix}_BARE_LOT_NONZERO_H_WEQ")
                elif bk_l in CROSSLINKER_KEYS:
                    xf = to_exact_fraction(bk_v)
                    if xf is None or xf != FRAC_ZERO:
                        fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                        fails.append(f"BLOCK_{prefix}_BARE_LOT_NONZERO_CROSSLINKER")
                elif bk_l in DERIVED_UNIT_PORE_NET_KEYS:
                    pnf = to_exact_fraction(bk_v)
                    if pnf is None or pnf < FRAC_PORE_NET_MIN or pnf > FRAC_BARE_PORE_MAX:
                        fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                        fails.append(f"BLOCK_{prefix}_BARE_LOT_D_PORE_NET_OUT_OF_BOUNDS")
                    elif cp is not None and pnf != cp:
                        fails.append("INTEGRITY_CONTRADICTION_REJECT")
                        fails.append(f"BLOCK_{prefix}_BARE_LOT_D_PORE_NET_NE_BARE_PORE")
        # Also validate supplied identity bindings on any remaining lot_conditions entries (e.g. when units omitted lot_id/arm)
        for extra_lk, extra_rec in lot_conds.items():
            if extra_lk not in checked_lot_cond_keys and isinstance(extra_rec, Mapping):
                _validate_lot_cond_identities(extra_rec, str(extra_lk), is_bare_lot=False)
                if extra_rec.get("bare_pore_aperture_um") is not None:
                    ep = to_exact_fraction(extra_rec.get("bare_pore_aperture_um"))
                    if ep is not None and FRAC_PORE_NET_MIN <= ep <= FRAC_BARE_PORE_MAX:
                        lot_bare_pores[str(extra_lk)] = ep
        if len(observed_lot_cond_banks) > 1:
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append("BLOCK_BANK_ID_CONFLICT_ACROSS_LINKED_ARTICLES")
            fails.append(f"BLOCK_{prefix}_LOT_CONDITIONS_BANK_ID_MISMATCH")
        # Verify matched concurrent brush-vs-bare bare pore geometry agreement
        for bu in brush_units:
            m_cid = bu.get("matched_control_unit_id")
            if is_strict_literal_str(m_cid) and m_cid in bare_by_id:
                bl_raw = bu.get("lot_id")
                cl_raw = bare_by_id[str(m_cid)].get("lot_id")
                if is_strict_literal_str(bl_raw) and is_strict_literal_str(cl_raw):
                    bl_s, cl_s = str(bl_raw), str(cl_raw)
                    if bl_s in lot_bare_pores and cl_s in lot_bare_pores and abs(lot_bare_pores[bl_s] - lot_bare_pores[cl_s]) > FRAC_OBS_PARITY_TOL:
                        fails.append("INTEGRITY_CONTRADICTION_REJECT")
                        fails.append(f"BLOCK_{prefix}_MATCHED_CONTROL_BARE_PORE_MISMATCH")
    if observed_lot_cond_banks:
        info["observed_lot_condition_bank_ids"] = sorted(observed_lot_cond_banks)

    # Validate ANY optional physical, oxygen, crosslinker, derived, or OCR-denominator evidence supplied on individual
    # unit rows against BOTH hard physical/spec bounds AND their owning lot's lot_conditions / archive header!
    # Omitted optional unit physical fields stay cleanly allowed.
    unit_num_obs_by_lot: dict[tuple[str, str, str], list[Fraction]] = {}
    unit_str_obs_by_lot: dict[tuple[str, str], list[str]] = {}
    _ARM_SCOPED_UNIT_GROUPS = frozenset({"brush_thickness_um", "brush_d_rel", "measured_coated_po2", "cluster_surface_po2", "core_po2"})
    _UNIT_DREL_ALIASES = CANONICAL_NUMERIC_OBS_GROUPS["brush_d_rel"] + ("p_rel", "d_rel")
    _GRP_TO_LCTX_KEY = {
        "bare_pore_aperture_um": "bare_pore_aperture_frac",
        "brush_thickness_um": "brush_thickness_frac",
        "brush_d_rel": "brush_d_rel_frac",
        "measured_lot_ocr_pmol_min_ieq": "lot_ocr_frac",
        "uncoated_po2": "uncoated_po2_frac",
        "measured_coated_po2": "measured_coated_po2_frac",
    }
    _GRP_TO_HEADER_KEY = {
        "bare_pore_aperture_um": "bare_pore_aperture_um",
        "brush_thickness_um": "brush_thickness_um",
        "brush_d_rel": "brush_d_rel",
        "measured_lot_ocr_pmol_min_ieq": "measured_lot_ocr_pmol_min_ieq",
        "uncoated_po2": "uncoated_stack_worst_face_po2_mmhg",
        "measured_coated_po2": "measured_coated_worst_face_po2_mmhg",
    }
    bare_id_to_matched_brush_lot: dict[str, str] = {}
    for bu in brush_units:
        m_cid = bu.get("matched_control_unit_id")
        bl_raw = bu.get("lot_id")
        if is_strict_literal_str(m_cid) and is_strict_literal_str(bl_raw):
            bare_id_to_matched_brush_lot[str(m_cid)] = str(bl_raw)

    for u in brush_units + bare_units + unknown_arm_units:
        u_lot_raw = u.get("lot_id")
        u_lot_s: Optional[str] = str(u_lot_raw) if is_strict_literal_str(u_lot_raw) else None
        is_brush_u = u.get("arm") == UNIT_ARM_BRUSH
        is_bare_u = u.get("arm") == UNIT_ARM_BARE
        is_unknown_arm_u = not is_brush_u and not is_bare_u
        owning_lctx = lot_resolved_ctx.get(u_lot_s) if u_lot_s is not None else None
        owning_lrec = (
            lot_conds.get(u_lot_s)
            if (isinstance(lot_conds, Mapping) and u_lot_s is not None and isinstance(lot_conds.get(u_lot_s), Mapping))
            else None
        )
        u_num: dict[str, list[Fraction]] = {g: [] for g in CANONICAL_NUMERIC_OBS_GROUPS}
        u_trace_mins: dict[str, list[Fraction]] = {r: [] for r in TYPED_O2_ROLES}
        u_dens: list[str] = []
        u_pore_nets: list[Fraction] = []
        u_hweqs: list[Fraction] = []

        def _check_unit_o2_val_bounds(o2_role_name: str, fv_o2: Fraction) -> None:
            if fv_o2 <= FRAC_ZERO or fv_o2 > FRAC_P_EXT:
                fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                fails.append(f"BLOCK_{prefix}_UNIT_{o2_role_name.upper()}_OUT_OF_BOUNDS")
            elif fv_o2 < FRAC_HYPOXIA_FLOOR:
                fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                fails.append("BLOCK_MEASURED_COATED_WORST_FACE_PO2_LT_15_MMHG")
                fails.append(f"BLOCK_{prefix}_UNIT_{o2_role_name.upper()}_LT_15_MMHG")

        def _collect_unit_phys(node: Any, depth: int = 0) -> None:
            if depth > 32:
                fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                fails.append(f"BLOCK_{prefix}_UNIT_EXCESSIVE_NESTING_DEPTH")
                return
            if isinstance(node, Mapping):
                for uk, uv in node.items():
                    ukl = str(uk).lower()
                    if ukl in CANONICAL_STR_OBS_GROUPS["ocr_denominator"]:
                        if uv is None:
                            ni_completeness_holds.append(f"HOLD_{prefix}_UNIT_MISSING_OCR_DENOMINATOR")
                        elif not isinstance(uv, str) or uv not in OCR_DENOMINATOR_CAPS_FRAC:
                            fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                            fails.append(f"BLOCK_{prefix}_UNIT_INVALID_OCR_DENOMINATOR")
                        else:
                            u_dens.append(uv)
                        continue
                    if ukl in CROSSLINKER_KEYS:
                        if uv is None:
                            ni_completeness_holds.append(f"HOLD_{prefix}_UNIT_MISSING_CROSSLINKER")
                        else:
                            xl_f = to_exact_fraction(uv)
                            if xl_f is None or xl_f != FRAC_ZERO:
                                fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                                fails.append(f"BLOCK_{prefix}_UNIT_NONZERO_CROSSLINKER")
                        continue
                    if ukl in DERIVED_UNIT_PORE_NET_KEYS:
                        if uv is None:
                            ni_completeness_holds.append(f"HOLD_{prefix}_UNIT_MISSING_D_PORE_NET")
                        else:
                            pn_f = to_exact_fraction(uv)
                            if pn_f is None or pn_f < FRAC_PORE_NET_MIN or pn_f > FRAC_BARE_PORE_MAX:
                                fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                                fails.append(f"BLOCK_{prefix}_UNIT_BILATERAL_PORE_CONSTRICTION_LT_10_UM")
                            else:
                                u_pore_nets.append(pn_f)
                        continue
                    if ukl in DERIVED_UNIT_HWEQ_KEYS:
                        if uv is None:
                            ni_completeness_holds.append(f"HOLD_{prefix}_UNIT_MISSING_H_WEQ")
                        else:
                            hw_f = to_exact_fraction(uv)
                            if hw_f is None:
                                fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                                fails.append(f"BLOCK_{prefix}_UNIT_GATE_A0B_H_WEQ_GT_4P67_UM")
                            else:
                                u_hweqs.append(hw_f)
                        continue
                    o2_role = _classify_o2_role(ukl, inside_b0b=False)
                    if o2_role is not None:
                        if uv is None:
                            ni_completeness_holds.append(f"HOLD_{prefix}_UNIT_MISSING_{o2_role.upper()}")
                        elif isinstance(uv, Mapping):
                            _collect_unit_phys(uv, depth + 1)
                        elif isinstance(uv, list) and len(uv) > 0 and all(isinstance(elem, Mapping) for elem in uv):
                            t_vals: list[Fraction] = []
                            for elem in uv:
                                for ek, ev in elem.items():
                                    ekl = str(ek).lower()
                                    if _classify_o2_role(ekl, inside_b0b=False) == o2_role and ev is not None and not _is_oxygen_container(ev):
                                        evs, bad_ev = _extract_oxygen_fractions(ev)
                                        if bad_ev:
                                            fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                                            fails.append(f"BLOCK_{prefix}_UNIT_NON_FINITE_{o2_role.upper()}")
                                        else:
                                            for fv_e in evs:
                                                _check_unit_o2_val_bounds(o2_role, fv_e)
                                            t_vals.extend(evs)
                            if t_vals:
                                u_trace_mins[o2_role].append(min(t_vals))
                        else:
                            o2_vals, had_bad = _extract_oxygen_fractions(uv)
                            if had_bad:
                                fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                                fails.append(f"BLOCK_{prefix}_UNIT_NON_FINITE_{o2_role.upper()}")
                            elif isinstance(uv, list) and o2_vals:
                                for fv_e in o2_vals:
                                    _check_unit_o2_val_bounds(o2_role, fv_e)
                                u_trace_mins[o2_role].append(min(o2_vals))
                            else:
                                u_num[o2_role].extend(o2_vals)
                        continue
                    matched_grp: Optional[str] = None
                    if ukl in _UNIT_DREL_ALIASES:
                        matched_grp = "brush_d_rel"
                    else:
                        for grp, aliases in CANONICAL_NUMERIC_OBS_GROUPS.items():
                            if grp in TYPED_O2_ROLES or grp == "brush_d_rel":
                                continue
                            if ukl in aliases:
                                matched_grp = grp
                                break
                    if matched_grp is not None:
                        if uv is None:
                            ni_completeness_holds.append(f"HOLD_{prefix}_UNIT_MISSING_{matched_grp.upper()}")
                        else:
                            fv = to_exact_fraction(uv)
                            if fv is None:
                                fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                                fails.append(f"BLOCK_{prefix}_UNIT_NON_FINITE_{matched_grp.upper()}")
                            else:
                                u_num[matched_grp].append(fv)
                        continue
                    if isinstance(uv, (Mapping, list)):
                        _collect_unit_phys(uv, depth + 1)
            elif isinstance(node, list):
                for item in node:
                    if isinstance(item, (Mapping, list)):
                        _collect_unit_phys(item, depth + 1)

        _collect_unit_phys(u)

        # Check unit OCR denominator conflicts (internal, vs owning lot, vs archive header, and cross-unit same lot)
        eff_u_den: Optional[str] = None
        if u_dens:
            if len(set(u_dens)) > 1:
                fails.append("INTEGRITY_CONTRADICTION_REJECT")
                fails.append(f"BLOCK_{prefix}_UNIT_CONFLICTING_OCR_DENOMINATOR")
            eff_u_den = u_dens[0]
            ref_dens: list[str] = []
            if owning_lctx is not None and isinstance(owning_lctx.get("ocr_denominator"), str):
                ref_dens.append(str(owning_lctx["ocr_denominator"]))
            if ((u_lot_s is not None and u_lot_s == effective_parent_lot_id) or owning_lctx is None) and isinstance(art_den_resolved, str):
                ref_dens.append(str(art_den_resolved))
            if u_lot_s is not None and u_lot_s == effective_parent_lot_id and expected_article_conditions is not None and isinstance(expected_article_conditions.get("ocr_denominator"), str):
                ref_dens.append(str(expected_article_conditions["ocr_denominator"]))
            if any(rd != eff_u_den for rd in ref_dens):
                fails.append("INTEGRITY_CONTRADICTION_REJECT")
                fails.append(f"BLOCK_{prefix}_UNIT_VS_LOT_OCR_DENOMINATOR_MISMATCH")
            if u_lot_s is not None:
                unit_str_obs_by_lot.setdefault((u_lot_s, "ocr_denominator"), []).append(eff_u_den)

        # Helper for owning lot / parent reference scalar lookup by physical group
        def _lot_ref_vals_for_group(grp_name: str) -> list[Fraction]:
            rvals: list[Fraction] = []
            if grp_name in ("brush_thickness_um", "brush_d_rel") and (is_bare_u or is_unknown_arm_u):
                return rvals
            if grp_name == "bare_pore_aperture_um" and u_lot_s is not None and u_lot_s in lot_bare_pores:
                rvals.append(lot_bare_pores[u_lot_s])
            lctx_k_loc = _GRP_TO_LCTX_KEY.get(grp_name)
            if lctx_k_loc is not None and owning_lctx is not None and owning_lctx.get(lctx_k_loc) is not None:
                rvals.append(owning_lctx[lctx_k_loc])
            if owning_lrec is not None and grp_name in ("cluster_surface_po2", "core_po2"):
                for ak_loc in CANONICAL_NUMERIC_OBS_GROUPS[grp_name]:
                    if owning_lrec.get(ak_loc) is not None:
                        rf_loc = to_exact_fraction(owning_lrec[ak_loc])
                        if rf_loc is not None:
                            rvals.append(rf_loc)
            if u_lot_s is not None and u_lot_s == effective_parent_lot_id and lctx_k_loc is not None:
                if expected_article_conditions is not None and expected_article_conditions.get(lctx_k_loc) is not None:
                    rvals.append(expected_article_conditions[lctx_k_loc])
                hk_loc = _GRP_TO_HEADER_KEY.get(grp_name)
                if hk_loc is not None and artifact.get(hk_loc) is not None:
                    hf_loc = to_exact_fraction(artifact[hk_loc])
                    if hf_loc is not None:
                        rvals.append(hf_loc)
            return rvals

        # Enforce exact-rational hard bounds & same-lot/same-role reconciliation on EVERY supplied numeric physical group!
        for grp, vals in u_num.items():
            if not vals:
                continue
            if len(vals) >= 2 and (max(vals) - min(vals)) > FRAC_OBS_PARITY_TOL:
                fails.append("INTEGRITY_CONTRADICTION_REJECT")
                fails.append(f"BLOCK_{prefix}_UNIT_CONFLICTING_{grp.upper()}")
            for fv in vals:
                if grp == "bare_pore_aperture_um":
                    if fv < FRAC_PORE_NET_MIN:
                        fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                        fails.append(f"BLOCK_{prefix}_UNIT_BARE_PORE_LT_10_UM")
                    elif fv > FRAC_BARE_PORE_MAX:
                        fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                        fails.append(f"BLOCK_{prefix}_UNIT_BARE_PORE_OUT_OF_PHYSICAL_BOUNDS")
                elif grp == "brush_thickness_um":
                    if is_bare_u:
                        if fv != FRAC_ZERO:
                            fails.append("INTEGRITY_CONTRADICTION_REJECT")
                            fails.append(f"BLOCK_{prefix}_BARE_UNIT_NONZERO_BRUSH_THICKNESS")
                    elif is_brush_u:
                        if fv <= FRAC_ZERO or fv > FRAC_BRUSH_H_MAX:
                            fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                            fails.append(f"BLOCK_{prefix}_UNIT_BRUSH_THICKNESS_OUT_OF_BOUNDS")
                    else:
                        # Unknown arm: apply ONLY role-independent impossibility checks (0 is valid for bare, (0, 3.5] for brush)
                        if fv < FRAC_ZERO or fv > FRAC_BRUSH_H_MAX:
                            fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                            fails.append(f"BLOCK_{prefix}_UNIT_BRUSH_THICKNESS_OUT_OF_BOUNDS")
                elif grp == "brush_d_rel":
                    if fv < FRAC_BRUSH_DREL_MIN or fv > FRAC_BRUSH_DREL_MAX:
                        fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                        fails.append(f"BLOCK_{prefix}_UNIT_BRUSH_D_REL_OUT_OF_BOUNDS")
                elif grp == "measured_lot_ocr_pmol_min_ieq":
                    den_for_cap = eff_u_den or (
                        str(owning_lctx["ocr_denominator"])
                        if (owning_lctx is not None and isinstance(owning_lctx.get("ocr_denominator"), str))
                        else (str(art_den_resolved) if isinstance(art_den_resolved, str) else None)
                    )
                    cap_f = OCR_DENOMINATOR_CAPS_FRAC.get(den_for_cap, FRAC_WHOLE_PREP_OCR_MAX) if den_for_cap else FRAC_WHOLE_PREP_OCR_MAX
                    if fv <= FRAC_ZERO or fv > cap_f or fv > FRAC_WHOLE_PREP_OCR_MAX:
                        fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                        fails.append(f"BLOCK_{prefix}_UNIT_OCR_EXCEEDS_DENOMINATOR_CAP")
                elif grp in ("measured_coated_po2", "cluster_surface_po2", "core_po2"):
                    _check_unit_o2_val_bounds(grp, fv)
                elif grp == "uncoated_po2":
                    if fv <= FRAC_ZERO or fv > FRAC_P_EXT:
                        fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                        fails.append(f"BLOCK_{prefix}_UNIT_UNCOATED_PO2_OUT_OF_BOUNDS")
                    elif fv < FRAC_HYPOXIA_FLOOR:
                        has_pass_o2 = any(v >= FRAC_HYPOXIA_FLOOR for v in u_num["measured_coated_po2"]) or (
                            owning_lctx is not None
                            and owning_lctx.get("measured_coated_po2_frac") is not None
                            and owning_lctx["measured_coated_po2_frac"] >= FRAC_HYPOXIA_FLOOR
                        )
                        if not has_pass_o2:
                            fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                            fails.append(f"BLOCK_{prefix}_UNIT_UNCOATED_PO2_LT_15_MMHG")

            # Reconcile against owning lot_conditions[u_lot] (and parent archive/candidate conditions!)
            ref_vals = _lot_ref_vals_for_group(grp)
            for fv in vals:
                if any(abs(fv - rv) > FRAC_OBS_PARITY_TOL for rv in ref_vals):
                    fails.append("INTEGRITY_CONTRADICTION_REJECT")
                    fails.append(f"BLOCK_{prefix}_UNIT_VS_LOT_{grp.upper()}_MISMATCH")
                    break
            if u_lot_s is not None:
                if grp in _ARM_SCOPED_UNIT_GROUPS:
                    if is_brush_u or is_bare_u:
                        arm_tag = "BRUSH" if is_brush_u else "BARE"
                        unit_num_obs_by_lot.setdefault((u_lot_s, arm_tag, grp), []).extend(vals)
                else:
                    unit_num_obs_by_lot.setdefault((u_lot_s, "LOT", grp), []).extend(vals)

        # Exact lossless equality check between unit-level O2 trace minimum and same-role declared minimum (ZERO tolerance!)
        for o2_role_t, tmins in u_trace_mins.items():
            if not tmins:
                continue
            if len(tmins) >= 2 and min(tmins) != max(tmins):
                fails.append("INTEGRITY_CONTRADICTION_REJECT")
                fails.append(f"BLOCK_{prefix}_UNIT_CONFLICTING_{o2_role_t.upper()}_TRACE_MINIMA")
            u_t_min = min(tmins)
            for ds in u_num[o2_role_t]:
                if ds != u_t_min:
                    fails.append("INTEGRITY_CONTRADICTION_REJECT")
                    fails.append("BLOCK_TRACE_MIN_DISAGREES_WITH_DECLARED_WORST_FACE_PO2")
                    fails.append(f"BLOCK_{prefix}_UNIT_TRACE_MIN_DISAGREES_WITH_DECLARED_{o2_role_t.upper()}")
                    break
            t_ref_vals = _lot_ref_vals_for_group(o2_role_t)
            for rv in t_ref_vals:
                if rv != u_t_min:
                    fails.append("INTEGRITY_CONTRADICTION_REJECT")
                    fails.append("BLOCK_TRACE_MIN_DISAGREES_WITH_DECLARED_WORST_FACE_PO2")
                    fails.append(f"BLOCK_{prefix}_UNIT_TRACE_MIN_VS_LOT_{o2_role_t.upper()}_MISMATCH")
                    break

        # Derived bilateral pore patency & water-equivalent path checks on unit-level readings
        u_pore_f = u_num["bare_pore_aperture_um"][0] if u_num["bare_pore_aperture_um"] else (lot_bare_pores.get(u_lot_s) if u_lot_s else None)
        if u_pore_f is None and is_bare_u:
            u_uid_raw = u.get("unit_id")
            if is_strict_literal_str(u_uid_raw) and str(u_uid_raw) in bare_id_to_matched_brush_lot:
                u_pore_f = lot_bare_pores.get(bare_id_to_matched_brush_lot[str(u_uid_raw)])
        u_h_self = u_num["brush_thickness_um"][0] if u_num["brush_thickness_um"] else None
        u_d_self = u_num["brush_d_rel"][0] if u_num["brush_d_rel"] else None
        u_h_f = u_h_self if u_h_self is not None else (owning_lctx.get("brush_thickness_frac") if (is_brush_u and owning_lctx) else None)
        u_d_f = u_d_self if u_d_self is not None else (owning_lctx.get("brush_d_rel_frac") if (is_brush_u and owning_lctx) else None)

        if is_brush_u:
            if (u_num["bare_pore_aperture_um"] or u_num["brush_thickness_um"]) and u_pore_f is not None and u_h_f is not None and u_h_f > FRAC_ZERO:
                if u_pore_f - Fraction(2, 1) * u_h_f < FRAC_PORE_NET_MIN:
                    fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                    fails.append(f"BLOCK_{prefix}_UNIT_BILATERAL_PORE_CONSTRICTION_LT_10_UM")
            if (u_num["brush_thickness_um"] or u_num["brush_d_rel"]) and u_h_f is not None and u_d_f is not None and u_d_f > FRAC_ZERO:
                if (u_h_f / u_d_f) > FRAC_HWEQ_MAX:
                    fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                    fails.append(f"BLOCK_{prefix}_UNIT_GATE_A0B_H_WEQ_GT_4P67_UM")
        elif is_unknown_arm_u and u_h_self is not None and u_h_self > FRAC_ZERO:
            if u_pore_f is not None and u_pore_f - Fraction(2, 1) * u_h_self < FRAC_PORE_NET_MIN:
                fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                fails.append(f"BLOCK_{prefix}_UNIT_BILATERAL_PORE_CONSTRICTION_LT_10_UM")
            if u_d_self is not None and u_d_self > FRAC_ZERO and (u_h_self / u_d_self) > FRAC_HWEQ_MAX:
                fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                fails.append(f"BLOCK_{prefix}_UNIT_GATE_A0B_H_WEQ_GT_4P67_UM")

        if u_pore_nets:
            if len(u_pore_nets) >= 2 and min(u_pore_nets) != max(u_pore_nets):
                fails.append("INTEGRITY_CONTRADICTION_REJECT")
                fails.append(f"BLOCK_{prefix}_UNIT_CONFLICTING_D_PORE_NET")
            if is_bare_u:
                if u_pore_f is not None and any(pn != u_pore_f for pn in u_pore_nets):
                    fails.append("INTEGRITY_CONTRADICTION_REJECT")
                    fails.append(f"BLOCK_{prefix}_BARE_UNIT_D_PORE_NET_NE_BARE_PORE")
            elif is_brush_u:
                lot_pore_b = lot_bare_pores.get(u_lot_s) if u_lot_s else None
                lot_h_b = owning_lctx.get("brush_thickness_frac") if owning_lctx else None
                exp_pn_cands: list[Fraction] = []
                if u_pore_f is not None and u_h_f is not None:
                    exp_pn_cands.append(u_pore_f - Fraction(2, 1) * u_h_f)
                if lot_pore_b is not None and lot_h_b is not None:
                    exp_pn_cands.append(lot_pore_b - Fraction(2, 1) * lot_h_b)
                if exp_pn_cands and any(any(pn != epn for epn in exp_pn_cands) for pn in u_pore_nets):
                    fails.append("INTEGRITY_CONTRADICTION_REJECT")
                    fails.append(f"BLOCK_{prefix}_UNIT_VS_LOT_D_PORE_NET_MISMATCH")
            else:
                if u_pore_f is not None:
                    if u_h_self is not None:
                        exp_pn_self = u_pore_f - Fraction(2, 1) * u_h_self
                        if any(pn != exp_pn_self for pn in u_pore_nets):
                            fails.append("INTEGRITY_CONTRADICTION_REJECT")
                            fails.append(f"BLOCK_{prefix}_UNIT_VS_LOT_D_PORE_NET_MISMATCH")
                    elif any(pn > u_pore_f or pn < u_pore_f - Fraction(2, 1) * FRAC_BRUSH_H_MAX for pn in u_pore_nets):
                        fails.append("INTEGRITY_CONTRADICTION_REJECT")
                        fails.append(f"BLOCK_{prefix}_UNIT_D_PORE_NET_IMPOSSIBLE_FOR_ANY_ROLE")

        if u_hweqs:
            if len(u_hweqs) >= 2 and (max(u_hweqs) - min(u_hweqs)) > FRAC_OBS_PARITY_TOL:
                fails.append("INTEGRITY_CONTRADICTION_REJECT")
                fails.append(f"BLOCK_{prefix}_UNIT_CONFLICTING_H_WEQ")
            if is_bare_u:
                if any(hw != FRAC_ZERO for hw in u_hweqs):
                    fails.append("INTEGRITY_CONTRADICTION_REJECT")
                    fails.append(f"BLOCK_{prefix}_BARE_UNIT_NONZERO_H_WEQ")
            elif is_brush_u:
                if any(hw <= FRAC_ZERO or hw > FRAC_HWEQ_MAX for hw in u_hweqs):
                    fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                    fails.append(f"BLOCK_{prefix}_UNIT_GATE_A0B_H_WEQ_GT_4P67_UM")
                else:
                    exp_hw_cands: list[Fraction] = []
                    if u_h_f is not None and u_d_f is not None and u_d_f > FRAC_ZERO:
                        exp_hw_cands.append(u_h_f / u_d_f)
                    lot_h_b = owning_lctx.get("brush_thickness_frac") if owning_lctx else None
                    lot_d_b = owning_lctx.get("brush_d_rel_frac") if owning_lctx else None
                    if lot_h_b is not None and lot_d_b is not None and lot_d_b > FRAC_ZERO:
                        exp_hw_cands.append(lot_h_b / lot_d_b)
                    if exp_hw_cands and any(any(abs(hw - ehw) > FRAC_OBS_PARITY_TOL for ehw in exp_hw_cands) for hw in u_hweqs):
                        fails.append("INTEGRITY_CONTRADICTION_REJECT")
                        fails.append(f"BLOCK_{prefix}_UNIT_VS_LOT_H_WEQ_MISMATCH")
            else:
                # Unknown arm: [0, 4.67] is admissible across {bare, brush}; check internal self-consistency if thickness is supplied
                if any(hw < FRAC_ZERO or hw > FRAC_HWEQ_MAX for hw in u_hweqs):
                    fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                    fails.append(f"BLOCK_{prefix}_UNIT_GATE_A0B_H_WEQ_GT_4P67_UM")
                elif u_h_self is not None:
                    if u_h_self == FRAC_ZERO and any(hw != FRAC_ZERO for hw in u_hweqs):
                        fails.append("INTEGRITY_CONTRADICTION_REJECT")
                        fails.append(f"BLOCK_{prefix}_UNIT_ZERO_THICKNESS_NONZERO_H_WEQ")
                    elif u_h_self > FRAC_ZERO and any(hw == FRAC_ZERO for hw in u_hweqs):
                        fails.append("INTEGRITY_CONTRADICTION_REJECT")
                        fails.append(f"BLOCK_{prefix}_UNIT_NONZERO_THICKNESS_ZERO_H_WEQ")
                    elif u_h_self > FRAC_ZERO and u_d_self is not None and u_d_self > FRAC_ZERO:
                        exp_hw_self = u_h_self / u_d_self
                        if any(abs(hw - exp_hw_self) > FRAC_OBS_PARITY_TOL for hw in u_hweqs):
                            fails.append("INTEGRITY_CONTRADICTION_REJECT")
                            fails.append(f"BLOCK_{prefix}_UNIT_VS_LOT_H_WEQ_MISMATCH")

    for (_, _, grp), vals in unit_num_obs_by_lot.items():
        if len(vals) >= 2 and (max(vals) - min(vals)) > FRAC_OBS_PARITY_TOL:
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_WITHIN_LOT_UNIT_CONFLICTING_{grp.upper()}")
    for (_, grp), svals in unit_str_obs_by_lot.items():
        if len(set(svals)) >= 2:
            fails.append("INTEGRITY_CONTRADICTION_REJECT")
            fails.append(f"BLOCK_{prefix}_WITHIN_LOT_UNIT_CONFLICTING_{grp.upper()}")

    if n_brush < 8:
        ni_completeness_holds.append(f"HOLD_{prefix}_RECONSTRUCTED_BRUSH_UNITS_LT_8")
    if n_bare < 8:
        ni_completeness_holds.append(f"HOLD_{prefix}_RECONSTRUCTED_BARE_UNITS_LT_8")
    if n_unique_lots < 2:
        if n_brush >= 8 and n_unique_lots + missing_brush_lot_units + n_unknown_arm < 2:
            fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
            fails.append(f"BLOCK_{prefix}_BRUSH_LOTS_LT_2")
        else:
            ni_completeness_holds.append(f"HOLD_{prefix}_RECONSTRUCTED_BRUSH_LOTS_LT_2")
    if n_unique_bare_lots < 2:
        if n_bare >= 8 and n_unique_bare_lots + missing_bare_lot_units + n_unknown_arm < 2:
            fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
            fails.append(f"BLOCK_{prefix}_BARE_COMPARATOR_LOTS_LT_2")
        else:
            ni_completeness_holds.append(f"HOLD_{prefix}_RECONSTRUCTED_BARE_LOTS_LT_2")
    if n_brush >= 8 and any(cnt + missing_brush_lot_units + n_unknown_arm < 4 for cnt in brush_lot_counts.values()):
        fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
        fails.append(f"BLOCK_{prefix}_BRUSH_LOT_UNITS_LT_4")
    if n_bare >= 8 and any(cnt + missing_bare_lot_units + n_unknown_arm < 4 for cnt in bare_lot_counts.values()):
        fails.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
        fails.append(f"BLOCK_{prefix}_BARE_LOT_UNITS_LT_4")

    holds.extend(ni_completeness_holds)
    # Unified snapshot of ALL header, physical, oxygen, identity, alpha, count, and unit-level
    # evidence-completeness holds (excluding only missing top-level declared status, which stays in
    # blocking `holds` without triggering a false status-vs-status contradiction).
    all_evidence_completeness_holds = _dedup_ordered(
        [h for h in holds if h != f"HOLD_{prefix}_ARCHIVE_MISSING_ADJUDICATED_STATUS"]
    )
    if (
        has_duplicate_animal_id
        or has_unmatched_bare_rows_reject
        or has_out_of_reportable_range
        or alpha_f is None
        or n_brush < 2
        or n_bare < 2
    ):
        return (None, fails, holds, info)

    # Analyze strictly the 1-to-1 matched bare control rows (identical to bare_units when bijection holds)
    analyzed_bare_units = matched_bare_units if len(matched_bare_units) == n_bare else bare_units

    def _valid_dec_in_range(raw: Any, lo: Decimal, hi: Decimal, *, strict_lo: bool = False) -> Optional[float]:
        d = to_exact_decimal(raw)
        if d is None or d > hi or (d <= lo if strict_lo else d < lo):
            return None
        return float(d)

    brush_col_vals = [_valid_dec_in_range(u.get("collagen_um"), Decimal("0"), Decimal("10000")) for u in brush_units]
    brush_sma_vals = [_valid_dec_in_range(u.get("alpha_sma_area_pct"), Decimal("0"), Decimal("100"), strict_lo=True) for u in brush_units]
    bare_sma_vals = [_valid_dec_in_range(u.get("alpha_sma_area_pct"), Decimal("0"), Decimal("100"), strict_lo=True) for u in analyzed_bare_units]
    brush_mvd_vals = [_valid_dec_in_range(u.get("perfused_mvd_mm2"), Decimal("0"), Decimal("100000"), strict_lo=True) for u in brush_units]
    bare_mvd_vals = [_valid_dec_in_range(u.get("perfused_mvd_mm2"), Decimal("0"), Decimal("100000"), strict_lo=True) for u in analyzed_bare_units]
    brush_ret_vals = [_valid_dec_in_range(u.get("retention_28d_pct"), Decimal("0"), Decimal("100")) for u in brush_units]
    brush_delam_vals = [
        u.get("delamination_events")
        if (not isinstance(u.get("delamination_events"), bool) and isinstance(u.get("delamination_events"), int) and u.get("delamination_events") >= 0)
        else None
        for u in brush_units
    ]

    has_col_complete = all(v is not None for v in brush_col_vals)
    has_sma_complete = all(v is not None for v in brush_sma_vals) and all(v is not None for v in bare_sma_vals)
    has_mvd_complete = all(v is not None for v in brush_mvd_vals) and all(v is not None for v in bare_mvd_vals)
    has_ret_complete = all(v is not None for v in brush_ret_vals)
    has_delam_complete = all(v is not None for v in brush_delam_vals)

    # Pooled fixed-tested-lots intervals (scale-invariant approximate Welch-Fieller for ratios);
    # defer ONLY endpoints whose required numeric measurements are missing/invalid!
    recomp_eps: dict[str, tuple[float, float]] = {}
    unbounded_ratio_eps: set[str] = set()
    endpoint_stat_holds: list[str] = []
    point_ratios: dict[str, float] = {}

    col_l: Optional[float] = None
    col_u: Optional[float] = None
    if has_col_complete:
        col_l, col_u = _one_sample_bonf_ci([float(v) for v in brush_col_vals if v is not None], alpha_f, floor_zero=True)
        recomp_eps["collagen_um"] = (col_l, col_u)

    sma_l: Optional[float] = None
    sma_u: Optional[float] = None
    sma_bounded = False
    if has_sma_complete:
        sma_l, sma_u, sma_r, sma_bounded = _approx_welch_fieller_ratio_bonf_ci(
            [float(v) for v in brush_sma_vals if v is not None],
            [float(v) for v in bare_sma_vals if v is not None],
            alpha_f,
        )
        point_ratios["alpha_sma_ratio"] = round(sma_r, 6)
        if sma_bounded and sma_l is not None and sma_u is not None:
            recomp_eps["alpha_sma_ratio"] = (sma_l, sma_u)
        else:
            unbounded_ratio_eps.add("alpha_sma_ratio")
            endpoint_stat_holds.append(f"HOLD_{prefix}_UNBOUNDED_RATIO_DENOMINATOR_ALPHA_SMA")

    mvd_l: Optional[float] = None
    mvd_u: Optional[float] = None
    mvd_bounded = False
    if has_mvd_complete:
        mvd_l, mvd_u, mvd_r, mvd_bounded = _approx_welch_fieller_ratio_bonf_ci(
            [float(v) for v in brush_mvd_vals if v is not None],
            [float(v) for v in bare_mvd_vals if v is not None],
            alpha_f,
        )
        point_ratios["perfused_mvd_ratio"] = round(mvd_r, 6)
        if mvd_bounded and mvd_l is not None and mvd_u is not None:
            recomp_eps["perfused_mvd_ratio"] = (mvd_l, mvd_u)
        else:
            unbounded_ratio_eps.add("perfused_mvd_ratio")
            endpoint_stat_holds.append(f"HOLD_{prefix}_UNBOUNDED_RATIO_DENOMINATOR_PERFUSED_MVD")

    ret_l95: Optional[float] = None
    ret_u95: Optional[float] = None
    if has_ret_complete:
        ret_l95, ret_u95 = _one_sample_bonf_ci([float(v) for v in brush_ret_vals if v is not None], 0.05, floor_zero=True)
        info["reconstructed_retention_28d_l95_pct"] = round(ret_l95, 4)

    total_delam: Optional[int] = None
    if has_delam_complete:
        total_delam = sum(int(v) for v in brush_delam_vals if v is not None)
        info["reconstructed_delamination_events"] = total_delam

    if point_ratios:
        info["reconstructed_arithmetic_point_ratios"] = point_ratios
    info["reconstructed_bonferroni_intervals"] = {
        k: {"l_bonf": round(v[0], 4), "u_bonf": round(v[1], 4)} for k, v in recomp_eps.items()
    }

    if "co_primary_endpoints" in artifact and artifact["co_primary_endpoints"] is not None:
        _validate_declared_co_primary_endpoints(
            artifact["co_primary_endpoints"], recomp_eps, fails, prefix, unbounded_ratio_eps=frozenset(unbounded_ratio_eps)
        )
    if caller_co_primary_endpoints is not None:
        _validate_declared_co_primary_endpoints(
            caller_co_primary_endpoints, recomp_eps, fails, f"{prefix}_CALLER", unbounded_ratio_eps=frozenset(unbounded_ratio_eps)
        )

    # Inter-lot homogeneity (exact ANOVA F-test, raw unrounded p >= 0.10) + per-lot margin consistency across EVERY tested lot
    lot_col_groups = {
        bl: [v for u in brush_units if u.get("lot_id") == bl and (v := _valid_dec_in_range(u.get("collagen_um"), Decimal("0"), Decimal("10000"))) is not None]
        for bl in brush_lots
    }
    lot_sma_groups = {
        bl: [v for u in brush_units if u.get("lot_id") == bl and (v := _valid_dec_in_range(u.get("alpha_sma_area_pct"), Decimal("0"), Decimal("100"), strict_lo=True)) is not None]
        for bl in brush_lots
    }
    lot_mvd_groups = {
        bl: [v for u in brush_units if u.get("lot_id") == bl and (v := _valid_dec_in_range(u.get("perfused_mvd_mm2"), Decimal("0"), Decimal("100000"), strict_lo=True)) is not None]
        for bl in brush_lots
    }
    lot_ret_groups = {
        bl: [v for u in brush_units if u.get("lot_id") == bl and (v := _valid_dec_in_range(u.get("retention_28d_pct"), Decimal("0"), Decimal("100"))) is not None]
        for bl in brush_lots
    }
    bare_sma_groups = {
        cl: [v for u in analyzed_bare_units if u.get("lot_id") == cl and (v := _valid_dec_in_range(u.get("alpha_sma_area_pct"), Decimal("0"), Decimal("100"), strict_lo=True)) is not None]
        for cl in bare_lots
    }
    bare_mvd_groups = {
        cl: [v for u in analyzed_bare_units if u.get("lot_id") == cl and (v := _valid_dec_in_range(u.get("perfused_mvd_mm2"), Decimal("0"), Decimal("100000"), strict_lo=True)) is not None]
        for cl in bare_lots
    }

    homog_p_raw: dict[str, float] = {}
    homog_p_display: dict[str, float] = {}
    for h_name, grp in (
        ("brush_collagen", lot_col_groups),
        ("brush_alpha_sma", lot_sma_groups),
        ("brush_mvd", lot_mvd_groups),
        ("brush_retention", lot_ret_groups),
        ("bare_alpha_sma", bare_sma_groups),
        ("bare_mvd", bare_mvd_groups),
    ):
        _, pv = _lot_homogeneity_f_test(grp)
        homog_p_raw[h_name] = pv
        homog_p_display[h_name] = round(pv, 6)
    info["inter_lot_homogeneity_p_values"] = homog_p_display

    # Per-lot CIs for every tested brush lot (requires >= 2 valid units per lot)
    per_lot_col_cis: dict[str, tuple[float, float]] = {}
    per_lot_sma_cis: dict[str, tuple[Optional[float], Optional[float], bool]] = {}
    per_lot_mvd_cis: dict[str, tuple[Optional[float], Optional[float], bool]] = {}
    per_lot_ret_cis: dict[str, tuple[float, float]] = {}
    if brush_lots and missing_brush_lot_units == 0:
        if has_col_complete and all(len(lot_col_groups[bl]) >= 2 for bl in brush_lots):
            for bl in brush_lots:
                per_lot_col_cis[bl] = _one_sample_bonf_ci(lot_col_groups[bl], alpha_f, floor_zero=True)
        if has_ret_complete and all(len(lot_ret_groups[bl]) >= 2 for bl in brush_lots):
            for bl in brush_lots:
                per_lot_ret_cis[bl] = _one_sample_bonf_ci(lot_ret_groups[bl], 0.05, floor_zero=True)
        if has_sma_complete and all(len(lot_sma_groups[bl]) >= 2 for bl in brush_lots):
            for bl in brush_lots:
                mc_sma = [
                    v
                    for c in matched_bare_by_brush_lot.get(bl, [])
                    if (v := _valid_dec_in_range(c.get("alpha_sma_area_pct"), Decimal("0"), Decimal("100"), strict_lo=True)) is not None
                ]
                if len(mc_sma) >= 2:
                    sl, su, _, sb = _approx_welch_fieller_ratio_bonf_ci(lot_sma_groups[bl], mc_sma, alpha_f)
                    per_lot_sma_cis[bl] = (sl, su, sb)
        if has_mvd_complete and all(len(lot_mvd_groups[bl]) >= 2 for bl in brush_lots):
            for bl in brush_lots:
                mc_mvd = [
                    v
                    for c in matched_bare_by_brush_lot.get(bl, [])
                    if (v := _valid_dec_in_range(c.get("perfused_mvd_mm2"), Decimal("0"), Decimal("100000"), strict_lo=True)) is not None
                ]
                if len(mc_mvd) >= 2:
                    ml, mu, _, mb = _approx_welch_fieller_ratio_bonf_ci(lot_mvd_groups[bl], mc_mvd, alpha_f)
                    per_lot_mvd_cis[bl] = (ml, mu, mb)

    decisive_fails: list[str] = []
    straddling: list[str] = []
    passed_eps: list[str] = []
    heterogeneity_holds: list[str] = []

    # 1. Collagen <= 15.0 um (requires pooled + raw unrounded inter-lot homogeneity + per-lot consistency!)
    if has_col_complete and col_l is not None and col_u is not None:
        col_homog = homog_p_raw["brush_collagen"] >= INTER_LOT_HOMOGENEITY_P_MIN
        if not col_homog:
            heterogeneity_holds.append(f"HOLD_{prefix}_BETWEEN_LOT_HETEROGENEITY_COLLAGEN")
            straddling.append("collagen_um")
        elif col_u <= 15.0 and per_lot_col_cis and all(ci[1] <= 15.0 for ci in per_lot_col_cis.values()):
            passed_eps.append("collagen_um")
        elif col_l > 15.0 and per_lot_col_cis and all(ci[0] > 15.0 for ci in per_lot_col_cis.values()):
            decisive_fails.append("collagen_um")
        else:
            straddling.append("collagen_um")
            endpoint_stat_holds.append(f"HOLD_{prefix}_CI_STRADDLING_OR_INCONSISTENT_COLLAGEN")
    else:
        straddling.append("collagen_um")

    # 2. alpha-SMA arithmetic ratio <= 0.50 (requires pooled + raw unrounded homogeneity + per-lot consistency!)
    if has_sma_complete:
        sma_homog = homog_p_raw["brush_alpha_sma"] >= INTER_LOT_HOMOGENEITY_P_MIN and homog_p_raw["bare_alpha_sma"] >= INTER_LOT_HOMOGENEITY_P_MIN
        if not sma_homog:
            heterogeneity_holds.append(f"HOLD_{prefix}_BETWEEN_LOT_HETEROGENEITY_ALPHA_SMA")
            straddling.append("alpha_sma_ratio")
        elif sma_bounded and sma_l is not None and sma_u is not None and brush_lots and len(per_lot_sma_cis) == len(brush_lots):
            if sma_u <= 0.50 and all(ok and (u is not None) and u <= 0.50 for (_, u, ok) in per_lot_sma_cis.values()):
                passed_eps.append("alpha_sma_ratio")
            elif sma_l > 0.50 and all(ok and (l is not None) and l > 0.50 for (l, _, ok) in per_lot_sma_cis.values()):
                decisive_fails.append("alpha_sma_ratio")
            else:
                straddling.append("alpha_sma_ratio")
                endpoint_stat_holds.append(f"HOLD_{prefix}_CI_STRADDLING_OR_INCONSISTENT_ALPHA_SMA")
        else:
            straddling.append("alpha_sma_ratio")
    else:
        straddling.append("alpha_sma_ratio")

    # 3. Perfused MVD arithmetic ratio >= 0.90 (requires pooled + raw unrounded homogeneity + per-lot consistency!)
    if has_mvd_complete:
        mvd_homog = homog_p_raw["brush_mvd"] >= INTER_LOT_HOMOGENEITY_P_MIN and homog_p_raw["bare_mvd"] >= INTER_LOT_HOMOGENEITY_P_MIN
        if not mvd_homog:
            heterogeneity_holds.append(f"HOLD_{prefix}_BETWEEN_LOT_HETEROGENEITY_PERFUSED_MVD")
            straddling.append("perfused_mvd_ratio")
        elif mvd_bounded and mvd_l is not None and mvd_u is not None and brush_lots and len(per_lot_mvd_cis) == len(brush_lots):
            if mvd_l >= 0.90 and all(ok and (l is not None) and l >= 0.90 for (l, _, ok) in per_lot_mvd_cis.values()):
                passed_eps.append("perfused_mvd_ratio")
            elif mvd_u < 0.90 and all(ok and (u is not None) and u < 0.90 for (_, u, ok) in per_lot_mvd_cis.values()):
                decisive_fails.append("perfused_mvd_ratio")
            else:
                straddling.append("perfused_mvd_ratio")
                endpoint_stat_holds.append(f"HOLD_{prefix}_CI_STRADDLING_OR_INCONSISTENT_PERFUSED_MVD")
        else:
            straddling.append("perfused_mvd_ratio")
    else:
        straddling.append("perfused_mvd_ratio")

    # In-vivo durability check (retention >= 85% raw unrounded homogeneous + consistent, 0 delamination)
    bio_durability_fails: list[str] = []
    if has_ret_complete and ret_l95 is not None and ret_u95 is not None:
        ret_homog = homog_p_raw["brush_retention"] >= INTER_LOT_HOMOGENEITY_P_MIN
        if not ret_homog:
            heterogeneity_holds.append(f"HOLD_{prefix}_BETWEEN_LOT_HETEROGENEITY_RETENTION")
        elif ret_u95 < 85.0 and per_lot_ret_cis and all(ci[1] < 85.0 for ci in per_lot_ret_cis.values()):
            bio_durability_fails.append("RECONSTRUCTED_RETENTION_28D_DECISIVE_FAIL_BELOW_85PCT")
        elif ret_l95 < 85.0 or (per_lot_ret_cis and any(ci[0] < 85.0 for ci in per_lot_ret_cis.values())):
            endpoint_stat_holds.append(f"HOLD_{prefix}_RETENTION_28D_STRADDLING_OR_INCONSISTENT")
    if total_delam is not None and total_delam != 0:
        bio_durability_fails.append("RECONSTRUCTED_DELAMINATION_EVENTS_NONZERO")

    endpoint_stat_holds.extend(heterogeneity_holds)
    endpoint_stat_holds_dedup = _dedup_ordered(endpoint_stat_holds)
    info["in_vivo_endpoints_passed"] = sorted(passed_eps)
    info["in_vivo_endpoints_decisive_failed"] = sorted(decisive_fails)
    info["in_vivo_endpoints_straddling"] = sorted(straddling)
    info["in_vivo_durability_failed"] = sorted(bio_durability_fails)

    # Propagate caller/candidate completeness holds into status reconciliation whenever
    # archive or caller truthfully declares INCONCLUSIVE (while keeping archive completeness holds
    # strictly blocking against dishonest PASS/CONFIRMED_FAIL declarations).
    caller_comp_holds = _dedup_ordered(caller_completeness_holds)
    submission_incomplete_for_inconclusive = bool(caller_comp_holds) and (
        arch_declared_status == "INCONCLUSIVE" or expected_declared_status == "INCONCLUSIVE"
    )
    blocking_comp_holds = (
        all_evidence_completeness_holds
        if all_evidence_completeness_holds
        else (caller_comp_holds if submission_incomplete_for_inconclusive else [])
    )

    if (decisive_fails or bio_durability_fails) and not blocking_comp_holds:
        bio_recomp_status = "CONFIRMED_FAIL_NON_INFERIORITY"
        info["separate_endpoint_statistical_holds_diagnostic"] = list(endpoint_stat_holds_dedup)
    elif straddling or blocking_comp_holds or endpoint_stat_holds_dedup:
        holds.extend(endpoint_stat_holds_dedup)
        info["separate_endpoint_statistical_holds_diagnostic"] = []
        bio_recomp_status = "INCONCLUSIVE"
    elif len(passed_eps) == 3:
        info["separate_endpoint_statistical_holds_diagnostic"] = []
        bio_recomp_status = "PASS_NON_INFERIORITY"
    else:
        holds.append(f"HOLD_{prefix}_INCOMPLETE_IN_VIVO_ENDPOINT_SET")
        info["separate_endpoint_statistical_holds_diagnostic"] = []
        bio_recomp_status = "INCONCLUSIVE"
    info["recomputed_fixed_lot_pilot_status"] = bio_recomp_status

    if arch_declared_status is not None and arch_declared_status != bio_recomp_status:
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_ARCHIVE_DECLARED_STATUS_CONTRADICTS_RECOMPUTED_OUTCOME")
    if secondary_statuses and any(s != bio_recomp_status for s in secondary_statuses):
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_ARCHIVE_SECONDARY_STATUS_CONTRADICTS_RECOMPUTED_OUTCOME")
    if expected_declared_status is not None and expected_declared_status != bio_recomp_status:
        fails.append("INTEGRITY_CONTRADICTION_REJECT")
        fails.append(f"BLOCK_{prefix}_CALLER_DECLARED_STATUS_CONTRADICTS_RECOMPUTED_OUTCOME")

    if fails:
        return (None, fails, holds, info)
    return (bio_recomp_status, fails, holds, info)


# ------------------------------------------------------------------
# Main Policy Evaluator (`OFFGRID_GUARD_029`, Permanently Non-Authorizing)
# ------------------------------------------------------------------
def _make_policy_result(
    *,
    outcome: str,
    decision: str,
    screening_pass: bool,
    offline_precheck_passed: bool,
    reasons: list[str],
    metrics: dict[str, Any],
    evidence_mode: str,
) -> dict[str, Any]:
    return {
        "outcome": outcome,
        "decision": decision,
        "pass": False,
        "screening_pass": screening_pass,
        "offline_precheck_only": True,
        "offline_precheck_passed": offline_precheck_passed,
        "qualification_authorized": False,
        "archive_verified": False,
        "fallback_activated": False,
        "clinical_adoption_authorized": False,
        "promotion_authorized": False,
        "release_authorizing": False,
        "live_ledger_authenticated": False,
        "evidence_mode": evidence_mode,
        "partial_screen_scope": PARTIAL_SCREEN_SCOPE_MANIFEST,
        "reasons": reasons,
        "metrics": metrics,
    }


def _dedup_ordered(items: Sequence[str]) -> list[str]:
    return list(dict.fromkeys(items))


def _fail_disposition_for_reasons(
    fail_reasons: Sequence[str], *, default_decision: str, default_mode: str
) -> tuple[str, str]:
    if "HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE" in fail_reasons:
        return ("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE", "HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
    if "INTEGRITY_CONTRADICTION_REJECT" in fail_reasons:
        return ("INTEGRITY_CONTRADICTION_REJECT", "INTEGRITY_CONTRADICTION_REJECTED")
    return (default_decision, default_mode)


def evaluate_iip0072_policy(
    candidate: Mapping[str, Any],
    *,
    evidence_store_dir: Optional[Path] = None,
    virtual_store: Optional[Mapping[str, bytes]] = None,
    openislet_root: Optional[Path] = None,
) -> dict[str, Any]:
    """
    Fail-closed, honestly scoped Stage-0 biophysics & fixed-tested-lots pilot policy evaluator
    for IIP-0072 / DEC-154 / GY-040 (`OFFGRID_GUARD_029`). All authority flags are permanently False.
    """
    if not isinstance(candidate, Mapping):
        return _make_policy_result(
            outcome="FAIL",
            decision="BLOCK_INVALID_INPUT",
            screening_pass=False,
            offline_precheck_passed=False,
            reasons=["NON_MAPPING_PAYLOAD"],
            metrics={},
            evidence_mode="INVALID_INPUT",
        )

    fail_reasons: list[str] = []
    hold_reasons: list[str] = []
    metrics: dict[str, Any] = {}

    required_bools = (
        "design_a_exposed",
        "uses_tmtd_1p5mm_spheres",
        "uses_crosslinked_zwit_hydrogel",
        "uses_structural_zwit_fibers",
        "uses_pirfenidone_gate40",
        "uses_gate41_deucravacitinib",
        "passive_brush_stage0_failed",
        "gate42_co_stacked",
        "uses_open_sink_il18bp_depot",
        "uses_pan_allele_n4_shield",
        "uses_systemic_nk_checkpoint_mab",
        "exterior_grafted_on_standard_struts",
        "zero_crosslinker_verified",
    )
    for k in required_bools:
        if k not in candidate or not isinstance(candidate[k], bool):
            fail_reasons.append(f"MISSING_OR_NONBOOL_{k.upper()}")

    track = candidate.get("track")
    if not isinstance(track, str) or track not in ("Track-1", "Track-2"):
        fail_reasons.append("INVALID_TRACK")
    product_id = candidate.get("product_id")
    if not is_strict_literal_str(product_id):
        fail_reasons.append("MISSING_OR_INVALID_PRODUCT_ID")
    route = candidate.get("route")
    if not isinstance(route, str) or route not in ("R1", "R2", "R3P", "R4"):
        fail_reasons.append("MISSING_OR_INVALID_ROUTE")

    d_h2_frac = to_exact_fraction(candidate.get("design_d_h2"))
    dc2u_d_frac = to_exact_fraction(candidate.get("design_d_dc2u"))
    if d_h2_frac is None or dc2u_d_frac is None:
        fail_reasons.append("NON_FINITE_DESIGN_D_PARAMETER")

    if fail_reasons:
        return _make_policy_result(
            outcome="FAIL",
            decision="BLOCK_INVALID_INPUT",
            screening_pass=False,
            offline_precheck_passed=False,
            reasons=_dedup_ordered(fail_reasons),
            metrics=metrics,
            evidence_mode="INVALID_INPUT",
        )

    pid_str = str(product_id)
    route_str = str(route)
    cand_lot_id = candidate.get("lot_id")
    cand_site_id = candidate.get("site_id")
    cand_bank_id = candidate.get("bank_id")
    if cand_lot_id is not None and not is_strict_literal_str(cand_lot_id):
        fail_reasons.append("INVALID_CANDIDATE_LOT_ID")
    if cand_site_id is not None and not is_strict_literal_str(cand_site_id):
        fail_reasons.append("INVALID_CANDIDATE_SITE_ID")
    if cand_bank_id is not None and not is_strict_literal_str(cand_bank_id):
        fail_reasons.append("INVALID_CANDIDATE_BANK_ID")

    _scan_global_hard_oxygen_and_crosslinker(candidate, fail_reasons=fail_reasons)

    # Hard structural & GY-040 dead-end blocks
    if candidate["design_a_exposed"] or pid_str == "ISLET1_DESIGN_A_V080_REF":
        fail_reasons.append("BLOCK_DESIGN_A_FIREWALL_BREACH")
    if candidate["uses_tmtd_1p5mm_spheres"]:
        fail_reasons.append("BLOCK_GY040_TMTD_1P5MM_KROGH_VOLUME_CATCH22")
    if candidate["uses_crosslinked_zwit_hydrogel"] or not candidate["zero_crosslinker_verified"]:
        fail_reasons.append("BLOCK_UIRF_US11814526B2_CROSSLINKED_ZWIT_HYDROGEL")
    if candidate["uses_structural_zwit_fibers"] or not candidate["exterior_grafted_on_standard_struts"]:
        fail_reasons.append("BLOCK_CORNELL_US12559867_STRUCTURAL_ZWIT_FIBER")
    if candidate["uses_pirfenidone_gate40"]:
        fail_reasons.append("BLOCK_RETIRED_PIRFENIDONE_GATE40")
    if candidate["uses_open_sink_il18bp_depot"]:
        fail_reasons.append("BLOCK_GY040_IL18BP_SYSTEMIC_BLEED")
    if candidate["uses_pan_allele_n4_shield"]:
        fail_reasons.append("BLOCK_GY040_GY035_PAN_ALLELE_N4_SHIELD_SELECTIVITY")
    if candidate["uses_systemic_nk_checkpoint_mab"]:
        fail_reasons.append("BLOCK_GY040_SYSTEMIC_NK_CHECKPOINT_MAB")
    if candidate["gate42_co_stacked"]:
        fail_reasons.append("BLOCK_GATE42_UNCOATED_ONLY_ROUTE_VIOLATION")
    if d_h2_frac > FRAC_DESIGN_D_H2_MAX or d_h2_frac <= FRAC_ZERO:  # type: ignore[operator]
        fail_reasons.append("BLOCK_DESIGN_D_H2_EXCEEDS_0P93_NATIVE_CAP")
    if dc2u_d_frac != FRAC_ZERO:
        fail_reasons.append("BLOCK_SYNTHETIC_DC2U_D_NONZERO")

    pair = (pid_str, route_str)
    using_gate41 = candidate["uses_gate41_deucravacitinib"]

    # ------------------------------------------------------------------
    # Branch A: Track-1 Cold-Storage GATE-41 Fallback Routing & Live Pin Check
    # ------------------------------------------------------------------
    if using_gate41:
        if track != "Track-1":
            fail_reasons.append("BLOCK_TRACK2_BMS_DEUCRAVACITINIB_LEAKAGE")
        if pair not in ELIGIBLE_TRACK1_COATED_PAIRS:
            fail_reasons.append("BLOCK_GATE41_INELIGIBLE_PRODUCT_OR_ROUTE")
        if not candidate["passive_brush_stage0_failed"]:
            fail_reasons.append("BLOCK_GATE41_PREMATURE_ACTIVATION_BEFORE_BRUSH_STAGE0_FAIL")
        if cand_lot_id is None:
            hold_reasons.append("HOLD_GATE41_MISSING_CANDIDATE_LOT_ID")
        if cand_bank_id is None:
            hold_reasons.append("HOLD_GATE41_MISSING_CANDIDATE_BANK_ID")

        g41_chain = candidate.get("gate41_delegated_receipts")
        if (
            not isinstance(g41_chain, (list, tuple))
            or not all(isinstance(x, str) for x in g41_chain)
            or tuple(g41_chain) != CANONICAL_GATE41_9_RECEIPT_CHAIN
        ):
            fail_reasons.append("BLOCK_GATE41_INVALID_OR_UNORDERED_9_RECEIPT_CHAIN")

        linked_banks: list[str] = []
        if is_strict_literal_str(cand_bank_id):
            linked_banks.append(str(cand_bank_id))

        # 1. Separately bound fallback_article record (independent fail-first check on EVERY present field!)
        fb_art = candidate.get("fallback_article")
        fb_lot_id: Optional[str] = None
        fb_site_id: Optional[str] = None
        fb_metrics: dict[str, Any] = {}
        if fb_art is None:
            hold_reasons.append("HOLD_GATE41_MISSING_FALLBACK_ARTICLE_RECORD")
        elif not isinstance(fb_art, Mapping):
            fail_reasons.append("BLOCK_GATE41_MALFORMED_FALLBACK_ARTICLE")
        else:
            fb_prod, fb_route, fb_lot, fb_site, fb_bank = (
                fb_art.get("product_id"),
                fb_art.get("route"),
                fb_art.get("lot_id"),
                fb_art.get("site_id"),
                fb_art.get("bank_id"),
            )
            if fb_prod is None:
                hold_reasons.append("HOLD_FALLBACK_MISSING_PRODUCT_ID")
            elif not is_strict_literal_str(fb_prod) or fb_prod != pid_str:
                fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_FALLBACK_ARTICLE_PRODUCT_MISMATCH"])
            if fb_route is None:
                hold_reasons.append("HOLD_FALLBACK_MISSING_ROUTE")
            elif not is_strict_literal_str(fb_route) or fb_route != route_str:
                fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_FALLBACK_ARTICLE_ROUTE_MISMATCH"])
            if fb_lot is None:
                hold_reasons.append("HOLD_FALLBACK_MISSING_LOT_ID")
            elif not is_strict_literal_str(fb_lot):
                fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_FALLBACK_ARTICLE_INVALID_LOT_ID"])
            else:
                fb_lot_id = str(fb_lot)
                if cand_lot_id is not None and fb_lot_id != cand_lot_id:
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_FALLBACK_ARTICLE_LOT_MISMATCH"])
            if fb_site is None:
                hold_reasons.append("HOLD_FALLBACK_MISSING_SITE_ID")
            elif not is_strict_literal_str(fb_site):
                fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_FALLBACK_ARTICLE_INVALID_SITE_ID"])
            else:
                fb_site_id = str(fb_site)
                if cand_site_id is not None and fb_site_id != cand_site_id:
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_FALLBACK_ARTICLE_SITE_MISMATCH"])
            if fb_bank is None:
                hold_reasons.append("HOLD_FALLBACK_MISSING_BANK_ID")
            elif not is_strict_literal_str(fb_bank):
                fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_FALLBACK_ARTICLE_INVALID_BANK_ID"])
            else:
                linked_banks.append(str(fb_bank))

            fb_trace_min = _scan_article_physical_contradictions(
                [candidate, fb_art],
                fail_reasons=fail_reasons,
                scope_prefix="FALLBACK",
                skip_top_keys=frozenset({"failed_primary_comparator_article", "brush_ni_adjudication", "lot_lineage_bridge"}),
            )
            _evaluate_article_physical_and_oxygen(
                fb_art,
                is_fallback=True,
                require_measured_coated_po2=True,
                fail_reasons=fail_reasons,
                hold_reasons=hold_reasons,
                metrics=fb_metrics,
                prefix="FALLBACK",
                mark_spec_failures_hard_block=True,
                trace_min_override=fb_trace_min,
            )
            metrics["fallback_article_physical"] = fb_metrics

        # 2. Separately bound failed_primary_comparator_article record (independent fail-first check on EVERY present field!)
        comp_art = candidate.get("failed_primary_comparator_article")
        comp_lot_id: Optional[str] = None
        comp_site_id: Optional[str] = None
        comp_expected_conds: Optional[dict[str, Any]] = None
        comp_metrics: dict[str, Any] = {}
        if comp_art is None:
            hold_reasons.append("HOLD_GATE41_MISSING_FAILED_PRIMARY_COMPARATOR_ARTICLE")
        elif not isinstance(comp_art, Mapping):
            fail_reasons.append("BLOCK_GATE41_MALFORMED_FAILED_PRIMARY_COMPARATOR_ARTICLE")
        else:
            c_prod, c_route, c_lot, c_site, c_bank = (
                comp_art.get("product_id"),
                comp_art.get("route"),
                comp_art.get("lot_id"),
                comp_art.get("site_id"),
                comp_art.get("bank_id"),
            )
            if c_prod is None:
                hold_reasons.append("HOLD_COMPARATOR_MISSING_PRODUCT_ID")
            elif not is_strict_literal_str(c_prod) or c_prod != pid_str:
                fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_COMPARATOR_ARTICLE_PRODUCT_MISMATCH"])
            if c_route is None:
                hold_reasons.append("HOLD_COMPARATOR_MISSING_ROUTE")
            elif not is_strict_literal_str(c_route) or c_route != route_str:
                fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_COMPARATOR_ARTICLE_ROUTE_MISMATCH"])
            if c_lot is None:
                hold_reasons.append("HOLD_COMPARATOR_MISSING_LOT_ID")
            elif not is_strict_literal_str(c_lot):
                fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_COMPARATOR_ARTICLE_INVALID_LOT_ID"])
            else:
                comp_lot_id = str(c_lot)
            if c_site is None:
                hold_reasons.append("HOLD_COMPARATOR_MISSING_SITE_ID")
            elif not is_strict_literal_str(c_site):
                fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_COMPARATOR_ARTICLE_INVALID_SITE_ID"])
            else:
                comp_site_id = str(c_site)
            if c_bank is None:
                hold_reasons.append("HOLD_COMPARATOR_MISSING_BANK_ID")
            elif not is_strict_literal_str(c_bank):
                fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_COMPARATOR_ARTICLE_INVALID_BANK_ID"])
            else:
                linked_banks.append(str(c_bank))

            comp_trace_min = _scan_article_physical_contradictions([comp_art], fail_reasons=fail_reasons, scope_prefix="COMPARATOR")
            comp_expected_conds = _evaluate_article_physical_and_oxygen(
                comp_art,
                is_fallback=False,
                require_measured_coated_po2=True,
                fail_reasons=fail_reasons,
                hold_reasons=hold_reasons,
                metrics=comp_metrics,
                prefix="COMPARATOR",
                mark_spec_failures_hard_block=True,
                trace_min_override=comp_trace_min,
            )
            metrics["failed_primary_comparator_physical"] = comp_metrics

        # Enforce consistent bank_id across candidate, fallback_article, and comparator_article BEFORE linking
        if len(set(linked_banks)) > 1:
            fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_BANK_ID_CONFLICT_ACROSS_LINKED_ARTICLES"])
        expected_bank = linked_banks[0] if len(set(linked_banks)) == 1 else None

        # 3. Fixed-tested-lots passive-brush CONFIRMED_FAIL_NON_INFERIORITY archive
        ni_adj = candidate.get("brush_ni_adjudication")
        resolved_brush_art: Optional[dict[str, Any]] = None
        resolved_brush_lot_banks: set[str] = set()
        triggering_brush_lot_id: Optional[str] = None
        triggering_ni_sha: Optional[str] = None
        if ni_adj is None:
            hold_reasons.append("HOLD_GATE41_MISSING_BRUSH_FAILURE_EVIDENCE")
        elif not isinstance(ni_adj, Mapping):
            fail_reasons.append("BLOCK_GATE41_MALFORMED_BRUSH_NI_ADJUDICATION")
        else:
            _scan_nested_adverse_evidence(ni_adj, claimed_pass=False, fail_reasons=fail_reasons, prefix="GATE41_BRUSH_NI")
            ni_status = ni_adj.get("status")
            ni_prod, ni_route, ni_lot, ni_site, ni_bank = (
                ni_adj.get("product_id"),
                ni_adj.get("route"),
                ni_adj.get("lot_id"),
                ni_adj.get("site_id"),
                ni_adj.get("bank_id"),
            )
            if not isinstance(ni_status, str):
                fail_reasons.append("BLOCK_GATE41_INVALID_BRUSH_NI_STATUS")
            elif ni_status == "PASS_NON_INFERIORITY":
                fail_reasons.append("BLOCK_GATE41_BRUSH_PASSED_NON_INFERIORITY")
            elif ni_status in ("INCONCLUSIVE", "INCOMPLETE", "PENDING", "CONFIRMED_FAIL_NON_INFERIORITY"):
                is_ni_inconclusive = ni_status in ("INCONCLUSIVE", "INCOMPLETE", "PENDING")
                if is_ni_inconclusive:
                    hold_reasons.append("HOLD_GATE41_BRUSH_NI_INCONCLUSIVE_OR_INCOMPLETE")

                # Independent fail-first identity validation on EVERY present field of brush_ni_adjudication!
                if ni_prod is None:
                    hold_reasons.append("HOLD_GATE41_UNBOUND_BRUSH_NI_PRODUCT_ID")
                elif not is_strict_literal_str(ni_prod) or ni_prod != pid_str:
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_BRUSH_NI_PRODUCT_MISMATCH"])
                if ni_route is None:
                    hold_reasons.append("HOLD_GATE41_UNBOUND_BRUSH_NI_ROUTE")
                elif not is_strict_literal_str(ni_route) or ni_route != route_str:
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_BRUSH_NI_ROUTE_MISMATCH"])
                if ni_lot is None:
                    hold_reasons.append("HOLD_GATE41_UNBOUND_BRUSH_NI_LOT_ID")
                elif not is_strict_literal_str(ni_lot):
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_BRUSH_NI_INVALID_LOT_ID"])
                else:
                    triggering_brush_lot_id = str(ni_lot)
                    if comp_lot_id is not None and triggering_brush_lot_id != comp_lot_id:
                        fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_COMPARATOR_VS_NI_LOT_MISMATCH"])
                if ni_site is None:
                    hold_reasons.append("HOLD_GATE41_UNBOUND_BRUSH_NI_SITE_ID")
                elif not is_strict_literal_str(ni_site):
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_BRUSH_NI_INVALID_SITE_ID"])
                elif comp_site_id is not None and str(ni_site) != comp_site_id:
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_COMPARATOR_VS_NI_SITE_MISMATCH"])
                eff_ni_bank = expected_bank
                if ni_bank is not None:
                    if not is_strict_literal_str(ni_bank):
                        fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_BRUSH_NI_INVALID_BANK_ID"])
                    elif expected_bank is not None and ni_bank != expected_bank:
                        fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_BANK_ID_CONFLICT_ACROSS_LINKED_ARTICLES"])
                    elif eff_ni_bank is None:
                        eff_ni_bank = str(ni_bank)
                ni_comp = ni_adj.get("comparator")
                if ni_comp is None:
                    if not is_ni_inconclusive:
                        hold_reasons.append("HOLD_GATE41_MISSING_CONCURRENT_BARE_EPTFE_COMPARATOR")
                elif ni_comp != "BARE_EPTFE_CONCURRENT":
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_INVALID_CONCURRENT_COMPARATOR"])

                n_u, n_l = ni_adj.get("independent_units_n"), ni_adj.get("independent_lots_n")
                if isinstance(n_u, int) and not isinstance(n_u, bool) and isinstance(n_l, int) and not isinstance(n_l, bool) and n_l > n_u:
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_BRUSH_NI_IMPOSSIBLE_LOTS_GT_UNITS"])
                if not is_ni_inconclusive:
                    if isinstance(n_u, bool) or not isinstance(n_u, int) or n_u < 8:
                        hold_reasons.append("HOLD_GATE41_UNDERPOWERED_BRUSH_NI_UNITS_LT_8")
                    if isinstance(n_l, bool) or not isinstance(n_l, int) or n_l < 2:
                        hold_reasons.append("HOLD_GATE41_UNDERPOWERED_BRUSH_NI_LOTS_LT_2")

                eff_ni_lot: Optional[str] = triggering_brush_lot_id or comp_lot_id
                eff_ni_site: Optional[str] = (str(ni_site) if is_strict_literal_str(ni_site) else None) or comp_site_id
                raw_ni_sha = ni_adj.get("evidence_artifact_sha256")
                triggering_ni_sha = str(raw_ni_sha) if is_authentic_sha256(raw_ni_sha) else None

                should_resolve_ni = (not is_ni_inconclusive) or (
                    raw_ni_sha is not None and (virtual_store is not None or evidence_store_dir is not None)
                )
                if should_resolve_ni:
                    art_obj, art_hold, art_fail = _resolve_trusted_evidence_json(
                        evidence_store_dir,
                        raw_ni_sha,
                        virtual_store=virtual_store,
                        artifact_filename=ni_adj.get("artifact_filename"),
                        prefix="GATE41_BRUSH_NI",
                    )
                    if art_fail is not None:
                        fail_reasons.append(art_fail)
                    elif art_hold is not None:
                        hold_reasons.append(art_hold)
                    elif art_obj is not None:
                        resolved_brush_art = art_obj
                        fb_caller_comp_holds: list[str] = []
                        if is_ni_inconclusive:
                            fb_caller_comp_holds = [
                                h for h in hold_reasons if h != "HOLD_GATE41_BRUSH_NI_INCONCLUSIVE_OR_INCOMPLETE"
                            ]
                            if candidate.get("lot_lineage_bridge") is None:
                                fb_caller_comp_holds.append("HOLD_GATE41_MISSING_LOT_LINEAGE_BRIDGE")
                        recomp_status, r_fails, r_holds, r_info = _recompute_fixed_lot_pilot_archive(
                            art_obj,
                            expected_product_id=pid_str,
                            expected_route=route_str,
                            expected_lot_id=eff_ni_lot,
                            expected_site_id=eff_ni_site,
                            expected_bank_id=eff_ni_bank,
                            expected_article_conditions=comp_expected_conds,
                            expected_declared_status="INCONCLUSIVE" if is_ni_inconclusive else "CONFIRMED_FAIL_NON_INFERIORITY",
                            expected_caller_units_n=n_u,
                            expected_caller_lots_n=n_l,
                            caller_co_primary_endpoints=ni_adj.get("co_primary_endpoints"),
                            claimed_pass=False,
                            prefix="GATE41_BRUSH_NI",
                            caller_completeness_holds=fb_caller_comp_holds,
                        )
                        metrics["brush_ni_recomputed"] = r_info
                        resolved_brush_lot_banks = set(r_info.get("observed_lot_condition_bank_ids", []))
                        if r_info.get("separate_endpoint_statistical_holds_diagnostic"):
                            metrics["separate_endpoint_statistical_holds_diagnostic"] = list(
                                r_info["separate_endpoint_statistical_holds_diagnostic"]
                            )
                        fail_reasons.extend(r_fails)
                        hold_reasons.extend(r_holds)
                        if not is_ni_inconclusive:
                            if recomp_status == "PASS_NON_INFERIORITY":
                                fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_RECOMPUTED_BRUSH_NI_PASSED"])
                            elif recomp_status == "INCONCLUSIVE":
                                hold_reasons.append("HOLD_GATE41_RECOMPUTED_BRUSH_NI_INCONCLUSIVE")
                            elif recomp_status != "CONFIRMED_FAIL_NON_INFERIORITY" and not r_fails and not r_holds:
                                fail_reasons.append("BLOCK_GATE41_RECOMPUTED_BRUSH_NI_UNCONFIRMED")
                        elif recomp_status == "INCONCLUSIVE":
                            hold_reasons.append("HOLD_GATE41_RECOMPUTED_BRUSH_NI_INCONCLUSIVE")
            else:
                fail_reasons.append("BLOCK_GATE41_INVALID_BRUSH_NI_STATUS")

        # 4. Validated lot_lineage_bridge with independent fail-first checks & absent-vs-conflict bank_id parity
        bridge_ref = candidate.get("lot_lineage_bridge")
        bridge_bank_id: Optional[str] = None
        bridge_fallback_lot: Optional[str] = None
        if bridge_ref is None:
            hold_reasons.append("HOLD_GATE41_MISSING_LOT_LINEAGE_BRIDGE")
        elif not isinstance(bridge_ref, Mapping):
            fail_reasons.append("BLOCK_GATE41_MALFORMED_LOT_LINEAGE_BRIDGE")
        else:
            b_obj, b_hold, b_fail = _resolve_trusted_evidence_json(
                evidence_store_dir,
                bridge_ref.get("bridge_artifact_sha256"),
                virtual_store=virtual_store,
                artifact_filename=bridge_ref.get("artifact_filename"),
                prefix="GATE41_BRIDGE",
            )
            if b_fail is not None:
                fail_reasons.append(b_fail)
            elif b_hold is not None:
                hold_reasons.append(b_hold)
            elif b_obj is not None:
                _scan_global_hard_oxygen_and_crosslinker(b_obj, fail_reasons=fail_reasons, prefix="GATE41_BRIDGE")
                b_prod, b_route, b_bank, b_trig_lot, b_fb_lot, b_ni_sha = (
                    b_obj.get("product_id"),
                    b_obj.get("route"),
                    b_obj.get("bank_id"),
                    b_obj.get("triggering_brush_lot_id"),
                    b_obj.get("fallback_article_lot_id"),
                    b_obj.get("triggering_brush_ni_artifact_sha256"),
                )
                if b_prod is None:
                    hold_reasons.append("HOLD_GATE41_BRIDGE_MISSING_PRODUCT_ID")
                elif not is_strict_literal_str(b_prod) or b_prod != pid_str:
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_BRIDGE_PRODUCT_OR_ROUTE_MISMATCH"])

                if b_route is None:
                    hold_reasons.append("HOLD_GATE41_BRIDGE_MISSING_ROUTE")
                elif not is_strict_literal_str(b_route) or b_route != route_str:
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_BRIDGE_PRODUCT_OR_ROUTE_MISMATCH"])

                if b_trig_lot is None:
                    hold_reasons.append("HOLD_GATE41_BRIDGE_MISSING_TRIGGERING_BRUSH_LOT_ID")
                elif not is_strict_literal_str(b_trig_lot):
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_BRIDGE_INVALID_TRIGGER_LOT_ID"])
                else:
                    if triggering_brush_lot_id is not None and b_trig_lot != triggering_brush_lot_id:
                        fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_BRIDGE_TRIGGER_LOT_MISMATCH"])
                    if comp_lot_id is not None and b_trig_lot != comp_lot_id:
                        fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_BRIDGE_COMPARATOR_LOT_MISMATCH"])

                if b_fb_lot is None:
                    hold_reasons.append("HOLD_GATE41_BRIDGE_MISSING_FALLBACK_ARTICLE_LOT_ID")
                elif not is_strict_literal_str(b_fb_lot):
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_BRIDGE_INVALID_FALLBACK_LOT_ID"])
                else:
                    bridge_fallback_lot = str(b_fb_lot)
                    if cand_lot_id is not None and bridge_fallback_lot != cand_lot_id:
                        fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_BRIDGE_FALLBACK_LOT_MISMATCH"])
                    if fb_lot_id is not None and bridge_fallback_lot != fb_lot_id:
                        fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_BRIDGE_FALLBACK_ARTICLE_LOT_MISMATCH"])

                if is_strict_literal_str(b_trig_lot) and is_strict_literal_str(b_fb_lot) and b_trig_lot == b_fb_lot:
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_BRIDGE_IDENTICAL_COMPARATOR_AND_FALLBACK_LOT"])

                if b_ni_sha is None:
                    hold_reasons.append("HOLD_GATE41_BRIDGE_MISSING_NI_ARTIFACT_SHA")
                elif not is_authentic_sha256(b_ni_sha) or (triggering_ni_sha is not None and b_ni_sha != triggering_ni_sha):
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_BRIDGE_NI_ARTIFACT_SHA_MISMATCH"])

                if b_bank is None:
                    hold_reasons.append("HOLD_GATE41_BRIDGE_MISSING_BANK_ID")
                elif not is_strict_literal_str(b_bank):
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_BRIDGE_INVALID_BANK_ID"])
                else:
                    bridge_bank_id = str(b_bank)
                    if expected_bank is not None and bridge_bank_id != expected_bank:
                        fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_BANK_ID_CONFLICT_ACROSS_LINKED_ARTICLES"])
                    if resolved_brush_art is not None:
                        r_bank = resolved_brush_art.get("bank_id")
                        if r_bank is None:
                            hold_reasons.append("HOLD_GATE41_BRUSH_NI_ARCHIVE_MISSING_BANK_ID")
                        elif not is_strict_literal_str(r_bank):
                            fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_BRUSH_NI_INVALID_ARCHIVE_BANK_ID"])
                        elif r_bank != bridge_bank_id:
                            fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_BRIDGE_BANK_ID_MISMATCH_WITH_BRUSH_ARCHIVE"])
                    if resolved_brush_lot_banks and any(lb != bridge_bank_id for lb in resolved_brush_lot_banks):
                        fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_BANK_ID_CONFLICT_ACROSS_LINKED_ARTICLES", "BLOCK_GATE41_BRIDGE_BANK_ID_MISMATCH_WITH_BRUSH_LOT_CONDITIONS"])

                for bk in ("product_id", "route", "bank_id", "triggering_brush_lot_id", "fallback_article_lot_id"):
                    if bk in bridge_ref:
                        rv = bridge_ref[bk]
                        bv = b_obj.get(bk)
                        if rv is not None and not is_strict_literal_str(rv):
                            fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", f"BLOCK_GATE41_BRIDGE_INLINE_{bk.upper()}_CONFLICT"])
                        elif rv is not None and bv is not None and rv != bv:
                            fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", f"BLOCK_GATE41_BRIDGE_INLINE_{bk.upper()}_CONFLICT"])
                        elif rv is not None and bv is None:
                            if (
                                (bk == "product_id" and rv != pid_str)
                                or (bk == "route" and rv != route_str)
                                or (bk == "bank_id" and expected_bank is not None and rv != expected_bank)
                                or (bk == "triggering_brush_lot_id" and comp_lot_id is not None and rv != comp_lot_id)
                                or (bk == "fallback_article_lot_id" and cand_lot_id is not None and rv != cand_lot_id)
                            ):
                                fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", f"BLOCK_GATE41_BRIDGE_INLINE_{bk.upper()}_CONFLICT"])

                if bridge_bank_id is not None and is_strict_literal_str(b_trig_lot) and bridge_fallback_lot is not None:
                    metrics["lot_lineage_bridge_verified"] = {
                        "bank_id": bridge_bank_id,
                        "triggering_brush_lot_id": str(b_trig_lot),
                        "fallback_article_lot_id": bridge_fallback_lot,
                    }

        # 5. Pre-HOLD resolution & hard oxygen/crosslinker enforcement on any supplied GATE-41 archive
        #    that can be bound to the relevant fallback article (Precedence 1 ALWAYS precedes missing-lineage HOLD;
        #    omitted bank_id on an otherwise bound archive records completeness HOLD WITHOUT false conflict and
        #    STILL evaluates hard oxygen floors B-0b < 40 / B-3 < 15!)
        g41_archive_sha = candidate.get("gate41_archive_artifact_sha256")
        g41_rec: Optional[dict[str, Any]] = None
        if g41_archive_sha is not None:
            g41_rec, g41_hold, g41_fail = _resolve_trusted_evidence_json(
                evidence_store_dir,
                g41_archive_sha,
                virtual_store=virtual_store,
                artifact_filename=candidate.get("gate41_archive_filename"),
                prefix="GATE41_ARCHIVE",
            )
            if g41_fail is not None:
                fail_reasons.append(g41_fail)
            elif g41_hold is not None or g41_rec is None:
                hold_reasons.append(g41_hold or "HOLD_GATE41_ARCHIVE_UNRESOLVED")
            else:
                g41_prod = g41_rec.get("product_id")
                g41_route = g41_rec.get("route_id")
                g41_route_alt = g41_rec.get("route")
                g41_lot = g41_rec.get("lot_id")
                g41_bank = g41_rec.get("bank_id")
                g41_site = g41_rec.get("site_id")
                target_fb_lot = bridge_fallback_lot or fb_lot_id or cand_lot_id
                target_fb_bank = bridge_bank_id or expected_bank

                if g41_rec.get("phase") is None:
                    hold_reasons.append("HOLD_GATE41_ARCHIVE_MISSING_PHASE")
                elif g41_rec.get("phase") != "EXACT_PRODUCT":
                    fail_reasons.append("BLOCK_GATE41_ARCHIVE_PHASE_NOT_EXACT_PRODUCT")

                has_g41_link_conflict = False
                if g41_prod is None:
                    hold_reasons.append("HOLD_GATE41_ARCHIVE_UNLINKED_PRODUCT_ID")
                elif not is_strict_literal_str(g41_prod) or g41_prod != pid_str:
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_ARCHIVE_PRODUCT_MISMATCH"])
                    has_g41_link_conflict = True

                if g41_route is None:
                    hold_reasons.append("HOLD_GATE41_ARCHIVE_UNLINKED_ROUTE_ID")
                elif not is_strict_literal_str(g41_route) or g41_route != route_str:
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_ARCHIVE_ROUTE_MISMATCH"])
                    has_g41_link_conflict = True
                if g41_route_alt is not None and (not is_strict_literal_str(g41_route_alt) or g41_route_alt != route_str):
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_ARCHIVE_ROUTE_MISMATCH"])
                    has_g41_link_conflict = True

                if g41_lot is None:
                    hold_reasons.append("HOLD_GATE41_ARCHIVE_UNLINKED_LOT_ID")
                elif not is_strict_literal_str(g41_lot):
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_ARCHIVE_INVALID_LOT_ID"])
                    has_g41_link_conflict = True
                else:
                    if target_fb_lot is None:
                        hold_reasons.append("HOLD_GATE41_ARCHIVE_UNLINKED_LOT_ID")
                    if (
                        (target_fb_lot is not None and g41_lot != target_fb_lot)
                        or (cand_lot_id is not None and g41_lot != cand_lot_id)
                        or (fb_lot_id is not None and g41_lot != fb_lot_id)
                        or (bridge_fallback_lot is not None and g41_lot != bridge_fallback_lot)
                    ):
                        fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_ARCHIVE_LOT_MISMATCH_WITH_BRIDGE"])
                        has_g41_link_conflict = True

                if g41_site is not None:
                    target_fb_site = fb_site_id or (str(cand_site_id) if is_strict_literal_str(cand_site_id) else None)
                    if not is_strict_literal_str(g41_site) or (target_fb_site is not None and g41_site != target_fb_site):
                        fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_ARCHIVE_SITE_MISMATCH"])
                        has_g41_link_conflict = True

                # Strictly distinguish absent (None -> completeness HOLD, does NOT suppress bound hard O2!)
                # from present conflicting bank_id (INTEGRITY_CONTRADICTION_REJECT FAIL)!
                if g41_bank is None:
                    hold_reasons.append("HOLD_GATE41_ARCHIVE_MISSING_BANK_ID")
                elif not is_strict_literal_str(g41_bank):
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_ARCHIVE_INVALID_BANK_ID"])
                    has_g41_link_conflict = True
                elif (
                    (target_fb_bank is not None and g41_bank != target_fb_bank)
                    or (expected_bank is not None and g41_bank != expected_bank)
                    or (bridge_bank_id is not None and g41_bank != bridge_bank_id)
                ):
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_ARCHIVE_BANK_ID_MISMATCH_WITH_BRIDGE"])
                    has_g41_link_conflict = True

                g41_bound_to_article = (
                    not has_g41_link_conflict
                    and g41_prod == pid_str
                    and g41_route == route_str
                    and is_strict_literal_str(g41_lot)
                    and target_fb_lot is not None
                    and g41_lot == target_fb_lot
                )
                if g41_bound_to_article:
                    _scan_global_hard_oxygen_and_crosslinker(g41_rec, fail_reasons=fail_reasons, prefix="GATE41_ARCHIVE", allow_b0b_floor=True)
                    _scan_nested_adverse_evidence(g41_rec, claimed_pass=False, fail_reasons=fail_reasons, prefix="GATE41_ARCHIVE", allow_b0b_floor=True)
                    fb_phys_objs: list[Mapping[str, Any]] = [candidate, g41_rec]
                    if isinstance(fb_art, Mapping):
                        fb_phys_objs.insert(1, fb_art)
                    _scan_article_physical_contradictions(
                        fb_phys_objs,
                        fail_reasons=fail_reasons,
                        scope_prefix="FALLBACK",
                        skip_top_keys=frozenset({"failed_primary_comparator_article", "brush_ni_adjudication", "lot_lineage_bridge"}),
                        allow_b0b_floor=True,
                    )

                # Walk nested owner receipts across arbitrary dict & nested-list container shapes:
                # (1) Always reject any present conflicting nested receipt identity field!
                # (2) When top-level archive header omitted a duplicate field (e.g. route_id or product_id),
                #     any nested receipt containing its COMPLETE matching canonical tuple
                #     (product_id, route_id/route, lot_id, bank_id) bound to the fallback article & bridge
                #     MUST still evaluate hard oxygen minima (B-0b < 40, B-3 < 15) preserving stage semantics
                #     BEFORE returning HOLD!
                def _walk_g41_nested_receipts(
                    node: Any,
                    *,
                    is_root: bool = False,
                    in_b0b: bool = False,
                    already_scanned: bool = False,
                    depth: int = 0,
                ) -> None:
                    if depth > 64:
                        fail_reasons.append("HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE")
                        fail_reasons.append("BLOCK_GATE41_ARCHIVE_EXCESSIVE_NESTING_DEPTH")
                        return
                    if isinstance(node, list):
                        for item in node:
                            if isinstance(item, (Mapping, list)):
                                _walk_g41_nested_receipts(
                                    item, is_root=False, in_b0b=in_b0b, already_scanned=already_scanned, depth=depth + 1
                                )
                        return
                    if not isinstance(node, Mapping):
                        return
                    node_b0b = _resolve_node_stage_b0b(node, inherited_b0b=in_b0b, allow_b0b_floor=True)
                    child_scanned = already_scanned
                    if not is_root:
                        sub_prod = node.get("product_id")
                        sub_r_id = node.get("route_id")
                        sub_r_alt = node.get("route")
                        sub_lot = node.get("lot_id")
                        sub_bank = node.get("bank_id")
                        sub_conflict = False
                        if sub_prod is not None and (not is_strict_literal_str(sub_prod) or sub_prod != pid_str):
                            fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_ARCHIVE_NESTED_RECEIPT_PRODUCT_MISMATCH"])
                            sub_conflict = True
                        if sub_r_id is not None and (not is_strict_literal_str(sub_r_id) or sub_r_id != route_str):
                            fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_ARCHIVE_NESTED_RECEIPT_ROUTE_MISMATCH"])
                            sub_conflict = True
                        if sub_r_alt is not None and (not is_strict_literal_str(sub_r_alt) or sub_r_alt != route_str):
                            fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_ARCHIVE_NESTED_RECEIPT_ROUTE_MISMATCH"])
                            sub_conflict = True
                        if sub_lot is not None:
                            if not is_strict_literal_str(sub_lot) or (target_fb_lot is not None and sub_lot != target_fb_lot):
                                fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_ARCHIVE_NESTED_RECEIPT_LOT_MISMATCH"])
                                sub_conflict = True
                        if sub_bank is not None:
                            if not is_strict_literal_str(sub_bank) or (target_fb_bank is not None and sub_bank != target_fb_bank):
                                fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_GATE41_ARCHIVE_NESTED_RECEIPT_BANK_ID_MISMATCH"])
                                sub_conflict = True
                        sub_route = sub_r_id if sub_r_id is not None else sub_r_alt
                        sub_canon_bound = (
                            not already_scanned
                            and not has_g41_link_conflict
                            and not sub_conflict
                            and sub_prod == pid_str
                            and sub_route == route_str
                            and target_fb_lot is not None
                            and is_strict_literal_str(sub_lot)
                            and sub_lot == target_fb_lot
                            and target_fb_bank is not None
                            and is_strict_literal_str(sub_bank)
                            and sub_bank == target_fb_bank
                        )
                        if sub_canon_bound:
                            child_scanned = True
                            _scan_global_hard_oxygen_and_crosslinker(
                                node, fail_reasons=fail_reasons, prefix="GATE41_ARCHIVE", allow_b0b_floor=True, inside_b0b=node_b0b
                            )
                            _scan_nested_adverse_evidence(
                                node, claimed_pass=False, fail_reasons=fail_reasons, prefix="GATE41_ARCHIVE", allow_b0b_floor=True, inside_b0b=node_b0b
                            )
                            wrapped_node: Mapping[str, Any] = {"b0b_evidence": node} if node_b0b else node
                            sub_phys_objs: list[Mapping[str, Any]] = [candidate, wrapped_node]
                            if isinstance(fb_art, Mapping):
                                sub_phys_objs.insert(1, fb_art)
                            _scan_article_physical_contradictions(
                                sub_phys_objs,
                                fail_reasons=fail_reasons,
                                scope_prefix="FALLBACK",
                                skip_top_keys=frozenset({"failed_primary_comparator_article", "brush_ni_adjudication", "lot_lineage_bridge"}),
                                allow_b0b_floor=True,
                            )
                    for nk, nv in node.items():
                        if isinstance(nv, (Mapping, list)):
                            nkl = str(nk).lower()
                            child_b0b = node_b0b or _is_b0b_key(nkl)
                            _walk_g41_nested_receipts(
                                nv, is_root=False, in_b0b=child_b0b, already_scanned=child_scanned, depth=depth + 1
                            )

                _walk_g41_nested_receipts(g41_rec, is_root=True, in_b0b=False, already_scanned=g41_bound_to_article)

        if fail_reasons:
            dedup_fails = _dedup_ordered(fail_reasons)
            disp_dec, disp_mode = _fail_disposition_for_reasons(
                dedup_fails, default_decision="BLOCK_OFFGRID_GUARD_029", default_mode="GATE41_FALLBACK_BLOCKED"
            )
            return _make_policy_result(
                outcome="FAIL", decision=disp_dec, screening_pass=False, offline_precheck_passed=False, reasons=dedup_fails, metrics=metrics, evidence_mode=disp_mode
            )
        if hold_reasons:
            dedup_holds = _dedup_ordered(hold_reasons)
            return _make_policy_result(
                outcome="HOLD", decision=dedup_holds[0], screening_pass=False, offline_precheck_passed=False, reasons=dedup_holds, metrics=metrics, evidence_mode="GATE41_FALLBACK_HELD"
            )

        if g41_archive_sha is None or g41_rec is None:
            return _make_policy_result(
                outcome="PARTIAL_FALLBACK_PILOT_ELIGIBLE_PENDING_OWNING_GATES",
                decision="PARTIAL_FALLBACK_PILOT_ELIGIBLE_PENDING_CANONICAL_GATE41_AND_EXTERNAL_ASSAYS",
                screening_pass=True,
                offline_precheck_passed=False,
                reasons=["PENDING_CANONICAL_GATE41_9_RECEIPT_LIVE_ADJUDICATOR_AND_OWNING_ASSAYS"],
                metrics=metrics,
                evidence_mode="PARTIAL_FIXED_LOT_PILOT_FAIL_AND_BRIDGE_ELIGIBILITY_ONLY",
            )

        # Only invoke the real SHA-256-pinned canonical live GATE-41 evaluator (ZERO test doubles!)
        if openislet_root is None:
            return _make_policy_result(
                outcome="HOLD",
                decision="HOLD_CANONICAL_GATE41_LIVE_EVALUATOR_ROOT_REQUIRED",
                screening_pass=False,
                offline_precheck_passed=False,
                reasons=["HOLD_CANONICAL_GATE41_LIVE_EVALUATOR_ROOT_REQUIRED"],
                metrics=metrics,
                evidence_mode="GATE41_LIVE_EVALUATOR_PENDING",
            )
        try:
            live_eval = load_live_gate41_evaluator(openislet_root)
        except RuntimeError as exc:
            msg = str(exc)
            if "UNCONTAINED_OR_SYMLINK_TARGET_REJECTED" in msg:
                return _make_policy_result(
                    outcome="FAIL",
                    decision="BLOCK_UNCONTAINED_LIVE_GATE41_SCRIPT",
                    screening_pass=False,
                    offline_precheck_passed=False,
                    reasons=["BLOCK_UNCONTAINED_LIVE_GATE41_SCRIPT", msg[:160]],
                    metrics=metrics,
                    evidence_mode="GATE41_EVALUATOR_UNCONTAINED_TARGET",
                )
            return _make_policy_result(
                outcome="FAIL",
                decision="BLOCK_UNVERIFIED_LIVE_GATE41_EVALUATOR_SHA256",
                screening_pass=False,
                offline_precheck_passed=False,
                reasons=["BLOCK_UNVERIFIED_LIVE_GATE41_EVALUATOR_SHA256", msg[:160]],
                metrics=metrics,
                evidence_mode="GATE41_EVALUATOR_UNVERIFIED_ROOT",
            )

        g41_out = live_eval(_decimals_to_float(g41_rec))
        if not isinstance(g41_out, Mapping) or g41_out.get("gate") != "GATE-41":
            return _make_policy_result(
                outcome="FAIL", decision="BLOCK_CANONICAL_GATE41_MALFORMED_RESULT", screening_pass=False, offline_precheck_passed=False, reasons=["BLOCK_CANONICAL_GATE41_MALFORMED_RESULT"], metrics=metrics, evidence_mode="GATE41_ADJUDICATION_INVALID"
            )
        g41_fails = list(g41_out.get("failures", [])) if isinstance(g41_out.get("failures"), list) else ["MALFORMED_FAILURES"]
        g41_holds = list(g41_out.get("holds", [])) if isinstance(g41_out.get("holds"), list) else ["MALFORMED_HOLDS"]
        g41_verdict = g41_out.get("verdict")
        g41_scope = g41_out.get("scope_track")
        metrics["canonical_gate41_verdict"] = g41_verdict
        metrics["canonical_gate41_scope_track"] = g41_scope
        metrics["canonical_gate41_failures_count"] = len(g41_fails)
        metrics["canonical_gate41_holds_count"] = len(g41_holds)

        if g41_fails or g41_verdict == "FAIL":
            return _make_policy_result(
                outcome="FAIL", decision="BLOCK_CANONICAL_GATE41_ADJUDICATOR_FAIL", screening_pass=False, offline_precheck_passed=False, reasons=["BLOCK_CANONICAL_GATE41_ADJUDICATOR_FAIL"] + [f"GATE41:{x}" for x in g41_fails[:8]], metrics=metrics, evidence_mode="CANONICAL_GATE41_REJECTED"
            )
        if g41_holds or g41_verdict == "HOLD":
            return _make_policy_result(
                outcome="HOLD", decision="HOLD_CANONICAL_GATE41_ADJUDICATOR_HOLD", screening_pass=False, offline_precheck_passed=False, reasons=["HOLD_CANONICAL_GATE41_ADJUDICATOR_HOLD"] + [f"GATE41:{x}" for x in g41_holds[:8]], metrics=metrics, evidence_mode="CANONICAL_GATE41_HELD"
            )
        exp_scope, exp_verdict = APPROVED_GATE41_OFFLINE_VERDICTS[pair]
        if g41_out.get("phase") == "EXACT_PRODUCT" and g41_out.get("product_id") == pid_str and g41_scope == exp_scope and g41_verdict == exp_verdict:
            return _make_policy_result(
                outcome="OFFLINE_PRECHECK_GATE41_FALLBACK_PASS_NON_AUTHORIZING",
                decision="OFFLINE_PRECHECK_TRACK1_GATE41_FALLBACK_PENDING_LIVE_LEDGER_TRUST_ROOT",
                screening_pass=True,
                offline_precheck_passed=True,
                reasons=["OFFLINE_PRECHECK_ONLY_REQUIRES_LIVE_REPO_LEDGER_TRUST_ROOT"],
                metrics=metrics,
                evidence_mode="PINNED_LIVE_GATE41_OFFLINE_PRECHECK_NON_AUTHORIZING",
            )
        return _make_policy_result(
            outcome="FAIL", decision="BLOCK_CANONICAL_GATE41_UNAPPROVED_VERDICT", screening_pass=False, offline_precheck_passed=False, reasons=["BLOCK_CANONICAL_GATE41_UNAPPROVED_VERDICT"], metrics=metrics, evidence_mode="CANONICAL_GATE41_REJECTED"
        )

    # ------------------------------------------------------------------
    # Branch B: Primary Drug-Free Linear Zwitterionic Brush Path
    # ------------------------------------------------------------------
    allowed_pairs = ELIGIBLE_TRACK1_COATED_PAIRS if track == "Track-1" else ELIGIBLE_TRACK2_PASSIVE_BRUSH_PAIRS
    if pair not in allowed_pairs:
        fail_reasons.append("BLOCK_INELIGIBLE_COATED_PRODUCT_OR_ROUTE")
    if candidate["passive_brush_stage0_failed"]:
        fail_reasons.append("BLOCK_PRIMARY_BRUSH_DECLARED_STAGE0_FAILED")

    prim_trace_min = _scan_article_physical_contradictions(
        [candidate], fail_reasons=fail_reasons, scope_prefix="PRIMARY", skip_top_keys=frozenset({"brush_ni_adjudication"})
    )
    phys_ctx = _evaluate_article_physical_and_oxygen(
        candidate,
        is_fallback=False,
        require_measured_coated_po2=False,
        fail_reasons=fail_reasons,
        hold_reasons=hold_reasons,
        metrics=metrics,
        prefix="",
        mark_spec_failures_hard_block=True,
        trace_min_override=prim_trace_min,
    )
    measured_coated_po2_frac = phys_ctx["measured_coated_po2_frac"]

    ni_adj = candidate.get("brush_ni_adjudication")
    primary_pilot_precheck_ok = False
    if ni_adj is not None:
        if not isinstance(ni_adj, Mapping):
            fail_reasons.append("BLOCK_MALFORMED_BRUSH_NI_ADJUDICATION")
        else:
            ni_status = ni_adj.get("status")
            ni_prod, ni_route, ni_lot, ni_site, ni_bank = (
                ni_adj.get("product_id"),
                ni_adj.get("route"),
                ni_adj.get("lot_id"),
                ni_adj.get("site_id"),
                ni_adj.get("bank_id"),
            )
            if not isinstance(ni_status, str):
                fail_reasons.append("BLOCK_INVALID_BRUSH_NI_STATUS")
            elif ni_status == "CONFIRMED_FAIL_NON_INFERIORITY":
                fail_reasons.append("BLOCK_PRIMARY_BRUSH_CONFIRMED_NI_FAILURE")
            elif ni_status in ("INCONCLUSIVE", "INCOMPLETE", "PENDING", "PASS_NON_INFERIORITY"):
                is_prim_inconclusive = ni_status in ("INCONCLUSIVE", "INCOMPLETE", "PENDING")
                if is_prim_inconclusive:
                    hold_reasons.append("HOLD_BRUSH_NI_INCONCLUSIVE_OR_INCOMPLETE")
                else:
                    _scan_nested_adverse_evidence(ni_adj, claimed_pass=True, fail_reasons=fail_reasons, prefix="PRIMARY_BRUSH")

                raw_prim_sha = ni_adj.get("evidence_artifact_sha256")
                need_cand_ids = (not is_prim_inconclusive) or (raw_prim_sha is not None)
                if need_cand_ids:
                    if cand_lot_id is None:
                        hold_reasons.append("HOLD_PRIMARY_BRUSH_MISSING_CANDIDATE_LOT_ID")
                    if cand_site_id is None:
                        hold_reasons.append("HOLD_PRIMARY_BRUSH_MISSING_CANDIDATE_SITE_ID")
                    if cand_bank_id is None:
                        hold_reasons.append("HOLD_PRIMARY_BRUSH_MISSING_CANDIDATE_BANK_ID")
                    if measured_coated_po2_frac is None:
                        hold_reasons.append("HOLD_PRIMARY_BRUSH_MISSING_MEASURED_COATED_WORST_FACE_PO2")

                # Independent fail-first identity validation on EVERY present field of primary brush_ni_adjudication!
                if ni_prod is None:
                    if not is_prim_inconclusive:
                        hold_reasons.append("HOLD_PRIMARY_BRUSH_UNBOUND_BRUSH_NI_PRODUCT_ID")
                elif not is_strict_literal_str(ni_prod) or ni_prod != pid_str:
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_PRIMARY_BRUSH_NI_PRODUCT_MISMATCH"])
                if ni_route is None:
                    if not is_prim_inconclusive:
                        hold_reasons.append("HOLD_PRIMARY_BRUSH_UNBOUND_BRUSH_NI_ROUTE")
                elif not is_strict_literal_str(ni_route) or ni_route != route_str:
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_PRIMARY_BRUSH_NI_ROUTE_MISMATCH"])
                if ni_lot is None:
                    if not is_prim_inconclusive:
                        hold_reasons.append("HOLD_PRIMARY_BRUSH_UNBOUND_BRUSH_NI_LOT_ID")
                elif not is_strict_literal_str(ni_lot):
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_PRIMARY_BRUSH_NI_INVALID_LOT_ID"])
                elif cand_lot_id is not None and ni_lot != cand_lot_id:
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_PRIMARY_BRUSH_NI_LOT_MISMATCH"])
                if ni_site is None:
                    if not is_prim_inconclusive:
                        hold_reasons.append("HOLD_PRIMARY_BRUSH_UNBOUND_BRUSH_NI_SITE_ID")
                elif not is_strict_literal_str(ni_site):
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_PRIMARY_BRUSH_NI_INVALID_SITE_ID"])
                elif cand_site_id is not None and ni_site != cand_site_id:
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_PRIMARY_BRUSH_NI_SITE_MISMATCH"])
                eff_prim_bank: Optional[str] = str(cand_bank_id) if is_strict_literal_str(cand_bank_id) else None
                if ni_bank is not None:
                    if not is_strict_literal_str(ni_bank):
                        fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_PRIMARY_BRUSH_INVALID_NI_BANK_ID"])
                    elif is_strict_literal_str(cand_bank_id) and ni_bank != cand_bank_id:
                        fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_BANK_ID_CONFLICT_ACROSS_LINKED_ARTICLES"])
                    elif eff_prim_bank is None:
                        eff_prim_bank = str(ni_bank)
                ni_comp = ni_adj.get("comparator")
                if ni_comp is None:
                    if not is_prim_inconclusive:
                        hold_reasons.append("HOLD_PRIMARY_BRUSH_MISSING_CONCURRENT_BARE_EPTFE_COMPARATOR")
                elif ni_comp != "BARE_EPTFE_CONCURRENT":
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_PRIMARY_BRUSH_INVALID_CONCURRENT_COMPARATOR"])

                n_u, n_l = ni_adj.get("independent_units_n"), ni_adj.get("independent_lots_n")
                if isinstance(n_u, int) and not isinstance(n_u, bool) and isinstance(n_l, int) and not isinstance(n_l, bool) and n_l > n_u:
                    fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_PRIMARY_BRUSH_IMPOSSIBLE_LOTS_GT_UNITS"])
                if not is_prim_inconclusive:
                    if isinstance(n_u, bool) or not isinstance(n_u, int) or n_u < 8:
                        hold_reasons.append("HOLD_PRIMARY_BRUSH_UNDERPOWERED_BRUSH_NI_UNITS_LT_8")
                    if isinstance(n_l, bool) or not isinstance(n_l, int) or n_l < 2:
                        hold_reasons.append("HOLD_PRIMARY_BRUSH_UNDERPOWERED_BRUSH_NI_LOTS_LT_2")

                eff_prim_lot: Optional[str] = (
                    str(cand_lot_id) if is_strict_literal_str(cand_lot_id) else (str(ni_lot) if is_strict_literal_str(ni_lot) else None)
                )
                eff_prim_site: Optional[str] = (
                    str(cand_site_id) if is_strict_literal_str(cand_site_id) else (str(ni_site) if is_strict_literal_str(ni_site) else None)
                )

                should_resolve_prim = (not is_prim_inconclusive) or (
                    raw_prim_sha is not None and (virtual_store is not None or evidence_store_dir is not None)
                )
                if should_resolve_prim:
                    art_obj, art_hold, art_fail = _resolve_trusted_evidence_json(
                        evidence_store_dir,
                        raw_prim_sha,
                        virtual_store=virtual_store,
                        artifact_filename=ni_adj.get("artifact_filename"),
                        prefix="PRIMARY_BRUSH",
                    )
                    if art_fail is not None:
                        fail_reasons.append(art_fail)
                    elif art_hold is not None:
                        hold_reasons.append(art_hold)
                    elif art_obj is not None:
                        if not is_prim_inconclusive:
                            _scan_article_physical_contradictions(
                                [candidate, art_obj],
                                fail_reasons=fail_reasons,
                                scope_prefix="PRIMARY",
                                skip_top_keys=frozenset({"brush_ni_adjudication", "lot_conditions", "units"}),
                            )
                        prim_caller_comp_holds = (
                            [h for h in hold_reasons if h != "HOLD_BRUSH_NI_INCONCLUSIVE_OR_INCOMPLETE"]
                            if is_prim_inconclusive
                            else []
                        )
                        recomp_status, r_fails, r_holds, r_info = _recompute_fixed_lot_pilot_archive(
                            art_obj,
                            expected_product_id=pid_str,
                            expected_route=route_str,
                            expected_lot_id=eff_prim_lot,
                            expected_site_id=eff_prim_site,
                            expected_bank_id=eff_prim_bank,
                            expected_article_conditions=phys_ctx,
                            expected_declared_status="INCONCLUSIVE" if is_prim_inconclusive else "PASS_NON_INFERIORITY",
                            expected_caller_units_n=n_u,
                            expected_caller_lots_n=n_l,
                            caller_co_primary_endpoints=ni_adj.get("co_primary_endpoints"),
                            claimed_pass=not is_prim_inconclusive,
                            prefix="PRIMARY_BRUSH",
                            caller_completeness_holds=prim_caller_comp_holds,
                        )
                        metrics["brush_ni_recomputed"] = r_info
                        if r_info.get("separate_endpoint_statistical_holds_diagnostic"):
                            metrics["separate_endpoint_statistical_holds_diagnostic"] = list(
                                r_info["separate_endpoint_statistical_holds_diagnostic"]
                            )
                        fail_reasons.extend(r_fails)
                        hold_reasons.extend(r_holds)
                        if not is_prim_inconclusive:
                            if recomp_status == "CONFIRMED_FAIL_NON_INFERIORITY":
                                fail_reasons.extend(["INTEGRITY_CONTRADICTION_REJECT", "BLOCK_PRIMARY_BRUSH_NI_DECLARED_PASS_VS_RECOMPUTED_FAIL"])
                            elif recomp_status == "INCONCLUSIVE":
                                hold_reasons.append("HOLD_PRIMARY_BRUSH_RECOMPUTED_NI_INCONCLUSIVE")
                            elif recomp_status == "PASS_NON_INFERIORITY":
                                primary_pilot_precheck_ok = True
                        elif recomp_status == "INCONCLUSIVE":
                            hold_reasons.append("HOLD_PRIMARY_BRUSH_RECOMPUTED_NI_INCONCLUSIVE")
            else:
                fail_reasons.append("BLOCK_INVALID_BRUSH_NI_STATUS")

    if fail_reasons:
        dedup_fails = _dedup_ordered(fail_reasons)
        disp_dec, disp_mode = _fail_disposition_for_reasons(
            dedup_fails, default_decision="BLOCK_OFFGRID_GUARD_029", default_mode="PRIMARY_BRUSH_BLOCKED"
        )
        return _make_policy_result(
            outcome="FAIL", decision=disp_dec, screening_pass=False, offline_precheck_passed=False, reasons=dedup_fails, metrics=metrics, evidence_mode=disp_mode
        )
    if hold_reasons:
        dedup_holds = _dedup_ordered(hold_reasons)
        return _make_policy_result(
            outcome="HOLD", decision=dedup_holds[0], screening_pass=False, offline_precheck_passed=False, reasons=dedup_holds, metrics=metrics, evidence_mode="PRIMARY_BRUSH_HELD"
        )

    if primary_pilot_precheck_ok and measured_coated_po2_frac is not None:
        return _make_policy_result(
            outcome="PARTIAL_STAGE0_BIOPHYSICS_AND_FIXED_LOT_PILOT_PRECHECK_NON_AUTHORIZING",
            decision="PARTIAL_FIXED_LOT_PILOT_PRECHECK_PENDING_OWNING_GATES_AND_MULTI_LOT_RELEASE",
            screening_pass=True,
            offline_precheck_passed=True,
            reasons=["PARTIAL_FIXED_LOT_PILOT_PRECHECK_ONLY_EXTERNAL_OWNING_GATES_REQUIRED"],
            metrics=metrics,
            evidence_mode="PARTIAL_FIXED_LOT_PILOT_PRECHECK_NON_AUTHORIZING",
        )

    return _make_policy_result(
        outcome="SCREENING_PASS_NON_AUTHORIZING",
        decision="MODEL_ONLY_SCREENING_PASS_NON_AUTHORIZING_PENDING_STAGE0_PILOT_AND_OWNING_GATES",
        screening_pass=True,
        offline_precheck_passed=False,
        reasons=["SCREENING_ONLY_PENDING_TRUSTED_STORE_PILOT_AND_MEASURED_COATED_PO2"],
        metrics=metrics,
        evidence_mode="MODEL_ONLY_SCREENING" if measured_coated_po2_frac is None else "MEASURED_PO2_SCREENING_PENDING_PILOT",
    )


# ------------------------------------------------------------------
# Website Spec Parser & Self AST Hygiene
# ------------------------------------------------------------------
def parse_and_verify_website_booking_a_spec(web_txt: str, expected_json_map: Mapping[str, float]) -> dict[str, Any]:
    json_blocks = re.findall(r"```json\s*\n(.*?)\n```", web_txt, flags=re.DOTALL)
    require(len(json_blocks) == 1, f"Expected exactly 1 fenced JSON block in WEBSITE_BOOKING_A_DELTA_SPEC.md, found {len(json_blocks)}")
    parsed_map = strict_parse_json(json_blocks[0], parse_decimals=False)
    require(isinstance(parsed_map, dict), "Website spec fenced JSON block must be an object")
    require(set(parsed_map.keys()) == set(expected_json_map.keys()), "Website JSON key set mismatch")
    for k, exp_v in expected_json_map.items():
        val = parsed_map[k]
        require(is_finite_real(val) and abs(float(val) - float(exp_v)) <= 1e-9, f"Website JSON value mismatch for {k}: {val} vs {exp_v}")

    any_tile_line_re = re.compile(r"^\s*[-*]\s*Tile\s+\d+\b", re.MULTILINE)
    all_tile_lines = any_tile_line_re.findall(web_txt)
    tile_re = re.compile(r"^\s*-\s*Tile\s+(\d+)\s+\(`([^`]+)`\):\s*\*\*`([^`]+)`\*\*\s*`([^`]+)`\s*$", re.MULTILINE)
    tile_matches = list(tile_re.finditer(web_txt))
    require(len(all_tile_lines) == 4 and len(tile_matches) == 4, "Expected exactly 4 unique well-formed Hero Stat Tile rows")
    tiles_found: dict[int, tuple[str, str, str]] = {}
    seen_labels: set[str] = set()
    for m in tile_matches:
        idx = int(m.group(1))
        lbl, val, sub = m.group(2), m.group(3), m.group(4)
        require(idx not in tiles_found and lbl not in seen_labels, f"Duplicate Hero Stat Tile {idx}/{lbl!r}")
        tiles_found[idx] = (lbl, val, sub)
        seen_labels.add(lbl)

    expected_tiles = {
        1: ("Staged modular headline · Booking A", "73.52%", "(+0.00 pp pre-lab · 72.42% locked · 76.73% ceiling)"),
        2: ("Primary drug-free track (ΔK = -1)", "73.05%–73.20%", "(Strict Gate 28-A – Arch-1, D H2=0.92 held; uncalibrated cond. D H2=0.93 sens: 73.11%–73.25%; 0 primary pouch drugs)"),
        3: ("Core 3 baseline", "54.12%", "(50.78% locked · 57.92% ceiling · Design A frozen 27.00%)"),
        4: ("Tri-state HOLD-aware EV", "64.12%–64.33%", "(p_hold=1.00 64.12%–64.13% to p_hold=0.00 64.32%–64.33% vs 64.44% W7; incl. cond. D H2=0.93 @ p5b=0.45; H2=0.92 held: 64.11%–64.32%; +0.00 pp wet-lab)"),
    }
    require(set(tiles_found.keys()) == {1, 2, 3, 4}, f"Expected Tiles 1..4, found {sorted(tiles_found.keys())}")
    for idx, exp_t in expected_tiles.items():
        require(tiles_found[idx] == exp_t, f"Website Hero Stat Tile {idx} mismatch: {tiles_found[idx]!r} vs {exp_t!r}")

    # Capture the ENTIRE Markdown item `1.` (`src/data/changelog.json`) up to item `2.` (or EOF) with re.DOTALL
    # so any multi-line continuation, trailing paragraph, or sub-bullet inside item `1.` fails closed!
    changelog_re = re.compile(r"^1\.\s+\*\*`src/data/changelog\.json`:\*\*(.*?)(?=^2\.|\Z)", re.MULTILINE | re.DOTALL)
    changelog_matches = changelog_re.findall(web_txt)
    require(
        len(changelog_matches) == 1,
        f"Expected exactly 1 rendered public changelog instruction block in WEBSITE_BOOKING_A_DELTA_SPEC.md, found {len(changelog_matches)}",
    )
    cl_line = changelog_matches[0].strip()
    # Global polarity & adverse-authority guard across ENTIRE website spec (not just single-line cl_line!)
    adverse_claim_re = re.compile(
        r"\b(?:empirically|calibrated|proven)\b"
        r"|independently\s+validated"
        r"|validated\s+in\s+patients"
        r"|use\s+in\s+patients"
        r"|recipient\s+success"
        r"|all-route\s+GATE-41\s+is\s+active"
        r"|active\s+on\s+tracks?\s+1\s+and\s+2"
        r"|active\s+on\s+both\s+tracks"
        r"|is\s+the\s+(?:clinical\s+)?chance\s+of\s+a\s+cure"
        r"|represents?\s+the\s+(?:clinical\s+)?chance\s+of\s+a\s+cure"
        r"|cure\s+probability"
        r"|probability\s+of\s+a\s+(?:clinical\s+)?cure"
        r"|viability\s+maintained"
        r"|maintained\s+(?:cell\s+)?viability"
        r"|FDA\s+(?:cleared|approved)"
        r"|counts\s+toward\s+the\s+live\s+headline"
        r"|replaces\s+73\.52%"
        r"|authorizes\s+clinical"
        r"|clinical\s+treatment\s+(?:is\s+)?approved"
        r"|approved\s+for\s+clinical"
        r"|treatment\s+(?:is\s+)?approved"
        r"|clinical\s+approval",
        re.IGNORECASE,
    )
    require(
        adverse_claim_re.search(web_txt) is None,
        "Website Booking A spec contains disallowed epistemic/authority claim",
    )

    # Canonical structured verification of Section 1 Core Booking A Transparency Contract opening caveat
    # (rejects turning the computational caveat into a cure-probability claim or removing +0.00 pp / GATE-42 pins!)
    core_caveat_re = re.compile(
        r"^## 1\. Core `Booking A` Transparency Contract \(`openislet\.org/blueprint#odds`, Strict Live `GATE-42:15`\)\s*\n\n(.*?)(?=\n\nUnder |\Z)",
        re.MULTILINE | re.DOTALL,
    )
    core_caveat_matches = core_caveat_re.findall(web_txt)
    require(
        len(core_caveat_matches) == 1,
        f"Expected exactly 1 Section 1 Core Booking A caveat block in WEBSITE_BOOKING_A_DELTA_SPEC.md, found {len(core_caveat_matches)}",
    )
    core_caveat_line = core_caveat_matches[0].strip()
    expected_core_caveat_prefix = (
        "All OpenIslet headline `#odds` figures are transparently computational judgements assuming each staged design works as designed "
        "and passes its Stage-0 lab safety checks before any trial (`+0.00 pp` live wet-lab credit today; never the clinical chance of a cure). "
        "All operative Mega-Wave projections enforce live `GATE-42:15` uncoated-only isolation (`route_coated == False`, `allow_c_on_passive_zwit_overlay = False`): "
        "baselines, ablations, tri-state `HOLD`-aware EVs, and paired `Design D H2 = 0.93` conditional sensitivities match authoritative Phase 1 receipt "
        "`openislet_phase1_megawave_w8_w9_receipt_v1.5.0` (`portable_payload_sha256: b50d6c6ff524ce9c271307979a0ffac3801aad0ba5938c9c3cfb562fe9b0e454`, "
        "`file_sha256: 00632b86f0f4b183f52a657668358cce3310889ff92084cf38a6a05806b6af3c`), while all primary policy-aligned `Design D H2 = 0.92` held-fixed projections "
        "(`73.0498%`, `73.1988%`, `74.0524%`) are deterministically replayed live via SHA-256-pinned `verify_phase1_megawave_2p24.py` "
    )
    expected_core_caveats = {
        expected_core_caveat_prefix + f"(`{sha}`) `eval_megawave_state(..., mw_c5_dimbir_on = False)`."
        for sha in (
            PINNED_PHASE1_SCRIPT_SHA256,
            "cfe51cc25e9b10b645fdd2beb4d5ea4a95bbfdaa53f56ce6d1793dfeb30e7075",
        )
    }
    require(
        core_caveat_line in expected_core_caveats,
        f"Website Section 1 Core Booking A caveat does not match canonical non-cure computational disclaimer: {core_caveat_line!r}",
    )

    # Canonical structured verification of Section 2.5 item 2 (public graveyard card GY-040)
    # and item 3 (rendered GATE-40 & GATE-41 asset scope badges in assets.json / blueprint.ts)!
    gy_card_re = re.compile(
        r"^2\.\s+\*\*`src/data/graveyard\.json` & `src/data/idea_graveyard_v0\.5\.json`:\*\*(.*?)(?=^3\.|\Z)",
        re.MULTILINE | re.DOTALL,
    )
    gy_card_matches = gy_card_re.findall(web_txt)
    require(
        len(gy_card_matches) == 1,
        f"Expected exactly 1 Section 2.5 graveyard-card block in WEBSITE_BOOKING_A_DELTA_SPEC.md, found {len(gy_card_matches)}",
    )
    gy_card_line = gy_card_matches[0].strip()
    expected_gy_card_line = (
        "Sync live `data/graveyard/idea_graveyard_v0.5.json` (`10` grid + `30` off-grid = `40` total rules through `GY-040` / `OFFGRID_GUARD_029`) "
        "and add public graveyard card `GY-040` summarizing the verified `1.5 mm` `TMTD`-alginate sphere Krogh/volume catch-22 "
        "(`73.6 mL` hypoxia vs `736–1,473 mL`, with preliminary external `SIG-001` & MIT/BCH patent context), "
        "cross-linked zwitterionic hydrogel & structural fiber prospective design-around targets pending phase-separated `GATE-46-FTO` written counsel clearance, "
        "retired Pirfenidone `GATE-40` (including dose- and timing-dependent 3D `HUVEC/SMC` sprouting-area inhibition in `§3.2 / Fig. 8` and separately reported "
        "timing-specific Day-14 vascular-spheroid viability at `1.5 mg/mL` in `§3.2 / Fig. 9f`: `73.3%` Day-0 start, `85.6%` Day-4 delayed start vs `95.7%` untreated "
        "in `PMID:41993948`), full 4-corner open-sink `IL18BP` modeled plasma exposure (`49.88–498.75 mg` -> `542.9–5,428.6 ng/mL`), "
        "pan-allele `N = 4` `Islet-SHIELD`, and systemic `7C6`/anti-`NKG2D`/anti-`CD155`/`CD276` mAbs."
    )
    require(
        "\n" not in gy_card_line and gy_card_line == expected_gy_card_line,
        f"Website Section 2.5 graveyard-card block does not match canonical GY-040 / PMID:41993948 copy: {gy_card_line!r}",
    )

    asset_scope_re = re.compile(
        r"^3\.\s+\*\*`src/data/assets\.json` & `src/data/blueprint\.ts`:\*\*(.*?)(?=^---|\Z)",
        re.MULTILINE | re.DOTALL,
    )
    asset_scope_matches = asset_scope_re.findall(web_txt)
    require(
        len(asset_scope_matches) == 1,
        f"Expected exactly 1 Section 2.5 asset-scope block in WEBSITE_BOOKING_A_DELTA_SPEC.md, found {len(asset_scope_matches)}",
    )
    asset_scope_line = asset_scope_matches[0].strip()
    expected_asset_scope_line = (
        "Update `GATE-40` asset card status badge to `RETIRED (superseded by IIP-0072 passive <= 3.5 µm linear zwitterionic brush Stage-0 hypothesis)`, "
        "update `GATE-41` asset card scope badge to `COLD-STORAGE TRACK-1 FALLBACK ONLY (IIP-0072 / DEC-154; Y/R3P primary & B2/R2 conditional; "
        "exact ordered 9-receipt live adjudicator chain B-0a..B-4; zero Track-2 / Design-A / GATE-42 co-stack exposure)`, "
        "and add download entries for `IIP-0069`–`IIP-0072` and `GATE-46-FTO`."
    )
    require(
        "\n" not in asset_scope_line and asset_scope_line == expected_asset_scope_line,
        f"Website Section 2.5 asset-scope block does not match canonical GATE-40 retired / GATE-41 Track-1 cold-storage scope: {asset_scope_line!r}",
    )

    # Canonical structured verification of the ENTIRE proposed public Notes Block (`<div class="notes">`, Lines 235-240)
    # up to `### 2.4` (rejects any altered headline e.g. 81.24%, clinical treatment approval claim, extra bullet, or trailing line!)
    notes_re = re.compile(
        r"^3\.\s+\*\*Notes Block \(`<div class=\"notes\">`, Lines 235–240\):\*\*(.*?)(?=^### 2\.4|\Z)",
        re.MULTILINE | re.DOTALL,
    )
    notes_matches = notes_re.findall(web_txt)
    require(
        len(notes_matches) == 1,
        f"Expected exactly 1 public Notes Block in WEBSITE_BOOKING_A_DELTA_SPEC.md, found {len(notes_matches)}",
    )
    notes_lines = [ln.strip() for ln in notes_matches[0].splitlines() if ln.strip()]
    expected_notes_lines = [
        "- Add concise **Booking A, Stage-0 Governance, Tri-State `HOLD` EV, & Sensitivity Disclosures** paragraph stating:",
        "- Live **staged modular headline** holds at `73.52%` (with the `76.73%` **modeled ceiling** unchanged) while `GATE-41` sits in Track-1 cold-storage Stage-0 contingency (`ISLET1_DESIGN_Y_V3 / R3P` primary; `ISLET1_DESIGN_B_V090 / R2` conditional; exact ordered canonical 9-receipt live `GATE-41` adjudicator chain `B-0a -> B-0b -> B-1 -> B-2 -> B-2b-bench -> B-0a-exact -> B-2b-exact -> B-3 -> B-4`) pending passive linear zwitterionic brush Stage-0 qualification (model screening is non-authorizing; qualification requires trusted evidence-store resolution, explicit `ocr_denominator`, measured coated worst-face `pO2 >= 15.0 mmHg`, and Bonferroni `alpha <= 0.0125` across 4 co-primary endpoints with homogeneous per-lot decisive `FAIL` dominating separate-endpoint statistical heterogeneity/straddling once hard integrity & evidence-completeness checks pass; otherwise incomplete or straddling outcomes stay on `HOLD` with zero `GATE-41` credit);",
        "- Under strict live `GATE-42:15` uncoated-only isolation and honest Wave-7-parity priors (including the modeled conditional `MW-C5b` `Design D H2 = 0.93` branch at scenario weight `p5b = 0.45`), tri-state `HOLD`-aware `2,304`-state modeled Stage-0 EV spans from **`64.12%–64.13%`** (`p_hold = 1.00` no-fallback-credit endpoint) through **`64.22%–64.23%`** (`p_hold = 0.50`) to **`64.32%–64.33%`** (`p_hold = 0.00` all-non-PASS-eligible upper sensitivity, `-0.10` to `-0.11 pp` vs Wave-7 `64.44%`); holding `Design D H2 = 0.92` fixed (`p5b = 0.00`) shifts this sweep by `-0.0122 pp` to `64.1094%–64.3117%` (Strict) and `64.1183%–64.3206%` (Arch-1). Under `Optimistic_Sensitivity` priors at `p_hold = 0.00` (upper sensitivity, including conditional `MW-C5b`), all three profile-specific deltas vs Wave-7 are `Conservative +0.1228/+0.1266 pp`, `Central +0.0693/+0.0821 pp`, and `Upper +0.0194/+0.0503 pp` (monotonically declining as `p_hold` rises; holding `H2 = 0.92` fixed shifts Upper Strict to `-0.0025 pp`). A `3,072`-state counterfactual retaining permanently retired Pirfenidone `GATE-40` gives `64.53%–64.54%` (counterfactual benchmark only — not active under Booking A);",
        "- Live regulated **`Gate 28-A`** authorizes **ONLY** the `88% -> 90%` `H1` clinical-anchor promotion (**`74.05%`** [`74.0524%`, `+1.0026 pp`] on the primary policy-aligned `Design D H2 = 0.92` held-fixed Booking A background; **`74.11%`** [`74.1087%`, `+0.0563 pp`] when paired with the separate uncalibrated conditional `Design D H2 = 0.93` engineering sensitivity) after qualifying adjudicated recipient evidence; higher **`77.67%–78.65%`** (`CCL22` held) and **`78.03%–79.01%`** (`+ held 2x CCL22` & separate Route-4 omentum gates, `82.05%` route-level ceiling) figures are explicitly **joint hypothetical multi-assumption model sensitivities** (not `Gate 28-A` unlocks).",
        "- Mention **Track 2 (`IIP-0069`)** explicitly as a separate parallel **prospective open-access design-around target pathway** (conditional scenario modeling: `43.77%`–`63.43%` across `Track 2A–2C`, with zero Track-1 odds spillover), noting that each modeled endpoint carries explicit legal and route dependencies: `Track 2A`/`2B` remain prospective design targets subject to phase-separated Phase A investigational and Phase B written commercial patent-counsel review under `GATE-46-FTO`, and the upper `T2C-3` `63.43%` (`63.4301%` `X`-eligible; `62.2319%` no-`X` universal scenario) endpoint is additionally conditional on `X`-eligibility, independently qualified Route-4 dual-switch authorization, and pending written patent-counsel / Salk licensing resolution AND separate `FTO-13` (`B2M+PD-L1`) combined-construct clearance under `GATE-46-FTO` (paired `FTO-13`-excluded `T2C-3-noFTO13` endpoint: `61.8007%` `X`-eligible / `59.8083%` no-`X`; neither commercial FTO clearance nor route authority can be inferred from computational modeling or Phase A legal eligibility).",
    ]
    require(
        len(notes_lines) == len(expected_notes_lines) and notes_lines == expected_notes_lines,
        f"Website public Notes Block does not match canonical Booking A / governance disclosures (found {len(notes_lines)} lines)",
    )

    # Complete canonical binding of ALL 3 Hero Title, Subtitle & Numerical lines (73.52%, 72.42% locked, 76.73%, title, subtitle)
    hero_re = re.compile(
        r"^1\.\s+\*\*Hero Title & Subtitle \(Lines 170–175\):\*\*(.*?)(?=^2\.\s+\*\*Hero Stat Grid|\Z)",
        re.MULTILINE | re.DOTALL,
    )
    hero_matches = hero_re.findall(web_txt)
    require(len(hero_matches) == 1, "Expected exactly 1 Hero Title & Subtitle block in WEBSITE_BOOKING_A_DELTA_SPEC.md")
    hero_lines = [ln.strip() for ln in hero_matches[0].splitlines() if ln.strip()]
    expected_hero_lines = [
        "- Preserve headline hero big number at **`about 74%`** (`wholePercent(73.52)` = `74%`; exact **`73.52%`** staged modular headline / `72.42%` locked / **`76.73%`** modeled ceiling, `+0.00 pp` live pre-lab delta under `Booking A`).",
        "- Update hero title label to: `Six designs staged side by side · Mega-Wave (Booking A · ΔK = -1)`.",
        "- Update subtitle to: `Designs A, B, X, Y, D and Arm Z-EnSC across four routes · Primary drug-free ≤ 3.5 µm linear zwitterionic brush Stage-0 hypothesis (GATE-41 in cold-storage Track-1 fallback; Pirfenidone GATE-40 & INS-L82I retired; strict GATE-42 uncoated-only; Design A strictly drug-free)`.",
    ]
    require(
        len(hero_lines) == len(expected_hero_lines) and hero_lines == expected_hero_lines,
        f"Hero Title & Subtitle block does not match canonical Booking A title/subtitle/numbers: {hero_lines!r}",
    )

    # Complete canonical binding of Section 2.4 (`src/pages/openislet-starter-pack.md.ts`)
    starter_re = re.compile(
        r"^### 2\.4 `src/pages/openislet-starter-pack\.md\.ts`\s*\n(.*?)(?=^### 2\.5|\Z)",
        re.MULTILINE | re.DOTALL,
    )
    starter_matches = starter_re.findall(web_txt)
    require(
        len(starter_matches) == 1,
        f"Expected exactly 1 Section 2.4 starter-pack block in WEBSITE_BOOKING_A_DELTA_SPEC.md, found {len(starter_matches)}",
    )
    starter_lines = [ln.strip() for ln in starter_matches[0].splitlines() if ln.strip()]
    expected_starter_lines = [
        "Prepend a bullet above the Wave-7 bullet at line 149 summarizing Mega-Wave (`IIP-0069`–`IIP-0072` / `DEC-151`–`DEC-154` / `Booking A`):",
        "- Live staged modular headline held at **`73.52%`** (`73.5239%` modular / `72.4180%` locked / **`76.7345%` [`76.73%`] modeled ceiling**, `+0.00 pp` pre-lab);",
        "- Operative drug-free simplified track (`ΔK = -1`, `-INS-L82I`, `CCL22` reserve, `<= 3.5 µm` linear zwitterionic brush Stage-0 hypothesis, strict live `GATE-42:15` uncoated-only): **`73.05%`** (`73.0498%`, `Strict Gate 28-A`) – **`73.20%`** (`73.1988%`, `Arch-1`) with `Design D H2 = 0.92` held fixed, alongside the paired **uncalibrated `Design D H2 = 0.93` conditional engineering sensitivity** at **`73.11%`** (`73.1058%`) – **`73.25%`** (`73.2546%`);",
        "- Tri-state `HOLD`-aware `2,304`-state Stage-0 modeled EV (`Wave7_Parity_Honest` Central vs Wave-7 `64.44%`, including modeled conditional `MW-C5b` `Design D H2 = 0.93` branch at `p5b = 0.45`): **`64.12%–64.13%`** (`p_hold = 1.00` no-fallback-credit endpoint) through **`64.22%–64.23%`** (`p_hold = 0.50`) to **`64.32%–64.33%`** (`p_hold = 0.00` all-non-PASS-eligible upper sensitivity, `GATE-40` permanently retired; holding `Design D H2 = 0.92` fixed at `p5b = 0.00` gives `64.1094%–64.3117%` Strict / `64.1183%–64.3206%` Arch-1, `-0.0122 pp`); separately labeled retired-`GATE-40` `3,072`-state counterfactual `64.53%–64.54%` (not active);",
        "- Core 3-design baseline strictly invariant (**`54.12%`** modular / **`50.78%`** locked / `57.92%` ceiling); `Design A` strictly frozen (**`26.9961%`**, `0.000000 pp` leak);",
        "- Regulated live `Gate 28-A` (`88% -> 90%` `H1` promotion ONLY): **`74.05%`** (`74.0524%`, `+1.0026 pp`, `Design D H2 = 0.92` held fixed; paired uncalibrated conditional `Design D H2 = 0.93` engineering sensitivity: `74.11%` [`74.1087%`, `+0.0563 pp`]); joint hypothetical multi-assumption sensitivities (`H1 0.94/0.970` +/- held `2x CCL22` +/- separate Route-4 omentum): `77.67%–79.01%` (up to `82.05%` route-level ceiling).",
    ]
    require(
        len(starter_lines) == len(expected_starter_lines) and starter_lines == expected_starter_lines,
        f"Website Section 2.4 starter-pack block does not match canonical Booking A disclosures (found {len(starter_lines)} lines)",
    )
    require(
        "\n" not in cl_line,
        "Public changelog instruction item 1 must be a single canonical sentence with zero multi-line continuations",
    )
    require(
        "73.11%–73.25%` drug-free primary track" not in cl_line
        and "73.11%–73.25% drug-free primary track" not in cl_line,
        "Public changelog must never label 73.11%–73.25% as an unqualified drug-free primary track",
    )

    # Complete-sentence anchored structured grammar: rejects ANY unparsed prefix, trailing sentence,
    # extra clause, or injected adverse claim before, inside, or after the Booking A (...) specification!
    ba_m = re.fullmatch(
        r"Add 4 clean Mega-Wave entries at top of feed "
        r"\(`IIP-0072` / `DEC-154`, `IIP-0071` / `DEC-153`, `IIP-0070` / `DEC-152`, `IIP-0069` / `DEC-151`\) "
        r"documenting `Booking A` \((.+)\)\.",
        cl_line,
    )
    require(ba_m is not None, "Public changelog must match complete structured `Booking A` (...) sentence with zero extraneous text")
    ba_body = ba_m.group(1)  # type: ignore[union-attr]
    clauses: list[str] = []
    buf_chars: list[str] = []
    bracket_depth = 0
    for ch in ba_body:
        if ch == "[":
            bracket_depth += 1
        elif ch == "]":
            bracket_depth -= 1
            require(bracket_depth >= 0, "Unbalanced ']' inside public changelog Booking A body")
        if ch == ";" and bracket_depth == 0:
            clauses.append("".join(buf_chars).strip())
            buf_chars = []
        else:
            buf_chars.append(ch)
    require(bracket_depth == 0, "Unbalanced '[' inside public changelog Booking A body")
    clauses.append("".join(buf_chars).strip())
    require(len(clauses) == 5, f"Expected exactly 5 top-level clauses in public changelog Booking A body, got {len(clauses)}")
    cl_headline, cl_drug_free, cl_gate28a, cl_ev, cl_scope = clauses

    # Clause 0 (Booking A headline): complete-clause anchored match binding 73.52%, 76.73%, +0.00 pp pre-lab
    require(
        re.fullmatch(
            r"`73\.52%` flat staged modular headline, `76\.73%` modeled ceiling, `\+0\.00 pp` pre-lab",
            cl_headline,
        )
        is not None,
        f"Changelog headline clause does not match canonical Booking A structure: {cl_headline!r}",
    )

    # Clause 1 (Drug-free primary vs uncalibrated conditional sensitivity): complete sub-clause anchored binding!
    df_parts = cl_drug_free.split(", alongside ")
    require(len(df_parts) == 2, "Changelog drug-free clause must cleanly separate primary vs conditional sensitivity via ', alongside '")
    df_primary, df_sens = df_parts[0], df_parts[1]
    require(
        re.fullmatch(
            r"primary policy-aligned strict-`GATE-42` drug-free track with `Design D H2 = 0\.92` held fixed "
            r"at `73\.05%–73\.20%` \[`73\.0498%` Strict Gate 28-A / `73\.1988%` Arch-1\]",
            df_primary,
        )
        is not None,
        f"Changelog primary drug-free sub-clause does not match canonical H2=0.92 held-fixed structure: {df_primary!r}",
    )
    require(
        re.fullmatch(
            r"the explicitly labeled uncalibrated conditional `Design D H2 = 0\.93` engineering sensitivity "
            r"at `73\.11%–73\.25%` \[`73\.1058%–73\.2546%`\]",
            df_sens,
        )
        is not None,
        f"Changelog conditional sensitivity sub-clause does not match canonical uncalibrated H2=0.93 structure: {df_sens!r}",
    )

    # Clause 2 (Regulated Gate 28-A 88% -> 90% ONLY): complete sub-clause anchored binding!
    g28_parts = cl_gate28a.split(" vs ")
    require(len(g28_parts) == 2, "Changelog Gate 28-A clause must cleanly separate held-fixed vs conditional sensitivity via ' vs '")
    g28_held, g28_sens = g28_parts[0], g28_parts[1]
    require(
        re.fullmatch(
            r"regulated live `Gate 28-A` `88% -> 90%` `H1` promotion ONLY at `74\.05%` "
            r"\[`74\.0524%`, `Design D H2 = 0\.92` held fixed\]",
            g28_held,
        )
        is not None,
        f"Changelog Gate 28-A held-fixed sub-clause does not match canonical structure: {g28_held!r}",
    )
    require(
        re.fullmatch(
            r"`74\.11%` \[`74\.1087%`, paired with uncalibrated conditional `Design D H2 = 0\.93` sensitivity\]",
            g28_sens,
        )
        is not None,
        f"Changelog Gate 28-A conditional sub-clause does not match canonical structure: {g28_sens!r}",
    )

    # Clause 3 (Tri-state HOLD-aware 2,304-state EV): complete anchored match with MW-C5b & H2=0.92 disclosure!
    require(
        re.fullmatch(
            r"tri-state `HOLD`-aware `2,304`-state EV spanning `64\.12%–64\.13%` no-credit to `64\.32%–64\.33%` "
            r"upper sensitivity \[weighted with modeled conditional `MW-C5b` `Design D H2 = 0\.93` branch at `p5b = 0\.45`; "
            r"`H2 = 0\.92` held-fixed EV `64\.1094%–64\.3117%` Strict / `64\.1183%–64\.3206%` Arch-1, `-0\.0122 pp`\] "
            r"\+ labeled retired-`GATE-40` `3,072`-state counterfactual",
            cl_ev,
        )
        is not None,
        f"Changelog EV clause does not match canonical structure: {cl_ev!r}",
    )

    # Clause 4 (Scope tokens): complete anchored match with zero trailing adverse claims!
    require(
        re.fullmatch(
            r"`ΔK = -1`, `GY-038\.\.GY-040`, `GATE-46-FTO`, and `GATE-43` `Check D-1`/`D-2` amendments",
            cl_scope,
        )
        is not None,
        f"Changelog scope clause does not match canonical structure: {cl_scope!r}",
    )

    return {
        "parsed_json_key_count": len(parsed_map),
        "parsed_core_caveat_verified": True,
        "parsed_hero_tiles_count": len(tiles_found),
        "parsed_hero_title_subtitle_verified": True,
        "parsed_notes_bullets_count": len(notes_lines) - 1,
        "parsed_notes_canonical_verified": True,
        "parsed_starter_pack_bullets_count": len(starter_lines) - 1,
        "parsed_starter_pack_canonical_verified": True,
        "parsed_graveyard_card_spec_verified": True,
        "parsed_asset_scope_verified": True,
        "parsed_changelog_clause_count": len(clauses),
        "parsed_changelog_complete_sentence_verified": True,
        "parsed_changelog_semantics_verified": True,
        "parsed_json_sha256": hashlib.sha256(canonical_json_bytes(parsed_map)).hexdigest(),
    }


def verify_ast_hygiene(script_path: Path) -> dict[str, int]:
    raw_src = script_path.read_bytes()
    require(b"\r" not in raw_src, f"CR/CRLF line endings rejected in {script_path.name}")
    src = raw_src.decode("utf-8")
    tree = ast.parse(src, filename=script_path.name)
    assert_nodes = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
    bare_excepts = sum(1 for n in ast.walk(tree) if isinstance(n, ast.ExceptHandler) and n.type is None)
    unhooked_json_loads = 0
    for n in ast.walk(tree):
        if (
            isinstance(n, ast.Call)
            and isinstance(n.func, ast.Attribute)
            and n.func.attr == "loads"
            and isinstance(n.func.value, ast.Name)
            and n.func.value.id == "json"
        ):
            kw_names = {kw.arg for kw in n.keywords}
            if "object_pairs_hook" not in kw_names or "parse_constant" not in kw_names:
                unhooked_json_loads += 1
    imported_names: set[str] = set()
    for n in ast.walk(tree):
        if isinstance(n, ast.Import):
            for alias in n.names:
                imported_names.add(alias.name)
        elif isinstance(n, ast.ImportFrom) and n.module:
            imported_names.add(n.module)
    require(assert_nodes == 0, f"Forbidden AST assert nodes found: {assert_nodes}")
    require(bare_excepts == 0, f"Forbidden bare except handlers found: {bare_excepts}")
    require(unhooked_json_loads == 0, f"Forbidden unhooked json.loads AST calls found: {unhooked_json_loads}")
    require("temp" + "file" not in imported_names, "Zero-disk-I/O verifier forbids temp-file imports")
    require("import" + "lib" not in imported_names, "Zero-TOCTOU verifier forbids dynamic module loader imports")
    return {
        "ast_assert_nodes": assert_nodes,
        "ast_bare_except_nodes": bare_excepts,
        "ast_unhooked_json_loads_nodes": unhooked_json_loads,
    }


# ------------------------------------------------------------------
# Pure In-Memory Self-Tests (ZERO Disk Writes, ZERO Fake Test Doubles!)
# ------------------------------------------------------------------
def _put_vstore(vstore: dict[str, bytes], payload: Mapping[str, Any]) -> str:
    raw = (json.dumps(payload, indent=2, sort_keys=True) + "\n").encode("utf-8")
    digest = hashlib.sha256(raw).hexdigest()
    vstore[f"{digest}.json"] = raw
    return digest


def _put_raw_vstore(vstore: dict[str, bytes], raw: bytes) -> str:
    digest = hashlib.sha256(raw).hexdigest()
    vstore[f"{digest}.json"] = raw
    return digest


def _mk_matched_pilot_units(
    *,
    lot_a: str,
    lot_b: str,
    site_id: str,
    collagen_brush: Sequence[float],
    sma_brush: Sequence[float],
    sma_bare: Sequence[float],
    mvd_brush: Sequence[float],
    mvd_bare: Sequence[float],
    ret_brush: Sequence[float],
    delam_brush: Sequence[int],
    bare_lot_a: str = "BARE-CTRL-1",
    bare_lot_b: str = "BARE-CTRL-2",
) -> list[dict[str, Any]]:
    n = len(collagen_brush)
    half = n // 2
    rows: list[dict[str, Any]] = []
    for i in range(n):
        blk = f"BLK-{i + 1:02d}"
        bare_uid = f"BARE-U{i + 1:02d}"
        rows.append(
            {
                "unit_id": f"BRUSH-U{i + 1:02d}",
                "animal_id": f"ANIMAL-BRUSH-{i + 1:02d}",
                "arm": UNIT_ARM_BRUSH,
                "lot_id": lot_a if i < half else lot_b,
                "site_id": site_id,
                "cohort_block_id": blk,
                "matched_control_unit_id": bare_uid,
                "collagen_um": collagen_brush[i],
                "alpha_sma_area_pct": sma_brush[i],
                "perfused_mvd_mm2": mvd_brush[i],
                "retention_28d_pct": ret_brush[i],
                "delamination_events": delam_brush[i],
            }
        )
    for j in range(len(sma_bare)):
        blk = f"BLK-{j + 1:02d}"
        rows.append(
            {
                "unit_id": f"BARE-U{j + 1:02d}",
                "animal_id": f"ANIMAL-BARE-{j + 1:02d}",
                "arm": UNIT_ARM_BARE,
                "lot_id": bare_lot_a if j < half else bare_lot_b,
                "site_id": site_id,
                "cohort_block_id": blk,
                "collagen_um": 38.0 + (j % 4 - 1.5) * 0.4,
                "alpha_sma_area_pct": sma_bare[j],
                "perfused_mvd_mm2": mvd_bare[j],
            }
        )
    return rows


def _run_policy_self_tests(openislet_root: Optional[Path]) -> tuple[int, int]:
    """
    Runs 146 focused, zero-loophole pure in-memory adversarial self-tests (ZERO disk writes!):
      - Scale invariance & overflow-safety of approximate Welch-Fieller across 1e-200..1e+200 & 2^-30..2^30 (bounded & unbounded!)
      - Globally unique validated `animal_id` across ALL brush & bare rows (one animal per pouch; duplicate `animal_id` fails closed!)
      - Fixed-tested-lots inter-lot ANOVA homogeneity (raw unrounded p >= 0.10) & per-lot consistency outcome diagnostics: heterogeneous lots
        (10 vs 14 and 16 vs 20) BOTH fail closed to HOLD (neither passes nor unlocks fallback!)
      - Exact rational Fraction derived hard limits (beyond-float64 pore 16.99999999999999999 - 2*3.5 < 10,
        oxygen 14.999999999999999999 < 15, crosslinker 1e-30 != 0) & mandatory O2 check (uncoated 14 mmHg
        with tiny h=1e-10/ocr=1e-10 ALWAYS FAILS; valid low h/ocr outside continuum regime -> HOLD!)
      - Strict duplicate-key JSON rejection (`{"adjudicated_status": ..., "adjudicated_status": ...}`)
      - Exact same-article `min(po2_trace) == declared_worst_face` parity (`[18, 16]` vs `17.8` REJECTED;
        `[18, 17.8]` vs `17.8` PASSES; `[18, 12]` HARD BLOCKED)
      - Per-lot observed `lot_conditions` & 1-to-1 `matched_control_unit_id` / `cohort_block_id` binding
      - Consistent `bank_id` across candidate, comparator, fallback, archive, and `lot_lineage_bridge`
      - Mandatory canonical top-level `adjudicated_status` (nested `summary.status` -> HOLD)
      - Dual-arm lot integrity (`>= 2` lots & `>= 4` units/lot on BOTH brush & bare arms, disjoint lot IDs)
      - Exact Student-t incomplete-beta analytical accuracy (`df=1,2` down to `1e-12`, extreme `1e-300` -> FAIL)
      - Track-1-only `GATE-41` routing firewall, Design A/GY-040/GATE-42 hard blocks, & real SHA-256-pinned
        lexical-symlink-free live `GATE-41` loader verification (zero fake test doubles!).
    """
    vstore: dict[str, bytes] = {}
    site_a = "SITE-STAGE0-A"
    bank_y = "BANK-Y-V3-001"
    lot_b1, lot_b2, lot_fb = "LOT-ZWIT-2026-001", "LOT-ZWIT-2026-002", "LOT-DEUC-FB-2026-001"

    def _lot_conds_map(l1: str = lot_b1, l2: str = lot_b2, c1: str = "BARE-CTRL-1", c2: str = "BARE-CTRL-2") -> dict[str, Any]:
        brush_c = {
            "ocr_denominator": "PURE_ENDOCRINE_BASELINE",
            "measured_lot_ocr_pmol_min_ieq": Q_IEQ_PURE_PMOL_MIN,
            "bare_pore_aperture_um": 20.0,
            "brush_thickness_um": 3.0,
            "brush_d_rel": 0.80,
            "uncoated_stack_worst_face_po2_mmhg": 18.5,
            "measured_coated_worst_face_po2_mmhg": 17.8,
            "crosslinker_mass_pct": 0.0,
        }
        return {
            l1: dict(brush_c),
            l2: dict(brush_c),
            c1: {"bare_pore_aperture_um": 20.0},
            c2: {"bare_pore_aperture_um": 20.0},
        }

    pass_units = _mk_matched_pilot_units(
        lot_a=lot_b1,
        lot_b=lot_b2,
        site_id=site_a,
        collagen_brush=[9.2, 9.5, 9.8, 10.1, 9.4, 9.7, 10.0, 9.6],
        sma_brush=[3.1, 3.2, 3.0, 3.3, 3.1, 3.2, 3.0, 3.2],
        sma_bare=[10.2, 10.4, 9.9, 10.1, 10.3, 10.0, 10.2, 10.1],
        mvd_brush=[99.0, 101.0, 100.5, 98.5, 100.0, 101.5, 99.5, 100.2],
        mvd_bare=[100.0, 99.5, 100.5, 100.2, 99.8, 100.1, 99.9, 100.0],
        ret_brush=[92.0, 93.0, 91.5, 92.5, 93.2, 92.8, 91.9, 92.4],
        delam_brush=[0] * 8,
    )
    base_pass_art: dict[str, Any] = {
        "adjudicated_status": "PASS_NON_INFERIORITY",
        "product_id": "ISLET1_DESIGN_Y_V3",
        "route": "R3P",
        "bank_id": bank_y,
        "lot_id": lot_b1,
        "site_id": site_a,
        "comparator": "BARE_EPTFE_CONCURRENT",
        "independent_units_n": 8,
        "independent_lots_n": 2,
        "alpha_per_endpoint": 0.0125,
        "ocr_denominator": "PURE_ENDOCRINE_BASELINE",
        "measured_lot_ocr_pmol_min_ieq": Q_IEQ_PURE_PMOL_MIN,
        "bare_pore_aperture_um": 20.0,
        "brush_thickness_um": 3.0,
        "brush_d_rel": 0.80,
        "uncoated_stack_worst_face_po2_mmhg": 18.5,
        "measured_coated_worst_face_po2_mmhg": 17.8,
        "lot_conditions": _lot_conds_map(),
        "units": pass_units,
    }
    pass_sha = _put_vstore(vstore, base_pass_art)

    # Homogeneous per-lot decisive collagen FAIL (both Lot 1 & Lot 2 mean ~21.5 >> 15.0)
    fail_units = _mk_matched_pilot_units(
        lot_a=lot_b1,
        lot_b=lot_b2,
        site_id=site_a,
        collagen_brush=[21.0, 22.1, 20.8, 21.5, 22.3, 21.4, 20.9, 21.8],
        sma_brush=[4.5, 5.4, 4.7, 5.3, 4.8, 5.2, 4.9, 5.1],
        sma_bare=[10.0, 10.1, 9.9, 10.0, 10.2, 9.8, 10.0, 10.1],
        mvd_brush=[99.0, 101.0, 100.5, 98.5, 100.0, 101.5, 99.5, 100.2],
        mvd_bare=[100.0, 99.5, 100.5, 100.2, 99.8, 100.1, 99.9, 100.0],
        ret_brush=[92.0, 93.0, 91.5, 92.5, 93.2, 92.8, 91.9, 92.4],
        delam_brush=[0] * 8,
    )
    fail_art = copy.deepcopy(base_pass_art)
    fail_art["adjudicated_status"] = "CONFIRMED_FAIL_NON_INFERIORITY"
    fail_art["units"] = fail_units
    fail_sha = _put_vstore(vstore, fail_art)

    # Heterogeneous lots: Lot 1 mean 10 vs Lot 2 mean 14 (pooled U_bonf = 14.15 <= 15, MUST HOLD, NEVER PASS!)
    het_10_14_units = _mk_matched_pilot_units(
        lot_a=lot_b1, lot_b=lot_b2, site_id=site_a,
        collagen_brush=[9.8, 10.1, 9.9, 10.2, 13.8, 14.1, 13.9, 14.2],
        sma_brush=[3.1, 3.2, 3.0, 3.3, 3.1, 3.2, 3.0, 3.2],
        sma_bare=[10.2, 10.4, 9.9, 10.1, 10.3, 10.0, 10.2, 10.1],
        mvd_brush=[99.0, 101.0, 100.5, 98.5, 100.0, 101.5, 99.5, 100.2],
        mvd_bare=[100.0, 99.5, 100.5, 100.2, 99.8, 100.1, 99.9, 100.0],
        ret_brush=[92.0, 93.0, 91.5, 92.5, 93.2, 92.8, 91.9, 92.4],
        delam_brush=[0] * 8,
    )
    het_10_14_art = copy.deepcopy(base_pass_art)
    het_10_14_art["adjudicated_status"] = "INCONCLUSIVE"
    het_10_14_art["units"] = het_10_14_units
    het_10_14_sha = _put_vstore(vstore, het_10_14_art)

    # Heterogeneous lots: Lot 1 mean 16 vs Lot 2 mean 20 (pooled L_bonf = 15.85 > 15, MUST HOLD, NEVER UNLOCK FALLBACK!)
    het_16_20_units = _mk_matched_pilot_units(
        lot_a=lot_b1, lot_b=lot_b2, site_id=site_a,
        collagen_brush=[15.8, 16.1, 15.9, 16.2, 19.8, 20.1, 19.9, 20.2],
        sma_brush=[3.1, 3.2, 3.0, 3.3, 3.1, 3.2, 3.0, 3.2],
        sma_bare=[10.2, 10.4, 9.9, 10.1, 10.3, 10.0, 10.2, 10.1],
        mvd_brush=[99.0, 101.0, 100.5, 98.5, 100.0, 101.5, 99.5, 100.2],
        mvd_bare=[100.0, 99.5, 100.5, 100.2, 99.8, 100.1, 99.9, 100.0],
        ret_brush=[92.0, 93.0, 91.5, 92.5, 93.2, 92.8, 91.9, 92.4],
        delam_brush=[0] * 8,
    )
    het_16_20_art = copy.deepcopy(base_pass_art)
    het_16_20_art["adjudicated_status"] = "INCONCLUSIVE"
    het_16_20_art["units"] = het_16_20_units
    het_16_20_sha = _put_vstore(vstore, het_16_20_art)

    het_16_20_claim_fail = copy.deepcopy(het_16_20_art)
    het_16_20_claim_fail["adjudicated_status"] = "CONFIRMED_FAIL_NON_INFERIORITY"
    het_16_20_claim_fail_sha = _put_vstore(vstore, het_16_20_claim_fail)

    # Duplicate-key JSON archive (strict object_pairs_hook rejection)
    dup_json_raw = (
        json.dumps(base_pass_art, indent=2, sort_keys=True).replace(
            '"adjudicated_status": "PASS_NON_INFERIORITY",',
            '"adjudicated_status": "INCONCLUSIVE",\n  "adjudicated_status": "PASS_NON_INFERIORITY",',
        )
        + "\n"
    ).encode("utf-8")
    dup_json_sha = _put_raw_vstore(vstore, dup_json_raw)

    # Beyond-float64 exact rational pore violation: 16.99999999999999999 - 2*3.5 < 10.0
    exact_pore_base = copy.deepcopy(base_pass_art)
    exact_pore_base["brush_thickness_um"] = 3.5
    exact_pore_base["bare_pore_aperture_um"] = 17.0
    exact_pore_base["lot_conditions"][lot_b1]["brush_thickness_um"] = 3.5
    exact_pore_base["lot_conditions"][lot_b1]["bare_pore_aperture_um"] = 17.0
    exact_pore_raw = (
        json.dumps(exact_pore_base, indent=2, sort_keys=True).replace('"bare_pore_aperture_um": 17.0', '"bare_pore_aperture_um": 16.99999999999999999')
        + "\n"
    ).encode("utf-8")
    exact_pore_sha = _put_raw_vstore(vstore, exact_pore_raw)

    # Beyond-float64 oxygen 14.999999999999999999 & 1e-30 crosslinker
    exact_o2_raw = (json.dumps(base_pass_art, indent=2, sort_keys=True).replace("17.8", "14.999999999999999999") + "\n").encode("utf-8")
    exact_o2_sha = _put_raw_vstore(vstore, exact_o2_raw)
    exact_xl_raw = (json.dumps(base_pass_art, indent=2, sort_keys=True).replace('"crosslinker_mass_pct": 0.0', '"crosslinker_mass_pct": 1e-30') + "\n").encode("utf-8")
    exact_xl_sha = _put_raw_vstore(vstore, exact_xl_raw)

    # Same-article po2_trace agreement: [18, 16] vs 17.8 REJECTED; [18, 17.8] vs 17.8 PASSES; [18, 12] HARD BLOCK!
    tr_mismatch_art = copy.deepcopy(base_pass_art)
    tr_mismatch_art["po2_trace"] = {"po2_mmhg": [18.0, 16.0]}
    tr_mismatch_sha = _put_vstore(vstore, tr_mismatch_art)

    tr_match_art = copy.deepcopy(base_pass_art)
    tr_match_art["po2_trace"] = {"po2_mmhg": [18.0, 17.8]}
    tr_match_sha = _put_vstore(vstore, tr_match_art)

    tr_low12_art = copy.deepcopy(base_pass_art)
    tr_low12_art["po2_trace"] = {"po2_mmhg": [18.0, 12.0]}
    tr_low12_sha = _put_vstore(vstore, tr_low12_art)

    wf_12_art = copy.deepcopy(base_pass_art)
    wf_12_art["worst_face_o2_mmhg"] = 12.0
    wf_12_sha = _put_vstore(vstore, wf_12_art)

    # Missing per-lot conditions & missing/duplicate matched control
    no_lot_cond_art = {k: v for k, v in base_pass_art.items() if k != "lot_conditions"}
    no_lot_cond_sha = _put_vstore(vstore, no_lot_cond_art)
    no_lot_cond_inc_art = {**no_lot_cond_art, "adjudicated_status": "INCONCLUSIVE"}
    no_lot_cond_inc_sha = _put_vstore(vstore, no_lot_cond_inc_art)

    no_ctrl_art = copy.deepcopy(base_pass_art)
    del no_ctrl_art["units"][0]["matched_control_unit_id"]
    no_ctrl_sha = _put_vstore(vstore, no_ctrl_art)

    dup_ctrl_art = copy.deepcopy(base_pass_art)
    dup_ctrl_art["units"][1]["matched_control_unit_id"] = dup_ctrl_art["units"][0]["matched_control_unit_id"]
    dup_ctrl_sha = _put_vstore(vstore, dup_ctrl_art)

    # Missing canonical top-level adjudicated_status with summary.status alias
    no_top_status_art = {k: v for k, v in base_pass_art.items() if k != "adjudicated_status"}
    no_top_status_art["summary"] = {"status": "PASS_NON_INFERIORITY"}
    no_top_status_sha = _put_vstore(vstore, no_top_status_art)

    # Single-lot bare comparator & 7/1 brush split & shared lot ID
    one_bare_lot_units = _mk_matched_pilot_units(
        lot_a=lot_b1, lot_b=lot_b2, site_id=site_a,
        collagen_brush=[9.2, 9.5, 9.8, 10.1, 9.4, 9.7, 10.0, 9.6],
        sma_brush=[3.1, 3.2, 3.0, 3.3, 3.1, 3.2, 3.0, 3.2],
        sma_bare=[10.2, 10.4, 9.9, 10.1, 10.3, 10.0, 10.2, 10.1],
        mvd_brush=[99.0, 101.0, 100.5, 98.5, 100.0, 101.5, 99.5, 100.2],
        mvd_bare=[100.0, 99.5, 100.5, 100.2, 99.8, 100.1, 99.9, 100.0],
        ret_brush=[92.0, 93.0, 91.5, 92.5, 93.2, 92.8, 91.9, 92.4],
        delam_brush=[0] * 8,
        bare_lot_a="BARE-ONLY-1", bare_lot_b="BARE-ONLY-1",
    )
    one_bare_art = copy.deepcopy(base_pass_art)
    one_bare_art["lot_conditions"] = _lot_conds_map(c1="BARE-ONLY-1", c2="BARE-ONLY-1")
    one_bare_art["units"] = one_bare_lot_units
    one_bare_sha = _put_vstore(vstore, one_bare_art)

    shared_lot_art = copy.deepcopy(base_pass_art)
    shared_lot_art["units"] = _mk_matched_pilot_units(
        lot_a=lot_b1, lot_b=lot_b2, site_id=site_a,
        collagen_brush=[9.2, 9.5, 9.8, 10.1, 9.4, 9.7, 10.0, 9.6],
        sma_brush=[3.1, 3.2, 3.0, 3.3, 3.1, 3.2, 3.0, 3.2],
        sma_bare=[10.2, 10.4, 9.9, 10.1, 10.3, 10.0, 10.2, 10.1],
        mvd_brush=[99.0, 101.0, 100.5, 98.5, 100.0, 101.5, 99.5, 100.2],
        mvd_bare=[100.0, 99.5, 100.5, 100.2, 99.8, 100.1, 99.9, 100.0],
        ret_brush=[92.0, 93.0, 91.5, 92.5, 93.2, 92.8, 91.9, 92.4],
        delam_brush=[0] * 8,
        bare_lot_a=lot_b1, bare_lot_b="BARE-CTRL-2",
    )
    shared_lot_sha = _put_vstore(vstore, shared_lot_art)

    # Skewed alpha-SMA (arith 0.505 > 0.50 while geom < 0.15 -> MUST NOT PASS!)
    skew_sma_art = copy.deepcopy(base_pass_art)
    skew_sma_art["units"] = _mk_matched_pilot_units(
        lot_a=lot_b1, lot_b=lot_b2, site_id=site_a,
        collagen_brush=[9.2, 9.5, 9.8, 10.1, 9.4, 9.7, 10.0, 9.6],
        sma_brush=[0.5, 0.5, 0.5, 18.7, 0.5, 0.5, 0.5, 18.7],
        sma_bare=[10.0, 10.1, 9.9, 10.0, 10.0, 10.1, 9.9, 10.0],
        mvd_brush=[99.0, 101.0, 100.5, 98.5, 100.0, 101.5, 99.5, 100.2],
        mvd_bare=[100.0, 99.5, 100.5, 100.2, 99.8, 100.1, 99.9, 100.0],
        ret_brush=[92.0, 93.0, 91.5, 92.5, 93.2, 92.8, 91.9, 92.4],
        delam_brush=[0] * 8,
    )
    skew_sma_sha = _put_vstore(vstore, skew_sma_art)

    # Scale-invariant unbounded Welch-Fieller denominator (unscaled AND rescaled by 1e-9 BOTH -> HOLD!)
    unb_sma_bare = [0.2, 0.2, 0.2, 40.0, 0.2, 0.2, 0.2, 40.0]
    unb_sma_brush = [1.9, 2.0, 1.9, 2.0, 1.9, 2.0, 1.9, 2.0]
    unb_art = copy.deepcopy(base_pass_art)
    unb_art["adjudicated_status"] = "INCONCLUSIVE"
    unb_art["units"] = _mk_matched_pilot_units(
        lot_a=lot_b1, lot_b=lot_b2, site_id=site_a,
        collagen_brush=[9.2, 9.5, 9.8, 10.1, 9.4, 9.7, 10.0, 9.6],
        sma_brush=unb_sma_brush,
        sma_bare=unb_sma_bare,
        mvd_brush=[99.0, 101.0, 100.5, 98.5, 100.0, 101.5, 99.5, 100.2],
        mvd_bare=[100.0, 99.5, 100.5, 100.2, 99.8, 100.1, 99.9, 100.0],
        ret_brush=[92.0, 93.0, 91.5, 92.5, 93.2, 92.8, 91.9, 92.4],
        delam_brush=[0] * 8,
    )
    unb_sha = _put_vstore(vstore, unb_art)

    unb_scaled_art = copy.deepcopy(unb_art)
    for u in unb_scaled_art["units"]:
        u["alpha_sma_area_pct"] = u["alpha_sma_area_pct"] * 1e-9
    unb_scaled_sha = _put_vstore(vstore, unb_scaled_art)

    # Extreme alpha = 1e-300 -> structured FAIL (zero uncaught exception!)
    ext_alpha_art = copy.deepcopy(base_pass_art)
    ext_alpha_art["alpha_per_endpoint"] = 1e-300
    ext_alpha_sha = _put_vstore(vstore, ext_alpha_art)

    # Reversed declared interval [0.32, 0.30] -> INTEGRITY_CONTRADICTION_REJECT
    rev_ci_art = copy.deepcopy(base_pass_art)
    rev_ci_art["co_primary_endpoints"] = {"alpha_sma_ratio": {"l_bonf": 0.32, "u_bonf": 0.30}}
    rev_ci_sha = _put_vstore(vstore, rev_ci_art)

    # Physically impossible bare pore aperture (1e50 um) across brush + matched bare controls -> HARD FAIL
    giant_pore_art = copy.deepcopy(base_pass_art)
    giant_pore_art["bare_pore_aperture_um"] = 1e50
    for lk in giant_pore_art["lot_conditions"]:
        giant_pore_art["lot_conditions"][lk]["bare_pore_aperture_um"] = 1e50
    giant_pore_sha = _put_vstore(vstore, giant_pore_art)

    # Contradictory ocr_denominator basis on same tested lot (candidate PURE_ENDOCRINE_BASELINE vs lot_conditions WHOLE_PREP)
    denom_mismatch_pass_art = copy.deepcopy(base_pass_art)
    denom_mismatch_pass_art["lot_conditions"][lot_b1]["ocr_denominator"] = "WHOLE_PREP"
    denom_mismatch_pass_sha = _put_vstore(vstore, denom_mismatch_pass_art)

    denom_mismatch_fail_art = copy.deepcopy(fail_art)
    denom_mismatch_fail_art["lot_conditions"][lot_b1]["ocr_denominator"] = "WHOLE_PREP"
    denom_mismatch_fail_sha = _put_vstore(vstore, denom_mismatch_fail_art)

    # Extra 9th unmatched bare-control row (breaks strict 1-to-1 bijection -> INTEGRITY_CONTRADICTION_REJECT!)
    extra_bare_art = copy.deepcopy(base_pass_art)
    extra_bare_art["units"].append(
        {
            "unit_id": "BARE-UNMATCHED-EXTRA-9",
            "animal_id": "ANIMAL-BARE-EXTRA-09",
            "arm": "BARE_EPTFE_CONCURRENT",
            "lot_id": "BARE-CTRL-2",
            "site_id": site_a,
            "cohort_block_id": "BLK-EXTRA-9",
            "collagen_um": 24.0,
            "alpha_sma_area_pct": 10.1,
            "perfused_mvd_mm2": 135.0,
        }
    )
    extra_bare_sha = _put_vstore(vstore, extra_bare_art)

    # Repeated animal_id across all 16 rows -> INTEGRITY_CONTRADICTION_REJECT (BLOCK_PRIMARY_BRUSH_DUPLICATE_ANIMAL_ID)!
    dup_animal_all16_art = copy.deepcopy(base_pass_art)
    for u in dup_animal_all16_art["units"]:
        u["animal_id"] = "ANIMAL-SHARED-001"
    dup_animal_all16_sha = _put_vstore(vstore, dup_animal_all16_art)

    # Cross-arm reused animal_id (1 brush unit + 1 bare control share the same animal) -> FAIL!
    dup_animal_xarm_art = copy.deepcopy(base_pass_art)
    dup_animal_xarm_art["units"][8]["animal_id"] = dup_animal_xarm_art["units"][0]["animal_id"]
    dup_animal_xarm_sha = _put_vstore(vstore, dup_animal_xarm_art)

    # Missing animal_id on honest INCONCLUSIVE archive -> HOLD!
    missing_animal_inc_art = copy.deepcopy(base_pass_art)
    missing_animal_inc_art["adjudicated_status"] = "INCONCLUSIVE"
    del missing_animal_inc_art["units"][0]["animal_id"]
    missing_animal_inc_sha = _put_vstore(vstore, missing_animal_inc_art)

    # Conflicting subject_id alias vs animal_id -> INTEGRITY_CONTRADICTION_REJECT!
    conflict_alias_art = copy.deepcopy(base_pass_art)
    conflict_alias_art["units"][0]["subject_id"] = "SUBJECT-DIFFERENT-99"
    conflict_alias_sha = _put_vstore(vstore, conflict_alias_art)

    # Extreme tiny positive assay measurement (1e-200) -> clean typed HOLD (ZERO OverflowError!)
    tiny_1e200_art = copy.deepcopy(base_pass_art)
    tiny_1e200_art["units"][8]["alpha_sma_area_pct"] = 1e-200
    tiny_1e200_sha = _put_vstore(vstore, tiny_1e200_art)

    # Exact-Decimal sub-float64 reportable floor violation: 9.999999999999999999999999999e-13 < 1e-12 -> HOLD!
    sub_b64_floor_art = copy.deepcopy(base_pass_art)
    sub_b64_floor_art["units"][8]["alpha_sma_area_pct"] = 1.23456789
    sub_b64_floor_raw = (
        json.dumps(sub_b64_floor_art, indent=2, sort_keys=True).replace("1.23456789", "9.999999999999999999999999999e-13") + "\n"
    ).encode("utf-8")
    sub_b64_floor_sha = _put_raw_vstore(vstore, sub_b64_floor_raw)

    # Explicit-null optional identity alias (subject_id: null) -> INTEGRITY_CONTRADICTION_REJECT!
    null_alias_art = copy.deepcopy(base_pass_art)
    null_alias_art["units"][0]["subject_id"] = None
    null_alias_sha = _put_vstore(vstore, null_alias_art)

    # Raw unrounded homogeneity p = 0.09999966 < 0.10 while round(p, 6) == 0.100000 -> MUST HOLD (and FAIL if claimed PASS)!
    edge_p_units = _mk_matched_pilot_units(
        lot_a=lot_b1,
        lot_b=lot_b2,
        site_id=site_a,
        collagen_brush=[9.0, 9.2, 9.4, 9.6, 9.354775, 9.554775, 9.754775, 9.954775],
        sma_brush=[3.1, 3.2, 3.0, 3.3, 3.1, 3.2, 3.0, 3.2],
        sma_bare=[10.2, 10.4, 9.9, 10.1, 10.3, 10.0, 10.2, 10.1],
        mvd_brush=[99.0, 101.0, 100.5, 98.5, 100.0, 101.5, 99.5, 100.2],
        mvd_bare=[100.0, 99.5, 100.5, 100.2, 99.8, 100.1, 99.9, 100.0],
        ret_brush=[92.0, 93.0, 91.5, 92.5, 93.2, 92.8, 91.9, 92.4],
        delam_brush=[0] * 8,
    )
    edge_p_inc_art = copy.deepcopy(base_pass_art)
    edge_p_inc_art["adjudicated_status"] = "INCONCLUSIVE"
    edge_p_inc_art["units"] = edge_p_units
    edge_p_inc_sha = _put_vstore(vstore, edge_p_inc_art)

    edge_p_pass_art = copy.deepcopy(base_pass_art)
    edge_p_pass_art["units"] = edge_p_units
    edge_p_pass_sha = _put_vstore(vstore, edge_p_pass_art)

    # Mixed-endpoint Track-1 fallback fixture:
    # Homogeneous, per-lot decisive collagen FAIL (20.9125-22.0375 um vs 15 um cutoff on BOTH lots)
    # paired with +10 perfused vessels/mm^2 on Lot 2 only (MVD between-lot heterogeneity p < 1e-4).
    # Precedence 3 vs 4: once hard spec/integrity/completeness checks pass, the homogeneous decisive
    # biological failure MUST yield CONFIRMED_FAIL_NON_INFERIORITY & partial fallback eligibility
    # while preserving the separate MVD heterogeneity hold as an explicit diagnostic field!
    mixed_ep_fail_units = _mk_matched_pilot_units(
        lot_a=lot_b1,
        lot_b=lot_b2,
        site_id=site_a,
        collagen_brush=[20.9125, 21.2875, 21.6625, 22.0375, 20.9125, 21.2875, 21.6625, 22.0375],
        sma_brush=[4.5, 5.4, 4.7, 5.3, 4.8, 5.2, 4.9, 5.1],
        sma_bare=[10.0, 10.1, 9.9, 10.0, 10.2, 9.8, 10.0, 10.1],
        mvd_brush=[99.0, 101.0, 100.5, 98.5, 110.0, 111.5, 109.5, 110.2],
        mvd_bare=[100.0, 99.5, 100.5, 100.2, 99.8, 100.1, 99.9, 100.0],
        ret_brush=[92.0, 93.0, 91.5, 92.5, 93.2, 92.8, 91.9, 92.4],
        delam_brush=[0] * 8,
    )
    mixed_ep_fail_art = copy.deepcopy(fail_art)
    mixed_ep_fail_art["adjudicated_status"] = "CONFIRMED_FAIL_NON_INFERIORITY"
    mixed_ep_fail_art["units"] = mixed_ep_fail_units
    mixed_ep_fail_sha = _put_vstore(vstore, mixed_ep_fail_art)

    # Header-prerequisite omissions on mixed-endpoint failure fixture: truthful INCONCLUSIVE -> clean HOLD!
    # Dishonest CONFIRMED_FAIL_NON_INFERIORITY -> FAIL/INTEGRITY_CONTRADICTION_REJECT!
    mixed_no_po2_inc_art = {k: v for k, v in mixed_ep_fail_art.items() if k != "measured_coated_worst_face_po2_mmhg"}
    mixed_no_po2_inc_art["adjudicated_status"] = "INCONCLUSIVE"
    mixed_no_po2_inc_sha = _put_vstore(vstore, mixed_no_po2_inc_art)

    mixed_no_po2_claim_fail_art = {k: v for k, v in mixed_ep_fail_art.items() if k != "measured_coated_worst_face_po2_mmhg"}
    mixed_no_po2_claim_fail_art["adjudicated_status"] = "CONFIRMED_FAIL_NON_INFERIORITY"
    mixed_no_po2_claim_fail_sha = _put_vstore(vstore, mixed_no_po2_claim_fail_art)

    mixed_no_units_n_inc_art = {k: v for k, v in mixed_ep_fail_art.items() if k != "independent_units_n"}
    mixed_no_units_n_inc_art["adjudicated_status"] = "INCONCLUSIVE"
    mixed_no_units_n_inc_sha = _put_vstore(vstore, mixed_no_units_n_inc_art)

    # Decisive homogeneous collagen FAIL paired with homogeneous bounded-CI MVD straddle (~[0.806, 0.931] crossing 0.90)
    # and passing alpha-SMA: MUST yield partial fallback eligibility AND surface MVD CI straddle in diagnostic!
    bounded_straddle_units = _mk_matched_pilot_units(
        lot_a=lot_b1,
        lot_b=lot_b2,
        site_id=site_a,
        collagen_brush=[20.9125, 21.2875, 21.6625, 22.0375, 20.9125, 21.2875, 21.6625, 22.0375],
        sma_brush=[3.1, 3.2, 3.0, 3.3, 3.1, 3.2, 3.0, 3.2],
        sma_bare=[10.2, 10.4, 9.9, 10.1, 10.3, 10.0, 10.2, 10.1],
        mvd_brush=[81.0, 92.5, 84.0, 90.0, 81.5, 92.0, 83.5, 90.5],
        mvd_bare=[100.0, 99.5, 100.5, 100.2, 99.8, 100.1, 99.9, 100.0],
        ret_brush=[92.0, 93.0, 91.5, 92.5, 93.2, 92.8, 91.9, 92.4],
        delam_brush=[0] * 8,
    )
    bounded_straddle_art = copy.deepcopy(fail_art)
    bounded_straddle_art["adjudicated_status"] = "CONFIRMED_FAIL_NON_INFERIORITY"
    bounded_straddle_art["units"] = bounded_straddle_units
    bounded_straddle_sha = _put_vstore(vstore, bounded_straddle_art)

    # Evidence-completeness hold MUST STILL block fallback even when collagen decisively fails!
    fail_missing_lot_cond_art = {k: v for k, v in fail_art.items() if k != "lot_conditions"}
    fail_missing_lot_cond_art["adjudicated_status"] = "INCONCLUSIVE"
    fail_missing_lot_cond_sha = _put_vstore(vstore, fail_missing_lot_cond_art)

    # Omitted cohort_block_id on brush OR bare row + honest INCONCLUSIVE -> clean HOLD (zero false unmatched/count FAIL!)
    # Present conflicting cohort_block_id on matched pair -> FAIL/INTEGRITY_CONTRADICTION_REJECT!
    missing_brush_blk_art = copy.deepcopy(fail_art)
    missing_brush_blk_art["adjudicated_status"] = "INCONCLUSIVE"
    del missing_brush_blk_art["units"][0]["cohort_block_id"]
    missing_brush_blk_sha = _put_vstore(vstore, missing_brush_blk_art)

    missing_bare_blk_art = copy.deepcopy(fail_art)
    missing_bare_blk_art["adjudicated_status"] = "INCONCLUSIVE"
    for u in missing_bare_blk_art["units"]:
        if u["arm"] == "BARE_EPTFE_CONCURRENT":
            del u["cohort_block_id"]
            break
    missing_bare_blk_sha = _put_vstore(vstore, missing_bare_blk_art)

    conflict_blk_art = copy.deepcopy(base_pass_art)
    for u in conflict_blk_art["units"]:
        if u["arm"] == "BARE_EPTFE_CONCURRENT":
            u["cohort_block_id"] = "BLK-CONFLICT-99"
            break
    conflict_blk_sha = _put_vstore(vstore, conflict_blk_art)

    # Fully observed 8+8 archive with 17.8 mmHg coated pO2, honest INCONCLUSIVE when candidate omits coated pO2 -> clean HOLD!
    complete_inc_pass_art = copy.deepcopy(base_pass_art)
    complete_inc_pass_art["adjudicated_status"] = "INCONCLUSIVE"
    complete_inc_pass_sha = _put_vstore(vstore, complete_inc_pass_art)

    # Absent archive site_id + honest INCONCLUSIVE -> clean HOLD; present conflicting site_id -> FAIL!
    missing_arch_site_art = {k: v for k, v in base_pass_art.items() if k != "site_id"}
    missing_arch_site_art["adjudicated_status"] = "INCONCLUSIVE"
    missing_arch_site_sha = _put_vstore(vstore, missing_arch_site_art)

    wrong_arch_site_art = copy.deepcopy(base_pass_art)
    wrong_arch_site_art["site_id"] = "SITE-WRONG-99"
    wrong_arch_site_sha = _put_vstore(vstore, wrong_arch_site_art)

    # Systemic identity & completeness regression fixtures (unknown-arm, cross-lot, nested evidence)
    # 1) Brush-failure archive omitting bank_id + honest INCONCLUSIVE -> clean HOLD (no false bridge conflict!)
    missing_bank_fail_inc_art = {k: v for k, v in fail_art.items() if k != "bank_id"}
    missing_bank_fail_inc_art["adjudicated_status"] = "INCONCLUSIVE"
    missing_bank_fail_inc_sha = _put_vstore(vstore, missing_bank_fail_inc_art)

    # 2) Unit-level omitted lot_id or collagen_um on bare OR brush unit + honest INCONCLUSIVE -> clean HOLD (no row-drop false conflict!)
    missing_bare_lot_art = copy.deepcopy(fail_art)
    missing_bare_lot_art["adjudicated_status"] = "INCONCLUSIVE"
    for u in missing_bare_lot_art["units"]:
        if u["arm"] == "BARE_EPTFE_CONCURRENT":
            del u["lot_id"]
            break
    missing_bare_lot_sha = _put_vstore(vstore, missing_bare_lot_art)

    missing_bare_col_art = copy.deepcopy(fail_art)
    missing_bare_col_art["adjudicated_status"] = "INCONCLUSIVE"
    for u in missing_bare_col_art["units"]:
        if u["arm"] == "BARE_EPTFE_CONCURRENT":
            del u["collagen_um"]
            break
    missing_bare_col_sha = _put_vstore(vstore, missing_bare_col_art)

    missing_brush_col_art = copy.deepcopy(base_pass_art)
    missing_brush_col_art["adjudicated_status"] = "INCONCLUSIVE"
    del missing_brush_col_art["units"][0]["collagen_um"]
    missing_brush_col_sha = _put_vstore(vstore, missing_brush_col_art)

    # 3) Conflicting lot_conditions[lot_b1].bank_id on BOTH primary (T19) and fallback (T40) -> INTEGRITY_CONTRADICTION_REJECT!
    #    Matching lot_conditions[lot_b1].bank_id -> PASS; explicit null bank_id + honest INCONCLUSIVE -> clean HOLD!
    conflict_lot_bank_pass_art = copy.deepcopy(base_pass_art)
    conflict_lot_bank_pass_art["lot_conditions"][lot_b1]["bank_id"] = "BANK-CONFLICT-777"
    conflict_lot_bank_pass_sha = _put_vstore(vstore, conflict_lot_bank_pass_art)

    conflict_lot_bank_fail_art = copy.deepcopy(fail_art)
    conflict_lot_bank_fail_art["lot_conditions"][lot_b1]["bank_id"] = "BANK-CONFLICT-777"
    conflict_lot_bank_fail_sha = _put_vstore(vstore, conflict_lot_bank_fail_art)

    match_lot_bank_pass_art = copy.deepcopy(base_pass_art)
    match_lot_bank_pass_art["lot_conditions"][lot_b1]["bank_id"] = bank_y
    match_lot_bank_pass_sha = _put_vstore(vstore, match_lot_bank_pass_art)

    null_lot_bank_inc_art = copy.deepcopy(base_pass_art)
    null_lot_bank_inc_art["adjudicated_status"] = "INCONCLUSIVE"
    null_lot_bank_inc_art["lot_conditions"][lot_b1]["bank_id"] = None
    null_lot_bank_inc_sha = _put_vstore(vstore, null_lot_bank_inc_art)

    # Regression fixtures for unknown-arm pairing, direct declared-count precedence, unit-level physical binding, and nested fallback oxygen hard-FAIL:
    # 1) Missing unit arm label (brush & bare) + honest INCONCLUSIVE -> clean HOLD (no false unmatched/count FAIL!)
    missing_brush_arm_art = copy.deepcopy(fail_art)
    missing_brush_arm_art["adjudicated_status"] = "INCONCLUSIVE"
    del missing_brush_arm_art["units"][0]["arm"]
    missing_brush_arm_sha = _put_vstore(vstore, missing_brush_arm_art)

    missing_bare_arm_art = copy.deepcopy(base_pass_art)
    missing_bare_arm_art["adjudicated_status"] = "INCONCLUSIVE"
    for u in missing_bare_arm_art["units"]:
        if u["arm"] == "BARE_EPTFE_CONCURRENT":
            del u["arm"]
            break
    missing_bare_arm_sha = _put_vstore(vstore, missing_bare_arm_art)

    # 2) Contradictory archive (3) vs caller (2) declared lots when 1 brush unit omits lot_id (observed range [2, 3]) -> FAIL!
    contradict_lots_3v2_art = copy.deepcopy(base_pass_art)
    contradict_lots_3v2_art["adjudicated_status"] = "INCONCLUSIVE"
    contradict_lots_3v2_art["independent_lots_n"] = 3
    del contradict_lots_3v2_art["units"][0]["lot_id"]
    contradict_lots_3v2_sha = _put_vstore(vstore, contradict_lots_3v2_art)

    # 3) Unit-level physical/oxygen/denominator conflicts against owning lot (BOTH primary & fallback!) + matching positive control
    u_prim_denom_art = copy.deepcopy(base_pass_art)
    u_prim_denom_art["units"][0]["ocr_denominator"] = "WHOLE_PREP"
    u_prim_denom_sha = _put_vstore(vstore, u_prim_denom_art)

    u_prim_pore3_art = copy.deepcopy(base_pass_art)
    u_prim_pore3_art["units"][0]["bare_pore_aperture_um"] = 3.0
    u_prim_pore3_sha = _put_vstore(vstore, u_prim_pore3_art)

    u_prim_po2_15p1_art = copy.deepcopy(base_pass_art)
    u_prim_po2_15p1_art["units"][0]["measured_coated_worst_face_po2_mmhg"] = 15.1
    u_prim_po2_15p1_sha = _put_vstore(vstore, u_prim_po2_15p1_art)

    u_fb_denom_art = copy.deepcopy(fail_art)
    u_fb_denom_art["units"][0]["ocr_denominator_mode"] = "WHOLE_PREP"
    u_fb_denom_sha = _put_vstore(vstore, u_fb_denom_art)

    u_fb_pore3_art = copy.deepcopy(fail_art)
    u_fb_pore3_art["units"][0]["bare_pore_um"] = 3.0
    u_fb_pore3_sha = _put_vstore(vstore, u_fb_pore3_art)

    u_fb_po2_15p1_art = copy.deepcopy(fail_art)
    u_fb_po2_15p1_art["units"][0]["coated_worst_face_po2_mmhg"] = 15.1
    u_fb_po2_15p1_sha = _put_vstore(vstore, u_fb_po2_15p1_art)

    u_prim_match_phys_art = copy.deepcopy(base_pass_art)
    u_prim_match_phys_art["units"][0]["ocr_denominator"] = "PURE_ENDOCRINE_BASELINE"
    u_prim_match_phys_art["units"][0]["bare_pore_aperture_um"] = 20.0
    u_prim_match_phys_art["units"][0]["measured_coated_worst_face_po2_mmhg"] = 17.8
    u_prim_match_phys_sha = _put_vstore(vstore, u_prim_match_phys_art)

    # 4) Confirmed bare unit exact geometry invariants (d_pore_net_um == bare_pore_um, h_weq_um == 0, brush_thickness_um == 0)
    bare_prim_net11_art = copy.deepcopy(base_pass_art)
    bare_prim_net11_art["units"][8]["d_pore_net_um"] = 11.0
    bare_prim_net11_sha = _put_vstore(vstore, bare_prim_net11_art)

    bare_prim_hweq3_art = copy.deepcopy(base_pass_art)
    bare_prim_hweq3_art["units"][8]["h_weq_um"] = 3.0
    bare_prim_hweq3_sha = _put_vstore(vstore, bare_prim_hweq3_art)

    bare_fb_net11_art = copy.deepcopy(fail_art)
    bare_fb_net11_art["units"][8]["d_pore_net_um"] = 11.0
    bare_fb_net11_sha = _put_vstore(vstore, bare_fb_net11_art)

    bare_fb_hweq3_art = copy.deepcopy(fail_art)
    bare_fb_hweq3_art["units"][8]["h_weq_um"] = 3.0
    bare_fb_hweq3_sha = _put_vstore(vstore, bare_fb_hweq3_art)

    bare_prim_exact_ok_art = copy.deepcopy(base_pass_art)
    bare_prim_exact_ok_art["units"][8].update(
        {
            "bare_pore_aperture_um": 20.0,
            "d_pore_net_um": 20.0,
            "brush_thickness_um": 0.0,
            "h_weq_um": 0.0,
            "crosslinker_mass_pct": 0.0,
        }
    )
    bare_prim_exact_ok_sha = _put_vstore(vstore, bare_prim_exact_ok_art)

    # 5) Unknown-arm (omitted arm) role-independent checks: bare-like 0 thickness/h_weq -> clean HOLD; impossible -0.1 -> FAIL
    unk_bare_zero_art = copy.deepcopy(base_pass_art)
    unk_bare_zero_art["adjudicated_status"] = "INCONCLUSIVE"
    unk_bare_zero_art["units"][8].update({"brush_thickness_um": 0.0, "h_weq_um": 0.0, "d_pore_net_um": 20.0})
    del unk_bare_zero_art["units"][8]["arm"]
    unk_bare_zero_sha = _put_vstore(vstore, unk_bare_zero_art)

    unk_impossible_neg_art = copy.deepcopy(base_pass_art)
    unk_impossible_neg_art["adjudicated_status"] = "INCONCLUSIVE"
    unk_impossible_neg_art["units"][8]["brush_thickness_um"] = -0.1
    del unk_impossible_neg_art["units"][8]["arm"]
    unk_impossible_neg_sha = _put_vstore(vstore, unk_impossible_neg_art)

    # 6) Exact unit-level O2 trace minimum parity (zero 1e-4 slack): 17.8 vs [18, 17.80001] -> FAIL; [18, 17.8] -> PASS
    u_trace_drift_art = copy.deepcopy(base_pass_art)
    u_trace_drift_art["units"][0]["measured_coated_worst_face_po2_mmhg"] = 17.8
    u_trace_drift_art["units"][0]["po2_trace_mmhg"] = [18.0, 17.80001]
    u_trace_drift_sha = _put_vstore(vstore, u_trace_drift_art)

    u_trace_exact_art = copy.deepcopy(base_pass_art)
    u_trace_exact_art["units"][0]["measured_coated_worst_face_po2_mmhg"] = 17.8
    u_trace_exact_art["units"][0]["po2_trace_mmhg"] = [18.0, 17.8]
    u_trace_exact_sha = _put_vstore(vstore, u_trace_exact_art)

    # 7) Confirmed BRUSH unit physical-geometry bounds & owning-lot reconciliation (primary & fallback)
    brush_prim_barelike_art = copy.deepcopy(base_pass_art)
    brush_prim_barelike_art["units"][0].update({"brush_thickness_um": 0.0, "h_weq_um": 0.0, "d_pore_net_um": 20.0})
    brush_prim_barelike_sha = _put_vstore(vstore, brush_prim_barelike_art)

    brush_fb_barelike_art = copy.deepcopy(fail_art)
    brush_fb_barelike_art["units"][0].update({"brush_thickness_um": 0.0, "h_weq_um": 0.0, "d_pore_net_um": 20.0})
    brush_fb_barelike_sha = _put_vstore(vstore, brush_fb_barelike_art)

    brush_prim_h0_art = copy.deepcopy(base_pass_art)
    brush_prim_h0_art["units"][0]["brush_thickness_um"] = 0.0
    brush_prim_h0_sha = _put_vstore(vstore, brush_prim_h0_art)

    brush_prim_drel85_art = copy.deepcopy(base_pass_art)
    brush_prim_drel85_art["units"][0]["brush_d_rel"] = 0.85
    brush_prim_drel85_sha = _put_vstore(vstore, brush_prim_drel85_art)

    brush_prim_net20_art = copy.deepcopy(base_pass_art)
    brush_prim_net20_art["units"][0]["d_pore_net_um"] = 20.0
    brush_prim_net20_sha = _put_vstore(vstore, brush_prim_net20_art)

    brush_prim_hweq2_art = copy.deepcopy(base_pass_art)
    brush_prim_hweq2_art["units"][0]["h_weq_um"] = 2.0
    brush_prim_hweq2_sha = _put_vstore(vstore, brush_prim_hweq2_art)

    brush_fb_drel85_art = copy.deepcopy(fail_art)
    brush_fb_drel85_art["units"][0]["brush_d_rel"] = 0.85
    brush_fb_drel85_sha = _put_vstore(vstore, brush_fb_drel85_art)

    brush_fb_net20_art = copy.deepcopy(fail_art)
    brush_fb_net20_art["units"][0]["d_pore_net_um"] = 20.0
    brush_fb_net20_sha = _put_vstore(vstore, brush_fb_net20_art)

    brush_fb_hweq2_art = copy.deepcopy(fail_art)
    brush_fb_hweq2_art["units"][0]["h_weq_um"] = 2.0
    brush_fb_hweq2_sha = _put_vstore(vstore, brush_fb_hweq2_art)

    brush_prim_exact_ok_art = copy.deepcopy(base_pass_art)
    brush_prim_exact_ok_art["units"][0].update(
        {
            "bare_pore_aperture_um": 20.0,
            "brush_thickness_um": 3.0,
            "brush_d_rel": 0.80,
            "d_pore_net_um": 14.0,
            "h_weq_um": 3.75,
            "crosslinker_mass_pct": 0.0,
        }
    )
    brush_prim_exact_ok_sha = _put_vstore(vstore, brush_prim_exact_ok_art)

    # Valid bridge & GATE-41 archive
    def _mk_bridge(art_sha: str, bank: str = bank_y) -> dict[str, Any]:
        b = {
            "product_id": "ISLET1_DESIGN_Y_V3",
            "route": "R3P",
            "bank_id": bank,
            "triggering_brush_lot_id": lot_b1,
            "fallback_article_lot_id": lot_fb,
            "triggering_brush_ni_artifact_sha256": art_sha,
        }
        return {**b, "bridge_artifact_sha256": _put_vstore(vstore, b)}

    g41_arch_y = {
        "phase": "EXACT_PRODUCT",
        "product_id": "ISLET1_DESIGN_Y_V3",
        "route_id": "R3P",
        "bank_id": bank_y,
        "lot_id": lot_fb,
        "receipt_stages": list(CANONICAL_GATE41_9_RECEIPT_CHAIN),
    }
    g41_arch_y_sha = _put_vstore(vstore, g41_arch_y)
    g41_arch_b0b_low_sha = _put_vstore(vstore, {**g41_arch_y, "b0b_evidence": {"worst_face_o2_mmhg": 36.0}})
    # GATE-41 archive omitting ONLY bank_id: normoxic B-0b=44 -> clean HOLD; hypoxic B-0b=36 -> HARD FAIL!
    g41_arch_no_bank_b0b44_sha = _put_vstore(
        vstore,
        {k: v for k, v in g41_arch_y.items() if k != "bank_id"} | {"b0b_evidence": {"worst_face_o2_mmhg": 44.0}},
    )
    g41_arch_no_bank_b0b36_sha = _put_vstore(
        vstore,
        {k: v for k, v in g41_arch_y.items() if k != "bank_id"} | {"b0b_evidence": {"worst_face_o2_mmhg": 36.0}},
    )
    # Canonically bound nested owner receipts (complete product_id, route_id, lot_id, bank_id tuple) when top-level
    # duplicate header field (route_id or product_id) is omitted: hypoxic -> HARD FAIL; normoxic -> clean HOLD!
    canon_b0b_36 = {"product_id": "ISLET1_DESIGN_Y_V3", "route_id": "R3P", "lot_id": lot_fb, "bank_id": bank_y, "worst_face_o2_mmhg": 36.0}
    canon_b0b_44 = {"product_id": "ISLET1_DESIGN_Y_V3", "route_id": "R3P", "lot_id": lot_fb, "bank_id": bank_y, "worst_face_o2_mmhg": 44.0}
    canon_b3_14p5 = {"product_id": "ISLET1_DESIGN_Y_V3", "route_id": "R3P", "lot_id": lot_fb, "bank_id": bank_y, "cluster_surface_po2_mmhg": 14.5}
    g41_arch_no_route_canon_b0b36_sha = _put_vstore(
        vstore, {k: v for k, v in g41_arch_y.items() if k != "route_id"} | {"b0b_evidence": canon_b0b_36}
    )
    g41_arch_no_prod_canon_b0b36_sha = _put_vstore(
        vstore, {k: v for k, v in g41_arch_y.items() if k != "product_id"} | {"b0b_evidence": canon_b0b_36}
    )
    g41_arch_no_route_canon_b0b44_sha = _put_vstore(
        vstore, {k: v for k, v in g41_arch_y.items() if k != "route_id"} | {"b0b_evidence": canon_b0b_44}
    )
    g41_arch_no_route_canon_b3_14p5_sha = _put_vstore(
        vstore, {k: v for k, v in g41_arch_y.items() if k != "route_id"} | {"b3_evidence": canon_b3_14p5}
    )
    # Stage-preserving generic collections, deeper nested arrays, & dual-specimen OCR records inside GATE-41 archives
    canon_b0b_stage_44 = {"stage": "B-0b", **canon_b0b_44}
    canon_b0b_stage_36 = {"stage": "B-0b", **canon_b0b_36}
    g41_arch_coll_b0b44_sha = _put_vstore(vstore, {**g41_arch_y, "receipts": [canon_b0b_stage_44]})
    g41_arch_no_route_deep_b0b36_sha = _put_vstore(
        vstore, {k: v for k, v in g41_arch_y.items() if k != "route_id"} | {"receipts": [[canon_b0b_stage_36]]}
    )
    g41_arch_no_route_deep_b0b44_sha = _put_vstore(
        vstore, {k: v for k, v in g41_arch_y.items() if k != "route_id"} | {"receipts": [[canon_b0b_stage_44]]}
    )
    g41_arch_dual_ocr_sha = _put_vstore(
        vstore,
        {
            **g41_arch_y,
            "b0b_evidence": {**canon_b0b_stage_44, "coating_thickness_um": 3.5},
            "b3_evidence": {
                "stage": "B-3",
                "product_id": "ISLET1_DESIGN_Y_V3",
                "route_id": "R3P",
                "lot_id": lot_fb,
                "bank_id": bank_y,
                "readout2_evidence": {
                    "gate_resp1_ocr_pmol_min_ieq": 3.45,
                    "gate_resp1_whole_prep_ocr_record": {
                        "specimen_id": f"SPEC-WP-B3B-{lot_fb}",
                        "lot_id": lot_fb,
                        "ocr_pmol_min_ieq": 3.45,
                    },
                    "gate_resp1_pure_endocrine_ocr_record": {
                        "specimen_id": f"SPEC-PE-B3B-{lot_fb}",
                        "lot_id": lot_fb,
                        "ocr_pmol_min_ieq": 3.15,
                    },
                    "cluster_surface_o2_and_morphometry_record": {
                        "lot_id": lot_fb,
                        "cluster_surface_po2_mmhg": 18.4,
                    },
                },
            },
        },
    )
    g41_arch_same_spec_ocr_conflict_sha = _put_vstore(
        vstore,
        {
            **g41_arch_y,
            "b3_evidence": {
                "stage": "B-3",
                "readout2_evidence": {
                    "gate_resp1_whole_prep_ocr_record": {
                        "specimen_id": f"SPEC-WP-B3B-{lot_fb}",
                        "lot_id": lot_fb,
                        "ocr_pmol_min_ieq": 3.45,
                        "ocr_ieq": 3.15,
                    }
                },
            },
        },
    )
    # Unlinked GATE-41 archive (missing lot_id) even with B-0b = 36 mmHg MUST stay on HOLD when bridge omitted!
    g41_arch_unlinked_b0b_low_sha = _put_vstore(
        vstore,
        {k: v for k, v in g41_arch_y.items() if k != "lot_id"} | {"b0b_evidence": {"worst_face_o2_mmhg": 36.0}},
    )
    # Distinct typed O2 roles (B-0b=44.0, B-3 cluster_surface=18.4, fallback whole-article=17.5) MUST NOT conflict!
    g41_arch_typed_o2_sha = _put_vstore(
        vstore,
        {
            **g41_arch_y,
            "b0b_evidence": {"worst_face_o2_mmhg": 44.0},
            "b3_evidence": {
                "readout2_evidence": {
                    "cluster_surface_o2_and_morphometry_record": {"cluster_surface_po2_mmhg": 18.4}
                }
            },
        },
    )
    # B-3 cluster-surface O2 < 15.0 mmHg STILL hard-blocks!
    g41_arch_b3_low_o2_raw = (
        json.dumps(
            {
                **g41_arch_y,
                "b0b_evidence": {"worst_face_o2_mmhg": 44.0},
                "b3_evidence": {
                    "readout2_evidence": {
                        "cluster_surface_o2_and_morphometry_record": {"cluster_surface_po2_mmhg": 18.4}
                    }
                },
            },
            indent=2,
            sort_keys=True,
        ).replace("18.4", "14.999999999999999999")
        + "\n"
    ).encode("utf-8")
    g41_arch_b3_low_o2_sha = _put_raw_vstore(vstore, g41_arch_b3_low_o2_raw)
    # Same-role whole-article coated worst-face O2 conflict (16.0 vs fallback_article 17.5) STILL fails closed!
    g41_arch_same_role_conflict_sha = _put_vstore(
        vstore,
        {
            **g41_arch_y,
            "b0b_evidence": {"worst_face_o2_mmhg": 44.0},
            "measured_coated_worst_face_po2_mmhg": 16.0,
        },
    )

    clean_screen: dict[str, Any] = {
        "track": "Track-1",
        "product_id": "ISLET1_DESIGN_Y_V3",
        "route": "R3P",
        "bank_id": bank_y,
        "lot_id": lot_b1,
        "site_id": site_a,
        "design_a_exposed": False,
        "uses_tmtd_1p5mm_spheres": False,
        "uses_crosslinked_zwit_hydrogel": False,
        "uses_structural_zwit_fibers": False,
        "exterior_grafted_on_standard_struts": True,
        "zero_crosslinker_verified": True,
        "brush_thickness_um": 3.0,
        "brush_d_rel": 0.80,
        "bare_pore_aperture_um": 20.0,
        "ocr_denominator": "PURE_ENDOCRINE_BASELINE",
        "measured_lot_ocr_pmol_min_ieq": Q_IEQ_PURE_PMOL_MIN,
        "uncoated_stack_worst_face_po2_mmhg": 18.5,
        "uses_pirfenidone_gate40": False,
        "uses_gate41_deucravacitinib": False,
        "passive_brush_stage0_failed": False,
        "gate42_co_stacked": False,
        "design_d_h2": 0.93,
        "design_d_dc2u": 0.0,
        "uses_open_sink_il18bp_depot": False,
        "uses_pan_allele_n4_shield": False,
        "uses_systemic_nk_checkpoint_mab": False,
    }
    valid_pass_ref = {
        "status": "PASS_NON_INFERIORITY",
        "product_id": "ISLET1_DESIGN_Y_V3",
        "route": "R3P",
        "lot_id": lot_b1,
        "site_id": site_a,
        "comparator": "BARE_EPTFE_CONCURRENT",
        "independent_units_n": 8,
        "independent_lots_n": 2,
        "evidence_artifact_sha256": pass_sha,
    }
    valid_fail_ref = {**valid_pass_ref, "status": "CONFIRMED_FAIL_NON_INFERIORITY", "evidence_artifact_sha256": fail_sha}

    valid_comp_y = {
        "product_id": "ISLET1_DESIGN_Y_V3", "route": "R3P", "bank_id": bank_y, "lot_id": lot_b1, "site_id": site_a,
        "bare_pore_aperture_um": 20.0, "brush_thickness_um": 3.0, "brush_d_rel": 0.80,
        "ocr_denominator": "PURE_ENDOCRINE_BASELINE", "measured_lot_ocr_pmol_min_ieq": Q_IEQ_PURE_PMOL_MIN,
        "uncoated_stack_worst_face_po2_mmhg": 18.5, "measured_coated_worst_face_po2_mmhg": 17.8,
    }
    valid_fb_y = {
        "product_id": "ISLET1_DESIGN_Y_V3", "route": "R3P", "bank_id": bank_y, "lot_id": lot_fb, "site_id": site_a,
        "bare_pore_aperture_um": 20.0, "ocr_denominator": "PURE_ENDOCRINE_BASELINE",
        "measured_lot_ocr_pmol_min_ieq": Q_IEQ_PURE_PMOL_MIN,
        "uncoated_stack_worst_face_po2_mmhg": 18.5, "measured_coated_worst_face_po2_mmhg": 17.5,
    }
    valid_g41_elig: dict[str, Any] = {
        "track": "Track-1", "product_id": "ISLET1_DESIGN_Y_V3", "route": "R3P", "bank_id": bank_y,
        "lot_id": lot_fb, "site_id": site_a, "design_a_exposed": False, "uses_tmtd_1p5mm_spheres": False,
        "uses_crosslinked_zwit_hydrogel": False, "uses_structural_zwit_fibers": False,
        "exterior_grafted_on_standard_struts": True, "zero_crosslinker_verified": True,
        "uses_pirfenidone_gate40": False, "uses_gate41_deucravacitinib": True,
        "passive_brush_stage0_failed": True, "gate42_co_stacked": False,
        "design_d_h2": 0.93, "design_d_dc2u": 0.0, "uses_open_sink_il18bp_depot": False,
        "uses_pan_allele_n4_shield": False, "uses_systemic_nk_checkpoint_mab": False,
        "failed_primary_comparator_article": dict(valid_comp_y),
        "fallback_article": dict(valid_fb_y),
        "brush_ni_adjudication": dict(valid_fail_ref),
        "gate41_delegated_receipts": list(CANONICAL_GATE41_9_RECEIPT_CHAIN),
        "lot_lineage_bridge": _mk_bridge(fail_sha),
    }

    # Direct mathematical self-tests (T01-T04): scale invariance + exact Student-t df=1,2 + child escape
    # T01: Scale invariance of approximate Welch-Fieller across 2^-30, 1.0, 2^30 AND 1e-9, 1.0, 1e+9 (bounded & unbounded!)
    bx_base = [3.1, 3.2, 3.0, 3.3, 3.1, 3.2, 3.0, 3.2]
    by_base = [10.2, 10.4, 9.9, 10.1, 10.3, 10.0, 10.2, 10.1]
    ref_ci = _approx_welch_fieller_ratio_bonf_ci(bx_base, by_base, 0.0125)
    for sc in (2.0**-30, 2.0**30):
        sc_ci = _approx_welch_fieller_ratio_bonf_ci([v * sc for v in bx_base], [v * sc for v in by_base], 0.0125)
        require(sc_ci == ref_ci, f"Welch-Fieller not bit-identical under power-of-2 rescale {sc}: {sc_ci} vs {ref_ci}")
    for sc in (1e-9, 1e9):
        sc_ci = _approx_welch_fieller_ratio_bonf_ci([v * sc for v in bx_base], [v * sc for v in by_base], 0.0125)
        require(
            sc_ci[3] is True and ref_ci[0] is not None and sc_ci[0] is not None and ref_ci[1] is not None and sc_ci[1] is not None
            and abs(sc_ci[0] - ref_ci[0]) <= 1e-12 and abs(sc_ci[1] - ref_ci[1]) <= 1e-12,
            f"Welch-Fieller drifted under 10^+-9 rescale {sc}: {sc_ci} vs {ref_ci}",
        )
    # Unbounded ratio must STAY unbounded across 1e-9, 1.0, 1e+9!
    for sc in (1e-9, 1.0, 1e9):
        u_ci = _approx_welch_fieller_ratio_bonf_ci([v * sc for v in unb_sma_brush], [v * sc for v in unb_sma_bare], 0.0125)
        require(u_ci[3] is False and u_ci[0] is None and u_ci[1] is None, f"Unbounded Welch-Fieller lost scale invariance at {sc}: {u_ci}")

    # Overflow-safe direct Welch-Fieller check on extreme 1e-200 vs 1.0 and 1e+200 vs 1e-200 (ZERO OverflowError!)
    ext_lo, ext_hi, ext_r, ext_ok = _approx_welch_fieller_ratio_bonf_ci(bx_base, [v * 1e-200 for v in by_base], 0.0125)
    require(ext_ok and ext_lo is not None and ext_hi is not None and math.isfinite(ext_r) and math.isfinite(ext_hi), f"Extreme 1e-200 Welch-Fieller failed: {(ext_lo, ext_hi, ext_r, ext_ok)}")
    ovf_lo, ovf_hi, ovf_r, ovf_ok = _approx_welch_fieller_ratio_bonf_ci([v * 1e200 for v in bx_base], [v * 1e-200 for v in by_base], 0.0125)
    require(ovf_ok is False and ovf_lo is None and ovf_hi is None and math.isfinite(ovf_r), f"Non-finite ratio did not fail closed cleanly: {(ovf_lo, ovf_hi, ovf_r, ovf_ok)}")

    # T02: Exact regularized incomplete-beta Student-t accuracy vs analytical df=1,2 down to alpha=1e-12
    for a_val in (0.05, 0.0125, 1e-6, 1e-12):
        exact_df1 = 1.0 / math.tan(math.pi * a_val)
        got_df1 = student_t_critical_alpha(1.0, a_val)
        require(abs(got_df1 - exact_df1) / exact_df1 <= 1e-12, f"Student-t df=1 miss at {a_val}")
        u = 1.0 - 2.0 * a_val
        exact_df2 = math.sqrt(2.0 * u * u / (4.0 * a_val * (1.0 - a_val)))
        got_df2 = student_t_critical_alpha(2.0, a_val)
        require(abs(got_df2 - exact_df2) / exact_df2 <= 1e-12, f"Student-t df=2 miss at {a_val}")

    # T03: _resolve_contained_child rejects parent-escape segment
    esc_caught = False
    try:
        _resolve_contained_child(STAGING_DIR, "..", "phase1_megawave_receipt.json")
    except RuntimeError as exc:
        esc_caught = "UNCONTAINED_OR_SYMLINK_TARGET_REJECTED" in str(exc)
    require(esc_caught, "Contained child resolver failed to reject parent-escape segment")

    # T04: Unverified openislet_root fails closed on SHA-256 pin check
    bogus_res = evaluate_iip0072_policy(
        {**valid_g41_elig, "gate41_archive_artifact_sha256": g41_arch_y_sha},
        virtual_store=vstore,
        openislet_root=STAGING_DIR,
    )
    require(
        bogus_res["outcome"] == "FAIL"
        and bogus_res["qualification_authorized"] is False
        and "BLOCK_UNVERIFIED_LIVE_GATE41_EVALUATOR_SHA256" in bogus_res["reasons"],
        f"Unverified openislet_root was not blocked: {bogus_res}",
    )

    # Optional real live GATE-41 delegation checks when --openislet-root provided (negative incomplete + genuine owner-valid positive dual-OCR!)
    if openislet_root is not None:
        live_res = evaluate_iip0072_policy(
            {**valid_g41_elig, "gate41_archive_artifact_sha256": g41_arch_y_sha},
            virtual_store=vstore,
            openislet_root=openislet_root,
        )
        require(
            live_res["outcome"] == "FAIL"
            and live_res["qualification_authorized"] is False
            and live_res["fallback_activated"] is False
            and "BLOCK_CANONICAL_GATE41_ADJUDICATOR_FAIL" in live_res["reasons"],
            f"Live pinned GATE-41 evaluator failed to reject incomplete archive: {live_res}",
        )
        # Construct genuine live-owner-valid EXACT_PRODUCT GATE-41 archive (dual whole-prep 3.45 & pure-endocrine 3.15 OCR!)
        w7_mod = _load_live_wave7_module(openislet_root)
        _w7_sign = w7_mod._sign_receipt
        _w7_cjson = w7_mod.canonical_json_bytes
        _w7_sha = w7_mod.sha256_bytes
        _py, _by, _ly, _ry = "ISLET1_DESIGN_Y_V3", bank_y, lot_fb, "R3P"
        _coat_b = w7_mod._mk_r8_coating("DEUC-R3P")
        _bv_b = _coat_b["matched_blank_vehicle_lot_id"]
        _b0a_su = ["SAFE-U1", "SAFE-U2", "SAFE-U3", "SAFE-U4", "SAFE-U5", "SAFE-U6"]
        _b0a_eu = ["EFF-U1", "EFF-U2", "EFF-U3", "EFF-U4", "EFF-U5", "EFF-U6"]
        _b0a_d6 = (-0.38, -0.20, -0.06, 0.06, 0.20, 0.38)

        def _mk_live_b0a_raw(pcts: Sequence[float], vid: str, base_v: float, *, is_inhib: bool = False) -> dict[str, Any]:
            vehs = [round(base_v * (1.0 + 0.01 * (j - 2.5)), 4) for j in range(len(pcts))]
            trs = [
                round(vehs[j] * ((1.0 - float(pcts[j]) / 100.0) if is_inhib else (float(pcts[j]) / 100.0)), 4)
                for j in range(len(pcts))
            ]
            return {"vehicle_record_id": vid, "treated": trs, "vehicle": vehs}

        _b0a_s_reps = [
            {
                "unit_ids": _b0a_su,
                "matched_vehicle_record_id": f"B0A-VEH-CONC-{idx_b}",
                "sprouting_pct": [round(s + d, 2) for d in _b0a_d6],
                "nkg2a_pct": [round(n + d, 2) for d in _b0a_d6],
                "cd94_pct": [round(c + d, 2) for d in _b0a_d6],
                "il10_retention_pct": [round(il + d, 2) for d in _b0a_d6],
                "raw_unit_measurements": {
                    "sprouting_pct": _mk_live_b0a_raw([round(s + d, 2) for d in _b0a_d6], f"B0A-VEH-CONC-{idx_b}", 400.0),
                    "nkg2a_pct": _mk_live_b0a_raw([round(n + d, 2) for d in _b0a_d6], f"B0A-VEH-CONC-{idx_b}", 12000.0),
                    "cd94_pct": _mk_live_b0a_raw([round(c + d, 2) for d in _b0a_d6], f"B0A-VEH-CONC-{idx_b}", 9500.0),
                    "il10_retention_pct": _mk_live_b0a_raw([round(il + d, 2) for d in _b0a_d6], f"B0A-VEH-CONC-{idx_b}", 850.0),
                },
            }
            for idx_b, (s, n, c, il) in enumerate(
                zip(
                    [100.0, 99.0, 98.0, 97.0, 95.0, 93.0, 82.0, 65.0],
                    [100.0, 99.0, 98.0, 96.0, 94.0, 91.0, 78.0, 60.0],
                    [100.0, 99.0, 97.0, 96.0, 94.0, 90.0, 76.0, 58.0],
                    [100.0, 98.0, 96.0, 94.0, 90.0, 86.0, 70.0, 50.0],
                )
            )
        ]
        _b0a_eb = [0.0, 24.0, 50.0, 72.0, 86.0, 93.0, 97.0, 98.5]
        _b0a_en = [0.0, 23.0, 49.0, 70.0, 85.0, 92.5, 96.5, 98.2]
        _b0a_ei = [0.0, 22.0, 48.0, 68.0, 84.0, 92.0, 96.0, 98.0]
        _b0a_e_reps = [
            {
                "unit_ids": _b0a_eu,
                "matched_vehicle_record_id": f"B0A-EFF-VEH-CONC-{idx_e}",
                "beta_cytokine_protection_pct": [round(eb_v + d, 2) for d in _b0a_d6],
                "nk_cytokine_suppression_pct": [round(en_v + d, 2) for d in _b0a_d6],
                "iec_ibmir_marker_suppression_pct": [round(ei_v + d, 2) for d in _b0a_d6],
                "raw_unit_measurements": {
                    "beta_cytokine_protection_pct": _mk_live_b0a_raw([round(eb_v + d, 2) for d in _b0a_d6], f"B0A-EFF-VEH-CONC-{idx_e}", 100.0, is_inhib=True),
                    "nk_cytokine_suppression_pct": _mk_live_b0a_raw([round(en_v + d, 2) for d in _b0a_d6], f"B0A-EFF-VEH-CONC-{idx_e}", 500.0, is_inhib=True),
                    "iec_ibmir_marker_suppression_pct": _mk_live_b0a_raw([round(ei_v + d, 2) for d in _b0a_d6], f"B0A-EFF-VEH-CONC-{idx_e}", 250.0, is_inhib=True),
                },
            }
            for idx_e, (eb_v, en_v, ei_v) in enumerate(zip(_b0a_eb, _b0a_en, _b0a_ei))
        ]
        _b0a_an = _w7_sign(
            {
                "analysis_method": "SIMULTANEOUS_BONFERRONI_GRID_BRACKET_STUDENT_T",
                "efficacy_combination_rule": "CONJUNCTIVE_MAX_EC50_U95_ACROSS_ALL_3_ENDPOINTS",
                "efficacy_endpoints_tested": ["beta_cytokine_protection_pct", "iec_ibmir_marker_suppression_pct", "nk_cytokine_suppression_pct"],
                "efficacy_unit_ids": _b0a_eu,
                "safety_unit_ids": _b0a_su,
                "raw_efficacy_replicates_sha256": _w7_sha(_w7_cjson(_b0a_e_reps)),
                "raw_safety_replicates_sha256": _w7_sha(_w7_cjson(_b0a_s_reps)),
                "analysis_record_sha256": "a" * 64,
                "ec50_eff_u95_free_nM": 6.0,
                "c_safe_max_bench_l95_free_nM": 25.0,
            }
        )
        _b0a_ok = _w7_sign(
            {
                "stage": "B-0a", "verdict": "PASS", "evidence_scope": "route_free",
                "recorded_at_utc": "2026-08-01T08:00:00Z", "endpoints_bracketed": True, "analysis_record_sha256": "a" * 64,
                "lloq_parent_by_matrix_nM": {"low_serum_media": 0.05, "human_serum_100pct": 0.05, "whole_blood": 0.05},
                "lloq_bmt_by_matrix_nM": {"low_serum_media": 0.05, "human_serum_100pct": 0.05, "whole_blood": 0.05},
                "fu_parent_by_matrix": {"low_serum_media": 0.85, "human_serum_100pct": 0.14, "whole_blood": 0.11},
                "fu_bmt_by_matrix": {"low_serum_media": 0.86, "human_serum_100pct": 0.15, "whole_blood": 0.12},
                "tested_free_conc_grid_nM": [0.0, 1.0, 3.0, 6.0, 12.0, 25.0, 50.0, 100.0],
                "efficacy_inhibition_pct_grid": list(_b0a_ei), "efficacy_beta_protection_pct_grid": list(_b0a_eb),
                "efficacy_nk_suppression_pct_grid": list(_b0a_en), "efficacy_iec_ibmir_pct_grid": list(_b0a_ei),
                "safety_sprouting_pct_grid": [100.0, 99.0, 98.0, 97.0, 95.0, 93.0, 82.0, 65.0],
                "safety_nkg2a_pct_grid": [100.0, 99.0, 98.0, 96.0, 94.0, 91.0, 78.0, 60.0],
                "safety_cd94_pct_grid": [100.0, 99.0, 97.0, 96.0, 94.0, 90.0, 76.0, 58.0],
                "safety_il10_retention_pct_grid": [100.0, 98.0, 96.0, 94.0, 90.0, 86.0, 70.0, 50.0],
                "safety_replicates_by_conc": _b0a_s_reps, "efficacy_replicates_by_conc": _b0a_e_reps,
                "b0a_analysis_receipt": _b0a_an, "ec50_eff_u95_free_nM": 6.0, "c_safe_max_bench_l95_free_nM": 25.0,
            }
        )
        _pk_body = {
            "b0a_receipt_sha256": _b0a_ok["receipt_sha256"], "pk_model_protocol_sha256": "c" * 64,
            "modeled_day1_burst_pct": 14.0, "modeled_days0_10_parent_l95_free_nM": 7.2,
            "modeled_days0_21_combined_peak_u95_free_nM": 19.5, "modeled_systemic_combined_cmax_u95_total_nM": 0.12,
            "alpha_conc": 0.025, "alpha_fu_parent": 0.0125, "alpha_fu_bmt": 0.0125,
            "used_marginal_u95_sum": False, "lloq_censoring_allocated": True,
        }
        _b0b_y = _w7_sign(
            {
                "stage": "B-0b", "verdict": "PASS", "product_id": _py, "bank_id": _by, "lot_id": _ly, "route_id": _ry,
                "evidence_scope": "bench_unedited", "recorded_at_utc": "2026-08-05T09:00:00Z",
                "parent_receipt_sha256": _b0a_ok["receipt_sha256"], **_coat_b,
                "coating_thickness_um": 3.5, "worst_face_o2_mmhg": 44.0,
                "local_ph_min": 7.32, "local_ph_max": 7.40, "mass_balance_margin_verified": True,
                "route_clearance_l_per_day": 6.0, "target_total_conc_nM": 50.0, "active_duration_days": 10.0,
                "loaded_api_mass_mg": 2.0, "usable_recovery_fraction": 0.80,
                "provisional_pk_model_receipt": {**_pk_body, "model_receipt_sha256": _w7_sha(_w7_cjson(_pk_body))},
            }
        )
        _b2b_tps = w7_mod._mk_r8_b2b_replicates()["timepoint_replicate_records"]

        def _mk_live_b12_lg(stg: str) -> list[dict[str, Any]]:
            out_lg: list[dict[str, Any]] = []
            for _tr in _b2b_tps:
                _is_b2 = abs(float(_tr["hour_h"]) - 2.0) <= 1e-6
                if (stg == "B-2" and not _is_b2) or (stg == "B-1" and _is_b2):
                    continue
                for _ri_l, _sid_l in enumerate(_tr["source_sample_ids"]):
                    _buid_l = str(_tr["biological_unit_ids"][_ri_l]).strip().upper()
                    _ro = {
                        "sample_id": str(_sid_l).strip().upper(), "hour_h": float(_tr["hour_h"]),
                        "assay_matrix": "human_serum_100pct", "recirc_assay_matrix": "human_serum_100pct",
                        "biological_unit_id": _buid_l,
                        "local_parent_total_nM": float(_tr["local_parent_total_replicates_nM"][_ri_l]), "local_parent_blq": bool(_tr["local_parent_blq_flags"][_ri_l]),
                        "local_bmt_total_nM": float(_tr["local_bmt_total_replicates_nM"][_ri_l]), "local_bmt_blq": bool(_tr["local_bmt_blq_flags"][_ri_l]),
                        "recirc_bmt_total_nM": float(_tr["recirc_bmt_total_replicates_nM"][_ri_l]), "recirc_bmt_blq": bool(_tr["recirc_bmt_blq_flags"][_ri_l]),
                        "systemic_parent_total_nM": float(_tr["systemic_parent_total_replicates_nM"][_ri_l]), "systemic_parent_blq": bool(_tr["systemic_parent_blq_flags"][_ri_l]),
                        "systemic_bmt_total_nM": float(_tr["systemic_bmt_total_replicates_nM"][_ri_l]), "systemic_bmt_blq": bool(_tr["systemic_bmt_blq_flags"][_ri_l]),
                    }
                    out_lg.append(
                        {
                            "sample_id": _sid_l, "hour_h": float(_tr["hour_h"]), "source_stage": stg,
                            "assay_matrix": "human_serum_100pct", "recirc_assay_matrix": "human_serum_100pct",
                            "biological_unit_id": _buid_l, "raw_analytical_row_sha256": _w7_sha(_w7_cjson(_ro)),
                        }
                    )
            return out_lg

        _b1_y = _w7_sign(
            {
                "stage": "B-1", "verdict": "PASS", "product_id": _py, "bank_id": _by, "lot_id": _ly, "route_id": _ry,
                "evidence_scope": "bench_unedited", "elution_started_at_utc": "2026-08-06T09:00:00Z",
                "recorded_at_utc": "2026-08-28T09:00:00Z", "parent_receipt_sha256": _b0b_y["receipt_sha256"], **_coat_b,
                "day1_burst_pct": 14.0, "day21_effluent_total_nM": 3.5, "day21_effluent_free_nM": 0.45,
                "day21_depot_depletion_pct": 91.0, "day21_elution_verified": True, "terminal_mass_recovery_pct": 97.0,
                "analytical_sample_ledger": _mk_live_b12_lg("B-1"),
            }
        )
        _b2_y = _w7_sign(
            {
                "stage": "B-2", "verdict": "PASS", "product_id": _py, "bank_id": _by, "lot_id": _ly, "route_id": _ry,
                "evidence_scope": "bench_unedited", "recorded_at_utc": "2026-09-05T10:00:00Z",
                "parent_receipt_sha256": _b1_y["receipt_sha256"], **_coat_b,
                "enrolled_donors_n": 6, "excluded_invalid_donors_n": 0, "invalid_donor_exclusion_log": [],
                "donor_records": w7_mod._mk_r8_b2_donors(), "analytical_sample_ledger": _mk_live_b12_lg("B-2"),
                "iec_sprouting_pct_ctrl": 95.0, "iec_birc5_viability_pct": 94.0,
                "iec_txnip_fold": 1.10, "iec_ros_fold": 1.05, "iec_cd274_pct_ctrl": 92.0,
                "iec_hlae_pct_ctrl": 93.0, "iec_pgf_pct_ctrl": 91.0, "iec_c3_fold_vs_ctrl": 1.08,
            }
        )
        _b2bb_y = _w7_sign(
            {
                "stage": "B-2b-bench", "verdict": "PASS", "product_id": _py, "bank_id": _by, "lot_id": _ly, "route_id": _ry,
                "evidence_scope": "bench_unedited", "recorded_at_utc": "2026-09-12T10:00:00Z",
                "parent_receipt_sha256": _b2_y["receipt_sha256"],
                "prerequisite_receipt_sha256s": {"B-1": _b1_y["receipt_sha256"], "B-2": _b2_y["receipt_sha256"]}, **_coat_b,
                "used_marginal_u95_sum": False, "alpha_conc": 0.025, "alpha_fu_parent": 0.0125, "alpha_fu_bmt": 0.0125,
                "u95_joint_peak_free_nM": 20.8, "days0_10_parent_lower_free_nM": 7.0,
                **w7_mod._mk_r8_b2b_replicates(),
                "c_bmt_local_total_u_alloc_nM": 0.04, "c_bmt_local_free_u_alloc_nM": 0.02,
                "c_bmt_recirc_total_u_alloc_nM": 0.03, "c_bmt_recirc_free_u_alloc_nM": 0.02,
                "censoring_audit_passed": True, "intersample_peak_envelope_justified": True,
                "systemic_exposure_below_cap": True, "mixture_requalified": False,
            }
        )
        _mat_y = w7_mod._mk_r8_mat(_py, _by, _ly, "2026-09-15T08:00:00Z")
        _b0a_ex_y = _w7_sign(
            {
                "stage": "B-0a-exact", "verdict": "PASS", "product_id": _py, "bank_id": _by, "lot_id": _ly, "route_id": _ry,
                "evidence_scope": "exact_product", "recorded_at_utc": "2026-09-20T09:00:00Z",
                "parent_receipt_sha256": _mat_y["receipt_sha256"],
                "prerequisite_receipt_sha256s": {"B-0a": _b0a_ok["receipt_sha256"], "B-2b-bench": _b2bb_y["receipt_sha256"], "BANK_MATERIALIZATION": _mat_y["receipt_sha256"]},
                **_coat_b,
                "endpoints_bracketed": True, "analysis_record_sha256": "b" * 64,
                "tested_free_conc_grid_nM": [0.0, 5.0, 12.0, 22.0, 45.0, 90.0],
                "cassette_retention_pct_grid": [100.0, 97.0, 94.0, 91.0, 80.0, 62.0],
                "cassette_retention_replicates_by_conc": [
                    {
                        "unit_ids": ["B0AEX-BLK-1", "B0AEX-BLK-2", "B0AEX-BLK-3", "B0AEX-BLK-4", "B0AEX-BLK-5"],
                        "matched_vehicle_record_id": f"B0AEX-VEH-{int(c_nm)}NM",
                        "technical_replicates_per_unit_pct": [[round(v + d - 0.1, 2), round(v + d, 2), round(v + d + 0.1, 2)] for d in (-0.4, -0.2, 0.0, 0.2, 0.4)],
                        "cassette_retention_pct": [round(v + d, 2) for d in (-0.4, -0.2, 0.0, 0.2, 0.4)],
                        "raw_unit_measurements": {
                            "vehicle_record_id": f"B0AEX-VEH-{int(c_nm)}NM",
                            "vehicle_by_unit_tech": [[1000.0, 1005.0, 995.0] for _ in range(5)],
                            "treated_by_unit_tech": [
                                [round(vh * pct / 100.0, 4) for vh, pct in zip((1000.0, 1005.0, 995.0), [round(v + d - 0.1, 2), round(v + d, 2), round(v + d + 0.1, 2)])]
                                for d in (-0.4, -0.2, 0.0, 0.2, 0.4)
                            ],
                        },
                    }
                    for c_nm, v in zip((0.0, 5.0, 12.0, 22.0, 45.0, 90.0), (100.0, 97.0, 94.0, 91.0, 80.0, 62.0))
                ],
                "c_safe_max_exact_l95_free_nM": 22.0, "exact_cassette_retention_at_csafe_pct": 91.5,
                "hour0_density_at_csafe_by_lineage": w7_mod._mk_r8_hour0(_py),
            }
        )
        _sw_y = w7_mod._mk_r8_switch(_py, _by, _ly, _ry, _mat_y, "2026-10-08T09:00:00Z", coating_identity=_coat_b)
        _g0v_y = w7_mod._mk_r8_gate0v(_py, _by, _ly, _ry, _mat_y, "2026-10-08T09:30:00Z", coating_identity=_coat_b)
        _b2be_y = _w7_sign(
            {
                "stage": "B-2b-exact", "verdict": "PASS", "product_id": _py, "bank_id": _by, "lot_id": _ly, "route_id": _ry,
                "evidence_scope": "exact_product", "recorded_at_utc": "2026-09-25T10:00:00Z",
                "parent_receipt_sha256": _b2bb_y["receipt_sha256"],
                "prerequisite_receipt_sha256s": {"BANK_MATERIALIZATION": _mat_y["receipt_sha256"], "B-0a-exact": _b0a_ex_y["receipt_sha256"], "B-1": _b1_y["receipt_sha256"], "B-2": _b2_y["receipt_sha256"]},
                **_coat_b,
                "c_safe_max_operative_l95_free_nM": 22.0,
                "used_marginal_u95_sum": False, "alpha_conc": 0.025, "alpha_fu_parent": 0.0125, "alpha_fu_bmt": 0.0125,
                "u95_joint_peak_free_nM": 20.8, "days0_10_parent_lower_free_nM": 7.0,
                **w7_mod._mk_r8_b2b_replicates(evidence_scope="exact_product"),
                "c_bmt_local_total_u_alloc_nM": 0.04, "c_bmt_local_free_u_alloc_nM": 0.02,
                "c_bmt_recirc_total_u_alloc_nM": 0.03, "c_bmt_recirc_free_u_alloc_nM": 0.02,
                "censoring_audit_passed": True, "intersample_peak_envelope_justified": True,
                "systemic_exposure_below_cap": True, "mixture_requalified": False,
            }
        )
        _il10_drows = []
        for _di, _off in enumerate((-1.5, 0.0, 1.5), start=1):
            _db = {
                "donor_id": f"IL10-DONOR-{_di:02d}", "raw_record_id": f"IL10-REC-{_ly}-{_di:02d}",
                "treated_post_washout_il10_suppression_pct": round(80.0 * (95.0 + _off) / 100.0, 4),
                "matched_vehicle_il10_suppression_pct": 80.0,
            }
            _il10_drows.append({**_db, "record_sha256": _w7_sha(_w7_cjson(_db))})
        _il10_body = {
            "assay_id": f"IL10-WASHOUT-{_ly}", "lot_id": _ly, "matched_blank_vehicle_lot_id": _bv_b,
            "exposure_started_at_utc": "2026-10-01T09:00:00Z", "washout_started_at_utc": "2026-10-05T09:00:00Z",
            "recovery_collected_at_utc": "2026-10-08T09:00:00Z", "recorded_at_utc": "2026-10-08T18:00:00Z",
            "exposure_measured_free_parent_nM": 12.5, "donor_records": _il10_drows,
        }
        _req_c = sorted(w7_mod.SHIELD_COMPONENTS_BY_PRODUCT[_py])
        _sh_ref = w7_mod._mk_r8_shields(_py)
        _chals = {
            _cnm: {
                "block_ids": [f"B3-{_cnm}-BLK-1", f"B3-{_cnm}-BLK-2", f"B3-{_cnm}-BLK-3"],
                "matched_vehicle_record_id": f"B3-VEH-{_cnm}-{_bv_b}",
                "cassette_retention_raw": {"vehicle": [1000.0, 1010.0, 990.0], "treated": [round(v * (92.0 + d) / 100.0, 4) for v, d in zip((1000.0, 1010.0, 990.0), (-0.4, 0.0, 0.4))]},
                "components": {cn: {"vehicle": [1000.0, 1020.0, 980.0], "treated": [round(v * (float(_sh_ref[cn]) + d) / 100.0, 4) for v, d in zip((1000.0, 1020.0, 980.0), (-0.4, 0.0, 0.4))]} for cn in _req_c},
            }
            for _cnm in ("IFNG_PLUS_TNFA", "IFNG_PLUS_IL1B", "IFNA_PLUS_LOW_IFNG")
        }
        _cp_body = {
            "lot_id": _ly, "matched_blank_vehicle_lot_id": _bv_b, "b2b_exact_receipt_sha256": _b2be_y["receipt_sha256"],
            "exposure_started_at_utc": "2026-10-01T09:00:00Z", "assessed_at_utc": "2026-10-03T09:00:00Z",
            "measured_free_parent_nM": 12.5, "measured_free_bmt_nM": 0.02, "challenges": _chals,
        }
        _b3_y = _w7_sign(
            {
                "stage": "B-3", "verdict": "PASS", "product_id": _py, "bank_id": _by, "lot_id": _ly, "route_id": _ry,
                "evidence_scope": "exact_product", "recorded_at_utc": "2026-10-09T11:00:00Z",
                "parent_receipt_sha256": _b2be_y["receipt_sha256"], "prerequisite_receipt_sha256s": {"BANK_MATERIALIZATION": _mat_y["receipt_sha256"]}, **_coat_b,
                "transgene_cassette_retention_pct": 92.0, "shield_retention_by_component": _sh_ref,
                "b3_cytokine_challenge_shield_panel": {**_cp_body, "panel_receipt_sha256": _w7_sha(_w7_cjson(_cp_body))},
                "il10_suppression_pct": 12.0, "post_washout_72h_il10_recovery_pct": 95.0,
                "il10_washout_recovery_assay": {**_il10_body, "assay_receipt_sha256": _w7_sha(_w7_cjson(_il10_body))},
                "nkg2a_mfi_pct_ctrl": 93.0, "cd94_mfi_pct_ctrl": 94.0,
                "readout3b_evidence": w7_mod._mk_r8_readout3b(include_sirpa_low=True, matched_vehicle_lot_id=_bv_b),
                "readout2_evidence": w7_mod._mk_r8_readout2(
                    matched_comparator_id=_bv_b, block_prefix="B3B", lot_id=_ly, pure_endocrine_ocr=3.15,
                    stage7_start_utc="2026-09-16T00:00:00Z", sort_reaggregation_utc="2026-09-28T00:00:00Z", assay_harvest_utc="2026-10-07T00:00:00Z",
                ),
                "hour0_density_by_lineage": w7_mod._mk_r8_hour0(_py),
            }
        )
        _b4_hrs = [2.0, 12.0, 24.0, 72.0, 144.0, 192.0, 240.0, 312.0, 384.0, 456.0, 504.0]
        _b4_lpf = [15.5, 14.0, 12.5, 10.6, 9.5, 8.6, 8.0, 4.2, 2.1, 0.9, 0.45]
        _b4_lbf = [0.004, 0.005, 0.005, 0.005, 0.004, 0.004, 0.004, 0.003, 0.003, 0.003, 0.003]
        _b4_spf = [0.035, 0.032, 0.028, 0.024, 0.020, 0.016, 0.014, 0.012, 0.010, 0.008, 0.008]
        _b4_sbf = [0.012, 0.012, 0.010, 0.010, 0.009, 0.008, 0.008, 0.008, 0.008, 0.008, 0.008]
        _b4_y = _w7_sign(
            {
                "stage": "B-4", "verdict": "PASS", "product_id": _py, "bank_id": _by, "lot_id": _ly, "route_id": _ry,
                "evidence_scope": "exact_product", "invivo_study_started_at_utc": "2026-10-10T10:00:00Z",
                "recorded_at_utc": "2026-11-02T12:00:00Z", "parent_receipt_sha256": _b3_y["receipt_sha256"],
                "prerequisite_receipt_sha256s": {"BANK_MATERIALIZATION": _mat_y["receipt_sha256"], "NATIVE_SAFETY_SWITCH": _sw_y["receipt_sha256"], "GATE-0V-KILL": _g0v_y["receipt_sha256"]},
                **_coat_b,
                "invivo_time_resolved_pk_gate_retained": True,
                "serial_pk_schedule_hours": _b4_hrs, "serial_pk_local_parent_free_nM": _b4_lpf,
                "serial_pk_local_bmt_free_nM": _b4_lbf, "serial_pk_systemic_parent_total_nM": _b4_spf, "serial_pk_systemic_bmt_total_nM": _b4_sbf,
                **w7_mod._mk_r8_b4_replicates(_b4_hrs, _b4_lpf, _b4_lbf, _b4_spf, _b4_sbf),
                "censoring_audit_passed": True, "blq_imputation_rule": "LLOQ_TIMES_FU_U_ALLOC_SAFETY_AND_ZERO_EFFICACY",
                "alpha_conc": 0.025, "alpha_fu_parent": 0.0125, "alpha_fu_bmt": 0.0125,
                "intersample_peak_envelope_justified": True,
                "invivo_u95_joint_peak_free_nM": 19.2, "invivo_days0_10_parent_lower_free_nM": 6.4,
                "invivo_systemic_plasma_u95_nM": 0.38,
                "matched_control_switch_parity_evidence": w7_mod._mk_r8_switch_parity(_bv_b),
            }
        )
        _g41_owner_valid = {
            "phase": "EXACT_PRODUCT", "track_mode": "PRIMARY", "credit_scope": "PRIMARY",
            "target_arm": "Y", "product_id": _py, "bank_id": _by, "lot_id": _ly, "route_id": _ry,
            "materialization_evidence": _mat_y, "native_switch_evidence": _sw_y, "gate0v_evidence": _g0v_y,
            "b0a_evidence": _b0a_ok, "b0b_evidence": _b0b_y, "b1_evidence": _b1_y, "b2_evidence": _b2_y,
            "b2b_bench_evidence": _b2bb_y, "b0a_exact_evidence": _b0a_ex_y, "b2b_exact_evidence": _b2be_y,
            "b3_evidence": _b3_y, "b4_evidence": _b4_y,
        }
        _g41_owner_valid_sha = _put_vstore(vstore, _g41_owner_valid)
        live_pos_res = evaluate_iip0072_policy(
            {**valid_g41_elig, "gate41_archive_artifact_sha256": _g41_owner_valid_sha},
            virtual_store=vstore,
            openislet_root=openislet_root,
        )
        require(
            live_pos_res["outcome"] == "OFFLINE_PRECHECK_GATE41_FALLBACK_PASS_NON_AUTHORIZING"
            and live_pos_res["offline_precheck_passed"] is True
            and live_pos_res["metrics"].get("canonical_gate41_verdict") == "PASS_STAGE0_OFFLINE_VERIFIED_PENDING_LIVE_LEDGER"
            and live_pos_res["pass"] is False
            and live_pos_res["qualification_authorized"] is False
            and live_pos_res["archive_verified"] is False
            and live_pos_res["fallback_activated"] is False
            and live_pos_res["release_authorizing"] is False
            and live_pos_res["clinical_adoption_authorized"] is False
            and live_pos_res["promotion_authorized"] is False
            and live_pos_res["live_ledger_authenticated"] is False,
            f"Live pinned GATE-41 positive dual-OCR archive failed delegation: {live_pos_res}",
        )

    # T17: both pure labels share one ceiling. The higher stress case is diagnostic only.
    for denom, cap in (("PURE_ENDOCRINE_BASELINE", "3.9547"), ("PURE_ENDOCRINE_1P097X_LOT_CAP", "3.9547"),
                       ("WHOLE_PREP", "4.5479")):
        for value in (cap, cap + "00000000000001", "4.10"):
            point = {**clean_screen, "ocr_denominator": denom, "measured_lot_ocr_pmol_min_ieq": Decimal(value)}
            result = evaluate_iip0072_policy(point)
            expected = "FAIL" if Decimal(value) > Decimal(cap) else "SCREENING_PASS_NON_AUTHORIZING"
            require(result["outcome"] == expected and result["release_authorizing"] is False
                    and (expected != "FAIL" or "BLOCK_LOT_OCR_EXCEEDS_DENOMINATOR_CAP" in result["reasons"]),
                    f"T17 OCR cap mismatch at {denom} {value}: {result['outcome']}")

    cases: list[tuple[str, Any, bool, str, bool, str]] = [
        # Screening & exact rational physical / mandatory O2 boundaries
        ("T05_screen_model_only_non_authorizing", dict(clean_screen), False, "SCREENING_PASS_NON_AUTHORIZING", False, "SCREENING_ONLY_PENDING_TRUSTED_STORE_PILOT_AND_MEASURED_COATED_PO2"),
        ("T06_fail_uncoated_14mmHg_with_tiny_h_1e10_never_skips_o2", {**clean_screen, "brush_thickness_um": 1e-10, "uncoated_stack_worst_face_po2_mmhg": 14.0}, False, "FAIL", False, "BLOCK_MODELED_WHOLE_STACK_WORST_FACE_PO2_LT_15_MMHG"),
        ("T07_fail_uncoated_14mmHg_with_tiny_ocr_1e10_never_skips_o2", {**clean_screen, "measured_lot_ocr_pmol_min_ieq": 1e-10, "uncoated_stack_worst_face_po2_mmhg": 14.0}, False, "FAIL", False, "BLOCK_MODELED_WHOLE_STACK_WORST_FACE_PO2_LT_15_MMHG"),
        ("T08_hold_tiny_h_1e10_uncoated_18p5_outside_model_regime", {**clean_screen, "brush_thickness_um": 1e-10, "uncoated_stack_worst_face_po2_mmhg": 18.5}, False, "HOLD", False, "HOLD_OUTSIDE_SUPPORTED_O2_MODEL_REGIME"),
        ("T09_hold_tiny_ocr_1e10_uncoated_18p5_outside_model_regime", {**clean_screen, "measured_lot_ocr_pmol_min_ieq": 1e-10, "uncoated_stack_worst_face_po2_mmhg": 18.5}, False, "HOLD", False, "HOLD_OUTSIDE_SUPPORTED_O2_MODEL_REGIME"),
        ("T10_fail_exact_rational_beyond_float64_pore_16p99999999999999999", {**clean_screen, "brush_thickness_um": 3.5, "bare_pore_aperture_um": Decimal("16.99999999999999999")}, False, "FAIL", False, "BLOCK_BILATERAL_PORE_CONSTRICTION_LT_10_UM"),
        ("T11_fail_archived_exact_rational_pore_violation", {**clean_screen, "brush_thickness_um": 3.5, "bare_pore_aperture_um": 17.0, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": exact_pore_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_ARCHIVE_BILATERAL_PORE_CONSTRICTION_LT_10_UM"),
        ("T12_fail_exact_rational_o2_14p999999999999999999_in_archive", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 15.0, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": exact_o2_sha}}, True, "FAIL", False, "BLOCK_MEASURED_COATED_WORST_FACE_PO2_LT_15_MMHG"),
        ("T13_fail_exact_rational_crosslinker_1e_30_in_archive", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": exact_xl_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_NONZERO_CROSSLINKER_MASS_PCT"),
        ("T14_hold_passing_measured_17p8_vs_modeled_14p47_reconcile", {**clean_screen, "uncoated_stack_worst_face_po2_mmhg": 15.0, "measured_coated_worst_face_po2_mmhg": 17.8}, False, "HOLD", False, "HOLD_DIAGNOSTIC_MEASUREMENT_RECONCILIATION_REQUIRED"),
        ("T15_hold_omitted_ocr_denominator", {k: v for k, v in clean_screen.items() if k != "ocr_denominator"}, False, "HOLD", False, "HOLD_MISSING_OCR_DENOMINATOR"),
        ("T16_hold_omitted_bare_pore_aperture", {k: v for k, v in clean_screen.items() if k != "bare_pore_aperture_um"}, False, "HOLD", False, "HOLD_MISSING_MEASURED_BARE_PORE_APERTURE"),
        ("T17_fail_ocr_exceeds_pure_baseline_cap", {**clean_screen, "measured_lot_ocr_pmol_min_ieq": 4.2}, False, "FAIL", False, "BLOCK_LOT_OCR_EXCEEDS_DENOMINATOR_CAP"),
        ("T18_fail_brush_5p0um_gate_a0b", {**clean_screen, "brush_thickness_um": 5.0, "brush_d_rel": 0.75}, False, "FAIL", False, "BLOCK_BRUSH_THICKNESS_GT_3P5_UM"),
        # Honest partial fixed-tested-lots pilot precheck & homogeneity / consistency
        ("T19_pass_partial_fixed_lot_pilot_precheck_non_authorizing", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": dict(valid_pass_ref)}, True, "PARTIAL_STAGE0_BIOPHYSICS_AND_FIXED_LOT_PILOT_PRECHECK_NON_AUTHORIZING", True, "PARTIAL_FIXED_LOT_PILOT_PRECHECK_ONLY_EXTERNAL_OWNING_GATES_REQUIRED"),
        ("T20_hold_heterogeneous_lots_10_vs_14_never_passes", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": het_10_14_sha}}, True, "HOLD", False, "HOLD_PRIMARY_BRUSH_BETWEEN_LOT_HETEROGENEITY_COLLAGEN"),
        ("T21_hold_heterogeneous_lots_16_vs_20_never_unlocks_fallback", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": het_16_20_sha}, "lot_lineage_bridge": _mk_bridge(het_16_20_sha)}, True, "HOLD", False, "HOLD_GATE41_BRUSH_NI_BETWEEN_LOT_HETEROGENEITY_COLLAGEN"),
        ("T22_fail_heterogeneous_lots_16_vs_20_claimed_fail_rejected", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "evidence_artifact_sha256": het_16_20_claim_fail_sha}, "lot_lineage_bridge": _mk_bridge(het_16_20_claim_fail_sha)}, True, "FAIL", False, "INTEGRITY_CONTRADICTION_REJECT"),
        ("T23_hold_missing_per_lot_conditions_honest_inconclusive", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": no_lot_cond_inc_sha}}, True, "HOLD", False, "HOLD_PRIMARY_BRUSH_MISSING_PER_LOT_OBSERVED_CONDITIONS"),
        ("T24_fail_missing_per_lot_conditions_claimed_pass_rejected", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": no_lot_cond_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_ARCHIVE_DECLARED_STATUS_CONTRADICTS_RECOMPUTED_OUTCOME"),
        ("T25_fail_missing_matched_control_id_claimed_pass_rejected", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": no_ctrl_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_ARCHIVE_DECLARED_STATUS_CONTRADICTS_RECOMPUTED_OUTCOME"),
        ("T26_fail_duplicate_matched_control_id_rejected", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": dup_ctrl_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_DUPLICATE_MATCHED_CONCURRENT_CONTROL_ID"),
        # Duplicate-key JSON, trace-min agreement, top-level status, Fieller scale-invariance & bank_id
        ("T27_fail_duplicate_json_key_in_archive", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": dup_json_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_DUPLICATE_JSON_KEY"),
        ("T28_fail_po2_trace_18_16_disagrees_with_17p8", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": tr_mismatch_sha}}, True, "FAIL", False, "BLOCK_TRACE_MIN_DISAGREES_WITH_DECLARED_WORST_FACE_PO2"),
        ("T29_pass_po2_trace_18_17p8_agrees_with_17p8", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": tr_match_sha}}, True, "PARTIAL_STAGE0_BIOPHYSICS_AND_FIXED_LOT_PILOT_PRECHECK_NON_AUTHORIZING", True, "PARTIAL_FIXED_LOT_PILOT_PRECHECK_ONLY_EXTERNAL_OWNING_GATES_REQUIRED"),
        ("T30_fail_po2_trace_18_12_hard_blocked", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": tr_low12_sha}}, True, "FAIL", False, "BLOCK_MEASURED_COATED_WORST_FACE_PO2_LT_15_MMHG"),
        ("T31_fail_owning_gate41_worst_face_o2_12_hard_blocked", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": wf_12_sha}}, True, "FAIL", False, "BLOCK_MEASURED_COATED_WORST_FACE_PO2_LT_15_MMHG"),
        ("T32_hold_missing_top_level_adjudicated_status_despite_summary", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": no_top_status_sha}}, True, "HOLD", False, "HOLD_PRIMARY_BRUSH_ARCHIVE_MISSING_ADJUDICATED_STATUS"),
        ("T33_fail_single_lot_bare_comparator_rejected", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": one_bare_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_BARE_COMPARATOR_LOTS_LT_2"),
        ("T34_fail_shared_brush_and_bare_lot_id_rejected", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": shared_lot_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_BRUSH_AND_BARE_SHARE_LOT_ID"),
        ("T35_fail_skewed_alpha_sma_0p505_cannot_pass", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": skew_sma_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_ARCHIVE_DECLARED_STATUS_CONTRADICTS_RECOMPUTED_OUTCOME"),
        ("T36_hold_unbounded_fieller_unscaled", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": unb_sha}}, True, "HOLD", False, "HOLD_PRIMARY_BRUSH_UNBOUNDED_RATIO_DENOMINATOR_ALPHA_SMA"),
        ("T37_hold_unbounded_fieller_rescaled_1e_9_scale_invariant", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": unb_scaled_sha}}, True, "HOLD", False, "HOLD_PRIMARY_BRUSH_UNBOUNDED_RATIO_DENOMINATOR_ALPHA_SMA"),
        ("T38_fail_extreme_alpha_1e_300_structured_reject", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": ext_alpha_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_ALPHA_BELOW_SUPPORTED_QUANTILE_DOMAIN"),
        ("T39_fail_reversed_declared_interval_0p32_0p30", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": rev_ci_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_REVERSED_INTERVAL_ORDER_ALPHA_SMA_RATIO"),
        # Fallback routing, bank_id parity, Track-1/Design-A/GY-040/GATE-42 firewalls
        ("T40_fallback_partial_eligible_non_authorizing", dict(valid_g41_elig), True, "PARTIAL_FALLBACK_PILOT_ELIGIBLE_PENDING_OWNING_GATES", False, "PENDING_CANONICAL_GATE41_9_RECEIPT_LIVE_ADJUDICATOR_AND_OWNING_ASSAYS"),
        ("T41_fail_conflicting_bank_id_on_candidate", {**valid_g41_elig, "bank_id": "BANK-WRONG-999"}, True, "FAIL", False, "BLOCK_BANK_ID_CONFLICT_ACROSS_LINKED_ARTICLES"),
        ("T42_fail_conflicting_bank_id_on_comparator", {**valid_g41_elig, "failed_primary_comparator_article": {**valid_comp_y, "bank_id": "BANK-COMP-OTHER"}}, True, "FAIL", False, "BLOCK_BANK_ID_CONFLICT_ACROSS_LINKED_ARTICLES"),
        ("T43_fail_conflicting_bank_id_on_fallback_article", {**valid_g41_elig, "fallback_article": {**valid_fb_y, "bank_id": "BANK-FB-OTHER"}}, True, "FAIL", False, "BLOCK_BANK_ID_CONFLICT_ACROSS_LINKED_ARTICLES"),
        ("T44_hold_fallback_gate41_archive_requires_live_root", {**valid_g41_elig, "gate41_archive_artifact_sha256": g41_arch_y_sha}, True, "HOLD", False, "HOLD_CANONICAL_GATE41_LIVE_EVALUATOR_ROOT_REQUIRED"),
        ("T45_fail_gate41_archive_b0b_36mmHg_blocked", {**valid_g41_elig, "gate41_archive_artifact_sha256": g41_arch_b0b_low_sha}, True, "FAIL", False, "BLOCK_GATE41_ARCHIVE_GATE41_B0B_WORST_FACE_O2_LT_40_MMHG"),
        ("T46_fail_track2_deucravacitinib_leakage", {**valid_g41_elig, "track": "Track-2"}, True, "FAIL", False, "BLOCK_TRACK2_BMS_DEUCRAVACITINIB_LEAKAGE"),
        ("T47_fail_gate41_out_of_scope_X_R1", {**valid_g41_elig, "product_id": "ISLET1_DESIGN_X_V080", "route": "R1"}, True, "FAIL", False, "BLOCK_GATE41_INELIGIBLE_PRODUCT_OR_ROUTE"),
        ("T48_fail_gate42_costack_on_passive_brush", {**clean_screen, "gate42_co_stacked": True}, False, "FAIL", False, "BLOCK_GATE42_UNCOATED_ONLY_ROUTE_VIOLATION"),
        ("T49_fail_gate42_costack_on_gate41_fallback", {**valid_g41_elig, "gate42_co_stacked": True}, True, "FAIL", False, "BLOCK_GATE42_UNCOATED_ONLY_ROUTE_VIOLATION"),
        ("T50_fail_design_a_firewall_breach", {**clean_screen, "design_a_exposed": True}, False, "FAIL", False, "BLOCK_DESIGN_A_FIREWALL_BREACH"),
        ("T51_fail_tmtd_1p5mm_sphere", {**clean_screen, "uses_tmtd_1p5mm_spheres": True}, False, "FAIL", False, "BLOCK_GY040_TMTD_1P5MM_KROGH_VOLUME_CATCH22"),
        ("T52_fail_uirf_crosslinked_zwit", {**clean_screen, "uses_crosslinked_zwit_hydrogel": True}, False, "FAIL", False, "BLOCK_UIRF_US11814526B2_CROSSLINKED_ZWIT_HYDROGEL"),
        ("T53_fail_cornell_structural_fiber", {**clean_screen, "uses_structural_zwit_fibers": True}, False, "FAIL", False, "BLOCK_CORNELL_US12559867_STRUCTURAL_ZWIT_FIBER"),
        ("T54_fail_retired_pirfenidone_gate40", {**clean_screen, "uses_pirfenidone_gate40": True}, False, "FAIL", False, "BLOCK_RETIRED_PIRFENIDONE_GATE40"),
        ("T55_fail_design_d_h2_gt_0p93_or_dc2u", {**clean_screen, "design_d_h2": 0.94, "design_d_dc2u": 0.0036}, False, "FAIL", False, "BLOCK_DESIGN_D_H2_EXCEEDS_0P93_NATIVE_CAP"),
        ("T56_fail_il18bp_shield_mab_dead_ends", {**clean_screen, "uses_open_sink_il18bp_depot": True, "uses_pan_allele_n4_shield": True, "uses_systemic_nk_checkpoint_mab": True}, False, "FAIL", False, "BLOCK_GY040_IL18BP_SYSTEMIC_BLEED"),
        ("T57_fail_bare_pore_1e50_out_of_physical_bounds", {**clean_screen, "bare_pore_aperture_um": Decimal("1e50")}, False, "FAIL", False, "BLOCK_BARE_PORE_OUT_OF_PHYSICAL_BOUNDS"),
        ("T58_fail_exact_rational_bare_pore_100p00000000000000001", {**clean_screen, "bare_pore_aperture_um": Decimal("100.00000000000000001")}, False, "FAIL", False, "BLOCK_BARE_PORE_OUT_OF_PHYSICAL_BOUNDS"),
        ("T59_fail_archive_bare_pore_1e50_even_with_matched_controls", {**clean_screen, "bare_pore_aperture_um": 1e50, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": giant_pore_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_ARCHIVE_BARE_PORE_OUT_OF_PHYSICAL_BOUNDS"),
        # Same-article ocr_denominator reconciliation, typed O2 roles, strict 1-to-1 bare control bijection, raw p homogeneity, mandatory archived primary bank_id
        ("T60_fail_primary_same_lot_ocr_denominator_mismatch_pure_vs_whole", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": denom_mismatch_pass_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_PARENT_VS_LOT_CONDITIONS_OCR_DENOMINATOR_MISMATCH"),
        ("T61_fail_fallback_same_lot_ocr_denominator_mismatch_pure_vs_whole", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "evidence_artifact_sha256": denom_mismatch_fail_sha}, "lot_lineage_bridge": _mk_bridge(denom_mismatch_fail_sha)}, True, "FAIL", False, "BLOCK_GATE41_BRUSH_NI_PARENT_VS_LOT_CONDITIONS_OCR_DENOMINATOR_MISMATCH"),
        ("T62_hold_typed_o2_roles_b0b44_b3_18p4_fb17p5_reaches_live_delegation", {**valid_g41_elig, "gate41_archive_artifact_sha256": g41_arch_typed_o2_sha}, True, "HOLD", False, "HOLD_CANONICAL_GATE41_LIVE_EVALUATOR_ROOT_REQUIRED"),
        ("T63_fail_b3_cluster_surface_po2_14p999999999999999999_still_blocked", {**valid_g41_elig, "gate41_archive_artifact_sha256": g41_arch_b3_low_o2_sha}, True, "FAIL", False, "BLOCK_GATE41_ARCHIVE_CLUSTER_SURFACE_PO2_LT_15_MMHG"),
        ("T64_fail_same_role_whole_article_coated_po2_conflict_16_vs_17p5", {**valid_g41_elig, "gate41_archive_artifact_sha256": g41_arch_same_role_conflict_sha}, True, "FAIL", False, "BLOCK_CONFLICTING_MEASURED_COATED_PO2_OBSERVATIONS"),
        ("T65_fail_extra_9th_unmatched_bare_control_row_rejected", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": extra_bare_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_UNMATCHED_BARE_CONTROL_ROWS"),
        ("T66_hold_raw_unrounded_homog_p_0p0999997_rounds_to_0p10_must_hold", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": edge_p_inc_sha}}, True, "HOLD", False, "HOLD_PRIMARY_BRUSH_BETWEEN_LOT_HETEROGENEITY_COLLAGEN"),
        ("T67_fail_raw_unrounded_homog_p_0p0999997_claimed_pass_rejected", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": edge_p_pass_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_ARCHIVE_DECLARED_STATUS_CONTRADICTS_RECOMPUTED_OUTCOME"),
        ("T68_hold_archived_primary_candidate_missing_bank_id", {**{k: v for k, v in clean_screen.items() if k != "bank_id"}, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": dict(valid_pass_ref)}, True, "HOLD", False, "HOLD_PRIMARY_BRUSH_MISSING_CANDIDATE_BANK_ID"),
        # Globally unique validated animal_id across arms & extreme 1e-200 assay reportable bound
        ("T69_fail_duplicate_animal_id_across_all_16_rows", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": dup_animal_all16_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_DUPLICATE_ANIMAL_ID"),
        ("T70_fail_duplicate_animal_id_across_brush_and_bare_arms", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": dup_animal_xarm_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_DUPLICATE_ANIMAL_ID"),
        ("T71_hold_missing_unit_animal_id_honest_inconclusive", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": missing_animal_inc_sha}}, True, "HOLD", False, "HOLD_PRIMARY_BRUSH_MISSING_UNIT_ANIMAL_ID"),
        ("T72_fail_conflicting_subject_id_alias_vs_animal_id", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": conflict_alias_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_CONFLICTING_UNIT_ANIMAL_ID_ALIAS"),
        ("T73_hold_extreme_tiny_1e_200_comparator_out_of_reportable_range", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": tiny_1e200_sha}}, True, "HOLD", False, "HOLD_PRIMARY_BRUSH_OUT_OF_ASSAY_REPORTABLE_RANGE"),
        ("T74_hold_exact_decimal_sub_b64_reportable_floor_9p999e_13", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": sub_b64_floor_sha}}, True, "HOLD", False, "HOLD_PRIMARY_BRUSH_OUT_OF_ASSAY_REPORTABLE_RANGE"),
        ("T75_fail_explicit_null_optional_animal_id_alias", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": null_alias_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_INVALID_UNIT_ANIMAL_ID_ALIAS"),
        # Mixed-endpoint Precedence 3 vs 4, completeness-hold barrier, & opposing extreme-finite overflow guards
        ("T76_fallback_mixed_endpoint_collagen_decisive_fail_beats_mvd_heterogeneity", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "evidence_artifact_sha256": mixed_ep_fail_sha}, "lot_lineage_bridge": _mk_bridge(mixed_ep_fail_sha)}, True, "PARTIAL_FALLBACK_PILOT_ELIGIBLE_PENDING_OWNING_GATES", False, "PENDING_CANONICAL_GATE41_9_RECEIPT_LIVE_ADJUDICATOR_AND_OWNING_ASSAYS"),
        ("T77_fail_extreme_finite_thickness_1e200_diffusivity_1e_200_no_overflow", {**clean_screen, "brush_thickness_um": Decimal("1e200"), "brush_d_rel": Decimal("1e-200")}, False, "FAIL", False, "HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE"),
        ("T78_fail_extreme_finite_diffusivity_1e_300_ocr_1e200_no_overflow", {**clean_screen, "brush_d_rel": Decimal("1e-300"), "measured_lot_ocr_pmol_min_ieq": Decimal("1e200")}, False, "FAIL", False, "HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE"),
        ("T79_hold_collagen_fail_missing_lot_conditions_still_blocks_fallback", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": fail_missing_lot_cond_sha}, "lot_lineage_bridge": _mk_bridge(fail_missing_lot_cond_sha)}, True, "HOLD", False, "HOLD_GATE41_BRUSH_NI_MISSING_PER_LOT_OBSERVED_CONDITIONS"),
        # Unified archive prerequisite completeness holds (zero false contradiction on truthful INCONCLUSIVE),
        # pre-HOLD supplied bound hard hypoxia enforcement, & bounded-CI straddle diagnostic coverage
        ("T80_hold_missing_archived_measured_po2_honest_inconclusive", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": mixed_no_po2_inc_sha}, "lot_lineage_bridge": _mk_bridge(mixed_no_po2_inc_sha)}, True, "HOLD", False, "HOLD_GATE41_BRUSH_NI_ARCHIVE_MISSING_MEASURED_COATED_WORST_FACE_PO2"),
        ("T81_hold_missing_archived_unit_count_honest_inconclusive", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": mixed_no_units_n_inc_sha}, "lot_lineage_bridge": _mk_bridge(mixed_no_units_n_inc_sha)}, True, "HOLD", False, "HOLD_GATE41_BRUSH_NI_ARCHIVE_MISSING_DECLARED_UNIT_COUNT"),
        ("T82_fail_missing_archived_measured_po2_dishonest_confirmed_fail", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "evidence_artifact_sha256": mixed_no_po2_claim_fail_sha}, "lot_lineage_bridge": _mk_bridge(mixed_no_po2_claim_fail_sha)}, True, "FAIL", False, "INTEGRITY_CONTRADICTION_REJECT"),
        ("T83_fail_missing_lineage_bridge_with_bound_g41_b0b_36mmHg", {**{k: v for k, v in valid_g41_elig.items() if k != "lot_lineage_bridge"}, "gate41_archive_artifact_sha256": g41_arch_b0b_low_sha}, True, "FAIL", False, "BLOCK_GATE41_ARCHIVE_GATE41_B0B_WORST_FACE_O2_LT_40_MMHG"),
        ("T84_fail_missing_lineage_bridge_with_bound_g41_b3_14p99mmHg", {**{k: v for k, v in valid_g41_elig.items() if k != "lot_lineage_bridge"}, "gate41_archive_artifact_sha256": g41_arch_b3_low_o2_sha}, True, "FAIL", False, "BLOCK_GATE41_ARCHIVE_CLUSTER_SURFACE_PO2_LT_15_MMHG"),
        ("T85_hold_missing_lineage_bridge_with_unlinked_g41_b0b_36mmHg", {**{k: v for k, v in valid_g41_elig.items() if k != "lot_lineage_bridge"}, "gate41_archive_artifact_sha256": g41_arch_unlinked_b0b_low_sha}, True, "HOLD", False, "HOLD_GATE41_MISSING_LOT_LINEAGE_BRIDGE"),
        ("T86_fallback_decisive_collagen_fail_with_bounded_mvd_ci_straddle_diagnostic", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "evidence_artifact_sha256": bounded_straddle_sha}, "lot_lineage_bridge": _mk_bridge(bounded_straddle_sha)}, True, "PARTIAL_FALLBACK_PILOT_ELIGIBLE_PENDING_OWNING_GATES", False, "PENDING_CANONICAL_GATE41_9_RECEIPT_LIVE_ADJUDICATOR_AND_OWNING_ASSAYS"),
        # Omitted cohort_block_id (brush & bare) without row-drop false conflicts, candidate-level completeness propagation, & absent vs conflicting archive site_id
        ("T87_hold_missing_brush_cohort_block_id_honest_inconclusive", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": missing_brush_blk_sha}, "lot_lineage_bridge": _mk_bridge(missing_brush_blk_sha)}, True, "HOLD", False, "HOLD_GATE41_BRUSH_NI_MISSING_UNIT_COHORT_BLOCK_ID"),
        ("T88_hold_missing_bare_cohort_block_id_honest_inconclusive", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": missing_bare_blk_sha}, "lot_lineage_bridge": _mk_bridge(missing_bare_blk_sha)}, True, "HOLD", False, "HOLD_GATE41_BRUSH_NI_MISSING_UNIT_COHORT_BLOCK_ID"),
        ("T89_fail_conflicting_present_cohort_block_id_rejected", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": conflict_blk_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_MATCHED_CONTROL_COHORT_OR_SITE_MISMATCH"),
        ("T90_hold_missing_candidate_measured_po2_honest_inconclusive", {**clean_screen, "brush_ni_adjudication": {**valid_pass_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": complete_inc_pass_sha}}, True, "HOLD", False, "HOLD_PRIMARY_BRUSH_MISSING_MEASURED_COATED_WORST_FACE_PO2"),
        ("T91_hold_missing_archive_site_id_honest_inconclusive", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": missing_arch_site_sha}}, True, "HOLD", False, "HOLD_PRIMARY_BRUSH_ARCHIVE_MISSING_SITE_ID"),
        ("T92_fail_present_mismatched_archive_site_id_rejected", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": wrong_arch_site_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_ARTIFACT_SITE_ID_MISMATCH"),
        # Systemic missing-vs-conflict bridge & unit non-drop, fail-first independent identity checks, & lot_conditions bank_id binding
        ("T93_hold_brush_fail_archive_missing_bank_id_honest_inconclusive", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": missing_bank_fail_inc_sha}, "lot_lineage_bridge": _mk_bridge(missing_bank_fail_inc_sha)}, True, "HOLD", False, "HOLD_GATE41_BRUSH_NI_ARCHIVE_MISSING_BANK_ID"),
        ("T94_hold_gate41_archive_missing_bank_id_normoxic_b0b44", {**valid_g41_elig, "gate41_archive_artifact_sha256": g41_arch_no_bank_b0b44_sha}, True, "HOLD", False, "HOLD_GATE41_ARCHIVE_MISSING_BANK_ID"),
        ("T95_fail_gate41_archive_missing_bank_id_hypoxic_b0b36_still_blocked", {**valid_g41_elig, "gate41_archive_artifact_sha256": g41_arch_no_bank_b0b36_sha}, True, "FAIL", False, "BLOCK_GATE41_ARCHIVE_GATE41_B0B_WORST_FACE_O2_LT_40_MMHG"),
        ("T96_hold_missing_bare_unit_lot_id_honest_inconclusive", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": missing_bare_lot_sha}, "lot_lineage_bridge": _mk_bridge(missing_bare_lot_sha)}, True, "HOLD", False, "HOLD_GATE41_BRUSH_NI_MISSING_UNIT_LOT_ID"),
        ("T97_hold_missing_bare_unit_collagen_honest_inconclusive", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": missing_bare_col_sha}, "lot_lineage_bridge": _mk_bridge(missing_bare_col_sha)}, True, "HOLD", False, "HOLD_GATE41_BRUSH_NI_MISSING_UNIT_COLLAGEN"),
        ("T98_hold_missing_brush_unit_collagen_honest_inconclusive", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": missing_brush_col_sha}}, True, "HOLD", False, "HOLD_PRIMARY_BRUSH_MISSING_UNIT_COLLAGEN"),
        ("T99_fail_fallback_wrong_product_with_missing_route", {**valid_g41_elig, "fallback_article": {k: v for k, v in valid_fb_y.items() if k != "route"} | {"product_id": "ISLET1_DESIGN_B_V090"}}, True, "FAIL", False, "BLOCK_FALLBACK_ARTICLE_PRODUCT_MISMATCH"),
        ("T100_fail_fallback_wrong_route_with_missing_product", {**valid_g41_elig, "fallback_article": {k: v for k, v in valid_fb_y.items() if k != "product_id"} | {"route": "R2"}}, True, "FAIL", False, "BLOCK_FALLBACK_ARTICLE_ROUTE_MISMATCH"),
        ("T101_fail_comparator_wrong_product_with_missing_route", {**valid_g41_elig, "failed_primary_comparator_article": {k: v for k, v in valid_comp_y.items() if k != "route"} | {"product_id": "ISLET1_DESIGN_B_V090"}}, True, "FAIL", False, "BLOCK_COMPARATOR_ARTICLE_PRODUCT_MISMATCH"),
        ("T102_fail_primary_ni_wrong_lot_with_missing_site", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {k: v for k, v in valid_pass_ref.items() if k != "site_id"} | {"lot_id": "LOT-WRONG-999"}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_NI_LOT_MISMATCH"),
        ("T103_fail_fallback_ni_wrong_route_with_missing_product", {**valid_g41_elig, "brush_ni_adjudication": {k: v for k, v in valid_fail_ref.items() if k != "product_id"} | {"route": "R2"}}, True, "FAIL", False, "BLOCK_GATE41_BRUSH_NI_ROUTE_MISMATCH"),
        ("T104_fail_primary_lot_conditions_conflicting_bank_id", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": conflict_lot_bank_pass_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_LOT_CONDITIONS_BANK_ID_MISMATCH"),
        ("T105_fail_fallback_lot_conditions_conflicting_bank_id", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "evidence_artifact_sha256": conflict_lot_bank_fail_sha}, "lot_lineage_bridge": _mk_bridge(conflict_lot_bank_fail_sha)}, True, "FAIL", False, "BLOCK_GATE41_BRUSH_NI_LOT_CONDITIONS_BANK_ID_MISMATCH"),
        ("T106_pass_primary_lot_conditions_matching_bank_id", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": match_lot_bank_pass_sha}}, True, "PARTIAL_STAGE0_BIOPHYSICS_AND_FIXED_LOT_PILOT_PRECHECK_NON_AUTHORIZING", True, "PARTIAL_FIXED_LOT_PILOT_PRECHECK_ONLY_EXTERNAL_OWNING_GATES_REQUIRED"),
        ("T107_hold_primary_lot_conditions_explicit_null_bank_id_honest_inconclusive", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": null_lot_bank_inc_sha}}, True, "HOLD", False, "HOLD_PRIMARY_BRUSH_LOT_CONDITIONS_MISSING_BANK_ID"),
        ("T108_fail_extreme_decimal_1e1000000_no_overflow", {**clean_screen, "brush_thickness_um": Decimal("1e1000000")}, False, "FAIL", False, "NON_FINITE_BRUSH_THICKNESS"),
        # Unknown-arm row identity/pairing preservation, direct archive-vs-caller count check, unit-level physical/denominator checks, & canonically bound nested GATE-41 hypoxia
        ("T109_hold_missing_brush_arm_label_honest_inconclusive", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": missing_brush_arm_sha}, "lot_lineage_bridge": _mk_bridge(missing_brush_arm_sha)}, True, "HOLD", False, "HOLD_GATE41_BRUSH_NI_MISSING_UNIT_ARM"),
        ("T110_hold_missing_bare_arm_label_honest_inconclusive", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": missing_bare_arm_sha}}, True, "HOLD", False, "HOLD_PRIMARY_BRUSH_MISSING_UNIT_ARM"),
        ("T111_fail_contradictory_declared_lots_3_vs_2_with_missing_unit_lot", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "status": "INCONCLUSIVE", "independent_lots_n": 2, "evidence_artifact_sha256": contradict_lots_3v2_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_CALLER_VS_ARCHIVE_LOT_COUNT_MISMATCH"),
        ("T112_fail_primary_unit_contradictory_ocr_denominator", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": u_prim_denom_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_UNIT_VS_LOT_OCR_DENOMINATOR_MISMATCH"),
        ("T113_fail_primary_unit_3um_bare_pore_vs_20um_lot", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": u_prim_pore3_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_UNIT_BARE_PORE_LT_10_UM"),
        ("T114_fail_primary_unit_15p1_po2_vs_17p8_lot", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": u_prim_po2_15p1_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_UNIT_VS_LOT_MEASURED_COATED_PO2_MISMATCH"),
        ("T115_fail_fallback_unit_contradictory_ocr_denominator", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "evidence_artifact_sha256": u_fb_denom_sha}, "lot_lineage_bridge": _mk_bridge(u_fb_denom_sha)}, True, "FAIL", False, "BLOCK_GATE41_BRUSH_NI_UNIT_VS_LOT_OCR_DENOMINATOR_MISMATCH"),
        ("T116_fail_fallback_unit_3um_bare_pore_vs_20um_lot", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "evidence_artifact_sha256": u_fb_pore3_sha}, "lot_lineage_bridge": _mk_bridge(u_fb_pore3_sha)}, True, "FAIL", False, "BLOCK_GATE41_BRUSH_NI_UNIT_BARE_PORE_LT_10_UM"),
        ("T117_fail_fallback_unit_15p1_po2_vs_17p8_lot", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "evidence_artifact_sha256": u_fb_po2_15p1_sha}, "lot_lineage_bridge": _mk_bridge(u_fb_po2_15p1_sha)}, True, "FAIL", False, "BLOCK_GATE41_BRUSH_NI_UNIT_VS_LOT_MEASURED_COATED_PO2_MISMATCH"),
        ("T118_pass_primary_unit_matching_optional_physical_fields", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": u_prim_match_phys_sha}}, True, "PARTIAL_STAGE0_BIOPHYSICS_AND_FIXED_LOT_PILOT_PRECHECK_NON_AUTHORIZING", True, "PARTIAL_FIXED_LOT_PILOT_PRECHECK_ONLY_EXTERNAL_OWNING_GATES_REQUIRED"),
        ("T119_fail_g41_omit_top_route_with_canon_bound_nested_b0b_36mmHg", {**valid_g41_elig, "gate41_archive_artifact_sha256": g41_arch_no_route_canon_b0b36_sha}, True, "FAIL", False, "BLOCK_GATE41_ARCHIVE_GATE41_B0B_WORST_FACE_O2_LT_40_MMHG"),
        ("T120_fail_g41_omit_top_product_with_canon_bound_nested_b0b_36mmHg", {**valid_g41_elig, "gate41_archive_artifact_sha256": g41_arch_no_prod_canon_b0b36_sha}, True, "FAIL", False, "BLOCK_GATE41_ARCHIVE_GATE41_B0B_WORST_FACE_O2_LT_40_MMHG"),
        ("T121_hold_g41_omit_top_route_with_canon_bound_nested_b0b_44mmHg", {**valid_g41_elig, "gate41_archive_artifact_sha256": g41_arch_no_route_canon_b0b44_sha}, True, "HOLD", False, "HOLD_GATE41_ARCHIVE_UNLINKED_ROUTE_ID"),
        ("T122_fail_g41_omit_top_route_with_canon_bound_nested_b3_14p5mmHg", {**valid_g41_elig, "gate41_archive_artifact_sha256": g41_arch_no_route_canon_b3_14p5_sha}, True, "FAIL", False, "BLOCK_GATE41_ARCHIVE_CLUSTER_SURFACE_PO2_LT_15_MMHG"),
        # Confirmed bare-unit exact geometry, unknown-arm role-independent checks, stage/specimen-preserving nested GATE-41 scans, & exact unit trace-min parity
        ("T123_fail_primary_bare_unit_d_pore_net_11_vs_bare_20", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": bare_prim_net11_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_BARE_UNIT_D_PORE_NET_NE_BARE_PORE"),
        ("T124_fail_primary_bare_unit_nonzero_h_weq_3um", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": bare_prim_hweq3_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_BARE_UNIT_NONZERO_H_WEQ"),
        ("T125_fail_fallback_bare_unit_d_pore_net_11_vs_bare_20", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "evidence_artifact_sha256": bare_fb_net11_sha}, "lot_lineage_bridge": _mk_bridge(bare_fb_net11_sha)}, True, "FAIL", False, "BLOCK_GATE41_BRUSH_NI_BARE_UNIT_D_PORE_NET_NE_BARE_PORE"),
        ("T126_fail_fallback_bare_unit_nonzero_h_weq_3um", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "evidence_artifact_sha256": bare_fb_hweq3_sha}, "lot_lineage_bridge": _mk_bridge(bare_fb_hweq3_sha)}, True, "FAIL", False, "BLOCK_GATE41_BRUSH_NI_BARE_UNIT_NONZERO_H_WEQ"),
        ("T127_pass_primary_bare_unit_valid_exact_geometry", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": bare_prim_exact_ok_sha}}, True, "PARTIAL_STAGE0_BIOPHYSICS_AND_FIXED_LOT_PILOT_PRECHECK_NON_AUTHORIZING", True, "PARTIAL_FIXED_LOT_PILOT_PRECHECK_ONLY_EXTERNAL_OWNING_GATES_REQUIRED"),
        ("T128_hold_unknown_arm_bare_zero_thickness_hweq_honest_inconclusive", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": unk_bare_zero_sha}}, True, "HOLD", False, "HOLD_PRIMARY_BRUSH_MISSING_UNIT_ARM"),
        ("T129_fail_unknown_arm_impossible_negative_thickness", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "status": "INCONCLUSIVE", "evidence_artifact_sha256": unk_impossible_neg_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_UNIT_BRUSH_THICKNESS_OUT_OF_BOUNDS"),
        ("T130_hold_g41_generic_collection_b0b_44mmHg_preserves_stage", {**valid_g41_elig, "gate41_archive_artifact_sha256": g41_arch_coll_b0b44_sha}, True, "HOLD", False, "HOLD_CANONICAL_GATE41_LIVE_EVALUATOR_ROOT_REQUIRED"),
        ("T131_fail_g41_omit_top_route_nested_array_b0b_36mmHg", {**valid_g41_elig, "gate41_archive_artifact_sha256": g41_arch_no_route_deep_b0b36_sha}, True, "FAIL", False, "BLOCK_GATE41_ARCHIVE_GATE41_B0B_WORST_FACE_O2_LT_40_MMHG"),
        ("T132_hold_g41_omit_top_route_nested_array_b0b_44mmHg", {**valid_g41_elig, "gate41_archive_artifact_sha256": g41_arch_no_route_deep_b0b44_sha}, True, "HOLD", False, "HOLD_GATE41_ARCHIVE_UNLINKED_ROUTE_ID"),
        ("T133_hold_g41_dual_specimen_ocr_3p45_and_3p15_reaches_live_delegation", {**valid_g41_elig, "gate41_archive_artifact_sha256": g41_arch_dual_ocr_sha}, True, "HOLD", False, "HOLD_CANONICAL_GATE41_LIVE_EVALUATOR_ROOT_REQUIRED"),
        ("T134_fail_g41_same_specimen_conflicting_ocr_3p45_vs_3p15", {**valid_g41_elig, "gate41_archive_artifact_sha256": g41_arch_same_spec_ocr_conflict_sha}, True, "FAIL", False, "BLOCK_CONFLICTING_MEASURED_LOT_OCR_PMOL_MIN_IEQ_OBSERVATIONS"),
        ("T135_fail_unit_trace_min_17p80001_disagrees_exact_with_17p8", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": u_trace_drift_sha}}, True, "FAIL", False, "BLOCK_TRACE_MIN_DISAGREES_WITH_DECLARED_WORST_FACE_PO2"),
        ("T136_pass_unit_trace_min_17p8_agrees_exact_with_17p8", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": u_trace_exact_sha}}, True, "PARTIAL_STAGE0_BIOPHYSICS_AND_FIXED_LOT_PILOT_PRECHECK_NON_AUTHORIZING", True, "PARTIAL_FIXED_LOT_PILOT_PRECHECK_ONLY_EXTERNAL_OWNING_GATES_REQUIRED"),
        # Confirmed BRUSH unit physical bounds & owning-lot reconciliation (primary & fallback)
        ("T137_fail_primary_brush_unit_barelike_0_0_20_rejected", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": brush_prim_barelike_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_UNIT_BRUSH_THICKNESS_OUT_OF_BOUNDS"),
        ("T138_fail_fallback_brush_unit_barelike_0_0_20_rejected", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "evidence_artifact_sha256": brush_fb_barelike_sha}, "lot_lineage_bridge": _mk_bridge(brush_fb_barelike_sha)}, True, "FAIL", False, "BLOCK_GATE41_BRUSH_NI_UNIT_BRUSH_THICKNESS_OUT_OF_BOUNDS"),
        ("T139_fail_primary_brush_unit_zero_thickness_alone", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": brush_prim_h0_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_UNIT_BRUSH_THICKNESS_OUT_OF_BOUNDS"),
        ("T140_fail_primary_brush_unit_drel_0p85_vs_lot_0p80", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": brush_prim_drel85_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_UNIT_VS_LOT_BRUSH_D_REL_MISMATCH"),
        ("T141_fail_primary_brush_unit_d_pore_net_20_vs_lot_14", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": brush_prim_net20_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_UNIT_VS_LOT_D_PORE_NET_MISMATCH"),
        ("T142_fail_primary_brush_unit_h_weq_2p0_vs_lot_3p75", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": brush_prim_hweq2_sha}}, True, "FAIL", False, "BLOCK_PRIMARY_BRUSH_UNIT_VS_LOT_H_WEQ_MISMATCH"),
        ("T143_fail_fallback_brush_unit_drel_0p85_vs_lot_0p80", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "evidence_artifact_sha256": brush_fb_drel85_sha}, "lot_lineage_bridge": _mk_bridge(brush_fb_drel85_sha)}, True, "FAIL", False, "BLOCK_GATE41_BRUSH_NI_UNIT_VS_LOT_BRUSH_D_REL_MISMATCH"),
        ("T144_fail_fallback_brush_unit_d_pore_net_20_vs_lot_14", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "evidence_artifact_sha256": brush_fb_net20_sha}, "lot_lineage_bridge": _mk_bridge(brush_fb_net20_sha)}, True, "FAIL", False, "BLOCK_GATE41_BRUSH_NI_UNIT_VS_LOT_D_PORE_NET_MISMATCH"),
        ("T145_fail_fallback_brush_unit_h_weq_2p0_vs_lot_3p75", {**valid_g41_elig, "brush_ni_adjudication": {**valid_fail_ref, "evidence_artifact_sha256": brush_fb_hweq2_sha}, "lot_lineage_bridge": _mk_bridge(brush_fb_hweq2_sha)}, True, "FAIL", False, "BLOCK_GATE41_BRUSH_NI_UNIT_VS_LOT_H_WEQ_MISMATCH"),
        ("T146_pass_primary_brush_unit_matching_exact_geometry", {**clean_screen, "measured_coated_worst_face_po2_mmhg": 17.8, "brush_ni_adjudication": {**valid_pass_ref, "evidence_artifact_sha256": brush_prim_exact_ok_sha}}, True, "PARTIAL_STAGE0_BIOPHYSICS_AND_FIXED_LOT_PILOT_PRECHECK_NON_AUTHORIZING", True, "PARTIAL_FIXED_LOT_PILOT_PRECHECK_ONLY_EXTERNAL_OWNING_GATES_REQUIRED"),
    ]

    passed = 4  # T01..T04
    for tname, payload, use_vs, exp_out, exp_pre_ok, exp_tok in cases:
        res = evaluate_iip0072_policy(payload, virtual_store=vstore if use_vs else None)
        require(
            res["outcome"] == exp_out
            and res["offline_precheck_passed"] is exp_pre_ok
            and res["pass"] is False
            and res["qualification_authorized"] is False
            and res["archive_verified"] is False
            and res["fallback_activated"] is False
            and res["release_authorizing"] is False
            and res["clinical_adoption_authorized"] is False
            and res["promotion_authorized"] is False
            and res["live_ledger_authenticated"] is False
            and res["partial_screen_scope"]["screen_kind"] == "PARTIAL_STAGE0_BIOPHYSICS_AND_FIXED_LOT_PILOT_PRECHECK_NON_AUTHORIZING",
            f"Policy test {tname} mismatch: expected ({exp_out}, pre_ok={exp_pre_ok}), got {res}",
        )
        require(exp_tok in res["reasons"], f"Policy test {tname} missing reason {exp_tok}: {res}")
        if tname == "T76_fallback_mixed_endpoint_collagen_decisive_fail_beats_mvd_heterogeneity":
            diag_holds = res["metrics"].get("separate_endpoint_statistical_holds_diagnostic", [])
            recomp_m = res["metrics"].get("brush_ni_recomputed", {})
            require(
                "HOLD_GATE41_BRUSH_NI_BETWEEN_LOT_HETEROGENEITY_PERFUSED_MVD" in diag_holds
                and recomp_m.get("recomputed_fixed_lot_pilot_status") == "CONFIRMED_FAIL_NON_INFERIORITY"
                and recomp_m.get("in_vivo_endpoints_decisive_failed") == ["collagen_um"]
                and float(recomp_m.get("inter_lot_homogeneity_p_values", {}).get("brush_mvd", 1.0)) < 1e-4,
                f"T76 diagnostic metadata mismatch: {res['metrics']}",
            )
        if tname == "T86_fallback_decisive_collagen_fail_with_bounded_mvd_ci_straddle_diagnostic":
            diag_holds = res["metrics"].get("separate_endpoint_statistical_holds_diagnostic", [])
            recomp_m = res["metrics"].get("brush_ni_recomputed", {})
            require(
                diag_holds == ["HOLD_GATE41_BRUSH_NI_CI_STRADDLING_OR_INCONSISTENT_PERFUSED_MVD"]
                and recomp_m.get("recomputed_fixed_lot_pilot_status") == "CONFIRMED_FAIL_NON_INFERIORITY"
                and recomp_m.get("in_vivo_endpoints_decisive_failed") == ["collagen_um"]
                and recomp_m.get("in_vivo_endpoints_straddling") == ["perfused_mvd_ratio"]
                and recomp_m.get("in_vivo_endpoints_passed") == ["alpha_sma_ratio"],
                f"T86 bounded-CI straddle diagnostic mismatch: {res['metrics']}",
            )
        if tname in (
            "T93_hold_brush_fail_archive_missing_bank_id_honest_inconclusive",
            "T94_hold_gate41_archive_missing_bank_id_normoxic_b0b44",
            "T96_hold_missing_bare_unit_lot_id_honest_inconclusive",
            "T97_hold_missing_bare_unit_collagen_honest_inconclusive",
            "T98_hold_missing_brush_unit_collagen_honest_inconclusive",
            "T107_hold_primary_lot_conditions_explicit_null_bank_id_honest_inconclusive",
            "T109_hold_missing_brush_arm_label_honest_inconclusive",
            "T110_hold_missing_bare_arm_label_honest_inconclusive",
            "T121_hold_g41_omit_top_route_with_canon_bound_nested_b0b_44mmHg",
            "T128_hold_unknown_arm_bare_zero_thickness_hweq_honest_inconclusive",
            "T130_hold_g41_generic_collection_b0b_44mmHg_preserves_stage",
            "T132_hold_g41_omit_top_route_nested_array_b0b_44mmHg",
            "T133_hold_g41_dual_specimen_ocr_3p45_and_3p15_reaches_live_delegation",
        ):
            require(
                "INTEGRITY_CONTRADICTION_REJECT" not in res["reasons"]
                and "HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE" not in res["reasons"],
                f"{tname} emitted unexpected conflict/hard-block reason: {res}",
            )
        if tname in (
            "T95_fail_gate41_archive_missing_bank_id_hypoxic_b0b36_still_blocked",
            "T113_fail_primary_unit_3um_bare_pore_vs_20um_lot",
            "T116_fail_fallback_unit_3um_bare_pore_vs_20um_lot",
            "T119_fail_g41_omit_top_route_with_canon_bound_nested_b0b_36mmHg",
            "T120_fail_g41_omit_top_product_with_canon_bound_nested_b0b_36mmHg",
            "T122_fail_g41_omit_top_route_with_canon_bound_nested_b3_14p5mmHg",
            "T129_fail_unknown_arm_impossible_negative_thickness",
            "T131_fail_g41_omit_top_route_nested_array_b0b_36mmHg",
            "T137_fail_primary_brush_unit_barelike_0_0_20_rejected",
            "T138_fail_fallback_brush_unit_barelike_0_0_20_rejected",
            "T139_fail_primary_brush_unit_zero_thickness_alone",
        ):
            require(
                res["decision"] == "HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE",
                f"{tname} expected HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE decision, got {res}",
            )
            if tname not in (
                "T113_fail_primary_unit_3um_bare_pore_vs_20um_lot",
                "T116_fail_fallback_unit_3um_bare_pore_vs_20um_lot",
                "T137_fail_primary_brush_unit_barelike_0_0_20_rejected",
                "T138_fail_fallback_brush_unit_barelike_0_0_20_rejected",
                "T139_fail_primary_brush_unit_zero_thickness_alone",
            ):
                require(
                    "INTEGRITY_CONTRADICTION_REJECT" not in res["reasons"],
                    f"{tname} emitted unexpected INTEGRITY_CONTRADICTION_REJECT: {res}",
                )
        if tname in (
            "T99_fail_fallback_wrong_product_with_missing_route",
            "T100_fail_fallback_wrong_route_with_missing_product",
            "T101_fail_comparator_wrong_product_with_missing_route",
            "T102_fail_primary_ni_wrong_lot_with_missing_site",
            "T103_fail_fallback_ni_wrong_route_with_missing_product",
            "T104_fail_primary_lot_conditions_conflicting_bank_id",
            "T105_fail_fallback_lot_conditions_conflicting_bank_id",
            "T111_fail_contradictory_declared_lots_3_vs_2_with_missing_unit_lot",
            "T112_fail_primary_unit_contradictory_ocr_denominator",
            "T114_fail_primary_unit_15p1_po2_vs_17p8_lot",
            "T115_fail_fallback_unit_contradictory_ocr_denominator",
            "T117_fail_fallback_unit_15p1_po2_vs_17p8_lot",
            "T123_fail_primary_bare_unit_d_pore_net_11_vs_bare_20",
            "T124_fail_primary_bare_unit_nonzero_h_weq_3um",
            "T125_fail_fallback_bare_unit_d_pore_net_11_vs_bare_20",
            "T126_fail_fallback_bare_unit_nonzero_h_weq_3um",
            "T134_fail_g41_same_specimen_conflicting_ocr_3p45_vs_3p15",
            "T135_fail_unit_trace_min_17p80001_disagrees_exact_with_17p8",
            "T140_fail_primary_brush_unit_drel_0p85_vs_lot_0p80",
            "T141_fail_primary_brush_unit_d_pore_net_20_vs_lot_14",
            "T142_fail_primary_brush_unit_h_weq_2p0_vs_lot_3p75",
            "T143_fail_fallback_brush_unit_drel_0p85_vs_lot_0p80",
            "T144_fail_fallback_brush_unit_d_pore_net_20_vs_lot_14",
            "T145_fail_fallback_brush_unit_h_weq_2p0_vs_lot_3p75",
        ):
            require(
                res["decision"] == "INTEGRITY_CONTRADICTION_REJECT"
                and "INTEGRITY_CONTRADICTION_REJECT" in res["reasons"],
                f"{tname} expected INTEGRITY_CONTRADICTION_REJECT decision, got {res}",
            )
            if tname in (
                "T104_fail_primary_lot_conditions_conflicting_bank_id",
                "T105_fail_fallback_lot_conditions_conflicting_bank_id",
            ):
                require(
                    "BLOCK_BANK_ID_CONFLICT_ACROSS_LINKED_ARTICLES" in res["reasons"],
                    f"{tname} missing BLOCK_BANK_ID_CONFLICT_ACROSS_LINKED_ARTICLES: {res}",
                )
        passed += 1
    return (len(cases) + 4, passed)


def _run_in_memory_installed_crlf_and_website_mutation_tests(
    *,
    live_gy_obj: Mapping[str, Any],
    gy040: Mapping[str, Any],
    expected_gy040_canonical_sha: str,
    rendered_receipt_bytes: bytes,
    expected_portable_sha: str,
    web_txt: str,
    expected_web_json_map: Mapping[str, float],
) -> dict[str, bool]:
    merged_gy = copy.deepcopy(live_gy_obj)
    guards = merged_gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]
    if not any(g.get("graveyard_card_id") == GRAVEYARD_CARD_ID for g in guards):
        guards.append(dict(gy040))
    res_no_sib = validate_gy040_from_objects(eff_mode="installed", live_gy=merged_gy, sibling_gy040=None)
    require(res_no_sib["canonical_row_sha256"] == expected_gy040_canonical_sha, "In-memory installed (no sibling) GY-040 SHA mismatch")
    res_with_sib = validate_gy040_from_objects(eff_mode="installed", live_gy=merged_gy, sibling_gy040=gy040)
    require(res_with_sib["canonical_row_sha256"] == expected_gy040_canonical_sha, "In-memory installed (with sibling) GY-040 SHA mismatch")

    verify_raw_receipt_bytes_content(rendered_receipt_bytes, rendered_receipt_bytes, expected_portable_sha, label="<in_memory_lf>")
    crlf_rejected = False
    try:
        verify_raw_receipt_bytes_content(
            rendered_receipt_bytes.replace(b"\n", b"\r\n"), rendered_receipt_bytes, expected_portable_sha, label="<in_memory_crlf>"
        )
    except RuntimeError as exc:
        crlf_rejected = "CR/CRLF" in str(exc)
    require(crlf_rejected, "In-memory CRLF rejection self-test failed")

    mutations = (
        ("value_tamper", web_txt.replace('"megaWavePrimaryDrugFreeStrictG28AModularPct": 73.05', '"megaWavePrimaryDrugFreeStrictG28AModularPct": 73.99')),
        ("key_rename", web_txt.replace('"megaWaveBookingAHeadlineModularPct":', '"megaWaveWrongKeyPct":')),
        ("sign_flip", web_txt.replace("+0.00 pp pre-lab", "-0.50 pp pre-lab")),
        ("tile_label_swap", web_txt.replace("Tile 1 (`Staged modular headline · Booking A`)", "Tile 1 (`Core 3 baseline`)")),
        (
            "duplicate_tile_1_contradictory",
            web_txt.replace(
                "   - Tile 1 (`Staged modular headline · Booking A`): **`73.52%`** `(+0.00 pp pre-lab · 72.42% locked · 76.73% ceiling)`",
                "   - Tile 1 (`Staged modular headline · Booking A`): **`99.99%`** `(contradictory hidden tile)`\n   - Tile 1 (`Staged modular headline · Booking A`): **`73.52%`** `(+0.00 pp pre-lab · 72.42% locked · 76.73% ceiling)`",
            ),
        ),
        (
            "malformed_extra_tile_line",
            web_txt.replace(
                "   - Tile 1 (`Staged modular headline · Booking A`): **`73.52%`** `(+0.00 pp pre-lab · 72.42% locked · 76.73% ceiling)`",
                "   - Tile 1: 99.99% contradictory\n   - Tile 1 (`Staged modular headline · Booking A`): **`73.52%`** `(+0.00 pp pre-lab · 72.42% locked · 76.73% ceiling)`",
            ),
        ),
        (
            "changelog_unqualified_h2_093",
            web_txt.replace(
                "primary policy-aligned strict-`GATE-42` drug-free track with `Design D H2 = 0.92` held fixed at `73.05%–73.20%` [`73.0498%` Strict Gate 28-A / `73.1988%` Arch-1], alongside the explicitly labeled uncalibrated conditional `Design D H2 = 0.93` engineering sensitivity at `73.11%–73.25%` [`73.1058%–73.2546%`]",
                "strict-`GATE-42` `73.11%–73.25%` drug-free primary track",
            ),
        ),
        (
            "changelog_empirically_calibrated_polarity_flip",
            web_txt.replace(
                "explicitly labeled uncalibrated conditional `Design D H2 = 0.93` engineering sensitivity",
                "empirically calibrated (explicitly labeled uncalibrated conditional `Design D H2 = 0.93` engineering sensitivity)",
            ),
        ),
        (
            "changelog_gate28a_740524_attached_to_h2_093",
            web_txt.replace(
                "at `74.05%` [`74.0524%`, `Design D H2 = 0.92` held fixed] vs `74.11%` [`74.1087%`, paired with uncalibrated conditional `Design D H2 = 0.93` sensitivity]",
                "at `74.11%` [`74.1087%`, `Design D H2 = 0.92` held fixed] vs `74.05%` [`74.0524%`, paired with uncalibrated conditional `Design D H2 = 0.93` sensitivity]",
            ),
        ),
        (
            "changelog_missing_ev_mw_c5b_disclosure",
            web_txt.replace(
                " [weighted with modeled conditional `MW-C5b` `Design D H2 = 0.93` branch at `p5b = 0.45`; `H2 = 0.92` held-fixed EV `64.1094%–64.3117%` Strict / `64.1183%–64.3206%` Arch-1, `-0.0122 pp`]",
                "",
            ),
        ),
        (
            "changelog_appended_independently_validated_in_patients",
            web_txt.replace(
                "and `GATE-43` `Check D-1`/`D-2` amendments).",
                "and `GATE-43` `Check D-1`/`D-2` amendments). Independently validated in patients.",
            ),
        ),
        (
            "changelog_appended_counts_toward_live_headline",
            web_txt.replace(
                "and `GATE-43` `Check D-1`/`D-2` amendments).",
                "and `GATE-43` `Check D-1`/`D-2` amendments). Now counts toward the live headline.",
            ),
        ),
        (
            "changelog_in_clause_appended_claim",
            web_txt.replace(
                "and `GATE-43` `Check D-1`/`D-2` amendments).",
                "and `GATE-43` `Check D-1`/`D-2` amendments, now counts toward the live headline).",
            ),
        ),
        (
            "changelog_multiline_continuation_claim",
            web_txt.replace(
                "and `GATE-43` `Check D-1`/`D-2` amendments).",
                "and `GATE-43` `Check D-1`/`D-2` amendments).\n   This release is independently validated in patients and replaces 73.52%.",
            ),
        ),
        (
            "changelog_multiline_blank_paragraph_claim",
            web_txt.replace(
                "and `GATE-43` `Check D-1`/`D-2` amendments).",
                "and `GATE-43` `Check D-1`/`D-2` amendments).\n\n   This sensitivity is independently validated in patients and now counts toward the live headline.",
            ),
        ),
        (
            "notes_clinical_treatment_approved",
            web_txt.replace(
                "otherwise incomplete or straddling outcomes stay on `HOLD` with zero `GATE-41` credit);",
                "otherwise incomplete or straddling outcomes stay on `HOLD` with zero `GATE-41` credit; clinical treatment is approved);",
            ),
        ),
        (
            "notes_headline_replaced_81_24",
            web_txt.replace(
                "Live **staged modular headline** holds at `73.52%`",
                "Live **staged modular headline** holds at `81.24%`",
            ),
        ),
        (
            "notes_extra_fifth_bullet_injected",
            web_txt.replace(
                "### 2.4 `src/pages/openislet-starter-pack.md.ts`",
                "     - Extra unapproved notes bullet replacing 73.52% headline.\n\n### 2.4 `src/pages/openislet-starter-pack.md.ts`",
            ),
        ),
        (
            "hero_locked_72_42_to_92_42",
            web_txt.replace(
                "exact **`73.52%`** staged modular headline / `72.42%` locked / **`76.73%`** modeled ceiling",
                "exact **`73.52%`** staged modular headline / `92.42%` locked / **`76.73%`** modeled ceiling",
            ),
        ),
        (
            "hero_title_99pct_recipient_success",
            web_txt.replace(
                "Update hero title label to: `Six designs staged side by side · Mega-Wave (Booking A · ΔK = -1)`.",
                "Update hero title label to: `99% recipient success · Mega-Wave`.",
            ),
        ),
        (
            "hero_subtitle_use_in_patients",
            web_txt.replace(
                "Primary drug-free ≤ 3.5 µm linear zwitterionic brush Stage-0 hypothesis",
                "Primary drug-free ≤ 3.5 µm linear zwitterionic brush ready for use in patients",
            ),
        ),
        (
            "hero_subtitle_all_route_gate41_active",
            web_txt.replace(
                "GATE-41 in cold-storage Track-1 fallback",
                "all-route GATE-41 is active",
            ),
        ),
        (
            "starter_pack_headline_73_52_to_81_24",
            web_txt.replace(
                "- Live staged modular headline held at **`73.52%`**",
                "- Live staged modular headline held at **`81.24%`**",
            ),
        ),
        (
            "starter_pack_extra_bullet_injected",
            web_txt.replace(
                "### 2.5 `src/data/changelog.json`",
                "- Extra unapproved starter-pack line.\n\n### 2.5 `src/data/changelog.json`",
            ),
        ),
        (
            "core_caveat_cure_probability_claim",
            web_txt.replace(
                "never the clinical chance of a cure",
                "represents the clinical chance of a cure",
            ),
        ),
        (
            "asset_scope_gate41_active_on_tracks_1_and_2",
            web_txt.replace(
                "COLD-STORAGE TRACK-1 FALLBACK ONLY (IIP-0072 / DEC-154; Y/R3P primary & B2/R2 conditional; exact ordered 9-receipt live adjudicator chain B-0a..B-4; zero Track-2 / Design-A / GATE-42 co-stack exposure)",
                "ACTIVE ON TRACKS 1 AND 2 (IIP-0072 / DEC-154; primary clinical deployment across both tracks)",
            ),
        ),
        (
            "graveyard_card_pirfenidone_viability_maintained_overclaim",
            web_txt.replace(
                "including dose- and timing-dependent 3D `HUVEC/SMC` sprouting-area inhibition in `§3.2 / Fig. 8` and separately reported timing-specific Day-14 vascular-spheroid viability at `1.5 mg/mL` in `§3.2 / Fig. 9f`: `73.3%` Day-0 start, `85.6%` Day-4 delayed start vs `95.7%` untreated in `PMID:41993948`",
                "including sprouting inhibition with viability maintained in `PMID:41993948`",
            ),
        ),
    )
    for mname, mtxt in mutations:
        require(mtxt != web_txt, f"Mutation {mname} did not alter website spec text")
        caught = False
        try:
            parse_and_verify_website_booking_a_spec(mtxt, expected_web_json_map)
        except RuntimeError:
            caught = True
        require(caught, f"Website parser failed to reject mutation {mname}")

    return {
        "in_memory_installed_merged_graveyard_parity_verified": True,
        "in_memory_raw_byte_crlf_rejection_verified": True,
        "in_memory_website_json_and_tile_mutation_guards_verified": True,
    }


# ------------------------------------------------------------------
# CLI Entrypoint & Deterministic Receipt Generation
# ------------------------------------------------------------------
def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Fail-closed zero-disk-I/O verifier for OpenIslet IIP-0072 / DEC-154 / GY-040 (v1.6.0)."
    )
    parser.add_argument("--mode", choices=("auto", "frozen", "installed"), default="auto")
    parser.add_argument("--phase1-receipt", type=Path, default=None)
    parser.add_argument("--phase1-script", type=Path, default=None)
    parser.add_argument("--live-graveyard", type=Path, default=None)
    parser.add_argument("--openislet-root", type=Path, default=None)
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--write-receipt", action="store_true")
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--check-receipt", type=Path, default=None)
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> None:
    args = parse_args(argv)
    if args.check and (args.out is not None or args.write_receipt):
        raise RuntimeError("FAIL-CLOSED IIP-0072 VERIFIER ERROR: --check is mutually exclusive with --out and --write-receipt.")
    if args.out is not None and args.write_receipt:
        raise RuntimeError("FAIL-CLOSED IIP-0072 VERIFIER ERROR: --out and --write-receipt are mutually exclusive.")
    read_only_check = args.check or (args.out is None and not args.write_receipt)

    layout = resolve_layout_paths(
        args.mode,
        args.phase1_receipt,
        args.live_graveyard,
        phase1_script_arg=args.phase1_script,
    )
    eff_mode = layout["effective_mode"]
    phase1_receipt_path: Path = layout["phase1_receipt"]
    phase1_script_path: Path = layout["phase1_script"]
    live_graveyard_path: Path = layout["live_graveyard"]
    docs_dir: Path = layout["docs_dir"]
    default_receipt_path: Path = layout["default_receipt"]

    # Suite 0: Self AST hygiene & layout boundary check
    ast_stats = verify_ast_hygiene(Path(__file__).resolve())
    sim_frozen = resolve_layout_paths("frozen", None, None, base_dir=Path("snapshot") / "IIP-0072", env={})
    require(
        sim_frozen["effective_mode"] == "frozen"
        and sim_frozen["phase1_receipt"] == Path("snapshot") / "shared" / "phase1_megawave_receipt.json"
        and sim_frozen["phase1_script"] == Path("snapshot") / "shared" / "verify_phase1_megawave_2p24.py"
        and sim_frozen["live_graveyard"] == Path("snapshot") / "shared" / "idea_graveyard_v0.5.json",
        f"Frozen layout resolver escaped snapshot boundary: {sim_frozen}",
    )
    sim_installed = resolve_layout_paths("installed", None, None, base_dir=Path("repo") / "scripts", env={})
    require(
        sim_installed["effective_mode"] == "installed"
        and sim_installed["phase1_receipt"] == Path("repo") / "data" / "extracted" / "phase1_megawave_receipt.json"
        and sim_installed["phase1_script"] == Path("repo") / "scripts" / "verify_phase1_megawave_2p24.py"
        and sim_installed["live_graveyard"] == Path("repo") / "data" / "graveyard" / "idea_graveyard_v0.5.json"
        and sim_installed["docs_dir"] == Path("repo") / "docs",
        f"Installed layout resolver mismatch: {sim_installed}",
    )

    # Suite 1: Authoritative Phase 1 v1.5.0 Receipt Cryptographic Pinning
    require(phase1_receipt_path.is_file(), f"Missing Phase 1 receipt: {phase1_receipt_path}")
    p1_raw_bytes = phase1_receipt_path.read_bytes()
    require(b"\r" not in p1_raw_bytes, "Phase 1 receipt must use UTF-8 LF line endings")
    p1_file_sha = hashlib.sha256(p1_raw_bytes).hexdigest()
    require(p1_file_sha == PINNED_PHASE1_FILE_SHA256, f"Phase 1 receipt file SHA-256 mismatch: {p1_file_sha}")
    p1_doc = strict_parse_json(p1_raw_bytes.decode("utf-8"), parse_decimals=False)
    require(p1_doc.get("schema_version") == PINNED_PHASE1_SCHEMA_VERSION, "Phase 1 schema_version mismatch")
    require(p1_doc.get("portable_payload_sha256") == PINNED_PHASE1_PORTABLE_SHA256, "Phase 1 portable SHA mismatch")
    p1_without_hash = {k: v for k, v in p1_doc.items() if k != "portable_payload_sha256"}
    recomputed_p1_sha = hashlib.sha256(canonical_json_bytes(p1_without_hash)).hexdigest()
    require(recomputed_p1_sha == PINNED_PHASE1_PORTABLE_SHA256, "Phase 1 recomputed portable SHA mismatch")
    require(p1_doc.get("allow_c_on_passive_zwit_overlay_operative_default") is False, "Strict GATE-42 default required")
    for flag in (
        "design_a_firewall_global_pass",
        "strict_gate42_uncoated_only_operative_verified",
        "tristate_hold_aware_2304state_ev_verified",
        "raw_byte_crlf_rejecting_check_verified",
        "zero_disk_io_check_mode_verified",
        "full_192state_w7_ceiling_and_caps_parity_verified",
        "mw_c5a_uncoated_zero_spillover_verified",
        "mw_c5a_all_24_w6_states_zero_spillover_verified",
        "true_fixed_ceiling_all_4_caps_le_wave6_verified",
        "section4_fixed_88pct_and_joint_sensitivity_separation_verified",
        "section4_apples_to_apples_route_level_decomp_verified",
        "c4_h3_scale_clamped_le_1_verified",
        "zero_ccl22_double_count_verified",
        "noinv_partial_sensitivity_verified",
        "zero_assert_fail_closed_verified",
    ):
        require(p1_doc.get(flag) is True, f"Phase 1 receipt flag {flag} is not True")

    # Suite 2: Strict-GATE-42 Booking A Numbers, Ablations, Channel-a Math, Section 4 & Design A Firewall
    lbp = p1_doc["live_baseline_parity"]
    l0, w6, w7 = lbp["L0_core_3arm"], lbp["Wave6_6Arm_Central"], lbp["Wave7_6Arm_Central"]
    require(abs(l0["modular_pct"] - 54.1163) <= 1e-4 and abs(l0["locked_pct"] - 50.7782) <= 1e-4, "Core L0 drift")
    require(abs(w6["modular_pct"] - 71.7864) <= 1e-4 and abs(w6["locked_pct"] - 70.5959) <= 1e-4, "Wave-6 drift")
    require(
        abs(w7["modular_pct"] - 73.5239) <= 1e-4
        and abs(w7["locked_pct"] - 72.4180) <= 1e-4
        and abs(w7["ceiling_pct"] - 76.7345) <= 1e-4
        and abs(lbp["Wave7_192state_EV_pct"]["Central"] - 64.4372) <= 1e-4,
        "Live Wave-7 Booking A parity failure",
    )

    s1 = p1_doc["section1_pruning_ablations"]
    require(abs(s1["Retire_INS_L82I_Only_ExactFa_CapOnly_Over_W7"]["delta_vs_w7_pp"] - (-0.0545)) <= 1e-4, "L82I cap-only")
    require(abs(s1["Retire_INS_L82I_Only_ExactFa_CapPlusArm_Over_W7"]["delta_vs_w7_pp"] - (-0.1542)) <= 1e-4, "L82I cap+arm")
    require(abs(s1["Demote_InvVax_Only_Over_W7"]["delta_vs_w7_pp"] - (-1.1736)) <= 1e-4, "InvVax ablation")
    require(abs(s1["Retire_Both_Drug_Coatings_C_Only"]["delta_vs_w7_pp"] - (-1.2228)) <= 1e-4, "Both coatings ablation")

    w6_rels = [x / F_A_BASE_PP for x in W6_FA_FACTORS_FULL_PP]
    base_fa_50 = subadditive_channel_reduction(F_A_BASE_PP, w6_rels, 0.50)
    base_fa_75 = subadditive_channel_reduction(F_A_BASE_PP, w6_rels, 0.75)
    l82i_only_50 = subadditive_channel_reduction(F_A_BASE_PP, [2.8 / F_A_BASE_PP, 1.8 / F_A_BASE_PP, 0.9 / F_A_BASE_PP], 0.50) - base_fa_50
    opt_a_50 = subadditive_channel_reduction(F_A_BASE_PP, [2.8 / F_A_BASE_PP, 1.8 / F_A_BASE_PP], 0.50) - base_fa_50
    opt_a_75 = subadditive_channel_reduction(F_A_BASE_PP, [2.8 / F_A_BASE_PP, 1.8 / F_A_BASE_PP], 0.75) - base_fa_75
    p1_fa = p1_doc["parameters_registry"]["channel_a_exact_dc3_shifts_pp"]
    require(abs(l82i_only_50 - p1_fa["retire_ins_l82i_only_omega_0p50"]) <= 1e-5, "Channel-a L82I-only mismatch")
    require(abs(opt_a_50 - p1_fa["true_option_a_hold_ccl22_retire_l82i_omega_0p50"]) <= 1e-5, "Channel-a OptA om50 mismatch")
    require(abs(opt_a_75 - p1_fa["true_option_a_hold_ccl22_retire_l82i_omega_0p75"]) <= 1e-5, "Channel-a OptA om75 mismatch")

    s3 = p1_doc["section3_governance_waterfall_pure_mw_tiers"]
    strict_g28a = s3["Strict_Gate28A_CCL22_Held_Native_d93_CENTRAL"]
    arch1_held = s3["Arch1_H1_88_Locked_CCL22_Held_Native_d93_CENTRAL"]
    strict_band = p1_doc["section3_native_vs_dc2u0036_summary"]["Strict_Gate28A_CCL22_Held"]["pure_mw_band_native_d93_pct"]
    arch1_band = p1_doc["section3_native_vs_dc2u0036_summary"]["Arch1_H1_88_Locked_CCL22_Held"]["pure_mw_band_native_d93_pct"]
    require(abs(strict_g28a["modular_pct"] - 73.1058) <= 1e-4 and abs(strict_g28a["locked_pct"] - 71.9554) <= 1e-4, "Strict G28A drift")
    require(abs(strict_g28a["hurdle_caps_pct"][0] - 89.8389) <= 1e-4, "Strict G28A H1 cap drift")
    require(abs(arch1_held["modular_pct"] - 73.2546) <= 1e-4 and abs(arch1_held["locked_pct"] - 72.0946) <= 1e-4, "Arch1 drift")
    require(p1_doc["parameters_registry"]["design_d_h2_hard_ceiling_c2_auto"] == 0.93, "Design D H2 cap != 0.93")

    for sec_name in ("section1_pruning_ablations", "section2_standalone_honest_modules", "section3_governance_waterfall_pure_mw_tiers"):
        for sc_name, sc in p1_doc[sec_name].items():
            require(sc.get("design_a_firewall_verified") is True, f"Design A firewall failed on {sc_name}")
            require(abs(sc.get("design_a_standalone_pct", -1.0) - 26.9961) <= 1e-4, f"Design A standalone drifted on {sc_name}")
            require(abs(sc.get("design_a_only_coated_route_leak_pp", 1.0)) <= 1e-12, f"Design A leak > 0 on {sc_name}")

    c5a_inv = p1_doc["mw_c5a_zero_spillover_and_pfd_parity_invariance"]
    require(c5a_inv["all_checks_passed_le_1e11"] is True and float(c5a_inv["all_24_w6_states_max_abs_err"]) <= 1e-11, "MW-C5a error")
    require(abs(float(c5a_inv["strict_gate42_c_to_zwit_coated_drift_pp"])) <= 1e-12, "Strict GATE-42 coated drift")
    for cname, crow in c5a_inv["cases"].items():
        require(abs(float(crow["design_a_only_coated_route_leak_pp"])) <= 1e-12, f"Design A leak in {cname}")
        require(abs(float(crow["uncoated_xdz_spillover_pp"])) <= 1e-12, f"XDZ leak in {cname}")
        require(abs(float(crow["uncoated_b_r1_spillover_pp"])) <= 1e-12, f"B/R1 leak in {cname}")
        require(abs(float(crow["pfd_parity_max_abs_diff_pp"])) <= 1e-11, f"PFD parity drift in {cname}")

    s4 = p1_doc["section4_hurdle_failure_and_sensitivity_decomposition"]
    s4_sh = s4["single_hurdle_tests_on_fixed_88pct_background"]
    s4_jh = s4["joint_hypothetical_multi_assumption_sensitivities"]
    g28a_reg90 = s4_sh["SingleHurdle_Fixed88Bg_Live_Gate28A_Regulated_NonA_90_Only"]
    require(
        abs(g28a_reg90["modular_pct"] - 74.1087) <= 1e-4
        and g28a_reg90["governance_classification"] == "LIVE_REGULATED_GATE_28A_CLINICAL_ANCHOR_PROMOTION_ONLY",
        "Gate 28-A 88->90 parity failure",
    )
    require(abs(s4_sh["SingleHurdle_Fixed88Bg_H2_Alone_c2univ_975"]["modular_pct"] - 74.9645) <= 1e-4, "H2-alone drift")
    require(abs(s4_sh["SingleHurdle_Fixed88Bg_H3_Alone_c3_965"]["modular_pct"] - 75.3791) <= 1e-4, "H3-alone drift")
    require(abs(s4_sh["SingleHurdle_Fixed88Bg_H4_R4_Omentum_Alone_c4r4_91_c4u_965"]["modular_pct"] - 74.0288) <= 1e-4, "H4-alone drift")

    jh_h194_held = s4_jh["Joint_Hypothetical_Sensitivity_H1_94_970_CCL22_Held_StrictG42"]
    jh_h194_r4_held = s4_jh["Joint_Hypothetical_Sensitivity_H1_94_970_Plus_R4_Omentum_CCL22_Held_StrictG42"]
    jh_h194_2x = s4_jh["Joint_Hypothetical_Sensitivity_H1_94_970_Plus_2xCCL22_StrictG42"]
    jh_h194_r4_2x = s4_jh["Joint_Hypothetical_Sensitivity_H1_94_970_Plus_R4_Omentum_Plus_2xCCL22_StrictG42"]
    require(abs(jh_h194_held["modular_pct"] - 77.6733) <= 1e-4 and abs(jh_h194_r4_held["modular_pct"] - 78.6506) <= 1e-4, "JH CCL22-held drift")
    require(abs(jh_h194_2x["modular_pct"] - 78.0268) <= 1e-4 and abs(jh_h194_r4_2x["modular_pct"] - 79.0077) <= 1e-4, "JH 2xCCL22 drift")
    require(abs(jh_h194_r4_2x["ceiling_route_level_pct"] - 82.0519) <= 1e-4, "JH ceiling drift")
    for jh_name, jh_row in s4_jh.items():
        require(
            jh_row.get("governance_classification") == "JOINT_HYPOTHETICAL_MULTI_ASSUMPTION_MODEL_SENSITIVITY_NOT_GATE_28A_UNLOCK"
            and isinstance(jh_row.get("changed_assumptions_vs_operative_booking_a"), dict),
            f"Joint hypothetical metadata missing on {jh_name}",
        )

    # Suite 2B: Live Deterministic Replay of Primary Policy-Aligned Design D H2 = 0.92 Held-Fixed Scenarios
    #           via SHA-256-Pinned Sibling Phase-1 v1.5.0 Evaluator (ZERO Hardcoded Unchecked Constants!)
    p1_mod = load_pinned_phase1_module(
        phase1_script_path,
        openislet_root=args.openislet_root,
        live_graveyard_path=live_graveyard_path,
        eff_mode=eff_mode,
    )
    eval_megawave_state = load_pinned_phase1_evaluator(
        phase1_script_path,
        openislet_root=args.openislet_root,
        live_graveyard_path=live_graveyard_path,
        eff_mode=eff_mode,
    )
    # 1) Cross-check exact <= 1e-12 parity between live evaluator (mw_c5_dimbir_on=True) and pinned Phase-1 v1.5.0 receipt
    p1_parity_strict_93 = eval_megawave_state(
        "Parity_Strict_Gate28A_CCL22_Held_d93",
        w7_c_on=True, mw_c3_mode="strict_gate28a", retire_ins_l82i=True, hold_w6_ccl22=True,
        mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
        allow_c_on_passive_zwit_overlay=False,
    )
    p1_parity_arch1_93 = eval_megawave_state(
        "Parity_Arch1_CCL22_Held_d93",
        w7_c_on=True, mw_c3_mode="arch1_h1_88_locked", retire_ins_l82i=True, hold_w6_ccl22=True,
        mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
        allow_c_on_passive_zwit_overlay=False,
    )
    p1_parity_g28a90_93 = eval_megawave_state(
        "Parity_Gate28A_90_Only_d93",
        w7_c_on=True, retire_ins_l82i=True, hold_w6_ccl22=True, mw_c4_on=False,
        mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
        allow_c_on_passive_zwit_overlay=False,
        mw_c3_override={"c1_bxy": 0.900, "d_h1": 0.820, "z_h1": 0.840, "c1_univ": 0.925},
    )
    parity_max_err = max(
        abs(p1_parity_strict_93["modular_exact"] - float(strict_g28a["modular_exact"])),
        abs(p1_parity_strict_93["locked_exact"] - float(strict_g28a["locked_exact"])),
        abs(p1_parity_arch1_93["modular_exact"] - float(arch1_held["modular_exact"])),
        abs(p1_parity_arch1_93["locked_exact"] - float(arch1_held["locked_exact"])),
        abs(p1_parity_g28a90_93["modular_exact"] - float(g28a_reg90["modular_exact"])),
        abs(p1_parity_g28a90_93["locked_exact"] - float(g28a_reg90["locked_exact"])),
    )
    require(
        parity_max_err <= 1e-12,
        f"Live Phase-1 v1.5.0 evaluator drifted from pinned receipt by {parity_max_err:.3e} (> 1e-12)",
    )

    # 2) Live deterministic replay of ALL THREE Design D H2 = 0.92 held-fixed primary scenarios + pure MW bands
    strict_h2_092 = eval_megawave_state(
        "Primary_Strict_Gate28A_CCL22_Held_DesignDH2_092_CENTRAL",
        w7_c_on=True, mw_c3_mode="strict_gate28a", retire_ins_l82i=True, hold_w6_ccl22=True,
        mw_c5_zwit_on=True, mw_c5_dimbir_on=False, mw_c5_native_d_in_build_h2=True,
        allow_c_on_passive_zwit_overlay=False,
    )
    strict_h2_092_low = eval_megawave_state(
        "Primary_Strict_Gate28A_CCL22_Held_DesignDH2_092_LOW",
        w7_c_on=True, mw_c3_mode="strict_gate28a", mw_c3_tier="LOW", mw_c5_tier="LOW",
        retire_ins_l82i=True, hold_w6_ccl22=True,
        mw_c5_zwit_on=True, mw_c5_dimbir_on=False, mw_c5_native_d_in_build_h2=True,
        allow_c_on_passive_zwit_overlay=False,
    )
    strict_h2_092_high = eval_megawave_state(
        "Primary_Strict_Gate28A_CCL22_Held_DesignDH2_092_HIGH",
        w7_c_on=True, mw_c3_mode="strict_gate28a", mw_c3_tier="HIGH", mw_c5_tier="HIGH",
        retire_ins_l82i=True, hold_w6_ccl22=True,
        mw_c5_zwit_on=True, mw_c5_dimbir_on=False, mw_c5_native_d_in_build_h2=True,
        allow_c_on_passive_zwit_overlay=False,
    )
    arch1_h2_092 = eval_megawave_state(
        "Primary_Arch1_H1_88_Locked_CCL22_Held_DesignDH2_092_CENTRAL",
        w7_c_on=True, mw_c3_mode="arch1_h1_88_locked", retire_ins_l82i=True, hold_w6_ccl22=True,
        mw_c5_zwit_on=True, mw_c5_dimbir_on=False, mw_c5_native_d_in_build_h2=True,
        allow_c_on_passive_zwit_overlay=False,
    )
    arch1_h2_092_low = eval_megawave_state(
        "Primary_Arch1_H1_88_Locked_CCL22_Held_DesignDH2_092_LOW",
        w7_c_on=True, mw_c3_mode="arch1_h1_88_locked", mw_c3_tier="LOW", mw_c5_tier="LOW",
        retire_ins_l82i=True, hold_w6_ccl22=True,
        mw_c5_zwit_on=True, mw_c5_dimbir_on=False, mw_c5_native_d_in_build_h2=True,
        allow_c_on_passive_zwit_overlay=False,
    )
    arch1_h2_092_high = eval_megawave_state(
        "Primary_Arch1_H1_88_Locked_CCL22_Held_DesignDH2_092_HIGH",
        w7_c_on=True, mw_c3_mode="arch1_h1_88_locked", mw_c3_tier="HIGH", mw_c5_tier="HIGH",
        retire_ins_l82i=True, hold_w6_ccl22=True,
        mw_c5_zwit_on=True, mw_c5_dimbir_on=False, mw_c5_native_d_in_build_h2=True,
        allow_c_on_passive_zwit_overlay=False,
    )
    g28a_reg90_h2_092 = eval_megawave_state(
        "Primary_Live_Gate28A_Regulated_NonA_90_Only_DesignDH2_092",
        w7_c_on=True, retire_ins_l82i=True, hold_w6_ccl22=True, mw_c4_on=False,
        mw_c5_zwit_on=True, mw_c5_dimbir_on=False, mw_c5_native_d_in_build_h2=True,
        allow_c_on_passive_zwit_overlay=False,
        mw_c3_override={"c1_bxy": 0.900, "d_h1": 0.820, "z_h1": 0.840, "c1_univ": 0.925},
    )
    for r_lbl, r_row in (
        ("strict_h2_092", strict_h2_092),
        ("strict_h2_092_low", strict_h2_092_low),
        ("strict_h2_092_high", strict_h2_092_high),
        ("arch1_h2_092", arch1_h2_092),
        ("arch1_h2_092_low", arch1_h2_092_low),
        ("arch1_h2_092_high", arch1_h2_092_high),
        ("g28a_reg90_h2_092", g28a_reg90_h2_092),
    ):
        require(r_row.get("design_a_firewall_verified") is True, f"Design A firewall failed on live-replayed {r_lbl}")
        require(abs(float(r_row.get("design_a_only_coated_route_modular_mass_pp", 1.0))) <= 1e-12, f"Design A leak > 0 on {r_lbl}")

    strict_h2_092_band = [strict_h2_092_low["modular_pct"], strict_h2_092_high["modular_pct"]]
    arch1_h2_092_band = [arch1_h2_092_low["modular_pct"], arch1_h2_092_high["modular_pct"]]
    require(
        abs(strict_h2_092["modular_pct"] - 73.0498) <= 1e-4
        and abs(strict_h2_092["locked_pct"] - 71.9012) <= 1e-4
        and abs(strict_h2_092["ceiling_pct"] - 75.9461) <= 1e-4
        and abs(strict_h2_092["ceiling_route_level_exact"] - 76.2789) <= 1e-4
        and abs(strict_h2_092_band[0] - 72.7640) <= 1e-4
        and abs(strict_h2_092_band[1] - 73.3666) <= 1e-4,
        f"Live-replayed Strict H2=0.92 drift: {strict_h2_092}",
    )
    require(
        abs(arch1_h2_092["modular_pct"] - 73.1988) <= 1e-4
        and abs(arch1_h2_092["locked_pct"] - 72.0408) <= 1e-4
        and abs(arch1_h2_092["ceiling_pct"] - 76.1402) <= 1e-4
        and abs(arch1_h2_092["ceiling_route_level_exact"] - 76.4739) <= 1e-4
        and abs(arch1_h2_092_band[0] - 72.8552) <= 1e-4
        and abs(arch1_h2_092_band[1] - 73.6561) <= 1e-4,
        f"Live-replayed Arch1 H2=0.92 drift: {arch1_h2_092}",
    )
    require(
        abs(g28a_reg90_h2_092["modular_pct"] - 74.0524) <= 1e-4
        and abs(g28a_reg90_h2_092["locked_pct"] - 72.9348) <= 1e-4
        and abs(g28a_reg90_h2_092["ceiling_pct"] - 76.9459) <= 1e-4
        and abs(g28a_reg90_h2_092["ceiling_route_level_exact"] - 77.2831) <= 1e-4
        and abs((g28a_reg90_h2_092["modular_exact"] - strict_h2_092["modular_exact"]) - 1.0026) <= 1e-4,
        f"Live-replayed Gate 28-A H1=90% H2=0.92 drift: {g28a_reg90_h2_092}",
    )
    require(
        p1_parity_strict_93["modular_exact"] > strict_h2_092["modular_exact"]
        and p1_parity_arch1_93["modular_exact"] > arch1_h2_092["modular_exact"]
        and p1_parity_g28a90_93["modular_exact"] > g28a_reg90_h2_092["modular_exact"],
        "Expected H2=0.93 conditional sensitivity strictly above H2=0.92 held-fixed primary across all 3 scenarios",
    )

    # Suite 3: Tri-State HOLD-Aware 2,304-State EV & All-3-Profile Optimistic Verification
    s5 = p1_doc["section5_exact_768_1536_and_retired_gate40_3072_evs"]["scenarios"]
    ev_strict_meta = s5["Strict_Gate28A_CCL22_Held_Native_Cuff_Conditional_Partial_Or_Full"]
    ev_arch1_meta = s5["Arch1_CCL22_Held_Native_Cuff_Conditional_Partial_Or_Full"]
    require(ev_strict_meta["allow_c_on_passive_zwit_overlay"] is False and ev_arch1_meta["allow_c_on_passive_zwit_overlay"] is False, "Strict G42 EV breach")
    ev_strict, ev_arch1 = ev_strict_meta["prior_regimes"], ev_arch1_meta["prior_regimes"]

    for lbl, regs in (("Strict_Gate28A_CCL22_Held", ev_strict), ("Arch1_CCL22_Held", ev_arch1)):
        for reg_name in ("Wave7_Parity_Honest", "Wave7_Parity_Strict_p5b_0p35", "Optimistic_Sensitivity"):
            reg = regs[reg_name]
            for prof in ("Conservative", "Central", "Upper"):
                p = reg[prof]
                v768 = p["clean_zero_drug_768state_modular_exact"]
                v1536 = p["policy_aligned_gate41_fallback_1536state_modular_exact"]
                v3072 = p["retired_gate40_counterfactual_3072state_modular_exact"]
                require(v3072 > v1536 > v768, f"EV ordering breached in {lbl}/{reg_name}/{prof}")
                ts = p["tristate_hold_aware_2304state_ev"]
                prev_val = None
                for k_ts, ph in TRISTATE_P_HOLD_SPECS:
                    actual_exact = float(ts[k_ts]["modular_exact"])
                    expected_exact = (1.0 - ph) * v1536 + ph * v768
                    require(abs(actual_exact - expected_exact) <= 1e-11, f"Tri-state convex identity failed in {lbl}/{reg_name}/{prof}/{k_ts}")
                    if prev_val is not None:
                        require(actual_exact <= prev_val + 1e-12, f"Tri-state monotonicity breached in {lbl}/{reg_name}/{prof}")
                    prev_val = actual_exact

    st_hon_c = ev_strict["Wave7_Parity_Honest"]["Central"]
    ar_hon_c = ev_arch1["Wave7_Parity_Honest"]["Central"]
    require(abs(st_hon_c["tristate_hold_aware_2304state_ev"]["p_hold_0p00_all_nonpass_eligible_upper_sensitivity"]["modular_pct"] - 64.3239) <= 1e-4, "Strict p0")
    require(abs(st_hon_c["tristate_hold_aware_2304state_ev"]["p_hold_0p50"]["modular_pct"] - 64.2228) <= 1e-4, "Strict p50")
    require(abs(st_hon_c["tristate_hold_aware_2304state_ev"]["p_hold_1p00_no_fallback_credit_endpoint"]["modular_pct"] - 64.1216) <= 1e-4, "Strict p100")
    require(abs(ar_hon_c["tristate_hold_aware_2304state_ev"]["p_hold_0p00_all_nonpass_eligible_upper_sensitivity"]["modular_pct"] - 64.3329) <= 1e-4, "Arch1 p0")
    require(abs(ar_hon_c["tristate_hold_aware_2304state_ev"]["p_hold_0p50"]["modular_pct"] - 64.2317) <= 1e-4, "Arch1 p50")
    require(abs(ar_hon_c["tristate_hold_aware_2304state_ev"]["p_hold_1p00_no_fallback_credit_endpoint"]["modular_pct"] - 64.1306) <= 1e-4, "Arch1 p100")
    require(abs(st_hon_c["retired_gate40_counterfactual_3072state_modular_pct"] - 64.5318) <= 1e-4, "Strict 3072 cf")
    require(abs(ar_hon_c["retired_gate40_counterfactual_3072state_modular_pct"] - 64.5408) <= 1e-4, "Arch1 3072 cf")

    expected_opt_p0 = {
        "Strict_Gate28A_CCL22_Held": {"Conservative": 0.1228, "Central": 0.0693, "Upper": 0.0194},
        "Arch1_CCL22_Held": {"Conservative": 0.1266, "Central": 0.0821, "Upper": 0.0503},
    }
    for lbl, regs in (("Strict_Gate28A_CCL22_Held", ev_strict), ("Arch1_CCL22_Held", ev_arch1)):
        for prof, exp_d in expected_opt_p0[lbl].items():
            got_d = regs["Optimistic_Sensitivity"][prof]["tristate_hold_aware_2304state_ev"]["p_hold_0p00_all_nonpass_eligible_upper_sensitivity"]["delta_vs_w7_192st_pp"]
            require(abs(got_d - exp_d) <= 1e-4, f"Optimistic {lbl}/{prof} mismatch: {got_d} vs {exp_d}")

    # Suite 3B: Live Replay of Design D H2 = 0.92 Held-Fixed EV Comparison (p5b = 0.00, removing modeled MW-C5b branch)
    p1_compute_evs = getattr(p1_mod, "compute_exact_768_1536_3072_evs", None)
    p1_priors = getattr(p1_mod, "MEGAWAVE_PRIOR_REGIMES", None)
    require(callable(p1_compute_evs) and isinstance(p1_priors, dict), "Phase-1 EV replay hooks missing")
    mw_c5b_prior_weights = {
        reg_k: {prof_k: float(tup[3]) for prof_k, tup in reg_v.items()}
        for reg_k, reg_v in p1_priors.items()
    }
    orig_p1_priors = copy.deepcopy(p1_priors)
    try:
        p1_mod.MEGAWAVE_PRIOR_REGIMES = {
            reg_k: {prof_k: (tup[0], tup[1], tup[2], 0.0) for prof_k, tup in reg_v.items()}
            for reg_k, reg_v in orig_p1_priors.items()
        }
        ev_memo_92: dict[tuple[Any, ...], tuple[float, float]] = {}
        ev_strict_h2_092 = p1_compute_evs(
            mw_c3_mode="strict_gate28a",
            include_mw_c4=False,
            cuff_conditional_mode="cuff_partial_or_full",
            native_d_h2=True,
            w7_ev_ref=lbp["Wave7_192state_EV_pct"],
            shared_memo=ev_memo_92,
            allow_c_on_passive_zwit_overlay=False,
        )["prior_regimes"]
        ev_arch1_h2_092 = p1_compute_evs(
            mw_c3_mode="arch1_h1_88_locked",
            include_mw_c4=False,
            cuff_conditional_mode="cuff_partial_or_full",
            native_d_h2=True,
            w7_ev_ref=lbp["Wave7_192state_EV_pct"],
            shared_memo=ev_memo_92,
            allow_c_on_passive_zwit_overlay=False,
        )["prior_regimes"]
    finally:
        p1_mod.MEGAWAVE_PRIOR_REGIMES = orig_p1_priors

    st_hon_c_92 = ev_strict_h2_092["Wave7_Parity_Honest"]["Central"]
    ar_hon_c_92 = ev_arch1_h2_092["Wave7_Parity_Honest"]["Central"]
    require(
        abs(st_hon_c_92["tristate_hold_aware_2304state_ev"]["p_hold_0p00_all_nonpass_eligible_upper_sensitivity"]["modular_pct"] - 64.3117) <= 1e-4
        and abs(st_hon_c_92["tristate_hold_aware_2304state_ev"]["p_hold_0p50"]["modular_pct"] - 64.2105) <= 1e-4
        and abs(st_hon_c_92["tristate_hold_aware_2304state_ev"]["p_hold_1p00_no_fallback_credit_endpoint"]["modular_pct"] - 64.1094) <= 1e-4
        and abs(st_hon_c_92["retired_gate40_counterfactual_3072state_modular_pct"] - 64.5195) <= 1e-4,
        f"Live-replayed Strict H2=0.92 EV mismatch: {st_hon_c_92}",
    )
    require(
        abs(ar_hon_c_92["tristate_hold_aware_2304state_ev"]["p_hold_0p00_all_nonpass_eligible_upper_sensitivity"]["modular_pct"] - 64.3206) <= 1e-4
        and abs(ar_hon_c_92["tristate_hold_aware_2304state_ev"]["p_hold_0p50"]["modular_pct"] - 64.2195) <= 1e-4
        and abs(ar_hon_c_92["tristate_hold_aware_2304state_ev"]["p_hold_1p00_no_fallback_credit_endpoint"]["modular_pct"] - 64.1183) <= 1e-4
        and abs(ar_hon_c_92["retired_gate40_counterfactual_3072state_modular_pct"] - 64.5285) <= 1e-4,
        f"Live-replayed Arch1 H2=0.92 EV mismatch: {ar_hon_c_92}",
    )
    opt_upper_strict_92 = ev_strict_h2_092["Optimistic_Sensitivity"]["Upper"]["tristate_hold_aware_2304state_ev"]["p_hold_0p00_all_nonpass_eligible_upper_sensitivity"]
    opt_upper_arch1_92 = ev_arch1_h2_092["Optimistic_Sensitivity"]["Upper"]["tristate_hold_aware_2304state_ev"]["p_hold_0p00_all_nonpass_eligible_upper_sensitivity"]
    require(
        abs(opt_upper_strict_92["modular_pct"] - 66.3019) <= 1e-4
        and abs(opt_upper_strict_92["delta_vs_w7_192st_pp"] - (-0.0025)) <= 1e-4
        and opt_upper_strict_92["delta_vs_w7_192st_pp"] < 0.0
        and abs(opt_upper_arch1_92["modular_pct"] - 66.3328) <= 1e-4
        and abs(opt_upper_arch1_92["delta_vs_w7_192st_pp"] - 0.0284) <= 1e-4,
        f"Live-replayed Optimistic Upper H2=0.92 sign-flip check failed: strict={opt_upper_strict_92}, arch1={opt_upper_arch1_92}",
    )

    # Suite 4: Exact Fickian Biophysics & Bonferroni FWER Verification
    fwer_nominal_0p05_pct = (1.0 - (1.0 - 0.05) ** CO_PRIMARY_NI_ENDPOINTS_COUNT) * 100.0
    fwer_bonferroni_0p0125_pct = (1.0 - (1.0 - BONFERRONI_ALPHA_MAX) ** CO_PRIMARY_NI_ENDPOINTS_COUNT) * 100.0
    require(abs(fwer_nominal_0p05_pct - 18.549375) <= 1e-6, "Nominal 5% FWER mismatch")
    require(abs(fwer_bonferroni_0p0125_pct - 4.907022) <= 1e-5 and fwer_bonferroni_0p0125_pct <= 5.0, "Bonferroni 0.0125 FWER mismatch")

    brush_3p0_080_base = planar_brush_metrics(3.0, 0.80, q_pmol_min_ieq=Q_IEQ_PURE_PMOL_MIN)
    brush_3p0_075_base = planar_brush_metrics(3.0, 0.75, q_pmol_min_ieq=Q_IEQ_PURE_PMOL_MIN)
    brush_3p5_080_base = planar_brush_metrics(3.5, 0.80, q_pmol_min_ieq=Q_IEQ_PURE_PMOL_MIN)
    brush_3p5_080_stress = planar_brush_metrics(3.5, 0.80, q_pmol_min_ieq=resp1.BRUSH_STRESS_OCR)
    brush_3p5_080_whole = planar_brush_metrics(3.5, 0.80, q_pmol_min_ieq=Q_IEQ_WHOLE_PREP_PMOL_MIN)
    brush_3p5_075_base = planar_brush_metrics(3.5, 0.75, q_pmol_min_ieq=Q_IEQ_PURE_PMOL_MIN)
    brush_3p5_075_stress = planar_brush_metrics(3.5, 0.75, q_pmol_min_ieq=resp1.BRUSH_STRESS_OCR)
    brush_3p5_075_whole = planar_brush_metrics(3.5, 0.75, q_pmol_min_ieq=Q_IEQ_WHOLE_PREP_PMOL_MIN)
    film_5p0_075 = planar_brush_metrics(5.0, 0.75, q_pmol_min_ieq=Q_IEQ_PURE_PMOL_MIN)
    plga_10p0_040 = planar_brush_metrics(10.0, 0.40, q_pmol_min_ieq=Q_IEQ_PURE_PMOL_MIN)
    fbr_50_035 = planar_brush_metrics(50.0, 0.35, q_pmol_min_ieq=Q_IEQ_PURE_PMOL_MIN)
    fbr_100_030 = planar_brush_metrics(100.0, 0.30, q_pmol_min_ieq=Q_IEQ_PURE_PMOL_MIN)

    require(brush_3p0_080_base["h_weq_um"] == 3.75 and abs(brush_3p0_080_base["dp_o2_mmhg"] - 0.530785) <= 1e-5, "3.0 um brush")
    require(brush_3p5_080_base["h_weq_um"] == 4.375 and abs(brush_3p5_080_base["dp_o2_mmhg"] - 0.619249) <= 1e-5, "3.5 um base")
    require(abs(brush_3p5_080_stress["dp_o2_mmhg"] - 0.679316) <= 1e-5 and abs(brush_3p5_080_whole["dp_o2_mmhg"] - 0.712135) <= 1e-5, "3.5 um above-cap stress/whole")
    require(brush_3p5_075_base["h_weq_um"] <= 4.67 and abs(brush_3p5_075_stress["dp_o2_mmhg"] - 0.724604) <= 1e-5 and abs(brush_3p5_075_whole["dp_o2_mmhg"] - 0.759611) <= 1e-5, "3.5 um 0.75")
    require(film_5p0_075["h_weq_um"] > 5.0 and abs(plga_10p0_040["dp_o2_mmhg"] - 3.538565) <= 1e-5, "5 um / PLGA")
    plga_vs_brush_ratio = plga_10p0_040["dp_o2_mmhg"] / brush_3p0_080_base["dp_o2_mmhg"]
    require(abs(plga_vs_brush_ratio - (25.0 / 3.75)) <= 1e-4 and fbr_100_030["dp_o2_mmhg"] > P_EXT_MMHG, "PLGA ratio / FBR")

    # Suite 5: TMTD 1.5 mm Krogh Catch-22, IL18BP 4-Corner Envelope, SHIELD N=4 Cliff
    tmtd_rows = {f"{n}_ieq_per_sphere": tmtd_sphere_metrics(float(n)) for n in (1, 2, 5, 10, 20)}
    require(
        abs(tmtd_rows["20_ieq_per_sphere"]["implant_vol_ml"] - 73.6311) <= 1e-3
        and abs(tmtd_rows["20_ieq_per_sphere"]["p_core_mmhg"] - 12.4668) <= 1e-3
        and not tmtd_rows["20_ieq_per_sphere"]["passes_hypoxia_ge_15mmhg"],
        "TMTD 20 IEQ check",
    )
    require(abs(tmtd_rows["1_ieq_per_sphere"]["implant_vol_ml"] - 1472.6216) <= 1e-3 and abs(tmtd_rows["2_ieq_per_sphere"]["implant_vol_ml"] - 736.3108) <= 1e-3, "TMTD 1-2 IEQ check")
    v_sphere_ml = (4.0 / 3.0) * math.pi * (TMTD_RADIUS_CM**3)
    max_normoxic_ieq_per_sphere = (25.0 * 6.0 * D_O2_ALGINATE_37C * ALPHA_O2_KRBH * v_sphere_ml) / (Q_IEQ_PURE_MOL_S * (TMTD_RADIUS_CM**2))
    min_normoxic_vol_ml = (TMTD_CLINICAL_IEQ / max_normoxic_ieq_per_sphere) * v_sphere_ml / TMTD_PACKING_FRAC
    require(min_normoxic_vol_ml > 80.0, "TMTD min normoxic vol")

    il18bp_cases: dict[str, dict[str, float]] = {}
    for tag, c_loc_ng_ml, q_loc_ld in (("10nM_5Ld", 380.0, 5.0), ("25nM_5Ld", 950.0, 5.0), ("10nM_20Ld", 380.0, 20.0), ("25nM_20Ld_joint_upper_corner", 950.0, 20.0)):
        rate_ug_d = c_loc_ng_ml * q_loc_ld
        load_mg = (rate_ug_d * 21.0) / 1000.0 / 0.80
        c_sys_ng_ml = rate_ug_d / 3.5
        il18bp_cases[tag] = {"release_mg_day": round(rate_ug_d / 1000.0, 4), "load_21d_mg": round(load_mg, 4), "c_sys_ng_ml": round(c_sys_ng_ml, 4), "c_sys_nm": round(c_sys_ng_ml / 38.0, 4)}
    require(abs(il18bp_cases["10nM_5Ld"]["load_21d_mg"] - 49.875) <= 1e-3 and abs(il18bp_cases["25nM_20Ld_joint_upper_corner"]["load_21d_mg"] - 498.75) <= 1e-3 and abs(il18bp_cases["25nM_20Ld_joint_upper_corner"]["c_sys_ng_ml"] - 5428.5714) <= 1e-2, "IL18BP check")

    cmax_shield_nm = 611.3188
    ro_per_n4 = 1.0 - (1.0 - 0.056) ** 0.25
    kd_min_n4_um = (cmax_shield_nm * (1.0 - ro_per_n4) / ro_per_n4) / 1000.0
    ro_pan_5nm_pct = (cmax_shield_nm / (cmax_shield_nm + 5.0)) * 100.0
    require(abs(ro_per_n4 * 100.0 - 1.4304) <= 1e-3 and abs(kd_min_n4_um - 42.1264) <= 1e-2 and abs(ro_pan_5nm_pct - 99.1887) <= 1e-2, "SHIELD N=4 check")

    # Suite 6: GY-040 Schema Parity
    gy_info = load_and_validate_gy040(eff_mode=eff_mode, live_graveyard_path=live_graveyard_path, docs_dir=docs_dir)
    gy040, gy040_canonical_sha = gy_info["gy040"], gy_info["canonical_row_sha256"]

    # Suite 7: Pure In-Memory Policy & Math Self-Tests (146 Cases)
    total_policy_tests, passed_policy_tests = _run_policy_self_tests(args.openislet_root)
    require(passed_policy_tests == total_policy_tests, "Policy self-tests incomplete")

    # Suite 8: Public-Export Hygiene, Website Spec Parser & Doc Binding
    markdown_hashes: dict[str, str] = {}
    markdown_texts: dict[str, str] = {}
    for fname in SUBMISSION_MARKDOWN_FILES:
        fpath = docs_dir / fname
        require(fpath.is_file(), f"Missing submission deliverable: {fname}")
        raw_b = fpath.read_bytes()
        require(b"\r" not in raw_b, f"CR/CRLF line endings rejected in {fname}")
        txt = raw_b.decode("utf-8")
        markdown_hashes[fname] = hashlib.sha256(raw_b).hexdigest()
        markdown_texts[fname] = txt
        for pat in BANNED_PATH_PATTERNS:
            require(pat.search(txt) is None, f"Private path leak ({pat.pattern}) in {fname}")
        for pat in BANNED_INTERNAL_NAME_PATTERNS:
            require(pat.search(txt) is None, f"Internal name leak ({pat.pattern}) in {fname}")
        require(UNAUTHORIZED_GATE_PATTERN.search(txt) is None, f"Unauthorized Gate ID in {fname}")

    gy_text = json.dumps(gy040, sort_keys=True, ensure_ascii=False)
    for pat in BANNED_PATH_PATTERNS + BANNED_INTERNAL_NAME_PATTERNS:
        require(pat.search(gy_text) is None, f"Hygiene leak in GY-040 ({pat.pattern})")
    require(UNAUTHORIZED_GATE_PATTERN.search(gy_text) is None, "Unauthorized Gate ID in GY-040")

    banned_claims = (
        "Cleared under GATE-46-FTO",
        "claim-chart cleared",
        "cannot inhibit sprouting",
        "viability maintained",
        "maintained cell viability",
        "maintained viability",
        "viability preserved across all conditions",
        "viability loss",
        "viability toxicity",
        "neovascularization/viability",
        "> 1,000 ng/mL",
        "tadekinig-alfa-scale",
        "clinical tadekinig alfa",
        "zero-exclusive-monopoly",
        "FTO-Clean",
        "FTO-clean",
        "2-way biologic-device (`CBER` lead + `CDRH` consult)",
        "verified under existing `GATE-36-CUFF`",
        "Executed directly under existing",
        "justifies a conservative `+1.0 pp` autologous `H2` lift",
        "Gou et al. (2026)` (`PMID:41543848`) — Acellular `sCR1_v2`",
        "73.11%–73.25%` drug-free primary track",
        "73.11%–73.25% drug-free primary track",
    )
    iip_txt = markdown_texts["IIP_0072_SIMPLIFICATION_LINEAR_ZWIT_BRUSH_AND_DESIGN_D_IBMIR.md"]
    dec_txt = markdown_texts["DEC_154_ENTRY.md"]
    web_txt = markdown_texts["WEBSITE_BOOKING_A_DELTA_SPEC.md"]
    for label, txt in (("IIP-0072", iip_txt), ("DEC-154", dec_txt), ("WEBSITE_SPEC", web_txt), ("GY-040", gy_text)):
        for bad in banned_claims:
            require(bad not in txt, f"Disallowed phrase {bad!r} found in {label}")
    require("staged ceiling" not in web_txt.lower(), "Website spec conflated staged modular headline with ceiling")

    expected_web_json_map: dict[str, float] = {
        "megaWaveBookingAHeadlineModularPct": round(w7["modular_pct"], 2),
        "megaWaveBookingAHeadlineLockedPct": round(w7["locked_pct"], 2),
        "megaWaveBookingAHeadlineCeilingPct": round(w7["ceiling_pct"], 2),
        "megaWavePrimaryDrugFreeStrictG28AModularPct": round(strict_h2_092["modular_pct"], 2),
        "megaWavePrimaryDrugFreeStrictG28ALockedPct": round(strict_h2_092["locked_pct"], 2),
        "megaWavePrimaryDrugFreeStrictG28ALowPct": round(strict_h2_092_band[0], 2),
        "megaWavePrimaryDrugFreeStrictG28AHighPct": round(strict_h2_092_band[1], 2),
        "megaWaveUncalibratedCondDesignDH2093SensStrictG28AModularPct": round(strict_g28a["modular_pct"], 2),
        "megaWaveUncalibratedCondDesignDH2093SensStrictG28ALockedPct": round(strict_g28a["locked_pct"], 2),
        "megaWavePrimaryDrugFreeArch1ModularPct": round(arch1_h2_092["modular_pct"], 2),
        "megaWavePrimaryDrugFreeArch1LockedPct": round(arch1_h2_092["locked_pct"], 2),
        "megaWavePrimaryDrugFreeArch1LowPct": round(arch1_h2_092_band[0], 2),
        "megaWavePrimaryDrugFreeArch1HighPct": round(arch1_h2_092_band[1], 2),
        "megaWaveUncalibratedCondDesignDH2093SensArch1ModularPct": round(arch1_held["modular_pct"], 2),
        "megaWaveUncalibratedCondDesignDH2093SensArch1LockedPct": round(arch1_held["locked_pct"], 2),
        "megaWaveTristatePhold0UpperSensStrictG28AModularPct": round(st_hon_c["tristate_hold_aware_2304state_ev"]["p_hold_0p00_all_nonpass_eligible_upper_sensitivity"]["modular_pct"], 2),
        "megaWaveTristatePhold0UpperSensArch1ModularPct": round(ar_hon_c["tristate_hold_aware_2304state_ev"]["p_hold_0p00_all_nonpass_eligible_upper_sensitivity"]["modular_pct"], 2),
        "megaWaveTristatePhold050MidpointStrictG28AModularPct": round(st_hon_c["tristate_hold_aware_2304state_ev"]["p_hold_0p50"]["modular_pct"], 2),
        "megaWaveTristatePhold050MidpointArch1ModularPct": round(ar_hon_c["tristate_hold_aware_2304state_ev"]["p_hold_0p50"]["modular_pct"], 2),
        "megaWaveTristatePhold1NoFallbackStrictG28AModularPct": round(st_hon_c["tristate_hold_aware_2304state_ev"]["p_hold_1p00_no_fallback_credit_endpoint"]["modular_pct"], 2),
        "megaWaveTristatePhold1NoFallbackArch1ModularPct": round(ar_hon_c["tristate_hold_aware_2304state_ev"]["p_hold_1p00_no_fallback_credit_endpoint"]["modular_pct"], 2),
        "megaWaveRetiredGate40Counterfactual3072StrictG28AModularPct": round(st_hon_c["retired_gate40_counterfactual_3072state_modular_pct"], 2),
        "megaWaveRetiredGate40Counterfactual3072Arch1ModularPct": round(ar_hon_c["retired_gate40_counterfactual_3072state_modular_pct"], 2),
        "megaWaveLiveGate28ARegulated90OnlyModularPct": round(g28a_reg90_h2_092["modular_pct"], 2),
        "megaWaveUncalibratedCondDesignDH2093SensGate28A90ModularPct": round(g28a_reg90["modular_pct"], 2),
        "megaWaveJointHypotheticalSensH194Ccl22HeldModularPct": round(jh_h194_held["modular_pct"], 2),
        "megaWaveJointHypotheticalSensH194PlusR4Ccl22HeldModularPct": round(jh_h194_r4_held["modular_pct"], 2),
        "megaWaveJointHypotheticalSensH194Plus2xCcl22ModularPct": round(jh_h194_2x["modular_pct"], 2),
        "megaWaveJointHypotheticalSensH194PlusR4Plus2xCcl22ModularPct": round(jh_h194_r4_2x["modular_pct"], 2),
        "megaWaveJointHypotheticalSensH194PlusR4Plus2xCcl22RouteCeilingPct": round(jh_h194_r4_2x["ceiling_route_level_pct"], 2),
    }
    web_parse_stats = parse_and_verify_website_booking_a_spec(web_txt, expected_web_json_map)

    for needle in (
        "US 11,814,526 B2", "US 12,559,867", "US 10,272,180 B2", "US 10,765,634 B2", "WO2025207562A1",
        "US 10,898,443 B2", "US 12,097,307 B2", "GATE-46-FTO", PINNED_PHASE1_PORTABLE_SHA256,
        "73.5239%", "73.0498%", "73.1988%", "74.0524%", "73.1058%", "73.2546%", "74.1087%",
        "64.3239%", "64.3329%", "64.1216%", "64.1306%", "64.5318%", "64.5408%",
        "64.3117%", "64.1094%", "64.3206%", "64.1183%", "72.8191%", "72.9102%", "0.926",
        "0.0125", "4.9070%", "SCREENING_PASS_NON_AUTHORIZING",
        "PARTIAL_STAGE0_BIOPHYSICS_AND_FIXED_LOT_PILOT_PRECHECK_NON_AUTHORIZING",
        "PARTIAL_FALLBACK_PILOT_ELIGIBLE_PENDING_OWNING_GATES",
        "HOLD_DIAGNOSTIC_MEASUREMENT_RECONCILIATION_REQUIRED",
        "HOLD_OUTSIDE_SUPPORTED_O2_MODEL_REGIME",
        "HARD_BLOCK_CHEMISTRY_OR_SPEC_FAILURE",
        "INTEGRITY_CONTRADICTION_REJECT",
        "separate_endpoint_statistical_holds_diagnostic",
        "Prospective qualification will be executed under existing",
        "fixed-tested-lots",
        "approximate",
        "Welch-Fieller",
        "Request for Designation",
        "lot_conditions",
        "bank_id",
        "73.3%",
        "85.6%",
        "95.7%",
        "Fig. 8",
        "Fig. 9f",
        "v1.6.0",
    ):
        require(needle in iip_txt, f"IIP-0072 narrative missing mandatory token: {needle!r}")
    require(
        PINNED_PHASE1_SCRIPT_SHA256 in iip_txt or HISTORICAL_V150_PHASE1_SCRIPT_SHA256 in iip_txt,
        "IIP-0072 narrative missing pinned Phase-1 script SHA-256 token",
    )

    for needle in (
        "DEC-154", "IIP-0072", "GY-040", "OFFGRID_GUARD_029", "Booking A", PINNED_PHASE1_PORTABLE_SHA256,
        "73.52%", "73.0498%", "73.1988%", "74.0524%", "73.1058%", "73.2546%", "74.1087%",
        "64.3239%", "64.1216%", "64.3117%", "64.1094%", "64.3206%", "64.1183%", "0.926",
        "73.3%", "85.6%", "95.7%", "Fig. 8", "Fig. 9f",
        "PARTIAL_STAGE0_BIOPHYSICS_AND_FIXED_LOT_PILOT_PRECHECK_NON_AUTHORIZING",
        "PARTIAL_FALLBACK_PILOT_ELIGIBLE_PENDING_OWNING_GATES",
        "fixed-tested-lots", "approximate", "Welch-Fieller", "Request for Designation", "v1.6.0",
    ):
        require(needle in dec_txt, f"DEC-154 entry missing mandatory token: {needle!r}")
    require(
        PINNED_PHASE1_SCRIPT_SHA256 in dec_txt or HISTORICAL_V150_PHASE1_SCRIPT_SHA256 in dec_txt,
        "DEC-154 entry missing pinned Phase-1 script SHA-256 token",
    )

    for needle in (
        "Booking A", PINNED_PHASE1_PORTABLE_SHA256,
        "conditional scenario modeling", "62.2319%", "FTO-13", "61.8007%", "59.8083%",
        "model-only / pre-lab theoretical Fickian coated", "export-public.mjs",
        "64.3117%", "64.1094%", "64.3206%", "64.1183%", "-0.0025 pp", "p5b = 0.45",
        "73.3%", "85.6%", "95.7%", "Fig. 8", "Fig. 9f",
    ):
        require(needle in web_txt, f"Website Booking A spec missing mandatory token: {needle!r}")
    require(
        PINNED_PHASE1_SCRIPT_SHA256 in web_txt or HISTORICAL_V150_PHASE1_SCRIPT_SHA256 in web_txt,
        "Website Booking A spec missing pinned Phase-1 script SHA-256 token",
    )

    # Assemble Deterministic Portable Receipt (Layout-Invariant Across Frozen & Installed!)
    tristate_summary = {
        reg_name: {
            lbl: {
                prof: {
                    k_ts: {
                        "modular_pct": regs[reg_name][prof]["tristate_hold_aware_2304state_ev"][k_ts]["modular_pct"],
                        "delta_vs_w7_192st_pp": regs[reg_name][prof]["tristate_hold_aware_2304state_ev"][k_ts]["delta_vs_w7_192st_pp"],
                    }
                    for k_ts, _ in TRISTATE_P_HOLD_SPECS
                }
                for prof in ("Conservative", "Central", "Upper")
            }
            for lbl, regs in (("Strict_Gate28A_CCL22_Held", ev_strict), ("Arch1_CCL22_Held", ev_arch1))
        }
        for reg_name in ("Wave7_Parity_Honest", "Optimistic_Sensitivity")
    }

    receipt: dict[str, Any] = {
        "schema_version": "openislet_iip0072_verification_receipt_v1.6.0",
        "contribution_id": CONTRIBUTION_ID,
        "decision_id": DECISION_ID,
        "graveyard_card_id": GRAVEYARD_CARD_ID,
        "guardrail_id": gy040["guardrail_id"],
        "linked_fto_gate_id": LINKED_FTO_GATE_ID,
        "new_gate_ids_created": 0,
        "delta_k_chromosomal_edits": -1,
        "strict_gate42_uncoated_only_enforced": True,
        "canonical_gate41_9_receipt_chain": list(CANONICAL_GATE41_9_RECEIPT_CHAIN),
        "pinned_live_gate41_script_sha256": PINNED_LIVE_GATE41_SCRIPT_SHA256,
        "live_gate41_loader_guarantee": "LEXICAL_ROOT_AND_DESCENDANT_NO_SYMLINK_CONTAINMENT_READ_ONCE_VERIFIED_BYTES_EXEC",
        "partial_screen_scope": PARTIAL_SCREEN_SCOPE_MANIFEST,
        "pilot_statistical_design": {
            "inference_target": "FIXED_TESTED_LOTS_STAGE0_PILOT_UNIQUE_ANIMAL_ID_WITH_OUTCOME_DIAGNOSTICS",
            "biological_unit_identity_enforcement": "One-animal-per-pouch independence is enforced structurally by study design and globally unique validated animal_id across all brush and bare-comparator rows; one-way ANOVA homogeneity (raw unrounded p >= 0.10) and per-lot margin consistency are outcome diagnostics rather than mathematical proof of independence.",
            "population_sampled_lot_release_note": "Formal population sampled-lot release inference requires multi-lot GMP replication under owning Stage-0/GMP qualification protocols.",
            "co_primary_dossier_endpoints_count": CO_PRIMARY_NI_ENDPOINTS_COUNT,
            "in_vivo_endpoints_enforced_in_partial_screen": ["collagen_um", "alpha_sma_ratio", "perfused_mvd_ratio", "retention_28d_pct", "delamination_events"],
            "assay_reportable_positive_min": ASSAY_REPORTABLE_POSITIVE_MIN,
            "alpha_per_endpoint_min": 1e-12,
            "alpha_per_endpoint_max": BONFERRONI_ALPHA_MAX,
            "ratio_estimand_method": "SCALE_INVARIANT_OVERFLOW_SAFE_APPROXIMATE_TWO_SAMPLE_WELCH_FIELLER_EXACT_IBETA_STUDENT_T",
            "coverage_caveat": "Welch-Fieller ratio intervals are approximate under unequal variances with estimated Welch degrees of freedom; Bonferroni FWER <= 5.0% holds conditionally on valid component tests under the fixed-tested-lots pilot design.",
            "inter_lot_homogeneity_f_test_p_min": INTER_LOT_HOMOGENEITY_P_MIN,
            "min_independent_lots_both_arms": 2,
            "min_independent_units_per_lot_both_arms": 4,
            "uncalibrated_0p05_nominal_4ep_fwer_pct": round(fwer_nominal_0p05_pct, 4),
            "calibrated_0p0125_nominal_4ep_fwer_pct": round(fwer_bonferroni_0p0125_pct, 4),
        },
        "upstream_phase1_receipt_pins": {
            "schema_version": p1_doc["schema_version"],
            "file_sha256": p1_file_sha,
            "portable_payload_sha256": recomputed_p1_sha,
            "pinned_phase1_script_sha256": PINNED_PHASE1_SCRIPT_SHA256,
            "live_evaluator_receipt_parity_max_abs_err_le_1e_12": True,
            "live_design_d_h2_0p92_held_fixed_replay_verified": True,
            "all_15_phase1_flags_verified": True,
            "allow_c_on_passive_zwit_overlay_operative_default": False,
        },
        "booking_a_portfolio_verification": {
            "core_3arm_baseline_modular_pct": l0["modular_pct"],
            "core_3arm_baseline_locked_pct": l0["locked_pct"],
            "design_a_standalone_pct": w7["design_a_standalone_pct"],
            "design_a_coated_route_leak_pp": 0.0,
            "live_staged_modular_headline_pct": w7["modular_pct"],
            "live_staged_locked_pct": w7["locked_pct"],
            "live_staged_modeled_ceiling_pct": w7["ceiling_pct"],
            "live_staged_headline_delta_pp": 0.0,
            "primary_policy_aligned_design_d_h2_0p92_held_fixed_source": "LIVE_REPLAYED_VIA_SHA256_PINNED_VERIFY_PHASE1_MEGAWAVE_2P24_EVAL_MEGAWAVE_STATE_MW_C5_DIMBIR_OFF",
            "primary_drug_free_strict_gate28a_design_d_h2_0p92_held_modular_pct": strict_h2_092["modular_pct"],
            "primary_drug_free_strict_gate28a_design_d_h2_0p92_held_locked_pct": strict_h2_092["locked_pct"],
            "primary_drug_free_strict_gate28a_design_d_h2_0p92_held_ceiling_pct": strict_h2_092["ceiling_pct"],
            "primary_drug_free_strict_gate28a_design_d_h2_0p92_held_route_ceiling_pct": round(strict_h2_092["ceiling_route_level_exact"], 4),
            "primary_drug_free_strict_gate28a_design_d_h2_0p92_held_pure_mw_band_pct": strict_h2_092_band,
            "primary_drug_free_arch1_design_d_h2_0p92_held_modular_pct": arch1_h2_092["modular_pct"],
            "primary_drug_free_arch1_design_d_h2_0p92_held_locked_pct": arch1_h2_092["locked_pct"],
            "primary_drug_free_arch1_design_d_h2_0p92_held_ceiling_pct": arch1_h2_092["ceiling_pct"],
            "primary_drug_free_arch1_design_d_h2_0p92_held_route_ceiling_pct": round(arch1_h2_092["ceiling_route_level_exact"], 4),
            "primary_drug_free_arch1_design_d_h2_0p92_held_pure_mw_band_pct": arch1_h2_092_band,
            "primary_live_gate28a_regulated_88_to_90_only_design_d_h2_0p92_held_modular_pct": g28a_reg90_h2_092["modular_pct"],
            "primary_live_gate28a_regulated_88_to_90_only_design_d_h2_0p92_held_locked_pct": g28a_reg90_h2_092["locked_pct"],
            "primary_live_gate28a_regulated_88_to_90_only_design_d_h2_0p92_held_ceiling_pct": g28a_reg90_h2_092["ceiling_pct"],
            "primary_live_gate28a_regulated_88_to_90_only_design_d_h2_0p92_held_route_ceiling_pct": round(g28a_reg90_h2_092["ceiling_route_level_exact"], 4),
            "primary_live_gate28a_regulated_88_to_90_only_design_d_h2_0p92_delta_vs_strict_pp": round(g28a_reg90_h2_092["modular_exact"] - strict_h2_092["modular_exact"], 4),
            "design_d_h2_0p93_epistemic_classification": "UNCALIBRATED_CONDITIONAL_ENGINEERING_SENSITIVITY_NOT_EMPIRICALLY_CALIBRATED",
            "design_d_h2_native_cap": 0.93,
            "uncalibrated_conditional_design_d_h2_0p93_sensitivity_strict_gate28a_modular_pct": strict_g28a["modular_pct"],
            "uncalibrated_conditional_design_d_h2_0p93_sensitivity_strict_gate28a_locked_pct": strict_g28a["locked_pct"],
            "uncalibrated_conditional_design_d_h2_0p93_sensitivity_strict_gate28a_pure_mw_band_pct": strict_band,
            "uncalibrated_conditional_design_d_h2_0p93_sensitivity_arch1_modular_pct": arch1_held["modular_pct"],
            "uncalibrated_conditional_design_d_h2_0p93_sensitivity_arch1_locked_pct": arch1_held["locked_pct"],
            "uncalibrated_conditional_design_d_h2_0p93_sensitivity_arch1_pure_mw_band_pct": arch1_band,
            "uncalibrated_conditional_design_d_h2_0p93_sensitivity_gate28a_88_to_90_modular_pct": g28a_reg90["modular_pct"],
            "uncalibrated_conditional_design_d_h2_0p93_vs_0p92_delta_strict_pp": round(p1_parity_strict_93["modular_exact"] - strict_h2_092["modular_exact"], 4),
            "uncalibrated_conditional_design_d_h2_0p93_vs_0p92_delta_arch1_pp": round(p1_parity_arch1_93["modular_exact"] - arch1_h2_092["modular_exact"], 4),
            "uncalibrated_conditional_design_d_h2_0p93_vs_0p92_delta_gate28a_90_pp": round(p1_parity_g28a90_93["modular_exact"] - g28a_reg90_h2_092["modular_exact"], 4),
            "design_d_cuff_citation_boundary": "Wymann (PMID:38844131) and Ruthsatz (PMID:39647511) support mechanistic CR1/complement plausibility only without calibrating H2=0.92->0.93; Gou et al. (PMID:41543848) is excluded as cellular hCD64 porcine aortic endothelium xenograft background.",
            "design_d_dc2u_synthetic_bump": 0.0,
            "channel_a_dc3_retire_l82i_only_om50_pp": round(l82i_only_50, 6),
            "channel_a_dc3_hold_ccl22_retire_l82i_om50_pp": round(opt_a_50, 6),
            "channel_a_dc3_hold_ccl22_retire_l82i_om75_pp": round(opt_a_75, 6),
            "joint_hypothetical_sens_h1_94_970_ccl22_held_modular_pct": jh_h194_held["modular_pct"],
            "joint_hypothetical_sens_h1_94_970_plus_r4_ccl22_held_modular_pct": jh_h194_r4_held["modular_pct"],
            "joint_hypothetical_sens_h1_94_970_plus_2xccl22_modular_pct": jh_h194_2x["modular_pct"],
            "joint_hypothetical_sens_h1_94_970_plus_r4_plus_2xccl22_modular_pct": jh_h194_r4_2x["modular_pct"],
            "joint_hypothetical_sens_h1_94_970_plus_r4_plus_2xccl22_route_ceiling_pct": jh_h194_r4_2x["ceiling_route_level_pct"],
            "website_booking_a_parsed_json_verification": web_parse_stats,
        },
        "stage0_ev_verification": {
            "live_wave7_192state_ev_pct": lbp["Wave7_192state_EV_pct"],
            "ev_includes_conditional_mw_c5b_design_d_h2_0p93_branch": True,
            "mw_c5b_scenario_prior_weights": mw_c5b_prior_weights,
            "tristate_hold_aware_2304state_ev": tristate_summary,
            "design_d_h2_0p92_held_fixed_live_replayed_ev_comparison": {
                "p5b_weight": 0.0,
                "Wave7_Parity_Honest_Central": {
                    "Strict_Gate28A_CCL22_Held": {
                        "p_hold_0p00_modular_pct": st_hon_c_92["tristate_hold_aware_2304state_ev"]["p_hold_0p00_all_nonpass_eligible_upper_sensitivity"]["modular_pct"],
                        "p_hold_0p50_modular_pct": st_hon_c_92["tristate_hold_aware_2304state_ev"]["p_hold_0p50"]["modular_pct"],
                        "p_hold_1p00_modular_pct": st_hon_c_92["tristate_hold_aware_2304state_ev"]["p_hold_1p00_no_fallback_credit_endpoint"]["modular_pct"],
                        "retired_gate40_counterfactual_3072st_modular_pct": st_hon_c_92["retired_gate40_counterfactual_3072state_modular_pct"],
                        "delta_vs_mw_c5b_weighted_p0_pp": round(
                            st_hon_c_92["tristate_hold_aware_2304state_ev"]["p_hold_0p00_all_nonpass_eligible_upper_sensitivity"]["modular_exact"]
                            - st_hon_c["tristate_hold_aware_2304state_ev"]["p_hold_0p00_all_nonpass_eligible_upper_sensitivity"]["modular_exact"],
                            4,
                        ),
                    },
                    "Arch1_CCL22_Held": {
                        "p_hold_0p00_modular_pct": ar_hon_c_92["tristate_hold_aware_2304state_ev"]["p_hold_0p00_all_nonpass_eligible_upper_sensitivity"]["modular_pct"],
                        "p_hold_0p50_modular_pct": ar_hon_c_92["tristate_hold_aware_2304state_ev"]["p_hold_0p50"]["modular_pct"],
                        "p_hold_1p00_modular_pct": ar_hon_c_92["tristate_hold_aware_2304state_ev"]["p_hold_1p00_no_fallback_credit_endpoint"]["modular_pct"],
                        "retired_gate40_counterfactual_3072st_modular_pct": ar_hon_c_92["retired_gate40_counterfactual_3072state_modular_pct"],
                        "delta_vs_mw_c5b_weighted_p0_pp": round(
                            ar_hon_c_92["tristate_hold_aware_2304state_ev"]["p_hold_0p00_all_nonpass_eligible_upper_sensitivity"]["modular_exact"]
                            - ar_hon_c["tristate_hold_aware_2304state_ev"]["p_hold_0p00_all_nonpass_eligible_upper_sensitivity"]["modular_exact"],
                            4,
                        ),
                    },
                },
                "Optimistic_Sensitivity_Upper_p_hold_0p00": {
                    "Strict_Gate28A_CCL22_Held": {
                        "modular_pct": opt_upper_strict_92["modular_pct"],
                        "delta_vs_w7_192st_pp": opt_upper_strict_92["delta_vs_w7_192st_pp"],
                    },
                    "Arch1_CCL22_Held": {
                        "modular_pct": opt_upper_arch1_92["modular_pct"],
                        "delta_vs_w7_192st_pp": opt_upper_arch1_92["delta_vs_w7_192st_pp"],
                    },
                },
            },
            "retired_gate40_counterfactual_3072st_central": {
                "Strict_Gate28A_CCL22_Held": {
                    "modular_pct": st_hon_c["retired_gate40_counterfactual_3072state_modular_pct"],
                    "delta_vs_w7_pp": st_hon_c["retired_gate40_counterfactual_3072state_delta_vs_w7_192st_pp"],
                },
                "Arch1_CCL22_Held": {
                    "modular_pct": ar_hon_c["retired_gate40_counterfactual_3072state_modular_pct"],
                    "delta_vs_w7_pp": ar_hon_c["retired_gate40_counterfactual_3072state_delta_vs_w7_192st_pp"],
                },
            },
        },
        "biophysics_verification": {
            "ocr_denominator_caps_pmol_min_ieq": {k: round(v, 6) for k, v in OCR_DENOMINATOR_CAPS.items()},
            "nominal_pure_ocr_pmol_min_ieq": float(resp1.RESP1_NOMINAL_PURE),
            "above_cap_stress_only_ocr_pmol_min_ieq": float(resp1.BRUSH_STRESS_OCR),
            "linear_zwit_brush_3p0um_080Prel_baseline": brush_3p0_080_base,
            "linear_zwit_brush_3p0um_075Prel_baseline": brush_3p0_075_base,
            "linear_zwit_brush_3p5um_080Prel_baseline": brush_3p5_080_base,
            "linear_zwit_brush_3p5um_080Prel_1p097x_ocr": brush_3p5_080_base,
            "linear_zwit_brush_3p5um_080Prel_above_cap_stress_only": brush_3p5_080_stress,
            "linear_zwit_brush_3p5um_080Prel_whole_prep_ocr": brush_3p5_080_whole,
            "linear_zwit_brush_3p5um_075Prel_baseline": brush_3p5_075_base,
            "linear_zwit_brush_3p5um_075Prel_1p097x_ocr": brush_3p5_075_base,
            "linear_zwit_brush_3p5um_075Prel_above_cap_stress_only": brush_3p5_075_stress,
            "linear_zwit_brush_3p5um_075Prel_whole_prep_ocr": brush_3p5_075_whole,
            "rejected_film_5p0um_075Prel": film_5p0_075,
            "retired_pirfenidone_plga_10p0um_040Prel": plga_10p0_040,
            "plga_to_3p0um_brush_o2_barrier_ratio": round(plga_vs_brush_ratio, 6),
            "fbr_collagen_50um_035Prel": fbr_50_035,
            "fbr_collagen_100um_030Prel": fbr_100_030,
            "tmtd_1p5mm_sphere_catch22": tmtd_rows,
            "tmtd_engineering_volume_cutoff_ml": TMTD_ENGINEERING_VOLUME_CUTOFF_ML,
            "tmtd_max_normoxic_ieq_per_sphere": round(max_normoxic_ieq_per_sphere, 4),
            "tmtd_min_normoxic_implant_vol_ml": round(min_normoxic_vol_ml, 4),
            "il18bp_open_sink_full_4corner_modeled_plasma_envelope": il18bp_cases,
            "islet_shield_n4_selectivity_cliff": {
                "cmax_nm": cmax_shield_nm,
                "total_apc_ro_cap_pct": 5.6,
                "n4_per_arm_ro_cap_pct": round(ro_per_n4 * 100.0, 4),
                "n4_req_off_target_kd_l95_um": round(kd_min_n4_um, 4),
                "pan_allele_5nm_ro_pct": round(ro_pan_5nm_pct, 4),
            },
        },
        "graveyard_gy040_schema_parity": {
            "live_offgrid_guardrails_min_27_verified": True,
            "required_common_keys_matched": gy_info["required_common_keys"],
            "gy040_canonical_row_sha256": gy040_canonical_sha,
            "zero_id_collision_verified": True,
            "pmid_count": gy_info["pmid_count"],
            "severity_level": gy040["severity_level"],
            "evidence_basis_class": gy040["evidence_basis_class"],
        },
        "policy_evaluator_self_tests": {
            "total_cases": total_policy_tests,
            "passed_cases": passed_policy_tests,
            "all_passed": passed_policy_tests == total_policy_tests,
            "offline_precheck_permanently_non_authorizing": True,
            "zero_fake_test_doubles": True,
        },
        "hygiene_and_code_integrity": {
            **ast_stats,
            "zero_disk_io_check_mode_verified": True,
            "strict_duplicate_key_lossless_decimal_json_verified": True,
            "exact_rational_fraction_derived_hard_limits_verified": True,
            "mandatory_computed_or_measured_o2_regime_guard_verified": True,
            "scale_invariant_approximate_welch_fieller_verified": True,
            "fixed_lot_anova_homogeneity_and_per_lot_consistency_verified": True,
            "per_lot_observed_conditions_and_matched_controls_verified": True,
            "same_article_po2_trace_min_parity_verified": True,
            "consistent_bank_id_across_linked_articles_verified": True,
            "live_gate41_lexical_root_and_descendant_contained_read_once_exec_verified": True,
            "in_memory_installed_merged_graveyard_parity_verified": True,
            "in_memory_raw_byte_crlf_rejection_verified": True,
            "in_memory_website_json_and_unique_tile_mutation_guards_verified": True,
            "public_export_hygiene_zero_private_paths": True,
            "public_export_hygiene_zero_internal_names": True,
            "zero_unauthorized_gate_ids": True,
            "gy040_canonical_row_sha256": gy040_canonical_sha,
            "submission_markdown_sha256s": markdown_hashes,
        },
        "all_checks_passed": True,
    }
    check_all_finite(receipt, "receipt_iip0072")
    receipt["portable_payload_sha256"] = hashlib.sha256(canonical_json_bytes(receipt)).hexdigest()

    rendered = json.dumps(receipt, indent=2, sort_keys=True) + "\n"
    rendered_bytes = rendered.encode("utf-8")
    for pat in BANNED_PATH_PATTERNS + BANNED_INTERNAL_NAME_PATTERNS:
        require(pat.search(rendered) is None, f"Hygiene leak in receipt JSON ({pat.pattern})")

    _run_in_memory_installed_crlf_and_website_mutation_tests(
        live_gy_obj=gy_info["live_gy_obj"],
        gy040=gy040,
        expected_gy040_canonical_sha=gy040_canonical_sha,
        rendered_receipt_bytes=rendered_bytes,
        expected_portable_sha=receipt["portable_payload_sha256"],
        web_txt=web_txt,
        expected_web_json_map=expected_web_json_map,
    )

    rendered_sha = hashlib.sha256(rendered_bytes).hexdigest()
    if eff_mode == "installed":
        archived_portable = _check_installed_successor(default_receipt_path.read_bytes(), rendered_bytes)
        if not read_only_check:
            require(args.out is not None and (not args.out.exists() or not args.out.samefile(default_receipt_path)),
                    "Preserve the archived IIP-0072 receipt. Use --out with a separate path.")
    if read_only_check:
        if eff_mode != "installed" or args.check_receipt is not None:
            target = args.check_receipt if args.check_receipt is not None else default_receipt_path
            verify_raw_receipt_bytes(target, rendered_bytes, receipt["portable_payload_sha256"])
        if eff_mode == "installed":
            print(f"  Archived IIP-0072 receipt verified: {ARCHIVED_RECEIPT_SHA256}.")
            print(f"  Archived IIP-0072 portable digest: {archived_portable}. Reporting successor digests.")
        print(
            f"IIP-0072 READ-ONLY ZERO-DISK-IO RAW-BYTE CHECK PASS (0 disk writes, CRLF rejected, mode={eff_mode}, "
            f"{passed_policy_tests}/{total_policy_tests} policy tests, "
            f"{web_parse_stats['parsed_json_key_count']}/{len(expected_web_json_map)} web JSON keys, 0 AST asserts)"
        )
        print(f"  Phase 1 receipt portable_payload_sha256 : {recomputed_p1_sha}")
        print(f"  GY-040 canonical row sha256             : {gy040_canonical_sha}")
        print(f"  IIP-0072 receipt portable_payload_sha256: {receipt['portable_payload_sha256']}")
        print(f"  IIP-0072 receipt file_sha256            : {rendered_sha}")
        return

    out_path = args.out if args.out is not None else default_receipt_path
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_bytes(rendered_bytes)
    require(hashlib.sha256(out_path.read_bytes()).hexdigest() == rendered_sha, "Post-write SHA-256 verification failed")
    print(
        f"IIP-0072 VERIFIER PASS (mode={eff_mode}, {passed_policy_tests}/{total_policy_tests} policy tests, "
        f"{web_parse_stats['parsed_json_key_count']}/{len(expected_web_json_map)} web JSON keys, "
        "pure in-memory installed/CRLF/mutation self-tests PASS, 0 AST asserts)"
    )
    print(f"  Phase 1 receipt portable_payload_sha256 : {recomputed_p1_sha}")
    print(f"  GY-040 canonical row sha256             : {gy040_canonical_sha}")
    print(f"  IIP-0072 receipt portable_payload_sha256: {receipt['portable_payload_sha256']}")
    print(f"  IIP-0072 receipt file_sha256            : {rendered_sha}")


if __name__ == "__main__":
    main()
