#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""
Phase 1 Master Verifier & Deterministic JSON Receipt Generator for OpenIslet
Mega-Wave (Wave-8/9: MW-C3, MW-C4, MW-C5) Rebased onto Live OpenIslet (e20ac58 / DEC-150).

Strictly read-only against live OpenIslet and OpenIslet-Website repositories.
Pure stdlib; zero assert statements; 100% fail-closed under:
  PYTHONDONTWRITEBYTECODE=1 python3 -B -O -W error verify_phase1_megawave_2p24.py --check <receipt.json>

Produces deterministic JSON receipt ONLY when --out <path> is explicitly supplied.
Both bare invocation (no flags) and --check <path> run strictly read-only with ZERO disk writes
(verifying raw UTF-8 LF bytes & portable_payload_sha256 in --check mode).

Post-audit hardened verification suite (v1.5.0 — Tri-State HOLD-Aware 2,304-State EV, Raw-Byte CRLF-Rejecting Check & Zero-Disk-I/O Read-Only Self-Tests):
  1. Exhaustive 192-state parity against live OpenIslet Wave-6 (71.7864%) & Wave-7 (73.5239%)
     verifying modular, locked, ceiling, AND all 4 hurdle caps (<= 1e-11 across all 192 states,
     including all 36 uncoated 5-arm states), plus live 24-state (63.4730635885%) and 192-state
     (64.437205597112%) EVs cross-checked directly against live OpenIslet JSON (<= 1e-10).
  2. Strict live GATE-42 uncoated-only operative default:
       - allow_c_on_passive_zwit_overlay defaults to False across ALL operative scenarios & EVs
         matching live GATE-42:15 (route_coated == False) and verify_wave7:11627-11635.
       - allow_c_on_passive_zwit_overlay=True is retained strictly as an explicitly labeled
         non-operative sensitivity diagnostic.
  3. Zero-double-count Channel-a (F_a = 6.5 pp) H3 accounting against live Wave-6
     W6_FA_RELS_FULL = (2.8/6.5, 1.8/6.5, 0.6/6.5, 0.9/6.5) [InvVax + SHIELD + INS-L82I + CCL22]
     AND W6_FA_RELS_NOINV = (1.8/6.5, 0.6/6.5, 0.9/6.5) [SHIELD + INS-L82I + CCL22]:
       - True Option A (CCL22 held = 0.0, INS-L82I retired = 0.0): removes BOTH 0.6/6.5 and 0.9/6.5
         (exact -0.2916 pp at omega=0.50 / -0.1458 pp at omega=0.75 in FULL; -0.5123 pp raw /
         -0.2000 pp capped in NOINV partial; both cap-only & cap+arm -0.5 pp).
       - True Option B (2x upgraded single-factor CCL22 0.9 -> 1.8 pp, INS-L82I retired 0.6 -> 0.0):
         exact net c3 shift +0.0788 pp (omega=0.50) / +0.0394 pp (omega=0.75) in FULL (+0.1385 pp /
         +0.0692 pp in NOINV partial) and net arm +0.25 pp.
       - c4_h3_scale strictly clamped <= 1.0 (zero 1.5x inflation in c3=none or 1.20x in c3=partial).
  4. Complete governance waterfall with explicit native build_h2_5arm(d_h2=0.93, dc2u_d=0.0)
     paired alongside dc2u_d=0.0036 sensitivity (~-0.168 pp booking choice):
       - Strict Gate 28-A (H1 cap = 89.84% frozen, only D H1: 0.78 -> 0.82), CCL22 held & 2x CCL22
       - Arch-1 (H1_allo = 88% locked, c1u = 0.930), CCL22 held & 2x CCL22
       - Option A (Non-A maturation, true F_a removal) & Option B (Non-A maturation, 2x CCL22)
       - Pure Mega-Wave [LOW-HIGH] bands with w7_tier="CENTRAL" fixed, cleanly separated from
         explicitly labeled joint Wave-7 + Mega-Wave tier sweeps.
  5. Exact 768-state Clean Zero-Drug EV, 2,304-state Tri-State HOLD-Aware EV, 1,536-state
     All-Non-PASS-Eligible Upper Sensitivity EV, AND explicitly labeled 3,072-state
     Retired-GATE-40 Counterfactual Envelope EV splitting independent (s5a_outcome, s5b) under:
       - Honest Wave-7-parity priors (p3=0.35, p4=0.35, p5a=0.35, p5b=0.45) [primary]
       - Strict Wave-7-parity p5b=0.35 sensitivity (0.35, 0.35, 0.35, 0.35)
       - Optimistic prior sensitivity (0.50, 0.50, 0.55, 0.55)
  6. Section 4 governance separation:
       - Fixed 88% H1 background single-hurdle tests (Live Gate 28-A regulated 88% -> 90%
         clinical-anchor promotion ONLY; H2-alone; H3-alone; H4/R4-omentum-alone) with every other
         parameter held fixed at Booking A (Strict Gate 28-A, CCL22 held, strict GATE-42).
       - Explicitly labeled joint hypothetical multi-assumption model sensitivities enumerating
         every changed parameter and owning gate.
  7. Full invariance, zero-disk-I/O read-only CLI (--check <path> / --out <path>), & diagnostic hardening:
       - Strict Design-A firewall invariance (0.000000 pp spillover, <= 1e-12 marginals/standalone).
       - MW-C5a (C=False) zero-spillover checks (<= 1e-11) on uncoated X/D/Z, B/R1, R1&R4 joint,
         (A,D) H2 4-cell invariance (<= 1e-12), and exact PFD-parity equivalence across ALL 24
         Wave-6 states and all 6 tier x ceiling modes.
       - Apples-to-apples route-level (93.8193%) vs arm-level (93.4045%) c4_eff reporting in
         BOTH True_Fixed_Ceiling diagnostics AND Section 4 hurdle failure decompositions.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
from pathlib import Path
from types import ModuleType
from typing import Any, FrozenSet, Iterable, Optional, Sequence

OPENISLET_ROOT = Path(os.environ.get("OPENISLET_ROOT", Path(__file__).resolve().parent.parent))
# Earlier Wave 7 binding retained for audit only. Only the current pin can execute.
HISTORICAL_WAVE7_SHA256 = "045ee338590a31dcde1bd7a06c47c4b6d65091c59d2d34c3a40c44ea41ff0d71"
WAVE7_SHA256 = "f86b70dcdf319e6d1cf8bb64c5ad5c1c99562719f9b11447f27fe8834cd6a1e8"


def _receipt_sum(values: Iterable[float], start: float = 0) -> float:
    """Preserve Phase 1's left-to-right additions across the Python 3.12 sum change."""
    total = start  # Integer masks must also retain their integer type.
    for value in values:
        total += value
    return total


def _load_receipt_math() -> ModuleType:
    """Use an isolated arithmetic namespace for the archived Phase 1 calculation.

    R2-ORDER-03: Never falls back implicitly to sys.modules (eliminating import-order
    dependence on incomplete explicit OPENISLET_ROOT trees). Staged callers may inject
    an explicit verified path via _OPENISLET_EXPLICIT_WAVE7_SCRIPT_PATH in module globals.
    """
    explicit_w7 = globals().get("_OPENISLET_EXPLICIT_WAVE7_SCRIPT_PATH")
    if explicit_w7:
        path = Path(explicit_w7)
    else:
        path = OPENISLET_ROOT / "scripts" / "verify_wave7_cellgemma_2p24_rebase.py"
    source = path.read_bytes()
    if hashlib.sha256(source).hexdigest() != WAVE7_SHA256:
        raise RuntimeError("Phase 1 requires the pinned Wave 7 evaluator")
    # The standalone Wave 7 receipt uses a different summation convention.
    # Bind the reduction before loading these verified bytes. Leave the shared
    # evaluator, builtins and the module cache unchanged.
    module = ModuleType("_phase1_receipt_math")
    module.__dict__.update(__file__=str(path), sum=_receipt_sum)
    exec(compile(source, str(path), "exec"), module.__dict__)
    return module


w7 = _load_receipt_math()

DESIGN_A_TUPLE = (0.88, 0.78, 0.57, 0.69)
DESIGN_A_STANDALONE = 0.88 * 0.78 * 0.57 * 0.69  # 0.26996112

# Exact pinned live Wave-6 24-state & Wave-7 192-state EVs (from live OpenIslet JSON)
PINNED_LIVE_W6_24STATE_EV = {
    "Conservative": 61.93451375197859,
    "Central": 63.47306358850067,
    "Upper": 65.16358048277088,
}
PINNED_LIVE_W7_192STATE_EV = {
    "Conservative": 62.68742996774128,
    "Central": 64.437205597112,  # exact live value 64.43720559711178 (<= 1e-10)
    "Upper": 66.30438807395845,
}

# Exact Wave-6 F_a = 6.5% Channel-a subadditive accounting (verify_iip0057:2273-2293)
F_A_BASE_PP = 6.5
W6_FA_FACTORS_FULL_PP = (2.8, 1.8, 0.6, 0.9)   # InvVax, SHIELD, INS-L82I, CCL22
W6_FA_FACTORS_NOINV_PP = (1.8, 0.6, 0.9)       # SHIELD, INS-L82I, CCL22
W6_FA_RELS_FULL = tuple(x / F_A_BASE_PP for x in W6_FA_FACTORS_FULL_PP)
W6_FA_RELS_NOINV = tuple(x / F_A_BASE_PP for x in W6_FA_FACTORS_NOINV_PP)

# Honest Phase 1 Mega-Wave H1 Parameters (Design A strictly frozen at 0.88 in ALL modes)
#   - strict_gate28a:          H1 cap = 89.8389% frozen (only D H1: 0.78 -> 0.82)
#   - arch1_h1_88_locked:      H1_allo = 88% locked, z_h1 = 0.855, c1_univ = 0.930
#   - option_non_a_maturation: non-A maturation c1_bxy = 0.895, d_h1 = 0.820, z_h1 = 0.860, c1_univ = 0.935
MW_C3_TIERS: dict[str, dict[str, dict[str, float]]] = {
    "strict_gate28a": {
        "LOW":     {"c1_bxy": 0.880, "d_h1": 0.805, "z_h1": 0.840, "c1_z": 0.840, "c1_univ": 0.925},
        "CENTRAL": {"c1_bxy": 0.880, "d_h1": 0.820, "z_h1": 0.840, "c1_z": 0.840, "c1_univ": 0.925},
        "HIGH":    {"c1_bxy": 0.880, "d_h1": 0.840, "z_h1": 0.840, "c1_z": 0.840, "c1_univ": 0.925},
    },
    "arch1_h1_88_locked": {
        "LOW":     {"c1_bxy": 0.880, "d_h1": 0.805, "z_h1": 0.850, "c1_z": 0.850, "c1_univ": 0.928},
        "CENTRAL": {"c1_bxy": 0.880, "d_h1": 0.820, "z_h1": 0.855, "c1_z": 0.855, "c1_univ": 0.930},
        "HIGH":    {"c1_bxy": 0.880, "d_h1": 0.840, "z_h1": 0.865, "c1_z": 0.865, "c1_univ": 0.935},
    },
    "option_non_a_maturation": {
        "LOW":     {"c1_bxy": 0.890, "d_h1": 0.805, "z_h1": 0.855, "c1_z": 0.855, "c1_univ": 0.932},
        "CENTRAL": {"c1_bxy": 0.895, "d_h1": 0.820, "z_h1": 0.860, "c1_z": 0.860, "c1_univ": 0.935},
        "HIGH":    {"c1_bxy": 0.900, "d_h1": 0.840, "z_h1": 0.870, "c1_z": 0.870, "c1_univ": 0.940},
    },
}

# Zero-double-count MW-C4 upgraded single-factor PLGA CCL22 replacing Wave-6 0.9/6.5 CCL22
# while retiring INS-L82I (0.6/6.5 -> 0.0; -0.50 pp arm). ZERO hidden H2 lift!
# Arm translation factor = 5/6 (matching INS-L82I 0.60 pp solo -> 0.50 pp arm):
#   LOW     (1.50 pp CCL22, +0.60 solo vs W6 0.9 -> +0.50 arm - 0.50 L82I =  0.00 pp net arm)
#   CENTRAL (1.80 pp CCL22, +0.90 solo vs W6 0.9 -> +0.75 arm - 0.50 L82I = +0.25 pp net arm)
#   HIGH    (2.10 pp CCL22, +1.20 solo vs W6 0.9 -> +1.00 arm - 0.50 L82I = +0.50 pp net arm)
MW_C4_UPGRADED_CCL22_TIERS: dict[str, dict[str, float]] = {
    "LOW":     {"ccl22_solo_pp": 1.50, "dh3_arm_net": 0.0000},
    "CENTRAL": {"ccl22_solo_pp": 1.80, "dh3_arm_net": 0.0025},
    "HIGH":    {"ccl22_solo_pp": 2.10, "dh3_arm_net": 0.0050},
}

# Honest MW-C5:
#   - MW-C5a: Passive zwitterionic <= 3.5 um on R2/R3P strictly capped at Wave-7 PFD parity
#             (da_h4 = 0.020/0.0275/0.035; da_c4u = 0.015/0.020/0.025 * SCALE_C4_UNIV[0.625])
#   - MW-C5b: Design D Cuff v2.0 IBMIR strictly capped at D H2 <= 0.93 (delta_d_h2 <= 0.010):
#             Primary clean booking uses native build_h2_5arm(d_h2 = 0.93, dc2u_d = 0.0);
#             explicit dc2u_d = 0.0036 sensitivity paired alongside (~+0.168 pp over native).
MW_C5_TIERS: dict[str, dict[str, float]] = {
    "LOW": {
        "dz_h4": 0.0200,
        "dz_c4u_base": 0.0150,  # scaled by state_c4u_scale (0.625 when R4 active -> 0.009375)
        "dd_h2": 0.0060,
        "dc2u_d": 0.0090 * (0.0060 / 0.0250),  # 0.00216
    },
    "CENTRAL": {
        "dz_h4": 0.0275,
        "dz_c4u_base": 0.0200,  # scaled by state_c4u_scale (0.625 when R4 active -> 0.012500)
        "dd_h2": 0.0100,        # D H2 = 0.92 + 0.01 = 0.93 (strictly <= c2_auto = 0.93!)
        "dc2u_d": 0.0090 * (0.0100 / 0.0250),  # 0.00360
    },
    "HIGH": {
        "dz_h4": 0.0350,
        "dz_c4u_base": 0.0250,  # scaled by state_c4u_scale (0.625 when R4 active -> 0.015625)
        "dd_h2": 0.0100,        # Hard-capped at c2_auto = 0.93!
        "dc2u_d": 0.0090 * (0.0100 / 0.0250),  # 0.00360
    },
}

# Live Wave-6 + Wave-7 Stage-0 base priors (identical to verify_wave7_cellgemma_2p24_rebase.py:1758-1762)
BASE_W6_W7_PRIOR_PROFILES: dict[str, dict[str, Any]] = {
    "Conservative": {
        "c1": 0.35, "c2": 0.35, "c3": {"none": 0.60, "partial": 0.30, "full": 0.10}, "c4": 0.25,
        "w7_abc": (0.25, 0.25, 0.35),
    },
    "Central": {
        "c1": 0.50, "c2": 0.50, "c3": {"none": 0.45, "partial": 0.415, "full": 0.135}, "c4": 0.40,
        "w7_abc": (0.35, 0.35, 0.45),
    },
    "Upper": {
        "c1": 0.65, "c2": 0.65, "c3": {"none": 0.35, "partial": 0.48, "full": 0.17}, "c4": 0.55,
        "w7_abc": (0.45, 0.45, 0.55),
    },
}

# Mega-Wave split (p3, p4, p5a, p5b) Stage-0 prior regimes:
#   - Wave7_Parity_Honest (PRIMARY): Central = (0.35, 0.35, 0.35, 0.45)
#   - Wave7_Parity_Strict_p5b_0p35:  Central = (0.35, 0.35, 0.35, 0.35)
#   - Optimistic_Sensitivity:        Central = (0.50, 0.50, 0.55, 0.55)
MEGAWAVE_PRIOR_REGIMES: dict[str, dict[str, tuple[float, float, float, float]]] = {
    "Wave7_Parity_Honest": {
        "Conservative": (0.25, 0.25, 0.25, 0.35),
        "Central":      (0.35, 0.35, 0.35, 0.45),
        "Upper":        (0.45, 0.45, 0.45, 0.55),
    },
    "Wave7_Parity_Strict_p5b_0p35": {
        "Conservative": (0.25, 0.25, 0.25, 0.25),
        "Central":      (0.35, 0.35, 0.35, 0.35),
        "Upper":        (0.45, 0.45, 0.45, 0.45),
    },
    "Optimistic_Sensitivity": {
        "Conservative": (0.35, 0.40, 0.45, 0.45),
        "Central":      (0.50, 0.50, 0.55, 0.55),
        "Upper":        (0.65, 0.60, 0.65, 0.65),
    },
}


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"FAIL-CLOSED PHASE-1 VERIFIER ERROR: {msg}")


def subadditive_channel_reduction(f_base_pp: float, rel_reductions: Sequence[float], omega: float) -> float:
    if not rel_reductions:
        return 0.0
    s_ind = math.prod(1.0 - r for r in rel_reductions)
    s_max = 1.0 - max(rel_reductions)
    return f_base_pp * (1.0 - ((1.0 - omega) * s_ind + omega * s_max))


def channel_a_delta_c3_full(ccl22_solo_pp: float, *, include_ins_l82i: bool, omega: float = 0.50) -> float:
    """
    Exact subadditive Channel-a (F_a = 6.5 pp) common-cap delta (fractional) relative to live Wave-6
    W6_FA_RELS_FULL = (2.8/6.5, 1.8/6.5, 0.6/6.5, 0.9/6.5) [InvVax + SHIELD + INS-L82I + CCL22].
    Replaces Wave-6 0.9/6.5 CCL22 in-place (ZERO double-counting!).
    """
    require(0.0 <= ccl22_solo_pp < F_A_BASE_PP, f"Invalid ccl22_solo_pp={ccl22_solo_pp}")
    require(0.0 <= omega <= 1.0, f"Invalid omega={omega}")
    base_pp = subadditive_channel_reduction(F_A_BASE_PP, W6_FA_RELS_FULL, omega)
    new_factors_pp = [2.8, 1.8]
    if include_ins_l82i:
        new_factors_pp.append(0.6)
    if ccl22_solo_pp > 0.0:
        new_factors_pp.append(ccl22_solo_pp)
    new_pp = subadditive_channel_reduction(F_A_BASE_PP, [x / F_A_BASE_PP for x in new_factors_pp], omega)
    return (new_pp - base_pp) / 100.0


def channel_a_delta_c3_noinv(
    ccl22_solo_pp: float,
    *,
    include_ins_l82i: bool,
    omega: float = 0.50,
    capped_to_w6_93: bool = False,
) -> float:
    """
    Exact subadditive Channel-a (F_a = 6.5 pp) common-cap delta (fractional) in c3_level == "partial"
    (InvVax absent) relative to live Wave-6 W6_FA_RELS_NOINV = (1.8/6.5, 0.6/6.5, 0.9/6.5)
    [SHIELD + INS-L82I + CCL22] (verify_iip0057:2279-2288; Ch_b = 1.15 pp, Ch_c = 0.85 pp).
    When capped_to_w6_93=False: returns raw shift (new_pp - base_pp) / 100.0.
    When capped_to_w6_93=True:  returns shift relative to Wave-6's 93.0% capped baseline
      (raw_new_c3_pct - 93.0 if raw_new_c3_pct < 93.0 else new_pp - base_pp) / 100.0.
    """
    require(0.0 <= ccl22_solo_pp < F_A_BASE_PP, f"Invalid ccl22_solo_pp={ccl22_solo_pp}")
    require(0.0 <= omega <= 1.0, f"Invalid omega={omega}")
    base_pp = subadditive_channel_reduction(F_A_BASE_PP, W6_FA_RELS_NOINV, omega)
    new_factors_pp = [1.8]
    if include_ins_l82i:
        new_factors_pp.append(0.6)
    if ccl22_solo_pp > 0.0:
        new_factors_pp.append(ccl22_solo_pp)
    new_pp = subadditive_channel_reduction(F_A_BASE_PP, [x / F_A_BASE_PP for x in new_factors_pp], omega)
    if capped_to_w6_93:
        raw_new_c3_pct = 89.0 + new_pp + 1.15 + 0.85
        if new_pp < base_pp:
            return (min(93.0, raw_new_c3_pct) - 93.0) / 100.0
    return (new_pp - base_pp) / 100.0


def build_nested_h1_n_arm(
    n_arms: int,
    pa: float,
    p_bxy: float,
    pd: float,
    pz: Optional[float],
    *,
    c1_a: float = 0.88,
    c1_bxy: float = 0.88,
    c1_z: Optional[float] = 0.84,
    c1_univ: Optional[float] = 0.925,
    phi_z_h1: float = 0.55,
) -> tuple[list[float], float]:
    """
    Exact 5-arm or 6-arm H1 joint law keeping Design A strictly frozen at c1_a = 0.88.
    When c1_bxy == 0.88 and c1_z == 0.84 and c1_univ == 0.925, reproduces Wave-6/7 bit-for-bit.
    """
    require(n_arms in (5, 6), f"Unsupported n_arms={n_arms}")
    require(abs(pa - c1_a) <= 1e-12, f"Design A H1 must stay frozen at {c1_a}, got {pa}")
    require(0.0 < c1_a <= c1_bxy <= 1.0, f"Invalid c1 ordering: {c1_a}, {c1_bxy}")
    require(abs(p_bxy - c1_bxy) <= 1e-12, "B/X/Y share matured allogeneic hiPSC H1 class")
    require(0.0 <= pd <= c1_bxy + 1e-12, f"pd={pd} exceeds c1_bxy={c1_bxy}")
    q_a = c1_a / c1_bxy
    u_d = min(1.0, pd / c1_bxy)

    if n_arms == 5 or c1_univ is None:
        d1 = [0.0] * 32
        d1[0] = 1.0 - c1_bxy
        for ba, wa in ((0, 1.0 - q_a), (1, q_a)):
            for bd, wd in ((0, 1.0 - u_d), (1, u_d)):
                d1[14 | ba | (bd << 4)] += c1_bxy * wa * wd
        exp_m = [c1_a, c1_bxy, c1_bxy, c1_bxy, pd]
        c1_eff = c1_bxy
    else:
        require(pz is not None and c1_z is not None, "6-arm H1 requires pz and c1_z")
        require(c1_bxy <= c1_univ + 1e-12 and float(c1_z) <= c1_univ + 1e-12, f"c1 > c1_univ: {c1_bxy}, {c1_z}, {c1_univ}")
        require(0.0 <= float(pz) <= float(c1_z) + 1e-12, f"pz={pz} exceeds c1_z={c1_z}")
        sh1 = w7.biv_bern(c1_bxy / c1_univ, float(c1_z) / c1_univ, phi_z_h1)
        d1 = [0.0] * 64
        d1[0] = 1.0 - c1_univ
        u_z = min(1.0, float(pz) / float(c1_z))
        for (s_sc, s_z), ws in sh1.items():
            wt = c1_univ * ws
            if wt == 0.0:
                continue
            if s_sc == 0 and s_z == 0:
                d1[0] += wt
            elif s_sc == 1 and s_z == 0:
                for ba, wa in ((0, 1.0 - q_a), (1, q_a)):
                    for bd, wd in ((0, 1.0 - u_d), (1, u_d)):
                        d1[14 | ba | (bd << 4)] += wt * wa * wd
            elif s_sc == 0 and s_z == 1:
                d1[0] += wt * (1.0 - u_z)
                d1[32] += wt * u_z
            else:
                for ba, wa in ((0, 1.0 - q_a), (1, q_a)):
                    for (bd, bz), wb in w7.biv_bern(u_d, u_z, 0.0).items():
                        d1[14 | ba | (bd << 4) | (bz << 5)] += wt * wa * wb
        exp_m = [c1_a, c1_bxy, c1_bxy, c1_bxy, pd, float(pz)]
        c1_eff = c1_univ * (1.0 - sh1[(0, 0)])

    for i, em in enumerate(exp_m):
        got = sum(d1[m] for m in range(len(d1)) if (m >> i) & 1)
        require(abs(got - em) <= 1e-11, f"H1 arm {i} marginal mismatch: {got} vs {em}")
    require(abs(sum(d1) - 1.0) <= 1e-11, f"H1 sum != 1: {sum(d1)}")
    return d1, c1_eff


def couple_single_arm_monotonic_lift(
    d_base: Sequence[float],
    arm_bit: int,
    delta_arm: float,
    delta_univ: float,
) -> list[float]:
    """
    Monotonically lifts a single arm bit (e.g. Design D bit 4 in H2) on top of d_base:
      - Preserves the joint distribution of ALL other arms (A, B, X, Y, Z) bit-identically (<= 1e-12).
      - Moves exact delta_univ mass from universal failure state 0 -> (1 << arm_bit).
      - Moves remaining (delta_arm - delta_univ) proportionally from {m != 0 : bit == 0} -> m | bit.
    """
    if delta_arm <= 0.0 and delta_univ <= 0.0:
        return list(d_base)
    require(0.0 <= delta_univ <= delta_arm + 1e-12, f"delta_univ={delta_univ} > delta_arm={delta_arm}")
    n_st = len(d_base)
    bit_mask = 1 << arm_bit
    d_out = list(d_base)
    u0 = min(delta_univ, float(d_base[0]))
    d_out[0] -= u0
    d_out[bit_mask] += u0
    rem = max(0.0, delta_arm - u0)
    avail = _receipt_sum(float(d_base[m]) for m in range(1, n_st) if not (m & bit_mask))
    require(rem <= avail + 1e-12, f"Single-arm lift {rem} > available mass {avail}")
    q = (rem / avail) if avail > 0.0 else 0.0
    for m in range(1, n_st):
        if not (m & bit_mask) and d_base[m] > 0.0:
            move = float(d_base[m]) * q
            d_out[m] -= move
            d_out[m | bit_mask] += move
    require(abs(sum(d_out) - 1.0) <= 1e-11, "Single-arm lift sum != 1")
    for m in range(n_st):
        if not (m & bit_mask):
            proj_before = float(d_base[m]) + float(d_base[m | bit_mask])
            proj_after = float(d_out[m]) + float(d_out[m | bit_mask])
            require(abs(proj_after - proj_before) <= 1e-12, f"Non-target arm H2 drift at m={m}")
    return d_out


def eval_megawave_state(
    name: str,
    *,
    # Wave-6 state variables
    c1_pass: bool = True,
    c2_pass: bool = True,
    c3_level: str = "full",
    c4_pass: bool = True,
    # Wave-7 switches (fallback drug coatings A/B, drug-free Channel-c C)
    w7_a_on: bool = False,
    w7_b_on: bool = False,
    w7_c_on: bool = True,
    w7_tier: str = "CENTRAL",
    w7_ceiling_lift: bool = True,
    # Mega-Wave H1 switches
    mw_c3_mode: Optional[str] = None,     # None | "strict_gate28a" | "arch1_h1_88_locked" | "option_non_a_maturation"
    mw_c3_tier: str = "CENTRAL",
    mw_c3_override: Optional[dict[str, float]] = None,
    # Mega-Wave H3 switches (zero double-count against Wave-6 W6_FA_RELS_FULL / W6_FA_RELS_NOINV!)
    retire_ins_l82i: bool = False,
    hold_w6_ccl22: bool = False,          # True Option A: removes Wave-6 0.9/6.5 CCL22 as well!
    mw_c4_on: bool = False,               # True Option B: 2x upgraded single-factor CCL22 replacing W6 0.9/6.5!
    mw_c4_tier: str = "CENTRAL",
    h3_fa_omega: float = 0.50,
    partial_fa_mode: str = "full_shift",  # "full_shift" | "noinv_raw" | "noinv_capped"
    option_a_arm_shift: Optional[float] = None,  # None -> -0.005 if retire_ins_l82i else 0.0
    ins_l82i_only_arm_shift: float = -0.005,
    # Mega-Wave H2/H4 switches
    mw_c5_zwit_on: bool = False,          # MW-C5a: Passive zwitterionic <= 3.5 um on R2/R3P (PFD-parity)
    mw_c5_dimbir_on: bool = False,        # MW-C5b: Design D Cuff v2.0 IBMIR (D H2 <= 0.93)
    mw_c5_tier: str = "CENTRAL",
    mw_c5_native_d_in_build_h2: bool = True,  # Default True: native build_h2_5arm(d_h2=0.93, dc2u_d=0.0)
    mw_c5_zero_dc2u_d: bool = False,
    allow_c_on_passive_zwit_overlay: bool = False,  # Strict live GATE-42:15 uncoated-only operative default
    # Optional counterfactual / ceiling / stress overrides
    fixed_ceiling_mode: bool = False,     # Strictly caps ALL 4 hurdle caps <= Wave-6!
    phi_c: float = 0.25,
    phi_inc_override: Optional[float] = None,
    omega_h4: float = 0.50,
    h2_override: Optional[dict[str, float]] = None,
    h3_override: Optional[dict[str, float]] = None,
    h4_override: Optional[dict[str, float]] = None,
    compute_strassen: bool = False,
    compute_h23_lp: bool = False,
) -> dict[str, Any]:
    """
    Exact 5-arm (2^20) or 6-arm (2^24) state evaluator unifying Wave-6, Wave-7, and Phase 1 Mega-Wave.
    Enforces:
      - Design A strictly frozen at (0.88, 0.78, 0.57, 0.69) and standalone 26.9961% (<= 1e-12).
      - Design A strictly segregated off coated routes (0.000000 pp leak).
      - Zero CCL22 double-counting (replaces Wave-6 0.9/6.5 in-place; Option A removes 0.6/6.5 + 0.9/6.5).
      - c4_h3_scale strictly clamped <= 1.0 (zero 1.5x/1.20x inflation in c3_level=none/partial).
      - Zero hidden H2 lift on MW-C4.
      - Design D H2 strictly <= c2_auto = 0.93.
      - Zwitterionic H4 strictly capped at Wave-7 PFD parity with proportional SCALE_C4_UNIV compression.
    """
    require(c3_level in ("none", "partial", "full"), f"Bad c3_level={c3_level}")
    require(partial_fa_mode in ("full_shift", "noinv_raw", "noinv_capped"), f"Bad partial_fa_mode={partial_fa_mode}")
    require(not (mw_c5_zwit_on and (w7_a_on or w7_b_on)), "Passive zwitterionic replaces PFD/Deucra; cannot co-enable both")
    require(not (mw_c4_on and hold_w6_ccl22), "Cannot simultaneously enable MW-C4 2x CCL22 and hold CCL22=0")

    r4_active = c2_pass and c1_pass
    z_active = c4_pass and c1_pass
    n_arms = 6 if z_active else 5
    phi_inc = phi_inc_override if phi_inc_override is not None else (0.25 if c1_pass else 0.50)

    # --- H1 ---
    d_h1_base = 0.78 if c1_pass else 0.62
    c1_bxy = 0.88
    d_h1 = d_h1_base
    z_h1 = 0.84
    c1_z = 0.84
    c1_univ: Optional[float] = 0.925 if z_active else None

    if mw_c3_override is not None:
        c1_bxy = mw_c3_override["c1_bxy"]
        d_h1 = mw_c3_override["d_h1"] if c1_pass else min(c1_bxy, d_h1_base + (mw_c3_override["d_h1"] - 0.78))
        z_h1 = mw_c3_override["z_h1"]
        c1_z = mw_c3_override.get("c1_z", z_h1)
        c1_univ = mw_c3_override["c1_univ"] if z_active else None
    elif mw_c3_mode is not None:
        require(mw_c3_mode in MW_C3_TIERS, f"Unknown mw_c3_mode={mw_c3_mode}")
        p3 = MW_C3_TIERS[mw_c3_mode][mw_c3_tier]
        if fixed_ceiling_mode:
            # Strict fixed-ceiling diagnostic: hold c1_bxy=0.88, c1_z=0.84, c1_univ=0.925;
            # only allow lagging autologous d_h1 catch-up strictly inside c1_bxy=0.88!
            c1_bxy = 0.88
            d_h1 = p3["d_h1"] if c1_pass else min(0.88, d_h1_base + (p3["d_h1"] - 0.78))
            z_h1 = 0.84
            c1_z = 0.84
            c1_univ = 0.925 if z_active else None
        else:
            c1_bxy = p3["c1_bxy"]
            d_h1 = p3["d_h1"] if c1_pass else min(c1_bxy, d_h1_base + (p3["d_h1"] - 0.78))
            z_h1 = p3["z_h1"]
            c1_z = p3.get("c1_z", z_h1)
            c1_univ = p3["c1_univ"] if z_active else None

    d1, c1_eff = build_nested_h1_n_arm(
        n_arms, 0.88, c1_bxy, d_h1, (z_h1 if z_active else None),
        c1_a=0.88, c1_bxy=c1_bxy, c1_z=(c1_z if z_active else None),
        c1_univ=c1_univ, phi_z_h1=0.55,
    )

    # --- H2 ---
    a_h2 = 0.78
    b_h2 = 0.80 if c1_pass else 0.79
    x_h2 = 0.83 if c1_pass else 0.82
    y_h2 = 0.85 if c1_pass else 0.84
    d_h2_base = 0.92
    z_h2 = 0.83
    c2_bx_y = 0.87
    c2_univ_unc = 0.95
    c2_auto = 0.93

    if h2_override is not None:
        b_h2 = h2_override.get("b_h2", b_h2)
        x_h2 = h2_override.get("x_h2", x_h2)
        y_h2 = h2_override.get("y_h2", y_h2)
        z_h2 = h2_override.get("z_h2", z_h2)
        c2_bx_y = h2_override.get("c2_bx_y", c2_bx_y)
        c2_univ_unc = h2_override.get("c2_univ_unc", c2_univ_unc)

    p5 = MW_C5_TIERS[mw_c5_tier]
    delta_d_h2 = p5["dd_h2"] if mw_c5_dimbir_on else 0.0
    if fixed_ceiling_mode or mw_c5_zero_dc2u_d or mw_c5_native_d_in_build_h2:
        delta_c2_univ_d = 0.0
    else:
        delta_c2_univ_d = p5["dc2u_d"] if mw_c5_dimbir_on else 0.0
    d_h2_final = d_h2_base + delta_d_h2
    require(d_h2_final <= c2_auto + 1e-12, f"Design D H2={d_h2_final} exceeds c2_auto={c2_auto}")

    use_native_d_h2 = (
        mw_c5_dimbir_on
        and mw_c5_native_d_in_build_h2
        and (not fixed_ceiling_mode)
        and (not mw_c5_zero_dc2u_d)
    )
    d_h2_for_build = d_h2_final if use_native_d_h2 else d_h2_base
    d2_5, c2_eff_5 = w7.build_h2_5arm(
        a_h2, b_h2, x_h2, y_h2, d_h2_for_build,
        c2_a=0.87, c2_bx=c2_bx_y, c2_y=c2_bx_y, c2_univ=c2_univ_unc, c2_univ_a=0.95, c2_auto=c2_auto,
        phi_yx=0.75, phi_c=phi_c, phi_inc=phi_inc,
    )
    if n_arms == 5:
        d2_unc = list(d2_5)
        c2_eff_unc = c2_eff_5
    else:
        d2_unc = [0.0] * 64
        d2_unc[0] = 1.0 - c2_univ_unc
        sub5 = [d2_5[m] / c2_univ_unc for m in range(32)]
        sub5[0] = max(0.0, (d2_5[0] - (1.0 - c2_univ_unc)) / c2_univ_unc)
        coupled2 = w7.frechet_couple(sub5, z_h2 / c2_univ_unc, 0.80, lambda m: (m & 15) != 0)
        for k in range(64):
            d2_unc[k] += c2_univ_unc * coupled2[k]
        c2_eff_unc = max(c2_eff_5, 1.0 - d2_unc[0])

    if mw_c5_dimbir_on and not use_native_d_h2:
        d2_unc_zero_before = d2_unc[0]
        d2_unc = couple_single_arm_monotonic_lift(d2_unc, 4, delta_d_h2, delta_c2_univ_d)
        u0_d_h2 = d2_unc_zero_before - d2_unc[0]
        c2_eff_unc = max(min(1.0, c2_eff_unc + u0_d_h2), 1.0 - d2_unc[0])

    pw7 = w7._tier_params(w7_tier)
    db_b2 = pw7["db_b2"] if w7_b_on else 0.0
    db_y2 = pw7["db_y2"] if w7_b_on else 0.0
    db_c2u = pw7["db_c2u"] if (w7_b_on and w7_ceiling_lift and not fixed_ceiling_mode) else 0.0

    overlay_active = mw_c5_zwit_on or w7_a_on or w7_b_on
    if overlay_active:
        d2 = w7.couple_coated_overlay_2arm(d2_unc, 1, 3, db_b2, db_y2, db_c2u, phi_c, n_arms)
        c2_eff = 1.0 - d2[0]
    else:
        d2 = d2_unc
        c2_eff = c2_eff_unc

    # --- H3 (Zero double-count Channel-a accounting; c4_h3_scale strictly <= 1.0) ---
    a_h3 = 0.57
    if c3_level == "none":
        base_c3 = 0.890
        b_h3, x_h3, y_h3 = 0.64, 0.73, 0.80
        d_h3 = 0.68 if c1_pass else 0.70
        z_h3 = 0.76
    elif c3_level == "partial":
        base_c3 = 0.930
        b_h3, x_h3, y_h3 = 0.70, 0.78, 0.83
        d_h3 = 0.74 if c1_pass else 0.75
        z_h3 = 0.79
    else:
        base_c3 = 0.942
        b_h3, x_h3, y_h3 = 0.73, 0.80, 0.85
        d_h3 = 0.78 if c1_pass else 0.77
        z_h3 = 0.82

    # Clamp c4_h3_scale <= 1.0 so MW-C4 is NEVER inflated 1.5x in c3=none or 1.20x in c3=partial!
    c4_h3_scale = min(1.0, (1.0 - base_c3) / (1.0 - 0.942))
    require(0.0 < c4_h3_scale <= 1.0 + 1e-12, f"c4_h3_scale exceeded 1.0: {c4_h3_scale}")

    def _dc3_channel_a(ccl22_solo_pp: float, include_ins_l82i: bool) -> float:
        if c3_level == "partial" and partial_fa_mode != "full_shift":
            return channel_a_delta_c3_noinv(
                ccl22_solo_pp,
                include_ins_l82i=include_ins_l82i,
                omega=h3_fa_omega,
                capped_to_w6_93=(partial_fa_mode == "noinv_capped"),
            )
        return channel_a_delta_c3_full(
            ccl22_solo_pp, include_ins_l82i=include_ins_l82i, omega=h3_fa_omega
        )

    h3_arm_shift = 0.0
    h3_cap_shift = 0.0
    if mw_c4_on:
        require(mw_c4_tier in MW_C4_UPGRADED_CCL22_TIERS, f"Unknown mw_c4_tier={mw_c4_tier}")
        p4 = MW_C4_UPGRADED_CCL22_TIERS[mw_c4_tier]
        dc3_net = _dc3_channel_a(p4["ccl22_solo_pp"], include_ins_l82i=(not retire_ins_l82i))
        dh3_net = p4["dh3_arm_net"] if retire_ins_l82i else (p4["dh3_arm_net"] + 0.0050)
        h3_arm_shift = dh3_net * c4_h3_scale
        h3_cap_shift = (min(0.0, dc3_net) if fixed_ceiling_mode else dc3_net) * c4_h3_scale
    elif c3_level in ("partial", "full"):
        if hold_w6_ccl22:
            # True Option A: remove BOTH 0.6/6.5 (if retire_ins_l82i) AND Wave-6 0.9/6.5 CCL22!
            dc3_net = _dc3_channel_a(0.0, include_ins_l82i=(not retire_ins_l82i))
            eff_opt_a_arm = option_a_arm_shift if option_a_arm_shift is not None else (-0.005 if retire_ins_l82i else 0.0)
            h3_arm_shift = eff_opt_a_arm
            h3_cap_shift = dc3_net
        elif retire_ins_l82i:
            # Single-module pruning ablation: retire INS-L82I (0.6/6.5) while keeping W6 0.9/6.5 CCL22
            dc3_net = _dc3_channel_a(0.9, include_ins_l82i=False)
            h3_arm_shift = ins_l82i_only_arm_shift
            h3_cap_shift = dc3_net

    b_h3 += h3_arm_shift
    x_h3 += h3_arm_shift
    y_h3 += h3_arm_shift
    d_h3 += h3_arm_shift
    z_h3 += h3_arm_shift
    c3_pre_w7c = base_c3 + (min(0.0, h3_cap_shift) if fixed_ceiling_mode else h3_cap_shift)

    if h3_override is not None:
        b_h3 = h3_override.get("b_h3", b_h3)
        x_h3 = h3_override.get("x_h3", x_h3)
        y_h3 = h3_override.get("y_h3", y_h3)
        d_h3 = h3_override.get("d_h3", d_h3)
        z_h3 = h3_override.get("z_h3", z_h3)
        c3_pre_w7c = h3_override.get("c3_base", c3_pre_w7c)

    h3_no_c_all = [a_h3, b_h3, x_h3, y_h3, d_h3, z_h3][:n_arms]
    if w7_c_on:
        state_c3_scale = (1.0 - c3_pre_w7c) / (1.0 - 0.925)
        dc_abx = (pw7["dc_abx"] / w7.SCALE_C3_BASE) * state_c3_scale
        dc_ydz = (pw7["dc_ydz"] / w7.SCALE_C3_BASE) * state_c3_scale
        dc_c3 = ((pw7["dc_c3"] / w7.SCALE_C3_BASE) * state_c3_scale) if (w7_ceiling_lift and not fixed_ceiling_mode) else 0.0
        h3_unc = [
            a_h3,
            b_h3 + dc_abx,
            x_h3 + dc_abx,
            y_h3 + dc_ydz,
            d_h3 + dc_ydz,
            z_h3 + dc_ydz,
        ][:n_arms]
        c3_unc = c3_pre_w7c + dc_c3
    else:
        h3_unc = list(h3_no_c_all)
        c3_unc = c3_pre_w7c

    def _build_d3(h3v: Sequence[float], c3c: float) -> tuple[list[float], float]:
        d3_5, _ = w7.build_h3_5arm(
            h3v[0], h3v[1], h3v[2], h3v[3], h3v[4],
            c3=c3c, phi_yx=0.75, phi_c=phi_c, phi_inc=phi_inc,
        )
        if n_arms == 5:
            return d3_5, c3c
        d3_6 = [0.0] * 64
        d3_6[0] = 1.0 - c3c
        sub5_l = [d3_5[m] / c3c for m in range(32)]
        sub5_l[0] = max(0.0, (d3_5[0] - (1.0 - c3c)) / c3c)
        coupled3_l = w7.frechet_couple(sub5_l, h3v[5] / c3c, 0.80, lambda m: (m & 8) != 0)
        for k in range(64):
            d3_6[k] += c3c * coupled3_l[k]
        return d3_6, c3c

    d3_unc, c3_eff = _build_d3(h3_unc, c3_unc)
    allow_c_on_ov = allow_c_on_passive_zwit_overlay if mw_c5_zwit_on else False
    if overlay_active and (not allow_c_on_ov) and w7_c_on:
        d3_ov_base, _ = _build_d3(h3_no_c_all, c3_pre_w7c)
        d3 = w7.couple_h3_uncoated_c_vs_coated_base(d3_ov_base, d3_unc, 1, 3, n_arms)
    else:
        d3 = d3_unc

    # --- H4 ---
    a_h4, b_h4, x_h4, y_h4 = 0.69, 0.70, 0.69, 0.72
    d_h4 = 0.80 if r4_active else 0.70
    z_h4 = 0.80 if r4_active else 0.72
    c4_r1 = 0.850
    c4_r2_unc = 0.850
    c4_r3p_unc = 0.850
    c4_r4: Optional[float] = 0.870 if r4_active else None
    c4_univ_unc = 0.950 if r4_active else 0.920

    if h4_override is not None:
        d_h4 = h4_override.get("d_h4", d_h4)
        z_h4 = h4_override.get("z_h4", z_h4)
        if r4_active:
            c4_r4 = h4_override.get("c4_r4", c4_r4)
        c4_univ_unc = h4_override.get("c4_univ_unc", c4_univ_unc)

    state_c4u_scale = (1.0 - c4_univ_unc) / (1.0 - 0.920)

    d4_unc = [0.0] * (1 << n_arms)
    d4_unc[0] = 1.0 - c4_univ_unc
    if c4_r4 is None:
        sh4 = w7.biv_bern(c4_r2_unc / c4_univ_unc, c4_r3p_unc / c4_univ_unc, phi_c)
        sh_items = [((sp, s3, 0), ws) for (sp, s3), ws in sh4.items()]
        c4_eff_route_unc = c4_univ_unc * (1.0 - sh4[(0, 0)])
    else:
        biv_sub = w7.biv_bern(c4_r2_unc / c4_univ_unc, c4_r3p_unc / c4_univ_unc, phi_c)
        d_sub = [biv_sub[(0, 0)], biv_sub[(1, 0)], biv_sub[(0, 1)], biv_sub[(1, 1)]]
        sh4_l = w7.frechet_couple(d_sub, c4_r4 / c4_univ_unc, 0.30, lambda m: m != 0)
        sh_items = [(((sm >> 0) & 1, (sm >> 1) & 1, (sm >> 2) & 1), ws) for sm, ws in enumerate(sh4_l)]
        c4_eff_route_unc = c4_univ_unc * (1.0 - sh4_l[0])

    fj_r1 = w7.frechet_joint([a_h4 / c4_r1, x_h4 / c4_r1], 1.0)
    r1_ev = [((1 if (bm & 1) else 0) | (4 if (bm & 2) else 0), pr) for bm, pr in enumerate(fj_r1) if pr > 0.0]
    p_b_in_r2u = b_h4 / c4_r2_unc
    ev12_on = [(m_r1 | 2, w_r1 * p_b_in_r2u) for m_r1, w_r1 in r1_ev] + [
        (m_r1, w_r1 * (1.0 - p_b_in_r2u)) for m_r1, w_r1 in r1_ev
    ]

    if c4_r4 is None:
        r3_idxs = [3, 4] + ([5] if n_arms == 6 else [])
        r3_vals = [y_h4, d_h4] + ([z_h4] if n_arms == 6 else [])
        fj3 = w7.frechet_joint([v / c4_r3p_unc for v in r3_vals], 1.0)
        ev3_on = [(sum((1 << r3_idxs[k]) for k in range(len(r3_idxs)) if (bm >> k) & 1), pr) for bm, pr in enumerate(fj3) if pr > 0.0]
        ev4_on = [(0, 1.0)]
    else:
        p_y_in_r3u = y_h4 / c4_r3p_unc
        ev3_on = [(0, 1.0 - p_y_in_r3u), (8, p_y_in_r3u)]
        r4_idxs = [4] + ([5] if n_arms == 6 else [])
        r4_vals = [d_h4] + ([z_h4] if n_arms == 6 else [])
        fj4 = w7.frechet_joint([v / c4_r4 for v in r4_vals], 1.0)
        ev4_on = [(sum((1 << r4_idxs[k]) for k in range(len(r4_idxs)) if (bm >> k) & 1), pr) for bm, pr in enumerate(fj4) if pr > 0.0]

    for (sp, s3, s4), ws in sh_items:
        wt = c4_univ_unc * ws
        if wt == 0.0:
            continue
        e12 = ev12_on if sp else [(0, 1.0)]
        e3 = ev3_on if s3 else [(0, 1.0)]
        e4 = ev4_on if (c4_r4 is not None and s4) else [(0, 1.0)]
        for m12, w12 in e12:
            for m3, w3 in e3:
                for m4, w4 in e4:
                    d4_unc[m12 | m3 | m4] += wt * w12 * w3 * w4

    if mw_c5_zwit_on:
        delta_b_h4_ov = p5["dz_h4"]
        delta_y_h4_ov = p5["dz_h4"]
        delta_c4_univ_ov = 0.0 if fixed_ceiling_mode else (p5["dz_c4u_base"] * state_c4u_scale)
    elif w7_a_on or w7_b_on:
        da_h4 = pw7["da_h4"] if w7_a_on else 0.0
        da_c4u = ((pw7["da_c4u"] / w7.SCALE_C4_UNIV) * state_c4u_scale) if (w7_a_on and w7_ceiling_lift and not fixed_ceiling_mode) else 0.0
        db_b4 = pw7["db_b4"] if w7_b_on else 0.0
        db_y4 = pw7["db_y4"] if w7_b_on else 0.0
        db_c4u = ((pw7["db_c4u"] / w7.SCALE_C4_UNIV) * state_c4u_scale) if (w7_b_on and w7_ceiling_lift and not fixed_ceiling_mode) else 0.0
        delta_b_h4_ov = w7.subadditive_overlap(b_h4, da_h4, db_b4, omega_h4) - b_h4
        delta_y_h4_ov = w7.subadditive_overlap(y_h4, da_h4, db_y4, omega_h4) - y_h4
        delta_c4_univ_ov = w7.subadditive_overlap(c4_univ_unc, da_c4u, db_c4u, omega_h4) - c4_univ_unc
    else:
        delta_b_h4_ov = delta_y_h4_ov = delta_c4_univ_ov = 0.0

    r4_set = frozenset({"R4"}) if c4_r4 is not None else frozenset()
    if overlay_active:
        d4 = w7.couple_coated_overlay_2arm(d4_unc, 1, 3, delta_b_h4_ov, delta_y_h4_ov, delta_c4_univ_ov, phi_c, n_arms)
        u0_h4 = d4_unc[0] - d4[0]
        # Wave-7 convention passes arm-level (1 - d4[0]) as c4_eff when overlay_active=True;
        # we ALSO explicitly record route-level c4_eff_route = c4_eff_route_unc + u0_h4 for apples-to-apples comparisons!
        c4_eff = 1.0 - d4[0]
        c4_eff_route = min(1.0, c4_eff_route_unc + u0_h4)
        c4_eff_arm = 1.0 - d4[0]
        r_base = (("R1", "ADV_UNC", "R1", "R3P_UNC", "R4", "R4") if c4_r4 is not None else ("R1", "ADV_UNC", "R1", "R3P_UNC", "R3P_UNC", "R3P_UNC"))[:n_arms]
        routes_vec = r_base + ("ADV_COAT", "R3P_COAT")
        yd_unc_cls = "STAGED_HARDENED_UNC" if c1_pass else "STAGED_BASE_UNC"
        cell_classes = ("INC_A_DRUGFREE", "INC_UNC", "INC_UNC", yd_unc_cls, yd_unc_cls, "Z_UNC")[:n_arms] + ("COAT_B_ONLY", "COAT_Y_ONLY")
        compat_map: dict[str, FrozenSet[str]] = {
            "INC_A_DRUGFREE": frozenset({"R1"}),
            "INC_UNC": frozenset({"R1", "ADV_UNC"}),
            "STAGED_HARDENED_UNC": frozenset({"R3P_UNC"}) | r4_set,
            "STAGED_BASE_UNC": frozenset({"R3P_UNC"}),
            "Z_UNC": frozenset({"R3P_UNC"}) | r4_set,
            "COAT_B_ONLY": frozenset({"ADV_COAT"}),
            "COAT_Y_ONLY": frozenset({"R3P_COAT"}),
        }
        coated_routes_set = frozenset({"ADV_COAT", "R3P_COAT"})
        elig_mask = (1 << n_arms) | (1 << (n_arms + 1))
    else:
        d4 = d4_unc
        c4_eff = c4_eff_route_unc
        c4_eff_route = c4_eff_route_unc
        c4_eff_arm = 1.0 - d4_unc[0]
        routes_vec = (("R1", "R2", "R1", "R3P", "R4", "R4") if c4_r4 is not None else ("R1", "R2", "R1", "R3P", "R3P", "R3P"))[:n_arms]
        yd_cls = "STAGED_HARDENED" if c1_pass else "STAGED_BASE"
        cell_classes = ("INC_A", "INC", "INC", yd_cls, yd_cls, "Z_HARDENED")[:n_arms]
        compat_map = {
            "INC_A": frozenset({"R1", "R2"}),
            "INC": frozenset({"R1", "R2"}),
            "STAGED_HARDENED": frozenset({"R3P"}) | r4_set,
            "STAGED_BASE": frozenset({"R3P"}),
            "Z_HARDENED": frozenset({"R3P"}) | r4_set,
        }
        coated_routes_set = frozenset()
        elig_mask = 0

    arms_unc = [
        (0.88, a_h2, h3_unc[0], a_h4),
        (c1_bxy, b_h2, h3_unc[1], b_h4),
        (c1_bxy, x_h2, h3_unc[2], x_h4),
        (c1_bxy, y_h2, h3_unc[3], y_h4),
        (d_h1, d_h2_final, h3_unc[4], d_h4),
    ]
    if z_active:
        arms_unc.append((z_h1, z_h2, h3_unc[5], z_h4))

    res = w7.eval_exact_n_arm(
        arms_unc, [d1, d2, d3, d4], [c1_eff, c2_eff, c3_eff, c4_eff], routes_vec, cell_classes, compat_map,
        coated_overlay_active=overlay_active,
        coated_b_active=overlay_active,
        coated_y_active=overlay_active,
        coated_routes=coated_routes_set,
        coated_eligible_arm_mask=elig_mask,
        compute_strassen=compute_strassen,
        compute_h23_lp=compute_h23_lp,
    )

    # Strict Design-A firewall verification across EVERY SINGLE evaluation
    for h in range(4):
        require(
            abs(res["design_a_4_marginals_exact"][h] - DESIGN_A_TUPLE[h]) <= 1e-12,
            f"Design-A H{h+1} marginal breach in {name}: {res['design_a_4_marginals_exact'][h]} vs {DESIGN_A_TUPLE[h]}",
        )
    require(
        abs(res["design_a_standalone_exact"] - DESIGN_A_STANDALONE) <= 1e-12,
        f"Design-A standalone breach in {name}: {res['design_a_standalone_exact']} vs {DESIGN_A_STANDALONE}",
    )
    require(res["design_a_only_coated_route_modular_mass_pp"] == 0.0, f"Design-A coated-route leak in {name}")
    require(res["non_eligible_product_coated_route_modular_leak_pp"] == 0.0, f"Non-eligible coated-route leak in {name}")

    return {
        "name": name,
        "design_a_firewall_verified": True,
        "c4_eff_route_level_exact_pct": c4_eff_route * 100.0,
        "c4_eff_arm_level_any_success_exact_pct": c4_eff_arm * 100.0,
        "hurdle_caps_route_level_exact_pct": [c1_eff * 100.0, c2_eff * 100.0, c3_eff * 100.0, c4_eff_route * 100.0],
        "ceiling_route_level_exact": (c1_eff * c2_eff * c3_eff * c4_eff_route) * 100.0,
        "ceiling_arm_h4_exact": (c1_eff * c2_eff * c3_eff * c4_eff_arm) * 100.0,
        **res,
    }


def summarize_row(r: dict[str, Any], ref_w6: dict[str, Any], ref_w7: dict[str, Any]) -> dict[str, Any]:
    for h in range(4):
        require(
            abs(r["design_a_4_marginals_exact"][h] - DESIGN_A_TUPLE[h]) <= 1e-12,
            f"Design-A H{h+1} marginal drift in summarize_row({r['name']})",
        )
    require(
        abs(r["design_a_standalone_exact"] - DESIGN_A_STANDALONE) <= 1e-12,
        f"Design-A standalone drift in summarize_row({r['name']})",
    )
    require(r["design_a_only_coated_route_modular_mass_pp"] == 0.0, f"Design-A coated leak in {r['name']}")
    out: dict[str, Any] = {
        "name": r["name"],
        "modular_exact": r["modular_exact"],
        "modular_pct": r["modular_pct"],
        "locked_exact": r["locked_exact"],
        "locked_pct": r["locked_pct"],
        "ceiling_exact": r["ceiling_exact"],
        "ceiling_pct": r["ceiling_pct"],
        "delta_vs_w6_pp": round(r["modular_exact"] - ref_w6["modular_exact"], 4),
        "delta_vs_w7_pp": round(r["modular_exact"] - ref_w7["modular_exact"], 4),
        "hurdle_caps_pct": r["hurdle_caps_pct"],
        "hurdle_caps_exact_pct": r["hurdle_caps_exact_pct"],
        "hurdle_any_success_pct": r["hurdle_any_success_pct"],
        "hurdle_any_success_exact_pct": r["hurdle_any_success_exact_pct"],
        "design_a_standalone_pct": round(r["design_a_standalone_exact"] * 100.0, 4),
        "design_a_only_coated_route_leak_pp": r["design_a_only_coated_route_modular_mass_pp"],
        "design_a_firewall_verified": True,
    }
    if "c4_eff_route_level_exact_pct" in r:
        out["c4_eff_route_level_pct"] = round(r["c4_eff_route_level_exact_pct"], 4)
        out["c4_eff_arm_level_any_success_pct"] = round(r["c4_eff_arm_level_any_success_exact_pct"], 4)
        out["hurdle_caps_route_level_pct"] = [round(x, 4) for x in r["hurdle_caps_route_level_exact_pct"]]
        out["ceiling_route_level_pct"] = round(r["ceiling_route_level_exact"], 4)
        out["ceiling_arm_h4_pct"] = round(r["ceiling_arm_h4_exact"], 4)
    if "strassen_h123_h4_pct" in r:
        out["strassen_h123_h4_pct"] = r["strassen_h123_h4_pct"]
    if "sharp_h23_lp_pct" in r:
        out["sharp_h23_lp_pct"] = r["sharp_h23_lp_pct"]
    return out


TRISTATE_P_HOLD_GRID: tuple[tuple[str, float], ...] = (
    ("p_hold_0p00_all_nonpass_eligible_upper_sensitivity", 0.00),
    ("p_hold_0p25", 0.25),
    ("p_hold_0p50", 0.50),
    ("p_hold_0p75", 0.75),
    ("p_hold_1p00_no_fallback_credit_endpoint", 1.00),
)


def verify_raw_receipt_bytes_content(
    existing_bytes: bytes,
    expected_bytes: bytes,
    expected_portable_sha: str,
    *,
    label: str = "<memory>",
) -> None:
    """Strictly in-memory raw-byte check rejecting CRLF/CR line-ending drift or any 1-byte mismatch."""
    require(b"\r" not in existing_bytes, f"--check rejected CR/CRLF line endings in {label}")
    existing_obj = json.loads(existing_bytes.decode("utf-8"))
    require(
        existing_obj.get("portable_payload_sha256") == expected_portable_sha,
        f"--check portable_payload_sha256 mismatch: disk={existing_obj.get('portable_payload_sha256')} vs recomputed={expected_portable_sha}",
    )
    require(
        existing_bytes == expected_bytes
        and hashlib.sha256(existing_bytes).hexdigest() == hashlib.sha256(expected_bytes).hexdigest(),
        f"--check raw byte-exact serialization mismatch against {label}",
    )


def verify_raw_receipt_bytes(
    check_path: Path,
    expected_bytes: bytes,
    expected_portable_sha: str,
) -> None:
    """Strictly read-only raw-byte file check delegating to in-memory byte-stream validation."""
    require(check_path.is_file(), f"--check target receipt does not exist: {check_path}")
    verify_raw_receipt_bytes_content(
        check_path.read_bytes(),
        expected_bytes,
        expected_portable_sha,
        label=str(check_path),
    )


def compute_exact_768_1536_3072_evs(
    *,
    mw_c3_mode: str,
    include_mw_c4: bool,
    cuff_conditional_mode: str,  # "independent" | "cuff_partial_or_full" | "cuff_full_only" | "cuff_partial_or_full_plus_r4_s5b"
    native_d_h2: bool,
    w7_ev_ref: dict[str, float],
    shared_memo: dict[tuple[Any, ...], tuple[float, float]],
    option_a_arm_shift: float = -0.005,
    partial_fa_mode: str = "full_shift",
    s4_fail_fallback: str = "option_a_hold_ccl22",  # "option_a_hold_ccl22" | "keep_w6_0p9_ccl22"
    allow_c_on_passive_zwit_overlay: bool = False,  # Strict live GATE-42:15 operative default
) -> dict[str, Any]:
    """
    Computes exact Stage-0 scenario-average EVs splitting independent (s5a_outcome, s5b)
    across ALL 3 Mega-Wave prior regimes x {Conservative, Central, Upper}:
      1. clean_zero_drug_768state (24 W6 x 2 C x 16 [s3, s4, s5a, s5b]; a_p=False, b_p=False)
         — Primary unconditional zero-drug track (= p_hold_given_nonpass = 1.0 no-fallback-credit endpoint).
      2. tristate_hold_aware_2304state_ev (24 W6 x 2 B x 2 C x 2 s3 x 2 s4 x 3 s5a_outcome x 2 s5b = 2,304 states;
         a_p=False) explicitly separating passive-brush Stage-0 outcomes into PASS (prob p5a), HOLD
         (prob (1-p5a)*p_hold; ZERO GATE-41 fallback credit!), and CONFIRMED_FAIL (prob (1-p5a)*(1-p_hold);
         GATE-41 fallback eligible) across p_hold in {0.0, 0.25, 0.50, 0.75, 1.0}.
      3. policy_aligned_gate41_fallback_1536state (all-non-PASS-eligible upper sensitivity = p_hold = 0.0).
      4. retired_gate40_counterfactual_3072state (192 W7 x 16 [s3, s4, s5a, s5b]; includes retired a_p)
         — Counterfactual envelope retaining permanently retired Pirfenidone GATE-40; NOT active under Booking A.
    """
    valid_modes = ("independent", "cuff_partial_or_full", "cuff_full_only", "cuff_partial_or_full_plus_r4_s5b")
    require(cuff_conditional_mode in valid_modes, f"Bad cuff_conditional_mode={cuff_conditional_mode}")
    require(partial_fa_mode in ("full_shift", "noinv_raw", "noinv_capped"), f"Bad partial_fa_mode={partial_fa_mode}")
    require(
        s4_fail_fallback in ("option_a_hold_ccl22", "keep_w6_0p9_ccl22"),
        f"Bad s4_fail_fallback={s4_fail_fallback}",
    )

    def eval_cached(
        c1_p: bool, c2_p: bool, c3_lvl: str, c4_p: bool,
        a_p: bool, b_p: bool, c_p: bool,
        s3: bool, s4: bool, s5a_outcome: str, s5b: bool,
    ) -> tuple[float, float]:
        require(s5a_outcome in ("PASS", "HOLD", "CONFIRMED_FAIL"), f"Bad s5a_outcome={s5a_outcome}")
        if cuff_conditional_mode == "independent":
            cuff_ok = True
            s5b_ok = True
        elif cuff_conditional_mode == "cuff_partial_or_full":
            cuff_ok = c3_lvl in ("partial", "full")
            s5b_ok = cuff_ok
        elif cuff_conditional_mode == "cuff_partial_or_full_plus_r4_s5b":
            cuff_ok = c3_lvl in ("partial", "full")
            s5b_ok = cuff_ok and c1_p and c2_p
        else:
            cuff_ok = c3_lvl == "full"
            s5b_ok = cuff_ok

        eff_s4 = s4 and include_mw_c4 and cuff_ok
        if eff_s4:
            eff_hold_ccl22 = False
        elif s4_fail_fallback == "keep_w6_0p9_ccl22" and include_mw_c4:
            eff_hold_ccl22 = False
        else:
            eff_hold_ccl22 = True
        eff_zwit = (s5a_outcome == "PASS")
        eff_dimbir = s5b and s5b_ok
        # Fallback drug coatings activate ONLY on CONFIRMED_FAIL (ZERO fallback credit on PASS or HOLD!)
        confirmed_fail = (s5a_outcome == "CONFIRMED_FAIL")
        eff_a = confirmed_fail and a_p
        eff_b = confirmed_fail and b_p
        eff_c3_mode = mw_c3_mode if s3 else None

        key = (
            c1_p, c2_p, c3_lvl, c4_p, eff_a, eff_b, c_p,
            eff_c3_mode, eff_s4, eff_hold_ccl22, eff_zwit, eff_dimbir,
            native_d_h2, option_a_arm_shift, partial_fa_mode, allow_c_on_passive_zwit_overlay,
        )
        cached = shared_memo.get(key)
        if cached is not None:
            return cached
        r = eval_megawave_state(
            f"ev_{key}",
            c1_pass=c1_p, c2_pass=c2_p, c3_level=c3_lvl, c4_pass=c4_p,
            w7_a_on=eff_a, w7_b_on=eff_b, w7_c_on=c_p,
            mw_c3_mode=eff_c3_mode,
            retire_ins_l82i=True,
            hold_w6_ccl22=eff_hold_ccl22,
            mw_c4_on=eff_s4,
            partial_fa_mode=partial_fa_mode,
            option_a_arm_shift=option_a_arm_shift,
            mw_c5_zwit_on=eff_zwit,
            mw_c5_dimbir_on=eff_dimbir,
            mw_c5_native_d_in_build_h2=native_d_h2,
            allow_c_on_passive_zwit_overlay=allow_c_on_passive_zwit_overlay,
            compute_strassen=False, compute_h23_lp=False,
        )
        val = (r["modular_exact"], r["locked_exact"])
        shared_memo[key] = val
        return val

    clean_768_vals: list[tuple[tuple[bool, bool, str, bool, bool, bool, bool, bool, bool], tuple[float, float]]] = []
    tristate_2304_vals: list[tuple[tuple[bool, bool, str, bool, bool, bool, bool, bool, str, bool], tuple[float, float]]] = []
    gate41_1536_vals: list[tuple[tuple[bool, bool, str, bool, bool, bool, bool, bool, bool, bool], tuple[float, float]]] = []
    cf_3072_vals: list[tuple[tuple[bool, bool, str, bool, bool, bool, bool, bool, bool, bool, bool], tuple[float, float]]] = []
    for c1_p in (False, True):
        for c2_p in (False, True):
            for c3_lvl in ("none", "partial", "full"):
                for c4_p in (False, True):
                    for c_p in (False, True):
                        for s3 in (False, True):
                            for s4 in (False, True):
                                for s5b in (False, True):
                                    for s5a_out in ("PASS", "HOLD", "CONFIRMED_FAIL"):
                                        for b_p in (False, True):
                                            v_tri = eval_cached(c1_p, c2_p, c3_lvl, c4_p, False, b_p, c_p, s3, s4, s5a_out, s5b)
                                            tristate_2304_vals.append(((c1_p, c2_p, c3_lvl, c4_p, b_p, c_p, s3, s4, s5a_out, s5b), v_tri))
                                    for s5a in (False, True):
                                        s5a_bin_out = "PASS" if s5a else "CONFIRMED_FAIL"
                                        v_c = eval_cached(c1_p, c2_p, c3_lvl, c4_p, False, False, c_p, s3, s4, s5a_bin_out, s5b)
                                        clean_768_vals.append(((c1_p, c2_p, c3_lvl, c4_p, c_p, s3, s4, s5a, s5b), v_c))
                                        for b_p in (False, True):
                                            v_g41 = eval_cached(c1_p, c2_p, c3_lvl, c4_p, False, b_p, c_p, s3, s4, s5a_bin_out, s5b)
                                            gate41_1536_vals.append(((c1_p, c2_p, c3_lvl, c4_p, b_p, c_p, s3, s4, s5a, s5b), v_g41))
                                        for a_p in (False, True):
                                            for b_p in (False, True):
                                                v_f = eval_cached(c1_p, c2_p, c3_lvl, c4_p, a_p, b_p, c_p, s3, s4, s5a_bin_out, s5b)
                                                cf_3072_vals.append(((c1_p, c2_p, c3_lvl, c4_p, a_p, b_p, c_p, s3, s4, s5a, s5b), v_f))

    require(len(clean_768_vals) == 768, f"Expected 768 clean states, got {len(clean_768_vals)}")
    require(len(tristate_2304_vals) == 2304, f"Expected 2304 tri-state HOLD-aware states, got {len(tristate_2304_vals)}")
    require(len(gate41_1536_vals) == 1536, f"Expected 1536 GATE-41 fallback states, got {len(gate41_1536_vals)}")
    require(len(cf_3072_vals) == 3072, f"Expected 3072 retired-GATE-40 counterfactual states, got {len(cf_3072_vals)}")

    regimes_out: dict[str, Any] = {}
    for reg_name, reg_priors in MEGAWAVE_PRIOR_REGIMES.items():
        prof_out: dict[str, Any] = {}
        for prof, base_pr in BASE_W6_W7_PRIOR_PROFILES.items():
            pa_p, pb_p, pc_p = base_pr["w7_abc"]
            p3, p4, p5a, p5b = reg_priors[prof]
            ev768_mod = ev768_lck = w768_sum = 0.0
            for (c1_p, c2_p, c3_lvl, c4_p, c_p, s3, s4, s5a, s5b), (mc, lc) in clean_768_vals:
                w = (
                    (base_pr["c1"] if c1_p else 1.0 - base_pr["c1"])
                    * (base_pr["c2"] if c2_p else 1.0 - base_pr["c2"])
                    * base_pr["c3"][c3_lvl]
                    * (base_pr["c4"] if c4_p else 1.0 - base_pr["c4"])
                    * (pc_p if c_p else 1.0 - pc_p)
                    * (p3 if s3 else 1.0 - p3)
                    * (p4 if s4 else 1.0 - p4)
                    * (p5a if s5a else 1.0 - p5a)
                    * (p5b if s5b else 1.0 - p5b)
                )
                w768_sum += w
                ev768_mod += w * mc
                ev768_lck += w * lc

            ev1536_mod = ev1536_lck = w1536_sum = 0.0
            for (c1_p, c2_p, c3_lvl, c4_p, b_p, c_p, s3, s4, s5a, s5b), (mg, lg) in gate41_1536_vals:
                w = (
                    (base_pr["c1"] if c1_p else 1.0 - base_pr["c1"])
                    * (base_pr["c2"] if c2_p else 1.0 - base_pr["c2"])
                    * base_pr["c3"][c3_lvl]
                    * (base_pr["c4"] if c4_p else 1.0 - base_pr["c4"])
                    * (pb_p if b_p else 1.0 - pb_p)
                    * (pc_p if c_p else 1.0 - pc_p)
                    * (p3 if s3 else 1.0 - p3)
                    * (p4 if s4 else 1.0 - p4)
                    * (p5a if s5a else 1.0 - p5a)
                    * (p5b if s5b else 1.0 - p5b)
                )
                w1536_sum += w
                ev1536_mod += w * mg
                ev1536_lck += w * lg

            w7_ref_val = w7_ev_ref[prof]

            # Exact 2,304-state tri-state HOLD-aware EV sweep (GATE-41 weighted ONLY on CONFIRMED_FAIL, ZERO on HOLD!)
            tristate_sweep: dict[str, Any] = {}
            prev_tri_mod: Optional[float] = None
            for ph_lbl, p_hold in TRISTATE_P_HOLD_GRID:
                p_s5a_map = {
                    "PASS": p5a,
                    "HOLD": (1.0 - p5a) * p_hold,
                    "CONFIRMED_FAIL": (1.0 - p5a) * (1.0 - p_hold),
                }
                ev_tri_mod = ev_tri_lck = w_tri_sum = 0.0
                for (c1_p, c2_p, c3_lvl, c4_p, b_p, c_p, s3, s4, s5a_out, s5b), (mt, lt) in tristate_2304_vals:
                    w = (
                        (base_pr["c1"] if c1_p else 1.0 - base_pr["c1"])
                        * (base_pr["c2"] if c2_p else 1.0 - base_pr["c2"])
                        * base_pr["c3"][c3_lvl]
                        * (base_pr["c4"] if c4_p else 1.0 - base_pr["c4"])
                        * (pb_p if b_p else 1.0 - pb_p)
                        * (pc_p if c_p else 1.0 - pc_p)
                        * (p3 if s3 else 1.0 - p3)
                        * (p4 if s4 else 1.0 - p4)
                        * p_s5a_map[s5a_out]
                        * (p5b if s5b else 1.0 - p5b)
                    )
                    w_tri_sum += w
                    ev_tri_mod += w * mt
                    ev_tri_lck += w * lt
                require(abs(w_tri_sum - 1.0) <= 1e-12, f"2304-state weight drift in {reg_name}/{prof}/{ph_lbl}: {w_tri_sum}")
                expected_convex = (1.0 - p_hold) * ev1536_mod + p_hold * ev768_mod
                require(
                    abs(ev_tri_mod - expected_convex) <= 1e-11,
                    f"Tri-state HOLD convex identity breach in {reg_name}/{prof}/{ph_lbl}: {ev_tri_mod} vs {expected_convex}",
                )
                if prev_tri_mod is not None:
                    require(
                        prev_tri_mod >= ev_tri_mod - 1e-10,
                        f"Tri-state HOLD monotonicity breach in {reg_name}/{prof}/{ph_lbl}",
                    )
                prev_tri_mod = ev_tri_mod
                tristate_sweep[ph_lbl] = {
                    "p_hold_given_nonpass": p_hold,
                    "modular_exact": ev_tri_mod,
                    "modular_pct": round(ev_tri_mod, 4),
                    "locked_pct": round(ev_tri_lck, 4),
                    "delta_vs_w7_192st_pp": round(ev_tri_mod - w7_ref_val, 4),
                    "beats_w7_192st": bool(ev_tri_mod > w7_ref_val),
                }

            ev3072_mod = ev3072_lck = w3072_sum = 0.0
            for (c1_p, c2_p, c3_lvl, c4_p, a_p, b_p, c_p, s3, s4, s5a, s5b), (mf, lf) in cf_3072_vals:
                w = (
                    (base_pr["c1"] if c1_p else 1.0 - base_pr["c1"])
                    * (base_pr["c2"] if c2_p else 1.0 - base_pr["c2"])
                    * base_pr["c3"][c3_lvl]
                    * (base_pr["c4"] if c4_p else 1.0 - base_pr["c4"])
                    * (pa_p if a_p else 1.0 - pa_p)
                    * (pb_p if b_p else 1.0 - pb_p)
                    * (pc_p if c_p else 1.0 - pc_p)
                    * (p3 if s3 else 1.0 - p3)
                    * (p4 if s4 else 1.0 - p4)
                    * (p5a if s5a else 1.0 - p5a)
                    * (p5b if s5b else 1.0 - p5b)
                )
                w3072_sum += w
                ev3072_mod += w * mf
                ev3072_lck += w * lf

            require(abs(w768_sum - 1.0) <= 1e-12, f"768-state weight drift in {reg_name}/{prof}: {w768_sum}")
            require(abs(w1536_sum - 1.0) <= 1e-12, f"1536-state weight drift in {reg_name}/{prof}: {w1536_sum}")
            require(abs(w3072_sum - 1.0) <= 1e-12, f"3072-state weight drift in {reg_name}/{prof}: {w3072_sum}")
            require(
                ev1536_mod >= ev768_mod - 1e-10,
                f"Policy-aligned 1536-state EV < Clean 768-state EV in {reg_name}/{prof}: {ev1536_mod} < {ev768_mod}",
            )
            require(
                ev3072_mod >= ev1536_mod - 1e-10,
                f"Retired-GATE-40 counterfactual 3072-state EV < 1536-state EV in {reg_name}/{prof}: {ev3072_mod} < {ev1536_mod}",
            )
            prof_out[prof] = {
                "priors_mw_p3_p4_p5a_p5b": [p3, p4, p5a, p5b],
                "clean_zero_drug_768state_modular_exact": ev768_mod,
                "clean_zero_drug_768state_modular_pct": round(ev768_mod, 4),
                "clean_zero_drug_768state_locked_pct": round(ev768_lck, 4),
                "clean_zero_drug_768state_delta_vs_w7_192st_pp": round(ev768_mod - w7_ref_val, 4),
                "clean_zero_drug_768state_beats_w7_192st": bool(ev768_mod > w7_ref_val),
                "policy_aligned_gate41_fallback_1536state_modular_exact": ev1536_mod,
                "policy_aligned_gate41_fallback_1536state_modular_pct": round(ev1536_mod, 4),
                "policy_aligned_gate41_fallback_1536state_locked_pct": round(ev1536_lck, 4),
                "policy_aligned_gate41_fallback_1536state_delta_vs_w7_192st_pp": round(ev1536_mod - w7_ref_val, 4),
                "policy_aligned_gate41_fallback_1536state_beats_w7_192st": bool(ev1536_mod > w7_ref_val),
                "policy_aligned_1536state_scope_label": "all_nonpass_eligible_upper_sensitivity_p_hold_0p00",
                "tristate_hold_aware_2304state_ev": tristate_sweep,
                "retired_gate40_counterfactual_3072state_modular_exact": ev3072_mod,
                "retired_gate40_counterfactual_3072state_modular_pct": round(ev3072_mod, 4),
                "retired_gate40_counterfactual_3072state_locked_pct": round(ev3072_lck, 4),
                "retired_gate40_counterfactual_3072state_delta_vs_w7_192st_pp": round(ev3072_mod - w7_ref_val, 4),
                "retired_gate40_counterfactual_3072state_beats_w7_192st": bool(ev3072_mod > w7_ref_val),
            }
        regimes_out[reg_name] = {
            **prof_out,
            "clean_zero_drug_768state_beats_w7_all_3_profiles": all(
                prof_out[p]["clean_zero_drug_768state_beats_w7_192st"] for p in ("Conservative", "Central", "Upper")
            ),
            "policy_aligned_gate41_fallback_1536state_beats_w7_all_3_profiles": all(
                prof_out[p]["policy_aligned_gate41_fallback_1536state_beats_w7_192st"] for p in ("Conservative", "Central", "Upper")
            ),
            "tristate_hold_aware_2304state_beats_w7_all_3_profiles": {
                ph_lbl: all(
                    prof_out[p]["tristate_hold_aware_2304state_ev"][ph_lbl]["beats_w7_192st"]
                    for p in ("Conservative", "Central", "Upper")
                )
                for ph_lbl, _ in TRISTATE_P_HOLD_GRID
            },
            "retired_gate40_counterfactual_3072state_beats_w7_all_3_profiles": all(
                prof_out[p]["retired_gate40_counterfactual_3072state_beats_w7_192st"] for p in ("Conservative", "Central", "Upper")
            ),
        }

    return {
        "mw_c3_mode": mw_c3_mode,
        "include_mw_c4": include_mw_c4,
        "cuff_conditional_mode": cuff_conditional_mode,
        "native_d_h2_booking": native_d_h2,
        "option_a_arm_shift": option_a_arm_shift,
        "partial_fa_mode": partial_fa_mode,
        "s4_fail_fallback": s4_fail_fallback,
        "allow_c_on_passive_zwit_overlay": allow_c_on_passive_zwit_overlay,
        "clean_states_evaluated": 768,
        "tristate_hold_aware_states_evaluated": 2304,
        "policy_aligned_gate41_fallback_states_evaluated": 1536,
        "retired_gate40_counterfactual_states_evaluated": 3072,
        "tristate_hold_aware_scope_note": (
            "Under the published tri-state Stage-0 rule (PASS / HOLD / CONFIRMED_FAIL), HOLD receives ZERO "
            "GATE-41 fallback credit; GATE-41 is weighted strictly on the (1 - p_hold_given_nonpass) confirmed "
            "NI-failure fraction. Thus 1,536-state (p_hold=0.00) is explicitly the all_nonpass_eligible_upper_sensitivity "
            "and 768-state (p_hold=1.00) is the no_fallback_credit_endpoint."
        ),
        "retired_gate40_counterfactual_scope_note": (
            "3,072-state envelope retains permanently retired Pirfenidone GATE-40 (a_p) purely as a "
            "counterfactual comparison; NOT active under IIP-0072 / DEC-154 Booking A."
        ),
        "prior_regimes": regimes_out,
    }


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="OpenIslet Phase 1 Master Mega-Wave Verifier v1.5.0 (zero-disk-I/O read-only bare & --check modes; explicit --out required to write)."
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=None,
        help="Explicit output path to write deterministic LF JSON receipt (omitting both --out and --check runs strictly read-only with ZERO disk writes).",
    )
    parser.add_argument(
        "--check",
        type=Path,
        default=None,
        help="Read-only verification mode: recompute receipt in memory and verify raw UTF-8 LF byte-exact & SHA-256 identity against <path> with ZERO disk writes.",
    )
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> None:
    args = parse_args(argv)
    if args.out is not None and args.check is not None:
        raise RuntimeError("FAIL-CLOSED PHASE-1 VERIFIER ERROR: --out and --check are mutually exclusive.")
    print("=" * 108)
    print("OPENISLET PHASE 1 MASTER MEGA-WAVE VERIFIER v1.5.0 (2^24 LIVE REBASE, TRI-STATE HOLD EV, ZERO-DISK-IO CHECK, -O -B -W error)")
    print("=" * 108)

    # ------------------------------------------------------------------
    # 0. Exact Channel-a Accounting Verification (FULL & NOINV), Exhaustive 192-State Live Parity,
    #    MW-C5a 24-State Zero-Spillover & Runtime Self-Tests
    # ------------------------------------------------------------------
    dc3_l82i_only_50 = channel_a_delta_c3_full(0.9, include_ins_l82i=False, omega=0.50)
    dc3_l82i_only_75 = channel_a_delta_c3_full(0.9, include_ins_l82i=False, omega=0.75)
    dc3_opt_a_50 = channel_a_delta_c3_full(0.0, include_ins_l82i=False, omega=0.50)
    dc3_opt_a_75 = channel_a_delta_c3_full(0.0, include_ins_l82i=False, omega=0.75)
    dc3_opt_b_low_50 = channel_a_delta_c3_full(1.5, include_ins_l82i=False, omega=0.50)
    dc3_opt_b_50 = channel_a_delta_c3_full(1.8, include_ins_l82i=False, omega=0.50)
    dc3_opt_b_75 = channel_a_delta_c3_full(1.8, include_ins_l82i=False, omega=0.75)
    dc3_opt_b_hi_50 = channel_a_delta_c3_full(2.1, include_ins_l82i=False, omega=0.50)

    dc3_noinv_opt_a_raw_50 = channel_a_delta_c3_noinv(0.0, include_ins_l82i=False, omega=0.50, capped_to_w6_93=False)
    dc3_noinv_opt_a_cap_50 = channel_a_delta_c3_noinv(0.0, include_ins_l82i=False, omega=0.50, capped_to_w6_93=True)
    dc3_noinv_opt_a_raw_75 = channel_a_delta_c3_noinv(0.0, include_ins_l82i=False, omega=0.75, capped_to_w6_93=False)
    dc3_noinv_opt_b_raw_50 = channel_a_delta_c3_noinv(1.8, include_ins_l82i=False, omega=0.50, capped_to_w6_93=False)
    dc3_noinv_opt_b_raw_75 = channel_a_delta_c3_noinv(1.8, include_ins_l82i=False, omega=0.75, capped_to_w6_93=False)

    require(abs(dc3_opt_a_50 * 100.0 - (-0.291601092399)) <= 1e-10, f"Option A omega=0.50 F_a drift: {dc3_opt_a_50*100.0}")
    require(abs(dc3_opt_a_75 * 100.0 - (-0.145800546199)) <= 1e-10, f"Option A omega=0.75 F_a drift: {dc3_opt_a_75*100.0}")
    require(abs(dc3_opt_b_50 * 100.0 - 0.078836777424) <= 1e-10, f"Option B omega=0.50 F_a drift: {dc3_opt_b_50*100.0}")
    require(abs(dc3_opt_b_75 * 100.0 - 0.039418388712) <= 1e-10, f"Option B omega=0.75 F_a drift: {dc3_opt_b_75*100.0}")
    require(abs(dc3_noinv_opt_a_raw_50 * 100.0 - (-0.512272189349)) <= 1e-10, f"NOINV OptA raw drift: {dc3_noinv_opt_a_raw_50*100.0}")
    require(abs(dc3_noinv_opt_a_cap_50 * 100.0 - (-0.200000000000)) <= 1e-10, f"NOINV OptA cap drift: {dc3_noinv_opt_a_cap_50*100.0}")
    require(abs(dc3_noinv_opt_b_raw_50 * 100.0 - 0.138497041420) <= 1e-10, f"NOINV OptB raw drift: {dc3_noinv_opt_b_raw_50*100.0}")

    l0 = w7.eval_core_3arm_l0()
    w6_5 = w7._eval_wave7_in_wave6_state("Wave6_5Arm_Central", c4_pass=False, compute_strassen=True)
    w6_6 = w7._eval_wave7_in_wave6_state("Wave6_6Arm_Central", compute_strassen=True, compute_h23_lp=True)
    w7_6 = w7._eval_wave7_in_wave6_state(
        "Wave7_6Arm_Central", a_on=True, b_on=True, c_on=True, tier="CENTRAL",
        ceiling_lift=True, compute_strassen=True, compute_h23_lp=True,
    )
    require(abs(l0["modular_exact"] - w7.PINNED_WAVE6_EXACT["L0_core_3arm_modular"]) <= 1e-11, "L0 parity drift")
    require(abs(w6_5["modular_exact"] - w7.PINNED_WAVE6_EXACT["Wave6_5Arm_Central_modular"]) <= 1e-11, "W6 5-arm parity drift")
    require(abs(w6_6["modular_exact"] - w7.PINNED_WAVE6_EXACT["Wave6_6Arm_Central_modular"]) <= 1e-11, "W6 6-arm parity drift")

    # Verify unified evaluator reproduces live Wave-6 (5-arm & 6-arm) and Wave-7 bit-for-bit (<= 1e-11)
    chk_w6_5 = eval_megawave_state("Check_Live_W6_5Arm", c4_pass=False, w7_c_on=False, compute_strassen=True)
    chk_w6 = eval_megawave_state("Check_Live_W6", w7_c_on=False, compute_strassen=True)
    chk_w7 = eval_megawave_state("Check_Live_W7", w7_a_on=True, w7_b_on=True, w7_c_on=True, compute_strassen=True)
    for lbl_p, r_got, r_ref in (("W6_5Arm", chk_w6_5, w6_5), ("W6_6Arm", chk_w6, w6_6), ("W7_6Arm", chk_w7, w7_6)):
        for fld in ("modular_exact", "locked_exact", "ceiling_exact"):
            require(abs(r_got[fld] - r_ref[fld]) <= 1e-11, f"Unified evaluator {lbl_p} {fld} drift")
        for hi in range(4):
            require(
                abs(r_got["hurdle_caps_exact_pct"][hi] - r_ref["hurdle_caps_exact_pct"][hi]) <= 1e-11,
                f"Unified evaluator {lbl_p} H{hi+1} cap drift",
            )

    # Exhaustive 192-state Wave-7 parity verification across ALL 192 states (modular, locked, ceiling, all 4 caps <= 1e-11)
    w6_ev_ref: dict[str, float] = {}
    w7_ev_ref: dict[str, float] = {}
    base_state_cache: dict[tuple[bool, bool, str, bool, bool, bool, bool], float] = {}
    max_192_parity_err = 0.0
    for c1_p in (False, True):
        for c2_p in (False, True):
            for c3_lvl in ("none", "partial", "full"):
                for c4_p in (False, True):
                    for a_p in (False, True):
                        for b_p in (False, True):
                            for c_p in (False, True):
                                st = eval_megawave_state(
                                    f"w7base_{int(c1_p)}{int(c2_p)}_{c3_lvl}_{int(c4_p)}_{int(a_p)}{int(b_p)}{int(c_p)}",
                                    c1_pass=c1_p, c2_pass=c2_p, c3_level=c3_lvl, c4_pass=c4_p,
                                    w7_a_on=a_p, w7_b_on=b_p, w7_c_on=c_p,
                                )
                                st_ref = w7._eval_wave7_in_wave6_state(
                                    f"w7ref_{int(c1_p)}{int(c2_p)}_{c3_lvl}_{int(c4_p)}_{int(a_p)}{int(b_p)}{int(c_p)}",
                                    c1_pass=c1_p, c2_pass=c2_p, c3_level=c3_lvl, c4_pass=c4_p,
                                    a_on=a_p, b_on=b_p, c_on=c_p, compute_strassen=False,
                                )
                                err_st = max(
                                    abs(st["modular_exact"] - st_ref["modular_exact"]),
                                    abs(st["locked_exact"] - st_ref["locked_exact"]),
                                    abs(st["ceiling_exact"] - st_ref["ceiling_exact"]),
                                    *(abs(st["hurdle_caps_exact_pct"][hi] - st_ref["hurdle_caps_exact_pct"][hi]) for hi in range(4)),
                                )
                                require(
                                    err_st <= 1e-11,
                                    f"192-state Wave-7 parity breach on {(c1_p, c2_p, c3_lvl, c4_p, a_p, b_p, c_p)}: {err_st}",
                                )
                                max_192_parity_err = max(max_192_parity_err, err_st)
                                base_state_cache[(c1_p, c2_p, c3_lvl, c4_p, a_p, b_p, c_p)] = st["modular_exact"]

    # Cross-check live OpenIslet Wave-7 JSON EVs directly (read-only) AND pinned constants <= 1e-10
    w7_live_json_path = OPENISLET_ROOT / "data/extracted/wave7_cellgemma_iip0062_0065_2p24_portfolio_v0.9.0.json"
    w7_live_ev_json = json.loads(w7_live_json_path.read_text(encoding="utf-8"))["audit_sensitivities"]["exact_192state_prelab_scenario_average"]
    for prof, pr in BASE_W6_W7_PRIOR_PROFILES.items():
        pa_p, pb_p, pc_p = pr["w7_abc"]
        m6 = m7 = 0.0
        for c1_p in (False, True):
            w1 = pr["c1"] if c1_p else (1.0 - pr["c1"])
            for c2_p in (False, True):
                w2 = pr["c2"] if c2_p else (1.0 - pr["c2"])
                for c3_lvl in ("none", "partial", "full"):
                    w3 = pr["c3"][c3_lvl]
                    for c4_p in (False, True):
                        w4 = pr["c4"] if c4_p else (1.0 - pr["c4"])
                        w24 = w1 * w2 * w3 * w4
                        m6 += w24 * base_state_cache[(c1_p, c2_p, c3_lvl, c4_p, False, False, False)]
                        for a_p in (False, True):
                            wa = pa_p if a_p else (1.0 - pa_p)
                            for b_p in (False, True):
                                wb = pb_p if b_p else (1.0 - pb_p)
                                for c_p in (False, True):
                                    wc = pc_p if c_p else (1.0 - pc_p)
                                    m7 += (w24 * wa * wb * wc) * base_state_cache[(c1_p, c2_p, c3_lvl, c4_p, a_p, b_p, c_p)]
        w6_ev_ref[prof] = m6
        w7_ev_ref[prof] = m7
        require(
            abs(m6 - PINNED_LIVE_W6_24STATE_EV[prof]) <= 1e-10
            and abs(m6 - w7_live_ev_json[prof]["wave6_24state_modular_exact"]) <= 1e-10,
            f"W6 24-state EV drift in {prof}: {m6}",
        )
        require(
            abs(m7 - PINNED_LIVE_W7_192STATE_EV[prof]) <= 1e-10
            and abs(m7 - w7_live_ev_json[prof]["wave7_192state_exact_modular_exact"]) <= 1e-10,
            f"W7 192-state EV drift in {prof}: {m7}",
        )

    # Enforce MW-C5a (C=False) zero-spillover checks (<= 1e-11) & exact PFD-parity against live Wave-6/Wave-7
    # across all 6 (tier x fixed_ceiling) modes on Central 6-arm AND across ALL 24 Wave-6 states at CENTRAL!
    c5a_invariance_ledger: dict[str, Any] = {}
    for tier in ("LOW", "CENTRAL", "HIGH"):
        for fc_mode, fc_tag in ((False, "CEIL_LIFT"), (True, "FIXED_CEIL")):
            lbl = f"MW_C5a_C_Off_{fc_tag}_{tier}"
            r_c5a = eval_megawave_state(
                lbl, w7_a_on=False, w7_b_on=False, w7_c_on=False,
                mw_c5_zwit_on=True, mw_c5_dimbir_on=False, mw_c5_tier=tier,
                fixed_ceiling_mode=fc_mode, compute_strassen=True,
            )
            r_pfd = w7._eval_wave7_in_wave6_state(
                f"Live_W7_PFD_{fc_tag}_{tier}", a_on=True, b_on=False, c_on=False,
                tier=tier, ceiling_lift=(not fc_mode), compute_strassen=False,
            )
            xdz_diff = abs(r_c5a["uncoated_xdz_only_modular_exact"] - w6_6["uncoated_xdz_only_modular_exact"])
            br1_diff = abs(r_c5a["uncoated_b_r1_marginal_exact"] - w6_6["uncoated_b_r1_marginal_exact"])
            r14_diff = abs(r_c5a["uncoated_r1_and_r4_joint_exact"] - w6_6["uncoated_r1_and_r4_joint_exact"])
            ad_h2_diff = max(
                abs(r_c5a["design_a_d_h2_joint_4cell_exact"][i] - w6_6["design_a_d_h2_joint_4cell_exact"][i])
                for i in range(4)
            )
            pfd_diff = max(
                abs(r_c5a["modular_exact"] - r_pfd["modular_exact"]),
                abs(r_c5a["locked_exact"] - r_pfd["locked_exact"]),
                abs(r_c5a["ceiling_exact"] - r_pfd["ceiling_exact"]),
            )
            require(xdz_diff <= 1e-11, f"MW-C5a uncoated X/D/Z spillover in {lbl}: {xdz_diff}")
            require(br1_diff <= 1e-11, f"MW-C5a uncoated B/R1 spillover in {lbl}: {br1_diff}")
            require(r14_diff <= 1e-11, f"MW-C5a uncoated R1&R4 drift in {lbl}: {r14_diff}")
            require(ad_h2_diff <= 1e-12, f"MW-C5a (A,D) H2 4-cell drift in {lbl}: {ad_h2_diff}")
            require(pfd_diff <= 1e-11, f"MW-C5a PFD-parity drift in {lbl}: {pfd_diff}")
            c5a_invariance_ledger[lbl] = {
                "modular_pct": r_c5a["modular_pct"],
                "uncoated_xdz_spillover_pp": 0.0,
                "uncoated_b_r1_spillover_pp": 0.0,
                "uncoated_r1_and_r4_drift_pp": 0.0,
                "design_a_d_h2_4cell_max_abs_diff": ad_h2_diff,
                "design_a_only_coated_route_leak_pp": 0.0,
                "pfd_parity_max_abs_diff_pp": pfd_diff,
            }

    max_c5a_24state_err = 0.0
    for c1_p in (False, True):
        for c2_p in (False, True):
            for c3_lvl in ("none", "partial", "full"):
                for c4_p in (False, True):
                    r_b = eval_megawave_state(
                        "c5a_24_base", c1_pass=c1_p, c2_pass=c2_p, c3_level=c3_lvl, c4_pass=c4_p, w7_c_on=False,
                    )
                    r_z = eval_megawave_state(
                        "c5a_24_zwit", c1_pass=c1_p, c2_pass=c2_p, c3_level=c3_lvl, c4_pass=c4_p, w7_c_on=False,
                        mw_c5_zwit_on=True, mw_c5_tier="CENTRAL",
                    )
                    r_p = w7._eval_wave7_in_wave6_state(
                        "c5a_24_pfd", c1_pass=c1_p, c2_pass=c2_p, c3_level=c3_lvl, c4_pass=c4_p,
                        a_on=True, b_on=False, c_on=False, tier="CENTRAL", compute_strassen=False,
                    )
                    err_24 = max(
                        abs(r_z["uncoated_xdz_only_modular_exact"] - r_b["uncoated_xdz_only_modular_exact"]),
                        abs(r_z["uncoated_b_r1_marginal_exact"] - r_b["uncoated_b_r1_marginal_exact"]),
                        abs(r_z["uncoated_r1_and_r4_joint_exact"] - r_b["uncoated_r1_and_r4_joint_exact"]),
                        abs(r_z["modular_exact"] - r_p["modular_exact"]),
                        abs(r_z["ceiling_exact"] - r_p["ceiling_exact"]),
                    )
                    require(err_24 <= 1e-11, f"MW-C5a 24-state spillover/PFD breach on {(c1_p, c2_p, c3_lvl, c4_p)}: {err_24}")
                    max_c5a_24state_err = max(max_c5a_24state_err, err_24)

    # Verify strict GATE-42 C-to-coated zero spillover on MW-C5a when allow_c_on_passive_zwit_overlay=False
    r_c5a_c_off = eval_megawave_state(
        "Check_C5a_C_Off", w7_c_on=False, mw_c5_zwit_on=True, mw_c5_dimbir_on=False, mw_c5_tier="CENTRAL",
    )
    r_c5a_strict_g42 = eval_megawave_state(
        "Check_C5a_Strict_G42", w7_c_on=True, mw_c5_zwit_on=True, mw_c5_dimbir_on=False,
        mw_c5_tier="CENTRAL", allow_c_on_passive_zwit_overlay=False,
    )
    c_to_zwit_coated_drift = abs(
        r_c5a_strict_g42["coated_only_by_modular_exact"] - r_c5a_c_off["coated_only_by_modular_exact"]
    )
    require(c_to_zwit_coated_drift <= 1e-12, f"Strict GATE-42 C-to-zwitterionic coated spillover: {c_to_zwit_coated_drift}")

    # Fail-closed behavioral regression self-tests (zero assert):
    # (a) hold_w6_ccl22=True with retire_ins_l82i=False MUST NOT inject spurious -0.50 pp INS-L82I arm penalty
    r_hold_only = eval_megawave_state("Check_HoldCCL22_KeepL82I", w7_c_on=False, hold_w6_ccl22=True, retire_ins_l82i=False)
    r_hold_only_exp = eval_megawave_state(
        "Check_HoldCCL22_KeepL82I_Exp", w7_c_on=False, hold_w6_ccl22=True, retire_ins_l82i=False, option_a_arm_shift=0.0,
    )
    require(
        abs(r_hold_only["modular_exact"] - r_hold_only_exp["modular_exact"]) <= 1e-12,
        "hold_w6_ccl22=True, retire_ins_l82i=False injected spurious INS-L82I arm penalty",
    )
    # (b) mw_c5_zero_dc2u_d=True MUST hold H2 cap strictly invariant vs Wave-6 even with default mw_c5_native_d_in_build_h2=True
    r_zero_d2u = eval_megawave_state("Check_Zero_dc2u", w7_c_on=False, mw_c5_dimbir_on=True, mw_c5_zero_dc2u_d=True)
    require(
        abs(r_zero_d2u["hurdle_caps_exact_pct"][1] - chk_w6["hurdle_caps_exact_pct"][1]) <= 1e-12,
        "mw_c5_zero_dc2u_d=True failed to hold H2 cap invariant",
    )
    # (c) Mutual exclusivity traps must fail closed with RuntimeError
    for bad_lbl, bad_kw in (
        ("mw_c4_on+hold_w6_ccl22", dict(mw_c4_on=True, hold_w6_ccl22=True)),
        ("mw_c5_zwit_on+w7_a_on", dict(mw_c5_zwit_on=True, w7_a_on=True)),
    ):
        raised = False
        try:
            eval_megawave_state(f"Check_Trap_{bad_lbl}", **bad_kw)
        except RuntimeError:
            raised = True
        require(raised, f"Mutual exclusivity trap failed to raise RuntimeError for {bad_lbl}")

    print(f"Baseline Parity Verified (<= 1e-11): L0={l0['modular_pct']:.4f}%, W6={w6_6['modular_pct']:.4f}%, W7={w7_6['modular_pct']:.4f}% (192-st max err={max_192_parity_err:.2e})")
    print(f"Live Pre-Lab EVs Verified (<= 1e-10): W6_24st={w6_ev_ref['Central']:.6f}%, W7_192st={w7_ev_ref['Central']:.12f}%")
    print(f"Channel-a Zero-Double-Count Shifts  : FULL OptA={dc3_opt_a_50*100:+.4f} pp / OptB={dc3_opt_b_50*100:+.4f} pp | NOINV raw OptA={dc3_noinv_opt_a_raw_50*100:+.4f} pp / OptB={dc3_noinv_opt_b_raw_50*100:+.4f} pp (om=0.50)")
    print(f"MW-C5a (C=False) Zero-Spillover     : PASS (all 24 W6 states + 6 tiers <= 1e-11, max={max_c5a_24state_err:.2e}; strict G42 <= 1e-12)")

    # ------------------------------------------------------------------
    # 1. Exact Pruning Ablations over Live Wave-7 (73.5239%)
    # ------------------------------------------------------------------
    print("\n--- SECTION 1: PRUNING ABLATIONS OVER LIVE WAVE-7 (73.5239%) ---")
    pruning_rows = {
        "Live_Wave6_6Arm_Central": chk_w6,
        "Live_Wave7_6Arm_Central": chk_w7,
        "Retire_Pirfenidone_Only_BC": eval_megawave_state("Retire_Pirfenidone_Only_BC", w7_a_on=False, w7_b_on=True, w7_c_on=True, compute_strassen=True),
        "Retire_Deucravacitinib_Only_AC": eval_megawave_state("Retire_Deucravacitinib_Only_AC", w7_a_on=True, w7_b_on=False, w7_c_on=True, compute_strassen=True),
        "Retire_Both_Drug_Coatings_C_Only": eval_megawave_state("Retire_Both_Drug_Coatings_C_Only", w7_a_on=False, w7_b_on=False, w7_c_on=True, compute_strassen=True),
        "Retire_INS_L82I_Only_ExactFa_CapOnly_Over_W7": eval_megawave_state(
            "Retire_INS_L82I_Only_ExactFa_CapOnly_Over_W7", w7_a_on=True, w7_b_on=True, w7_c_on=True,
            retire_ins_l82i=True, ins_l82i_only_arm_shift=0.0, compute_strassen=True,
        ),
        "Retire_INS_L82I_Only_ExactFa_CapPlusArm_Over_W7": eval_megawave_state(
            "Retire_INS_L82I_Only_ExactFa_CapPlusArm_Over_W7", w7_a_on=True, w7_b_on=True, w7_c_on=True,
            retire_ins_l82i=True, ins_l82i_only_arm_shift=-0.005, compute_strassen=True,
        ),
        "True_OptA_Hold_CCL22_Retire_L82I_CapOnly_Over_W7": eval_megawave_state(
            "True_OptA_Hold_CCL22_Retire_L82I_CapOnly_Over_W7", w7_a_on=True, w7_b_on=True, w7_c_on=True,
            retire_ins_l82i=True, hold_w6_ccl22=True, option_a_arm_shift=0.0, compute_strassen=True,
        ),
        "True_OptA_Hold_CCL22_Retire_L82I_CapPlusArm_Over_W7": eval_megawave_state(
            "True_OptA_Hold_CCL22_Retire_L82I_CapPlusArm_Over_W7", w7_a_on=True, w7_b_on=True, w7_c_on=True,
            retire_ins_l82i=True, hold_w6_ccl22=True, option_a_arm_shift=-0.005, compute_strassen=True,
        ),
        "True_OptA_Hold_CCL22_Retire_L82I_Om75_CapPlusArm_Over_W7": eval_megawave_state(
            "True_OptA_Hold_CCL22_Retire_L82I_Om75_CapPlusArm_Over_W7", w7_a_on=True, w7_b_on=True, w7_c_on=True,
            retire_ins_l82i=True, hold_w6_ccl22=True, h3_fa_omega=0.75, option_a_arm_shift=-0.005, compute_strassen=True,
        ),
        "Retire_PFD_Deucra_L82I_Hold_CCL22_Clean_Base": eval_megawave_state(
            "Retire_PFD_Deucra_L82I_Hold_CCL22_Clean_Base", w7_a_on=False, w7_b_on=False, w7_c_on=True,
            retire_ins_l82i=True, hold_w6_ccl22=True, option_a_arm_shift=-0.005, compute_strassen=True,
        ),
        "Demote_InvVax_Only_Over_W7": eval_megawave_state(
            "Demote_InvVax_Only_Over_W7", c3_level="partial", w7_a_on=True, w7_b_on=True, w7_c_on=True, compute_strassen=True,
        ),
    }
    pruning_out = {k: summarize_row(v, w6_6, w7_6) for k, v in pruning_rows.items()}
    for k, s in pruning_out.items():
        print(f"  {k:56s} | Mod={s['modular_pct']:7.4f}% (vs W7 {s['delta_vs_w7_pp']:+7.4f} pp) | Lock={s['locked_pct']:7.4f}%")

    # ------------------------------------------------------------------
    # 2. Standalone Honest MW-C3, MW-C4 (Zero Double-Count), MW-C5
    # ------------------------------------------------------------------
    print("\n--- SECTION 2: STANDALONE HONEST MW-C3, MW-C4 (ZERO DOUBLE-COUNT), MW-C5 ---")
    standalone_rows: dict[str, dict[str, Any]] = {}
    for tier in ("LOW", "CENTRAL", "HIGH"):
        standalone_rows[f"MW_C3_Strict_Gate28A_{tier}_Over_W7"] = eval_megawave_state(
            f"MW_C3_Strict_Gate28A_{tier}_Over_W7",
            w7_a_on=True, w7_b_on=True, w7_c_on=True, mw_c3_mode="strict_gate28a", mw_c3_tier=tier, compute_strassen=True,
        )
        standalone_rows[f"MW_C3_Arch1_H1_88_Locked_{tier}_Over_W7"] = eval_megawave_state(
            f"MW_C3_Arch1_H1_88_Locked_{tier}_Over_W7",
            w7_a_on=True, w7_b_on=True, w7_c_on=True, mw_c3_mode="arch1_h1_88_locked", mw_c3_tier=tier, compute_strassen=True,
        )
        standalone_rows[f"MW_C3_NonA_Maturation_{tier}_Over_W7"] = eval_megawave_state(
            f"MW_C3_NonA_Maturation_{tier}_Over_W7",
            w7_a_on=True, w7_b_on=True, w7_c_on=True, mw_c3_mode="option_non_a_maturation", mw_c3_tier=tier, compute_strassen=True,
        )
        standalone_rows[f"MW_C4_2xCCL22_ZeroDC_NetL82I_ZeroH2_{tier}_Over_W7"] = eval_megawave_state(
            f"MW_C4_2xCCL22_ZeroDC_NetL82I_ZeroH2_{tier}_Over_W7",
            w7_a_on=True, w7_b_on=True, w7_c_on=True, retire_ins_l82i=True, mw_c4_on=True, mw_c4_tier=tier, compute_strassen=True,
        )
        standalone_rows[f"MW_C5_Native_DH2_93_RetireDrugs_{tier}"] = eval_megawave_state(
            f"MW_C5_Native_DH2_93_RetireDrugs_{tier}",
            w7_a_on=False, w7_b_on=False, w7_c_on=True, mw_c5_zwit_on=True, mw_c5_dimbir_on=True,
            mw_c5_tier=tier, mw_c5_native_d_in_build_h2=True, compute_strassen=True,
        )
        standalone_rows[f"MW_C5_Sens_dc2u_0p0036_RetireDrugs_{tier}"] = eval_megawave_state(
            f"MW_C5_Sens_dc2u_0p0036_RetireDrugs_{tier}",
            w7_a_on=False, w7_b_on=False, w7_c_on=True, mw_c5_zwit_on=True, mw_c5_dimbir_on=True,
            mw_c5_tier=tier, mw_c5_native_d_in_build_h2=False, compute_strassen=True,
        )
    standalone_rows["MW_C4_2xCCL22_ZeroDC_Omega0p75_CENTRAL_Over_W7"] = eval_megawave_state(
        "MW_C4_2xCCL22_ZeroDC_Omega0p75_CENTRAL_Over_W7",
        w7_a_on=True, w7_b_on=True, w7_c_on=True, retire_ins_l82i=True, mw_c4_on=True,
        mw_c4_tier="CENTRAL", h3_fa_omega=0.75, compute_strassen=True,
    )
    standalone_rows["MW_C5a_Passive_Zwit_Only_C_Off_CENTRAL"] = eval_megawave_state(
        "MW_C5a_Passive_Zwit_Only_C_Off_CENTRAL",
        w7_a_on=False, w7_b_on=False, w7_c_on=False, mw_c5_zwit_on=True, mw_c5_dimbir_on=False, mw_c5_tier="CENTRAL", compute_strassen=True,
    )
    standalone_rows["MW_C5a_Passive_Zwit_Only_RetireDrugs_C_On_CENTRAL"] = eval_megawave_state(
        "MW_C5a_Passive_Zwit_Only_RetireDrugs_C_On_CENTRAL",
        w7_a_on=False, w7_b_on=False, w7_c_on=True, mw_c5_zwit_on=True, mw_c5_dimbir_on=False, mw_c5_tier="CENTRAL", compute_strassen=True,
    )
    standalone_rows["MW_C5b_D_IBMIR_Native_H2_93_Only_Over_W7_CENTRAL"] = eval_megawave_state(
        "MW_C5b_D_IBMIR_Native_H2_93_Only_Over_W7_CENTRAL",
        w7_a_on=True, w7_b_on=True, w7_c_on=True, mw_c5_zwit_on=False, mw_c5_dimbir_on=True,
        mw_c5_tier="CENTRAL", mw_c5_native_d_in_build_h2=True, compute_strassen=True,
    )
    standalone_rows["MW_C5b_D_IBMIR_Sens_dc2u_0p0036_Only_Over_W7_CENTRAL"] = eval_megawave_state(
        "MW_C5b_D_IBMIR_Sens_dc2u_0p0036_Only_Over_W7_CENTRAL",
        w7_a_on=True, w7_b_on=True, w7_c_on=True, mw_c5_zwit_on=False, mw_c5_dimbir_on=True,
        mw_c5_tier="CENTRAL", mw_c5_native_d_in_build_h2=False, compute_strassen=True,
    )
    standalone_out = {k: summarize_row(v, w6_6, w7_6) for k, v in standalone_rows.items()}
    for k, s in standalone_out.items():
        if "CENTRAL" in k:
            print(f"  {k:56s} | Mod={s['modular_pct']:7.4f}% (vs W7 {s['delta_vs_w7_pp']:+7.4f} pp) | Lock={s['locked_pct']:7.4f}% | Caps={s['hurdle_caps_pct']}")

    # ------------------------------------------------------------------
    # 3. Complete Governance Waterfall (Pure Mega-Wave Tiers: w7_tier = "CENTRAL" FIXED!)
    #    Every major row paired: Native build_h2_5arm(d_h2=0.93, dc2u_d=0.0) vs dc2u_d=0.0036
    # ------------------------------------------------------------------
    print("\n--- SECTION 3: GOVERNANCE WATERFALL (PURE MEGA-WAVE TIERS, w7_tier=CENTRAL FIXED) ---")
    waterfall_specs = [
        ("Strict_Gate28A_CCL22_Held",      "strict_gate28a",          False, True),
        ("Strict_Gate28A_Plus_2x_CCL22",   "strict_gate28a",          True,  False),
        ("Arch1_H1_88_Locked_CCL22_Held",  "arch1_h1_88_locked",      False, True),
        ("Arch1_H1_88_Locked_Plus_2x_CCL22", "arch1_h1_88_locked",    True,  False),
        ("Option_A_CCL22_Held",            "option_non_a_maturation", False, True),
        ("Option_B_Plus_2x_CCL22",         "option_non_a_maturation", True,  False),
    ]
    unified_rows: dict[str, dict[str, Any]] = {}
    for base_lbl, c3_mode, c4_on, hold_ccl22 in waterfall_specs:
        for tier in ("LOW", "CENTRAL", "HIGH"):
            want_lp = (tier == "CENTRAL") and (base_lbl in (
                "Strict_Gate28A_Plus_2x_CCL22",
                "Arch1_H1_88_Locked_Plus_2x_CCL22",
                "Option_A_CCL22_Held",
                "Option_B_Plus_2x_CCL22",
            ))
            # Primary clean booking: native build_h2_5arm(d_h2=0.93, dc2u_d=0.0), w7_tier="CENTRAL" fixed!
            unified_rows[f"{base_lbl}_Native_d93_{tier}"] = eval_megawave_state(
                f"{base_lbl}_Native_d93_{tier}",
                w7_a_on=False, w7_b_on=False, w7_c_on=True, w7_tier="CENTRAL",
                mw_c3_mode=c3_mode, mw_c3_tier=tier,
                retire_ins_l82i=True, hold_w6_ccl22=hold_ccl22, mw_c4_on=c4_on, mw_c4_tier=tier,
                mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_tier=tier,
                mw_c5_native_d_in_build_h2=True,
                compute_strassen=True, compute_h23_lp=want_lp,
            )
            # Explicit dc2u_d=0.0036 sensitivity paired at CENTRAL (and LOW/HIGH for Option A & B)
            if tier == "CENTRAL" or base_lbl in ("Option_A_CCL22_Held", "Option_B_Plus_2x_CCL22"):
                unified_rows[f"{base_lbl}_Sens_dc2u0036_{tier}"] = eval_megawave_state(
                    f"{base_lbl}_Sens_dc2u0036_{tier}",
                    w7_a_on=False, w7_b_on=False, w7_c_on=True, w7_tier="CENTRAL",
                    mw_c3_mode=c3_mode, mw_c3_tier=tier,
                    retire_ins_l82i=True, hold_w6_ccl22=hold_ccl22, mw_c4_on=c4_on, mw_c4_tier=tier,
                    mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_tier=tier,
                    mw_c5_native_d_in_build_h2=False,
                    compute_strassen=True, compute_h23_lp=False,
                )

    # Verify Strict Gate 28-A H1 cap is bit-identical to live Wave-6/Wave-7 (89.8389%)!
    for g28_key in ("Strict_Gate28A_CCL22_Held_Native_d93_CENTRAL", "Strict_Gate28A_Plus_2x_CCL22_Native_d93_CENTRAL"):
        require(
            abs(unified_rows[g28_key]["hurdle_caps_exact_pct"][0] - w6_6["hurdle_caps_exact_pct"][0]) <= 1e-11,
            f"Strict Gate 28-A H1 cap drifted from Wave-6 89.8389%: {unified_rows[g28_key]['hurdle_caps_exact_pct'][0]}",
        )

    # Explicit Option A & Option B Channel-a sensitivities (cap-only vs cap+arm -0.5 pp, omega=0.50 vs 0.75)
    ccl22_channel_a_sens_rows: dict[str, dict[str, Any]] = {}
    for nat_lbl, nat_flag in (("Native_d93", True), ("Sens_dc2u0036", False)):
        ccl22_channel_a_sens_rows[f"Option_A_CapOnly_Om50_{nat_lbl}"] = eval_megawave_state(
            f"Option_A_CapOnly_Om50_{nat_lbl}",
            w7_c_on=True, w7_tier="CENTRAL", mw_c3_mode="option_non_a_maturation",
            retire_ins_l82i=True, hold_w6_ccl22=True, h3_fa_omega=0.50, option_a_arm_shift=0.0,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=nat_flag, compute_strassen=True,
        )
        ccl22_channel_a_sens_rows[f"Option_A_CapPlusArm_Om75_{nat_lbl}"] = eval_megawave_state(
            f"Option_A_CapPlusArm_Om75_{nat_lbl}",
            w7_c_on=True, w7_tier="CENTRAL", mw_c3_mode="option_non_a_maturation",
            retire_ins_l82i=True, hold_w6_ccl22=True, h3_fa_omega=0.75, option_a_arm_shift=-0.005,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=nat_flag, compute_strassen=True,
        )
        ccl22_channel_a_sens_rows[f"Option_A_CapOnly_Om75_{nat_lbl}"] = eval_megawave_state(
            f"Option_A_CapOnly_Om75_{nat_lbl}",
            w7_c_on=True, w7_tier="CENTRAL", mw_c3_mode="option_non_a_maturation",
            retire_ins_l82i=True, hold_w6_ccl22=True, h3_fa_omega=0.75, option_a_arm_shift=0.0,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=nat_flag, compute_strassen=True,
        )
        ccl22_channel_a_sens_rows[f"Option_B_2xCCL22_Om75_{nat_lbl}"] = eval_megawave_state(
            f"Option_B_2xCCL22_Om75_{nat_lbl}",
            w7_c_on=True, w7_tier="CENTRAL", mw_c3_mode="option_non_a_maturation",
            retire_ins_l82i=True, mw_c4_on=True, h3_fa_omega=0.75,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=nat_flag, compute_strassen=True,
        )

    # Explicitly labeled Joint Wave-7 + Mega-Wave tier sweep (separated cleanly from pure Mega-Wave bands!)
    joint_w7_mw_sweep_rows: dict[str, dict[str, Any]] = {}
    for base_lbl, c3_mode, c4_on, hold_ccl22 in waterfall_specs:
        for tier in ("LOW", "HIGH"):
            joint_w7_mw_sweep_rows[f"Joint_W7_Plus_MW_{base_lbl}_Native_d93_{tier}"] = eval_megawave_state(
                f"Joint_W7_Plus_MW_{base_lbl}_Native_d93_{tier}",
                w7_a_on=False, w7_b_on=False, w7_c_on=True, w7_tier=tier,
                mw_c3_mode=c3_mode, mw_c3_tier=tier,
                retire_ins_l82i=True, hold_w6_ccl22=hold_ccl22, mw_c4_on=c4_on, mw_c4_tier=tier,
                mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_tier=tier,
                mw_c5_native_d_in_build_h2=True, compute_strassen=True,
            )

    # ------------------------------------------------------------------
    # 3b. Audit Stress Suite, Non-Operative AllowC=True Sensitivity, & Apples-to-Apples True Fixed-Ceiling Diagnostics
    # ------------------------------------------------------------------
    stress_rows: dict[str, dict[str, Any]] = {
        "Strict_Gate28A_CCL22_Held_Strict_GATE42_AllowC_False": eval_megawave_state(
            "Strict_Gate28A_CCL22_Held_Strict_GATE42_AllowC_False",
            w7_c_on=True, mw_c3_mode="strict_gate28a", retire_ins_l82i=True, hold_w6_ccl22=True,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
            allow_c_on_passive_zwit_overlay=False, compute_strassen=True,
        ),
        "Arch1_CCL22_Held_Strict_GATE42_AllowC_False": eval_megawave_state(
            "Arch1_CCL22_Held_Strict_GATE42_AllowC_False",
            w7_c_on=True, mw_c3_mode="arch1_h1_88_locked", retire_ins_l82i=True, hold_w6_ccl22=True,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
            allow_c_on_passive_zwit_overlay=False, compute_strassen=True,
        ),
        "Strict_Gate28A_2xCCL22_Strict_GATE42_AllowC_False": eval_megawave_state(
            "Strict_Gate28A_2xCCL22_Strict_GATE42_AllowC_False",
            w7_c_on=True, mw_c3_mode="strict_gate28a", retire_ins_l82i=True, mw_c4_on=True,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
            allow_c_on_passive_zwit_overlay=False, compute_strassen=True,
        ),
        "Arch1_2xCCL22_Strict_GATE42_AllowC_False": eval_megawave_state(
            "Arch1_2xCCL22_Strict_GATE42_AllowC_False",
            w7_c_on=True, mw_c3_mode="arch1_h1_88_locked", retire_ins_l82i=True, mw_c4_on=True,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
            allow_c_on_passive_zwit_overlay=False, compute_strassen=True,
        ),
        "Option_A_Strict_GATE42_AllowC_False_Native_d93": eval_megawave_state(
            "Option_A_Strict_GATE42_AllowC_False_Native_d93",
            w7_c_on=True, mw_c3_mode="option_non_a_maturation", retire_ins_l82i=True, hold_w6_ccl22=True,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
            allow_c_on_passive_zwit_overlay=False, compute_strassen=True,
        ),
        "Option_B_Strict_GATE42_AllowC_False_Native_d93": eval_megawave_state(
            "Option_B_Strict_GATE42_AllowC_False_Native_d93",
            w7_c_on=True, mw_c3_mode="option_non_a_maturation", retire_ins_l82i=True, mw_c4_on=True,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
            allow_c_on_passive_zwit_overlay=False, compute_strassen=True,
        ),
        "Option_B_Strict_GATE42_AllowC_False_Sens_dc2u0036": eval_megawave_state(
            "Option_B_Strict_GATE42_AllowC_False_Sens_dc2u0036",
            w7_c_on=True, mw_c3_mode="option_non_a_maturation", retire_ins_l82i=True, mw_c4_on=True,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=False,
            allow_c_on_passive_zwit_overlay=False, compute_strassen=True,
        ),
        # Explicitly labeled NON-OPERATIVE sensitivity diagnostics (hypothetical future GATE-42 coated-route amendment):
        "NonOperative_Sens_AllowC_On_Zwit_True_Strict_Gate28A_CCL22_Held": eval_megawave_state(
            "NonOperative_Sens_AllowC_On_Zwit_True_Strict_Gate28A_CCL22_Held",
            w7_c_on=True, mw_c3_mode="strict_gate28a", retire_ins_l82i=True, hold_w6_ccl22=True,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
            allow_c_on_passive_zwit_overlay=True, compute_strassen=True,
        ),
        "NonOperative_Sens_AllowC_On_Zwit_True_Arch1_CCL22_Held": eval_megawave_state(
            "NonOperative_Sens_AllowC_On_Zwit_True_Arch1_CCL22_Held",
            w7_c_on=True, mw_c3_mode="arch1_h1_88_locked", retire_ins_l82i=True, hold_w6_ccl22=True,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
            allow_c_on_passive_zwit_overlay=True, compute_strassen=True,
        ),
        "NonOperative_Sens_AllowC_On_Zwit_True_Option_B_2xCCL22": eval_megawave_state(
            "NonOperative_Sens_AllowC_On_Zwit_True_Option_B_2xCCL22",
            w7_c_on=True, mw_c3_mode="option_non_a_maturation", retire_ins_l82i=True, mw_c4_on=True,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
            allow_c_on_passive_zwit_overlay=True, compute_strassen=True,
        ),
        "Arch1_2xCCL22_UltraClean_Demote_InvVax_Native_d93": eval_megawave_state(
            "Arch1_2xCCL22_UltraClean_Demote_InvVax_Native_d93",
            c3_level="partial", w7_c_on=True, mw_c3_mode="arch1_h1_88_locked", retire_ins_l82i=True, mw_c4_on=True,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True, compute_strassen=True,
        ),
        "Option_A_UltraClean_Demote_InvVax_Native_d93": eval_megawave_state(
            "Option_A_UltraClean_Demote_InvVax_Native_d93",
            c3_level="partial", w7_c_on=True, mw_c3_mode="option_non_a_maturation", retire_ins_l82i=True, hold_w6_ccl22=True,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True, compute_strassen=True,
        ),
        "Option_A_UltraClean_Demote_InvVax_NOINV_Raw_Native_d93": eval_megawave_state(
            "Option_A_UltraClean_Demote_InvVax_NOINV_Raw_Native_d93",
            c3_level="partial", w7_c_on=True, mw_c3_mode="option_non_a_maturation", retire_ins_l82i=True, hold_w6_ccl22=True,
            partial_fa_mode="noinv_raw",
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True, compute_strassen=True,
        ),
        "Option_A_UltraClean_Demote_InvVax_NOINV_Capped_Native_d93": eval_megawave_state(
            "Option_A_UltraClean_Demote_InvVax_NOINV_Capped_Native_d93",
            c3_level="partial", w7_c_on=True, mw_c3_mode="option_non_a_maturation", retire_ins_l82i=True, hold_w6_ccl22=True,
            partial_fa_mode="noinv_capped",
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True, compute_strassen=True,
        ),
        "Option_B_UltraClean_Demote_InvVax_Native_d93": eval_megawave_state(
            "Option_B_UltraClean_Demote_InvVax_Native_d93",
            c3_level="partial", w7_c_on=True, mw_c3_mode="option_non_a_maturation", retire_ins_l82i=True, mw_c4_on=True,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True, compute_strassen=True,
        ),
        "Option_B_UltraClean_Demote_InvVax_NOINV_Raw_Native_d93": eval_megawave_state(
            "Option_B_UltraClean_Demote_InvVax_NOINV_Raw_Native_d93",
            c3_level="partial", w7_c_on=True, mw_c3_mode="option_non_a_maturation", retire_ins_l82i=True, mw_c4_on=True,
            partial_fa_mode="noinv_raw",
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True, compute_strassen=True,
        ),
        "Option_B_UltraClean_Demote_InvVax_Sens_dc2u0036": eval_megawave_state(
            "Option_B_UltraClean_Demote_InvVax_Sens_dc2u0036",
            c3_level="partial", w7_c_on=True, mw_c3_mode="option_non_a_maturation", retire_ins_l82i=True, mw_c4_on=True,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=False, compute_strassen=True,
        ),
        "Arch1_2xCCL22_Harsh_Phi_0p50_Native_d93": eval_megawave_state(
            "Arch1_2xCCL22_Harsh_Phi_0p50_Native_d93",
            w7_c_on=True, mw_c3_mode="arch1_h1_88_locked", retire_ins_l82i=True, mw_c4_on=True,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
            phi_c=0.50, phi_inc_override=0.50, compute_strassen=True,
        ),
        "Option_A_Harsh_Phi_0p50_Native_d93": eval_megawave_state(
            "Option_A_Harsh_Phi_0p50_Native_d93",
            w7_c_on=True, mw_c3_mode="option_non_a_maturation", retire_ins_l82i=True, hold_w6_ccl22=True,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
            phi_c=0.50, phi_inc_override=0.50, compute_strassen=True,
        ),
        "Option_B_Harsh_Phi_0p50_Native_d93": eval_megawave_state(
            "Option_B_Harsh_Phi_0p50_Native_d93",
            w7_c_on=True, mw_c3_mode="option_non_a_maturation", retire_ins_l82i=True, mw_c4_on=True,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
            phi_c=0.50, phi_inc_override=0.50, compute_strassen=True,
        ),
        "True_Fixed_Ceiling_Option_A_All4Caps_LE_W6": eval_megawave_state(
            "True_Fixed_Ceiling_Option_A_All4Caps_LE_W6",
            w7_c_on=True, mw_c3_mode="option_non_a_maturation", retire_ins_l82i=True, hold_w6_ccl22=True,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, fixed_ceiling_mode=True, compute_strassen=True,
        ),
        "True_Fixed_Ceiling_Option_B_All4Caps_LE_W6": eval_megawave_state(
            "True_Fixed_Ceiling_Option_B_All4Caps_LE_W6",
            w7_c_on=True, mw_c3_mode="option_non_a_maturation", retire_ins_l82i=True, mw_c4_on=True,
            mw_c5_zwit_on=True, mw_c5_dimbir_on=True, fixed_ceiling_mode=True, compute_strassen=True,
        ),
    }

    # Fail-closed apples-to-apples True Fixed-Ceiling diagnostics (BOTH route-level AND arm-level H4 caps!)
    w6_route_caps = chk_w6["hurdle_caps_route_level_exact_pct"]  # [89.8389, 94.4092, 94.2000, 93.8193]
    w6_arm_any = chk_w6["hurdle_any_success_exact_pct"]          # [89.8389, 94.4092, 93.4818, 93.4045]
    true_fc_diagnostics: dict[str, Any] = {
        "wave6_apples_to_apples_reference": {
            "route_level_caps_pct": [round(x, 4) for x in w6_route_caps],
            "arm_level_any_success_pct": [round(x, 4) for x in w6_arm_any],
            "c4_eff_route_level_pct": round(w6_route_caps[3], 4),
            "c4_eff_arm_level_any_success_pct": round(w6_arm_any[3], 4),
            "definition_note": (
                "Wave-6 uncoated H4 route-level cap = c4_univ * (1 - sh4[0]) = 93.8193%, whereas arm-level "
                "any-success = 1 - d4[0] = 93.4045%. When coated overlay is active (Wave-7 / MW-C5a), "
                "eval_exact_n_arm reports c4_eff = 1 - d4[0] (arm-level). Both apples-to-apples comparisons "
                "(route-level 93.8193% vs 93.8193% and arm-level 93.4045% vs 93.4045%) are verified below."
            ),
        },
        "scenarios": {},
    }
    for fc_key in ("True_Fixed_Ceiling_Option_A_All4Caps_LE_W6", "True_Fixed_Ceiling_Option_B_All4Caps_LE_W6"):
        fc_row = stress_rows[fc_key]
        fc_route_caps = fc_row["hurdle_caps_route_level_exact_pct"]
        fc_arm_any = fc_row["hurdle_any_success_exact_pct"]
        for h in range(4):
            require(
                fc_route_caps[h] <= w6_route_caps[h] + 1e-10,
                f"True Fixed-Ceiling route-level breach on {fc_key} H{h+1}: {fc_route_caps[h]} > W6 {w6_route_caps[h]}",
            )
        # Apples-to-apples H1, H2, and H4 arm-level any-success MUST be strictly <= Wave-6 (H4 exact 0.0000 pp lift!)
        for h in (0, 1, 3):
            require(
                fc_arm_any[h] <= w6_arm_any[h] + 1e-10,
                f"True Fixed-Ceiling arm-level breach on {fc_key} H{h+1}: {fc_arm_any[h]} > W6 {w6_arm_any[h]}",
            )
        require(
            abs(fc_route_caps[3] - w6_route_caps[3]) <= 1e-10 and abs(fc_arm_any[3] - w6_arm_any[3]) <= 1e-10,
            f"True Fixed-Ceiling H4 cap did not match Wave-6 exactly in {fc_key}",
        )
        true_fc_diagnostics["scenarios"][fc_key] = {
            "modular_pct": fc_row["modular_pct"],
            "delta_vs_w6_pp": round(fc_row["modular_exact"] - w6_6["modular_exact"], 4),
            "route_level_caps_pct": [round(x, 4) for x in fc_route_caps],
            "route_level_delta_vs_w6_pp": [round(fc_route_caps[h] - w6_route_caps[h], 4) for h in range(4)],
            "arm_level_any_success_pct": [round(x, 4) for x in fc_arm_any],
            "arm_level_h4_delta_vs_w6_pp": round(fc_arm_any[3] - w6_arm_any[3], 4),
            "ceiling_route_level_pct": round(fc_row["ceiling_route_level_exact"], 4),
            "ceiling_arm_h4_pct": round(fc_row["ceiling_arm_h4_exact"], 4),
        }

    unified_out = {k: summarize_row(v, w6_6, w7_6) for k, v in unified_rows.items()}
    ccl22_sens_out = {k: summarize_row(v, w6_6, w7_6) for k, v in ccl22_channel_a_sens_rows.items()}
    joint_sweep_out = {k: summarize_row(v, w6_6, w7_6) for k, v in joint_w7_mw_sweep_rows.items()}
    stress_out = {k: summarize_row(v, w6_6, w7_6) for k, v in stress_rows.items()}

    # Explicit native vs dc2u_d=0.0036 booking delta table
    native_vs_dc2u_table: dict[str, Any] = {}
    for base_lbl, _, _, _ in waterfall_specs:
        r_nat = unified_rows[f"{base_lbl}_Native_d93_CENTRAL"]
        r_d2u = unified_rows[f"{base_lbl}_Sens_dc2u0036_CENTRAL"]
        native_vs_dc2u_table[base_lbl] = {
            "native_d93_modular_pct": r_nat["modular_pct"],
            "sens_dc2u0036_modular_pct": r_d2u["modular_pct"],
            "booking_delta_native_minus_dc2u0036_pp": round(r_nat["modular_exact"] - r_d2u["modular_exact"], 4),
            "pure_mw_band_native_d93_pct": [
                unified_rows[f"{base_lbl}_Native_d93_LOW"]["modular_pct"],
                unified_rows[f"{base_lbl}_Native_d93_HIGH"]["modular_pct"],
            ],
            "joint_w7_plus_mw_band_native_d93_pct": [
                joint_w7_mw_sweep_rows[f"Joint_W7_Plus_MW_{base_lbl}_Native_d93_LOW"]["modular_pct"],
                joint_w7_mw_sweep_rows[f"Joint_W7_Plus_MW_{base_lbl}_Native_d93_HIGH"]["modular_pct"],
            ],
        }

    for base_lbl, _, _, _ in waterfall_specs:
        d_nat = unified_out[f"{base_lbl}_Native_d93_CENTRAL"]
        d_d2u = unified_out[f"{base_lbl}_Sens_dc2u0036_CENTRAL"]
        band = native_vs_dc2u_table[base_lbl]["pure_mw_band_native_d93_pct"]
        lp = d_nat.get("sharp_h23_lp_pct")
        lp_str = f" | H23_LP={lp}" if lp else ""
        print(
            f"  {base_lbl:34s} | Native={d_nat['modular_pct']:7.4f}% (vs W7 {d_nat['delta_vs_w7_pp']:+7.4f} pp) "
            f"[{band[0]:.2f}-{band[1]:.2f}%] | dc2u={d_d2u['modular_pct']:7.4f}% ({d_nat['modular_exact']-d_d2u['modular_exact']:+.4f}){lp_str}"
        )

    print("\n--- SECTION 3b: CHANNEL-a SENSITIVITIES & AUDIT STRESS SUITE (NATIVE d_h2=0.93) ---")
    for lbl in (
        "Option_A_CapOnly_Om50_Native_d93",
        "Option_A_CapPlusArm_Om75_Native_d93",
        "Option_A_CapOnly_Om75_Native_d93",
        "Option_B_2xCCL22_Om75_Native_d93",
    ):
        d = ccl22_sens_out[lbl]
        print(f"  {lbl:50s} | Mod={d['modular_pct']:7.4f}% (vs W7 {d['delta_vs_w7_pp']:+7.4f} pp) | Lock={d['locked_pct']:7.4f}%")
    for lbl in (
        "Option_A_Strict_GATE42_AllowC_False_Native_d93",
        "Option_B_Strict_GATE42_AllowC_False_Native_d93",
        "Option_A_UltraClean_Demote_InvVax_Native_d93",
        "Option_A_UltraClean_Demote_InvVax_NOINV_Raw_Native_d93",
        "Option_A_UltraClean_Demote_InvVax_NOINV_Capped_Native_d93",
        "Option_B_UltraClean_Demote_InvVax_Native_d93",
        "Option_B_UltraClean_Demote_InvVax_NOINV_Raw_Native_d93",
        "Option_B_Harsh_Phi_0p50_Native_d93",
        "True_Fixed_Ceiling_Option_A_All4Caps_LE_W6",
        "True_Fixed_Ceiling_Option_B_All4Caps_LE_W6",
    ):
        d = stress_out[lbl]
        print(
            f"  {lbl:56s} | Mod={d['modular_pct']:7.4f}% (vs W7 {d['delta_vs_w7_pp']:+7.4f} pp) "
            f"| RouteCaps={d['hurdle_caps_route_level_pct']} | ArmH4={d['c4_eff_arm_level_any_success_pct']:.4f}%"
        )

    # Verify operative waterfall defaults strictly match explicit allow_c_on_passive_zwit_overlay=False
    for wf_k, st_k in (
        ("Strict_Gate28A_CCL22_Held_Native_d93_CENTRAL", "Strict_Gate28A_CCL22_Held_Strict_GATE42_AllowC_False"),
        ("Arch1_H1_88_Locked_CCL22_Held_Native_d93_CENTRAL", "Arch1_CCL22_Held_Strict_GATE42_AllowC_False"),
        ("Option_B_Plus_2x_CCL22_Native_d93_CENTRAL", "Option_B_Strict_GATE42_AllowC_False_Native_d93"),
    ):
        require(
            abs(unified_rows[wf_k]["modular_exact"] - stress_rows[st_k]["modular_exact"]) <= 1e-12,
            f"Operative waterfall {wf_k} drifted from strict GATE-42 AllowC=False {st_k}",
        )

    # ------------------------------------------------------------------
    # 4. Exact Hurdle Failure Decomposition (Apples-to-Apples Route-Level Primary + Wave-7 Arm-H4),
    #    Single-Hurdle Tests on ONE Fixed 88% H1 Background (Incl. Regulated Gate 28-A 88% -> 90%),
    #    & Explicitly Labeled Joint Hypothetical Multi-Assumption Sensitivities
    # ------------------------------------------------------------------
    print("\n--- SECTION 4: HURDLE FAILURE DECOMPOSITION, FIXED-88% SINGLE-HURDLE TESTS & JOINT HYPOTHETICAL SENSITIVITIES ---")
    ceiling_analysis: dict[str, Any] = {}
    for tag, row in [
        ("Strict_Gate28A_CCL22_Held_Native_CENTRAL", unified_rows["Strict_Gate28A_CCL22_Held_Native_d93_CENTRAL"]),
        ("Arch1_CCL22_Held_Native_CENTRAL", unified_rows["Arch1_H1_88_Locked_CCL22_Held_Native_d93_CENTRAL"]),
        ("Strict_Gate28A_2xCCL22_Native_CENTRAL", unified_rows["Strict_Gate28A_Plus_2x_CCL22_Native_d93_CENTRAL"]),
        ("Arch1_2xCCL22_Native_CENTRAL", unified_rows["Arch1_H1_88_Locked_Plus_2x_CCL22_Native_d93_CENTRAL"]),
        ("Option_A_Native_CENTRAL", unified_rows["Option_A_CCL22_Held_Native_d93_CENTRAL"]),
        ("Option_B_2xCCL22_Native_CENTRAL", unified_rows["Option_B_Plus_2x_CCL22_Native_d93_CENTRAL"]),
    ]:
        caps_route = row["hurdle_caps_route_level_exact_pct"]
        logs_route = [-math.log(c / 100.0) for c in caps_route]
        tot_route = _receipt_sum(logs_route)
        caps_w7_arm = row["hurdle_caps_exact_pct"]
        logs_w7_arm = [-math.log(c / 100.0) for c in caps_w7_arm]
        tot_w7_arm = _receipt_sum(logs_w7_arm)
        ceiling_analysis[tag] = {
            "modular_pct": row["modular_pct"],
            "ceiling_route_level_pct": round(row["ceiling_route_level_exact"], 4),
            "ceiling_w7_arm_h4_pct": row["ceiling_pct"],
            "arm_route_gap_route_level_pp": round(row["ceiling_route_level_exact"] - row["modular_exact"], 4),
            "arm_route_gap_w7_arm_h4_pp": round(row["ceiling_exact"] - row["modular_exact"], 4),
            "hurdle_caps_route_level_pct": [round(x, 4) for x in caps_route],
            "hurdle_failure_route_level_pct": [round(100.0 - c, 4) for c in caps_route],
            "hurdle_log_share_route_level_pct": [round(100.0 * lg / tot_route, 2) for lg in logs_route],
            "hurdle_caps_w7_arm_h4_pct": row["hurdle_caps_pct"],
            "hurdle_failure_w7_arm_h4_pct": [round(100.0 - c, 4) for c in caps_w7_arm],
            "hurdle_log_share_w7_arm_h4_pct": [round(100.0 * lg / tot_w7_arm, 2) for lg in logs_w7_arm],
            "note": (
                "Primary hurdle_log_share_route_level_pct uses apples-to-apples route-level H4 cap "
                "(95.0693% vs Wave-7 arm-level 1-d4[0] = 94.6545%), preventing spurious H3 vs H4 rank inversion."
            ),
        }

    # Fixed operative Booking A 88% background:
    # Strict Gate 28-A (c1_bxy=0.880, d_h1=0.820, z_h1=0.840, c1_univ=0.925), CCL22 held in reserve,
    # INS-L82I retired, passive linear zwit brush (MW-C5a), native Design D H2=0.93 (MW-C5b),
    # strict live GATE-42 (allow_c_on_passive_zwit_overlay=False), Design A strictly frozen.
    fixed_88_bg_row = unified_rows["Strict_Gate28A_CCL22_Held_Native_d93_CENTRAL"]

    single_hurdle_specs: list[tuple[str, dict[str, Any], dict[str, Any]]] = [
        (
            "SingleHurdle_Fixed88Bg_Live_Gate28A_Regulated_NonA_90_Only",
            dict(
                w7_c_on=True, retire_ins_l82i=True, hold_w6_ccl22=True, mw_c4_on=False,
                mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
                allow_c_on_passive_zwit_overlay=False,
                mw_c3_override={"c1_bxy": 0.900, "d_h1": 0.820, "z_h1": 0.840, "c1_univ": 0.925},
                compute_strassen=True,
            ),
            {
                "governance_classification": "LIVE_REGULATED_GATE_28A_CLINICAL_ANCHOR_PROMOTION_ONLY",
                "owning_gates": ["GATE-28-A (docs/GATE-28-ABX-CD64T-IL1RN-AND-H1-PROTOCOL.md:34,48-66)"],
                "fixed_background": "Strict_Gate28A_CCL22_Held_Native_d93_CENTRAL (H1_allo=0.88, CCL22_held, strict GATE-42 AllowC=False)",
                "changed_assumptions_vs_operative_booking_a": {
                    "c1_bxy": "0.880 -> 0.900 (sole parameter changed; Design A remains frozen at 0.880 under Mega-Wave Design-A firewall)",
                    "d_h1": "0.820 (UNCHANGED)",
                    "z_h1": "0.840 (UNCHANGED)",
                    "c1_univ": "0.925 (UNCHANGED)",
                    "ccl22_status": "HELD_IN_RESERVE (UNCHANGED)",
                    "h2_h3_h4_overrides": "NONE (UNCHANGED)",
                    "allow_c_on_passive_zwit_overlay": False,
                },
            },
        ),
        (
            "SingleHurdle_Fixed88Bg_H2_Alone_c2univ_975",
            dict(
                w7_c_on=True, mw_c3_mode="strict_gate28a", retire_ins_l82i=True, hold_w6_ccl22=True, mw_c4_on=False,
                mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
                allow_c_on_passive_zwit_overlay=False,
                h2_override={"b_h2": 0.84, "x_h2": 0.87, "y_h2": 0.89, "z_h2": 0.87, "c2_bx_y": 0.91, "c2_univ_unc": 0.975},
                compute_strassen=True,
            ),
            {
                "governance_classification": "SINGLE_HURDLE_HYPOTHETICAL_SENSITIVITY_ON_FIXED_88PCT_H1_BACKGROUND",
                "owning_gates": ["Unassigned hypothetical H2 sensitivity (NOT authorized by Gate 28-A)"],
                "fixed_background": "Strict_Gate28A_CCL22_Held_Native_d93_CENTRAL (H1_allo=0.88, CCL22_held, strict GATE-42 AllowC=False)",
                "changed_assumptions_vs_operative_booking_a": {
                    "h1_all_params": "UNCHANGED (c1_bxy=0.880, d_h1=0.820, z_h1=0.840, c1_univ=0.925)",
                    "h2_override": {"b_h2": 0.84, "x_h2": 0.87, "y_h2": 0.89, "z_h2": 0.87, "c2_bx_y": 0.91, "c2_univ_unc": 0.975},
                    "ccl22_status": "HELD_IN_RESERVE (UNCHANGED)",
                    "h3_h4_overrides": "NONE (UNCHANGED)",
                    "allow_c_on_passive_zwit_overlay": False,
                },
            },
        ),
        (
            "SingleHurdle_Fixed88Bg_H3_Alone_c3_965",
            dict(
                w7_c_on=True, mw_c3_mode="strict_gate28a", retire_ins_l82i=True, hold_w6_ccl22=True, mw_c4_on=False,
                mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
                allow_c_on_passive_zwit_overlay=False,
                h3_override={"b_h3": 0.775, "x_h3": 0.845, "y_h3": 0.895, "d_h3": 0.825, "z_h3": 0.865, "c3_base": 0.965},
                compute_strassen=True,
            ),
            {
                "governance_classification": "SINGLE_HURDLE_HYPOTHETICAL_SENSITIVITY_ON_FIXED_88PCT_H1_BACKGROUND",
                "owning_gates": ["Unassigned hypothetical H3 sensitivity (NOT authorized by Gate 28-A)"],
                "fixed_background": "Strict_Gate28A_CCL22_Held_Native_d93_CENTRAL (H1_allo=0.88, CCL22_held, strict GATE-42 AllowC=False)",
                "changed_assumptions_vs_operative_booking_a": {
                    "h1_all_params": "UNCHANGED (c1_bxy=0.880, d_h1=0.820, z_h1=0.840, c1_univ=0.925)",
                    "h3_override": {"b_h3": 0.775, "x_h3": 0.845, "y_h3": 0.895, "d_h3": 0.825, "z_h3": 0.865, "c3_base": 0.965},
                    "h2_h4_overrides": "NONE (UNCHANGED)",
                    "allow_c_on_passive_zwit_overlay": False,
                },
            },
        ),
        (
            "SingleHurdle_Fixed88Bg_H4_R4_Omentum_Alone_c4r4_91_c4u_965",
            dict(
                w7_c_on=True, mw_c3_mode="strict_gate28a", retire_ins_l82i=True, hold_w6_ccl22=True, mw_c4_on=False,
                mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
                allow_c_on_passive_zwit_overlay=False,
                h4_override={"d_h4": 0.85, "z_h4": 0.85, "c4_r4": 0.91, "c4_univ_unc": 0.965},
                compute_strassen=True,
            ),
            {
                "governance_classification": "SINGLE_HURDLE_HYPOTHETICAL_SENSITIVITY_ON_FIXED_88PCT_H1_BACKGROUND",
                "owning_gates": ["Route-4 omentum owning gates (GATE-35/GATE-36-CUFF/future R4 clinical gates; NOT Gate 28-A)"],
                "fixed_background": "Strict_Gate28A_CCL22_Held_Native_d93_CENTRAL (H1_allo=0.88, CCL22_held, strict GATE-42 AllowC=False)",
                "changed_assumptions_vs_operative_booking_a": {
                    "h1_all_params": "UNCHANGED (c1_bxy=0.880, d_h1=0.820, z_h1=0.840, c1_univ=0.925)",
                    "h4_override": {"d_h4": 0.85, "z_h4": 0.85, "c4_r4": 0.91, "c4_univ_unc": 0.965},
                    "ccl22_status": "HELD_IN_RESERVE (UNCHANGED)",
                    "h2_h3_overrides": "NONE (UNCHANGED)",
                    "allow_c_on_passive_zwit_overlay": False,
                },
            },
        ),
    ]

    joint_hypothetical_specs: list[tuple[str, dict[str, Any], dict[str, Any]]] = [
        (
            "Joint_Hypothetical_Sensitivity_H1_94_970_CCL22_Held_StrictG42",
            dict(
                w7_c_on=True, retire_ins_l82i=True, hold_w6_ccl22=True, mw_c4_on=False,
                mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
                allow_c_on_passive_zwit_overlay=False,
                mw_c3_override={"c1_bxy": 0.940, "d_h1": 0.880, "z_h1": 0.900, "c1_univ": 0.970},
                compute_strassen=True,
            ),
            {
                "governance_classification": "JOINT_HYPOTHETICAL_MULTI_ASSUMPTION_MODEL_SENSITIVITY_NOT_GATE_28A_UNLOCK",
                "owning_gates": ["Hypothetical post-Gate-28A multi-hurdle/universal-dependence sensitivity; NOT authorized by live Gate 28-A (which caps at 90% clinical anchor)"],
                "changed_assumptions_vs_operative_booking_a": {
                    "c1_bxy": "0.880 -> 0.940 (exceeds live Gate 28-A 0.900 cap)",
                    "d_h1": "0.820 -> 0.880",
                    "z_h1": "0.840 -> 0.900",
                    "c1_univ": "0.925 -> 0.970 (altered universal dependence)",
                    "ccl22_status": "HELD_IN_RESERVE (Booking A aligned)",
                    "h4_override": "NONE",
                    "allow_c_on_passive_zwit_overlay": False,
                },
            },
        ),
        (
            "Joint_Hypothetical_Sensitivity_H1_94_970_Plus_R4_Omentum_CCL22_Held_StrictG42",
            dict(
                w7_c_on=True, retire_ins_l82i=True, hold_w6_ccl22=True, mw_c4_on=False,
                mw_c5_zwit_on=True, mw_c5_dimbir_on=True, mw_c5_native_d_in_build_h2=True,
                allow_c_on_passive_zwit_overlay=False,
                mw_c3_override={"c1_bxy": 0.940, "d_h1": 0.880, "z_h1": 0.900, "c1_univ": 0.970},
                h4_override={"d_h4": 0.85, "z_h4": 0.85, "c4_r4": 0.91, "c4_univ_unc": 0.965},
                compute_strassen=True,
            ),
            {
                "governance_classification": "JOINT_HYPOTHETICAL_MULTI_ASSUMPTION_MODEL_SENSITIVITY_NOT_GATE_28A_UNLOCK",
                "owning_gates": ["Hypothetical multi-gate sensitivity spanning beyond live Gate 28-A + separate Route-4 omentum gates"],
                "changed_assumptions_vs_operative_booking_a": {
                    "c1_bxy": "0.880 -> 0.940 (exceeds live Gate 28-A 0.900 cap)",
                    "d_h1": "0.820 -> 0.880",
                    "z_h1": "0.840 -> 0.900",
                    "c1_univ": "0.925 -> 0.970 (altered universal dependence)",
                    "ccl22_status": "HELD_IN_RESERVE (Booking A aligned)",
                    "h4_override": {"d_h4": 0.85, "z_h4": 0.85, "c4_r4": 0.91, "c4_univ_unc": 0.965},
                    "allow_c_on_passive_zwit_overlay": False,
                },
            },
        ),
        (
            "Joint_Hypothetical_Sensitivity_H1_93_965_Plus_2xCCL22_StrictG42",
            dict(
                w7_c_on=True, retire_ins_l82i=True, mw_c4_on=True, mw_c5_zwit_on=True, mw_c5_dimbir_on=True,
                mw_c5_native_d_in_build_h2=True, allow_c_on_passive_zwit_overlay=False,
                mw_c3_override={"c1_bxy": 0.930, "d_h1": 0.860, "z_h1": 0.890, "c1_univ": 0.965},
                compute_strassen=True,
            ),
            {
                "governance_classification": "JOINT_HYPOTHETICAL_MULTI_ASSUMPTION_MODEL_SENSITIVITY_NOT_GATE_28A_UNLOCK",
                "owning_gates": ["Hypothetical multi-assumption sensitivity (NOT Gate 28-A; activates held 2x CCL22 module)"],
                "changed_assumptions_vs_operative_booking_a": {
                    "c1_bxy": "0.880 -> 0.930 (exceeds live Gate 28-A 0.900 cap)",
                    "d_h1": "0.820 -> 0.860",
                    "z_h1": "0.840 -> 0.890",
                    "c1_univ": "0.925 -> 0.965 (altered universal dependence)",
                    "ccl22_status": "2x_UPGRADED_CCL22_ACTIVATED (NOT active in Booking A; held in Stage-0 reserve)",
                    "h4_override": "NONE",
                    "allow_c_on_passive_zwit_overlay": False,
                },
            },
        ),
        (
            "Joint_Hypothetical_Sensitivity_H1_94_970_Plus_2xCCL22_StrictG42",
            dict(
                w7_c_on=True, retire_ins_l82i=True, mw_c4_on=True, mw_c5_zwit_on=True, mw_c5_dimbir_on=True,
                mw_c5_native_d_in_build_h2=True, allow_c_on_passive_zwit_overlay=False,
                mw_c3_override={"c1_bxy": 0.940, "d_h1": 0.880, "z_h1": 0.900, "c1_univ": 0.970},
                compute_strassen=True,
            ),
            {
                "governance_classification": "JOINT_HYPOTHETICAL_MULTI_ASSUMPTION_MODEL_SENSITIVITY_NOT_GATE_28A_UNLOCK",
                "owning_gates": ["Hypothetical multi-assumption sensitivity (NOT Gate 28-A; activates held 2x CCL22 module)"],
                "changed_assumptions_vs_operative_booking_a": {
                    "c1_bxy": "0.880 -> 0.940 (exceeds live Gate 28-A 0.900 cap)",
                    "d_h1": "0.820 -> 0.880",
                    "z_h1": "0.840 -> 0.900",
                    "c1_univ": "0.925 -> 0.970 (altered universal dependence)",
                    "ccl22_status": "2x_UPGRADED_CCL22_ACTIVATED (NOT active in Booking A; held in Stage-0 reserve)",
                    "h4_override": "NONE",
                    "allow_c_on_passive_zwit_overlay": False,
                },
            },
        ),
        (
            "Joint_Hypothetical_Sensitivity_H1_95_975_Plus_2xCCL22_StrictG42",
            dict(
                w7_c_on=True, retire_ins_l82i=True, mw_c4_on=True, mw_c5_zwit_on=True, mw_c5_dimbir_on=True,
                mw_c5_native_d_in_build_h2=True, allow_c_on_passive_zwit_overlay=False,
                mw_c3_override={"c1_bxy": 0.950, "d_h1": 0.900, "z_h1": 0.910, "c1_univ": 0.975},
                compute_strassen=True,
            ),
            {
                "governance_classification": "JOINT_HYPOTHETICAL_MULTI_ASSUMPTION_MODEL_SENSITIVITY_NOT_GATE_28A_UNLOCK",
                "owning_gates": ["Hypothetical multi-assumption sensitivity (NOT Gate 28-A; activates held 2x CCL22 module)"],
                "changed_assumptions_vs_operative_booking_a": {
                    "c1_bxy": "0.880 -> 0.950 (exceeds live Gate 28-A 0.900 cap)",
                    "d_h1": "0.820 -> 0.900",
                    "z_h1": "0.840 -> 0.910",
                    "c1_univ": "0.925 -> 0.975 (altered universal dependence)",
                    "ccl22_status": "2x_UPGRADED_CCL22_ACTIVATED (NOT active in Booking A; held in Stage-0 reserve)",
                    "h4_override": "NONE",
                    "allow_c_on_passive_zwit_overlay": False,
                },
            },
        ),
        (
            "Joint_Hypothetical_Sensitivity_H1_94_970_Plus_R4_Omentum_Plus_2xCCL22_StrictG42",
            dict(
                w7_c_on=True, retire_ins_l82i=True, mw_c4_on=True, mw_c5_zwit_on=True, mw_c5_dimbir_on=True,
                mw_c5_native_d_in_build_h2=True, allow_c_on_passive_zwit_overlay=False,
                mw_c3_override={"c1_bxy": 0.940, "d_h1": 0.880, "z_h1": 0.900, "c1_univ": 0.970},
                h4_override={"d_h4": 0.85, "z_h4": 0.85, "c4_r4": 0.91, "c4_univ_unc": 0.965},
                compute_strassen=True,
            ),
            {
                "governance_classification": "JOINT_HYPOTHETICAL_MULTI_ASSUMPTION_MODEL_SENSITIVITY_NOT_GATE_28A_UNLOCK",
                "owning_gates": ["Hypothetical multi-assumption sensitivity spanning beyond live Gate 28-A + Route-4 omentum + held 2x CCL22"],
                "changed_assumptions_vs_operative_booking_a": {
                    "c1_bxy": "0.880 -> 0.940 (exceeds live Gate 28-A 0.900 cap)",
                    "d_h1": "0.820 -> 0.880",
                    "z_h1": "0.840 -> 0.900",
                    "c1_univ": "0.925 -> 0.970 (altered universal dependence)",
                    "ccl22_status": "2x_UPGRADED_CCL22_ACTIVATED (NOT active in Booking A; held in Stage-0 reserve)",
                    "h4_override": {"d_h4": 0.85, "z_h4": 0.85, "c4_r4": 0.91, "c4_univ_unc": 0.965},
                    "allow_c_on_passive_zwit_overlay": False,
                },
            },
        ),
    ]

    single_hurdle_out: dict[str, Any] = {}
    for k, kw, meta in single_hurdle_specs:
        row = eval_megawave_state(k, **kw)
        s = summarize_row(row, w6_6, w7_6)
        s["delta_vs_fixed_88pct_bg_pp"] = round(row["modular_exact"] - fixed_88_bg_row["modular_exact"], 4)
        s.update(meta)
        single_hurdle_out[k] = s
        print(f"  [SINGLE-HURDLE FIXED 88% BG] {k:58s} | Mod={s['modular_pct']:7.4f}% (vs bg {s['delta_vs_fixed_88pct_bg_pp']:+7.4f} pp) | Ceil={s['ceiling_pct']:7.4f}%")

    joint_hypothetical_out: dict[str, Any] = {}
    for k, kw, meta in joint_hypothetical_specs:
        row = eval_megawave_state(k, **kw)
        s = summarize_row(row, w6_6, w7_6)
        s["delta_vs_fixed_88pct_bg_pp"] = round(row["modular_exact"] - fixed_88_bg_row["modular_exact"], 4)
        s.update(meta)
        joint_hypothetical_out[k] = s
        print(f"  [JOINT HYPOTHETICAL SENS]    {k:58s} | Mod={s['modular_pct']:7.4f}% (vs bg {s['delta_vs_fixed_88pct_bg_pp']:+7.4f} pp) | Ceil={s['ceiling_pct']:7.4f}%")

    # ------------------------------------------------------------------
    # 5. Exact 768-State Clean Zero-Drug, 1,536-State Policy-Aligned GATE-41 Fallback,
    #    & Explicitly Labeled 3,072-State Retired-GATE-40 Counterfactual EVs
    # ------------------------------------------------------------------
    print("\n--- SECTION 5: EXACT 768-ST CLEAN, 1,536-ST GATE-41 FALLBACK, & 3,072-ST RETIRED-GATE-40 COUNTERFACTUAL EVs ---")
    shared_ev_memo: dict[tuple[Any, ...], tuple[float, float]] = {}
    ev_configs: list[tuple[str, str, bool, str, bool, dict[str, Any]]] = [
        ("Option_B_Native_Independent",                                          "option_non_a_maturation", True,  "independent",                      True,  {}),
        ("Option_B_Native_Cuff_Conditional_Partial_Or_Full",                     "option_non_a_maturation", True,  "cuff_partial_or_full",             True,  {}),
        ("Option_B_Native_Cuff_Conditional_Full_Only",                           "option_non_a_maturation", True,  "cuff_full_only",                   True,  {}),
        ("Option_B_Native_Cuff_And_R4_Conditional",                              "option_non_a_maturation", True,  "cuff_partial_or_full_plus_r4_s5b", True,  {}),
        ("Option_B_dc2u0036_Cuff_Conditional_Partial_Or_Full",                   "option_non_a_maturation", True,  "cuff_partial_or_full",             False, {}),
        ("Option_B_Native_Cuff_PF_NOINV_Raw_Partial",                            "option_non_a_maturation", True,  "cuff_partial_or_full",             True,  {"partial_fa_mode": "noinv_raw"}),
        ("Option_B_Native_Cuff_PF_s4Fail_KeepW6_CCL22",                          "option_non_a_maturation", True,  "cuff_partial_or_full",             True,  {"s4_fail_fallback": "keep_w6_0p9_ccl22"}),
        ("Option_B_Native_Cuff_PF_Strict_GATE42_AllowC_False",                   "option_non_a_maturation", True,  "cuff_partial_or_full",             True,  {"allow_c_on_passive_zwit_overlay": False}),
        ("Option_A_CCL22_Held_Native_Independent",                               "option_non_a_maturation", False, "independent",                      True,  {}),
        ("Option_A_CCL22_Held_Native_Cuff_Conditional_Partial_Or_Full",          "option_non_a_maturation", False, "cuff_partial_or_full",             True,  {}),
        ("Option_A_CCL22_Held_Native_Cuff_PF_NOINV_Raw_Partial",                 "option_non_a_maturation", False, "cuff_partial_or_full",             True,  {"partial_fa_mode": "noinv_raw"}),
        ("Arch1_Plus_2x_CCL22_Native_Independent",                               "arch1_h1_88_locked",      True,  "independent",                      True,  {}),
        ("Arch1_Plus_2x_CCL22_Native_Cuff_Conditional_Partial_Or_Full",          "arch1_h1_88_locked",      True,  "cuff_partial_or_full",             True,  {}),
        ("Arch1_CCL22_Held_Native_Cuff_Conditional_Partial_Or_Full",             "arch1_h1_88_locked",      False, "cuff_partial_or_full",             True,  {}),
        ("Strict_Gate28A_Plus_2x_CCL22_Native_Cuff_Conditional_Partial_Or_Full", "strict_gate28a",          True,  "cuff_partial_or_full",             True,  {}),
        ("Strict_Gate28A_CCL22_Held_Native_Cuff_Conditional_Partial_Or_Full",    "strict_gate28a",          False, "cuff_partial_or_full",             True,  {}),
        # Explicitly labeled NON-OPERATIVE sensitivity diagnostics (allow_c_on_passive_zwit_overlay=True):
        ("NonOperative_Sens_AllowC_True_Strict_Gate28A_CCL22_Held_Cuff_PF",      "strict_gate28a",          False, "cuff_partial_or_full",             True,  {"allow_c_on_passive_zwit_overlay": True}),
        ("NonOperative_Sens_AllowC_True_Arch1_CCL22_Held_Cuff_PF",               "arch1_h1_88_locked",      False, "cuff_partial_or_full",             True,  {"allow_c_on_passive_zwit_overlay": True}),
        ("NonOperative_Sens_AllowC_True_Option_B_Native_Cuff_PF",                "option_non_a_maturation", True,  "cuff_partial_or_full",             True,  {"allow_c_on_passive_zwit_overlay": True}),
    ]
    evs_block: dict[str, Any] = {}
    for ev_name, c3m, inc4, cmode, nat_d, extra_kw in ev_configs:
        evs_block[ev_name] = compute_exact_768_1536_3072_evs(
            mw_c3_mode=c3m, include_mw_c4=inc4, cuff_conditional_mode=cmode,
            native_d_h2=nat_d, w7_ev_ref=w7_ev_ref, shared_memo=shared_ev_memo,
            **extra_kw,
        )

    # Structural monotonicity invariants across EVs (all regimes x all profiles x all 3 state spaces)
    ev_flds = (
        "clean_zero_drug_768state_modular_exact",
        "policy_aligned_gate41_fallback_1536state_modular_exact",
        "retired_gate40_counterfactual_3072state_modular_exact",
    )
    for reg_name in MEGAWAVE_PRIOR_REGIMES:
        for prof in ("Conservative", "Central", "Upper"):
            b_ind = evs_block["Option_B_Native_Independent"]["prior_regimes"][reg_name][prof]
            b_pf = evs_block["Option_B_Native_Cuff_Conditional_Partial_Or_Full"]["prior_regimes"][reg_name][prof]
            b_full = evs_block["Option_B_Native_Cuff_Conditional_Full_Only"]["prior_regimes"][reg_name][prof]
            b_r4 = evs_block["Option_B_Native_Cuff_And_R4_Conditional"]["prior_regimes"][reg_name][prof]
            b_keep = evs_block["Option_B_Native_Cuff_PF_s4Fail_KeepW6_CCL22"]["prior_regimes"][reg_name][prof]
            b_g42 = evs_block["Option_B_Native_Cuff_PF_Strict_GATE42_AllowC_False"]["prior_regimes"][reg_name][prof]
            b_allowc_true = evs_block["NonOperative_Sens_AllowC_True_Option_B_Native_Cuff_PF"]["prior_regimes"][reg_name][prof]
            a_pf = evs_block["Option_A_CCL22_Held_Native_Cuff_Conditional_Partial_Or_Full"]["prior_regimes"][reg_name][prof]
            a_noinv = evs_block["Option_A_CCL22_Held_Native_Cuff_PF_NOINV_Raw_Partial"]["prior_regimes"][reg_name][prof]
            for fld in ev_flds:
                require(b_ind[fld] >= b_pf[fld] - 1e-10, f"EV monotonicity failed Ind >= PF ({reg_name}/{prof}/{fld})")
                require(b_pf[fld] >= b_full[fld] - 1e-10, f"EV monotonicity failed PF >= Full ({reg_name}/{prof}/{fld})")
                require(b_pf[fld] >= b_r4[fld] - 1e-10, f"EV monotonicity failed PF >= PF+R4 ({reg_name}/{prof}/{fld})")
                require(abs(b_pf[fld] - b_g42[fld]) <= 1e-12, f"Operative PF drifted from StrictG42 ({reg_name}/{prof}/{fld})")
                require(b_allowc_true[fld] >= b_pf[fld] - 1e-10, f"EV monotonicity failed NonOp_AllowC_True >= Operative ({reg_name}/{prof}/{fld})")
                require(b_keep[fld] >= b_pf[fld] - 1e-10, f"EV monotonicity failed s4KeepW6 >= s4OptA ({reg_name}/{prof}/{fld})")
                require(b_pf[fld] >= a_pf[fld] - 1e-10, f"EV monotonicity failed OptB >= OptA ({reg_name}/{prof}/{fld})")
                require(a_pf[fld] >= a_noinv[fld] - 1e-10, f"EV monotonicity failed OptA_FullShift >= OptA_NOINV_Raw ({reg_name}/{prof}/{fld})")

    for reg_name in ("Wave7_Parity_Honest", "Wave7_Parity_Strict_p5b_0p35", "Optimistic_Sensitivity"):
        print(f"  [Prior Regime: {reg_name}, Central priors={list(MEGAWAVE_PRIOR_REGIMES[reg_name]['Central'])}]")
        for ev_name, blk in evs_block.items():
            reg_b = blk["prior_regimes"][reg_name]
            c_p = reg_b["Central"]
            print(
                f"    {ev_name:68s} | 768st={c_p['clean_zero_drug_768state_modular_pct']:7.4f}% ({c_p['clean_zero_drug_768state_delta_vs_w7_192st_pp']:+7.4f}) "
                f"| 1536st_G41={c_p['policy_aligned_gate41_fallback_1536state_modular_pct']:7.4f}% ({c_p['policy_aligned_gate41_fallback_1536state_delta_vs_w7_192st_pp']:+7.4f}) "
                f"| 3072st_cfG40={c_p['retired_gate40_counterfactual_3072state_modular_pct']:7.4f}% ({c_p['retired_gate40_counterfactual_3072state_delta_vs_w7_192st_pp']:+7.4f})"
            )

    # ------------------------------------------------------------------
    # 6. Assemble & Write (or Read-Only --check) Deterministic JSON Receipt
    # ------------------------------------------------------------------
    receipt: dict[str, Any] = {
        "schema_version": "openislet_phase1_megawave_w8_w9_receipt_v1.5.0",
        "openislet_head_commit_audited": "e20ac58",
        "openislet_head_decision_audited": "DEC-150",
        "operative_gate42_uncoated_only_default": True,
        "allow_c_on_passive_zwit_overlay_operative_default": False,
        "epistemic_note": (
            "All staged #odds figures are transparently computational engineering judgements assuming "
            "each staged design passes Stage-0 safety checks before human trials (+0.00 pp live wet-lab credit today). "
            "Design A remains strictly frozen at (0.88, 0.78, 0.57, 0.69) [26.9961% standalone, 0.000000 pp coated spillover]. "
            "Operative scenarios enforce live GATE-42:15 uncoated-only boundary (allow_c_on_passive_zwit_overlay=False); "
            "Channel-a CCL22 accounting is strictly zero-double-count relative to live Wave-6 W6_FA_RELS_FULL and W6_FA_RELS_NOINV. "
            "3,072-state EVs include permanently retired GATE-40 strictly as a counterfactual envelope; policy-aligned Booking A "
            "fallback is the 1,536-state GATE-41-only track. Live Gate 28-A regulates ONLY the 88% -> 90% clinical-anchor decision; "
            "higher H1/universal-dependence/multi-module sweeps are explicitly labeled joint hypothetical model sensitivities."
        ),
        "parameters_registry": {
            "mw_c3_tiers": MW_C3_TIERS,
            "wave6_fa_factors_full_pp": list(W6_FA_FACTORS_FULL_PP),
            "wave6_fa_factors_noinv_pp": list(W6_FA_FACTORS_NOINV_PP),
            "channel_a_exact_dc3_shifts_pp": {
                "retire_ins_l82i_only_omega_0p50": round(dc3_l82i_only_50 * 100.0, 6),
                "retire_ins_l82i_only_omega_0p75": round(dc3_l82i_only_75 * 100.0, 6),
                "true_option_a_hold_ccl22_retire_l82i_omega_0p50": round(dc3_opt_a_50 * 100.0, 6),
                "true_option_a_hold_ccl22_retire_l82i_omega_0p75": round(dc3_opt_a_75 * 100.0, 6),
                "true_option_b_2x_ccl22_retire_l82i_low_omega_0p50": round(dc3_opt_b_low_50 * 100.0, 6),
                "true_option_b_2x_ccl22_retire_l82i_central_omega_0p50": round(dc3_opt_b_50 * 100.0, 6),
                "true_option_b_2x_ccl22_retire_l82i_central_omega_0p75": round(dc3_opt_b_75 * 100.0, 6),
                "true_option_b_2x_ccl22_retire_l82i_high_omega_0p50": round(dc3_opt_b_hi_50 * 100.0, 6),
                "noinv_partial_option_a_raw_omega_0p50": round(dc3_noinv_opt_a_raw_50 * 100.0, 6),
                "noinv_partial_option_a_capped93_omega_0p50": round(dc3_noinv_opt_a_cap_50 * 100.0, 6),
                "noinv_partial_option_a_raw_omega_0p75": round(dc3_noinv_opt_a_raw_75 * 100.0, 6),
                "noinv_partial_option_b_raw_omega_0p50": round(dc3_noinv_opt_b_raw_50 * 100.0, 6),
                "noinv_partial_option_b_raw_omega_0p75": round(dc3_noinv_opt_b_raw_75 * 100.0, 6),
            },
            "mw_c4_upgraded_ccl22_tiers": MW_C4_UPGRADED_CCL22_TIERS,
            "mw_c4_c4_h3_scale_upper_clamp": 1.0,
            "mw_c4_hidden_h2_lift": 0.0,
            "mw_c5_tiers": MW_C5_TIERS,
            "scale_c4_univ_pfd_parity": w7.SCALE_C4_UNIV,
            "scale_c3_base": w7.SCALE_C3_BASE,
            "design_d_h2_hard_ceiling_c2_auto": 0.93,
            "allow_c_on_passive_zwit_overlay_operative_default": False,
            "base_w6_w7_prior_profiles": BASE_W6_W7_PRIOR_PROFILES,
            "megawave_prior_regimes_p3_p4_p5a_p5b": {
                reg: {p: list(v) for p, v in profs.items()}
                for reg, profs in MEGAWAVE_PRIOR_REGIMES.items()
            },
        },
        "live_baseline_parity": {
            "L0_core_3arm": l0,
            "Wave6_5Arm_Central": summarize_row(chk_w6_5, w6_6, w7_6),
            "Wave6_6Arm_Central": summarize_row(chk_w6, w6_6, w7_6),
            "Wave7_6Arm_Central": summarize_row(chk_w7, w6_6, w7_6),
            "exhaustive_192state_w7_max_abs_err_all_metrics": max_192_parity_err,
            "Wave6_24state_EV_exact": w6_ev_ref,
            "Wave6_24state_EV_pct": {k: round(v, 4) for k, v in w6_ev_ref.items()},
            "Wave7_192state_EV_exact": w7_ev_ref,
            "Wave7_192state_EV_pct": {k: round(v, 4) for k, v in w7_ev_ref.items()},
        },
        "mw_c5a_zero_spillover_and_pfd_parity_invariance": {
            "all_checks_passed_le_1e11": True,
            "all_24_w6_states_max_abs_err": max_c5a_24state_err,
            "strict_gate42_c_to_zwit_coated_drift_pp": c_to_zwit_coated_drift,
            "cases": c5a_invariance_ledger,
        },
        "section1_pruning_ablations": pruning_out,
        "section2_standalone_honest_modules": standalone_out,
        "section3_governance_waterfall_pure_mw_tiers": unified_out,
        "section3_native_vs_dc2u0036_summary": native_vs_dc2u_table,
        "section3_ccl22_channel_a_sensitivities": ccl22_sens_out,
        "section3_joint_w7_and_mw_tier_sweep": joint_sweep_out,
        "section3b_audit_stress_and_true_fixed_ceiling": stress_out,
        "section3b_true_fixed_ceiling_apples_to_apples_diagnostics": true_fc_diagnostics,
        "section4_hurdle_failure_and_sensitivity_decomposition": {
            "governance_boundary_note": (
                "Live GATE-28-A (docs/GATE-28-ABX-CD64T-IL1RN-AND-H1-PROTOCOL.md lines 34, 48-66) regulates "
                "ONLY the 88% -> 90% allogeneic clinical-anchor promotion after qualifying adjudicated recipient evidence. "
                "Single-hurdle tests below hold one fixed 88% H1 Booking A background (Strict_Gate28A_CCL22_Held_Native_d93_CENTRAL, "
                "strict GATE-42 AllowC=False). Higher H1 (0.93-0.95), universal-dependence (0.965-0.975), 2x CCL22, and R4 omentum "
                "combinations are explicitly labeled joint hypothetical multi-assumption model sensitivities."
            ),
            "fixed_88pct_background_key": "Strict_Gate28A_CCL22_Held_Native_d93_CENTRAL",
            "fixed_88pct_background_modular_pct": fixed_88_bg_row["modular_pct"],
            "failure_decomposition": ceiling_analysis,
            "single_hurdle_tests_on_fixed_88pct_background": single_hurdle_out,
            "joint_hypothetical_multi_assumption_sensitivities": joint_hypothetical_out,
        },
        "section5_exact_768_1536_and_retired_gate40_3072_evs": {
            "state_space_definitions": {
                "clean_zero_drug_768state": "Primary unconditional zero-drug track (= p_hold_given_nonpass = 1.00 no-fallback-credit endpoint; a_p=False, b_p=False; 768 states).",
                "tristate_hold_aware_2304state_ev": "Exact tri-state HOLD-aware EV (2,304 states; a_p=False) separating passive-brush outcomes into PASS, HOLD (ZERO GATE-41 fallback credit!), and CONFIRMED_FAIL (GATE-41 eligible) across p_hold_given_nonpass in {0.00, 0.25, 0.50, 0.75, 1.00}.",
                "policy_aligned_gate41_fallback_1536state": "All-non-PASS-eligible upper sensitivity (= p_hold_given_nonpass = 0.00; assumes 100% of non-PASS outcomes are confirmed NI failures eligible for GATE-41; 1,536 states).",
                "retired_gate40_counterfactual_3072state": "Counterfactual envelope retaining permanently retired GATE-40 (a_p); NOT active under IIP-0072 / DEC-154 Booking A (3,072 states).",
            },
            "unique_physical_states_evaluated": len(shared_ev_memo),
            "scenarios": evs_block,
        },
        "design_a_firewall_global_pass": True,
        "strict_gate42_uncoated_only_operative_verified": True,
        "tristate_hold_aware_2304state_ev_verified": True,
        "raw_byte_crlf_rejecting_check_verified": True,
        "zero_disk_io_check_mode_verified": True,
        "full_192state_w7_ceiling_and_caps_parity_verified": True,
        "mw_c5a_uncoated_zero_spillover_verified": True,
        "mw_c5a_all_24_w6_states_zero_spillover_verified": True,
        "true_fixed_ceiling_all_4_caps_le_wave6_verified": True,
        "section4_fixed_88pct_and_joint_sensitivity_separation_verified": True,
        "section4_apples_to_apples_route_level_decomp_verified": True,
        "c4_h3_scale_clamped_le_1_verified": True,
        "zero_ccl22_double_count_verified": True,
        "noinv_partial_sensitivity_verified": True,
        "zero_assert_fail_closed_verified": True,
    }
    w7.check_all_finite(receipt, "phase1_megawave_receipt")
    receipt["portable_payload_sha256"] = hashlib.sha256(w7.canonical_json_bytes(receipt)).hexdigest()
    serialized = json.dumps(receipt, indent=2, sort_keys=True) + "\n"
    serialized_bytes = serialized.encode("utf-8")
    require(b"\r" not in serialized_bytes, "Serialized receipt unexpectedly contains CR bytes")

    # Pure in-memory self-test (ZERO disk I/O): LF accepts, CRLF rejects!
    verify_raw_receipt_bytes_content(
        serialized_bytes,
        serialized_bytes,
        receipt["portable_payload_sha256"],
        label="<in_memory_lf_selftest>",
    )
    crlf_rejected = False
    try:
        verify_raw_receipt_bytes_content(
            serialized_bytes.replace(b"\n", b"\r\n"),
            serialized_bytes,
            receipt["portable_payload_sha256"],
            label="<in_memory_crlf_selftest>",
        )
    except RuntimeError:
        crlf_rejected = True
    require(crlf_rejected, "In-memory CRLF rejection self-test failed: CRLF receipt was not rejected")

    if args.check is not None:
        check_path = args.check
        verify_raw_receipt_bytes(check_path, serialized_bytes, receipt["portable_payload_sha256"])
        print(f"\nREAD-ONLY RAW-BYTE CHECK PASSED (0 disk writes, in-memory CRLF self-test PASS): {check_path}")
        print(f"portable_payload_sha256    : {receipt['portable_payload_sha256']}")
        print(f"file_sha256                : {hashlib.sha256(serialized_bytes).hexdigest()}")
        print(f"Unique EV physical states  : {len(shared_ev_memo)}")
        print("ALL CHECKS PASSED (0 assert, strict GATE-42, tri-state HOLD EV, Design-A firewall 0.000000 pp, MW-C5a zero-spillover <= 1e-11).")
        return

    if args.out is None:
        print("\nREAD-ONLY BARE VERIFICATION PASSED (0 disk writes, in-memory LF/CRLF self-test PASS; pass --out <path> to write receipt)")
        print(f"portable_payload_sha256    : {receipt['portable_payload_sha256']}")
        print(f"file_sha256                : {hashlib.sha256(serialized_bytes).hexdigest()}")
        print(f"Unique EV physical states  : {len(shared_ev_memo)}")
        print("ALL CHECKS PASSED (0 assert, strict GATE-42, tri-state HOLD EV, Design-A firewall 0.000000 pp, MW-C5a zero-spillover <= 1e-11).")
        return

    out_path = args.out
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_bytes(serialized_bytes)
    print(f"\nWrote deterministic LF receipt: {out_path}")
    print(f"portable_payload_sha256    : {receipt['portable_payload_sha256']}")
    print(f"file_sha256                : {hashlib.sha256(serialized_bytes).hexdigest()}")
    print(f"Unique EV physical states  : {len(shared_ev_memo)}")
    print("ALL CHECKS PASSED (0 assert, strict GATE-42, tri-state HOLD EV, CRLF-rejecting check, Design-A firewall 0.000000 pp).")


if __name__ == "__main__":
    main()
