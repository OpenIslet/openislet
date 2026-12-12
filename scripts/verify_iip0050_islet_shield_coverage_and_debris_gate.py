#!/usr/bin/env python3
"""
Standalone Zero-LIMS-Touch Verifier & Executable Stage-0 Debris-Recall Evaluator for
IIP-0050 / DEC-130 / GATE-32 (`Gate 30-SHIELD-DEBRIS`) / GY-010 Amendment:
  "Two-sided epitope/HLA coverage sensitivity and fail-closed debris recall gate
   for Islet-SHIELD (IIP-0042 / IIP-0044)"
  (Community submission by Hayley / @hsmosshs; GitHub Issue #50)

Capabilities:
  1. Verifies strict Zero-LIMS-Touch & Frozen Wave-5 Pin SHA-256 invariance
     (scripts/wetlab_contract.py, scripts/ingest_wetlab_results.py,
     data/protocols/wetlab_endpoint_contract_v0.8.0.json,
     data/protocols/iip0044_foundry_v1_3_biologics_side_contract_v0.8.0.json,
     data/extracted/islet1_combinatorial_pareto_and_ladder_v0.8.0.json,
     Playbook sec 4.1.20 canonical body) without touching any frozen Wave-5 file.
  2. Executes the exact 2^20 5-arm portfolio engine (importing the canonical
     Frechet / bivariate kernels from scripts/rank_islet1_stacks.py) to verify
     <= 1e-12 parity against shipped iip0042_master_multilayer_portfolio_crosswalk_v0.8.0.json
     and compute the exact 2-D f x PK coverage sensitivity grid across
     f in {0.00, 0.10, 0.25, 0.50, 0.75, 1.00} x pk in {0.50, 1.00} under both
     phi = 0.25 (central) and phi = 0.50 (harsh stress), for both:
       - Full Wave-5 Strict 100% Zero-Drug Stack (L3_SHIELD_FAIL_ZERODRUG_BASE -> L3B_STACK)
       - Honest Stage-0 Zero-SORT/Zero-GUARD Cocktail-Only over L1 5-Arm W_U3/W_U4
  3. Provides fail-closed, strict-JSON executable Stage-0 Gate 32 (`Gate 30-SHIELD-DEBRIS`)
     adjudication (`evaluate_gate32_debris_recall`) combining:
       - Part A: Deterministic TCR-panel whole-debris escape test with exact
         GY-030-style Clopper-Pearson one-sided 95% upper bound on unblocked clones.
       - Part B: 6-arm deconvolution plate (vehicle, Islet-SHIELD, +SPV-L3 pan-DQ,
         +L243 pan-DR, +B7/21 pan-DP, pan-class-II ceiling) on already-enrolled
         >= 9 HLA-DQ2.5/DQ8 (DR3/DR4-linked) T1D donors with mandatory baseline-recall
         validity floor (guarding against PBMC false-clean results per PMID:27920090).
     CRITICAL POLICY FIREWALL: Gate 32 NEVER emits a Track-B-ATG-triggering FAIL;
     every non-passing outcome emits a structured HOLD_* state with
     trackb_atg_triggered = False and trackb_retirement_authorized = False.
  4. Audits Wave-5 DR/DP zero-reference baseline, GY-010 coverage-discipline
     addendum, and stage0_decision_tree_v1.json append-only block parity.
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
CONTRIBUTION_ID = "IIP-0050"
DECISION_ID = "DEC-130"
GATE_ID = "GATE-32"
GATE_ALIAS = "Gate 30-SHIELD-DEBRIS"

SIDE_CONTRACT_REL = "data/protocols/iip0050_islet_shield_coverage_and_debris_gate_side_contract_v0.8.0.json"
VERIFICATION_REL = "data/extracted/iip0050_islet_shield_coverage_verification_v0.8.0.json"
PROTOCOL_DOC_REL = "docs/GATE-32-ISLET-SHIELD-EPITOPE-COVERAGE-AND-DEBRIS-RECALL-PROTOCOL.md"
DECISION_TREE_REL = "data/protocols/stage0_decision_tree_v1.json"
DECISION_TREE_KEY = "islet_shield_epitope_coverage_and_debris_gate32_iip_0050"
GRAVEYARD_REL = "data/graveyard/idea_graveyard_v0.5.json"
PLAYBOOK_REL = "docs/STAGE-0-EXECUTION-PLAYBOOK.md"
IIP0042_RECEIPT_REL = "data/extracted/iip0042_master_multilayer_portfolio_crosswalk_v0.8.0.json"
IIP0044_SUMMARY_REL = "data/extracted/iip0044_tier1_metrics_cleanroom_summary_v0.8.0.json"
IIP0044_SIDE_CONTRACT_REL = "data/protocols/iip0044_foundry_v1_3_biologics_side_contract_v0.8.0.json"

FROZEN_SHA256_PINS: Dict[str, str] = {
    "scripts/wetlab_contract.py": "6bb3955530f8f05d3b2e88f7a36c507804ddae2476dd1ebd685e39a945666de2",
    "scripts/ingest_wetlab_results.py": "e050593675170515382257ce379449db596c87cc06ffc26d31d128e127630cb1",
    "data/protocols/wetlab_endpoint_contract_v0.8.0.json": "757bc1d9c2722c129cc4fd5962e8995b9f5bc5f7035f8530f5716da9aa2ac26f",
    "data/protocols/iip0044_foundry_v1_3_biologics_side_contract_v0.8.0.json": "2003eab3e9e41e7752498029e781ea21f39b257a2d9cfcb809bfe6f7f794ad1c",
    "data/extracted/islet1_combinatorial_pareto_and_ladder_v0.8.0.json": "75025051bfef79dc3b9930e359b2b76d66da730f2e6b0afab06ca951c2875bea",
}
EXPECTED_PLAYBOOK_SEC4120_SHA256 = "e3fb5ec701678dfdeb62a77c15866327842b60b6b4c503cb86dfc79885a626a8"

F_GRID: Tuple[float, ...] = (0.00, 0.10, 0.25, 0.50, 0.75, 1.00)
PK_GRID: Tuple[float, ...] = (1.00, 0.50)
PHI_REGIMES: Tuple[float, ...] = (0.25, 0.50)

DC3_SHIELD_COCKTAIL = 0.035
D_SHIELD_COCKTAIL_ARMS_BASE: Dict[str, float] = {
    "A": 0.055,
    "B": 0.055,
    "X": 0.055,
    "Y": 0.040,
    "D": 0.055,
}
D_SHIELD_COCKTAIL_ARMS_POST028: Dict[str, float] = {
    "A": 0.055,
    "B": 0.050,
    "X": 0.045,
    "Y": 0.040,
    "D": 0.055,
}

REQUIRED_PART_A_GROUPS: Tuple[str, ...] = (
    "on_target_dq25_hip11",
    "on_target_dq8_insb923_r2",
    "on_target_dq8_insb923_r3",
    "nontarget_dq_cpep_or_insa",
    "hla_dr_islet_hip_or_drb4",
    "hla_dp_islet_proinsulin",
)
REQUIRED_PART_B_ARMS: Tuple[str, ...] = (
    "no_block_vehicle",
    "islet_shield_cocktail",
    "cocktail_plus_pan_dq_spv_l3",
    "cocktail_plus_pan_dr_l243",
    "cocktail_plus_pan_dp_b7_21",
    "pan_class_ii_ceiling",
)
QUALIFYING_DQ_ALLELES = frozenset({"DQ2.5", "DQ8", "DQ8-trans", "DQ2.2"})
QUALIFYING_DR_ALLELES = frozenset({"DR3", "DR4", "DRB1*03:01", "DRB1*04:01", "DRB1*04:04", "DRB1*04:05", "DRB4"})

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


def _student_t_95_one_sided(df: int) -> float:
    if df < 1:
        raise ValueError(f"df must be >= 1, got {df}")
    if df in _STUDENT_T_95_ONE_SIDED:
        return _STUDENT_T_95_ONE_SIDED[df]
    z = 1.6448536269514722
    z3 = z ** 3
    z5 = z ** 5
    return z + (z3 + z) / (4.0 * df) + (5.0 * z5 + 16.0 * z3 + 3.0 * z) / (96.0 * (df ** 2))


def _binom_cdf_le(n: int, k: int, p: float) -> float:
    """Overflow-safe log-space binomial CDF P(X <= k | n, p) via math.lgamma (REM-20)."""
    if p <= 0.0:
        return 1.0
    if p >= 1.0:
        return 1.0 if k >= n else 0.0
    lp = math.log(p)
    lq = math.log1p(-p)
    lg_n1 = math.lgamma(n + 1)
    hi = min(k, n)
    log_terms = [
        lg_n1 - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * lp + (n - i) * lq
        for i in range(0, hi + 1)
    ]
    m = max(log_terms)
    acc = math.exp(m) * sum(math.exp(lt - m) for lt in log_terms)
    return min(1.0, max(0.0, acc))


def _binom_sf_ge(n: int, k: int, p: float) -> float:
    """Overflow-safe log-space binomial SF P(X >= k | n, p) via math.lgamma (REM-20)."""
    if k <= 0:
        return 1.0
    if k > n:
        return 0.0
    if p <= 0.0:
        return 0.0
    if p >= 1.0:
        return 1.0
    lp = math.log(p)
    lq = math.log1p(-p)
    lg_n1 = math.lgamma(n + 1)
    log_terms = [
        lg_n1 - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * lp + (n - i) * lq
        for i in range(k, n + 1)
    ]
    m = max(log_terms)
    acc = math.exp(m) * sum(math.exp(lt - m) for lt in log_terms)
    return min(1.0, max(0.0, acc))


def clopper_pearson_one_sided_95(k_obs: int, n_tot: int, alpha: float = 0.05) -> Tuple[float, float]:
    """Return exact one-sided 95% (L95, U95) binomial proportion bounds in [0, 1]."""
    if (
        isinstance(n_tot, bool)
        or isinstance(k_obs, bool)
        or not isinstance(n_tot, int)
        or not isinstance(k_obs, int)
        or n_tot <= 0
        or n_tot > 10 ** 6
        or k_obs < 0
        or k_obs > n_tot
    ):
        raise ValueError(f"Invalid binomial counts k={k_obs}, n={n_tot}")
    if k_obs == 0:
        lo = 0.0
    else:
        a, b = 0.0, 1.0
        for _ in range(80):
            mid = 0.5 * (a + b)
            if _binom_sf_ge(n_tot, k_obs, mid) < alpha:
                a = mid
            else:
                b = mid
        lo = 0.5 * (a + b)
    if k_obs == n_tot:
        hi = 1.0
    else:
        a, b = 0.0, 1.0
        for _ in range(80):
            mid = 0.5 * (a + b)
            if _binom_cdf_le(n_tot, k_obs, mid) > alpha:
                a = mid
            else:
                b = mid
        hi = 0.5 * (a + b)
    return lo, hi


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


def _mean_se_t95_one_sided(vals: List[float]) -> Dict[str, float]:
    n = len(vals)
    if n < 2:
        raise ValueError("Need at least 2 observations for Student-t CI")
    mean = sum(vals) / n
    var = sum((x - mean) ** 2 for x in vals) / (n - 1)
    sd = math.sqrt(var)
    se = sd / math.sqrt(n)
    tcrit = _student_t_95_one_sided(n - 1)
    return {
        "n": n,
        "mean": mean,
        "sd": sd,
        "se": se,
        "t_crit_one_sided_95": tcrit,
        "l95": mean - tcrit * se,
        "u95": mean + tcrit * se,
    }


def _eval_5arm_exact_2pow20(
    arms: List[Tuple[float, float, float, float]],
    *,
    c1_allo: float,
    c3_uniform: float,
    phi_c: float,
    phi_yx: float = 0.75,
    c2_inc: float = 0.87,
    c2_y: float = 0.87,
    c2_univ: float = 0.95,
    c2_auto: float = 0.93,
    c4_univ: float = 0.92,
    c4_pouch: float = 0.85,
    c4_r3p: float = 0.85,
) -> Dict[str, float]:
    """Exact 2^20 5-arm portfolio kernel synchronized bit-for-bit with verify_iip0042."""
    if str(SCRIPT_DIR) not in sys.path:
        sys.path.insert(0, str(SCRIPT_DIR))
    import rank_islet1_stacks as ris  # noqa: E402

    _bivariate = ris._bivariate_bernoulli_iip0034
    _frechet_joint = ris._frechet_bernoulli_joint_iip0034
    _frechet_couple = ris._frechet_couple_new_arm_iip0034

    compat = {
        "UNHARDENED_A_B_X": frozenset({"R1", "R2"}),
        "DESIGN_Y_FULLSTACK_V2": frozenset({"R3P"}),
        "D1B_AUTO_C_V2": frozenset({"R3P"}),
    }
    cell_classes = (
        "UNHARDENED_A_B_X",
        "UNHARDENED_A_B_X",
        "UNHARDENED_A_B_X",
        "DESIGN_Y_FULLSTACK_V2",
        "D1B_AUTO_C_V2",
    )
    pa, pb, px, py, pd = arms

    # H1
    u_d1 = min(1.0, max(0.0, pd[0] / c1_allo))
    d1 = [0.0] * 32
    d1[0] = 1.0 - c1_allo
    d1[15] = c1_allo * (1.0 - u_d1)
    d1[31] = c1_allo * u_d1
    c1_e = c1_allo

    # H2
    d2_inc = _frechet_joint([pa[1] / c2_inc, pb[1] / c2_inc, px[1] / c2_inc], 0.0)
    r2 = c2_inc / c2_y
    u_y2 = py[1] / c2_y
    d2_both = _frechet_couple(d2_inc, u_y2, phi_yx, lambda mi: bool(mi & 4))
    d2_allo4 = [r2 * d2_both[k] for k in range(16)]
    d2_allo4[0] += (1.0 - r2) * (1.0 - u_y2)
    d2_allo4[8] += (1.0 - r2) * u_y2
    biv2 = _bivariate(c2_y / c2_univ, c2_auto / c2_univ, phi_c)
    u_d2 = pd[1] / c2_auto
    d2 = [0.0] * 32
    d2[0] += 1.0 - c2_univ
    for (s0, s1), wp in biv2.items():
        w = c2_univ * wp
        if s0 == 0 and s1 == 0:
            d2[0] += w
        elif s0 == 1 and s1 == 0:
            for m4 in range(16):
                d2[m4] += w * d2_allo4[m4]
        elif s0 == 0 and s1 == 1:
            d2[0] += w * (1.0 - u_d2)
            d2[16] += w * u_d2
        else:
            for m4 in range(16):
                d2[m4] += w * d2_allo4[m4] * (1.0 - u_d2)
                d2[m4 | 16] += w * d2_allo4[m4] * u_d2
    c2_e = c2_univ * (1.0 - biv2[(0, 0)])

    # H3 (uniform c3 across arms)
    d3_inc = _frechet_joint([pa[2] / c3_uniform, pb[2] / c3_uniform, px[2] / c3_uniform], 0.0)
    d3_both = _frechet_couple(d3_inc, py[2] / c3_uniform, phi_yx, lambda mi: bool(mi & 4))
    d3_5cond = _frechet_couple(d3_both, pd[2] / c3_uniform, phi_c, lambda m4: m4 != 0)
    d3 = [0.0] * 32
    d3[0] += 1.0 - c3_uniform
    for k in range(32):
        d3[k] += c3_uniform * d3_5cond[k]
    c3_e = c3_uniform

    # H4 TWO_PARADIGM_WU3
    d_ax = _frechet_joint([pa[3] / c4_pouch, px[3] / c4_pouch], 1.0)
    u_b = pb[3] / c4_pouch
    d4_inc = [0.0] * 8
    for m_ax in range(4):
        bm = (m_ax & 1) | (((m_ax >> 1) & 1) << 2)
        d4_inc[bm] += d_ax[m_ax] * (1.0 - u_b)
        d4_inc[bm | 2] += d_ax[m_ax] * u_b
    biv4 = _bivariate(c4_pouch / c4_univ, c4_r3p / c4_univ, phi_c)
    d4_r3 = _frechet_joint([py[3] / c4_r3p, pd[3] / c4_r3p], 1.0)
    d4 = [0.0] * 32
    d4[0] += 1.0 - c4_univ
    for (s0, s1), wp in biv4.items():
        w = c4_univ * wp
        if s0 == 0 and s1 == 0:
            d4[0] += w
        elif s0 == 1 and s1 == 0:
            for m3 in range(8):
                d4[m3] += w * d4_inc[m3]
        elif s0 == 0 and s1 == 1:
            for mr in range(4):
                m5 = ((mr & 1) << 3) | (((mr >> 1) & 1) << 4)
                d4[m5] += w * d4_r3[mr]
        else:
            for m3 in range(8):
                for mr in range(4):
                    m5 = m3 | ((mr & 1) << 3) | (((mr >> 1) & 1) << 4)
                    d4[m5] += w * d4_inc[m3] * d4_r3[mr]
    c4_e = c4_univ * (1.0 - biv4[(0, 0)])

    routes = ("R1", "R2", "R1", "R3P", "R3P")
    v = [0.0] * 32
    v[31] = 1.0
    v_h123: List[float] = []
    for h, dh in enumerate((d1, d2, d3, d4)):
        if abs(sum(dh) - 1.0) > 1e-12 or min(dh) < -1e-12:
            raise RuntimeError(f"Distribution normalization error in H{h + 1}")
        vn = [0.0] * 32
        for s, vs in enumerate(v):
            if vs != 0.0:
                for m, w in enumerate(dh):
                    if w != 0.0:
                        vn[s & m] += vs * w
        v = vn
        if h == 2:
            v_h123 = list(v)

    locked = sum(v[s] for s in range(1, 32))
    mod100 = 0.0
    for mc in range(1, 32):
        wc = v_h123[mc]
        if wc == 0.0:
            continue
        allowed: set[str] = set()
        for i in range(5):
            if mc & (1 << i):
                allowed |= compat[cell_classes[i]]
        for mh in range(1, 32):
            wh = d4[mh]
            if wh != 0.0 and any(routes[j] in allowed for j in range(5) if (mh & (1 << j))):
                mod100 += wc * wh

    return {
        "locked_exact": locked,
        "modular_k100_exact": mod100,
        "ceiling_exact": math.prod((c1_e, c2_e, c3_e, c4_e)),
        "locked_pct": round(100.0 * locked, 4),
        "modular_k100_pct": round(100.0 * mod100, 4),
        "ceiling_pct": round(100.0 * math.prod((c1_e, c2_e, c3_e, c4_e)), 4),
    }


def _full_stack_arms(m: float) -> List[Tuple[float, float, float, float]]:
    return [
        (0.90, 0.78, 0.625 + m * D_SHIELD_COCKTAIL_ARMS_POST028["A"], 0.745),
        (0.90, 0.79, 0.680 + m * D_SHIELD_COCKTAIL_ARMS_POST028["B"], 0.775),
        (0.90, 0.82, 0.785 + m * D_SHIELD_COCKTAIL_ARMS_POST028["X"], 0.745),
        (0.90, 0.84, 0.800 + m * D_SHIELD_COCKTAIL_ARMS_POST028["Y"], 0.735),
        (0.66, 0.92, 0.700 + m * D_SHIELD_COCKTAIL_ARMS_POST028["D"], 0.715),
    ]


def _cocktail_only_arms(m: float) -> List[Tuple[float, float, float, float]]:
    return [
        (0.88, 0.78, 0.57 + m * D_SHIELD_COCKTAIL_ARMS_BASE["A"], 0.69),
        (0.88, 0.79, 0.64 + m * D_SHIELD_COCKTAIL_ARMS_BASE["B"], 0.70),
        (0.88, 0.82, 0.73 + m * D_SHIELD_COCKTAIL_ARMS_BASE["X"], 0.69),
        (0.88, 0.84, 0.80 + m * D_SHIELD_COCKTAIL_ARMS_BASE["Y"], 0.72),
        (0.62, 0.92, 0.70 + m * D_SHIELD_COCKTAIL_ARMS_BASE["D"], 0.70),
    ]


def compute_exact_2d_coverage_pk_grid(repo_root: Path) -> Dict[str, Any]:
    """Compute exact 2^20 2-D f x PK grid and verify <= 1e-12 parity against iip0042 receipt."""
    rec = load_strict_json_file(repo_root / IIP0042_RECEIPT_REL)
    s25 = {r["layer_id"]: r for r in rec["headline_live_eligible_scenarios_strict_no_r3b"]["phi_0p25_central"]}
    s50 = {r["layer_id"]: r for r in rec["headline_live_eligible_scenarios_strict_no_r3b"]["phi_0p50_harsh_stress"]}

    parity_errors: Dict[str, float] = {}
    out_regimes: Dict[str, Any] = {}

    for phi_c, key_name, sd, l1_id in (
        (0.25, "phi_0p25_central", s25, "L1_LIVE_5ARM_WU3"),
        (0.50, "phi_0p50_harsh_stress", s50, "L1_LIVE_5ARM_WU4"),
    ):
        fs_base = _eval_5arm_exact_2pow20(_full_stack_arms(0.0), c1_allo=0.90, c3_uniform=0.89, phi_c=phi_c)
        fs_full = _eval_5arm_exact_2pow20(_full_stack_arms(1.0), c1_allo=0.90, c3_uniform=0.925, phi_c=phi_c)
        co_base = _eval_5arm_exact_2pow20(_cocktail_only_arms(0.0), c1_allo=0.88, c3_uniform=0.89, phi_c=phi_c)
        co_half = _eval_5arm_exact_2pow20(_cocktail_only_arms(0.5), c1_allo=0.88, c3_uniform=0.89 + 0.5 * DC3_SHIELD_COCKTAIL, phi_c=phi_c)
        co_full = _eval_5arm_exact_2pow20(_cocktail_only_arms(1.0), c1_allo=0.88, c3_uniform=0.925, phi_c=phi_c)

        checks = {
            f"{key_name}_fs_m0_locked": abs(fs_base["locked_exact"] - sd["L3_SHIELD_FAIL_ZERODRUG_BASE"]["locked_exact"]),
            f"{key_name}_fs_m0_mod100": abs(fs_base["modular_k100_exact"] - sd["L3_SHIELD_FAIL_ZERODRUG_BASE"]["modular_k100_exact"]),
            f"{key_name}_fs_m1_locked": abs(fs_full["locked_exact"] - sd["L3B_STACK_STRICT_100PCT_ZERO_DRUG"]["locked_exact"]),
            f"{key_name}_fs_m1_mod100": abs(fs_full["modular_k100_exact"] - sd["L3B_STACK_STRICT_100PCT_ZERO_DRUG"]["modular_k100_exact"]),
            f"{key_name}_co_m0_locked": abs(co_base["locked_exact"] - sd[l1_id]["locked_exact"]),
            f"{key_name}_co_m0_mod100": abs(co_base["modular_k100_exact"] - sd[l1_id]["modular_k100_exact"]),
            f"{key_name}_co_m0p5_locked": abs(co_half["locked_exact"] - sd["L3B_COCKTAIL_ONLY_ZERO_SORT_GUARD_PK_RENAL_DISCOUNT_50PCT"]["locked_exact"]),
            f"{key_name}_co_m1_locked": abs(co_full["locked_exact"] - sd["L3B_COCKTAIL_ONLY_ZERO_SORT_GUARD_FULL_ASSUMED_PK"]["locked_exact"]),
        }
        parity_errors.update(checks)
        if max(checks.values()) > 1e-12:
            raise RuntimeError(f"2^20 parity check failed in {key_name}: {checks}")

        fs_rows: List[Dict[str, Any]] = []
        co_rows: List[Dict[str, Any]] = []
        for pk in PK_GRID:
            for f in F_GRID:
                m = round(f * pk, 6)
                c3 = 0.89 + m * DC3_SHIELD_COCKTAIL
                r_fs = _eval_5arm_exact_2pow20(_full_stack_arms(m), c1_allo=0.90, c3_uniform=c3, phi_c=phi_c)
                r_co = _eval_5arm_exact_2pow20(_cocktail_only_arms(m), c1_allo=0.88, c3_uniform=c3, phi_c=phi_c)
                fs_rows.append({
                    "f_blockable_share": f,
                    "pk_occupancy_mult": pk,
                    "joint_mult_f_times_pk": m,
                    "c3_pct": round(100.0 * c3, 4),
                    "channel_a_credited_pp": round(100.0 * m * DC3_SHIELD_COCKTAIL, 4),
                    "locked_pct": r_fs["locked_pct"],
                    "modular_k100_pct": r_fs["modular_k100_pct"],
                    "ceiling_pct": r_fs["ceiling_pct"],
                    "delta_locked_vs_no_shield_pp": round(100.0 * (r_fs["locked_exact"] - fs_base["locked_exact"]), 4),
                    "delta_modular_vs_no_shield_pp": round(100.0 * (r_fs["modular_k100_exact"] - fs_base["modular_k100_exact"]), 4),
                })
                co_rows.append({
                    "f_blockable_share": f,
                    "pk_occupancy_mult": pk,
                    "joint_mult_f_times_pk": m,
                    "c3_pct": round(100.0 * c3, 4),
                    "channel_a_credited_pp": round(100.0 * m * DC3_SHIELD_COCKTAIL, 4),
                    "locked_pct": r_co["locked_pct"],
                    "modular_k100_pct": r_co["modular_k100_pct"],
                    "ceiling_pct": r_co["ceiling_pct"],
                    "delta_locked_vs_l1_pp": round(100.0 * (r_co["locked_exact"] - co_base["locked_exact"]), 4),
                    "delta_modular_vs_l1_pp": round(100.0 * (r_co["modular_k100_exact"] - co_base["modular_k100_exact"]), 4),
                })

        out_regimes[key_name] = {
            "phi_c": phi_c,
            "full_wave5_strict_zerodrug_stack_rows": fs_rows,
            "zero_sort_guard_cocktail_only_over_l1_rows": co_rows,
        }

    return {
        "max_parity_error_vs_iip0042_receipt": max(parity_errors.values()),
        "all_anchor_parity_checks_passed": max(parity_errors.values()) <= 1e-12,
        "anchor_parity_checks_count": len(parity_errors),
        "regimes": out_regimes,
    }


def evaluate_gate32_debris_recall(observation: Mapping[str, Any]) -> Dict[str, Any]:
    """
    Fail-closed executable Stage-0 evaluator for Gate 32 (`Gate 30-SHIELD-DEBRIS`).

    CRITICAL POLICY FIREWALL:
      Gate 32 NEVER emits a Track-B-ATG-triggering FAIL verdict.
      All non-passing states emit structured HOLD_* outcomes with
      `trackb_atg_triggered = False` and `trackb_retirement_authorized = False`.
    """
    reasons: List[str] = []

    def _result(
        verdict: str,
        exit_code: int,
        channel_a_cap_f: float,
        trackb_retire_ok: bool,
        derived: Dict[str, Any],
    ) -> Dict[str, Any]:
        return {
            "gate_id": GATE_ID,
            "gate_alias": GATE_ALIAS,
            "verdict": verdict,
            "exit_code": exit_code,
            "channel_a_credit_cap_f": round(max(0.0, min(1.0, channel_a_cap_f)), 4),
            "trackb_retirement_authorized": bool(trackb_retire_ok),
            "trackb_atg_triggered": False,  # Hard policy firewall: NEVER triggers ATG!
            "reasons": reasons,
            "derived_summary": derived,
        }

    if not isinstance(observation, Mapping):
        reasons.append("Observation payload must be a JSON object.")
        return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})

    # 1. Validate Part A: Deterministic TCR-panel whole-debris escape test
    part_a = observation.get("part_a_tcr_panel_whole_debris")
    if not isinstance(part_a, Mapping):
        reasons.append("Missing part_a_tcr_panel_whole_debris object.")
        return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})

    if part_a.get("debris_source") != "STAGE7_B2M_KO_CIITA_KO_WHOLE_SC_ISLET_DEBRIS":
        reasons.append("Part A debris_source must equal 'STAGE7_B2M_KO_CIITA_KO_WHOLE_SC_ISLET_DEBRIS'.")
        return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})

    panel_groups = part_a.get("control_groups")
    if not isinstance(panel_groups, Mapping):
        reasons.append("Part A missing control_groups map.")
        return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})

    missing_groups = [g for g in REQUIRED_PART_A_GROUPS if g not in panel_groups]
    if missing_groups:
        reasons.append(f"Part A missing required TCR control groups: {missing_groups}.")
        return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})

    n_panel_total = 0
    k_unblocked_total = 0
    on_target_min_supp: Optional[float] = None
    on_target_keys = ("on_target_dq25_hip11", "on_target_dq8_insb923_r2", "on_target_dq8_insb923_r3")

    for g_name in REQUIRED_PART_A_GROUPS:
        g_obj = panel_groups.get(g_name)
        if not isinstance(g_obj, Mapping):
            reasons.append(f"Part A group {g_name} must be an object.")
            return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})
        n_lines = g_obj.get("n_lines_tested")
        k_unb = g_obj.get("k_lines_unblocked")
        supp_pct = g_obj.get("mean_suppression_pct")
        if (
            not _is_strict_int(n_lines)
            or not _is_strict_int(k_unb)
            or n_lines <= 0
            or n_lines > 500
            or k_unb < 0
            or k_unb > n_lines
        ):
            reasons.append(f"Part A group {g_name} has invalid integer counts (n={n_lines!r}, k_unblocked={k_unb!r}).")
            return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})
        if not _is_real_number(supp_pct) or float(supp_pct) < -50.0 or float(supp_pct) > 100.0:
            reasons.append(f"Part A group {g_name} has invalid mean_suppression_pct={supp_pct!r}.")
            return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})
        n_panel_total += n_lines
        k_unblocked_total += k_unb
        if g_name in on_target_keys:
            val = float(supp_pct)
            on_target_min_supp = val if on_target_min_supp is None else min(on_target_min_supp, val)

    _, panel_unblocked_u95 = clopper_pearson_one_sided_95(k_unblocked_total, n_panel_total)

    # 2. Validate Part B: 6-arm deconvolution plate on rostered T1D donors
    part_b = observation.get("part_b_six_arm_deconvolution")
    if not isinstance(part_b, Mapping):
        reasons.append("Missing part_b_six_arm_deconvolution object.")
        return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})

    if part_b.get("antigen_format") != "WHOLE_DISPERSED_B2M_KO_CIITA_KO_SC_ISLET_DEBRIS":
        reasons.append("Part B antigen_format must equal 'WHOLE_DISPERSED_B2M_KO_CIITA_KO_SC_ISLET_DEBRIS' (synthetic peptide-only rejected).")
        return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})

    donors = part_b.get("donors")
    if not isinstance(donors, list) or len(donors) < 9:
        reasons.append(f"Part B requires >= 9 rostered confirmatory T1D donors, got {len(donors) if isinstance(donors, list) else 0}.")
        return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})

    # REM-11 / ASTRA-03: Mandatory pre-enrolled donor ledger (enrollment_roster_sha256) preventing silent donor omission
    roster_obj = part_b.get("enrollment_roster")
    if not isinstance(roster_obj, Mapping):
        reasons.append(
            "Part B missing mandatory enrollment_roster object binding pre-enrolled confirmatory donors "
            "(enrollment_roster_sha256 + per-donor disposition required under REM-11 / ASTRA-03)."
        )
        return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})
    roster_sha = roster_obj.get("enrollment_roster_sha256")
    enrolled_list = roster_obj.get("enrolled_donors")
    if (
        not isinstance(roster_sha, str)
        or len(roster_sha) != 64
        or not all(c in "0123456789abcdefABCDEF" for c in roster_sha)
        or not isinstance(enrolled_list, list)
        or len(enrolled_list) < 9
    ):
        reasons.append("Part B enrollment_roster requires valid 64-hex enrollment_roster_sha256 and >= 9 enrolled_donors.")
        return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})

    try:
        expected_roster_sha = hashlib.sha256(
            json.dumps(enrolled_list, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
        ).hexdigest()
    except (TypeError, ValueError) as exc:
        reasons.append(f"Part B enrollment_roster contains non-JSON/non-finite data: {exc}.")
        return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})
    if roster_sha.lower() != expected_roster_sha:
        reasons.append(
            f"Part B enrollment_roster_sha256 mismatch: declared={roster_sha!r} != recomputed={expected_roster_sha!r}."
        )
        return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})

    allowed_disp = frozenset({"INCLUDED_IN_ASSAY", "EXCLUDED_PRE_ASSAY", "MISSING_SAMPLE"})
    enrolled_seen: set[str] = set()
    enrolled_included_ids: set[str] = set()
    enrolled_dq_by_id: Dict[str, str] = {}
    enrolled_excluded_or_missing: List[str] = []
    for r_idx, erow in enumerate(enrolled_list):
        if not isinstance(erow, Mapping):
            reasons.append(f"Part B enrollment_roster.enrolled_donors[{r_idx}] must be an object.")
            return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})
        edid = erow.get("donor_id")
        edisp = erow.get("disposition")
        if not isinstance(edid, str) or not edid.strip() or edid != edid.strip() or edid.strip() in enrolled_seen:
            reasons.append(f"Part B enrollment_roster duplicate, whitespace-padded, or invalid donor_id={edid!r}.")
            return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})
        edq = erow.get("hla_dq_haplotype")
        if edq not in QUALIFYING_DQ_ALLELES:
            reasons.append(f"Part B enrollment_roster donor {edid} missing or invalid hla_dq_haplotype={edq!r}.")
            return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})
        enrolled_dq_by_id[edid] = edq
        if edisp not in allowed_disp:
            reasons.append(f"Part B enrollment_roster donor {edid} has invalid disposition={edisp!r}.")
            return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})
        if edisp != "INCLUDED_IN_ASSAY":
            ereas = erow.get("exclusion_reason")
            if not isinstance(ereas, str) or not ereas.strip():
                reasons.append(f"Part B enrollment_roster donor {edid} with disposition={edisp} missing exclusion_reason.")
                return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})
            enrolled_excluded_or_missing.append(edid)
        else:
            enrolled_included_ids.add(edid)
        enrolled_seen.add(edid)

    seen_ids: set[str] = set()
    valid_f_vals: List[float] = []
    valid_dr_resid: List[float] = []
    valid_dp_resid: List[float] = []
    valid_nontarget_dq_resid: List[float] = []
    valid_combined_resid: List[float] = []
    invalid_baseline_donor_ids: List[str] = []
    valid_dq25_count = 0
    valid_dq8_count = 0
    flare_donor_ids: List[str] = []
    cytotoxic_donor_ids: List[str] = []

    for idx, d in enumerate(donors):
        if not isinstance(d, Mapping):
            reasons.append(f"Part B donor[{idx}] must be an object.")
            return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})
        did = d.get("donor_id")
        if not isinstance(did, str) or not did.strip() or did != did.strip() or did.strip() in seen_ids:
            reasons.append(f"Part B donor[{idx}] has missing, whitespace-padded, or duplicate donor_id={did!r}.")
            return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})
        seen_ids.add(did)

        dq_type = d.get("hla_dq_haplotype")
        dr_type = d.get("hla_dr_haplotype")
        dp_type = d.get("hla_dp_typed")
        if dq_type not in QUALIFYING_DQ_ALLELES or dr_type not in QUALIFYING_DR_ALLELES or dp_type is not True:
            reasons.append(
                f"Donor {did} fails mandatory HLA-DQ + linked HLA-DR/DP typing "
                f"(dq={dq_type!r}, dr={dr_type!r}, dp_typed={dp_type!r})."
            )
            return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})
        if did in enrolled_dq_by_id and enrolled_dq_by_id[did] != dq_type:
            reasons.append(
                f"Donor {did} hla_dq_haplotype={dq_type!r} contradicts pre-enrolled roster hla_dq_haplotype={enrolled_dq_by_id[did]!r}."
            )
            return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})

        arms = d.get("six_arm_ifng_pg_ml")
        if not isinstance(arms, Mapping):
            reasons.append(f"Donor {did} missing six_arm_ifng_pg_ml map.")
            return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})
        missing_arms = [a for a in REQUIRED_PART_B_ARMS if a not in arms]
        if missing_arms:
            reasons.append(f"Donor {did} missing required 6-arm deconvolution conditions: {missing_arms}.")
            return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})

        for a_name in REQUIRED_PART_B_ARMS:
            if not _is_real_number(arms[a_name]) or float(arms[a_name]) < 0.0:
                reasons.append(f"Donor {did} arm {a_name} has invalid non-negative value {arms[a_name]!r}.")
                return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})

        veh_si = d.get("vehicle_stimulation_index")
        unstim_ifng = d.get("unstimulated_ifng_pg_ml")
        if not _is_real_number(veh_si) or float(veh_si) < 0.0 or not _is_real_number(unstim_ifng) or float(unstim_ifng) <= 0.0:
            reasons.append(f"Donor {did} missing valid vehicle_stimulation_index or strictly positive unstimulated_ifng_pg_ml.")
            return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})

        veh = float(arms["no_block_vehicle"])
        unstim = float(unstim_ifng)
        # REM-06: Recompute SI directly from veh/unstim and reject fabricated vehicle_stimulation_index
        recomputed_si = veh / unstim
        if abs(float(veh_si) - recomputed_si) > max(0.10, 0.05 * recomputed_si):
            reasons.append(
                f"Donor {did} declared vehicle_stimulation_index={float(veh_si):.3f} contradicts recomputed veh/unstim={recomputed_si:.3f}."
            )
            return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})

        net_veh = veh - unstim
        pan_ii = float(arms["pan_class_ii_ceiling"])
        shield = float(arms["islet_shield_cocktail"])
        s_dq = float(arms["cocktail_plus_pan_dq_spv_l3"])
        s_dr = float(arms["cocktail_plus_pan_dr_l243"])
        s_dp = float(arms["cocktail_plus_pan_dp_b7_21"])

        # REM-06: Reject unphysical pan_ii << unstim inflation (prevents 1918% pan_ii_supp_pct artifact)
        if pan_ii < 0.5 * unstim:
            reasons.append(
                f"Donor {did} pan_class_ii_ceiling={pan_ii:.2f} < 0.5*unstimulated ({0.5*unstim:.2f}); "
                "unphysical baseline suppression below background invalidates deconvolution."
            )
            return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})

        # Physical baseline normalization over veh - max(pan_ii, unstim) (guarantees pan_ii_supp_pct <= 100%)
        effective_floor = max(pan_ii, unstim)
        denom = veh - effective_floor
        pan_ii_supp_pct = 100.0 * (denom / net_veh) if net_veh > 0.0 else 0.0
        if recomputed_si < 2.0 or net_veh < 50.0 or denom <= 0.0 or pan_ii_supp_pct < 70.0:
            invalid_baseline_donor_ids.append(did)
            continue

        # REM-06: Reject per-donor exacerbated autoimmune flare (shield > 1.2 * veh; never mask by [0, 1] clamping!)
        if shield > 1.20 * veh:
            flare_donor_ids.append(did)

        # REM-06: Reject cytotoxic suppression significantly below pan-class-II/unstimulated floor
        is_cytotoxic_shield = shield < effective_floor - max(10.0, 0.20 * effective_floor)
        if is_cytotoxic_shield:
            cytotoxic_donor_ids.append(did)

        # REM-06: Physically bound deconvolution arms (+SPV-L3 / +L243 / +B7/21 cannot exceed 1.25*shield+20 or drop cytotoxically below floor)
        for arm_lbl, arm_val in (
            ("cocktail_plus_pan_dq_spv_l3", s_dq),
            ("cocktail_plus_pan_dr_l243", s_dr),
            ("cocktail_plus_pan_dp_b7_21", s_dp),
        ):
            if arm_val > 1.25 * max(shield, veh) + 20.0 or (not is_cytotoxic_shield and arm_val > 1.25 * shield + 20.0):
                reasons.append(
                    f"Donor {did} deconvolution arm {arm_lbl}={arm_val:.2f} exceeds physical upper bound relative to shield={shield:.2f}."
                )
                return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})
            if not is_cytotoxic_shield and arm_val < effective_floor - max(15.0, 0.25 * effective_floor):
                reasons.append(
                    f"Donor {did} deconvolution arm {arm_lbl}={arm_val:.2f} drops cytotoxically below effective class-II floor={effective_floor:.2f}."
                )
                return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})

        # Unclamped raw suppression (allow negative values on flare/no-blockade to surface cleanly instead of masking!)
        f_donor = min(1.0, (veh - shield) / denom)
        r_dq = max(0.0, min(1.0, (shield - s_dq) / denom))
        r_dr = max(0.0, min(1.0, (shield - s_dr) / denom))
        r_dp = max(0.0, min(1.0, (shield - s_dp) / denom))
        r_comb = max(0.0, min(1.0, (shield - effective_floor) / denom))

        valid_f_vals.append(f_donor)
        valid_nontarget_dq_resid.append(r_dq)
        valid_dr_resid.append(r_dr)
        valid_dp_resid.append(r_dp)
        valid_combined_resid.append(r_comb)
        if dq_type == "DQ2.5":
            valid_dq25_count += 1
        elif dq_type in ("DQ8", "DQ8-trans"):
            valid_dq8_count += 1

    # Reconcile submitted Part B donors 1:1 with pre-enrolled ledger INCLUDED_IN_ASSAY set
    if seen_ids != enrolled_included_ids:
        reasons.append(
            f"Part B submitted donors {sorted(seen_ids)} do not match enrollment_roster INCLUDED_IN_ASSAY set {sorted(enrolled_included_ids)}."
        )
        return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})

    # R2-MATH-02: Compute schema-neutral donor membership digest & verify optional Gate-30 cross-gate roster
    enrolled_donor_ids_sha256 = hashlib.sha256(
        json.dumps(sorted(enrolled_seen), separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    g30_partb = part_b.get("gate30_preregistered_roster")
    g30_top = observation.get("gate30_preregistered_roster")
    if g30_partb is not None and g30_top is not None and g30_partb != g30_top:
        reasons.append("Conflicting gate30_preregistered_roster objects between top-level and part_b_six_arm_deconvolution.")
        return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})
    g30_roster_obj = g30_partb if g30_partb is not None else g30_top
    gate30_cohort_pairing_verified = False
    gate30_cohort_pairing_status = "EXTERNAL_QA_PREREQUISITE_NOT_SOFTWARE_VERIFIED"
    gate30_roster_sha256: Optional[str] = None
    if g30_roster_obj is not None:
        g30_sha, g30_ids, g30_err = _compute_gate30_donor_roster_sha256(g30_roster_obj)
        if g30_err is not None or g30_sha is None or g30_ids is None:
            reasons.append(f"Part B Gate-30 cohort pairing verification failed: {g30_err}")
            return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})
        if set(g30_ids) != enrolled_seen:
            reasons.append(
                f"Part B enrolled_donors {sorted(enrolled_seen)} do not match committed Gate-30 roster_donor_ids {sorted(g30_ids)}."
            )
            return _result("HOLD_INVALID_OR_MISSING_INPUT", 2, 0.0, False, {})
        gate30_cohort_pairing_verified = True
        gate30_cohort_pairing_status = "VERIFIED_AGAINST_GATE30_PREREGISTERED_ROSTER"
        gate30_roster_sha256 = g30_sha

    enrollment_inclusion_frac = len(enrolled_included_ids) / len(enrolled_list)
    valid_frac = len(valid_f_vals) / len(donors)
    valid_of_enrolled_frac = len(valid_f_vals) / len(enrolled_list)
    derived: Dict[str, Any] = {
        "part_a_panel_total_lines": n_panel_total,
        "part_a_panel_unblocked_lines": k_unblocked_total,
        "part_a_panel_unblocked_fraction": round(k_unblocked_total / n_panel_total, 4),
        "part_a_panel_unblocked_clopper_pearson_u95": round(panel_unblocked_u95, 4),
        "part_a_on_target_min_suppression_pct": round(on_target_min_supp or 0.0, 2),
        "part_b_enrolled_donors_total": len(enrolled_list),
        "part_b_enrolled_excluded_or_missing_ids": enrolled_excluded_or_missing,
        "enrollment_roster_sha256": roster_sha.lower(),
        "enrolled_donor_ids_sha256": enrolled_donor_ids_sha256,
        "gate30_cohort_pairing_verified": gate30_cohort_pairing_verified,
        "gate30_cohort_pairing_status": gate30_cohort_pairing_status,
        "gate30_roster_sha256": gate30_roster_sha256,
        "part_b_rostered_donors": len(donors),
        "part_b_enrollment_inclusion_fraction": round(enrollment_inclusion_frac, 4),
        "part_b_valid_baseline_recall_donors": len(valid_f_vals),
        "part_b_valid_baseline_recall_fraction": round(valid_frac, 4),
        "part_b_valid_of_enrolled_fraction": round(valid_of_enrolled_frac, 4),
        "part_b_valid_dq25_donors": valid_dq25_count,
        "part_b_valid_dq8_donors": valid_dq8_count,
        "part_b_invalid_baseline_recall_donor_ids": invalid_baseline_donor_ids,
        "part_b_flare_donor_ids": flare_donor_ids,
        "part_b_cytotoxic_donor_ids": cytotoxic_donor_ids,
        "autologous_design_d_debris_scope_caveat": (
            "Part A/B uses B2M-/- CIITA-/- allogeneic SC-islet debris; autologous Design D "
            "(ISLET1_DESIGN_D1B_LEAN_K2) retains native self-HLA Class I/II and requires paired "
            "native-HLA autologous debris bridging before full Channel-A extrapolation (REM-28)."
        ),
    }

    if enrollment_inclusion_frac < 0.50:
        reasons.append(
            f"Part B enrollment inclusion rate {len(enrolled_included_ids)}/{len(enrolled_list)} < 50% (excessive pre-assay attrition)."
        )
        return _result("HOLD_INSUFFICIENT_BASELINE_RECALL", 2, 0.0, False, derived)

    if flare_donor_ids:
        reasons.append(
            f"Exacerbated autoimmune recall flare (shield > 1.20x vehicle) detected in donors {flare_donor_ids}; "
            "clamping flare masking is prohibited (Track-B ATG NOT triggered)."
        )
        return _result("HOLD_SHIELD_EXACERBATED_DEBRIS_FLARE", 2, 0.0, False, derived)

    if cytotoxic_donor_ids:
        reasons.append(
            f"Cytotoxic suppression significantly below pan-class-II/unstimulated floor detected in donors {cytotoxic_donor_ids}; "
            "indicates non-specific APC/T-cell toxicity rather than selective MHC-II blockade (Track-B ATG NOT triggered)."
        )
        return _result("HOLD_SHIELD_CYTOTOXIC_BELOW_PAN_CLASS_II_FLOOR", 2, 0.0, False, derived)

    # Fail-closed baseline recall validity floor BEFORE reading suppression (Policy Default #6 + R2-MATH-02:
    # >=6 valid, >=50% of included, >=50% of total enrolled, >=3 DQ2.5, >=3 DQ8)
    if (
        len(valid_f_vals) < 6
        or valid_frac < 0.50
        or valid_of_enrolled_frac < 0.50
        or valid_dq25_count < 3
        or valid_dq8_count < 3
    ):
        reasons.append(
            f"Cohort failed baseline validity/stratification floor: {len(valid_f_vals)}/{len(donors)} valid of included "
            f"({100.0 * valid_frac:.1f}%, require >= 6 and >= 50%), {len(valid_f_vals)}/{len(enrolled_list)} valid of enrolled "
            f"({100.0 * valid_of_enrolled_frac:.1f}%, require >= 50%), valid DQ2.5={valid_dq25_count} (require >= 3), "
            f"valid DQ8={valid_dq8_count} (require >= 3) to prevent PBMC false-clean passes per PMID:27920090."
        )
        return _result("HOLD_INSUFFICIENT_BASELINE_RECALL", 2, 0.0, False, derived)

    # Part A on-target whole-debris processing prerequisite
    if (on_target_min_supp or 0.0) < 70.0:
        reasons.append(
            f"Part A on-target whole-debris suppression minimum ({on_target_min_supp:.2f}%) is below 70.0% "
            "(whole-debris processing/presentation blockade of HIP11 or InsB:9-23 R2/R3 not established)."
        )
        return _result("HOLD_ONTARGET_WHOLE_DEBRIS_PROCESSING_INCOMPLETE", 2, 0.0, False, derived)

    f_stats = _mean_se_t95_one_sided(valid_f_vals)
    resid_stats = _mean_se_t95_one_sided(valid_combined_resid)
    dr_mean = sum(valid_dr_resid) / len(valid_dr_resid)
    dp_mean = sum(valid_dp_resid) / len(valid_dp_resid)
    nt_dq_mean = sum(valid_nontarget_dq_resid) / len(valid_nontarget_dq_resid)

    f_l95 = max(0.0, min(1.0, f_stats["l95"]))
    resid_u95 = max(0.0, min(1.0, resid_stats["u95"]))
    derived.update({
        "f_blockable_share_mean": round(f_stats["mean"], 4),
        "f_blockable_share_l95": round(f_l95, 4),
        "residual_unblocked_class_ii_mean": round(resid_stats["mean"], 4),
        "residual_unblocked_class_ii_u95": round(resid_u95, 4),
        "residual_dr_l243_mean": round(dr_mean, 4),
        "residual_dp_b721_mean": round(dp_mean, 4),
        "residual_nontarget_dq_spvl3_mean": round(nt_dq_mean, 4),
    })

    if f_l95 <= 0.0:
        reasons.append(
            f"Measured whole-debris class-II suppression L95(f) = {f_l95:.4f} <= 0.0; "
            "zero Channel A credit authorized and Track-B ATG NOT triggered."
        )
        return _result("HOLD_ZERO_WHOLE_DEBRIS_BLOCKADE_NO_CREDIT", 2, 0.0, False, derived)

    if f_l95 >= 0.70 and resid_u95 <= 0.30:
        reasons.append(
            f"Verified whole-debris recall across {len(valid_f_vals)}/{len(donors)} HLA-DQ/DR/DP-typed donors "
            f"with L95(f) = {f_l95:.4f} >= 0.70 and U95(residual class-II) = {resid_u95:.4f} <= 0.30."
        )
        return _result("PASS_DEBRIS_RECALL_FULL_CREDIT", 0, 1.0, True, derived)

    reasons.append(
        f"Partial whole-debris epitope coverage: L95(f) = {f_l95:.4f} (< 0.70 full-credit bar) "
        f"and/or U95(residual class-II) = {resid_u95:.4f} (> 0.30; mean DR={dr_mean:.3f}, "
        f"DP={dp_mean:.3f}, non-target DQ={nt_dq_mean:.3f}). Capping Channel A credit to L95(f) "
        "and holding Track-B retirement WITHOUT triggering ATG."
    )
    return _result("HOLD_PARTIAL_EPITOPE_COVERAGE_GRADED_CAP", 2, f_l95, False, derived)


def _build_donor(
    idx: int,
    *,
    veh: float = 500.0,
    unstim: float = 25.0,
    veh_si: Optional[float] = None,
    shield: float = 80.0,
    s_dq: float = 65.0,
    s_dr: float = 55.0,
    s_dp: float = 70.0,
    pan_ii: float = 30.0,
    dq: str = "DQ8",
    dr: str = "DR4",
    dp_typed: bool = True,
) -> Dict[str, Any]:
    si_val = round(veh / unstim, 4) if (veh_si is None and unstim > 0.0) else (veh_si if veh_si is not None else 0.0)
    return {
        "donor_id": f"T1D_DEBRIS_DONOR_{idx:02d}",
        "hla_dq_haplotype": dq,
        "hla_dr_haplotype": dr,
        "hla_dp_typed": dp_typed,
        "unstimulated_ifng_pg_ml": unstim,
        "vehicle_stimulation_index": si_val,
        "six_arm_ifng_pg_ml": {
            "no_block_vehicle": veh,
            "islet_shield_cocktail": shield,
            "cocktail_plus_pan_dq_spv_l3": s_dq,
            "cocktail_plus_pan_dr_l243": s_dr,
            "cocktail_plus_pan_dp_b7_21": s_dp,
            "pan_class_ii_ceiling": pan_ii,
        },
    }


def _compute_gate30_donor_roster_sha256(
    roster_obj: Mapping[str, Any],
) -> Tuple[Optional[str], Optional[List[str]], Optional[str]]:
    """
    Validate a Gate-30 pre-registered donor roster object against verify_iip0042's exact
    _shield_compute_donor_roster_sha256 schema (R2-MATH-02).
    Returns (verified_roster_sha256, roster_donor_ids, error_reason).
    """
    if not isinstance(roster_obj, Mapping):
        return None, None, "gate30_preregistered_roster must be an object."
    raw_sha = roster_obj.get("roster_sha256")
    if (
        not isinstance(raw_sha, str)
        or len(raw_sha) != 64
        or not all(c in "0123456789abcdef" for c in raw_sha)
    ):
        return None, None, f"gate30_preregistered_roster.roster_sha256 must be lowercase 64-hex, got {raw_sha!r}."
    roster_id = roster_obj.get("roster_id")
    ts_utc = roster_obj.get("preregistration_timestamp_utc")
    ids_raw = roster_obj.get("roster_donor_ids")
    looks = roster_obj.get("planned_analysis_looks")
    locked = roster_obj.get("single_look_fixed_horizon_plan_locked")
    if (
        not isinstance(roster_id, str)
        or not roster_id.strip()
        or not isinstance(ts_utc, str)
        or not ts_utc.strip()
        or not isinstance(ids_raw, list)
        or len(ids_raw) < 9
        or isinstance(looks, bool)
        or not isinstance(looks, int)
        or looks < 1
        or not isinstance(locked, bool)
    ):
        return None, None, "gate30_preregistered_roster missing or malformed required Gate-30 metadata."
    ids_list: List[str] = []
    seen_g30: set[str] = set()
    for did in ids_raw:
        if not isinstance(did, str) or not did.strip() or did != did.strip() or did in seen_g30:
            return None, None, f"gate30_preregistered_roster invalid or duplicate donor_id={did!r}."
        ids_list.append(did)
        seen_g30.add(did)
    per_counts = roster_obj.get("predeclared_per_donor_unit_counts")
    fixed_n = roster_obj.get("predeclared_per_donor_unit_count_n")
    if isinstance(per_counts, Mapping):
        if set(per_counts.keys()) != seen_g30:
            return None, None, "gate30_preregistered_roster.predeclared_per_donor_unit_counts keys must match roster_donor_ids."
        per_donor_map: Dict[str, int] = {}
        for did in ids_list:
            v = per_counts[did]
            if isinstance(v, bool) or not isinstance(v, int) or v <= 0:
                return None, None, f"gate30_preregistered_roster invalid unit count for {did}: {v!r}."
            per_donor_map[did] = int(v)
    elif fixed_n is not None and not isinstance(fixed_n, bool) and isinstance(fixed_n, int) and fixed_n > 0:
        per_donor_map = {did: int(fixed_n) for did in ids_list}
    else:
        return None, None, "gate30_preregistered_roster requires positive predeclared_per_donor_unit_count(s)."
    payload: Dict[str, Any] = {
        "planned_analysis_looks": int(looks),
        "predeclared_per_donor_unit_counts": per_donor_map,
        "preregistration_timestamp_utc": str(ts_utc),
        "roster_donor_ids": ids_list,
        "roster_id": str(roster_id),
        "single_look_fixed_horizon_plan_locked": bool(locked),
    }
    if fixed_n is not None:
        if isinstance(fixed_n, bool) or not isinstance(fixed_n, int) or fixed_n <= 0:
            return None, None, f"gate30_preregistered_roster invalid predeclared_per_donor_unit_count_n={fixed_n!r}."
        payload["predeclared_per_donor_unit_count_n"] = int(fixed_n)
    recomputed = hashlib.sha256(
        json.dumps(payload, sort_keys=True, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    if recomputed != raw_sha:
        return None, None, f"gate30_preregistered_roster.roster_sha256 mismatch: declared={raw_sha!r} != recomputed={recomputed!r}."
    return raw_sha, ids_list, None


def _build_enrollment_roster(donors: List[Dict[str, Any]], extra_excluded: Optional[List[Dict[str, Any]]] = None) -> Dict[str, Any]:
    enrolled = [
        {
            "donor_id": d["donor_id"],
            "hla_dq_haplotype": d["hla_dq_haplotype"],
            "disposition": "INCLUDED_IN_ASSAY",
        }
        for d in donors
    ]
    if extra_excluded:
        enrolled.extend(extra_excluded)
    roster_sha = hashlib.sha256(
        json.dumps(enrolled, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    return {
        "enrollment_roster_sha256": roster_sha,
        "enrolled_donors": enrolled,
    }


def _build_valid_gate32_observation(
    *,
    shield_ifng: float = 80.0,
    on_target_r3_supp: float = 82.0,
    n_low_baseline: int = 0,
) -> Dict[str, Any]:
    donors = []
    for i in range(1, 10):
        dq_i = "DQ2.5" if i % 2 == 0 else "DQ8"
        dr_i = "DR3" if i % 2 == 0 else "DR4"
        if i <= n_low_baseline:
            donors.append(
                _build_donor(
                    i,
                    veh=25.0,
                    unstim=20.0,
                    veh_si=1.25,
                    shield=22.0,
                    s_dq=20.0,
                    s_dr=20.0,
                    s_dp=20.0,
                    pan_ii=20.0,
                    dq=dq_i,
                    dr=dr_i,
                )
            )
        else:
            veh_i = 500.0 + 10.0 * (i % 3)
            sh_i = shield_ifng + 2.0 * (i % 3)
            donors.append(_build_donor(
                i,
                veh=veh_i,
                unstim=25.0,
                shield=sh_i,
                s_dq=max(30.0, sh_i - 15.0),
                s_dr=max(30.0, sh_i - 25.0),
                s_dp=max(30.0, sh_i - 10.0),
                pan_ii=30.0,
                dq=dq_i,
                dr=dr_i,
            ))
    return {
        "part_a_tcr_panel_whole_debris": {
            "debris_source": "STAGE7_B2M_KO_CIITA_KO_WHOLE_SC_ISLET_DEBRIS",
            "control_groups": {
                "on_target_dq25_hip11": {"n_lines_tested": 2, "k_lines_unblocked": 0, "mean_suppression_pct": 88.0},
                "on_target_dq8_insb923_r2": {"n_lines_tested": 2, "k_lines_unblocked": 0, "mean_suppression_pct": 85.0},
                "on_target_dq8_insb923_r3": {"n_lines_tested": 2, "k_lines_unblocked": 0, "mean_suppression_pct": on_target_r3_supp},
                "nontarget_dq_cpep_or_insa": {"n_lines_tested": 2, "k_lines_unblocked": 2, "mean_suppression_pct": 4.0},
                "hla_dr_islet_hip_or_drb4": {"n_lines_tested": 2, "k_lines_unblocked": 2, "mean_suppression_pct": 2.0},
                "hla_dp_islet_proinsulin": {"n_lines_tested": 2, "k_lines_unblocked": 2, "mean_suppression_pct": 1.0},
            },
        },
        "part_b_six_arm_deconvolution": {
            "antigen_format": "WHOLE_DISPERSED_B2M_KO_CIITA_KO_SC_ISLET_DEBRIS",
            "enrollment_roster": _build_enrollment_roster(donors),
            "donors": donors,
        },
    }


def run_gate32_decision_table_self_tests() -> Dict[str, Any]:
    """Run 10 deterministic fail-closed self-tests on evaluate_gate32_debris_recall."""
    # 1. Full pass (apical-driver regime: L95(f) >= 0.70, U95(resid) <= 0.30)
    r_pass = evaluate_gate32_debris_recall(_build_valid_gate32_observation(shield_ifng=80.0))

    # 2. Partial coverage graded cap (realistic ~40% suppression -> HOLD_PARTIAL_EPITOPE_COVERAGE_GRADED_CAP, NEVER ATG!)
    r_partial = evaluate_gate32_debris_recall(_build_valid_gate32_observation(shield_ifng=310.0))

    # 3. Zero blockade despite strong baseline recall -> HOLD_ZERO_WHOLE_DEBRIS_BLOCKADE_NO_CREDIT, NEVER ATG!
    r_zero = evaluate_gate32_debris_recall(_build_valid_gate32_observation(shield_ifng=530.0))

    # 4. PBMC false-clean hazard (4/9 donors fail baseline recall -> only 5 < 6 valid -> HOLD_INSUFFICIENT_BASELINE_RECALL)
    r_low_base = evaluate_gate32_debris_recall(_build_valid_gate32_observation(shield_ifng=80.0, n_low_baseline=4))

    # 5. Part A Register-3 whole-debris failure (< 70%) -> HOLD_ONTARGET_WHOLE_DEBRIS_PROCESSING_INCOMPLETE
    r_r3_fail = evaluate_gate32_debris_recall(_build_valid_gate32_observation(shield_ifng=80.0, on_target_r3_supp=35.0))

    # 6. Synthetic peptide-only antigen format rejected -> HOLD_INVALID_OR_MISSING_INPUT
    obs_syn = _build_valid_gate32_observation()
    obs_syn["part_b_six_arm_deconvolution"]["antigen_format"] = "SYNTHETIC_PEPTIDE_ONLY"
    r_syn = evaluate_gate32_debris_recall(obs_syn)

    # 7. Missing pan-DR L243 arm rejected -> HOLD_INVALID_OR_MISSING_INPUT
    obs_nodr = _build_valid_gate32_observation()
    del obs_nodr["part_b_six_arm_deconvolution"]["donors"][0]["six_arm_ifng_pg_ml"]["cocktail_plus_pan_dr_l243"]
    r_nodr = evaluate_gate32_debris_recall(obs_nodr)

    # 8. Untyped HLA-DR/DP donor rejected -> HOLD_INVALID_OR_MISSING_INPUT
    obs_untyped = _build_valid_gate32_observation()
    obs_untyped["part_b_six_arm_deconvolution"]["donors"][0]["hla_dp_typed"] = False
    r_untyped = evaluate_gate32_debris_recall(obs_untyped)

    # 9. Fewer than 9 rostered donors rejected -> HOLD_INVALID_OR_MISSING_INPUT
    obs_short = _build_valid_gate32_observation()
    obs_short["part_b_six_arm_deconvolution"]["donors"] = obs_short["part_b_six_arm_deconvolution"]["donors"][:8]
    r_short = evaluate_gate32_debris_recall(obs_short)

    # 10. Strict JSON rejects NaN and duplicate keys
    nan_rejected = False
    try:
        load_strict_json_text('{"x": NaN}', "nan_probe")
    except StrictJsonError:
        nan_rejected = True
    dup_rejected = False
    try:
        load_strict_json_text('{"a": 1, "a": 2}', "dup_probe")
    except StrictJsonError:
        dup_rejected = True

    # 11 (R2-MATH-02): Compound attrition (24 enrolled -> 12 included [50%] -> 6 valid [50% of included, 25% of enrolled]) -> HOLD!
    obs_24_12_6 = _build_valid_gate32_observation(shield_ifng=80.0)
    donors_12 = []
    for i in range(1, 13):
        dq_i = "DQ2.5" if i % 2 == 0 else "DQ8"
        dr_i = "DR3" if i % 2 == 0 else "DR4"
        if i <= 6:
            donors_12.append(_build_donor(i, veh=25.0, unstim=20.0, veh_si=1.25, shield=22.0, s_dq=20.0, s_dr=20.0, s_dp=20.0, pan_ii=20.0, dq=dq_i, dr=dr_i))
        else:
            donors_12.append(_build_donor(i, veh=510.0, unstim=25.0, shield=80.0, s_dq=65.0, s_dr=55.0, s_dp=70.0, pan_ii=30.0, dq=dq_i, dr=dr_i))
    extra_12_excl = [
        {"donor_id": f"T1D_DEBRIS_DONOR_{i:02d}", "hla_dq_haplotype": "DQ2.5" if i % 2 == 0 else "DQ8", "disposition": "EXCLUDED_PRE_ASSAY", "exclusion_reason": "insufficient_pbmc_yield"}
        for i in range(13, 25)
    ]
    obs_24_12_6["part_b_six_arm_deconvolution"]["donors"] = donors_12
    obs_24_12_6["part_b_six_arm_deconvolution"]["enrollment_roster"] = _build_enrollment_roster(donors_12, extra_excluded=extra_12_excl)
    r_compound = evaluate_gate32_debris_recall(obs_24_12_6)

    # 12 (R2-MATH-02): Cross-gate Gate-30 pre-registered roster match, disjoint mismatch, tampered SHA, and external-QA label
    obs_g30_ok = _build_valid_gate32_observation(shield_ifng=80.0)
    g30_ids_ok = [d["donor_id"] for d in obs_g30_ok["part_b_six_arm_deconvolution"]["donors"]]
    g30_payload_ok = {
        "planned_analysis_looks": 1,
        "predeclared_per_donor_unit_count_n": 66,
        "predeclared_per_donor_unit_counts": {did: 66 for did in g30_ids_ok},
        "preregistration_timestamp_utc": "2026-11-28T00:00:00Z",
        "roster_donor_ids": g30_ids_ok,
        "roster_id": "ROSTER_SHIELD_T1D_PREREG_V1",
        "single_look_fixed_horizon_plan_locked": True,
    }
    g30_sha_ok = hashlib.sha256(
        json.dumps(g30_payload_ok, sort_keys=True, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    g30_roster_ok = {**g30_payload_ok, "roster_sha256": g30_sha_ok}
    obs_g30_ok["part_b_six_arm_deconvolution"]["gate30_preregistered_roster"] = g30_roster_ok
    r_g30_ok = evaluate_gate32_debris_recall(obs_g30_ok)

    obs_g30_disjoint = _build_valid_gate32_observation(shield_ifng=80.0)
    disjoint_ids = [f"DISJOINT_G30_DONOR_{i:02d}" for i in range(1, 10)]
    g30_payload_disj = {
        **g30_payload_ok,
        "roster_donor_ids": disjoint_ids,
        "predeclared_per_donor_unit_counts": {did: 66 for did in disjoint_ids},
    }
    g30_sha_disj = hashlib.sha256(
        json.dumps(g30_payload_disj, sort_keys=True, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    obs_g30_disjoint["part_b_six_arm_deconvolution"]["gate30_preregistered_roster"] = {**g30_payload_disj, "roster_sha256": g30_sha_disj}
    r_g30_disjoint = evaluate_gate32_debris_recall(obs_g30_disjoint)

    obs_g30_tamper = _build_valid_gate32_observation(shield_ifng=80.0)
    obs_g30_tamper["part_b_six_arm_deconvolution"]["gate30_preregistered_roster"] = {
        **g30_roster_ok,
        "roster_sha256": ("0" if g30_sha_ok[0] != "0" else "1") + g30_sha_ok[1:],
    }
    r_g30_tamper = evaluate_gate32_debris_recall(obs_g30_tamper)

    all_res = [r_pass, r_partial, r_zero, r_low_base, r_r3_fail, r_syn, r_nodr, r_untyped, r_short, r_compound, r_g30_ok, r_g30_disjoint, r_g30_tamper]
    # Exact Clopper-Pearson check: 6/12 unblocked -> U95 = 0.7547 (exact beta.ppf(0.95, 7, 6) = 0.754700; comment fixed under IIP-0068 / DEC-149)
    _, cp_u95_6_12 = clopper_pearson_one_sided_95(6, 12)

    cases = {
        "01_full_apical_pass_authorizes_credit_without_triggering_atg": (
            r_pass["verdict"] == "PASS_DEBRIS_RECALL_FULL_CREDIT"
            and r_pass["exit_code"] == 0
            and r_pass["channel_a_credit_cap_f"] == 1.0
            and r_pass["trackb_retirement_authorized"] is True
            and r_pass["trackb_atg_triggered"] is False
            and r_pass["derived_summary"]["gate30_cohort_pairing_verified"] is False
            and r_pass["derived_summary"]["gate30_cohort_pairing_status"] == "EXTERNAL_QA_PREREQUISITE_NOT_SOFTWARE_VERIFIED"
            and abs(r_pass["derived_summary"]["part_a_panel_unblocked_clopper_pearson_u95"] - round(cp_u95_6_12, 4)) < 1e-6
        ),
        "02_partial_coverage_emits_graded_cap_hold_never_atg_fail": (
            r_partial["verdict"] == "HOLD_PARTIAL_EPITOPE_COVERAGE_GRADED_CAP"
            and r_partial["exit_code"] == 2
            and 0.20 < r_partial["channel_a_credit_cap_f"] < 0.60
            and r_partial["trackb_retirement_authorized"] is False
            and r_partial["trackb_atg_triggered"] is False
        ),
        "03_zero_whole_debris_blockade_zeroes_credit_never_triggers_atg": (
            r_zero["verdict"] == "HOLD_ZERO_WHOLE_DEBRIS_BLOCKADE_NO_CREDIT"
            and r_zero["exit_code"] == 2
            and r_zero["channel_a_credit_cap_f"] == 0.0
            and r_zero["trackb_retirement_authorized"] is False
            and r_zero["trackb_atg_triggered"] is False
        ),
        "04_pbmc_false_clean_low_baseline_recall_emits_hold": (
            r_low_base["verdict"] == "HOLD_INSUFFICIENT_BASELINE_RECALL"
            and r_low_base["exit_code"] == 2
            and r_low_base["channel_a_credit_cap_f"] == 0.0
            and r_low_base["trackb_atg_triggered"] is False
        ),
        "05_part_a_register3_whole_debris_failure_emits_hold": (
            r_r3_fail["verdict"] == "HOLD_ONTARGET_WHOLE_DEBRIS_PROCESSING_INCOMPLETE"
            and r_r3_fail["exit_code"] == 2
            and r_r3_fail["channel_a_credit_cap_f"] == 0.0
        ),
        "06_synthetic_peptide_only_rejected_hold_invalid": (
            r_syn["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT" and r_syn["exit_code"] == 2
        ),
        "07_missing_pan_dr_l243_arm_rejected_hold_invalid": (
            r_nodr["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT" and r_nodr["exit_code"] == 2
        ),
        "08_untyped_hla_dp_donor_rejected_hold_invalid": (
            r_untyped["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT" and r_untyped["exit_code"] == 2
        ),
        "09_fewer_than_9_rostered_donors_rejected_hold_invalid": (
            r_short["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT" and r_short["exit_code"] == 2
        ),
        "10_strict_json_and_universal_zero_atg_trigger_invariant": (
            nan_rejected
            and dup_rejected
            and all(r["trackb_atg_triggered"] is False for r in all_res)
        ),
        "11_r2_math_02_compound_attrition_24_12_6_valid_of_enrolled_25pct_held": (
            r_compound["verdict"] == "HOLD_INSUFFICIENT_BASELINE_RECALL"
            and r_compound["exit_code"] == 2
            and r_compound["trackb_atg_triggered"] is False
            and r_compound["derived_summary"]["part_b_enrolled_donors_total"] == 24
            and r_compound["derived_summary"]["part_b_rostered_donors"] == 12
            and r_compound["derived_summary"]["part_b_valid_baseline_recall_donors"] == 6
            and r_compound["derived_summary"]["part_b_valid_of_enrolled_fraction"] == 0.25
        ),
        "12_r2_math_02_gate30_preregistered_roster_cross_gate_match_and_mismatch": (
            r_g30_ok["verdict"] == "PASS_DEBRIS_RECALL_FULL_CREDIT"
            and r_g30_ok["derived_summary"]["gate30_cohort_pairing_verified"] is True
            and r_g30_ok["derived_summary"]["gate30_cohort_pairing_status"] == "VERIFIED_AGAINST_GATE30_PREREGISTERED_ROSTER"
            and r_g30_ok["derived_summary"]["gate30_roster_sha256"] == g30_sha_ok
            and r_g30_disjoint["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
            and r_g30_tamper["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        ),
    }
    if not all(cases.values()):
        failed = [k for k, v in cases.items() if not v]
        raise RuntimeError(f"Gate 32 self-tests failed: {failed}")
    return {
        "total_cases": len(cases),
        "all_passed": True,
        "universal_trackb_atg_triggered_false_invariant": True,
        "clopper_pearson_u95_6_of_12_example": round(cp_u95_6_12, 4),
        "cases": cases,
    }


def audit_wave5_dr_dp_baseline_and_gy010(repo_root: Path) -> Dict[str, Any]:
    """Audit DR/DP absence in frozen Wave-5 receipts + GY-010 & decision-tree sync."""
    re_dr_dp = re.compile(r"\b(?:HLA-DR|HLA-DP|DRB1|DRB4)\b")
    wave5_files = [
        IIP0042_RECEIPT_REL,
        IIP0044_SUMMARY_REL,
        "data/protocols/iip0042_portfolio_and_trackb_side_contract_v0.8.0.json",
        "docs/GATE-30-PORTFOLIO-AND-TRACKB-CONTINGENCY-PROTOCOL.md",
    ]
    dr_dp_counts: Dict[str, int] = {}
    for rel in wave5_files:
        p = repo_root / rel
        if p.is_file():
            dr_dp_counts[rel] = len(re_dr_dp.findall(p.read_text(encoding="utf-8")))

    gy = load_strict_json_file(repo_root / GRAVEYARD_REL)
    gy10 = next(
        (e for e in gy.get("graveyard_entries", []) if e.get("graveyard_id") == "GRAVEYARD_010_MHC_NULL_INDIRECT_APC_BYSTANDER_BLINDSPOT"),
        None,
    )
    if gy10 is None:
        raise RuntimeError("GRAVEYARD_010 entry missing in idea_graveyard_v0.5.json")
    gy10_blob = json.dumps(gy10, ensure_ascii=False)
    gy10_synced = all(
        tok in gy10_blob
        for tok in ("IIP-0050", "GATE-32", "HLA-DR", "HLA-DP", "33151102", "33841327", "32291282", "27798614", "27920090", "24550292")
    )
    dt = load_strict_json_file(repo_root / DECISION_TREE_REL)
    dt_blk = dt.get(DECISION_TREE_KEY)
    dt_synced = isinstance(dt_blk, dict) and dt_blk.get("gate_id") == GATE_ID and dt_blk.get("contribution_id") == CONTRIBUTION_ID

    return {
        "frozen_wave5_dr_dp_reference_counts": dr_dp_counts,
        "all_frozen_wave5_dr_dp_counts_zero": all(v == 0 for v in dr_dp_counts.values()) and len(dr_dp_counts) == 4,
        "gy010_logit_delta_preserved": gy10.get("evaluator_logit_delta") == -0.25,
        "gy010_severity_preserved": gy10.get("severity_level") == "WARN",
        "gy010_grid_entry_count": len(gy.get("graveyard_entries", [])),
        "offgrid_guardrail_count": len(gy.get("off_grid_molecular_dead_end_guardrails", {}).get("guardrails", [])),
        "gy010_iip0050_addendum_synced": gy10_synced,
        "decision_tree_gate32_block_synced": dt_synced,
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

    grid_2d = compute_exact_2d_coverage_pk_grid(repo_root)
    self_tests = run_gate32_decision_table_self_tests()
    audit = audit_wave5_dr_dp_baseline_and_gy010(repo_root)

    if not (
        audit["all_frozen_wave5_dr_dp_counts_zero"]
        and audit["gy010_logit_delta_preserved"]
        and audit["gy010_iip0050_addendum_synced"]
        and audit["decision_tree_gate32_block_synced"]
    ):
        raise RuntimeError(f"Audit check failed: {audit}")

    return {
        "schema_version": "iip0050_islet_shield_coverage_verification_v0.8.0",
        "contribution_id": CONTRIBUTION_ID,
        "decision_id": DECISION_ID,
        "gate_id": GATE_ID,
        "gate_alias": GATE_ALIAS,
        "generated_date": GENERATED_DATE,
        "live_headline_delta_pp_today": 0.0,
        "zero_lims_touch_and_wave5_pins": {
            "all_pins_matched": True,
            "playbook_sec4120_sha256_matched": True,
            "pins": pin_checks,
        },
        "exact_2pow20_2d_coverage_pk_sensitivity": grid_2d,
        "gate32_decision_table_self_tests": self_tests,
        "wave5_and_graveyard_audit": audit,
        "all_checks_passed": True,
    }


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="IIP-0050 / Gate 32 verifier and debris-recall evaluator")
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--output", type=Path, default=None, help="Write deterministic verification JSON receipt")
    parser.add_argument("--check", action="store_true", help="Verify on-disk receipt matches recomputed output")
    parser.add_argument("--evaluate-debris-assay", type=Path, default=None, help="Evaluate a Stage-0 Gate 32 JSON payload")
    args = parser.parse_args(argv)

    if args.evaluate_debris_assay is not None:
        try:
            obs = load_strict_json_file(args.evaluate_debris_assay)
        except Exception as exc:
            err_out = {
                "gate_id": GATE_ID,
                "gate_alias": GATE_ALIAS,
                "verdict": "HOLD_INVALID_OR_MISSING_INPUT",
                "exit_code": 2,
                "channel_a_credit_cap_f": 0.0,
                "trackb_retirement_authorized": False,
                "trackb_atg_triggered": False,
                "reasons": [f"Strict JSON parse failure: {exc}"],
                "derived_summary": {},
            }
            print(json.dumps(err_out, indent=2, ensure_ascii=False))
            return 2
        res = evaluate_gate32_debris_recall(obs)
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
        try:
            actual_obj = json.loads(actual)
        except Exception as exc:
            print(f"ERROR: Invalid JSON in receipt {target}: {exc}", file=sys.stderr)
            return 1
        if actual != json.dumps(actual_obj, indent=2, ensure_ascii=False) + "\n":
            print(f"ERROR: On-disk receipt {target} fails canonical JSON formatting check", file=sys.stderr)
            return 1

        def _norm_parity_err(obj: dict, label: str) -> dict:
            out = json.loads(json.dumps(obj))
            sec = out.get("exact_2pow20_2d_coverage_pk_sensitivity")
            if not isinstance(sec, dict) or "max_parity_error_vs_iip0042_receipt" not in sec:
                raise ValueError(f"Missing max_parity_error_vs_iip0042_receipt in {label}")
            err = sec["max_parity_error_vs_iip0042_receipt"]
            if isinstance(err, bool) or not isinstance(err, (int, float)) or not math.isfinite(float(err)) or float(err) < 0.0 or float(err) > 1e-12:
                raise ValueError(f"Parity error out of [0, 1e-12] bound in {label}: {err!r}")
            sec["max_parity_error_vs_iip0042_receipt"] = "__PARITY_ERROR_BOUNDED_LE_1E12__"
            return out

        try:
            norm_actual = json.dumps(_norm_parity_err(actual_obj, "on-disk receipt"), indent=2, ensure_ascii=False) + "\n"
            norm_rendered = json.dumps(_norm_parity_err(report, "recomputed report"), indent=2, ensure_ascii=False) + "\n"
        except ValueError as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 1
        if norm_actual != norm_rendered:
            print(f"ERROR: On-disk receipt {target} drifts substantively from recomputed output", file=sys.stderr)
            return 1
        print(
            f"PASS: {target.name} verified (all substantive fields byte-exact; parity_err={report['exact_2pow20_2d_coverage_pk_sensitivity']['max_parity_error_vs_iip0042_receipt']:.2e} <= 1e-12) "
            f"| self_tests={report['gate32_decision_table_self_tests']['total_cases']}/{report['gate32_decision_table_self_tests']['total_cases']}"
        )
        return 0

    print(rendered)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
