#!/usr/bin/env python3
"""
IIP-0085 (DEC-169 / GATE-COMP-6x6-OPEN): Standalone 12-Stage Exact-Rational & Structural Verifier
for the Open80 Class-0 Six-Allele, Six-Route Conditional Open Research Frontier.

Pure Python standard library (Python 3.9+, zero third-party dependencies, zero
`assert` statements, zero bare `except`, zero local host paths).

Explicit verification precision scope (per Round-4 blind audit refinement):
  - Exact rational (`fractions.Fraction`) verification:
      * Two-gate H4_0, H4_1, H4_2 state laws and frozen ceilings (0.950 / 0.960)
      * Strict (phi_inc = 0.50) 3-design modular, 6-home, T5b 4-route, Live O-miR R2,
        and exact WM-PW under full 6x6 routing and whole-mask product pairs
      * Regime 1 (GINS withheld) independent modular and five-home scores only
      * Regime 2 (h3_6_red_factor=0) exact WM-PW under full 6x6 routing and whole-mask
        product pairs, for the supplied laws. Their identity with the independently
        reconstructed zero-transfer laws is not checked.
      * Feasible pairwise-constrained 6-home counterexamples (79.3129% / 79.2183% / 79.3210%)
        preserving all 6 bivariate hurdle projections with zero pair residue
      * Feasible fixed 5-deletion Arm-6->Home-6 witnesses (79.997910% / 79.925850% / 79.998551%)
        preserving all 6 bivariate hurdle projections with zero pair residue
      * All 18/18 pre-/post-clearance comparators and downward-rounded 4dp LBs
      * All 82,215/82,215 protected-6-home fixed k<=4 maximal graphs + 24 rectangle covers
      * 5-route fixed-assignment non-necessity example & literal-4A W6 comparator
      * All 18/18 isolated 5% route outages
  - Floating-point reconstruction (verified within <= 1e-4 pp against receipt):
      * 13-step WS7->T5b->W6 bridge, W1-W6 shared caps, phi=0.25/0.50/0.75,
        frozen c3=0.942, 0.90 log-risk exponent (93.91% of Lead uplift) vs literal 90% uplift,
        true-zero C05d, GY-043 live-80% Open-N/Arm-Z H2 sensitivity, and all 39 combined
        stress independent metrics. Archived stress and adaptive proofs are not replayed.

Usage:
    PYTHONDONTWRITEBYTECODE=1 python3 -B -O scripts/verify_iip0085_open80_class0_six_arm_research_frontier.py
"""

from __future__ import annotations

import argparse
import ast
from collections import Counter, defaultdict
from fractions import Fraction
import itertools as it
import json
import math
from pathlib import Path
import re
import sys
from typing import Any, Callable, Sequence

CONTRIBUTION_ID = "IIP-0085"
DECISION_ID = "DEC-169"
GATE_ID = "GATE-COMP-6x6-OPEN"
Q = Fraction
ROOT = Path(__file__).resolve().parents[1]
DEFAULT_RECEIPT = ROOT / "data" / "extracted" / "iip0085_open80_class0_six_arm_research_frontier_v0.9.1.json"


class VerificationError(RuntimeError):
    """Raised whenever any exact-rational, structural, or governance check fails."""


def popcnt(x: int) -> int:
    return bin(x).count("1")


def req(cond: bool, msg: str) -> None:
    if not cond:
        raise VerificationError(msg)


def prod_q(vals: Sequence[Fraction]) -> Fraction:
    acc = Q(1)
    for v in vals:
        acc *= v
    return acc


def parse_q_str(s: str) -> Fraction:
    req(isinstance(s, str) and len(s) > 0, f"Invalid rational string: {s!r}")
    return Q(s)


def parse_reduced_unit_q(num_s: str, den_s: str, label: str) -> Fraction:
    req(isinstance(num_s, str) and isinstance(den_s, str), f"Non-string fraction on {label}")
    n = int(num_s)
    d = int(den_s)
    req(d > 0 and 0 <= n <= d and math.gcd(n, d) == 1, f"Non-canonical unit rational on {label}: {n}/{d}")
    return Q(n, d)


# ---------------------------------------------------------------------------
# 1. Exact Rational Two-Gate H4 Reconstruction
# ---------------------------------------------------------------------------

def exact_frechet_joint(probs: Sequence[Fraction], phi: Fraction) -> dict[int, Fraction]:
    dist: dict[int, Fraction] = defaultdict(Q)
    for bits in it.product((0, 1), repeat=len(probs)):
        mask = sum(b << i for i, b in enumerate(bits))
        w_ind = prod_q([p if b else (Q(1) - p) for p, b in zip(probs, bits)])
        lo = max([Q(0)] + [p for p, b in zip(probs, bits) if b == 0])
        hi = min([Q(1)] + [p for p, b in zip(probs, bits) if b == 1])
        dist[mask] = (Q(1) - phi) * w_ind + phi * max(Q(0), hi - lo)
    req(sum(dist.values(), Q(0)) == Q(1) and min(dist.values()) >= Q(0), "Invalid Frechet joint mass")
    return dist


def exact_frechet_couple(
    base_dist: dict[int, Fraction],
    u_new: Fraction,
    phi: Fraction,
    event_fn: Callable[[int], bool],
) -> dict[int, Fraction]:
    n0 = max(base_dist.keys()) + 1
    p_e1 = sum((w for m, w in base_dist.items() if event_fn(m)), Q(0))
    p_e0 = Q(1) - p_e1
    p11 = min(p_e1, u_new)
    p10 = p_e1 - p11
    p01 = max(Q(0), u_new - p_e1)
    p00 = p_e0 - p01
    out: dict[int, Fraction] = defaultdict(Q)
    for m, w in base_dist.items():
        if w == 0:
            continue
        out[m] += (Q(1) - phi) * w * (Q(1) - u_new)
        out[m | n0] += (Q(1) - phi) * w * u_new
        if event_fn(m):
            f = w / p_e1 if p_e1 > 0 else Q(0)
            out[m] += phi * p10 * f
            out[m | n0] += phi * p11 * f
        else:
            f = w / p_e0 if p_e0 > 0 else Q(0)
            out[m] += phi * p00 * f
            out[m | n0] += phi * p01 * f
    req(sum(out.values(), Q(0)) == Q(1) and min(out.values()) >= Q(0), "Invalid Frechet couple mass")
    return out


def exact_biv_bern(p1: Fraction, p2: Fraction, phi: Fraction) -> dict[tuple[int, int], Fraction]:
    p11 = (Q(1) - phi) * (p1 * p2) + phi * min(p1, p2)
    d = {(0, 0): Q(1) - p1 - p2 + p11, (1, 0): p1 - p11, (0, 1): p2 - p11, (1, 1): p11}
    req(sum(d.values(), Q(0)) == Q(1) and min(d.values()) >= Q(0), "Invalid bivariate Bernoulli mass")
    return d


def build_exact_two_gate_h4(
    passive_routes: Sequence[tuple[str, str, str]],
    active_routes: Sequence[tuple[str, str, str]],
    *,
    c4_base: Fraction,
    c4_nono2: Fraction,
    phi_pass: Fraction,
    phi_a_vs_p: Fraction,
    phi_act: Fraction = Q(0),
    phi_exec_act: Fraction = Q(0),
    freeze_passive_count: int | None = None,
) -> dict[int, Fraction]:
    pass_q = [(nm, Q(cr), Q(pr)) for nm, cr, pr in passive_routes]
    act_q = [(nm, Q(cr), Q(pr)) for nm, cr, pr in active_routes]
    m_p, m_a = len(pass_q), len(act_q)
    d_pass_shock = exact_frechet_joint([cr / c4_base for _, cr, _ in pass_q], phi_pass)
    pass_cond_mask = ((1 << m_p) - 1) if freeze_passive_count is None else ((1 << freeze_passive_count) - 1)
    m_tot = m_p + m_a
    d_route: dict[int, Fraction] = defaultdict(Q)
    d_route[0] += Q(1) - c4_nono2
    w_hypox = c4_nono2 - c4_base

    if m_a == 1:
        _, ca, pa = act_q[0]
        ua, qa = ca / c4_base, pa / ca
        p_act_b = ua * qa
        d_route[0] += w_hypox * (Q(1) - p_act_b)
        d_route[1 << m_p] += w_hypox * p_act_b
        d_shock_a = exact_frechet_couple(d_pass_shock, ua, phi_a_vs_p, lambda m: (m & pass_cond_mask) != 0)
        all_r = pass_q + act_q
        for smask, sw in d_shock_a.items():
            if sw == 0:
                continue
            conds = [(pr / cr) if (smask >> i & 1) else Q(0) for i, (_, cr, pr) in enumerate(all_r)]
            for rmask in range(1 << m_tot):
                if rmask & (~smask):
                    continue
                w = prod_q([conds[i] if (rmask >> i & 1) else (Q(1) - conds[i]) for i in range(m_tot) if (smask >> i & 1)])
                d_route[rmask] += c4_base * sw * w
    elif m_a == 2:
        _, c1, p1 = act_q[0]
        _, c2, p2 = act_q[1]
        u1, q1 = c1 / c4_base, p1 / c1
        u2, q2 = c2 / c4_base, p2 / c2
        s_biv = exact_biv_bern(u1, u2, phi_act)
        exec_both = exact_biv_bern(q1, q2, phi_exec_act)
        d_shock_a = exact_frechet_couple(d_pass_shock, u1, phi_a_vs_p, lambda m: (m & pass_cond_mask) != 0)
        d_shock_ab = exact_frechet_couple(d_shock_a, u2, phi_act, lambda m: m != 0)
        for (s1, s2), sw in s_biv.items():
            if sw == 0:
                continue
            if s1 == 0 and s2 == 0:
                d_route[0] += w_hypox * sw
            elif s1 == 1 and s2 == 0:
                d_route[0] += w_hypox * sw * (Q(1) - q1)
                d_route[1 << m_p] += w_hypox * sw * q1
            elif s1 == 0 and s2 == 1:
                d_route[0] += w_hypox * sw * (Q(1) - q2)
                d_route[1 << (m_p + 1)] += w_hypox * sw * q2
            else:
                for (r1, r2), ew in exec_both.items():
                    d_route[(r1 << m_p) | (r2 << (m_p + 1))] += w_hypox * sw * ew
        for smask, sw in d_shock_ab.items():
            if sw == 0:
                continue
            pass_conds = [(pr / cr) if (smask >> i & 1) else Q(0) for i, (_, cr, pr) in enumerate(pass_q)]
            s1, s2 = (smask >> m_p) & 1, (smask >> (m_p + 1)) & 1
            if s1 == 0 and s2 == 0:
                act_exec = {(0, 0): Q(1)}
            elif s1 == 1 and s2 == 0:
                act_exec = {(0, 0): Q(1) - q1, (1, 0): q1}
            elif s1 == 0 and s2 == 1:
                act_exec = {(0, 0): Q(1) - q2, (0, 1): q2}
            else:
                act_exec = exec_both
            psmask = smask & ((1 << m_p) - 1)
            for prmask in range(1 << m_p):
                if prmask & (~psmask):
                    continue
                pw = prod_q([pass_conds[i] if (prmask >> i & 1) else (Q(1) - pass_conds[i]) for i in range(m_p) if (psmask >> i & 1)])
                if pw == 0:
                    continue
                for (r1, r2), ew in act_exec.items():
                    if ew == 0:
                        continue
                    d_route[prmask | (r1 << m_p) | (r2 << (m_p + 1))] += c4_base * sw * pw * ew
    else:
        raise VerificationError(f"Unexpected active route count: {m_a}")

    req(sum(d_route.values(), Q(0)) == Q(1) and min(d_route.values()) >= Q(0), "Invalid d_route mass")
    req(Q(1) - d_route[0] <= c4_nono2, "H4_any exceeded frozen c4_u_nonO2 ceiling")
    p_pass_only = Q(1) - sum((w for rm, w in d_route.items() if (rm & ((1 << m_p) - 1)) == 0), Q(0))
    req(p_pass_only <= c4_base, "Passive-only union exceeded frozen c4_u_base ceiling")
    return {m: d_route.get(m, Q(0)) for m in range(1 << m_tot)}


# ---------------------------------------------------------------------------
# 2. Authoritative Stage-Home Map Enforcement & First-Principles Bridge Model
# ---------------------------------------------------------------------------

def resolve_authoritative_homes(
    stage_home_map: dict[str, Any],
    n_routes: int,
    add_6th: bool,
    omir_home: str,
    sixth_cfg: dict[str, Any] | None,
) -> list[str]:
    """Derives the executable home map strictly from stage_home_map; rejects conflicting literal W6/W5 overrides."""
    if sixth_cfg is not None and "home" in sixth_cfg:
        declared = str(sixth_cfg["home"])
        if n_routes == 6 and declared != "4B-iEOG-Open":
            raise VerificationError(
                f"Conflicting literal sixth_arm_cfg.home={declared!r} at W6 (expected authoritative 4B-iEOG-Open or typed initial_t5_home_default)."
            )
        if n_routes == 5 and declared != "R5-VascBed-Open":
            raise VerificationError(
                f"Conflicting literal sixth_arm_cfg.home={declared!r} at W5 (expected authoritative R5-VascBed-Open or typed initial_t5_home_default)."
            )
    if n_routes == 6:
        return list(stage_home_map["W6_6route"])
    if n_routes == 5:
        return list(stage_home_map["W5_5route"])
    if add_6th:
        if omir_home == "R2-Open":
            return list(stage_home_map["live_ws7_omir_r2_comparator"])
        return list(stage_home_map["T5_through_W4_4route"])
    return ["R4-Open", "R3P-Open", "R2-Open", omir_home, "4A-OpenV3"]


def mult_survival_f(ch: dict[str, float]) -> float:
    acc = 1.0
    for f in ch.values():
        acc *= 1.0 - f
    return acc


def apply_reductions_f(base_ch: dict[str, float], red: dict[str, float], scale: float = 1.0) -> float:
    new_ch: dict[str, float] = {}
    for k, f in base_ch.items():
        r = float(red.get(k, 0.0))
        if "irreducible" in k:
            req(r == 0.0, f"Non-zero reduction on irreducible floor {k}: {r}")
        if r == 0.0:
            new_ch[k] = f
        elif r > 0.0:
            new_ch[k] = max(0.0, min(0.999, f * ((1.0 - r) ** scale)))
        else:
            new_ch[k] = max(0.0, min(0.999, f * (1.0 - r * scale)))
    return mult_survival_f(new_ch)


def frechet_joint_f(probs: Sequence[float], phi: float) -> list[float]:
    m = len(probs)
    out = [0.0] * (1 << m)
    for bits in it.product((0, 1), repeat=m):
        mask = sum(b << i for i, b in enumerate(bits))
        w_ind = 1.0
        lo = 0.0
        hi = 1.0
        for p, b in zip(probs, bits):
            if b:
                w_ind *= p
                if p < hi:
                    hi = p
            else:
                w_ind *= 1.0 - p
                if p > lo:
                    lo = p
        out[mask] = (1.0 - phi) * w_ind + phi * max(0.0, hi - lo)
    return out


def biv_bern_f(p1: float, p2: float, phi: float) -> dict[tuple[int, int], float]:
    p11 = (1.0 - phi) * (p1 * p2) + phi * min(p1, p2)
    return {(0, 0): 1.0 - p1 - p2 + p11, (1, 0): p1 - p11, (0, 1): p2 - p11, (1, 1): p11}


def frechet_couple_f(base_vec: Sequence[float], u_new: float, phi: float, event_fn: Callable[[int], bool]) -> list[float]:
    n0 = len(base_vec)
    p_e1 = sum(w for m, w in enumerate(base_vec) if event_fn(m))
    p_e0 = 1.0 - p_e1
    p11 = min(p_e1, u_new)
    p10 = p_e1 - p11
    p01 = max(0.0, u_new - p_e1)
    p00 = p_e0 - p01
    out = [0.0] * (2 * n0)
    for m, w in enumerate(base_vec):
        if w == 0.0:
            continue
        out[m] += (1.0 - phi) * w * (1.0 - u_new)
        out[m | n0] += (1.0 - phi) * w * u_new
        if event_fn(m):
            f = w / p_e1 if p_e1 > 0.0 else 0.0
            out[m] += phi * p10 * f
            out[m | n0] += phi * p11 * f
        else:
            f = w / p_e0 if p_e0 > 0.0 else 0.0
            out[m] += phi * p00 * f
            out[m | n0] += phi * p01 * f
    return out


def projective_count_rank_extend_f(d_prior: Sequence[float], c_outer: float, h_new: float, phi_new: float) -> list[float]:
    u = min(1.0, max(0.0, h_new / c_outer))
    sub = list(d_prior)
    sub[0] = max(0.0, sub[0] - (1.0 - c_outer))
    sub = [x / c_outer for x in sub]
    length = len(sub)
    n0 = int(round(math.log2(length)))
    out = [0.0] * (2 * length)
    remain = u
    for k in range(n0, -1, -1):
        grp = [m for m in range(length) if popcnt(m) == k]
        mass = sum(sub[m] for m in grp)
        if mass <= 0.0:
            continue
        take = min(remain, mass)
        prob_rank = take / mass
        prob_cond = (1.0 - phi_new) * u + phi_new * prob_rank
        for m in grp:
            wm = sub[m]
            if wm > 0.0:
                out[m] = c_outer * wm * (1.0 - prob_cond)
                out[m | length] = c_outer * wm * prob_cond
        remain = max(0.0, remain - take)
    out[0] += 1.0 - c_outer
    return out


def reconstruct_bridge_step_laws(
    base_ch: dict[str, Any],
    hyper: dict[str, Any],
    red: dict[str, Any],
    add_6th: bool,
    sixth_cfg: dict[str, Any] | None,
    phi_inc: float,
    z_h2_strict: bool,
    h4_route_names: Sequence[str],
    d_route_f: Sequence[float],
    routes_by_arm: Sequence[Sequence[str]],
    homes_by_arm: Sequence[str],
    *,
    sixth_arm_override: dict[str, float] | None = None,
    phi_6th_h1_override: float | None = None,
    h3_6_red_factor_override: float | None = None,
) -> tuple[dict[str, float], list[float], list[float], list[float], float, float]:
    c1_u = apply_reductions_f(base_ch["c1_u"], red.get("c1_u", {}))
    s_c1_psc_cond = apply_reductions_f(base_ch["c1_psc_cond"], red.get("c1_psc_cond", {}))
    s_c1_z_cond = apply_reductions_f(base_ch["c1_z_cond"], red.get("c1_z_cond", {}))
    if add_6th:
        red_psc = {k: v for k, v in red.get("c1_u", {}).items() if k != "h1_u_psc_dev_epigenome"}
        red_psc["h1_u_psc_dev_epigenome"] = float(red.get("c1_u_psc_only_epigenome", 0.0))
        c1_u_psc_base = apply_reductions_f(base_ch["c1_u"], red_psc)
    else:
        c1_u_psc_base = c1_u
    c1_psc = min(c1_u_psc_base, c1_u_psc_base * s_c1_psc_cond)
    c1_z = min(c1_u_psc_base, c1_u_psc_base * s_c1_z_cond)

    c2_u = apply_reductions_f(base_ch["c2_u"], red.get("c2_u", {}))
    c2_auto = min(c2_u, c2_u * apply_reductions_f(base_ch["c2_auto_cond"], red.get("c2_auto_cond", {})))
    c2_allo = min(c2_u, c2_u * apply_reductions_f(base_ch["c2_allo_cond"], red.get("c2_allo_cond", {})))
    c3_u = apply_reductions_f(base_ch["c3_u"], red.get("c3_u", {}))

    base_arm_defs = [
        ("D-Open", "psc_auto", c1_psc, c2_auto),
        ("X-Open", "psc_allo", c1_psc, c2_allo),
        ("O-Null", "psc_allo", c1_psc, c2_allo),
        ("O-miR-Open", "psc_allo", c1_psc, c2_allo),
        ("Arm-Z-Open", "ep_z", c1_z, c2_allo),
    ]
    arms = []
    for ak, bcls, c1c, c2c in base_arm_defs:
        h1 = c1c * apply_reductions_f(base_ch["arm_h1"][ak], red.get("arm_h1", {}).get(ak, {}))
        h2 = c2c * apply_reductions_f(base_ch["arm_h2"][ak], red.get("arm_h2", {}).get(ak, {}))
        h3 = c3_u * apply_reductions_f(base_ch["arm_h3"][ak], red.get("arm_h3", {}).get(ak, {}))
        arms.append({"name": ak, "bank_class": bcls, "h1": h1, "h2": h2, "h3": h3})

    phi_6_used = 0.0
    if add_6th:
        req(sixth_cfg is not None, "Missing sixth_arm_cfg")
        c1_6 = c1_u * float(sixth_cfg["c1_6_ratio_of_c1u"])
        h1_6 = c1_6 * float(sixth_cfg["h1_6_within_c1_6"])
        h2_6 = c2_auto * float(sixth_cfg["h2_6_within_class"])
        h3_rf = float(sixth_cfg["h3_6_red_factor"]) if h3_6_red_factor_override is None else float(h3_6_red_factor_override)
        s3_6 = apply_reductions_f(base_ch["arm_h3"]["D-Open"], red.get("arm_h3", {}).get("D-Open", {}), h3_rf)
        h3_6 = c3_u * s3_6
        phi_6_used = float(sixth_cfg["phi_6th_h1"])
        if sixth_arm_override is not None:
            h1_6 = float(sixth_arm_override["h1"])
            h2_6 = float(sixth_arm_override["h2"])
            h3_6 = float(sixth_arm_override["h3"])
            phi_6_used = float(sixth_arm_override["phi_6th_h1"])
        if phi_6th_h1_override is not None:
            phi_6_used = float(phi_6th_h1_override)
        arms.append({"name": "Auto-GINS-Open", "bank_class": "non_psc_6th_auto", "h1": h1_6, "h2": h2_6, "h3": h3_6})

    n = len(arms)
    psc_idx = [0, 1, 2, 3]
    z_idx = 4
    auto_idx = [0, 5] if add_6th else [0]
    allo_nonz_idx = [1, 2, 3]
    h3_nonz_idx = [i for i in range(n) if i != z_idx]

    j1_psc = frechet_joint_f([arms[i]["h1"] / c1_psc for i in psc_idx], phi_inc)
    sh1 = biv_bern_f(c1_psc / c1_u_psc_base, c1_z / c1_u_psc_base, float(hyper["phi_z_h1"]))
    u_z1 = min(1.0, arms[z_idx]["h1"] / c1_z)
    d1_base = [0.0] * 32
    d1_base[0] += 1.0 - c1_u_psc_base
    for (s_p, s_z), ws in sh1.items():
        wt = c1_u_psc_base * ws
        p_iter = list(enumerate(j1_psc)) if s_p else [(0, 1.0)]
        z_iter = [(0, 1.0 - u_z1), (1, u_z1)] if s_z else [(0, 1.0)]
        for mp, wp in p_iter:
            for bz, wz in z_iter:
                d1_base[mp | (bz << 4)] += wt * wp * wz
    d1 = projective_count_rank_extend_f(d1_base, c1_u, arms[5]["h1"], phi_6_used) if add_6th else d1_base

    b2 = biv_bern_f(c2_auto / c2_u, c2_allo / c2_u, float(hyper["phi_c_auto_vs_allo"]))
    j_auto = frechet_joint_f([arms[i]["h2"] / c2_auto for i in auto_idx], phi_inc)
    j_allo_nz = frechet_joint_f([arms[i]["h2"] / c2_allo for i in allo_nonz_idx], phi_inc)
    d2 = [0.0] * (1 << n)
    d2[0] += 1.0 - c2_u
    if z_h2_strict:
        j_allo_z = frechet_couple_f(j_allo_nz, arms[z_idx]["h2"] / c2_allo, float(hyper["phi_z_h2"]), lambda m: m != 0)
        for (ba, bl), wb in b2.items():
            a_iter = list(enumerate(j_auto)) if ba else [(0, 1.0)]
            l_iter = list(enumerate(j_allo_z)) if bl else [(0, 1.0)]
            for ma, wa in a_iter:
                for mlz, wl in l_iter:
                    fm = 0
                    if ba:
                        for k, idx in enumerate(auto_idx):
                            if ma & (1 << k):
                                fm |= 1 << idx
                    if bl:
                        for k, idx in enumerate(allo_nonz_idx):
                            if mlz & (1 << k):
                                fm |= 1 << idx
                        if (mlz >> 3) & 1:
                            fm |= 1 << z_idx
                    d2[fm] += c2_u * wb * wa * wl
    else:
        nonz_h2 = auto_idx + allo_nonz_idx
        nzpos = {idx: k for k, idx in enumerate(nonz_h2)}
        d2_nz = [0.0] * (1 << len(nonz_h2))
        d2_nz[0] += 1.0 - c2_u
        for (ba, bl), wb in b2.items():
            a_iter = list(enumerate(j_auto)) if ba else [(0, 1.0)]
            l_iter = list(enumerate(j_allo_nz)) if bl else [(0, 1.0)]
            for ma, wa in a_iter:
                for ml, wl in l_iter:
                    bm = 0
                    if ba:
                        for k, idx in enumerate(auto_idx):
                            if ma & (1 << k):
                                bm |= 1 << nzpos[idx]
                    if bl:
                        for k, idx in enumerate(allo_nonz_idx):
                            if ml & (1 << k):
                                bm |= 1 << nzpos[idx]
                    d2_nz[bm] += c2_u * wb * wa * wl
        sub2 = [w / c2_u for w in d2_nz]
        sub2[0] = max(0.0, (d2_nz[0] - (1.0 - c2_u)) / c2_u)
        allo_mask = sum(1 << nzpos[idx] for idx in allo_nonz_idx)
        coupled2 = frechet_couple_f(sub2, arms[z_idx]["h2"] / c2_u, float(hyper["phi_z_h2"]), lambda m: (m & allo_mask) != 0)
        n0 = len(nonz_h2)
        for k, w in enumerate(coupled2):
            bm = k & ((1 << n0) - 1)
            bz = (k >> n0) & 1
            fm = bz << z_idx
            for pos_k, idx in enumerate(nonz_h2):
                if bm & (1 << pos_k):
                    fm |= 1 << idx
            d2[fm] += c2_u * w

    j3_nz = frechet_joint_f([arms[i]["h3"] / c3_u for i in h3_nonz_idx], phi_inc)
    inc_pos = h3_nonz_idx.index(1)
    coupled3 = frechet_couple_f(j3_nz, arms[z_idx]["h3"] / c3_u, float(hyper["phi_z_h3"]), lambda m: (m & (1 << inc_pos)) != 0)
    d3 = [0.0] * (1 << n)
    d3[0] += 1.0 - c3_u
    n_nz = len(h3_nonz_idx)
    for k, w in enumerate(coupled3):
        bm = k & ((1 << n_nz) - 1)
        bz = (k >> n_nz) & 1
        fm = bz << z_idx
        for pos_k, idx in enumerate(h3_nonz_idx):
            if bm & (1 << pos_k):
                fm |= 1 << idx
        d3[fm] += c3_u * w

    r_idx = {nm: i for i, nm in enumerate(h4_route_names)}
    d4_mod = [0.0] * (1 << n)
    d4_lock = [0.0] * (1 << n)
    arm_rmasks = [sum(1 << r_idx[rn] for rn in rlist) for rlist in routes_by_arm]
    arm_hbits = [1 << r_idx[hn] for hn in homes_by_arm]
    for rmask, w in enumerate(d_route_f):
        if w == 0.0:
            continue
        mm = 0
        lm = 0
        for ai in range(n):
            if rmask & arm_rmasks[ai]:
                mm |= 1 << ai
            if rmask & arm_hbits[ai]:
                lm |= 1 << ai
        d4_mod[mm] += w
        d4_lock[lm] += w

    ab = [0.0] * (1 << n)
    for m1, w1 in enumerate(d1):
        if w1 != 0.0:
            for m2, w2 in enumerate(d2):
                if w2 != 0.0:
                    ab[m1 & m2] += w1 * w2
    abc = [0.0] * (1 << n)
    for m12, w12 in enumerate(ab):
        if w12 != 0.0:
            for m3, w3 in enumerate(d3):
                if w3 != 0.0:
                    abc[m12 & m3] += w12 * w3
    p_mod = sum(w_abc * w4 for m_abc, w_abc in enumerate(abc) if w_abc != 0.0 for m4, w4 in enumerate(d4_mod) if (m_abc & m4) != 0)
    p_lock = sum(w_abc * w4 for m_abc, w_abc in enumerate(abc) if w_abc != 0.0 for m4, w4 in enumerate(d4_lock) if (m_abc & m4) != 0)
    ceilings = {"c1_u": c1_u, "c1_psc": c1_psc, "c1_z": c1_z, "c2_u": c2_u, "c2_auto": c2_auto, "c2_allo": c2_allo, "c3_u": c3_u}
    return ceilings, d1, d2, d3, p_mod * 100.0, p_lock * 100.0


# ---------------------------------------------------------------------------
# 3. Exact Rational Portfolio, Primal-Dual WM-PW & Counterexample Witnesses
# ---------------------------------------------------------------------------

def exact_independent_intersection_q(
    d1: Sequence[Fraction],
    d2: Sequence[Fraction],
    d3: Sequence[Fraction],
    d4: Sequence[Fraction],
) -> Fraction:
    n_states = len(d1)
    ab = [Q(0)] * n_states
    for m1, w1 in enumerate(d1):
        if w1:
            for m2, w2 in enumerate(d2):
                if w2:
                    ab[m1 & m2] += w1 * w2
    abc = [Q(0)] * n_states
    for m12, w12 in enumerate(ab):
        if w12:
            for m3, w3 in enumerate(d3):
                if w3:
                    abc[m12 & m3] += w12 * w3
    tot = Q(0)
    for m_abc, w_abc in enumerate(abc):
        if w_abc:
            for m4, w4 in enumerate(d4):
                if w4 and (m_abc & m4):
                    tot += w_abc * w4
    return tot


def project_routes_to_arms_q(
    d_route: dict[int, Fraction],
    route_names: Sequence[str],
    allowed_routes_by_arm: Sequence[Sequence[str]],
) -> list[Fraction]:
    r_idx = {nm: i for i, nm in enumerate(route_names)}
    n_arms = len(allowed_routes_by_arm)
    arm_rmasks = [sum(1 << r_idx[rn] for rn in rlist) for rlist in allowed_routes_by_arm]
    out = [Q(0)] * (1 << n_arms)
    for rmask, w in d_route.items():
        if not w:
            continue
        am = 0
        for ai, mask_r in enumerate(arm_rmasks):
            if rmask & mask_r:
                am |= 1 << ai
        out[am] += w
    req(sum(out, Q(0)) == Q(1), "Projected arm H4 mass != 1")
    return out


def verify_compact_unrestricted_primal_dual_q(
    name: str,
    q_vecs: Sequence[Sequence[Fraction]],
    cert: dict[str, Any],
) -> tuple[Fraction, dict[tuple[int, int, int, int], int], int]:
    exp_q = parse_reduced_unit_q(cert["exact_opt_num_str"], cert["exact_opt_den_str"], f"compact_cert[{name}]")
    scale = math.lcm(*(p.denominator for row in q_vecs for p in row))
    req(scale == int(cert["scale_str"]), f"{name}: scale mismatch")
    d = [[int(scale * p) for p in row] for row in q_vecs]
    root = max(range(4), key=lambda i: d[i][0])
    supp = [[i for i in range(1, 63) if row[i]] for row in d[:3]]
    cover = {tuple(int(v) for v in k) for k in cert["cover_pairs"]}

    for a in supp[0]:
        for b in supp[1]:
            if not (a & b):
                continue
            ab = a & b
            for c in supp[2]:
                if (a & c) and (b & c) and not (ab & c):
                    req(
                        (0, 1, a, b) in cover or (0, 2, a, c) in cover or (1, 2, b, c) in cover,
                        f"{name}: uncovered triple ({a},{b},{c}) in dual cover",
                    )
    z = [row[0] for row in q_vecs]
    z_fail_q = z[root] + sum((z[i] * (Q(1) - z[root]) for i in range(4) if i != root), Q(0))
    disj_fail_q = sum(
        (q_vecs[i][a] * q_vecs[j][b] for i, j in it.combinations(range(3), 2) for a in supp[i] for b in supp[j] if (a & b) == 0),
        Q(0),
    )
    cov_fail_q = sum((q_vecs[k[0]][k[2]] * q_vecs[k[1]][k[3]] for k in cover), Q(0))
    dual_lo_q = Q(1) - (z_fail_q + disj_fail_q + cov_fail_q)
    req(dual_lo_q == exp_q, f"{name}: dual_lo_q {dual_lo_q} != expected {exp_q}")

    trip = {(int(r[0]), int(r[1]), int(r[2])): Q(r[3]) for r in cert["primal_triples"]}
    den_trip = math.lcm(*(w.denominator for w in trip.values())) if trip else 1
    units = scale * scale * den_trip
    out: dict[tuple[int, int, int, int], int] = Counter()
    singles: dict[tuple[int, int], int] = Counter()
    tab: dict[tuple[int, int, int, int], int] = Counter()

    def _add(vals: dict[int, int], w_int: int) -> None:
        if w_int == 0:
            return
        req(w_int > 0, f"{name}: negative witness atom {w_int}")
        x = (vals.get(0, 63), vals.get(1, 63), vals.get(2, 63), vals.get(3, 63))
        out[x] += w_int
        for i_k, a_k in enumerate(x):
            singles[(i_k, a_k)] += w_int
            for j_k in range(i_k):
                tab[(j_k, i_k, x[j_k], a_k)] += w_int

    def _free(i_k: int, a_k: int, j_k: int, b_k: int) -> int:
        if j_k < i_k:
            return d[j_k][b_k] * d[i_k][a_k] * den_trip - tab[(j_k, i_k, b_k, a_k)]
        return d[i_k][a_k] * d[j_k][b_k] * den_trip - tab[(i_k, j_k, a_k, b_k)]

    for tr, wq in trip.items():
        _add({0: tr[0], 1: tr[1], 2: tr[2]}, int(wq * den_trip))
    others = [i for i in range(4) if i != root]
    zi = [row[0] for row in d]
    common = min(zi[i] * zi[j] for i, j in it.combinations(others, 2)) * den_trip
    _add({0: 0, 1: 0, 2: 0, 3: 0}, common)
    for i, j in it.combinations(others, 2):
        _add({root: 0, i: 0, j: 0}, zi[i] * zi[j] * den_trip - common)
    for k in (3, 0, 1, 2):
        deficit = singles[(k, 0)] - d[k][0] * scale * den_trip + sum(_free(k, 0, i, a) for i in range(4) if i != k for a in range(63))
        if deficit <= 0:
            continue
        for i, j in it.combinations([u for u in range(3) if u != k], 2):
            for a in range(1, 63):
                if deficit <= 0:
                    break
                if not _free(k, 0, i, a):
                    continue
                for b in range(1, 63):
                    if (a & b) == 0 or (i, j, a, b) in cover:
                        continue
                    w_m = min(deficit, _free(k, 0, i, a), _free(k, 0, j, b), _free(i, a, j, b))
                    if w_m > 0:
                        _add({k: 0, i: a, j: b}, w_m)
                        deficit -= w_m
                        if deficit == 0:
                            break
        req(deficit <= 0, f"{name}: face extension deficit {deficit}")
    for i, j in it.combinations(range(4), 2):
        for a in range(63):
            if not d[i][a]:
                continue
            for b in range(63):
                if not d[j][b]:
                    continue
                _add({i: a, j: b}, _free(i, a, j, b))
    for i in range(4):
        for a in range(63):
            if not d[i][a]:
                continue
            _add({i: a}, d[i][a] * scale * den_trip - singles[(i, a)])
    _add({}, units - sum(out.values()))
    req(sum(out.values()) == units, f"{name}: primal mass != units")
    for i, j in it.combinations(range(4), 2):
        for a in range(64):
            for b in range(64):
                req(_free(i, a, j, b) == 0, f"{name}: nonzero pair residue on ({i},{j},{a},{b})")
    primal_hi_q = Q(sum(w for vec, w in out.items() if (vec[0] & vec[1] & vec[2] & vec[3]) != 0), units)
    req(primal_hi_q == dual_lo_q, f"{name}: primal {primal_hi_q} != dual {dual_lo_q}")
    return dual_lo_q, out, units


def verify_fixed_k4_all_27405(
    design: str,
    q_vecs: Sequence[Sequence[Fraction]],
    r_conv: Sequence[Fraction],
    lo_opt: Fraction,
    proof_obj: dict[str, Any],
) -> tuple[int, int, Fraction]:
    supp = [[a for a, x in enumerate(row) if x and a] for row in q_vecs[:3]]
    nums_bits = (1, 2, 4, 8, 16, 32)

    singleton_bounds: dict[int, Fraction] = {}
    for b_bit in nums_bits:
        wmap = {(int(ih), int(am)): Q(vs) for ih, am, vs in proof_obj["singleton_covers"][str(b_bit)]}
        req(all(v > Q(0) for v in wmap.values()), f"{design}: non-positive singleton cover weight")
        for a in supp[0]:
            w0 = wmap.get((0, a), Q(0))
            for b in supp[1]:
                ab = a & b
                if not ab:
                    continue
                w01 = w0 + wmap.get((1, b), Q(0))
                for c in supp[2]:
                    m = ab & c
                    if m and not (m & ~b_bit):
                        req(w01 + wmap.get((2, c), Q(0)) >= Q(1), f"{design}: singleton cover failed for bit={b_bit}")
        singleton_bounds[b_bit] = sum((q_vecs[ih][am] * v for (ih, am), v in wmap.items()), Q(0))

    prices_b: dict[int, Fraction] = {}
    for b_m in range(1, 63):
        vals = [Q(1)] + [
            sum((q_vecs[i][a] for i in range(3) for a in supp[i] if (a & b_m) and not (a & k_b)), Q(0))
            for k_b in nums_bits if not (b_m & k_b)
        ]
        prices_b[b_m] = min(vals + [singleton_bounds.get(b_m, Q(1))])

    den_f = math.lcm(lo_opt.denominator * 5, *(p.denominator for p in prices_b.values())) * math.lcm(*(x.denominator for x in r_conv))
    u_cost = {(y, b_m): int(den_f * (r_conv[y] * prices_b[b_m])) for y in range(1, 64) for b_m in range(1, 63) if not (b_m & y)}
    thresh_int = int(den_f * (lo_opt - Q(4, 5)))
    off_edges = [(a_b, k_b) for k_b in nums_bits for a_b in nums_bits if a_b != k_b]

    z = [row[0] for row in q_vecs]
    z_max = max(z)
    base_cost = z_max + (sum(z, Q(0)) - z_max) * (Q(1) - z_max) + sum(
        (q_vecs[i][a] * q_vecs[j][b] for i, j in it.combinations(range(3), 2) for a in supp[i] for b in supp[j] if (a & b) == 0),
        Q(0),
    )

    n_screen = 0
    n_exc = 0
    worst_q = Q(1)
    exc_map = proof_obj["rectangle_exception_covers"]
    for om in it.combinations(off_edges, 4):
        n_screen += 1
        inc_map: dict[int, int] = {}
        for a_b, k_b in om:
            inc_map[k_b] = inc_map.get(k_b, 0) | a_b
        pen = 0
        for ncol in range(1, len(inc_map) + 1):
            for sel in it.combinations(inc_map, ncol):
                bm = 63
                for k_b in sel:
                    bm &= inc_map[k_b]
                if bm:
                    pen += u_cost[(sum(sel), bm)]
        if pen <= thresh_int:
            fl_q = lo_opt - Q(pen, den_f)
        else:
            n_exc += 1
            ds_tag = " ".join(f"{a_b.bit_length()}>{k_b.bit_length()}" for a_b, k_b in sorted(om))
            req(ds_tag in exc_map, f"{design}: missing rectangle exception proof for {ds_tag}")
            ex = exc_map[ds_tag]
            src = {a for a, _ in om}
            dest = {k for _, k in om}
            req(set(it.product(src, dest)) == set(om), f"{design}/{ds_tag}: not complete rectangle")
            b_mask, j_mask = sum(src), sum(dest)
            req(b_mask == ex["b_mask"] and j_mask == ex["j_mask"], f"{design}/{ds_tag}: rectangle mask mismatch")
            jp = sum((r_conv[y] for y in range(1, 64) if not (y & ~j_mask)), Q(0))
            cw = {(int(r[0]), int(r[1]), int(r[2]), int(r[3])): Q(r[4]) for r in ex["cover_weights"]}
            req(all(v > Q(0) for v in cw.values()), f"{design}/{ds_tag}: non-positive cover weight")
            for a in supp[0]:
                for b in supp[1]:
                    if not (a & b):
                        continue
                    ab = a & b
                    for c in supp[2]:
                        if not ((a & c) and (b & c)):
                            continue
                        s = ab & c
                        if s & ~b_mask:
                            continue
                        tot_cov = cw.get((0, 1, a, b), Q(0)) + cw.get((0, 2, a, c), Q(0)) + cw.get((1, 2, b, c), Q(0))
                        if s:
                            tot_cov += cw.get((0, 3, a, j_mask), Q(0)) + cw.get((1, 3, b, j_mask), Q(0)) + cw.get((2, 3, c, j_mask), Q(0))
                        req(tot_cov >= Q(1), f"{design}/{ds_tag}: uncovered triple ({a},{b},{c})")
            cov_cost = sum((q_vecs[i][a] * (q_vecs[j][b] if j < 3 else jp) * u for (i, j, a, b), u in cw.items()), Q(0))
            fl_q = Q(1) - base_cost - cov_cost
            exp_fl = parse_reduced_unit_q(ex["floor_num_str"], ex["floor_den_str"], f"exc[{design},{ds_tag}]")
            req(fl_q == exp_fl, f"{design}/{ds_tag}: exception floor mismatch")
        req(5 * fl_q.numerator >= 4 * fl_q.denominator, f"{design}: fixed k<=4 graph fell below 4/5")
        if fl_q < worst_q:
            worst_q = fl_q

    req(n_screen == 27405 and n_exc == proof_obj["joint_cover_exceptions_count"], f"{design}: fixed graph count mismatch")
    exp_w = parse_reduced_unit_q(proof_obj["worst_4_num_str"], proof_obj["worst_4_den_str"], f"worst4[{design}]")
    req(worst_q == exp_w, f"{design}: worst_4 mismatch")
    return n_screen, n_exc, worst_q


def verify_source_hygiene(repo_root: Path) -> dict[str, int]:
    """Verify zero ast.Assert, zero bare except, and zero local host-path leaks across IIP-0085 files."""
    py_paths = [
        repo_root / "scripts" / "verify_iip0085_open80_class0_six_arm_research_frontier.py",
        repo_root / "tests" / "test_iip0085_open80_class0_frontier.py",
    ]
    text_paths = py_paths + [
        repo_root / "docs" / "IIP-0085-OPEN80-CLASS0-SIX-ARM-RESEARCH-FRONTIER.md",
        repo_root / "docs" / "OPEN80-COMP-6X6-AND-READOUT-GUARDS-PROTOCOL.md",
        repo_root / "data" / "extracted" / "iip0085_open80_class0_six_arm_research_frontier_v0.9.1.json",
    ]
    host_pat = re.compile(r"(" + "/" + r"Users/|/" + r"home/|C:\\" + r"Users\\)", re.I)
    py_checked = 0
    for p in py_paths:
        if not p.exists():
            continue
        tree = ast.parse(p.read_text(encoding="utf-8"))
        asserts = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        bare_ex = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.ExceptHandler) and n.type is None]
        req(len(asserts) == 0, f"{p.name}: ast.Assert found at lines {asserts}")
        req(len(bare_ex) == 0, f"{p.name}: bare except found at lines {bare_ex}")
        py_checked += 1
    files_checked = 0
    for p in text_paths:
        if not p.exists():
            continue
        txt = p.read_text(encoding="utf-8")
        req(not host_pat.search(txt), f"{p.name}: local host-path leak detected")
        files_checked += 1
    return {"py_checked": py_checked, "files_checked": files_checked}


# ---------------------------------------------------------------------------
# 4. Main 12-Stage Independent Verification Suite
# ---------------------------------------------------------------------------

def run_verification(
    receipt_path: Path = DEFAULT_RECEIPT,
    repo_root: Path = ROOT,
    *,
    verbose: bool = True,
) -> dict[str, Any]:
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    req(receipt["contribution_id"] == CONTRIBUTION_ID, "Unexpected contribution_id")
    req(receipt["decision_id"] == DECISION_ID, "Unexpected decision_id")
    req(receipt["gate_id"] == GATE_ID, "Unexpected gate_id")
    locks = receipt["epistemic_locks"]
    req(locks["live_wetlab_credit_pp"] == 0.0, "live_wetlab_credit_pp must be 0.0")
    req(locks["active_gy036_gins_credit"] == "HELD_PENDING_GATE_37_GINS", "GY-036 GINS credit must remain held")
    req(locks["fto_clearance_inferred"] is False and locks["release_authorized"] is False, "Governance locks violated")

    def log(msg: str) -> None:
        if verbose:
            print(msg)

    # STAGE 1: Structural Live WS7 Receipt Cross-Check
    ws7_path = repo_root / "data" / "extracted" / "ws7_open80_receipt.json"
    req(ws7_path.exists(), f"Missing live WS7 receipt: {ws7_path}")
    ws7 = json.loads(ws7_path.read_text(encoding="utf-8"))
    e3 = ws7["earned_track2_v2_iip0073_0076"]["conditional_staged_follow_on_5arm"]["scenarios"]["E3_Staged_5Arm_FollowOn_ZD"]
    req(abs(float(e3["phi_0p50"]["modular_pct"]) - 66.8688) < 1e-4, "WS7 E3 phi=0.50 modular mismatch")
    req(abs(float(e3["phi_0p50"]["locked_pct"]) - 64.3318) < 1e-4, "WS7 E3 phi=0.50 locked mismatch")
    req(abs(float(e3["phi_0p25"]["modular_pct"]) - 69.9355) < 1e-4, "WS7 E3 phi=0.25 modular mismatch")
    req(bool(e3["phi_0p50"]["gy036_enforced"]) is True, "WS7 E3 gy036_enforced expected True")
    req(e3["arm_marginals"]["O-miR-Open"]["home"] == "R2-Open", "WS7 live O-miR-Open home expected R2-Open")
    req(abs(float(ws7["design_a_invariance"]["design_a_recomputed_pct"]) - 26.9961) < 1e-4, "WS7 Design A mismatch")
    c_ws7 = e3["ceilings"]
    ws7_cap = Q(str(c_ws7["c1_univ"])) * Q(str(c_ws7["c2_u"])) * Q(str(c_ws7["c3"])) * Q(str(e3["c4_u_nonO2"]))
    req(ws7_cap == Q(79896672, 100000000), f"WS7 cap product mismatch: {ws7_cap}")
    log("[PASS 1/12] Live WS7 receipt parsed (E3=66.8688%/64.3318%, phi=0.25 69.9355%, O-miR R2-Open, gy036_enforced=True, cap=79.896672%).")

    # STAGE 2: Exact Rational Two-Gate H4 Reconstruction
    hp = receipt["h4_two_gate_parameters"]
    c4b, c4n = Q(hp["c4_u_base"]), Q(hp["c4_u_nonO2"])
    pp, pap = Q(hp["phi_passive"]), Q(hp["phi_a_vs_p"])
    pa, pea = Q(hp["phi_act"]), Q(hp["phi_exec_act"])
    h4_0 = build_exact_two_gate_h4([tuple(x) for x in hp["base_3p_routes"]], [tuple(hp["act_4a_route"])], c4_base=c4b, c4_nono2=c4n, phi_pass=pp, phi_a_vs_p=pap)
    h4_1 = build_exact_two_gate_h4([tuple(x) for x in hp["pfc_3p_routes_phi_le_0p28"]] + [tuple(hp["r5_passive_route"])], [tuple(hp["act_4a_route"])], c4_base=c4b, c4_nono2=c4n, phi_pass=pp, phi_a_vs_p=pap, freeze_passive_count=3)
    h4_2 = build_exact_two_gate_h4([tuple(x) for x in hp["pfc_3p_routes_phi_le_0p28"]] + [tuple(hp["r5_passive_route"])], [tuple(hp["act_4a_route"]), tuple(hp["act_4b_route"])], c4_base=c4b, c4_nono2=c4n, phi_pass=pp, phi_a_vs_p=pap, phi_act=pa, phi_exec_act=pea, freeze_passive_count=3)
    req(Q(1) - h4_0[0] == Q(hp["h4_any_H4_0_Base_3P1A_q"]), "H4_0 h4_any mismatch")
    req(Q(1) - h4_1[0] == Q(hp["h4_any_H4_1_Pass_4P1A_q"]), "H4_1 h4_any mismatch")
    req(Q(1) - h4_2[0] == Q(hp["h4_any_H4_2_2Act_4P2A_s3_q"]), "H4_2 h4_any mismatch")
    designs = ("V4_Lead_A20_CLU", "V4_A20Absent_Complement", "V4_MaxResilience_A20_MANF")
    for pname in designs:
        pdr = {int(k): Q(v) for k, v in receipt["portfolios"][pname]["d_route_q"].items()}
        req(all(pdr.get(m, Q(0)) == h4_2[m] for m in range(64)), f"{pname} d_route_q != H4_2")
    log(f"[PASS 2/12] Exact rational two-gate H4_0 ({float(1-h4_0[0])*100:.4f}%), H4_1 ({float(1-h4_1[0])*100:.4f}%), H4_2 ({float(1-h4_2[0])*100:.4f}%) verified.")

    # STAGE 3: 13-Step Bridge + W1-W6 Caps + phi=0.25/0.50/0.75 + Frozen c3=0.942 + 0.90 Exponent vs Literal 90% Uplift
    base_ch = receipt["base_channels_full_T0"]
    hyper = receipt["coupling_hyperparameters"]
    stage_map = receipt["authoritative_stage_home_map"]
    rnames_4 = ["R3P-Open", "R2-Open", "R4-Open", "4A-OpenV3"]
    rnames_5 = ["R3P-Open", "R2-Open", "R4-Open", "R5-VascBed-Open", "4A-OpenV3"]
    rnames_6 = ["R3P-Open", "R2-Open", "R4-Open", "R5-VascBed-Open", "4A-OpenV3", "4B-iEOG-Open"]
    homes_six = list(stage_map["W6_6route"])
    homes_t5b_4r = list(stage_map["T5_through_W4_4route"])
    homes_live_r2 = list(stage_map["live_ws7_omir_r2_comparator"])
    h4_0_f = [float(h4_0[m]) for m in range(16)]
    h4_1_f = [float(h4_1[m]) for m in range(32)]
    h4_2_f = [float(h4_2[m]) for m in range(64)]
    d4_mod_full_q = [Q(0)] * 64
    d4_mod_full_q[0] = h4_2[0]
    d4_mod_full_q[63] = Q(1) - h4_2[0]

    for step in receipt["step_by_step_bridge"]:
        sid = step["step_id"]
        add_6th = bool(step.get("add_6th_nonpsc", False))
        red_s = step.get("reductions", {})
        n_r = int(step["n_routes"])
        rmode = step.get("routes_mode", "post_g48_4r")
        omir_h = step.get("omir_home", "R2-Open")
        homes_by_arm = resolve_authoritative_homes(stage_map, n_r, add_6th, omir_h, step.get("sixth_arm_cfg"))
        if n_r == 4:
            rnames_s, dr_f = rnames_4, h4_0_f
            allo_r = ["R3P-Open", "R2-Open", "4A-OpenV3"] if rmode == "pre_g48_3r_allo" else rnames_4
            routes_by_arm = [rnames_4, allo_r, allo_r, allo_r, allo_r] + ([rnames_4] if add_6th else [])
        elif n_r == 5:
            rnames_s, dr_f = rnames_5, h4_1_f
            routes_by_arm = [rnames_5] * 6
        else:
            rnames_s, dr_f = rnames_6, h4_2_f
            routes_by_arm = [rnames_6] * 6
        ceils, _, _, _, mod_pct, lock_pct = reconstruct_bridge_step_laws(
            base_ch, hyper, red_s, add_6th, step.get("sixth_arm_cfg"),
            0.50, bool(step["z_h2_strict_allo_event"]), rnames_s, dr_f, routes_by_arm, homes_by_arm,
        )
        req(abs(mod_pct - float(step["phi_0p50"]["modular_pct"])) < 1e-4, f"{sid}: modular mismatch")
        req(abs(lock_pct - float(step["phi_0p50"]["locked_pct"])) < 1e-4, f"{sid}: locked mismatch")
        cap_pct = ceils["c1_u"] * ceils["c2_u"] * ceils["c3_u"] * 0.96 * 100.0
        req(abs(ceils["c1_u"] - float(step["ceilings"]["c1_u"])) < 1e-5, f"{sid}: c1_u mismatch")
        req(abs(cap_pct - float(step["ceilings"]["product_of_shared_caps_pct"])) < 1e-3, f"{sid}: cap mismatch")

    r4_ref = receipt["round4_audit_refinements"]
    for dname in designs:
        dobj = receipt["final_three_designs"][dname]
        resolve_authoritative_homes(stage_map, 6, True, "R5-VascBed-Open", dobj["sixth_arm_cfg"])
        for phi_val, pkey in ((0.25, "phi_0p25"), (0.50, "phi_0p50"), (0.75, "phi_0p75")):
            _, d1_f, d2_f, d3_f, mod_p, lock_p = reconstruct_bridge_step_laws(
                base_ch, hyper, dobj["reductions"], True, dobj["sixth_arm_cfg"],
                phi_val, True, rnames_6, h4_2_f, [rnames_6] * 6, homes_six,
            )
            req(abs(mod_p - float(dobj[pkey]["modular_pct"])) < 1e-4, f"{dname} {pkey} mod mismatch")
            req(abs(lock_p - float(dobj[pkey]["six_home_lock_pct"])) < 1e-4, f"{dname} {pkey} lock mismatch")
            if dname == "V4_Lead_A20_CLU" and phi_val in (0.25, 0.50):
                # Regime 1 keeps the six-route law and excludes bit 5. This is
                # distinct from refitting five arms or repeating the WS7 baseline.
                regime = receipt["eligibility_aware_five_regime_comparison"][dname]["regime_1_gins_withheld_gy036_active"]
                reported = (regime["phi_0p25_central"] if phi_val == 0.25 else regime)["modular_pct"]
                if phi_val == 0.25:
                    bars = dobj[pkey]["any_arm_by_hurdle_pct"]
                    req(type(bars) is list and len(bars) == 4 and all(
                        type(val) is float and abs(val - 100*(1.0 - law[0])) < 1e-10
                        for val, law in zip(bars, (d1_f, d2_f, d3_f, h4_2_f))
                    ), "Lead per-hurdle union mismatch")
                matched = math.fsum(
                    p1 * p2 * p3 for i, p1 in enumerate(d1_f)
                    for j, p2 in enumerate(d2_f) for k, p3 in enumerate(d3_f)
                    if i & j & k & 0b011111
                )
                recomputed = 100.0 * (1.0 - h4_2_f[0]) * matched
                tolerance = 5e-11 if phi_val == 0.25 else 5e-7
                req(type(reported) in (float, int) and math.isfinite(reported)
                    and abs(reported - recomputed) <= tolerance, f"Regime 1 {pkey} modular mismatch")
            if phi_val == 0.50:
                lp = receipt["portfolios"][dname]
                for arr_f, arr_q_s, lbl in ((d1_f, lp["d1_h1_q"], "d1"), (d2_f, lp["d2_h2_q"], "d2"), (d3_f, lp["d3_h3_q"], "d3")):
                    req(max(abs(a - float(Q(b))) for a, b in zip(arr_f, arr_q_s)) < 1e-12, f"{dname} {lbl} drift")
        # Verify 0.90 log-risk exponent (93.91% Lead uplift) vs literal 90% absolute uplift
        exp_rec = r4_ref["h3_exponent_vs_literal_90pct_uplift"][dname]
        c3_u = apply_reductions_f(base_ch["c3_u"], dobj["reductions"].get("c3_u", {}))
        h3_0 = c3_u * apply_reductions_f(base_ch["arm_h3"]["D-Open"], dobj["reductions"].get("arm_h3", {}).get("D-Open", {}), 0.0)
        h3_do = c3_u * apply_reductions_f(base_ch["arm_h3"]["D-Open"], dobj["reductions"].get("arm_h3", {}).get("D-Open", {}), 1.0)
        h3_e90 = c3_u * apply_reductions_f(base_ch["arm_h3"]["D-Open"], dobj["reductions"].get("arm_h3", {}).get("D-Open", {}), 0.90)
        share_pct = (h3_e90 - h3_0) / (h3_do - h3_0) * 100.0
        req(abs(share_pct - exp_rec["exponent_0p90_share_of_absolute_uplift_pct"]) < 1e-3, f"{dname}: uplift share mismatch")
        c1_u = apply_reductions_f(base_ch["c1_u"], dobj["reductions"].get("c1_u", {}))
        c2_u = apply_reductions_f(base_ch["c2_u"], dobj["reductions"].get("c2_u", {}))
        c2_auto = min(c2_u, c2_u * apply_reductions_f(base_ch["c2_auto_cond"], dobj["reductions"].get("c2_auto_cond", {})))
        s_cfg = dobj["sixth_arm_cfg"]
        ov_l90 = {
            "h1": c1_u * float(s_cfg["c1_6_ratio_of_c1u"]) * float(s_cfg["h1_6_within_c1_6"]),
            "h2": c2_auto * float(s_cfg["h2_6_within_class"]),
            "h3": h3_0 + 0.90 * (h3_do - h3_0),
            "phi_6th_h1": float(s_cfg["phi_6th_h1"]),
        }
        _, _, _, _, l90_mod, l90_l6 = reconstruct_bridge_step_laws(
            base_ch, hyper, dobj["reductions"], True, s_cfg, 0.50, True, rnames_6, h4_2_f, [rnames_6] * 6, homes_six,
            sixth_arm_override=ov_l90,
        )
        req(abs(l90_mod - exp_rec["literal_90pct_uplift_modular_pct"]) < 1e-4, f"{dname}: literal 90% mod mismatch")
        req(abs(l90_l6 - exp_rec["literal_90pct_uplift_six_home_lock_pct"]) < 1e-4 and l90_l6 >= 80.0, f"{dname}: literal 90% lock mismatch")

    fc3 = receipt["frozen_c3_0p942_lead_research_check"]
    lead_red_fc3 = {k: ({} if k == "c3_u" else v) for k, v in receipt["final_three_designs"]["V4_Lead_A20_CLU"]["reductions"].items()}
    ceils_fc3, _, _, _, fc3_mod, fc3_l6 = reconstruct_bridge_step_laws(
        base_ch, hyper, lead_red_fc3, True, receipt["final_three_designs"]["V4_Lead_A20_CLU"]["sixth_arm_cfg"],
        0.50, True, rnames_6, h4_2_f, [rnames_6] * 6, homes_six,
    )
    req(abs(ceils_fc3["c3_u"] - 0.942) < 1e-9 and abs(fc3_mod - fc3["modular_pct"]) < 1e-4 and abs(fc3_l6 - fc3["six_home_lock_pct"]) < 1e-4, "Frozen c3=0.942 mismatch")
    log("[PASS 3/12] 13/13 bridge + W1-W6 caps + phi=0.25/0.50/0.75 + frozen c3=0.942 + 0.90-exp (93.91% of Lead uplift) vs literal-90% (80.1071% lock) verified.")

    # STAGE 4: 5-Regime Replay + Regime-2 Exact WM-PW + True-Zero C05d + 5-Route Non-Necessity
    d4_mod_5_no6 = [Q(0)] * 64; d4_mod_5_no6[0] = h4_2[0]; d4_mod_5_no6[31] = Q(1) - h4_2[0]
    d4_lock5_no6 = [Q(0)] * 64
    r_idx = {nm: i for i, nm in enumerate(rnames_6)}
    hbits5 = [1 << r_idx[h] for h in homes_six[:5]]
    for rm, w in h4_2.items():
        if not w: continue
        am = 0
        for ai, hb in enumerate(hbits5):
            if rm & hb: am |= 1 << ai
        d4_lock5_no6[am] += w
    c05d_by_d = {s["design"]: s for s in receipt["combined_stresses_39"] if s["case_id"] == "C05d_Combined_08Baseline_12_NoAID_Proportional"}
    for dname in designs:
        lp = receipt["portfolios"][dname]
        er = receipt["eligibility_aware_five_regime_comparison"][dname]
        d1_q, d2_q, d3_q = [Q(x) for x in lp["d1_h1_q"]], [Q(x) for x in lp["d2_h2_q"]], [Q(x) for x in lp["d3_h3_q"]]
        g_mod = exact_independent_intersection_q(d1_q, d2_q, d3_q, d4_mod_5_no6)
        g_l5 = exact_independent_intersection_q(d1_q, d2_q, d3_q, d4_lock5_no6)
        req(g_mod == Q(er["regime_1_gins_withheld_gy036_active"]["modular_q"]) and 5 * g_mod.numerator < 4 * g_mod.denominator, f"{dname} R1 mod mismatch")
        req(g_l5 == Q(er["regime_1_gins_withheld_gy036_active"]["five_home_lock_q"]), f"{dname} R1 lock5 mismatch")
        dobj = receipt["final_three_designs"][dname]
        r2_obj = er["regime_2_gins_eligible_zero_h3_transfer"]
        _, z1_f, z2_f, z3_f, z_mod, z_l6 = reconstruct_bridge_step_laws(
            base_ch, hyper, dobj["reductions"], True, dobj["sixth_arm_cfg"],
            0.50, True, rnames_6, h4_2_f, [rnames_6] * 6, homes_six, h3_6_red_factor_override=0.0,
        )
        req(abs(z_mod - float(r2_obj["modular_pct"])) < 1e-4 and abs(z_l6 - float(r2_obj["six_home_lock_pct"])) < 1e-4 and z_l6 < 80.0, f"{dname} R2 mismatch")
        r2_d1, r2_d2, r2_d3 = [Q(x) for x in r2_obj["d1_h1_q"]], [Q(x) for x in r2_obj["d2_h2_q"]], [Q(x) for x in r2_obj["d3_h3_q"]]
        r2_wm_q, _, _ = verify_compact_unrestricted_primal_dual_q(f"Regime2/{dname}", [r2_d1, r2_d2, r2_d3, d4_mod_full_q], r2_obj["exact_wm_pw_certificate"])
        req(abs(float(r2_wm_q) * 100.0 - float(r2_obj["exact_wm_pw_pct"])) < 1e-5, f"{dname} R2 WM-PW mismatch")
        tz_obj = er["true_zero_transfer_c05d_check"]
        c05d_s = c05d_by_d[dname]
        c05d_dr_f = [float(Q(c05d_s["h4_d_route_q"].get(str(m), "0/1"))) for m in range(64)]
        c05d_c3 = apply_reductions_f(base_ch["c3_u"], c05d_s["reductions"].get("c3_u", {}))
        c05d_s3z = apply_reductions_f(base_ch["arm_h3"]["D-Open"], c05d_s["reductions"].get("arm_h3", {}).get("D-Open", {}), 0.0)
        ov_tz = dict(receipt["pinned_sixth_arm_ref_modes"][c05d_s["sixth_arm_ref_mode"]])
        ov_tz["h3"] = c05d_c3 * c05d_s3z
        _, _, _, _, tz_mod, tz_l6 = reconstruct_bridge_step_laws(
            base_ch, hyper, c05d_s["reductions"], True, c05d_s["sixth_arm_cfg"],
            0.50, True, rnames_6, c05d_dr_f, [rnames_6] * 6, homes_six,
            sixth_arm_override=ov_tz, phi_6th_h1_override=c05d_s["phi_6th_h1_override"],
        )
        req(abs(tz_mod - float(tz_obj["modular_pct"])) < 1e-4 and abs(tz_l6 - float(tz_obj["six_home_lock_pct"])) < 1e-4, f"{dname} true-zero C05d mismatch")
        fr_ex = er["five_route_fixed_assignment_non_necessity_example"]
        ex5_q = exact_independent_intersection_q(d1_q, d2_q, d3_q, project_routes_to_arms_q(h4_2, rnames_6, [[h] for h in fr_ex["homes_arm0_to_arm5"]]))
        req(ex5_q == Q(fr_ex["exact_independent_q"]) and 5 * ex5_q.numerator >= 4 * ex5_q.denominator, f"{dname} 5-route mismatch")
        r2_home_q = exact_independent_intersection_q(d1_q, d2_q, d3_q, project_routes_to_arms_q(h4_2, rnames_6, [[h] for h in homes_live_r2]))
        req(r2_home_q == Q(lp["live_omir_r2_lock50_q"]) and 5 * r2_home_q.numerator < 4 * r2_home_q.denominator, f"{dname} Live R2 mismatch")
    log("[PASS 4/12] 5-regime replay + Regime-2 exact WM-PW + true-zero C05d + 5-route non-necessity verified.")

    # STAGE 5: Stage-Home Conflict Rejection + Literal-4A W6 Comparator + GY-043 Live-80% Open-N/Arm-Z H2 Sensitivity
    conflict_caught = False
    try:
        resolve_authoritative_homes(stage_map, 6, True, "R5-VascBed-Open", {"home": "4A-OpenV3"})
    except VerificationError:
        conflict_caught = True
    req(conflict_caught, "resolve_authoritative_homes failed to reject conflicting literal W6 home='4A-OpenV3'")
    for dname in designs:
        lp = receipt["portfolios"][dname]
        d1_q, d2_q, d3_q = [Q(x) for x in lp["d1_h1_q"]], [Q(x) for x in lp["d2_h2_q"]], [Q(x) for x in lp["d3_h3_q"]]
        l4a = r4_ref["literal_4a_w6_comparison"][dname]
        l4a_q = exact_independent_intersection_q(d1_q, d2_q, d3_q, project_routes_to_arms_q(h4_2, rnames_6, [[h] for h in l4a["homes"]]))
        req(l4a_q == parse_reduced_unit_q(l4a["exact_num_str"], l4a["exact_den_str"], f"lit4a[{dname}]") and 5 * l4a_q.numerator < 4 * l4a_q.denominator, f"{dname} literal 4A mismatch")
        # GY-043 live-80% Open-N/Arm-Z H2 hold
        dobj = receipt["final_three_designs"][dname]
        c2_u = apply_reductions_f(base_ch["c2_u"], dobj["reductions"].get("c2_u", {}))
        c2_allo = min(c2_u, c2_u * apply_reductions_f(base_ch["c2_allo_cond"], dobj["reductions"].get("c2_allo_cond", {})))
        target_s2 = 0.80 / c2_allo
        red_g43 = json.loads(json.dumps(dobj["reductions"]))
        for ak in ("O-Null", "Arm-Z-Open"):
            b_ch = base_ch["arm_h2"][ak]
            k0 = [k for k in b_ch if "irreducible" not in k][0]
            other_s = mult_survival_f(b_ch) / (1.0 - b_ch[k0])
            req_f0 = 1.0 - (target_s2 / other_s)
            red_g43.setdefault("arm_h2", {})[ak] = {k0: 1.0 - (req_f0 / b_ch[k0])}
        _, _, d2_g43, _, g43_mod, g43_l6 = reconstruct_bridge_step_laws(
            base_ch, hyper, red_g43, True, dobj["sixth_arm_cfg"], 0.50, True, rnames_6, h4_2_f, [rnames_6] * 6, homes_six,
        )
        g43_rec = r4_ref["gy043_live_80pct_onull_armz_h2_sensitivity"][dname]
        req(abs(sum(w for m, w in enumerate(d2_g43) if (m >> 2) & 1) - 0.80) < 1e-12, f"{dname} O-Null H2 != 0.80")
        req(abs(sum(w for m, w in enumerate(d2_g43) if (m >> 4) & 1) - 0.80) < 1e-12, f"{dname} Arm-Z H2 != 0.80")
        req(abs(g43_mod - g43_rec["modular_pct"]) < 1e-4 and abs(g43_l6 - g43_rec["six_home_lock_pct"]) < 1e-4 and g43_l6 < 80.0, f"{dname} GY-043 hold mismatch")
    log("[PASS 5/12] Stage-home conflict guard + literal-4A W6 (79.73%/79.63%/79.73%) + GY-043 live-80% H2 hold (79.95%/79.83%/79.96%, deterministic stress cases at stricter coupling (phi_inc = 0.50)) verified.")

    # STAGE 6, 7, 8: Central Exact Primal-Dual WM-PW + Feasible Pairwise 6-Home Counterexamples + Fixed 5-Deletion Witnesses
    for pname in designs:
        lp = receipt["portfolios"][pname]
        d1_q, d2_q, d3_q = [Q(x) for x in lp["d1_h1_q"]], [Q(x) for x in lp["d2_h2_q"]], [Q(x) for x in lp["d3_h3_q"]]
        d4_lock_six = project_routes_to_arms_q(h4_2, rnames_6, [[h] for h in lp["homes_six_home"]])
        d4_lock_t5b = project_routes_to_arms_q(h4_2, rnames_6, [[h] for h in lp["homes_t5b_4route_comparator"]])
        mod_q = exact_independent_intersection_q(d1_q, d2_q, d3_q, d4_mod_full_q)
        l6_q = exact_independent_intersection_q(d1_q, d2_q, d3_q, d4_lock_six)
        lt5b_q = exact_independent_intersection_q(d1_q, d2_q, d3_q, d4_lock_t5b)
        req(abs(float(mod_q) * 100.0 - float(lp["product_mod50_pct"])) < 1e-5, f"{pname} mod mismatch")
        req(abs(float(l6_q) * 100.0 - float(lp["product_lock50_pct"])) < 1e-5 and 5 * l6_q.numerator >= 4 * l6_q.denominator, f"{pname} 6-home lock mismatch")
        req(abs(float(lt5b_q) * 100.0 - float(lp["t5b_4route_lock50_pct"])) < 1e-5 and 5 * lt5b_q.numerator < 4 * lt5b_q.denominator, f"{pname} T5b lock mismatch")
        opt_q, out_w, units = verify_compact_unrestricted_primal_dual_q(pname, [d1_q, d2_q, d3_q, d4_mod_full_q], lp["unrestricted_exact_compact_dual_and_primal"])
        req(opt_q == Q(lp["wm_pw_exact_q"]) and 5 * opt_q.numerator >= 4 * opt_q.denominator, f"{pname} compact opt mismatch")

        # STAGE 7: Pairwise-constrained 6-home feasible counterexample (proportional split preserves all 6 bivariate products)
        r_conv_q = [Q(x) for x in lp["d4_lock_six_home_q"]]
        req(r_conv_q == d4_lock_six, f"{pname} r_conv != d4_lock_six")
        h4_any_q = Q(1) - r_conv_q[0]
        surv_by_x = {xm: sum((r_conv_q[y] for y in range(1, 64) if (xm & y) != 0), Q(0)) / h4_any_q for xm in range(64)}
        pw6_q = sum((Q(w_int, units) * surv_by_x[a & b & c] for (a, b, c, y4), w_int in out_w.items() if y4 == 63), Q(0))
        pw6_rec = r4_ref["pairwise_constrained_six_home_counterexamples"][pname]
        req(pw6_q == parse_reduced_unit_q(pw6_rec["exact_num_str"], pw6_rec["exact_den_str"], f"pw6[{pname}]") and 5 * pw6_q.numerator < 4 * pw6_q.denominator, f"{pname} pw6 counterexample mismatch")

        # STAGE 8: Exact feasible fixed 5-deletion Arm-6->Home-6 witness via nonnegative 1/3125 swap
        p_no4b = sum((r_conv_q[y] for y in range(1, 64) if (y & 32) == 0), Q(0))
        p_with4b = sum((r_conv_q[y] for y in range(1, 64) if (y & 32) != 0), Q(0))
        delta = Q(1, 3125)
        req(Q(out_w[(32, 63, 0, 63)], units) * (p_no4b / h4_any_q) >= delta, f"{pname}: k5 swap mass1 insufficient")
        req(Q(out_w[(63, 63, 63, 63)], units) * (p_no4b / h4_any_q) >= delta, f"{pname}: k5 swap mass2 insufficient")
        req(Q(out_w[(63, 63, 0, 63)], units) * (p_with4b / h4_any_q) >= delta, f"{pname}: k5 swap mass3 insufficient")
        req(Q(out_w[(32, 63, 63, 63)], units) * (p_with4b / h4_any_q) >= delta, f"{pname}: k5 swap mass4 insufficient")
        base_k5 = Q(0)
        for (a, b, c, y4), w_int in out_w.items():
            if y4 != 63: continue
            x = a & b & c
            if not x: continue
            wq = Q(w_int, units)
            base_k5 += wq if (x & 31) else wq * (p_with4b / h4_any_q)
        k5_q = base_k5 - delta
        k5_rec = r4_ref["fixed_five_deletion_arm6_home6_witnesses"][pname]
        req(k5_q == parse_reduced_unit_q(k5_rec["exact_num_str"], k5_rec["exact_den_str"], f"k5[{pname}]") and 5 * k5_q.numerator < 4 * k5_q.denominator, f"{pname} k5 witness mismatch")
    log("[PASS 6/12] Strict rational metrics + exact WM-PW under full 6x6 routing and whole-mask product pairs (0 residue across 24,576 cells/design) verified.")
    log("[PASS 7/12] Exact feasible pairwise-constrained 6-home counterexamples verified (79.3129% / 79.2183% / 79.3210% < 4/5; 0 pair residue).")
    log("[PASS 8/12] Exact feasible fixed 5-deletion Arm-6->Home-6 witnesses verified (79.997910% / 79.925850% / 79.998551% < 4/5; 0 pair residue).")

    # STAGE 9: All 18/18 Pre- vs Post-Clearance Eligibility Comparators
    comp_checked = 0
    for pname, comps in receipt["pre_vs_post_clearance_comparators"].items():
        lp = receipt["portfolios"][pname]
        d1_q, d2_q, d3_q = [Q(x) for x in lp["d1_h1_q"]], [Q(x) for x in lp["d2_h2_q"]], [Q(x) for x in lp["d3_h3_q"]]
        wm_opt_q = Q(lp["wm_pw_exact_q"])
        for cname, cobj in comps.items():
            d4_eff = project_routes_to_arms_q(h4_2, rnames_6, cobj["allowed_routes_by_arm"])
            ind_q = exact_independent_intersection_q(d1_q, d2_q, d3_q, d4_eff)
            req(ind_q == Q(cobj["independent_product_q"]), f"{pname}/{cname}: indep mismatch")
            nonfull_q = sum((d4_eff[m] for m in range(1, 63)), Q(0))
            req(nonfull_q == Q(cobj["nonfull_route_mass_q"]), f"{pname}/{cname}: nonfull mismatch")
            lb_q = wm_opt_q - nonfull_q
            req(lb_q == Q(cobj["guaranteed_wm_pw_lower_bound_q"]), f"{pname}/{cname}: LB mismatch")
            fl_4dp = (lb_q.numerator * 1000000) // lb_q.denominator
            req(f"{fl_4dp // 10000}.{fl_4dp % 10000:04d}" == cobj["guaranteed_wm_pw_lower_bound_floor_4dp_pct"], f"{pname}/{cname}: floor_4dp mismatch")
            comp_checked += 1
    log(f"[PASS 9/12] All {comp_checked}/18 pre-/post-clearance comparators + downward-rounded 4dp LBs (>=80.3488% / 80.2721% / 80.3550%) verified.")

    # STAGE 10: All 82,215/82,215 Protected-6-Home Fixed k<=4 Maximal Graphs + 24 Exact Rectangle Covers
    tot_g = tot_exc = 0
    for pname in designs:
        lp = receipt["portfolios"][pname]
        d1_q, d2_q, d3_q = [Q(x) for x in lp["d1_h1_q"]], [Q(x) for x in lp["d2_h2_q"]], [Q(x) for x in lp["d3_h3_q"]]
        r_conv = [Q(x) for x in lp["d4_lock_six_home_q"]]
        ng, ne, _ = verify_fixed_k4_all_27405(pname, [d1_q, d2_q, d3_q, d4_mod_full_q], r_conv, Q(lp["wm_pw_exact_q"]), receipt["fixed_k_le_4_complete_proofs"][pname])
        tot_g += ng; tot_exc += ne
    log(f"[PASS 10/12] All {tot_g}/{tot_g} protected-6-home fixed k<=4 maximal graphs + all {tot_exc} exact rectangle exceptions certified >= 4/5.")

    # STAGE 11: All 39 Combined Stresses Reconstructed from Raw Specs + All 18 Exact Rational Outages
    ref_modes = receipt["pinned_sixth_arm_ref_modes"]
    slist = receipt["combined_stresses_39"]
    req(len(slist) == 39, f"Expected 39 combined stresses, got {len(slist)}")
    c_three = c_l6_miss = c_wm_miss = c_t5b_miss = c_r2_miss = c_c05_l6_miss = 0
    for srow in slist:
        dk, cid = srow["design"], srow["case_id"]
        dr_q = {m: Q(srow["h4_d_route_q"].get(str(m), "0/1")) for m in range(64)}
        dr_f = [float(dr_q[m]) for m in range(64)]
        rmode = srow["sixth_arm_ref_mode"]
        ov6 = ref_modes[rmode] if rmode != "none" else None
        _, d1_f, d2_f, d3_f, mod_p, l6_p = reconstruct_bridge_step_laws(
            base_ch, hyper, srow["reductions"], True, srow["sixth_arm_cfg"],
            0.50, True, rnames_6, dr_f, [rnames_6] * 6, homes_six,
            sixth_arm_override=ov6, phi_6th_h1_override=srow["phi_6th_h1_override"],
        )
        _, _, _, _, _, lt5b_p = reconstruct_bridge_step_laws(
            base_ch, hyper, srow["reductions"], True, srow["sixth_arm_cfg"],
            0.50, True, rnames_6, dr_f, [rnames_6] * 6, homes_t5b_4r,
            sixth_arm_override=ov6, phi_6th_h1_override=srow["phi_6th_h1_override"],
        )
        _, _, _, _, _, lr2_p = reconstruct_bridge_step_laws(
            base_ch, hyper, srow["reductions"], True, srow["sixth_arm_cfg"],
            0.50, True, rnames_6, dr_f, [rnames_6] * 6, homes_live_r2,
            sixth_arm_override=ov6, phi_6th_h1_override=srow["phi_6th_h1_override"],
        )
        wm_q = parse_reduced_unit_q(srow["wm_pw_exact_opt_num_str"], srow["wm_pw_exact_opt_den_str"], f"stress_wm[{dk},{cid}]")
        em = srow["exact_metrics"]
        req(abs(mod_p - em["product_mod50_pct"]) < 1e-4, f"{dk}/{cid} mod mismatch")
        req(abs(l6_p - em["product_lock50_pct"]) < 1e-4, f"{dk}/{cid} lock6 mismatch")
        req(abs(lt5b_p - em["t5b_4route_lock50_pct"]) < 1e-4, f"{dk}/{cid} t5b mismatch")
        req(abs(lr2_p - em["live_omir_r2_lock50_pct"]) < 1e-4, f"{dk}/{cid} r2 mismatch")
        req(abs(float(wm_q) * 100.0 - em["robust_wm_pw_mod50_pct"]) < 1e-5, f"{dk}/{cid} wm mismatch")
        cl_m = mod_p >= 80.0
        cl_l6 = l6_p >= 80.0
        cl_t5b = lt5b_p >= 80.0
        cl_r2 = lr2_p >= 80.0
        cl_wm = 5 * wm_q.numerator >= 4 * wm_q.denominator
        if cl_m and cl_l6 and cl_wm: c_three += 1
        if not cl_l6: c_l6_miss += 1
        if not cl_wm: c_wm_miss += 1
        if not cl_t5b: c_t5b_miss += 1
        if not cl_r2: c_r2_miss += 1
        if cid.startswith("C05") and not cl_l6: c_c05_l6_miss += 1
    req(c_three == 2 and c_l6_miss == 37 and c_wm_miss == 26 and c_t5b_miss == 39 and c_r2_miss == 39 and c_c05_l6_miss == 12,
        f"39-stress tally mismatch: {c_three}/{c_l6_miss}/{c_wm_miss}/{c_t5b_miss}/{c_r2_miss}/{c_c05_l6_miss}")

    orows = receipt["isolated_outages_18"]
    req(len(orows) == 18, f"Expected 18 outages, got {len(orows)}")
    for r in orows:
        pname, rname = r["design"], r["route_name"]
        lp = receipt["portfolios"][pname]
        d1_q, d2_q, d3_q = [Q(x) for x in lp["d1_h1_q"]], [Q(x) for x in lp["d2_h2_q"]], [Q(x) for x in lp["d3_h3_q"]]
        rbit = 1 << rnames_6.index(rname)
        q_out = Q(1, 20)
        dr_out: dict[int, Fraction] = defaultdict(Q)
        for rm, w in h4_2.items():
            if not w: continue
            if rm & rbit:
                dr_out[rm] += w * (Q(1) - q_out)
                dr_out[rm & (~rbit)] += w * q_out
            else:
                dr_out[rm] += w
        lock_out_q = exact_independent_intersection_q(d1_q, d2_q, d3_q, project_routes_to_arms_q(dr_out, rnames_6, [[h] for h in homes_six]))
        exp_out_q = parse_reduced_unit_q(r["five_pct_lock_num_str"], r["five_pct_lock_den_str"], f"outage[{pname},{rname}]")
        req(lock_out_q == exp_out_q, f"Outage {pname}/{rname} exact lock mismatch")
        clears = 5 * lock_out_q.numerator >= 4 * lock_out_q.denominator
        req(str(clears) == r["five_pct_lock_clears_80_exact"], f"Outage {pname}/{rname} clears flag mismatch")
        if rname == "4B-iEOG-Open":
            req(not clears, f"Expected 4B 5% outage < 4/5 on {pname}")
    log("[PASS 11/12] Independent scores for 39 deterministic stress cases at stricter coupling (phi_inc = 0.50) reconstructed (2/39 reported 3-way, 37/39 6-home miss, 12/12 C05 miss) & all 18/18 exact outages verified.")

    # STAGE 12: Zero-Assert, Zero-Bare-Except & Zero-Host-Path Hygiene Self-Check
    hygiene = verify_source_hygiene(repo_root)
    log(f"[PASS 12/12] Hygiene clean (py_checked={hygiene['py_checked']}, files_checked={hygiene['files_checked']}, zero ast.Assert, zero bare except, zero host paths).")
    log("ALL 12/12 IIP-0085 INDEPENDENT VERIFICATION CHECKS PASSED.")
    return {
        "contribution_id": CONTRIBUTION_ID,
        "decision_id": DECISION_ID,
        "gate_id": GATE_ID,
        "stages_passed": 12,
        "fixed_k4_graphs_certified": tot_g,
        "fixed_k4_exceptions_certified": tot_exc,
        "stresses_verified": len(slist),
        "outages_verified": len(orows),
        "hygiene": hygiene,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="IIP-0085 / DEC-169 / GATE-COMP-6x6-OPEN 12-stage verifier")
    parser.add_argument("--receipt", type=Path, default=DEFAULT_RECEIPT)
    parser.add_argument("--repo-root", type=Path, default=ROOT)
    parser.add_argument("--quiet", action="store_true")
    args = parser.parse_args()
    run_verification(args.receipt, args.repo_root, verbose=not args.quiet)
    return 0


if __name__ == "__main__":
    sys.exit(main())
