#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Pytest integration suite for Wave-7 CellGemma-Islet (IIP-0062 to IIP-0065 / GATE-40 to GATE-43)."""

from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def _load_wave7_module():
    here = Path(__file__).resolve().parent
    cand = here / "verify_wave7_cellgemma_2p24_rebase.py"
    if not cand.is_file():
        cand = ROOT / "scripts" / "verify_wave7_cellgemma_2p24_rebase.py"
    spec = importlib.util.spec_from_file_location("verify_wave7_cellgemma_2p24_rebase", cand)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod, cand


def test_wave7_rebase_verifier_cli_and_optimized_mode():
    import os
    _, script_path = _load_wave7_module()
    w6_path = ROOT / "data" / "protocols" / "wave6_master_contract.json"
    env_root = os.environ.get("OPENISLET_REPO_ROOT")
    if not w6_path.is_file() and env_root:
        cand_w6 = Path(env_root) / "data" / "protocols" / "wave6_master_contract.json"
        if cand_w6.is_file():
            w6_path = cand_w6
    extra_args = ["--wave6-contract", str(w6_path)] if w6_path.is_file() else []
    for flags in (["-W", "error", "-B"], ["-W", "error", "-O", "-B"]):
        res = subprocess.run(
            [sys.executable, *flags, str(script_path), *extra_args, "--check", "--json"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert res.returncode == 0, f"CLI failed ({flags}): {res.stderr}\n{res.stdout}"
        data = json.loads(res.stdout)
        assert data["status"] == "PASS"
        if w6_path.is_file():
            assert data["portable_payload_sha256"] == "fa7be2f561f0fbce2b5ba15a54510a7037e5d1c3db69cb9a04b7c47f01cf8908"
        assert data["iip_ids"] == ["IIP-0062", "IIP-0063", "IIP-0064", "IIP-0065"]
        assert data["gate_ids"] == ["GATE-40", "GATE-41", "GATE-42", "GATE-43"]
        assert data["wave6_6arm_baseline_modular_pct"] == 71.7864
        assert data["wave7_6arm_central_modular_pct"] == 73.5239
        assert data["wave7_6arm_central_locked_pct"] == 72.4180
        assert data["wave7_6arm_central_ceiling_pct"] == 76.7345
        assert data["wave7_6arm_ceil_lift_band_modular_pct"] == [72.9751, 74.0671]
        assert data["wave7_6arm_h2_ceil_held_central_modular_pct"] == 73.3177
        assert data["wave7_6arm_fixed_ceil_band_modular_pct"] == [71.9194, 72.0879]
        assert data["wave7_192state_prelab_avg_central_modular_pct"] == 64.4372
        assert data["wave7_192state_c_foundry_conditional_band_central_pct"] == [64.1368, 64.2480]
        assert data["c3_base_lifted_central_iip0064"] == 0.948573
        assert data["design_a_physical_coated_route_modular_leak_pp"] == 0.0
        assert data["non_whitelisted_product_coated_route_modular_leak_pp"] == 0.0
        assert data["uncoated_xdz_spillover_pp"] == 0.0
        assert data["uncoated_b_r1_spillover_pp"] == 0.0
        assert data["uncoated_r1_and_r4_drift_pp"] == 0.0
        assert data["gate_self_tests"]["passed"] == 802
        assert data["gate_self_tests"]["total"] == 802
        assert data["gate_self_tests"]["gates"] == ["GATE-40", "GATE-41", "GATE-42", "GATE-43"]


def test_wave7_652_gate_self_tests_and_zero_spillover_firewall():
    mod, _ = _load_wave7_module()
    gt = mod.run_wave7_gate_self_tests()
    assert gt["passed"] == 802 and gt["total"] == 802
    cw = mod.build_wave7_crosswalk()
    p25 = cw["primary_6arm_2p24_rebased"]["phi_0p25_central"]
    base = p25["WAVE6_6ARM_BASELINE"]
    for key, row in p25.items():
        if key == "WAVE6_6ARM_BASELINE":
            continue
        assert row["design_a_firewall_verified"] is True
        assert row["design_a_only_coated_route_modular_mass_pp"] == 0.0
        assert row["non_eligible_product_coated_route_modular_leak_pp"] == 0.0
        assert abs(row["design_a_standalone_exact"] - base["design_a_standalone_exact"]) <= 1e-12
        for h in range(4):
            assert abs(row["design_a_4_marginals_exact"][h] - base["design_a_4_marginals_exact"][h]) <= 1e-12
        for c in range(4):
            assert abs(row["design_a_d_h2_joint_4cell_exact"][c] - base["design_a_d_h2_joint_4cell_exact"][c]) <= 1e-12
        if key.startswith(("IIP0062_", "IIP0063_")):
            assert row["uncoated_xdz_spillover_pp"] == 0.0
            assert row["uncoated_b_r1_spillover_pp"] == 0.0
            assert row["uncoated_r1_and_r4_drift_pp"] == 0.0


def test_wave7_ordering_monotone_192state_and_single_pair_decomposition():
    mod, _ = _load_wave7_module()
    cw = mod.build_wave7_crosswalk()
    p25 = cw["primary_6arm_2p24_rebased"]["phi_0p25_central"]
    b = p25["WAVE6_6ARM_BASELINE"]["modular_exact"]
    low = p25["COMBINED_ABC_OMEGA_0P50_CEIL_LIFT_LOW"]["modular_exact"]
    cent = p25["COMBINED_ABC_OMEGA_0P50_CEIL_LIFT_CENTRAL"]["modular_exact"]
    high = p25["COMBINED_ABC_OMEGA_0P50_CEIL_LIFT_HIGH"]["modular_exact"]
    fix_hi = p25["COMBINED_ABC_OMEGA_0P50_FIXED_CEIL_HIGH"]["modular_exact"]
    h2_held = cw["audit_sensitivities"]["h2_ceiling_held_diagnostic"]["COMBINED_ABC_CENTRAL"]["modular_exact"]
    assert b < fix_hi < low < h2_held < cent < high < 75.0
    # Verify single-coated-pair monotonicity (Both > Y/R3P-only > B/R2-only)
    sp = cw["audit_sensitivities"]["single_coated_pair_decomposition"]
    for sc in ("IIP0062_A", "IIP0063_B", "COMBINED_AB"):
        assert sp[sc]["both_y_r3p_and_b_r2"]["modular_exact"] > sp[sc]["y_r3p_coated_only"]["modular_exact"] > sp[sc]["b_r2_coated_only"]["modular_exact"]
    # Verify Draft D (IIP-0065) stays strictly +0.00 pp
    d_row = p25["IIP0065_D_GUARDRAILS_PILOTS"]
    assert abs(d_row["delta_modular_vs_wave6_exact_pp"]) <= 1e-12
    assert abs(d_row["delta_locked_vs_wave6_exact_pp"]) <= 1e-12
    # Verify exact 192-state pre-wet-lab scenario average + Foundry-conditional bounds
    ev = cw["audit_sensitivities"]["exact_192state_prelab_scenario_average"]
    assert ev["Conservative"]["wave6_24state_modular_pct"] == 61.9345
    assert ev["Central"]["wave6_24state_modular_pct"] == 63.4731
    assert ev["Upper"]["wave6_24state_modular_pct"] == 65.1636
    assert cw["headline_summary"]["c_to_coated_h3_spillover_pp"] == 0.0
    assert ev["Central"]["foundry_conditional_c_full_only_modular_pct"] == 64.1368
    assert ev["Central"]["foundry_conditional_c_partial_or_full_modular_pct"] == 64.2480
    assert ev["Central"]["wave7_192state_exact_modular_pct"] == 64.4372
    assert cw["headroom_compression_factors"]["c3_base_lifted_central_iip0064"] == 0.948573
    # Verify omega_H4 & Design B TYK2 discount monotonicity
    om = cw["audit_sensitivities"]["omega_h4_overlap_sweep"]["phi_0p25_central"]
    assert om["omega_0p0_CENTRAL"]["modular_exact"] > om["omega_0p5_CENTRAL"]["modular_exact"] > om["omega_1p0_CENTRAL"]["modular_exact"]
    bd = cw["audit_sensitivities"]["design_b_tyk2_discount_sweep"]
    assert bd["discount_0pct_B2_base_WT_TYK2_CENTRAL"]["modular_exact"] > bd["discount_50pct_partial_overlap_CENTRAL"]["modular_exact"] > bd["discount_100pct_full_redundancy_CENTRAL"]["modular_exact"]


def _with_z(mod, five, cap, z, target):
    conditional = [p / cap for p in five]
    conditional[0] -= (1 - cap) / cap
    six = [cap * p for p in mod.frechet_couple(conditional, z / cap, 0.8, target)]
    six[0] += 1 - cap
    return six


def _central_h2_h4(mod, gate40, gate41):
    """Reconstruct the two exposure laws independently of the reported cap fields."""
    p = mod._tier_params("CENTRAL")
    h2 = _with_z(mod, mod.build_h2_5arm(.78, .80, .83, .85, .92)[0], .95, .83, lambda m: bool(m & 15))
    h2 = mod.couple_coated_overlay_2arm(
        h2, 1, 3, gate41 * p["db_b2"], gate41 * p["db_y2"], gate41 * p["db_c2u"], .25, 6
    )
    # R1 is shared by A and X, R4 by D and Z. Route draws are conditionally
    # independent given the three availability indicators for pouch, R3P and R4.
    availability = mod.frechet_couple(mod.frechet_joint([85 / 95, 85 / 95], .25), 87 / 95, .30, bool)
    h4 = [0.] * 64
    h4[0] = .05
    for states, weight in enumerate(availability):
        q = [69 / 85 if states & 1 else 0., 70 / 85 if states & 1 else 0.,
             72 / 85 if states & 2 else 0., 80 / 87 if states & 4 else 0.]
        for routes, mass in enumerate(mod.frechet_joint(q, 0.)):
            mask = sum(bit for i, bit in enumerate((5, 2, 8, 48)) if routes & (1 << i))
            h4[mask] += .95 * weight * mass

    def gain(base, a, b):
        return mod.subadditive_overlap(base, gate40 * p[a], gate41 * p[b], .50) - base

    h4 = mod.couple_coated_overlay_2arm(
        h4, 1, 3, gain(.70, "da_h4", "db_b4"), gain(.72, "da_h4", "db_y4"),
        gain(.95, "da_c4u", "db_c4u"), .25, 6
    )
    return h2, h4


def _x_r2_only(mod, h2, h4, enhanced, phase=None):
    """Mass with R1 absent and X the only surviving compatible path on uncoated R2."""
    p = mod._tier_params("CENTRAL")

    cap0 = .942 + (phase.channel_a_delta_c3_full(0., include_ins_l82i=False) if phase else 0.)
    scale = (1 - cap0) / (1 - .942)
    shift = -.005 if phase else 0.
    d1 = 82 / 88 if phase else 78 / 88

    def h3(cap, b, x, ydz):
        five, _ = mod.build_h3_5arm(
            .57, .73 + shift + b, .80 + shift + x, .85 + shift + ydz, .78 + shift + ydz, c3=cap
        )
        return _with_z(mod, five, cap, .82 + shift + ydz, lambda m: bool(m & 8))

    bx = scale * p["dc_abx"]
    h3_unc = h3(cap0 + scale * p["dc_c3"], bx, enhanced * bx, scale * p["dc_ydz"])
    h3_all = mod.couple_h3_uncoated_c_vs_coated_base(h3(cap0, 0., 0., 0.), h3_unc, 1, 3, 6)
    # Condition on X passing H1. B and Y share that outcome, including their
    # coated variants. D is conditional on that group and Z retains its coupling.
    cells = {}
    for (shared, z), prob in mod.biv_bern(88 / 92.5, 84 / 92.5, .55).items():
        if not shared:
            continue
        for d, mass in ((0, 1 - d1), (16, d1)):
            h1 = 15 | d | (32 * z) | 64 | 128
            for m, p2 in enumerate(h2):
                if p2 and m & 4:
                    for n, p3 in enumerate(h3_all):
                        if p3 and n & 4:
                            mask = h1 & m & n
                            cells[mask] = cells.get(mask, 0.) + .925 * prob * mass * p2 * p3
    result = 0.
    for routes, prob in enumerate(h4):
        if routes & 2 and not routes & 5:
            eligible = 6 | (56 if routes & 56 else 0) | (routes & 192)
            result += prob * sum(mass for mask, mass in cells.items() if mask & eligible == 4)
    return result * 100


def test_gate42_x_r2_increment():
    mod, _ = _load_wave7_module()
    h2, h4 = _central_h2_h4(mod, True, True)
    enhanced = _x_r2_only(mod, h2, h4, True)
    ordinary = _x_r2_only(mod, h2, h4, False)
    full = mod._eval_wave7_in_wave6_state("full", a_on=True, b_on=True, c_on=True)
    assert round(enhanced, 8) == .06598105
    assert round(ordinary, 8) == .06444266
    assert round(enhanced - ordinary, 8) == .00153839
    assert round(full["modular_exact"] - enhanced + ordinary, 4) == 73.5224
    note = next((ROOT / "docs").glob("GATE-42-*.md")).read_text()
    assert f"+{enhanced - ordinary:.5f} pp" in note

    # Strict Phase 1 holds D H2 at 0.92 and uses the same central H4
    # increments as the Gate 40 comparator, with no H2 overlay gain.
    phase = _load_phase1()
    h2, h4 = _central_h2_h4(mod, True, False)
    extra = _x_r2_only(mod, h2, h4, True, phase) - _x_r2_only(mod, h2, h4, False, phase)
    strict = phase.eval_megawave_state(
        "held", w7_c_on=True, mw_c3_mode="strict_gate28a", retire_ins_l82i=True,
        hold_w6_ccl22=True, mw_c5_zwit_on=True, mw_c5_dimbir_on=False,
    )
    assert round(extra, 8) == .00162970
    assert round(strict["modular_exact"] - extra, 4) == 73.0481
    assert f"+{extra:.5f} pp" in note


def test_wave7_single_pair_ceilings():
    mod, _ = _load_wave7_module()
    for gate in (40, 41):
        options = dict(a_on=gate == 40, b_on=gate == 41)
        h2, h4 = _central_h2_h4(mod, gate == 40, gate == 41)
        both = mod._eval_wave7_in_wave6_state("both", **options)
        caps = both["hurdle_caps_exact_pct"]

        def projected(pairs):
            allowed = 63 | pairs
            c2, c4 = (sum(p for m, p in enumerate(h) if m & allowed) for h in (h2, h4))
            return caps[0] * c2 * caps[2] * c4 / 100

        assert abs(projected(192) - both["ceiling_exact"]) < 1e-10
        text = next((ROOT / "docs").glob(f"GATE-{gate}-*.md")).read_text()
        row = next(s for s in text.splitlines() if "Single-Pair Decomposition" in s)
        assert f"`{projected(128):.4f}%` / `{projected(64):.4f}%`" in row
        assert f"both-pair bound of `{projected(192):.4f}%`" in text


def test_wave7_protocol_diagnostic_tables():
    receipt = ROOT / "data/extracted/wave7_cellgemma_iip0062_0065_2p24_portfolio_v0.9.0.json"
    cw = json.loads(receipt.read_bytes())
    p25 = cw["primary_6arm_2p24_rebased"]["phi_0p25_central"]
    sens = cw["audit_sensitivities"]
    held = sens["h2_ceiling_held_diagnostic"]["COMBINED_ABC_CENTRAL"]
    gates = [next((ROOT / "docs").glob(f"GATE-{n}-*.md")).read_text() for n in (40, 41)]
    for text in gates:
        row = next(s for s in text.splitlines() if "Combined Wave-7 — Zero-H2-Ceiling-Lift" in s)
        assert f"`{held['locked_exact']:.4f}%`" in row
        assert f"`{held['modular_exact']:.4f}%`" in row
    line37 = (ROOT / "ISLET-1-BLUEPRINT.md").read_text().splitlines()[36]
    assert f"`{held['modular_exact']:.2f}%` zero-H2-ceiling-lift" in line37
    fixed = [p25[f"COMBINED_ABC_OMEGA_0P50_FIXED_CEIL_{t}"] for t in ("LOW", "CENTRAL", "HIGH")]
    ref = p25["WAVE6_6ARM_BASELINE"]["modular_exact"]
    row = next(s for s in gates[0].splitlines() if "Combined Wave-7 — Conservative Fixed-Ceiling" in s)
    assert " / ".join(f"`{x['modular_exact']:.4f}%`" for x in fixed) in row
    assert " / ".join(f"`{x['modular_exact'] - ref:+.4f}`" for x in fixed) in row
    assert f"`{fixed[1]['locked_exact']:.4f}%`" in row
    row = next(s for s in gates[0].splitlines() if "Pre-Wet-Lab Average" in s)
    for profile in ("Conservative", "Central", "Upper"):
        ev = sens["exact_192state_prelab_scenario_average"][profile]
        assert f"`{ev['wave7_192state_exact_modular_exact']:.4f}%`" in row


def test_wave7_fixed_cap_is_independent_of_design_a_route():
    mod, _ = _load_wave7_module()
    restricted, both = [
        mod._eval_wave7_in_wave6_state(
            "fixed", a_on=True, b_on=True, c_on=True, ceiling_lift=False,
            design_a_r1_only_when_coated=restrict,
        ) for restrict in (True, False)
    ]
    assert restricted["ceiling_exact"] == both["ceiling_exact"]
    assert round(restricted["ceiling_exact"], 4) == 74.6272
    assert round(restricted["modular_exact"] - both["modular_exact"], 4) == -.0223


def _load_phase1():
    path = ROOT / "scripts/verify_phase1_megawave_2p24.py"
    spec = importlib.util.spec_from_file_location("phase1_regression", path)
    phase = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(phase)
    return phase


def test_phase1_receipt_math_and_profile_captions():
    import sys
    # Ensure Phase 1 keeps isolated receipt math even when Wave 7 is already imported.
    w7_mod, _ = _load_wave7_module()
    prev_w7 = sys.modules.get("verify_wave7_cellgemma_2p24_rebase")
    sys.modules["verify_wave7_cellgemma_2p24_rebase"] = w7_mod
    try:
        phase = _load_phase1()
    finally:
        if prev_w7 is None:
            sys.modules.pop("verify_wave7_cellgemma_2p24_rebase", None)
        else:
            sys.modules["verify_wave7_cellgemma_2p24_rebase"] = prev_w7
    archived = json.loads((ROOT / "data/extracted/phase1_megawave_receipt.json").read_bytes())
    assert phase.w7.__name__ == "_phase1_receipt_math"
    # The unrounded locked value differs by two ulps with Python 3.12's sum.
    assert phase.w7.eval_core_3arm_l0() == archived["live_baseline_parity"]["L0_core_3arm"]
    assert phase._receipt_sum([1., 2.0 ** -54, 2.0 ** -54, 2.0 ** -54]) == 1.
    lines = next((ROOT / "docs").glob("IIP_0072_*.md")).read_text().splitlines()
    for key, regime in (("3.3A", "Wave7_Parity_Honest"), ("3.3B", "Optimistic_Sensitivity")):
        caption = next(s for s in lines if s.startswith(f"**Table {key} "))
        assert regime in caption and "(p3, p4, p5a, p5b)" in caption
        for profile, weights in phase.MEGAWAVE_PRIOR_REGIMES[regime].items():
            values = ", ".join(f"{p:.2f}" for p in weights)
            assert f"{profile} `({values})`" in caption


def test_wave7_readout2_live_wetlab_contract_parity():
    """Differential parity check against live scripts/wetlab_contract.py STAGE0_IIP0029_CONSTANTS when present."""
    import os
    mod, _ = _load_wave7_module()
    live_wc = ROOT / "scripts" / "wetlab_contract.py"
    env_root = os.environ.get("OPENISLET_REPO_ROOT")
    if not live_wc.is_file() and env_root:
        live_wc = Path(env_root) / "scripts" / "wetlab_contract.py"
    if not live_wc.is_file():
        return
    spec = importlib.util.spec_from_file_location("live_wetlab_contract_parity", live_wc)
    assert spec is not None and spec.loader is not None
    wc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(wc)
    C = wc.STAGE0_IIP0029_CONSTANTS
    assert float(C["INTEGRATED_SI1_MIN"]) == 3.0
    assert float(C["DYNAMIC_PEAK1_OVER_BASAL1_MIN"]) == 4.5
    assert float(C["DYNAMIC_TIME_TO_PEAK1_MAX_MIN"]) == 8.0
    assert float(C["READOUT2_T50_MAX_MIN"]) == 3.0
    assert float(C["GATE0M_T90_MAX_MIN"]) == 3.0
    assert float(C["SORTED_MIN_SORT_DAY"]) == 7.0
    assert float(C["SORTED_MIN_POST_SORT_DAYS"]) == 5.0
    assert float(C["SORTED_ETA_MIN"]) == 0.05
    assert float(C["SORTED_ETA_MAX_EXCLUSIVE"]) == 0.95
    assert float(C["STORED_INSULIN_FLOOR_AT_300K_BETA_IU"]) == 41.5
    assert float(C["GATE0S_ABSOLUTE_STORED_INSULIN_CEILING_IU"]) == 138.3
    assert float(C["PROINSULIN_TO_CPEPTIDE_CONTENT_MOLAR_MAX"]) == 0.10
    assert float(C["S8_WITHIN_RECIPE_FIELLER_THETA0"]) == 0.85
    # Verify offline _validate_readout2_gsis passes clean raw fixture and rejects live-parity failures!
    r2_ok = mod._mk_r8_readout2(matched_comparator_id="CTRL-PAR-1", block_prefix="PAR", lot_id="LOT-PAR-1")
    fails_ok: list[str] = []
    holds_ok: list[str] = []
    mod._validate_readout2_gsis(
        r2_ok, fails=fails_ok, holds=holds_ok, prefix="PAR",
        expected_comparator_id="CTRL-PAR-1", min_comparator_output_ratio=0.90,
    )
    assert fails_ok == [] and holds_ok == []
    # Depleted KCl reserve must fail offline exactly as in live wetlab_contract.py:13130-13133
    r2_kcl = mod._mk_r8_readout2(matched_comparator_id="CTRL-PAR-1", block_prefix="PAR", lot_id="LOT-PAR-1")
    for b in r2_kcl["o2_40_mmhg"]["blocks"]:
        b["kcl_value"] = round(b["high2_value"] - 0.1, 6)
    f_kcl: list[str] = []
    h_kcl: list[str] = []
    mod._validate_readout2_gsis(
        r2_kcl, fails=f_kcl, holds=h_kcl, prefix="PAR",
        expected_comparator_id="CTRL-PAR-1", min_comparator_output_ratio=0.90,
    )
    assert "FAIL_PAR_READOUT2_O2_40_KCL_RESERVE_L95_FAILED" in f_kcl
    # Zero between-block variance WITH positive extra_within_var must match live _one_sided_t_bounds_iip0029!
    import math
    _, live_l95, live_u95 = wc._one_sided_t_bounds_iip0029([1.8] * 6, 2.015048, extra_within_var=0.008 / 6.0)
    assert math.isinf(live_l95) and live_l95 < 0.0 and math.isinf(live_u95) and live_u95 > 0.0
    assert mod.sample_t_one_sided_bounds([1.8] * 6, extra_within_var=0.008 / 6.0) is None
    r2_zv = mod._mk_r8_readout2(matched_comparator_id="CTRL-PAR-1", block_prefix="PAR", lot_id="LOT-PAR-1")
    for b in r2_zv["o2_40_mmhg"]["blocks"]:
        b["stepdown_t90_min"] = 2.6
    f_zv: list[str] = []
    h_zv: list[str] = []
    mod._validate_readout2_gsis(
        r2_zv, fails=f_zv, holds=h_zv, prefix="PAR",
        expected_comparator_id="CTRL-PAR-1", min_comparator_output_ratio=0.90,
    )
    assert "HOLD_PAR_READOUT2_O2_40_DEGENERATE_ZERO_VARIANCE_UNESTIMABLE" in h_zv
    assert "FAIL_PAR_READOUT2_O2_40_GATE0M_SHUTOFF_T90_U95_GT_3MIN_FAILED" in f_zv


def test_stage1_redteam_high09_medium03_medium07_medium12_low05() -> None:
    mod, _ = _load_wave7_module()

    # MEDIUM-03: 10**400 OverflowError guard in is_finite_num
    assert mod.is_finite_num(10 ** 400) is False
    assert mod.is_finite_num(-(10 ** 400)) is False
    assert mod.is_finite_num(True) is False
    assert mod.is_finite_num(42.5) is True

    # MEDIUM-07: Reject '0'*64 in both is_sha256_hex and is_valid_sha256_hex
    assert mod.is_sha256_hex("0" * 64) is False
    assert mod.is_valid_sha256_hex("0" * 64) is False
    assert mod.is_sha256_hex("a" * 64) is True
    assert mod.is_valid_sha256_hex("A" * 64) is True

    # MEDIUM-12: Non-Mapping inputs to evaluate_gate40..43 return structured FAIL dicts without crashing
    for fn, exp_gate in (
        (mod.evaluate_gate40_pirfenidone_h4, "GATE-40"),
        (mod.evaluate_gate41_deucravacitinib_tyk2, "GATE-41"),
        (mod.evaluate_gate42_gy032_channel_c_screen, "GATE-42"),
        (mod.evaluate_gate43_cellgemma_guardrails_and_pilots, "GATE-43"),
    ):
        for bad in (None, [], "not-a-dict", 123):
            out = fn(bad)  # type: ignore[arg-type]
            assert out["gate"] == exp_gate
            assert out["verdict"] == "FAIL"
            assert out["release_authorizing"] is False
            assert "FAIL_INVALID_INPUT_NOT_MAPPING" in out["failures"]

    # HIGH-09 + MEDIUM-12 (bool kinetic_law_code) + LOW-05 (O2 upper ceilings) in _validate_gate31_quantitative
    g31_ref = mod._mk_r8_gate31("ISLET1_DESIGN_X_V090", "MCB-X-01", "LOT-RT-W7")

    # HIGH-09: Spoofed low limited_exchange_t_half_h (gaming open_sink - 0.5*limited) uncoupled from lot [52.08, 59.92]
    g31_spoof_lim = dict(g31_ref)
    g31_spoof_lim["gate31c_paired_blocks"] = [
        {"block_id": f"G31-B{i+1}", "open_sink_t_half_h": 45.0 + 0.5 * i, "limited_exchange_t_half_h": 40.0 + 0.2 * i}
        for i in range(6)
    ]
    g31_spoof_lim["gate31c_open_minus_half_limited_l95_h"] = round(
        mod.paired_t_summary([b["open_sink_t_half_h"] - 0.50 * b["limited_exchange_t_half_h"] for b in g31_spoof_lim["gate31c_paired_blocks"]])[3],
        8,
    )
    f_h09: list[str] = []
    h_h09: list[str] = []
    mod._validate_gate31_quantitative(g31_spoof_lim, fails=f_h09, holds=h_h09, prefix="R1", require_coating_stability=False)
    assert "FAIL_R1_GATE31C_LIMITED_EXCHANGE_CI_MISMATCH_WITH_LOT_HALFLIFE" in f_h09

    # MEDIUM-12: kinetic_law_code=True / False rejected
    f_kl: list[str] = []
    h_kl: list[str] = []
    mod._validate_gate31_quantitative({**g31_ref, "kinetic_law_code": True}, fails=f_kl, holds=h_kl, prefix="R1", require_coating_stability=False)
    assert "FAIL_R1_GATE31_INVALID_KINETIC_LAW_CODE" in f_kl

    # LOW-05: Unphysical O2 delivery ratio / 72h demand fraction rejected
    f_o2: list[str] = []
    h_o2: list[str] = []
    mod._validate_gate31_quantitative({**g31_ref, "hour0_24_o2_ratio_l95": 50.0}, fails=f_o2, holds=h_o2, prefix="R1", require_coating_stability=False)
    assert "FAIL_R1_GATE31_O2_RELEASE_RATIO_EXCEEDS_PHYSICAL_CEILING" in f_o2

    # Stage-2 regression: Decimal('1e400') overflows float64 and must return False in is_finite_num
    from decimal import Decimal as _Decimal
    assert mod.is_finite_num(_Decimal("1e400")) is False
    assert mod.is_finite_num(_Decimal("123.45")) is True

    # S2-LOW-04: check_all_finite recurses into tuples as well as lists and dicts
    import pytest as _pytest
    with _pytest.raises(RuntimeError, match="Non-finite float"):
        mod.check_all_finite({"nested": (1.0, (2.0, float("nan")))})
    with _pytest.raises(RuntimeError, match="Overflow integer"):
        mod.check_all_finite((1, 10 ** 400))
    mod.check_all_finite((1.0, (2, "ok", [3.5])))
