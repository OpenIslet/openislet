"""Document/contract parity and independent arithmetic, without executing LIMS."""
import ast
from fractions import Fraction
import json
import math
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[1]
P = (ROOT / "docs/STAGE-0-EXECUTION-PLAYBOOK.md").read_text()
B = (ROOT / "ISLET-1-BLUEPRINT.md").read_text()
L = (ROOT / "scripts/wetlab_contract.py").read_text()
A = (ROOT / "scripts/rank_islet1_stacks.py").read_text()
DATA = ROOT / "data/protocols"
PRODUCTS = json.loads((DATA / "islet1_product_definitions_v0.8.0.json").read_text())["products"]


def test_readiness_and_scope_fields_match_frozen_definitions():
    assert len(PRODUCTS) == 44
    for label in ("READY_FOR_ENCAPSULATION_COMPLETE_STAGE0_EVIDENCE", "READY_WITH_RETAINED_PRIOR_S9_INVESTIGATION_HISTORY"):
        assert label in P and label in L
    for phrase in ("shadow-only", "synthetic and held", "No result authorises clinical release",
                   "scaling-dependent", "Independent Stage-0 measurements are still pending"):
        assert phrase in P
    assert "Delegates final clinical release authority" not in P
    assert "confirming empirical qualification" not in P
    scopes = {}
    for cls in ast.parse(L).body:
        if isinstance(cls, ast.ClassDef) and cls.name in {"MCBScopeKey", "LotScopeKey", "AssembledDeviceLotScopeKey"}:
            scopes[cls.name] = ast.literal_eval(next(n for n in cls.body if isinstance(n, ast.Assign)).value)
    row = next(line for line in P.splitlines() if "Typed `4/5/7`" in line)
    names = re.findall(r"`([a-z][a-z0-9_]+)`", row.split("`passage_at_freeze`")[0])
    assert len(names) == 7
    for cls, n in (("MCBScopeKey", 4), ("LotScopeKey", 5), ("AssembledDeviceLotScopeKey", 7)):
        assert tuple(names[:n]) == scopes[cls]


def test_retention_and_comparison_scopes_are_separate():
    product = next(x for x in PRODUCTS if x["product_variant_id"] == "ISLET1_COMP_R4_X_BFB_DXB_LOWLOAD1500")
    assert product["family"] == "A" and product["execution_supported"] is False
    for phrase in ("five A* measures alone", "Mixed partial panels do not count", "for retention only",
                   "15-minute residual criterion", "all four COMP_R4 secondaries", "requires ready component status",
                   "lysis U95 > 8%", "stimulation index L95 ≥ 2.5", "Family A"):
        assert phrase in P
    assert "or (has_a_star_cs and has_all_4_a_star_cs_secondary)" in L
    assert "if not has_all_4_comp_cs_secondary:" in L


def test_preserved_decision_differences():
    for key in ("s8b_epistasis_estimand_scale", "obs_beta_x1_x4_epistasis_scale",
                "obs_beta_x3_x4_epistasis_scale", "PP_HALF_EFFECT", "FRACTION_HALF_EFFECT",
                "PP_FULL_CONTRAST", "DID_PP", "PROMOTE_ISLET1_A4_K6_HLAA_HLAB_KO_EXOGENOUS_B2M_SHIELD",
                "S1_Locus3_Kinetic_and_Topology_Gate_0C", "ISLET1_A4_L3_BFB_BASALFLOOR"):
        assert key in P and key in L
    assert "obs_beta_epistasis_estimand_scale" not in P
    assert all(x["product_variant_id"] != "ISLET1_A6_TYK2_PE" for x in PRODUCTS)
    for phrase in ("point < −0.05", "L95 < −0.10", "Explicit fractional SE > 0.15",
                   "L95 < 70%", "U95 > 25% terminal stop", "4.0 to below 6.0 hours",
                   "W6/32 U95 > 1.2", "HC10 > 2", "L95 < 0.85", "remain held pending owner review"):
        assert phrase in P
    assert "b_frac < thresh_frac or b_lower95 < -0.10" in L
    assert "s_frac > 0.15" in L


def test_peroxide_distinct_sites_and_two_tiers():
    rows = [r for r in P.splitlines() if r.startswith(("| Gate 31 `obs_", "| P05 `obs_", "| Stage 0 `obs_pouch"))]
    assert len(rows) == 5
    gate = (ROOT / "scripts/verify_iip0045_cao2_coupled_gate31.py").read_text()
    for row in rows:
        name = row.split("`")[1]
        assert name in (gate if row.startswith("| Gate 31") else L)
        assert "5.0" in row
        if "pouch" not in name:
            assert "2.5" in row
    assert "local Tier 2 abort-ceiling hold" in rows[1]
    assert "overriding S9 hard stop" in rows[2]
    assert "obs_pericapsular_h2o2_um" not in P


def test_design_mode_accounting_from_existing_rows():
    hip = json.loads((DATA / "hip_core_fractional_factorial_v0.6.2.json").read_text())
    bridge = hip["hip_core_40run_full_rank_2fi_plus_quadratic_q3_bridge_option_astra_r1"]
    rows = hip["runs"] + bridge["added_stage1_bridge_runs_37_to_40"]
    assert rows[36]["stage_block"] == 0 and all(r["stage_block"] == 1 for r in rows[37:])
    for midpoint, expected in ((False, (25, 6, 75)), (True, (29, 2, 87))):
        sets = [set(), set()]
        for i, row in enumerate(rows):
            values = dict(row["coded_levels"])
            if midpoint and i >= 36:
                values["X3"] = 0
            sets[row["stage_block"]].add(tuple(sorted(values.items())))
        count = len(sets[0] | sets[1])
        assert (count, len(sets[0] & sets[1]), 3 * count) == expected
    reduction = 100 * (1 - Fraction(2893, 9566) / Fraction(139, 202))
    assert f"{float(reduction):.5f}%" in P and f"{float(reduction):.5f}%" in A
    assert '"added_bridge_runs_37_to_40": added_bridge_runs_37_to_40' in A
    assert "55/80" not in P and "55/80" not in A


def test_power_and_variance_annotations():
    from scipy.stats import ncf, t
    from scipy.optimize import brentq
    node = next(v for d in ast.walk(ast.parse(A)) if isinstance(d, ast.Dict)
                for k, v in zip(d.keys, d.values) if isinstance(k, ast.Constant) and k.value == "contrast_reporting")
    info = ast.literal_eval(node)
    for key, variance in (("clone_only_no_residual", 64 / 3), ("one_batch_with_residual", 113 / 3),
                          ("two_batches_with_residual", 177 / 6)):
        se = math.sqrt(variance / 8)
        assert info[key]["half_effect_se_pp"] == round(se, 4)
        assert info[key]["full_contrast_se_pp"] == round(2 * se, 4)
        assert f"{se:.4f}" in P
    def power(delta, se, df):
        critical = t.ppf(.975, df)
        # Squaring a noncentral t gives a noncentral F with 1 numerator df.
        return 1 - ncf.cdf(critical**2, 1, df, (delta / se)**2)
    two = info["two_batches_with_residual"]
    for factor, target in [(1, "half_effect_mde_pp"), (2, "full_contrast_mde_pp")]:
        mde = brentq(lambda delta: power(delta, factor * math.sqrt(177 / 48), 16) - .8, 0, 25)
        assert two["exact_noncentral_t_df16"][target] == round(mde, 4)
    for r in (3, 15):
        for label, variance, df in (("orthogonal", 88.5/(2*r), 8*(r-1)), ("external_pair", 177/r, 2*(r-1))):
            value = power(5, math.sqrt(variance), df)
            assert two["power_at_5pp_full_contrast"][f"{label}_r{r}_exact_df{df}"] == round(value, 4)
            assert f"{value:.2%}" in P
    assert "Neither calculation establishes D2 confirmatory power" in P


def test_distinct_exposure_tiers():
    for n in (3e9, 3e8, 1e7):
        display = f"{-math.log(.05)/n:.5e}".replace("e-0", "e-")
        assert display in A
        assert all(display.replace("-", "−") in text for text in (P, B))
    assert all("exposure-weighted average" in text for text in (P, B, A))


def test_exact_finite_lamina_and_display_boundaries():
    a, length = .34, .0175
    pure = 4 * 9.40254e-6 * 1.34e-9 * 25 / (length * 3.4e-8 * 1.7671458676442586e-6 * 2500)
    def root(r):
        return (1-r)/(2-a) if r >= (1-a)**2 else 1-math.sqrt(r)
    def minimum(f, r):
        # Evaluate both possible minima of the integrated piecewise BVP.
        loss = 1 - f*(2-a) if f <= a else (1-f)**2
        return 40 - 25 * loss / r
    assert math.isclose(root((1-a)**2), a, abs_tol=1e-14)
    assert math.isclose(root(math.nextafter((1-a)**2, 0)), a, abs_tol=1e-14)
    assert f"{1-math.sqrt(pure):.4f}" == "0.3077"
    for r, display in [(pure, "0.3137"), (pure/1.15, "0.3544")]:
        exact = root(r)
        assert abs(minimum(exact, r) - 15) < 1e-12
        assert minimum(exact-1e-8, r) < 15 < minimum(exact+1e-8, r)
        assert f"{exact:.4f}" == display and display in B
    assert round(minimum(.3544, pure/1.15), 6) == 14.999754
