"""Synthetic checks of identity consistency, uncertainty and scope only."""
from decimal import Decimal
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path
import ast
import json

import pytest

ROOT = Path(__file__).resolve().parents[1]


def load(script):
    spec = spec_from_file_location(script, ROOT / "scripts" / (script + ".py"))
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


top = load("verify_stage0_master_gate_topology")
registry = json.loads((ROOT / top.TOPOLOGY_REL).read_text())
wave = load("verify_wave7_cellgemma_2p24_rebase")


def _bundle(arm, route):
    pid = registry["arm_applicability_matrix"][arm]["product_id"]
    ids = top.compute_required_gates(registry, arm_code=arm, route_id=route, product_id=pid)["required_gates"]
    receipts = [top._mk_gate_receipt(g, "LOT", pid, route_id=route) for g in ids]
    return dict(gate_receipts=receipts, lot_id="LOT", arm_code=arm, product_id=pid, route_id=route,
                bank_id=receipts[0]["bank_id"])


def _evaluate(bundle):
    result = top.evaluate_release_bundle(bundle, registry)
    assert result["release_authorizing"] is False
    return result


def test_shadow_all_routes_and_slots():
    routes = slots = 0
    for arm, spec in registry["arm_applicability_matrix"].items():
        for route in spec["allowed_routes"]:
            routes += 1
            b = _bundle(arm, route)
            rows = b["gate_receipts"]
            original = _evaluate(b)
            assert original["shadow_bundle_consistent"], original["hard_violations"]
            assert original["bank_id"] == b["bank_id"]
            assert all(d["bank_id"] == b["bank_id"] for d in original["per_gate_dispositions"].values())
            assert _evaluate(dict(b, gate_receipts=rows[::-1])) == original
            assert not _evaluate(dict(b, bank_id="OTHER"))["shadow_bundle_consistent"]
            rebanked = _evaluate(dict(b, bank_id="OTHER", gate_receipts=[dict(r, bank_id="OTHER") for r in rows]))
            assert rebanked["shadow_bundle_consistent"]
            assert rebanked["bundle_evaluation_sha256"] != original["bundle_evaluation_sha256"]
            for row in rows:
                slots += 1
                row["bank_id"] = "OTHER"
                conflict = _evaluate(b)
                assert not conflict["shadow_bundle_consistent"]
                assert any("CROSS_BANK_MISMATCH" in v for v in conflict["hard_violations"])
                assert conflict["bundle_evaluation_sha256"] != original["bundle_evaluation_sha256"]
                del row["bank_id"]
                optional = row["gate_id"] in {"GATE-46", "GATE-47"}
                assert _evaluate(b)["shadow_bundle_consistent"] is optional
                row["bank_id"] = b["bank_id"]
    assert (routes, slots) == (30, 242)


def test_mcb_aliases_and_split_slots():
    b = _bundle("Open-S", "4A-OpenV3")
    rows = b["gate_receipts"]
    rows[:] = [r for r in rows if r["gate_id"] != "GATE-47"]
    for src in sorted(top.GATE47_SLOTS):
        rows.append(top._mk_gate_receipt("GATE-47", "LOT", b["product_id"], gate_source=src))
    original = _evaluate(b)
    assert original["shadow_bundle_consistent"]
    assert _evaluate(dict(b, gate_receipts=rows[::-1])) == original
    for row in rows[-2:]:
        row["bank_id"] = "OTHER"
        assert not _evaluate(b)["shadow_bundle_consistent"]
        row["bank_id"] = b["bank_id"]
    b["mcb_id"] = b.pop("bank_id")
    assert _evaluate(b) == original
    for bad in (None, False, 1, "", " OTHER", "OTHER", b["mcb_id"] + " "):
        assert not _evaluate(dict(b, bank_id=bad))["shadow_bundle_consistent"]
        for field in ("lot_binding", "source_assay_identity", "assay_identity"):
            rows[0][field] = {"bank_id": b["mcb_id"], "mcb_id": bad}
            assert not _evaluate(b)["shadow_bundle_consistent"]
            del rows[0][field]
    del b["mcb_id"]
    assert not _evaluate(b)["shadow_bundle_consistent"]


def test_modeled_variant_binding_and_non_authorization():
    comp = load("evaluate_gate0v_composite_release")
    pid = "ISLET1_DESIGN_A_V080_REF"
    data = comp._make_composite_bundle("LOT", "BANK", pid, {}, {})
    native = comp.evaluate_composite_clinical_release(
        data, legacy_evaluator=None, gate0v_evaluator=None, openislet_root=ROOT)
    assert native["composite_verdict"].startswith("HOLD")
    assert native["release_authorizing"] is native["simulated_clinical_pass"] is False
    kw = dict(arm_id="A", lot_id="LOT", bank_id="BANK", construct_manifest_sha256=comp.hashlib.sha256(b"synthetic").hexdigest(), openislet_root=ROOT)
    wrapped = comp.emit_gate0v_modeled_receipt_v2_round5(native, **kw)
    assert wrapped["product_id"] == pid
    assert wrapped["release_authorizing"] is wrapped["physical_qualification_complete"] is False
    with pytest.raises(ValueError):
        comp.emit_gate0v_modeled_receipt_v2_round5(dict(native, physical_qualification_complete=True), **kw)
    nested = dict(native, gate0v_result_summary={"canonical_product_variant_id": "ARM_1B"})
    result = top.adapt_gate_envelope(nested, registry)
    assert any("CONFLICTING_PRODUCT_ID" in v for v in result["scope_violations"])
    for variant, invalid in (("WAVE6_ARM_A", False), ("ARM_1B", True), ("UNKNOWN", True)):
        changed = dict(native, lot_binding=dict(native["lot_binding"], supplied_product_variant_id=variant))
        adapted = top.adapt_gate_envelope(changed, registry)
        assert any("PRODUCT_" in reason for reason in adapted["scope_violations"]) is invalid
        if invalid:
            with pytest.raises(ValueError):
                comp.emit_gate0v_modeled_receipt_v2_round5(changed, **kw)


def test_uncertainty_and_local_qc():
    g = load("verify_iip0081_onull_innate_gate_and_h2_sensitivity")
    for n, exact in [(3, Fraction(271, 1000)), (6, Fraction(468559, 1000000))]:
        coverage = Fraction()
        for values in product((0, 100), repeat=n):
            if g._empirical_mean_and_u95(values)[1] >= 10:
                coverage += Fraction(9 ** values.count(0), 10 ** n)
        assert coverage == exact
        assert g._empirical_mean_and_u95([0.1] * n) == (0.1, 0.1)
    for field in ("surface_hla_abc_pct", "surface_hla_e_pct"):
        for value in (1.99, 2.0, 2.01):
            rec = g.make_synthetic_valid_gate52_record()
            rec["assay_controls"][field] = value
            out = g.evaluate_gate52_onull_innate_record(rec)
            assert out["passed"] is (value < 2.0)
            assert out["release_authorizing"] is False
            limits = out["interpretation_limits"]
            assert "exchangeable" in limits["mean_u95"]["assumptions"]
            assert limits["surface_qc"]["external_validation_claimed"] is False


def test_aggregate_does_not_verify_strata():
    g = load("verify_iip0077_cd47_phagocytosis_waiver_governance")
    assert not g._above_aggregate_limit(5.0, 5.0)
    assert g._above_aggregate_limit(5.00001, 5.0)
    assert g._above_aggregate_limit(4.0, 5.00001)
    for upper in (5.0, 5.00001):
        obs = g._baseline_passing_stage0_observations()
        obs.update(obs_phagocytosis_index_pct=upper - 1.644854 * 0.25, obs_phagocytosis_index_se=0.25)
        out = g.evaluate_gate51_cd47_phagocytosis_waiver(obs, evidence_tier=g.SYNTHETIC_EVIDENCE_TIER)
        assert out["passed"] is (upper == 5.0), out
        assert out["readout3a_full_claim"]["claim_verified"] is False
        if upper > 5.0:
            assert "u95=5.00001" in str(out)
    for sample, reason in [((), "MISSING"), ((3, 3, 6), "STRICT"), ((4, 4, 5), "STRICT"), ((4, 4, 4), "OWNER")]:
        result = g.review_readout3a_claim(dict(zip(("V1/V1", "V1/V2", "V2/V2"), sample)))
        assert result["claim_verified"] is False and reason in result["reason"]


def test_documented_sigma_and_regime_scope():
    g = load("verify_iip0059_five_transgene_joint_coverage_gate")
    contract = json.loads(g.SIDE_CONTRACT_PATH.read_text())
    tests = g.run_self_tests(contract)
    assert len(tests) == 21 and all(row["passed"] for row in tests)
    protocol = next((ROOT / "docs").glob("GATE-38-FIVE*.md")).read_text()
    assert f"{len(tests)}/{len(tests)}" in protocol
    regimes = contract["stress_regime_matching_rule"]["allowed_matched_regimes"]
    field = "obs_hypoxic_72h_marginal_stress_o2_regime"
    assert field in protocol
    for pid, arm in contract["arm_scoping_table"].items():
        sigma = dict.fromkeys(arm["active_axes"], 0.28)
        rec = dict(product_id=pid, obs_hypoxic_72h_sigma_ln_by_axis=sigma, obs_hypoxic_72h_stress_o2_regime=regimes[0])
        assert "HOLD_MISSING_MARGINAL_STRESS_REGIME" in str(g.evaluate_gate38_lot(rec, contract)["reasons"])
        rec[field] = regimes[1]
        assert "HOLD_CROSS_REGIME_MISMATCH" in str(g.evaluate_gate38_lot(rec, contract)["reasons"])
        rec[field] = regimes[0]
        for axis in arm["active_axes"]:
            for value in (None, 0.0, -0.1, True, "0.28", float("nan"), float("inf"), 0.28, 0.28001, 2.0, 2.00001):
                if value is None:
                    del sigma[axis]
                else:
                    sigma[axis] = value
                out = g.evaluate_gate38_lot(rec, contract)
                assert "REGIME" not in str(out["reasons"])
                assert ("INVALID_OBSERVED_SIGMA_LN" in str(out["reasons"])) is (value not in (0.28, 0.28001, 2.0))
                assert ("SIGMA_LN_ABOVE_OPERATIONAL_TARGET" in str(out["warnings"])) is (value in (0.28001, 2.0))
            sigma[axis] = 0.28


def test_exact_subtraction_and_constant_inputs():
    varying = [1, 2, 3, 4, 5, 6]
    for value in (0.1, 0.2, -0.1, 0.3, 0.0, 1.0):
        constant = [value] * 6
        assert wave.paired_t_summary(constant) is None
        assert wave.sample_t_one_sided_bounds(constant, extra_within_var=1.0) is None
        assert wave.paired_diff_normality_qq_r(constant) is None
        for x, y in ((constant, constant), (constant, varying), (varying, constant)):
            assert wave.two_sample_welch_summary(x, y) is None
    for convert in (Fraction, Decimal, float):
        x = [convert(str(i / 10)) for i in range(1, 7)]
        y = [convert(str(i / 10)) for i in range(6)]
        diffs = wave._paired_differences(x, y)
        assert diffs == [0.1] * 6
        assert wave._compute_c1_arm_raw_p(x, "PAIRED_T_TEST_NORMALITY_VERIFIED",
                                        paired_control=y) == (None, "DEGENERATE_ZERO_VARIANCE")
        assert wave.paired_t_summary(diffs) is None
        assert wave.sample_t_one_sided_bounds(diffs) is None
        assert wave.paired_diff_normality_qq_r(diffs) is None
        assert wave.two_sample_welch_summary(diffs, varying) is None
    assert wave.paired_t_summary(varying) is not None
    assert wave.paired_diff_normality_qq_r(varying) is not None
    assert wave.two_sample_welch_summary(varying, varying) is not None


def test_actual_c1_normality_failure_order():
    # Previously the near-zero matching value reached unavailable Shapiro-Wilk.
    # Both cases fail here at Q-Q. Neither case is a normality HOLD.
    for reported in (-1.1066e-17, 0.95):
        nd = dict(beta_qq_r=reported, casp9_qq_r=0.95, beta_shapiro_wilk_p=0.5, casp9_shapiro_wilk_p=0.5)
        nd["diagnostic_sha256"] = wave.sha256_bytes(wave.canonical_json_bytes(nd))
        fails, holds = [], []
        wave._check_c1_normality(nd, [0.1] * 6, [1, 2, 3, 4, 5, 6], "TEST", fails, holds)
        assert fails == ["FAIL_GATE_C1_TEST_NORMALITY_QQ_R_MISMATCH_VS_RAW_DIFFS"]
        assert not holds


def test_all_fieller_call_expressions():
    # Replay each actual expression, including both attrition sensitivities,
    # with synthetic arrays and the same paired / unpaired keyword as production.
    mod = ast.parse(Path(wave.__file__).read_text())
    calls = {node.targets[0].id: node.value for node in ast.walk(mod)
             if isinstance(node, ast.Assign) and isinstance(node.value, ast.Call)
             and getattr(node.value.func, "id", None) == "fieller_ratio_one_sided_lower"}
    assert set(calls) == {"fl", "fl_s8", "fl_e", "fl_e_sens", "fl_d", "fl_d_s"}
    x, y = [2, 4, 6, 8, 10, 12], [1, 2, 3, 4, 5, 6]
    for name, call in calls.items():
        def replay(num, den):
            n = int(name in {"fl_e_sens", "fl_d_s"})
            values = dict(z2_v=num, mctrl_z2_v=den, s8_comp_v=den, alpha_s8=0.025,
                          e_coat_v=num[:6-n], e_veh_v=den[:6-n], d_lec_c=num[:6-n], d_lec_v=den[:6-n],
                          exc_e_c=n, exc_e_v=n, exc_c=n, exc_v=n,
                          e_worst=num[-1], e_best=den[-1], lec_worst=num[-1], lec_best=den[-1],
                          fieller_ratio_one_sided_lower=wave.fieller_ratio_one_sided_lower)
            return eval(compile(ast.Expression(call), wave.__file__, "eval"), {"__builtins__": {}}, values)
        for constant in ([0.1] * 6, [1.0] * 6, [0.0] * 6):
            assert replay(constant, constant) is None
            assert replay(x, constant) is None
            assert replay(constant, y) is None
        assert replay(x, [-v for v in y]) is None
        assert replay(y, x)[0] < 1
        if name in {"fl", "fl_s8"}:
            assert replay(x, y) == (2.0, 2.0)
        else:
            assert replay(x, y)[1] < 2.0


def test_precautionary_graveyard_scope_and_playbook():
    graveyard = (ROOT / "data/graveyard/idea_graveyard_v0.5.json").read_text()
    card = graveyard.split('"graveyard_id": "GRAVEYARD_002_', 1)[1].split('"graveyard_id":', 1)[0]
    assert '"severity_level": "BLOCK"' in card and '"SAF_G6PC2_ENDOGENOUS_ICASP9"' in card
    ranker = (ROOT / "scripts/rank_islet1_stacks.py").read_text()
    assert '"SAF_G6PC2_ENDOGENOUS_ICASP9": {"logit_value": -0.45, "expression": "0.08 * -5.625"' in ranker
    for source in (card, ranker):
        assert "Complete coverage across relevant cell states has not been demonstrated" in source
        assert "100% resistant" not in source and "active only in mature" not in source
    playbook = (ROOT / "docs/STAGE-0-EXECUTION-PLAYBOOK.md").read_text()
    assert "comparator ID unresolved pending protocol-owner selection" in playbook
    assert "full-length 5-TM `CD47` (`Arm 1A`)" not in playbook
