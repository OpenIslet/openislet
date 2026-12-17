"""Independent numerical and documentation checks. No producer workflows are run."""
import ast
from collections import Counter
from copy import deepcopy
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import json
import math
from pathlib import Path
import re

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
RANK = "scripts/rank_islet1_stacks.py"
HIP = "data/protocols/hip_core_fractional_factorial_v0.6.2.json"
ODE = "scripts/run_layer4_tissue_and_metabolic_twin.py"
BLUEPRINT = (ROOT / "ISLET-1-BLUEPRINT.md").read_text()
MODEL = "whole_product_clonogenic_safety_model"
PAN = "pan_lineage_proliferating_cell_budget_sol61_r2"
FIXED = "fixed_rank_one_two_sided_alpha_0p10_over_21"


def _unique(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("Duplicate key in statistical metadata")
    return result


DOC = json.loads((ROOT / HIP).read_text(), object_pairs_hook=_unique)
POWER = DOC["statistical_analysis_and_power_plan"]
MDE = POWER["minimum_detectable_effects_at_80pct_power"]


@lru_cache(None)
def _symbol(path, name):
    tree = ast.parse((ROOT / path).read_text())
    symbols = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == name]
    assert len(symbols) == 1, (path, name)
    return symbols[0]


def _field(node, key):
    matches = [value for mapping in ast.walk(node) if isinstance(mapping, ast.Dict)
               for k, value in zip(mapping.keys, mapping.values) if isinstance(k, ast.Constant) and k.value == key]
    assert matches, key
    return matches


def _check_references(text):
    # Resolve every explicit Python/JSON file token. Reject line offsets even
    # if the line happens to be adjacent to the intended declaration.
    # Verify the project download against its local counterpart without fetching
    # it or mistaking the URL authority for an absolute filesystem path.
    download = "https://raw.githubusercontent.com/openislet/openislet/main/data/extracted/context_evidence_graph.json"
    assert text.count("](" + download + ")") == 1, "expanded graph download"
    text = text.replace("](" + download + ")", "](data/extracted/context_evidence_graph.json)")
    paths = set(re.findall(r"[A-Za-z0-9_./+-]+\.(?:py|json)\b", text))
    assert paths and not re.search(r"\.(?:py|json)`?\s*(?:[:#]L?|[Ll]ines?\s+)\d", text)
    from tests.test_schedule_and_claim_scope import RANKINGS, public_omits
    for label in paths:
        assert not Path(label).is_absolute() and ".." not in Path(label).parts, label
        candidates = [ROOT / label] if "/" in label else [
            ROOT / directory / label for directory in ("scripts", "data/protocols", "data/extracted", "tests")]
        if ROOT / RANKINGS in candidates and public_omits(RANKINGS):
            assert not any(path.is_file() for path in candidates), label
        else:
            assert sum(path.is_file() for path in candidates) == 1, label

    def check_line(anchor, required):
        lines = [s for s in text.splitlines() if anchor in s]
        assert len(lines) == 1, anchor
        for word in required:
            assert f"`{word}`" in lines[0], (anchor, word)

    fields = ["beta_cell_fraction", "alpha_cell_fraction", "delta_cell_fraction"]
    solve = "solve_24h_paracrine_and_whole_body_metabolic_ode"
    potency = "evaluate_dec084_measured_potency_mixture_gate_iip_0028"
    check_line("Controlled `60:30:10`", [RANK, "main", "constant_isogenic_backbone.dosing_unit", Path(HIP).name])
    check_line("Bounded Intermediate Endocrine-Mixture", [RANK, HIP, ODE, solve,
               *fields, "constant_isogenic_backbone.dosing_unit", "scripts/wetlab_contract.py", potency])
    check_line("whole_product_clonogenic_safety_model", [RANK, "main", MODEL])
    for file, symbol in (("scripts/wetlab_contract.py", "evaluate_s10_functional_and_replacement_gate_v3"),
                         ("scripts/extract_ring1_corpus.py", "classify_oxygen_bridge_carrier_hardened")):
        assert f"`{symbol}()`" in text
        _symbol(file, symbol)
    assert any(isinstance(v, ast.Constant) and v.value == "HOLD_DEC084_UNVERIFIED_STARTING_COMPOSITION_OR_VIABLE_COUNTS"
               for v in ast.walk(_symbol("scripts/wetlab_contract.py", potency)))
    main = _symbol(RANK, "main")
    dosing = DOC["constant_isogenic_backbone"]["dosing_unit"]
    assert "60:30:10" in dosing and "1,600" in dosing
    assert any(isinstance(v, ast.Constant) and v.value == dosing for backbone in _field(main, "constant_isogenic_backbone")
               for v in _field(backbone, "dosing_unit"))
    assert all(isinstance(v, ast.Name) and v.id == "whole_product_safety_model" for v in _field(main, MODEL))
    assert DOC[MODEL]["burden_provenance"]["combined_verified"] is False
    fn = _symbol(ODE, solve)
    for key, expected in zip(fields, (0.60, 0.30, 0.10)):
        values = _field(fn, key)
        assert any(isinstance(v, ast.Constant) and v.value == expected for v in values)
        assert any(isinstance(v, ast.Call) and isinstance(v.func, ast.Attribute) and v.func.attr == "get"
                   and isinstance(v.func.value, ast.Name) and v.func.value.id == "gm"
                   and [ast.literal_eval(a) for a in v.args] == [key, expected] for v in values)
    boundary = _field(fn, "ode_rhs_lineage_fraction_calibration_boundary")
    assert any(isinstance(v, ast.Constant) and "descriptive metadata" in v.value and
               all(key in v.value for key in fields) for v in boundary)


def test_semantic_anchors_and_negative_controls():
    _check_references(BLUEPRINT)
    for original, replacement in (
        ("raw.githubusercontent.com/", "invalid.example/"),
        ("/openislet/openislet/main/", "/other/project/main/"),
        ("https://raw.githubusercontent.com/", "http://raw.githubusercontent.com/"),
        ("/main/data/extracted/context_evidence_graph.json", "/main/absent.json"),
    ):
        altered = BLUEPRINT.replace(original, replacement)
        assert altered != BLUEPRINT
        with pytest.raises(AssertionError, match="expanded graph download"):
            _check_references(altered)
    for original, replacement in ((RANK, RANK + ":9000"), ("solve_24h_paracrine_and_whole_body_metabolic_ode", "main"),
                                  ("constant_isogenic_backbone.dosing_unit", "constant_isogenic_backbone.cell_source")):
        with pytest.raises(AssertionError):
            _check_references(BLUEPRINT.replace(original, replacement))


def _check_conditional(model):
    # Disclosure validation only. A consistent sum does not certify provenance.
    assert model["burden_provenance"]["combined_verified"] is False
    p = model[PAN]
    f = Decimal(str(model["lot_release_max_residual_proliferating_fraction_f_prolif"]))
    assert f == Decimal("0.01") / 100 and Decimal("0.5") / 100 == 50 * f
    a = p["endocrine_proliferating_cells_at_f_prolif_1e_4"]
    b = p["vascular_iec_pericyte_proliferating_cells_at_f_prolif_1e_4"]
    assert a == Decimal(str(model["total_endocrine_cells_per_curative_dose"])) * f == 80000
    assert b == Decimal(str(model["total_vascular_stromal_cells_per_curative_dose"])) * f == 13350
    assert a + b == p["total_pan_lineage_proliferating_cells_N_prolif_total"] == 93350
    assert model["whole_product_proliferating_cells_total_N_prolif"] == a + b


def test_conditional_burden_is_not_verification():
    model = DOC[MODEL]
    _check_conditional(model)
    reason = model["burden_provenance"]["reason"]
    for text in (reason, BLUEPRINT):
        for word in ("Conditional", "0.5%", "0.005", "50 times", "0.01%", "0.0001", "Gate 34",
                     "80,000", "13,350", "separate evidence", "matched denominators", "conservative joint coverage"):
            assert word in text, word
    for key in ("endocrine_proliferating_cells_at_f_prolif_1e_4", "vascular_iec_pericyte_proliferating_cells_at_f_prolif_1e_4"):
        for omit in (False, True):
            bad = deepcopy(model)
            if omit:
                del bad[PAN][key]
            else:
                bad[PAN][key] += 1
            assert bad["burden_provenance"]["combined_verified"] is False
            with pytest.raises((KeyError, AssertionError)):
                _check_conditional(bad)
    for override in ({"lot_release_max_residual_proliferating_fraction_f_prolif": 0.01},
                     {PAN: {"marker_fraction": 0.005}}, {PAN: {"gate34_scalar": 0.0001}},
                     {"burden_provenance": {"combined_verified": True}}):
        with pytest.raises((KeyError, AssertionError)):
            _check_conditional({**model, **override})


def _check_cells(runs):
    lookup = DOC["locus1_x1_by_x2_physical_construct_matrix"]
    cells = {(row["coded_X1"], row["coded_X2"]): key for key, row in lookup.items() if isinstance(row, dict)}
    assert len(cells) == 4 and len(runs) == 36
    counts = Counter()
    for row in runs:
        codes = row["coded_levels"]
        cell = codes["X1"], codes["X2"]
        counts[cell] += 1
        assert row["locus1_physical_cassette_id"] == cells[cell]
        assert "TPT2A" in cells[1, 1]
        promoted = row["embodiment_a_star_promoted_locus1_cassette_id"]
        assert promoted.startswith("LOC1_X1P_X2P_") and promoted not in cells.values()
    assert counts == {(-1, -1): 17, (1, -1): 6, (-1, 1): 6, (1, 1): 7}
    assert len({r["embodiment_a_star_promoted_locus1_cassette_id"] for r in runs}) == 1


def test_identity_metadata_is_conditional_by_cell():
    _check_cells(DOC["runs"])
    bad = deepcopy(DOC["runs"])
    bad[0]["locus1_physical_cassette_id"] = bad[0]["embodiment_a_star_promoted_locus1_cassette_id"]
    with pytest.raises(AssertionError):
        _check_cells(bad)
    note = DOC["factor_identity_scope"]
    assert note in BLUEPRINT
    for clause in ("13 X2=+1", "6 and 7", "mono/bicistronic", "cannot identify", "(+1,+1) cell only",
                   "No substitution", "tPT2A", "X4=+1", "P1104A satellite"):
        assert clause in note
    assert "locked to one pre-registered physical construct per (X1, X2) cell" in BLUEPRINT
    assert "+1 = TYK2-/-" in BLUEPRINT and "P1104A satellite is outside this contrast" in BLUEPRINT
    assert not re.search(r"single (?:physical )?construct across all 13", BLUEPRINT, re.I)


def _design():
    x = np.array([[r["coded_levels"][f"X{i}"] for i in range(1, 7)] for r in DOC["runs"]], dtype=float)
    stage = np.array([r["stage_block"] for r in DOC["runs"]])
    assert x.shape == (36, 6) and np.all(np.abs(x) == 1) and np.array_equal(stage, np.arange(36) >= 16)
    pairs = list(combinations(range(6), 2))
    full = np.column_stack([np.ones(36), x, *(x[:, i] * x[:, j] for i, j in pairs), stage])
    assert full.shape == (36, 23) and np.linalg.matrix_rank(full) == 23
    terms = ["intercept", *(f"X{i}" for i in range(1, 7)), *(f"X{i+1}:X{j+1}" for i, j in pairs), "stage_block_B"]
    return full, terms


def test_crossed_stage_gls_and_separate_split_sensitivity():
    x, _ = _design()
    same = np.all(x[:, None, 1:7] == x[None, :, 1:7], axis=2)
    stage = x[:, -1]
    shared_stage = stage[:, None] == stage[None, :]
    section = MDE["stage_by_main_interaction_and_batch_covariance_qualification_ultracode_v80_12"]
    sweep = section["differentiation_batch_random_intercept_sensitivity_sweep"]
    expected = {(2, 2): [2.7464, 3.7138, 5.7046], (4, 4): [1.9762, 2.6515, 4.0504],
                (4, 2): [2.7464, 3.2661, 4.4769]}

    def stage_se(covariance):
        info = x.T @ np.linalg.solve(covariance, x)
        return round(float(np.sqrt(np.linalg.inv(info)[-1, -1])), 4)

    for i, tau in enumerate((0.0, 2.5, 5.0)):
        item = sweep["batch_sd_" + str(tau).replace(".", "p") + "_pp"]
        for (b, r), values in expected.items():
            v = 64 / 3 * same + 49 / (3 * r) * np.eye(36) + tau**2 / b * shared_stage
            assert stage_se(v) == values[i] == item["crossed_stage_block_gls"][f"b{b}_r{r}_pp"]
        group = np.isin(np.arange(1, 37), [*range(17, 25), 25, 35])
        blocks = (stage[:, None] == 1) * (group[:, None] == group[None, :]) * shared_stage
        split = 64 / 3 * same + 49 / 6 * np.eye(36) + tau**2 * (blocks + 0.5 * shared_stage * (stage[:, None] == 0))
        key = "stage1_split_batch_s1a_vs_s1b_incidence_2batch_residual_gls_se_sol61_r3"
        assert item[key]["stage_block_B_gls_se_pp"] == stage_se(split)
    for phrase in ("2.7464 pp", "3.7138 pp", "5.7046 pp", "1.98, 2.65 and 4.05", "2.75, 3.27 and 4.48",
                   "without eliminating", "split-batch sensitivity"):
        assert phrase in BLUEPRINT


def _budget_reference(n):
    with localcontext() as ctx:
        ctx.prec = 60
        threshold = Decimal("0.001")
        r = 1 - (1 - Decimal("1e-8")) ** n
        q = (threshold - r) / (1 - r)
        count = math.ceil(Decimal(".05").ln() / (1 - q).ln())
        assert (1 - q) ** count <= Decimal(".05") < (1 - q) ** (count - 1)
        return q, count


def test_binomial_budget_generator_and_boundary_counts():
    # Evaluate only the arithmetic function, without running producer imports or main.
    fn = _symbol(RANK, "_common_mode_budget")
    namespace = {"math": math}
    exec(compile(ast.Module(body=[fn], type_ignores=[]), RANK, "exec"), namespace)
    model = DOC[MODEL]
    common = model["quantitative_common_mode_failure_floor"]
    for n, count, display, wrong in ((80000, 14942, "2.005e-4", 14940), (93350, 44713, "6.70e-5", 44711)):
        q, units = _budget_reference(n)
        actual, declared = namespace["_common_mode_budget"](n)
        assert math.isclose(actual, float(q), rel_tol=1e-13)
        assert units == declared == count
        assert math.ceil(math.log(.05) / math.log1p(-float(display))) == wrong
        assert Decimal(display) > q and (1 - q) ** wrong > Decimal(".05")
        assert f"{count:,}" in BLUEPRINT and f"{wrong:,}" in BLUEPRINT
        if n == 80000:
            assert common["zero_failure_batches_at_endocrine_qmax"] == units
            assert common["maximum_common_mode_q_to_keep_total_risk_below_1e_3"] == actual
        else:
            assert common["nonparametric_zero_failure_batches_required_for_95pct_upper_bound_exact_qmax"] == units
            assert common["maximum_common_mode_q_to_keep_pan_lineage_93350_risk_below_1e_3"] == actual
            assert common["exact_unrounded_common_mode_q_max_for_pan_lineage_1e_3"] == actual
            for suffix in ("", "_unrounded"):
                key = "maximum_common_mode_q_to_keep_pan_lineage_total_risk_below_1e_3" + suffix
                assert model[PAN][key] == actual, (key, model[PAN][key], actual)
    with localcontext() as ctx:
        ctx.prec = 60
        q = Decimal("6.6998e-5")
        max_p = 1 - (Decimal("0.999") / (1 - q)) ** (Decimal(1) / 93350)
        assert math.isclose(float(max_p - Decimal("1e-8")), 9.05e-16, rel_tol=0.001)
    assert "9.05e-16" in BLUEPRINT and "9.05e-16" in str(common)
    assert common["total_pan_lineage_escape_risk_at_rounded_q_6p70e_5"] > 0.001
    assert "poisson" not in (model[PAN]["note"] + common["scenario_assumption_status"]).lower()
    with pytest.raises(ValueError, match="Duplicate"):
        json.loads('{"6.70e-5": 44711, "6.70e-5": 44713}', object_pairs_hook=_unique)


def _rank_one(df):
    # Integrate the conditional normal tails over S = sqrt(chi-square(df)/df).
    # This avoids the producer multipliers and introduces no SciPy dependency.
    nodes, weights = np.polynomial.legendre.leggauss(120)
    s = (nodes + 1) * 3
    mass = 3 * weights * np.exp(math.log(2) + df / 2 * math.log(df / 2) - math.lgamma(df / 2)
                               + (df - 1) * np.log(s) - df * s**2 / 2)
    assert abs(float(mass.sum()) - 1) < 2e-13

    def tails(cutoff, shift):
        return math.fsum(float(w) * (math.erfc((cutoff * x - shift) / math.sqrt(2))
                                      + math.erfc((cutoff * x + shift) / math.sqrt(2))) / 2
                         for x, w in zip(s, mass))

    def root(func):
        low, high = 0.0, 8.0
        for _ in range(55):
            mid = (low + high) / 2
            if func(mid) < 0:
                low = mid
            else:
                high = mid
        return (low + high) / 2

    critical = root(lambda x: .1 / 21 - tails(x, 0))
    ncp = root(lambda x: tails(critical, x) - .8)
    return critical, ncp, lambda x: tails(critical, x)


def _power_entries(mapping):
    if FIXED in mapping:
        yield mapping
    for value in mapping.values():
        if isinstance(value, dict):
            yield from _power_entries(value)


def test_fixed_cutoff_all_generated_contrasts():
    x, terms = _design()
    law = {df: _rank_one(df) for df in (13, 14, 52, 53)}
    generated = [ast.literal_eval(n.value) for n in ast.walk(_symbol(RANK, "_hip_protocol_algebra_fields"))
                 if isinstance(n, ast.Assign) and any(getattr(t, "id", "") == "rank1_ncp" for t in n.targets)]
    assert len(generated) == 1 and set(generated[0]) == set(law)
    for df, (_, ncp, _) in law.items():
        assert abs(generated[0][df] - ncp) < 1e-10
    iid = MDE["mode1_108_independent_run_nested_clones_exact_iid_run_covariance"]
    checked = 0
    for size, key in ((22, "single_stage_22col_genetic_model"), (23, "two_stage_23col_model_with_additive_stage_block_B")):
        design = x[:, :size]
        diag = dict(zip(terms, np.diag(np.linalg.inv(design.T @ design))))
        if size == 23:
            all_pairs = iid[key]["all_15_two_factor_interactions_by_contrast_name"]
            assert set(all_pairs) == set(terms[7:22])
            assert all(row["interaction_pairs"] == [label] for label, row in all_pairs.items())
        for row in _power_entries(iid[key]):
            checked += 1
            labels = row.get("interaction_pairs", ["stage_block_B"])
            var = float(Fraction(row["var_multiplier_rational"].split()[0]))
            assert labels and all(abs(diag[label] - var) < 1e-12 for label in labels)
            se = math.sqrt(var * (64 / 3 + 49 / 6))
            assert set(row[FIXED]) == {str(df) for df in law}
            for df, (_, ncp, power) in law.items():
                for scale in (2, 4):
                    value = row[FIXED][str(df)][f"mde_80pct_{scale}beta_pp"]
                    assert value == round(scale * se * ncp, 2), (labels, df, scale, value)
                    assert power((value - .005) / (scale * se)) < .8 <= power((value + .005) / (scale * se))
    assert checked == len(list(_power_entries(MDE))) and checked >= 21
    cutoff, shift, power = law[13]
    se = 2 * math.sqrt(diag["X5"] * 29.5)
    assert round(cutoff, 7) == 3.3978553
    assert round(power(9.05 / se) * 100, 4) == 61.1143
    assert round(shift * se, 5) == 10.71539 and power(10.71 / se) < .8 <= power(10.72 / se)
    for description in (POWER["multiplicity_and_gate_decision_rule"], BLUEPRINT):
        for token in ("fixed two-sided 0.10/21", "61.1143%", "9.05 pp", "10.71539", "10.72 pp",
                      "BH step-up power depends on the joint alternative"):
            assert token in description
