"""Regression gate for IIP-0061 / DEC-142: Layer-1 normative prose parity (extending CHK-12).

Prevents hand-written normative Layer-1 sections in ISLET-1-BLUEPRINT.md (§3.1, §3.2) and
docs/ISLET-1-DERIVATIONS-AND-AUDIT-TABLES.md (§2) from drifting away from the generated
artifacts (`data/extracted/documentation_facts_v0.8.0.json` and
`data/extracted/islet1_combinatorial_pareto_and_ladder_v0.8.0.json`) and live replay of
`scripts/rank_islet1_stacks.py`.

Explicitly excludes tie-break-dependent grid ranks of hard-blocked zero-composite stacks
(such as Epistatic Trap) from brittle integer equality checks, per IIP-0061 / E8.
"""

from __future__ import annotations

import json
import math
import re
import statistics
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BLUEPRINT_MD = ROOT / "ISLET-1-BLUEPRINT.md"
DERIVATIONS_MD = ROOT / "docs" / "ISLET-1-DERIVATIONS-AND-AUDIT-TABLES.md"
DOC_FACTS_JSON = ROOT / "data" / "extracted" / "documentation_facts_v0.8.0.json"
PARETO_JSON = ROOT / "data" / "extracted" / "islet1_combinatorial_pareto_and_ladder_v0.8.0.json"
MANIFEST_JSON = ROOT / "manifest.json"
DECISIONS_LOG = ROOT / "docs" / "PROJECT-DECISIONS-LOG.md"


def _extract_section(text: str, start_heading: str, end_heading: str) -> str:
    start_idx = text.find(start_heading)
    assert start_idx != -1, f"Missing heading {start_heading!r}"
    end_idx = text.find(end_heading, start_idx + len(start_heading))
    assert end_idx != -1, f"Missing end heading {end_heading!r}"
    return text[start_idx:end_idx]


def _fmt4(val: float) -> str:
    return f"{val:.4f}"


def _fmt6(val: float) -> str:
    return f"{val:.6f}"


def _fmt_pct2(val: float) -> str:
    return f"{val * 100.0:.2f}%"


def test_live_rank_replay_matches_generated_layer1_artifacts() -> None:
    """Confirm generated JSON artifacts match live execution of rank_islet1_stacks.py."""
    sys.path.insert(0, str(ROOT / "scripts"))
    import rank_islet1_stacks as rank  # noqa: PLC0415

    _, studies, omics = rank.load_inputs()
    profiles = rank.build_target_evidence_profiles(studies, omics)
    combos = rank.run_combinatorial_multi_gate_search(profiles)

    zero_profiles = {
        g: {
            **p,
            "net_evidence_and_constraint_score": 0.0,
            "net_evidence_ko_score": 0.0,
            "net_evidence_gof_score": 0.0,
            "net_evidence_preserve_score": 0.0,
            "weighted_deleterious_penalty_score": 0.0,
        }
        for g, p in profiles.items()
    }
    zero_by_id = {c["combination_id"]: c for c in rank.run_combinatorial_multi_gate_search(zero_profiles)}

    loaded_logits, struct_logits = [], []
    for c in combos:
        for gate, lv in c["utility_pediatric_early_onset_t1d"]["gate_logits_unrounded"].items():
            loaded_logits.append(lv)
            struct_logits.append(zero_by_id[c["combination_id"]]["utility_pediatric_early_onset_t1d"]["gate_logits_unrounded"][gate])
    delta_logits = [a - b for a, b in zip(loaded_logits, struct_logits)]
    vs = round(statistics.pvariance(struct_logits), 6)
    vd = round(statistics.pvariance(delta_logits), 6)
    vt = round(statistics.pvariance(loaded_logits), 6)
    cov2 = round(vt - vs - vd, 6)

    facts = json.loads(DOC_FACTS_JSON.read_text(encoding="utf-8"))
    ug = facts["layer1"]["sensitivity"]["uniform_grid_pooled_pediatric_gate_logit_variance_decomposition"]
    assert ug["var_structural_priors"] == vs
    assert ug["var_empirical_gene_signal_delta"] == vd
    assert ug["var_total"] == vt
    assert ug["twice_covariance"] == cov2

    pareto = json.loads(PARETO_JSON.read_text(encoding="utf-8"))
    by_step = {s["step_id"]: s for s in pareto["controlled_stepping_stone_ladder"]}
    assert combos[0]["composite_series_system_utility"] == by_step["DESIGN_A_LEAD_4LOCUS"]["composite_score"]
    assert combos[1]["composite_series_system_utility"] == by_step["DESIGN_X_GRID_CHALLENGER"]["composite_score"]
    assert combos[24]["composite_series_system_utility"] == by_step["DESIGN_B1_HLAC_COMPARATOR"]["composite_score"]

    # Audit every public row, including display ties and blocked zeroes.
    exact = "composite_series_system_utility_unrounded"
    score = "composite_series_system_utility"
    counts = Counter((c["is_feasible_candidate"], round(c[exact], 4)) for c in combos)
    assert len(combos) == len(pareto["evaluated_stacks"]) == 2160
    assert all(left[exact] >= right[exact] for left, right in zip(combos, combos[1:]))
    assert all(left[score] >= right[score] for left, right in zip(combos, combos[1:]))
    for row, public in zip(combos, pareto["evaluated_stacks"]):
        assert row["combination_id"] == public["combination_id"]
        assert row[score] == public["composite_score"] == round(row[exact], 4)
        assert row["rank_tie_group_size"] == public["tie_group_size"] == counts[row["is_feasible_candidate"], row[score]]
        if row["is_feasible_candidate"]:
            assert row["unblocked_diagnostic_utility"] == row[score]
        else:
            assert row[exact] == 0.0
            modules = row["combination_id"].split("__")
            values = [
                rank.compute_series_system_utility(*modules, profiles, cohort)["series_system_joint_survival_probability_unrounded"]
                for cohort in ("Pediatric_Early_Onset_T1D", "Adult_Onset_LADA")
            ]
            assert row["unblocked_diagnostic_utility"] == round((values[0] + values[1]) / 2, 4)


def test_private_ranking_exports_match_live_prose_and_projection_arithmetic() -> None:
    """The public bundle omits both private caches by design."""
    if (ROOT / ".openislet_public_bundle").is_file():
        return
    paths = [PARETO_JSON.with_name(name) for name in ("islet1_candidate_stack_rankings.json", "islet1_stack_ranking_v0.5.json")]
    raw = paths[0].read_bytes()
    assert raw == paths[1].read_bytes()
    data = json.loads(raw)
    grid = data["all_evaluated_combinatorial_stacks"]
    public = json.loads(PARETO_JSON.read_text(encoding="utf-8"))["evaluated_stacks"]
    assert len(grid) == len(public) == 2160
    for row, exported in zip(grid, public):
        assert row["combination_id"] == exported["combination_id"]
        assert row["rank_tie_group_size"] == exported["tie_group_size"]
        assert row["composite_series_system_utility"] == exported["composite_score"]
        assert row["composite_series_system_utility"] == round(row["composite_series_system_utility_unrounded"], 4)
    portfolio = data["champion_challenger_portfolio"]
    slots = portfolio["slots"]
    scores = data["odds_composition_and_profile_scope_audit_iip_0003"]["section3_score_and_rank_measure_reconciliation"]
    for key, label in (("A", "Design_A"), ("B", "Design_B_grid_25"), ("X", "Design_X_grid_2")):
        slot = slots[key]
        row = grid[slot["global_rank"] - 1]
        assert row["combination_id"] == slot["matched_combinatorial_search_id"]
        value = round(row["composite_series_system_utility_unrounded"], 4)
        assert slot["composite_series_system_utility"] == scores["overall_50_50_composite_score"][label] == value
        if key != "A":
            assert _fmt4(value) in slot["role"]
    champion = grid[0]["composite_series_system_utility_unrounded"]
    assert f"counterfactual {champion:.4f}" in slots["B"]["role"]
    assert str(grid[1]["composite_series_system_utility_unrounded"]) in slots["X"]["role"]
    projection = portfolio["blueprint_x_stage0_molecular_challenger_spec"][
        "off_grid_molecular_design_x_locus1_and_lamina_counterfactual_projection_muse_r1"
    ]
    logit = grid[0]["utility_pediatric_early_onset_t1d"]["gate_logits_unrounded"]["Gate3_Innate_NK_Macrophage_and_IBMIR_Shield"]
    ratio = (1.0 + math.exp(-logit)) / (1.0 + math.exp(-(logit + 0.20)))
    projected, gain = round(champion * ratio, 4), round((ratio - 1) * 100, 2)
    assert projection["grid_champion_a_composite_utility"] == round(champion, 4)
    assert projection["off_grid_design_x_constitutive_hlae_composite_utility_projection"] == projected
    assert projection["off_grid_design_x_constitutive_hlae_composite_utility_projection_exact_unrounded_inputs"] == projected
    assert projection["relative_composite_gain_over_champion_a_pct"] == gain
    assert projection["relative_composite_gain_over_champion_a_exact_unrounded_inputs_pct"] == gain
    for token in (f"{champion:.4f}", f"{projected:.4f}", f"{gain:+.2f}%", _fmt4(slots["X"]["composite_series_system_utility"])):
        assert token in projection["derivation_note"]
    for stale in ("0.1084", "0.1046", "0.1160", "0.1161", "+7.06%"):
        assert all(stale not in text for text in (slots["X"]["role"], slots["B"]["role"], projection["derivation_note"]))


def test_blueprint_section_3_1_matches_generated_variance_decomposition_and_mc() -> None:
    """ISLET-1-BLUEPRINT.md §3.1 prose and MC table must match documentation_facts_v0.8.0.json."""
    facts = json.loads(DOC_FACTS_JSON.read_text(encoding="utf-8"))
    sens = facts["layer1"]["sensitivity"]
    ug = sens["uniform_grid_pooled_pediatric_gate_logit_variance_decomposition"]
    fs = sens["feasible_subset_and_within_top_tier_variance_decomposition_sol_v80_r2_14"]
    direct_mc = sens.get("direct_output_gate_logit_perturbation_monte_carlo", {})
    shared_mc = sens["shared_parameter_registry_monte_carlo"]

    bp_text = BLUEPRINT_MD.read_text(encoding="utf-8")
    sec31 = _extract_section(bp_text, "### 3.1", "### 3.2")

    # Required current uniform-grid, feasible-subset, K=4/B=0, and top-tier figures
    required_tokens = [
        _fmt6(ug["var_structural_priors"]),
        _fmt6(ug["var_empirical_gene_signal_delta"]),
        _fmt6(ug["twice_covariance"]),
        _fmt6(ug["var_total"]),
        _fmt_pct2(ug["structural_share_of_total_variance"]),
        _fmt6(ug["structural_share_of_total_variance"]),
        _fmt_pct2(ug["twice_covariance_share_of_total_variance"]),
        _fmt6(ug["twice_covariance_share_of_total_variance"]),
        _fmt6(ug["structural_share_of_component_variance_sum"]),
        _fmt6(fs["feasible_var_structural_priors"]),
        _fmt6(fs["feasible_var_empirical_gene_signal_delta"]),
        _fmt6(fs["feasible_var_total"]),
        _fmt6(fs["feasible_structural_share_of_total_variance"]),
        _fmt6(fs["feasible_spearman_rho_loaded_vs_zero_gene_signal"]),
        _fmt6(fs["feasible_k4_b0_var_structural_priors"]),
        _fmt6(fs["feasible_k4_b0_var_empirical_gene_signal_delta"]),
        _fmt6(fs["feasible_k4_b0_var_total"]),
        _fmt6(fs["top_tier_var_structural_priors"]),
        _fmt6(fs["top_tier_var_empirical_gene_signal_delta"]),
        _fmt6(fs["top_tier_var_total"]),
        f"{fs['top_tier_twice_covariance']:.6f}",
        _fmt6(fs["top_tier_structural_share_of_total_variance"]),
        "algebraic variance ratio",
    ]
    for tok in required_tokens:
        assert tok in sec31, f"Missing current Layer-1 §3.1 constant {tok!r} in ISLET-1-BLUEPRINT.md"

    # Superseded 604-study variance constants must not reappear in normative §3.1
    stale_tokens = [
        "0.490084",
        "0.000695",
        "0.013156",
        "97.17%",
        "0.971738",
        "0.998542",
        "0.397292",
        "0.310369",
        "0.129625",
        "0.999482",
        "0.1084",
    ]
    for stale in stale_tokens:
        assert stale not in sec31, f"Superseded Layer-1 §3.1 constant {stale!r} found in ISLET-1-BLUEPRINT.md"

    # Shared-parameter Monte Carlo parity
    for sigma, key in (("0.04", "sigma_shared_param_0.04"), ("0.15", "sigma_shared_param_0.15"), ("0.25", "sigma_shared_param_0.25"), ("0.50", "sigma_shared_param_0.50")):
        ent = shared_mc[key]
        assert f"`{ent['scenario_a_rank1_count']} / {ent['n_monte_carlo_draws']}`" in sec31, f"MC mismatch for {key} A#1"
        assert f"`#{ent['scenario_b_median_rank']:.1f}` (`{ent['scenario_b_rank_min']}–{ent['scenario_b_rank_max']}`)" in sec31, f"MC mismatch for {key} B median/range"

    if direct_mc:
        for key in ("sigma_logit_0.04", "sigma_logit_0.15", "sigma_logit_0.25", "sigma_logit_0.50"):
            if key in direct_mc:
                ent = direct_mc[key]
                assert f"`#{ent['scenario_b_median_rank']:.1f}` (`{ent['scenario_b_rank_min']}–{ent['scenario_b_rank_max']}`)" in sec31, f"Direct MC mismatch for {key}"


def test_blueprint_section_3_2_and_derivations_match_current_layer1_scores() -> None:
    """ISLET-1-BLUEPRINT.md §3.2 and docs/ISLET-1-DERIVATIONS-AND-AUDIT-TABLES.md §2 must agree with Pareto JSON."""
    pareto = json.loads(PARETO_JSON.read_text(encoding="utf-8"))
    by_step = {s["step_id"]: s for s in pareto["controlled_stepping_stone_ladder"]}

    a = by_step["DESIGN_A_LEAD_4LOCUS"]
    x = by_step["DESIGN_X_GRID_CHALLENGER"]
    b = by_step["DESIGN_B1_HLAC_COMPARATOR"]

    bp_text = BLUEPRINT_MD.read_text(encoding="utf-8")
    sec32 = _extract_section(bp_text, "### 3.2", "## 4.")

    for row in (a, x, b):
        for field in ("child_score", "adult_score", "composite_score"):
            tok = _fmt4(row[field])
            assert tok in sec32, f"Missing live §3.2 score {tok} ({row['step_id']}.{field})"

    # Plan B'-SCT counterfactual K=4, B=0 projection must match Scenario A's current composite
    assert re.search(rf"Plan B'-SCT.*counterfactual \$K=4, B=0\$ projection `{re.escape(_fmt4(a['composite_score']))}`", sec32), (
        "Plan B'-SCT counterfactual projection in §3.2 does not match Scenario A live composite"
    )

    # A previous rounded value may recur. Check every score in its own
    # role and reject archived tokens only when no current cell uses them.
    live_scores = {_fmt4(row[key]) for row in (a, x, b) for key in ("child_score", "adult_score", "composite_score")}
    for row, label in ((a, "Scenario A"), (x, "Blueprint X"), (b, "Scenario B")):
        for key in ("child_score", "adult_score", "composite_score"):
            assert f"`{_fmt4(row[key])}` for `{label}`" in sec32

    stale_scores = ["0.1084", "0.1069", "0.1099", "0.1046", "0.1032", "0.1061", "0.0673", "0.0664", "0.0683"]
    for stale in set(stale_scores) - live_scores:
        assert stale not in sec32, f"Superseded score {stale!r} found in normative ISLET-1-BLUEPRINT.md §3.2"

    # Derivations doc §2 must likewise carry live A/X/B composites and Plan B'-SCT projection
    deriv_text = DERIVATIONS_MD.read_text(encoding="utf-8")
    deriv_sec2 = _extract_section(deriv_text, "## 2. Prior-Anchored Scenario Outputs", "## 3. OpenIslet MCP")
    for tok in (_fmt4(a["composite_score"]), _fmt4(x["composite_score"]), _fmt4(b["composite_score"])):
        assert tok in deriv_sec2, f"Missing live score {tok} in ISLET-1-DERIVATIONS-AND-AUDIT-TABLES.md §2"
    for stale in {"0.1084", "0.1046", "0.0673"} - live_scores:
        assert stale not in deriv_sec2, f"Superseded score {stale!r} found in ISLET-1-DERIVATIONS-AND-AUDIT-TABLES.md §2"

    # Blocked zero-composite Epistatic Trap must retain composite 0.0 / 0.0000 without brittle rank-integer pinning
    assert "FLAWED_STACK_CLONAL_STAT1_OR_TYK2_KO_WITH_INDUCIBLE_CHECKPOINTS" in sec32
    assert "FLAWED_STACK_CLONAL_STAT1_OR_TYK2_KO_WITH_INDUCIBLE_CHECKPOINTS" in deriv_sec2


def test_iip0061_manifest_pin_and_dec142_provenance() -> None:
    """Confirm this parity gate is pinned in manifest.json and DEC-142 is logged in full repo."""
    manifest = json.loads(MANIFEST_JSON.read_text(encoding="utf-8"))
    artifacts = manifest.get("artifacts", {})
    assert "tests/test_iip0061_layer1_prose_parity.py" in artifacts

    if DECISIONS_LOG.exists():
        log_text = DECISIONS_LOG.read_text(encoding="utf-8")
        assert "## DEC-142 —" in log_text
        assert "IIP-0061" in log_text
