"""Regression gate for IIP-0066 / DEC-147: Layer-1 registry completeness & pw_base_scale declaration.

Prevents any `plausible_range`-bearing prior or top-level parameter block in
`scripts/rank_islet1_stacks.py` (`COMPLETE_GATE_COEFFICIENT_REGISTRY` and
`ENGINEERING_PRIORS_AND_SENSITIVITY_TABLE`) from going undeclared in the normative
Layer-1 documentation (`docs/ISLET-1-DERIVATIONS-AND-AUDIT-TABLES.md` §2.1,
`ISLET-1-BLUEPRINT.md` §3.1, and `docs/ISLET-1-CANDIDATE-BLUEPRINTS-AND-OPTIMIZER-v0.2.md`).

Also verifies live OAT bounds of `pw_base_scale` against `documentation_facts_v0.8.0.json`
without mutating module state, checks documented retirement of legacy tag `"Finding 083"`,
checks documented MC exclusion rationale for `rank_islet1_stacks.py:3504`, and confirms
`manifest.json` pinning and `DEC-147` provenance.
"""

from __future__ import annotations

import copy
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BLUEPRINT_MD = ROOT / "ISLET-1-BLUEPRINT.md"
DERIVATIONS_MD = ROOT / "docs" / "ISLET-1-DERIVATIONS-AND-AUDIT-TABLES.md"
OPTIMIZER_MD = ROOT / "docs" / "ISLET-1-CANDIDATE-BLUEPRINTS-AND-OPTIMIZER-v0.2.md"
DOC_FACTS_JSON = ROOT / "data" / "extracted" / "documentation_facts_v0.8.0.json"
MANIFEST_JSON = ROOT / "manifest.json"
DECISIONS_LOG = ROOT / "docs" / "PROJECT-DECISIONS-LOG.md"

# Explicit, documented top-level inventory of COMPLETE_GATE_COEFFICIENT_REGISTRY.
# Any new top-level key added to scripts/rank_islet1_stacks.py MUST be declared in
# normative prose and added here deliberately rather than silently slipping past CI.
EXPECTED_GATE_DICT_KEYS = frozenset({
    "Gate1_Maturation_GSIS_and_Paracrine",
    "Gate2A_Allo_Adaptive_T_and_DSA_Stealth",
    "Gate2B_Autoimmune_T1D_Memory_and_Indirect_APC_Stealth",
    "Gate3_Innate_NK_Macrophage_and_IBMIR_Shield",
    "Gate4_Intrinsic_Cytokine_ER_Granzyme_and_Amyloid_Resilience",
    "Gate5_72h_Vascular_Oxygen_and_80yr_Safety",
})

# Grouped auxiliary / fixed display containers documented at group level in normative prose
# (their internal scalar leaves do not carry `plausible_range` bounds).
DOCUMENTED_GROUPED_CONTAINER_ALLOWLIST = frozenset({
    "auxiliary_evaluator_hyperparameters",
    "secondary_ranking_tie_break_and_display_constants",
})

EXPECTED_TOP_LEVEL_REGISTRY_KEYS = (
    {"pw_base_scale", "cross_gate_niche_coupling_note"}
    | EXPECTED_GATE_DICT_KEYS
    | DOCUMENTED_GROUPED_CONTAINER_ALLOWLIST
)


def _load_rank_module():
    scripts_dir = str(ROOT / "scripts")
    if scripts_dir not in sys.path:
        sys.path.insert(0, scripts_dir)
    import rank_islet1_stacks as rank  # noqa: PLC0415

    return rank


def _collect_plausible_range_keys(obj: object, prefix: str = "") -> dict[str, dict]:
    found: dict[str, dict] = {}
    if isinstance(obj, dict):
        if "plausible_range" in obj:
            found[prefix] = obj
        for k, v in obj.items():
            if k == "plausible_range":
                continue
            p = f"{prefix}.{k}" if prefix else str(k)
            found.update(_collect_plausible_range_keys(v, p))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            found.update(_collect_plausible_range_keys(v, f"{prefix}[{i}]"))
    return found


def _extract_section(text: str, start_heading: str, end_heading: str) -> str:
    start_idx = text.find(start_heading)
    assert start_idx != -1, f"Missing heading {start_heading!r}"
    end_idx = text.find(end_heading, start_idx + len(start_heading))
    assert end_idx != -1, f"Missing end heading {end_heading!r}"
    return text[start_idx:end_idx]


def test_registry_top_level_and_plausible_range_inventory_is_complete() -> None:
    """Every top-level key and plausible_range prior must be accounted for and match OAT tornado."""
    rank = _load_rank_module()
    reg = rank.COMPLETE_GATE_COEFFICIENT_REGISTRY
    eng = rank.ENGINEERING_PRIORS_AND_SENSITIVITY_TABLE

    assert set(reg.keys()) == EXPECTED_TOP_LEVEL_REGISTRY_KEYS, (
        f"Unexpected or missing COMPLETE_GATE_COEFFICIENT_REGISTRY top-level keys: "
        f"extra={sorted(set(reg.keys()) - EXPECTED_TOP_LEVEL_REGISTRY_KEYS)}, "
        f"missing={sorted(EXPECTED_TOP_LEVEL_REGISTRY_KEYS - set(reg.keys()))}"
    )

    reg_pr = _collect_plausible_range_keys(reg)
    eng_pr = _collect_plausible_range_keys(eng)

    # Guardrail: grouped auxiliary/display allowlist containers must not silently hide plausible_range priors
    for container in DOCUMENTED_GROUPED_CONTAINER_ALLOWLIST:
        assert not any(k == container or k.startswith(f"{container}.") for k in reg_pr), (
            f"Container {container!r} gained a plausible_range prior without normative declaration"
        )

    assert set(reg_pr.keys()) == {"pw_base_scale"}
    all_pr_names = set(reg_pr.keys()) | set(eng_pr.keys())

    facts = json.loads(DOC_FACTS_JSON.read_text(encoding="utf-8"))
    tornado = facts["layer1"]["sensitivity"]["engineering_priors_plausible_range_tornado_diagnostics"]
    assert set(tornado.keys()) == all_pr_names, (
        f"OAT tornado keys {sorted(tornado.keys())} diverge from live plausible_range priors {sorted(all_pr_names)}"
    )

    # Every plausible_range-bearing prior must appear explicitly in Derivations §2.1
    deriv_text = DERIVATIONS_MD.read_text(encoding="utf-8")
    sec21 = _extract_section(deriv_text, "### 2.1 Global Structural Logit Scale", "## 3. OpenIslet MCP")
    for prior_name in sorted(all_pr_names):
        assert prior_name in sec21, f"plausible_range prior {prior_name!r} missing from Derivations §2.1"


def test_pw_base_scale_normative_prose_parity_across_all_three_docs() -> None:
    """pw_base_scale value, bounds, OAT swings, Finding 083 retirement, and MC exclusion rationale must match live JSON."""
    facts = json.loads(DOC_FACTS_JSON.read_text(encoding="utf-8"))
    pw_oat = facts["layer1"]["sensitivity"]["engineering_priors_plausible_range_tornado_diagnostics"]["pw_base_scale"]

    pt_str = f"{pw_oat['point_estimate']:.2f}"
    lo_str = f"{pw_oat['plausible_range'][0]:.2f}"
    hi_str = f"{pw_oat['plausible_range'][1]:.2f}"
    a_lo = f"{pw_oat['scenario_a_composite_at_low']:.4f}"
    a_hi = f"{pw_oat['scenario_a_composite_at_high']:.4f}"
    a_sw = f"{pw_oat['scenario_a_composite_swing']:.4f}"
    b_lo = f"{pw_oat['scenario_b_composite_at_low']:.4f}"
    b_hi = f"{pw_oat['scenario_b_composite_at_high']:.4f}"
    b_sw = f"{pw_oat['scenario_b_composite_swing']:.4f}"
    assert pw_oat["scenario_a_remains_rank1_at_both_bounds"] is True

    # 1. Derivations §2.1 carries the complete authoritative declaration
    deriv_sec21 = _extract_section(
        DERIVATIONS_MD.read_text(encoding="utf-8"),
        "### 2.1 Global Structural Logit Scale",
        "## 3. OpenIslet MCP",
    )
    for tok in (
        "pw_base_scale",
        pt_str,
        f"[{lo_str}, {hi_str}]",
        a_lo,
        a_hi,
        a_sw,
        b_lo,
        b_hi,
        b_sw,
        "scenario_a_remains_rank1_at_both_bounds = true",
        "scenario_a_rank1_at_every_grid_point = true",
        "[0.02, 0.20]",
        "0.0294",
        "0.4456",
        "#1 / 2,160",
        "exploratory replay interval",
        "Finding 083",
        "DEC-147",
        "DEC-160",
        "IIP-0078",
        "shared_parameter_registry_monte_carlo",
        "double-counting",
        "secondary_ranking_tie_break_and_display_constants",
        "not retireable by any single Stage-0 readout",
    ):
        assert tok in deriv_sec21, f"Missing required pw_base_scale token {tok!r} in Derivations §2.1"

    # 2. ISLET-1-BLUEPRINT.md §3.1 cross-references and declares pw_base_scale, Finding 083, MC exclusion, and v0.6.9 docstring
    bp_sec31 = _extract_section(
        BLUEPRINT_MD.read_text(encoding="utf-8"),
        "### 3.1",
        "### 3.2",
    )
    for tok in (
        "pw_base_scale",
        pt_str,
        f"[{lo_str}, {hi_str}]",
        a_lo,
        a_hi,
        a_sw,
        b_lo,
        b_hi,
        b_sw,
        "Finding 083",
        "DEC-147",
        "DEC-160",
        "IIP-0078",
        "[0.02, 0.20]",
        "0.0294",
        "0.4456",
        "#1 / 2,160",
        "scenario_a_rank1_at_every_grid_point = true",
        "exploratory replay interval",
        "shared_parameter_registry_monte_carlo",
        "secondary_ranking_tie_break_and_display_constants",
        "v0.6.9",
    ):
        assert tok in bp_sec31, f"Missing required pw_base_scale token {tok!r} in ISLET-1-BLUEPRINT.md §3.1"

    # 3. Optimizer doc §0 declares pw_base_scale, 8 auxiliary groups / 39 scalar leaves, and secondary constants
    opt_text = OPTIMIZER_MD.read_text(encoding="utf-8")
    for tok in (
        "pw_base_scale",
        pt_str,
        f"[{lo_str}, {hi_str}]",
        a_lo,
        a_hi,
        b_lo,
        b_hi,
        "39` scalar leaves",
        "secondary_ranking_tie_break_and_display_constants",
        "DEC-147",
    ):
        assert tok in opt_text, f"Missing required pw_base_scale token {tok!r} in Optimizer doc"


def test_live_pw_base_scale_oat_bounds_reproduce_generated_facts() -> None:
    """Live OAT sweep of pw_base_scale in rank_islet1_stacks.py reproduces documentation_facts_v0.8.0.json."""
    rank = _load_rank_module()
    facts = json.loads(DOC_FACTS_JSON.read_text(encoding="utf-8"))
    pw_oat = facts["layer1"]["sensitivity"]["engineering_priors_plausible_range_tornado_diagnostics"]["pw_base_scale"]

    _, studies, omics = rank.load_inputs()
    profiles = rank.build_target_evidence_profiles(studies, omics)
    base = rank.run_combinatorial_multi_gate_search(profiles)
    chassis_a_id = base[0]["combination_id"]
    chassis_b_id = base[24]["combination_id"]

    orig_pw = copy.deepcopy(rank.COMPLETE_GATE_COEFFICIENT_REGISTRY["pw_base_scale"])
    try:
        lo_val, hi_val = float(orig_pw["plausible_range"][0]), float(orig_pw["plausible_range"][1])
        rank.COMPLETE_GATE_COEFFICIENT_REGISTRY["pw_base_scale"]["logit_value"] = lo_val
        lo_map = {c["combination_id"]: c for c in rank.run_combinatorial_multi_gate_search(profiles)}

        rank.COMPLETE_GATE_COEFFICIENT_REGISTRY["pw_base_scale"]["logit_value"] = hi_val
        hi_map = {c["combination_id"]: c for c in rank.run_combinatorial_multi_gate_search(profiles)}
    finally:
        rank.COMPLETE_GATE_COEFFICIENT_REGISTRY["pw_base_scale"] = orig_pw

    assert lo_map[chassis_a_id]["global_rank_among_all_combinations"] == 1
    assert hi_map[chassis_a_id]["global_rank_among_all_combinations"] == 1
    assert lo_map[chassis_a_id]["composite_series_system_utility"] == pw_oat["scenario_a_composite_at_low"]
    assert hi_map[chassis_a_id]["composite_series_system_utility"] == pw_oat["scenario_a_composite_at_high"]
    assert lo_map[chassis_b_id]["composite_series_system_utility"] == pw_oat["scenario_b_composite_at_low"]
    assert hi_map[chassis_b_id]["composite_series_system_utility"] == pw_oat["scenario_b_composite_at_high"]

    # IIP-0078 / DEC-160: replay the full declared plausible_range [0.05, 0.12] interior grid live
    decl_grid = pw_oat["declared_plausible_range_grid"]
    assert pw_oat["scenario_a_rank1_at_every_grid_point"] is True
    assert pw_oat["first_pw_value_at_which_lead_changes"] is None
    assert decl_grid["interval_status"] == "DECLARED_PLAUSIBLE_RANGE"
    assert decl_grid["interval"] == [lo_val, hi_val]
    assert decl_grid["n_grid_points"] >= 15
    orig_pw_grid = copy.deepcopy(rank.COMPLETE_GATE_COEFFICIENT_REGISTRY["pw_base_scale"])
    try:
        for row in decl_grid["grid_points"]:
            rank.COMPLETE_GATE_COEFFICIENT_REGISTRY["pw_base_scale"]["logit_value"] = float(row["pw"])
            cur_map = {c["combination_id"]: c for c in rank.run_combinatorial_multi_gate_search(profiles)}
            assert cur_map[chassis_a_id]["global_rank_among_all_combinations"] == 1
            assert cur_map[chassis_a_id]["composite_series_system_utility"] == row["scenario_a_composite"]
            assert cur_map[chassis_b_id]["global_rank_among_all_combinations"] == row["scenario_b_rank"]
            assert cur_map[chassis_b_id]["composite_series_system_utility"] == row["scenario_b_composite"]
    finally:
        rank.COMPLETE_GATE_COEFFICIENT_REGISTRY["pw_base_scale"] = orig_pw_grid


def test_iip0066_manifest_pin_and_dec147_provenance() -> None:
    """Confirm this registry-declaration gate is pinned in manifest.json and DEC-147 is logged in full repo."""
    manifest = json.loads(MANIFEST_JSON.read_text(encoding="utf-8"))
    artifacts = manifest.get("artifacts", {})
    assert "tests/test_iip0066_layer1_registry_declaration.py" in artifacts

    if DECISIONS_LOG.exists():
        log_text = DECISIONS_LOG.read_text(encoding="utf-8")
        assert "## DEC-147 —" in log_text
        assert "IIP-0066" in log_text
        assert "pw_base_scale" in log_text
