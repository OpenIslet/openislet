"""Cross-source identity and conservative evidence checks. No generated files or release actions."""
from __future__ import annotations

from copy import deepcopy
import json
from pathlib import Path
import re
import subprocess
import sys
from unittest.mock import patch

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
try:
    import build_blueprint_spec_registry as builder
    import product_contract as products
    import verify_iip0043_wholegraft_gate0v_and_calibration as gate0v
    import verify_iip0055_hygiene_safecell_minifh_orthogonality as hygiene
    import verify_iip0069_open_track_fto as policy
    import verify_iip0080_shared_switch_promoter_phi_sensitivity as paired
    import verify_iip0081_onull_innate_gate_and_h2_sensitivity as innate
    import verify_stage0_master_gate_topology as gates
    import verify_track2_v2_open80 as ws7
finally:
    sys.path.pop(0)


def check(value, expected):
    if type(value) is not type(expected) or value != expected:
        raise AssertionError(f"{value!r} != {expected!r}")


def read(path):
    return json.loads((ROOT / path).read_text())


TOPOLOGY = read("data/protocols/stage0_master_gate_topology_v0.9.1.json")
MANIFEST = read("data/protocols/wave6_canonical_arm_manifest.json")
REGISTRY = read(products.CONTRACT_PATH)


def fixture_registry(tmp_path, product):
    payload = deepcopy(REGISTRY)
    payload["products"] = [product if p.get("wave6_arm_id") == product["wave6_arm_id"] else p
                           for p in payload["products"]]
    target = tmp_path / products.CONTRACT_PATH
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(payload))


def test_candidate_is_neither_frozen_a_nor_executable(tmp_path):
    arm = MANIFEST["arms"]["A"]
    frozen, candidate = arm["product_id"], arm["v090_hygiene_candidate_id"]
    ref = products.get_product_definition(frozen, ROOT)
    check(any("Gate 34" in gate for gate in ref["pending_assay_gates"]), False)
    base, store = hygiene.make_valid_gate32_bundle("A", evidence_tier="SYNTHETIC_FIXTURE", arm_manifest=MANIFEST)
    for pid in (frozen, candidate):
        for route in ("R1", "R2"):
            required = gates.compute_required_gates(TOPOLOGY, arm_code="A", route_id=route, product_id=pid)
            check("GATE-34" in required["required_gates"], pid == candidate)
        result = hygiene.evaluate_gate32_hygiene_safecell_minifh_orthogonality(
            dict(base, product_id=pid), arm_manifest=MANIFEST, trusted_evidence_store=store)
        check(result["verdict"], "FAIL" if pid == frozen else "SYNTHETIC_SELF_TEST_PASS")
        check(result["promotion_authorized"], False)
        result = gate0v.evaluate_wholegraft_gate0v_and_stress_ap1903({"product_variant_id": pid}, openislet_root=ROOT)
        check("HOLD_GATE0V_UNREGISTERED_PRODUCT_VARIANT_ID" in result["holds"], pid == candidate)
        check(result["release_authorizing"], False)
    with pytest.raises(ValueError, match="Unknown product"):
        products.get_product_definition(candidate, ROOT)
    for kind in ("alias", "canonical"):
        forged = deepcopy(ref)
        if kind == "alias":
            forged["aliases"].append(candidate)
        else:
            forged["product_variant_id"] = candidate
        with pytest.raises(ValueError, match="Reserved" if kind == "alias" else "family"):
            products.validate_product_definition(forged)
        root = tmp_path / kind
        fixture_registry(root, forged)
        with pytest.raises(ValueError):
            products.get_product_definition(candidate, root, require_staged_fastas=False)
        check(gate0v.resolve_canonical_product_variant(candidate, openislet_root=root), None)
        if kind == "canonical":
            check(gate0v.resolve_canonical_product_variant("WAVE6_ARM_A", openislet_root=root), None)


@pytest.mark.parametrize("arm", "ABXYDZ")
def test_manifest_locus_declarations_survive_every_loader(arm, tmp_path):
    manifest = MANIFEST["arms"][arm]
    product = products.get_product_definition(manifest["product_id"], ROOT)
    topology = product["cassette_topology"]
    check(set(topology), set(product["dsb_or_indel_loci"]) | set(product["base_or_prime_edit_loci"]))
    check(list(topology.values()), manifest["loci"])
    check(product["execution_supported"], False)
    for locus, label in topology.items():
        check(label.split(":")[1].startswith(locus + "_"), True)
    products.validate_product_definition_dict(product, ROOT)
    first = next(iter(topology))
    for idx, bad in enumerate((
        {"PLACEHOLDER": "PLACEHOLDER"},
        dict.fromkeys(topology, "unresolved generic summary"),
        {k: k + " placeholder" for k in topology},
        {k: v for k, v in topology.items() if k != first},
        dict(zip(topology, reversed(list(topology.values())))),
    )):
        forged = dict(product, cassette_topology=bad)
        with pytest.raises(ValueError, match="cassette_topology"):
            products.validate_product_definition(forged)
        with pytest.raises(ValueError, match="cassette_topology"):
            products.validate_product_definition_dict(forged, ROOT)
        fixture_registry(tmp_path / str(idx), forged)
        with pytest.raises(ValueError, match="cassette_topology"):
            products.load_product_contracts(tmp_path / str(idx), require_staged_fastas=False)


def test_product_specific_cd47_scope():
    provenance = {
        row["product_variant_id"]: {k for k in ("alleles", "hla_retention", "cassette_topology",
                                               "staged_design_b_donor_reference_binding")
                                    if "CD47" in json.dumps(row.get(k)).upper()}
        for row in REGISTRY["products"]
    }
    check(len(provenance), 44)
    note = (ROOT / "docs/CD47-DENSITY-CEILING-AND-HYPOXIC-TSP1-QUALIFICATION-NOTE.md").read_text()
    for pid in ("ISLET1_B2_5LOCUS_BASE", "ISLET1_B2_5LOCUS_TYK2_PE"):
        check({"alleles", "cassette_topology", "staged_design_b_donor_reference_binding"} <= provenance[pid], True)
        check(any(pid in row and "c5" in row and "Included, research hold" in row for row in note.splitlines()), True)
    for arm in "ABYZ":
        pid = MANIFEST["arms"][arm]["product_id"]
        check("hla_retention" in provenance[pid], True)
        check(any(pid in row and "hla_retention" in row and "Included" in row for row in note.splitlines()), True)
    b1 = "ISLET1_B1_6LOCUS_TYK2_KO_INS"
    # Unresolved proposal key in topology alone does not establish a transgene.
    check(provenance[b1], {"cassette_topology"})
    check(any(b1 in row and "Endogenous only" in row for row in note.splitlines()), True)


@pytest.fixture(scope="module")
def catalog():
    return builder.compile_registry(ROOT)


def test_historical_scores_bind_the_complete_combination(catalog):
    rows = read("data/extracted/islet1_combinatorial_pareto_and_ladder_v0.8.0.json")["controlled_stepping_stone_ladder"]
    ladder = {r["step_id"]: r for r in rows}
    core = {r["canonical_id"]: r for r in catalog["design_catalog"]["reference_track"]["core_3"]}
    for key, k, rank, score, current_k in (("B", 6, 25, 0.067, 4), ("X", 4, 2, 0.1053, 5)):
        parent = core[key]
        historical = parent["historical_layer1_comparator"]
        current = products.get_product_definition(parent["product_id"], ROOT)
        check((current["K"], current["B"]), (current_k, 0))
        check((historical["K"], historical["B"], historical["layer1_grid_rank"],
               historical["layer1_composite_score"]), (k, 1, rank, score))
        row = ladder[historical["step_id"]]
        check(historical["combination_id"], row["combination_id"])
        for name in ("composite_score", "child_score", "adult_score"):
            check("layer1_" + name in parent, False)
            check(historical["layer1_" + name], row[name])
        for mutation in ({"combination_id": row["combination_id"] + "_DIFFERENT"}, {"K": k + 1}, {"B": True}):
            with pytest.raises(RuntimeError, match="Wrong historical"):
                builder._historical_layer1_comparator(key, {row["step_id"]: dict(row, **mutation)})


@pytest.mark.parametrize("axis", [None, "scbeta_methylation", "scbeta_retention", "hpsc_methylation", "hpsc_retention"])
@pytest.mark.parametrize("m,r", [(8, 92), (11, 89), (11.99, 88.01), (12, 88), (13, 87)])
def test_marginal_thresholds_do_not_prove_independence(axis, m, r):
    record = paired._mk_ref_passing_record()
    axes = [axis] if axis else ["scbeta_methylation", "scbeta_retention", "hpsc_methylation", "hpsc_retention"]
    for j, clone in enumerate(record["paired_clones"]):
        delta = 0 if m == 8 else j
        for layer in ("osh1a_switch1", "osh2a_switch2"):
            for name in axes:
                state, measure = name.split("_")
                clone[layer][f"{state}_day60_{measure}_pct"] = m - delta if measure == "methylation" else r + delta
    out = paired.evaluate_g48_02_paired_clone_reporting_record(record)
    check(out["verdict"], "PASS_G48_02_MARGINAL_THRESHOLDS_MET")
    check(out["pass"], True)
    check(out["gy042_revocation_candidate"], False)
    check(out["gy042_auto_revoked"], False)
    check(out["release_authorizing"], False)
    summary = out["paired_summary"]
    check(summary["correlation_review_required"], True)
    for name in axes:
        check(summary["pearson_r_" + name], None if m == 8 else 1.0)
    watched = axes if m >= 12 else []
    check(summary["subthreshold_watch_axes"], watched)
    check(out["warnings"], ["SUBTHRESHOLD_CORRELATED_DRIFT_WATCH:" + ",".join(watched)] if watched else [])


@pytest.mark.parametrize("second", ["hpsc_day60_methylation_pct", "scbeta_day60_methylation_pct",
                                    "hpsc_day60_retention_pct", "scbeta_day60_retention_pct"])
def test_dual_failures_preserve_endpoint_pairing(second):
    record = paired._mk_ref_passing_record()
    clone = record["paired_clones"][0]
    first = "hpsc_day60_methylation_pct"
    clone["osh1a_switch1"][first] = 25.0
    clone["osh2a_switch2"][second] = 70.0 if "retention" in second else 25.0
    out = paired.evaluate_g48_02_paired_clone_reporting_record(record)
    matched = first == second
    check(out["verdict"], "FAIL_G48_02_" + ("MATCHED" if matched else "UNMATCHED") + "_DUAL_LAYER_BREACH")
    for name in ("pass", "gy042_revocation_candidate", "gy042_auto_revoked", "release_authorizing"):
        check(out[name], False)
    check(out["paired_summary"]["matched_dual_layer_failures"], int(matched))
    check(out["paired_summary"]["unmatched_dual_layer_failures"], int(not matched))
    check(out["warnings"], ["NON_CASPASE_CONTROL_STABLE_DESPITE_DUAL_LAYER_BREACH"])
    check(out["paired_summary"]["subthreshold_watch_axes"], [])


def test_internal_gate_matrices():
    for module, minimum in ((innate, 88), (paired, 39)):
        result = module.run_internal_self_tests()
        check(result["all_passed"], True)
        check(result["total"] >= minimum, True)


@pytest.mark.parametrize("module,flag", [(innate, "--evaluate-gate52-record"), (paired, "--evaluate-g48-02-record")])
def test_shadow_cli_reports_identical_failures(tmp_path, module, flag):
    if module is innate:
        record = innate.make_synthetic_valid_gate52_record()
        del record["nk_cytotoxicity"]["resting_arm"]
        for donor in record["nk_cytotoxicity"]["donors"]:
            donor["resting_lysis_pct"] = 99.0
        expected = innate.evaluate_gate52_onull_innate_record(record)
        check(expected["decision"], "FAIL_GATE_52_ONULL_INNATE")
        check("HOLD_MISSING_NK_RESTING_ARM" in expected["hold_reasons"], True)
    else:
        record = paired._mk_ref_passing_record()
        clone = record["paired_clones"][0]
        clone["osh1a_switch1"]["hpsc_day60_methylation_pct"] = 25.0
        clone["osh2a_switch2"]["scbeta_day60_retention_pct"] = 70.0
        expected = paired.evaluate_g48_02_paired_clone_reporting_record(record)
        check(expected["verdict"], "FAIL_G48_02_UNMATCHED_DUAL_LAYER_BREACH")
    path = tmp_path / "record.json"
    path.write_text(json.dumps(record))
    result = subprocess.run([sys.executable, *(["-O"] if sys.flags.optimize else []), "-B",
                             module.__file__, flag, str(path)], text=True, capture_output=True)
    check(result.returncode, 2)
    check(json.loads(result.stdout), expected)


def open_rows(catalog):
    source = catalog["design_catalog"]["open_track"]
    return {item["track2_v2_arm_id"]: item for group in ("core_public_families", "track2_v2_staged_followons")
            for item in source[group] if item["track2_v2_arm_id"]}


def test_all_ws7_scenarios_keep_ordered_tokens_and_separate_inherited_fields(catalog):
    receipt = read("data/extracted/ws7_open80_receipt.json")["earned_track2_v2_iip0073_0076"]
    rows = open_rows(catalog)
    checks = 0
    for group in ("conditional_staged_follow_on_5arm", "frozen_deliverable_earned_core_3arm"):
        for scenario, record in receipt[group]["scenarios"].items():
            for pid, summary in record["arm_marginals"].items():
                tokens = summary["declared_constructs"]
                check(rows[pid]["declared_constructs"], tokens)
                check(rows[pid]["inherited_identity"], builder._ws7_inherited_identity(pid, tokens))
                ws7._validate_canonical_bank_construct_identity(
                    scenario_id=scenario, aname=pid, cleaned_list=tokens, cset=set(tokens),
                    allow_post_gate49_editor_comparator=False)
                if pid == "X-Open-v2":
                    checks += 1
                    check(len(tokens), 8)
                    check(rows[pid]["inherited_identity"]["inherited_edits"], ["HLA_A_KO", "HLA_B_KO", "CIITA_KO"])
                    with pytest.raises(RuntimeError, match="WS7 construct declaration changed"):
                        builder._ws7_inherited_identity(pid, tokens + ["CIITA_KO"])
    check(checks, 8)


def test_immune_states_and_versioned_family_links(catalog):
    later = {r["arm_id"]: r for r in read(
        "data/extracted/iip0085_open80_class0_six_arm_research_frontier_v0.9.1.json")["six_arms"]}
    rows = open_rows(catalog)
    bindings = {
        "D-Open-v2": ("MHC_I_INTACT", "MHC1_INTACT_AUTOLOGOUS", "D-Open", "MHC1_POS"),
        "X-Open-v2": ("MHC_I_INTACT_HLA_C_RETAINED", "MHC1_INTACT_HLA_C_RETAINED", "X-Open", "MHC1_POS"),
        "O-Null-v2": ("MHC_I_NULL_B2M_CIITA_KO", "B2M_NULL_CIITA_NULL", "O-Null", "B2M_NULL"),
        "O-miR-Open": ("MHC_I_ATTENUATED_HLAG1_RETAINED", "MHC1_ATTENUATED_HLAG1", "O-miR-Open", "MHC1_POS"),
        "Arm-Z-Open-EP": ("MHC_I_INTACT_ALLO_EP", "MHC1_INTACT_ALLO_EP", "Arm-Z-Open", "B2M_NULL"),
    }
    check(set(rows), set(bindings))
    check("HLA-A/B KO + CIITA KO" in later["X-Open"]["inherited_v2_edits"], True)
    for pid, (ws7_state, state, family, branch) in bindings.items():
        check(ws7.CANONICAL_BANK_IDENTITY_REGISTRY[pid]["mhc_i_status"], ws7_state)
        check(rows[pid]["inherited_identity"]["immune_state"], state)
        check(later[family]["immune_branch"], branch)
        if pid in policy.DEFERRED_V2_PRODUCTS:
            review = rows[pid]["identity_review"]
            check(review["comparison_arm_id"], family)
            check(review["comparison_immune_branch"], branch)
            check(review["comparison_regimen"], policy.CLASS0)
            check(review["additional_credit_pp"], 0.0)
            check(review["status"], "HOLD_UNRESOLVED_INHERITANCE" if pid == "Arm-Z-Open-EP" else "HOLD_DEFERRED_DONOR")


def test_all_routes_cross_version_controls_and_deferred_holds(catalog):
    rows = open_rows(catalog)
    pairs = {(pid, route) for pid, entry in rows.items() for route in entry["allowed_routes"]}
    check(pairs, {(pid, route) for pid, route in policy.PRODUCT_ROUTE_ALLOWED_GATE_SOURCES if pid in rows})
    check(len(pairs), 16)
    held = 0
    for pid, route in sorted(pairs):
        row = rows[pid]
        spec = policy._make_policy_spec(product_id=pid, target_arm=row["canonical_id"], route=route,
                                        bank_origin=policy.PRODUCT_EXPECTED_BANK_ORIGIN[pid])
        check(spec["inherited_identity"], row["inherited_identity"])
        check(spec["companion_regimen"], row["inherited_identity"]["companion_regimen"])
        check(spec["edited_loci"], ["OSH-1", "OSH-2"])
        check(set(row["allowed_routes"]), set(TOPOLOGY["arm_applicability_matrix"][row["canonical_id"]]["allowed_routes"]))
        result = policy.evaluate_track2_policy_and_hla_screen(spec)
        check(result, policy.evaluate_track2_policy_and_hla_screen(json.dumps(spec)))
        check(result["release_authorizing"], False)
        if pid in ("Arm-Z-Open-EP", "O-miR-Open"):
            held += 1
            check(result["verdict"], "HOLD_GATE46_DEFERRED_V2_IDENTITY")
            check(result["additional_credit_pp"], 0.0)
        else:
            check(result["verdict"], "STAGE0_POLICY_AND_HLA_PRECHECK_NON_AUTHORIZING")
        for key in ("companion_regimen", "inherited_identity"):
            missing = dict(spec)
            del missing[key]
            check(policy.evaluate_track2_policy_and_hla_screen(missing)["verdict"].startswith("FAIL_"), True)
        for field, bad in (
            ("edited_loci", ["chr7:ACTB_3UTR_OpenSwitch2", "chr4:CXCL10_KI(SERPINB9)"]),
            ("construct_id", policy.PRODUCT_DEFAULT_CONSTRUCT_ID["ISLET1_OPEN_DOPEN_V1"]),
            ("inherited_identity", dict(spec["inherited_identity"], immune_state="CONTRADICTORY")),
            ("inherited_identity", dict(spec["inherited_identity"], companion_regimen=policy.CLASS0)),
            ("inherited_identity", dict(spec["inherited_identity"], inherited_edits=["CONTRADICTORY"])),
            ("companion_regimen", None), ("companion_regimen", policy.FORBIDDEN_SHIELD),
            ("companion_regimen", True), ("companion_regimen", policy.CLASS0), ("uses_islet_shield", False),
        ):
            rejected = policy.evaluate_track2_policy_and_hla_screen(dict(spec, **{field: bad}))
            check(rejected["verdict"].startswith("FAIL_"), True)
            check(rejected["release_authorizing"], False)
    check(held, 6)
    legacy = policy._make_policy_spec(product_id="ISLET1_OPEN_OHAPLO_V1", target_arm="Open-M",
                                      bank_origin="allogeneic_hiPSC", route="R2-Open", gate_source="GATE-46-OHAPLO")
    check(policy.evaluate_track2_policy_and_hla_screen(legacy)["verdict"], "STAGE0_POLICY_AND_HLA_PRECHECK_NON_AUTHORIZING")


def test_every_gate52_product_is_audited(catalog):
    # Supply the in-memory compiler result so this also runs before mirror generation.
    original = innate._load_json_strict
    def audit(registry):
        def load(path):
            return registry if path.name == "blueprint_spec_registry.json" else original(path)
        with patch.object(innate, "_load_json_strict", load):
            return innate.audit_blueprint_and_topology_alignment(ROOT)
    out = audit(catalog)
    check(out["alignment_audit_verified"], True)
    required = {k for k, r in TOPOLOGY["arm_applicability_matrix"].items() if "GATE-52" in r["required_base_gates"]}
    check(set(out["gate52_product_identity_audit"]), required)
    for pid in ("O-Null-v2", "Arm-Z-Open-EP"):
        mutated = deepcopy(catalog)
        open_rows(mutated)[pid]["inherited_identity"]["immune_state"] = "CONFLICT"
        with pytest.raises(RuntimeError, match="identity mismatch"):
            audit(mutated)
    mutated = deepcopy(catalog)
    open_rows(mutated)["Arm-Z-Open-EP"]["identity_review"]["additional_credit_pp"] = 0.1
    with pytest.raises(RuntimeError, match="must remain held"):
        audit(mutated)


def test_documented_bounds_and_ordering_against_frozen_predicates():
    # Documentary comparison only. Do not import the production contract.
    contract = (ROOT / "scripts/wetlab_contract.py").read_text()
    blueprint = (ROOT / "ISLET-1-BLUEPRINT.md").read_text()
    playbook = (ROOT / "docs/STAGE-0-EXECUTION-PLAYBOOK.md").read_text()
    for endpoint in ("t50", "t90"):
        phrase = f"U95({endpoint}) <= 3.0 min"
        check(phrase in blueprint and phrase in playbook, True)
        limit = re.search(r"_upper95\('obs_(?:readout2_stepdown_shutoff|gate0m_shutoff)_" + endpoint
                          + r"_min'[^)]*\) > ([\d.]+)", contract)
        check(float(limit[1]), 3.0)
        for point, upper, stop in ((2.99, 2.99, False), (3.0, 3.0, False), (3.0, 3.01, True), (3.01, 3.01, True)):
            check(upper >= point and upper > float(limit[1]), stop)
    check("['obs_readout2_stepdown_shutoff_t50_min'] > validated_stage0['obs_gate0m_shutoff_t90_min']" in contract, True)
    check("t50 < t90" in playbook and "t50 > t90" in playbook, True)
    check("point estimate `<= 5.0%` and a one-sided `U95 <= 5.0%`" in playbook, True)
    for field in ("obs_phagocytosis_index_pct", "obs_complement_c3b_opsonized_phagocytosis_pct"):
        limits = re.search(r"validated_stage0\['" + field + r"'\] <= ([\d.]+) and \w+upper95 > ([\d.]+)", contract)
        check(tuple(map(float, limits.groups())), (5.0, 5.0))
        for point, upper, stop in ((4.99, 4.99, False), (5.0, 5.0, False), (5.0, 5.01, True), (5.01, 5.01, True)):
            check(point > float(limits[1]) or upper > float(limits[2]), stop)
