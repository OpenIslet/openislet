"""Decision boundaries use explicit checks so they are exercised under -O too."""
from itertools import product
from math import inf, nextafter

import pytest

from scripts import run_layer5_personalized_patient_compiler as l5
from scripts import verify_iip0041_clinical_h1_cd64t_siglec as h1
from scripts.product_contract import get_product_definition, load_product_contracts


def require(ok, detail):
    if not ok:
        raise AssertionError(detail)


def patient(**overrides):
    return {
        "patient_id": "SYN", "ancestry": "EUR", "nkg2a_neg_kir_educated_nk_fraction": 0.2,
        "pre_existing_gad65_ia2_znt8_t_cell_zscore": 0.2, "ifn1_ish_genetic_risk_percentile": 50.0,
        "sirpa_genotype": "v1/v1", "recipient_anti_hla_e_dsa": False,
        "cmv_nkg2c_adaptive_nk_fraction": 0.2, "recipient_bw4_kir3dl1_educated": False,
        "exact_product_non_hla_and_sct_flow_crossmatch_negative": True, "recipient_cpra_pct": 0,
        "gate0_indirect_dr3_dq8_and_ifng_tnfa_stress_cleared": True,
        "wetlab_stage0_complete_lot_release_verified": True,
        "exact_hlae_sct_serum_crossmatch_negative": True,
        "gate0a_nkg2c_adaptive_nk_cleared": True,
        **overrides,
    }


def route(pt, target):
    out = l5.evaluate_product_scoped_routing_and_stealth_axes_iip_0024(pt, target_product_def=target)
    require(out["clinical_release_eligible"] is False, out)
    return out


def check_both(pt, cleared, qualified=False):
    result = l5.compile_personalized_patient_blueprint(pt)
    sched = route(pt, result["product_definition"])
    require(sched["scheduler_routing_eligible"] is cleared, (pt, sched))
    require(result["in_silico_candidate_routing_cleared"] is cleared, result["all_active_qualification_holds"])
    require(result["lot_release_cleared"] is (qualified and cleared), result["all_active_qualification_holds"])
    return result


@pytest.mark.parametrize("qualified", [False, True])
def test_recipient_evidence_precedence(monkeypatch, qualified):
    if qualified:
        snapshot = l5._product_contract_snapshot
        monkeypatch.setattr(l5, "_product_contract_snapshot", lambda *args: dict(
            snapshot(*args), physical_qualification_status="QUALIFIED"
        ))
    check_both(patient(), True, qualified)
    for dsa, xm in product(("omitted", False, True), ("omitted", None, False)):
        row = patient(recipient_anti_hla_e_dsa=dsa, exact_hlae_sct_serum_crossmatch_negative=xm)
        row = {k: v for k, v in row.items() if v != "omitted"}
        result = check_both(row, False, qualified)
        require(not result["recipient_immune_hazard_panel_explicitly_measured"], row)
    for fraction, nk in product((nextafter(.25, 0), .25, nextafter(.25, inf)), (True, False, None, "omitted", "false")):
        row = patient(cmv_nkg2c_adaptive_nk_fraction=fraction, gate0a_nkg2c_adaptive_nk_cleared=nk)
        if nk == "omitted":
            del row["gate0a_nkg2c_adaptive_nk_cleared"]
        if nk == "false":
            with pytest.raises(ValueError):
                l5.compile_personalized_patient_blueprint(row)
            with pytest.raises(ValueError):
                route(row, l5.compile_personalized_patient_blueprint(patient())["product_definition"])
        else:
            check_both(row, nk is True or (nk is not False and fraction < .25), qualified)
    for change, hold in (
        (dict(recipient_bw4_kir3dl1_educated=True), "HOLD_RECIPIENT_BW4"),
        (dict(recipient_cpra_pct=85, exact_product_non_hla_and_sct_flow_crossmatch_negative=None), "HOLD_HIGH_CPRA"),
        (dict(cd47_sirpa_binding_compromised=True), "HOLD_CD47_SIRPA"),
    ):
        result = check_both(patient(**change), False, qualified)
        require(any(h.startswith(hold) for h in result["all_active_qualification_holds"]), hold)


def test_catalogue_binding_and_typed_axes():
    a = get_product_definition("ISLET1_A4_ARM1B")
    b = get_product_definition("ISLET1_B_SCT_C2_CIITA")
    endo = get_product_definition("ISLET1_B2_5LOCUS_BASE")
    for key, target in (
        ("b_prime_sct_recipient_cd8_mlc_negative", b),
        ("b_prime_sct_exact_product_serum_cdc_adcc_crossmatch_negative", b),
        ("b_prime_sct_kir2ds1_non_activation_cleared", b),
        ("exact_hlae_sct_serum_crossmatch_negative", a),
        ("gate0a_nkg2c_adaptive_nk_cleared", a),
        ("exact_product_non_hla_and_sct_flow_crossmatch_negative", a),
        ("cd47_sirpa_binding_compromised", a),
        ("endogenous_sp1c_hlae_stabilization_verified", endo),
    ):
        for bad in ("INVALID", "false", "", 0, 1, float("nan"), {}, []):
            with pytest.raises(ValueError):
                route(patient(**{key: bad}), target)
    for forgery in (
        dict(a, physical_qualification_status="QUALIFIED"), dict(a, execution_supported=1),
        dict(a, product_variant_id="unknown"), dict(a, product_variant_id=b["product_variant_id"]),
    ):
        with pytest.raises(ValueError):
            route(patient(), forgery)
    with pytest.raises(ValueError):
        route(patient(product_variant_id=b["product_variant_id"]), a)
    with pytest.raises(ValueError):
        route(patient(selected_product_id=b["product_variant_id"]), a)
    with pytest.raises(ValueError):
        route(patient(sirpa_genotype="INVALID"), a)
    fail_b = patient(recipient_kir_ligand_group="C2/C2", b_prime_sct_recipient_cd8_mlc_negative=False)
    require(route(fail_b, a)["scheduler_routing_eligible"], "Inapplicable B gate")
    require(not route(fail_b, b)["scheduler_routing_eligible"], "Failed applicable B gate")
    adverse = route(fail_b, b)
    control = route(dict(fail_b, b_prime_sct_recipient_cd8_mlc_negative=True), b)
    require("HOLD_TARGET_BSCT_CD8_MLC_FAILED_OVERRIDES_COMPOSITE" in adverse["active_holds"], adverse)
    require(control["active_holds"] == ["HOLD_NON_EXECUTABLE_RESEARCH_OR_COMPARATOR_PRODUCT"], control)
    require(not control["scheduler_routing_eligible"], control)
    catalogue = load_product_contracts()["products"]
    blocked = 0
    for target in catalogue:
        out = route(patient(recipient_kir_ligand_group="C1/C1",
                            hlac_4digit_relation="SELF_4DIGIT_MATCH",
                            endogenous_sp1c_hlae_stabilization_verified=True), target)
        if not target["execution_supported"]:
            blocked += 1
            require(not out["scheduler_routing_eligible"], target["product_variant_id"])
    require((len(catalogue), blocked) == (44, 36), blocked)


def test_binding_rejects_unrelated_inputs():
    row = patient()
    reg = l5.compile_personalized_patient_blueprint(row)
    for field, value in product(("recipient_hla_c_genotype_4digit", "recipient_kir_genotype"),
                                (float("nan"), [], {}, "", " ")):
        bad = dict(row, **{field: value})
        with pytest.raises(ValueError):
            l5.compile_personalized_patient_blueprint(bad)
        with pytest.raises(ValueError):
            l5.evaluate_regimen_survival_probability(bad, reg)
    for patch in (
        dict(patient_id="OTHER"), dict(junk=True), dict(product_variant_id="unknown"),
        dict(selected_product_id="ISLET1_B_SCT_C1_CIITA"), dict(plan_architecture_prescribed=""),
        dict(compiled_grna_panel=["UNRELATED"]), dict(selected_fda_deployment_track="UNKNOWN"),
        dict(product_variant_id="unknown", selected_product_id="unknown"),
    ):
        with pytest.raises(ValueError):
            l5.evaluate_regimen_survival_probability(row, dict(reg, **patch))


def test_exact_loading_boundaries():
    block = "host_modifier_genotypes_and_dosing"
    count = "modular_100cm2_omental_cassette_count_at_1500_ieq_cm2"
    for mult, extra, forced in product(range(1, 5), (-1, 0, 1, 7, 8), (True, False)):
        dose = 150000 * mult + extra
        row = patient(prescribed_dose_ieq=dose, single_200cm2_pouch_forced_without_modular_scaling=forced)
        reg = l5.compile_personalized_patient_blueprint(row)
        require(reg[block][count] == mult + (extra > 0), dose)
        overload = "HOLD_SINGLE_POUCH_AREAL_OVERLOAD_EXCEEDS_1500_IEQ_CM2_CHRONIC_CAP"
        require((overload in reg["all_active_qualification_holds"]) is (dose > 300000 and forced), dose)
        l5.evaluate_regimen_survival_probability(row, reg)
        for key in (count, "prescribed_curative_dose_ieq"):
            forged = dict(reg[block], **{key: reg[block][key] + 1})
            with pytest.raises(ValueError):
                l5.evaluate_regimen_survival_probability(row, dict(reg, **{block: forged}))
    with pytest.raises(ValueError):
        l5.compile_personalized_patient_blueprint(patient(prescribed_dose_ieq=300000.1))
    # Both displays round to 1000.0. Only the exact loads differ.
    rows = [patient(prescribed_dose_ieq=d) for d in (300001, 300002)]
    scores = [l5.evaluate_regimen_survival_probability(r, l5.compile_personalized_patient_blueprint(r)) for r in rows]
    require(scores[1] > scores[0], scores)


def test_population_scenarios_do_not_clear_routing():
    checked = set()

    def capture(row):
        reg = l5.compile_personalized_patient_blueprint(row)
        if row["patient_id"].startswith("SIM-"):
            checked.add(row["patient_id"])
            require(not reg["lot_release_cleared"], row)
            require(not reg["in_silico_candidate_routing_cleared"], row)
            require(not route(row, reg["product_definition"])["scheduler_routing_eligible"], row)
        return reg

    out = l5.simulate_10000_patient_global_population_trial(capture)
    require(len(checked) == 10000, len(checked))
    summary = out["editing_complexity_and_manufacturing_sensitivity_audit_v80_009"]
    require(summary["conditional_on_release_qc_mean_standardized_plan_a_survival_pct"] == 92.5019, summary)
    require(summary["conditional_on_release_qc_mean_personalized_survival_pct"] == 97.4963, summary)


def test_blueprint_se_floor():
    from scripts import ingest_wetlab_results as ingest

    for spec in ingest.ENDPOINT_SPECS + ingest.EXTENDED_STAGE0_STAGE1_SPECS:
        sample = {spec[3]: spec[1], spec[4]: .001}
        ingest.run_calibration(sample, True)
        with pytest.raises(ValueError):
            ingest.run_calibration(dict(sample, **{spec[4]: .000999}), True)
        if spec in ingest.EXTENDED_STAGE0_STAGE1_SPECS:
            result = ingest.run_calibration({spec[3]: spec[1]}, True)
            validation = result["measurement_validation"]
            require(validation["defaulted_standard_error_keys"] == [spec[4]], spec[4])
            require(validation["default_se_status"] == "DECLARED_ASSUMPTION_NOT_MEASURED", spec[4])


def test_insulin_use_and_change_are_distinct():
    evaluate = h1.evaluate_bpr06_baseline_attribution
    baseline = dict(age_at_implantation_years=42, baseline_endogenous_c_peptide_measurable=False,
                    baseline_exogenous_insulin_u_per_day=35, baseline_severe_hypo_events_prior_12mo=2,
                    background_care_regimen="SYNTHETIC", post_implant_c_peptide_positive=True, delta_tir_pct=5)
    use = "post_implant_continued_exogenous_insulin"
    for flag, dose, duration in product(("omitted", None, True, False), (0, 25, 35), (None, 0, 30)):
        row = dict(baseline, post_implant_exogenous_insulin_u_per_day=dose)
        if flag != "omitted":
            row[use] = flag
        if duration is not None:
            row["days_off_exogenous_insulin"] = duration
        if ((flag is False and dose > 0) or (flag is True and dose == 0)
                or (duration and dose > 0)):
            with pytest.raises(ValueError):
                evaluate(row)
            continue
        result = evaluate(row)
        require(result["days_off_exogenous_insulin"] == duration, result)
        require(result["sustained_insulin_independence"] is None, result)
        require(result["insulin_dose_reduction_documented"] is (dose < 35), result)
        if flag in (None, "omitted"):
            require(result["attribution_status"] == "ATTRIBUTION_UNRESOLVED", result)
        elif flag is True:
            require(result["attribution_status"].startswith("PARTIAL_"), result)
            require("reduced" not in result["reason"], result)
        else:
            require("ZERO_INSULIN_DOSE_RECORDED" in result["attribution_status"], result)
    for patch in (dict(baseline_endogenous_c_peptide_measurable=True), dict(delta_tir_pct=0)):
        out = evaluate({**baseline, use: True, **patch})
        require(out["attribution_status"] == "ATTRIBUTION_UNRESOLVED", out)
    for patch in (dict(days_off_exogenous_insulin=True), dict(days_off_exogenous_insulin=-1),
                  dict(post_implant_exogenous_insulin_u_per_day=float("nan")), {use: "false"}):
        with pytest.raises(ValueError):
            evaluate({**baseline, **patch})


def test_attested_components_and_safety_are_distinct(tmp_path):
    store = tmp_path / "synthetic.json"
    fields = dict(hba1c_pct=6.6, tir_70_180_pct=85., adjudicated_level3_she_count=0,
                  stimulated_c_peptide_positive=True, stimulated_c_peptide_ng_ml=1.,
                  stimulated_c_peptide_cutoff_ng_ml=.1, followup_days=365.,
                  cgm_coverage_pct=95., tbr_lt70_pct=2., tbr_lt54_pct=.3, tar_gt250_pct=1.)

    def run(patch=None, *, omit=(), n=1, promote=False, after=None):
        rows = [dict(recipient_id=f"R{i}", lot_id=f"L{i // 3}", mcb_id=f"B{i // 9}", followup_months=12.,
                     met_c2b_criteria=True, intercurrent_event="NONE", **fields) for i in range(45)]
        for row in rows[:n]:
            row.update(patch or {})
            for key in omit:
                del row[key]
        # Rebuild attestations and CMC on every mutation. A digest mismatch
        # cannot mask a missed efficacy check in this matrix.
        payload, _ = h1.build_valid_gate28a_reference_bundle(store, rows)
        if after:
            payload["recipients"][0].update(after)
        out = h1.evaluate_gate28a_h1_promotion(payload, trusted_clinical_store=store)
        require(out["promotion_authorized"] is promote, (patch, omit, out["failure_reasons"][:4]))
        require(bool(out["failure_reasons"]) is (not promote), patch)
        return out

    clean = run(promote=True)
    require((clean["k"], clean["n"], clean["distinct_gmp_lots_n"], clean["distinct_mcb_n"]) == (45, 45, 15, 5), clean["k"])
    for n in (1, 23, 45):
        out = run(dict(adjudicated_level3_she_count=1), n=n)
        require(out["k"] == 45 - n, out["k"])
        require(any("met_c2b_criteria" in msg for msg in out["failure_reasons"]), out["failure_reasons"])
    for key in ("hba1c_pct", "tir_70_180_pct", "adjudicated_level3_she_count", "stimulated_c_peptide_ng_ml",
                "stimulated_c_peptide_cutoff_ng_ml", "followup_days", "followup_months"):
        run(omit=[key])
    for patch in (
        dict(hba1c_pct=8.), dict(tir_70_180_pct=70.), dict(stimulated_c_peptide_ng_ml=.05),
        dict(stimulated_c_peptide_ng_ml=.1), dict(followup_days=30), dict(followup_days=None),
        dict(meets_h1_efficacy_override=True), dict(meets_h1_efficacy_override=True, hba1c_pct=8.),
        dict(meets_h1_efficacy_override=True, adjudicated_level3_she_count=1),
        dict(stimulated_c_peptide_cutoff_ng_ml=.2), dict(met_c2b_criteria=False),
        dict(adjudicated_level3_she_count=False),
    ):
        run(patch)
    run(omit=tuple(fields), n=45)
    run(dict(tir_70_180_pct=70.1), promote=True)
    run(dict(followup_days=180, followup_months=6), promote=True)
    coverage = run(dict(cgm_coverage_pct=20.), n=45, promote=True)
    companion = coverage["glycemic_safety_companion_bpr19"]
    require(coverage["k"] == 45 and all(r["incomplete_sensor_followup"] for r in companion["records"]), coverage["k"])
    event = run(dict(intercurrent_event="PRE_LANDMARK_DEATH"), omit=tuple(fields), n=45)
    require(event["k"] == 0 and event["parallel_cmc_ledger_verified"], event["failure_reasons"])
    event = run(dict(intercurrent_event="PRE_LANDMARK_DEATH"), n=45)
    require(event["k"] == 0 and event["glycemic_safety_companion_bpr19"]["n_meeting_h1_efficacy_benchmark"] == 0, event["k"])
    changed = run(after=dict(hba1c_pct=6.5))
    require(not changed["prespecification_attestation_verified"], changed["failure_reasons"])
