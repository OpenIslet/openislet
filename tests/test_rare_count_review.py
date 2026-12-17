"""Synthetic arithmetic checks only. The approved pure-bank minimum is exercised on the versioned reader."""
import json
from decimal import Decimal
from math import comb, expm1, floor, fsum, inf, isclose, log, nextafter
from pathlib import Path
import re

import pytest

from scripts import verify_iip0055_hygiene_safecell_minifh_orthogonality as gate
from scripts import wetlab_contract as counts
from scripts import bank_count_review_v1 as v1


ROOT = Path(gate.__file__).resolve().parents[1]
BANK = "MCB_TIER6B_PURE_HPSC_CLONOGENIC_ESCAPE"
FLOOR = 299_573_228
FIXED = {"f": "fixed", "eta": "fixed"}
FINITE_HOLD = "HOLD_GATE5_OQ012_UNQUALIFIED_FINITE_RECOVERY"
SHORT = "HOLD_INCONCLUSIVE_INSUFFICIENT_INDEPENDENT_DENOMINATOR"


def check(ok, detail):
    if not ok:
        raise AssertionError(detail)


def close(actual, expected, tol=2e-13):
    check(isclose(float(actual), expected, rel_tol=tol, abs_tol=0), (actual, expected))


def zero_upper(n, alpha=.05):
    return -expm1(log(alpha) / n)


def lower(k, n, alpha):
    """Invert a short finite binomial sum independently of both production implementations."""
    lo, hi = 0., 1.
    for _ in range(60):
        p = (lo + hi) / 2
        tail = fsum(comb(n, j) * p**j * (1 - p)**(n-j) for j in range(k, n + 1))
        if tail < alpha:
            lo = p
        else:
            hi = p
    return (lo + hi) / 2


def bank(n, eta=1., f=1., k=0, *, name=BANK, cap=1e-8, poisson=True):
    if name == BANK:
        check((cap, poisson) == (1e-8, True), "The bank contract has fixed requirements")
        raw = json.dumps(dict(version=v1.VERSION, endpoint_id=name, k=k, n=n,
                              controls=dict(eta_spike_recovery_l95=eta, f_clonogenic=f))).encode()
        return v1.review(raw)["count_check"]
    return counts.evaluate_rare_event_count_iip0024(
        gate_id=name, k=k, n=n, max_u95_fraction=cap, require_observed_zero=True,
        eta_spike_recovery_l95=eta, f_clonogenic=f, use_poisson_protocol_floor=poisson,
        require_explicit_calibration=True,
    )


def test_marginal_calibration_and_held_illustrations():
    marginal = lower(50, 150, .05)
    close(marginal, .2696103143, 2e-10)
    close(counts.clopper_pearson_lower95_independent(50, 150), marginal)
    check(50 / 150 < .334, "Nominal reference conflated with finite sample")
    for eta, f in ((.334, 1.), (50 / 150, 1.), (marginal, 1.), (.50, .99)):
        out = bank(2_000_000_000, eta, f)
        check(out["status"] == "HOLD_TIER6B_UNQUALIFIED_FRACTION", out)
        check(out["reason"] == "TIER6B_DETECTION_BELOW_0P50_FLOOR", out)
    for eta in (None, False, "0.5", float("nan"), nextafter(.50, 0.)):
        check(bank(2_000_000_000, eta)["status"].startswith("HOLD"), eta)
        check(bank(2_000_000_000, eta, k=1)["status"] == "FAIL_HARD_STOP", eta)
    for eta in (.50, nextafter(.50, 1.)):
        check(bank(2 * FLOOR, eta)["status"] == "PASS", eta)


def test_exact_binomial_and_poisson_are_distinct():
    for n in (299_573_225, 299_573_226, 299_573_227, 299_573_228):
        out = bank(n)
        close(out["u95_binomial"], zero_upper(n))
        close(out["u95_poisson"], -log(.05) / n)
        check((out["u95_binomial"] <= 1e-8) == (n >= 299_573_226), out)
        check((out["u95_poisson"] <= 1e-8) == (n >= FLOOR), out)
        check(out["status"] == ("PASS" if n >= FLOOR else SHORT), out)


def test_pure_bank_integer_floor_versioned_review():
    # The proposed guard retains the minimum while leaving both bounds continuous.
    for n, expected in ((599_146_454, SHORT), (599_146_455, SHORT), (599_146_456, "PASS")):
        out = bank(n, .5)
        close(out["u95_binomial"], zero_upper(n) / .5)
        close(out["u95_poisson"], -log(.05) / (n * .5))
        check(out["status"] == expected, (n, out))
        if n == 599_146_455:
            check(n * .5 == 299_573_227.5 and out["u95_poisson"] < 1e-8, out)
            check(bank(n, .5, name="REFERENCE_COUNT")["status"] == "PASS", "Leaked bank floor")


def test_thinning_and_policy_are_separate():
    expected = zero_upper(920) / .325
    check(zero_upper(299) < .01 < expected, expected)
    close(gate.thinning_u95_decimal(0, 920, 1., .325, FIXED), expected)
    numeric = bank(920, .325, name="REFERENCE_COUNT", cap=.01, poisson=False)
    check(numeric["status"] == SHORT, numeric)
    close(numeric["u95_binomial"], expected)
    check(bank(920, .325)["status"] == "HOLD_TIER6B_UNQUALIFIED_FRACTION", "Bank threshold")
    out = gate_case(920, eta=.325)
    check(out["decision"] == "HOLD", out["reasons"])
    check("HOLD_GATE5_OQ012_UNDERPOWERED_BELOW_299573228_EFFECTIVE_TRIALS" in out["reasons"], out)
    close(out["computed_u95_exact"]["gate5"], expected)
    check(gate_case(920, eta=.299)["decision"] == "FAIL", "Gate 34 recovery threshold")


def test_simultaneous_limits_include_every_finite_factor():
    for f_finite, eta_finite in ((False, False), (True, False), (False, True), (True, True)):
        alpha = .05 / (1 + f_finite + eta_finite)
        cal = dict(FIXED)
        f, eta = 1., 1.
        if f_finite:
            cal["f"] = {"detected": 20, "total": 20}
            f = lower(20, 20, alpha)
        if eta_finite:
            cal["eta"] = {"detected": 50, "total": 150}
            eta = lower(50, 150, alpha)
        expected = zero_upper(920, alpha) / (f * eta)
        close(gate.thinning_u95_decimal(0, 920, 1., 1., cal), expected)
    # Finite evidence cannot raise a lower provided factor.
    close(gate.thinning_u95_decimal(0, 920, .5, 1., {"f": {"detected": 20, "total": 20}, "eta": "fixed"}),
          zero_upper(920, .025) / .5)


def gate_case(n, *, eta=1., f=1., k=0, calibration=FIXED, submitted=None):
    """Use only the existing non-authorising self-test path and an in-memory store."""
    payload, store = gate.make_valid_gate32_bundle(evidence_tier="SYNTHETIC_FIXTURE")
    key = "gate5_panlineage_clonogenic_record"
    record = dict(payload[key])
    record.update(
        tested_cells_n=n, survivor_count_k=k, spike_in_detection_efficiency_eta=eta,
        clonogenic_fraction_f=f, effective_clonogenic_trials_n_eff=floor(Decimal(n) * Decimal(str(eta)) * Decimal(str(f))),
        u95_exact=nextafter(zero_upper(n) / (f * eta), inf) if submitted is None else submitted,
    )
    if calibration == "absent":
        record.pop("factor_calibration")
    else:
        record["factor_calibration"] = calibration
    sealed = gate.seal_upstream_evidence_record_v1(record)
    payload[key] = sealed
    store[sealed["archive_sha256"]] = sealed
    result = gate.evaluate_gate32_hygiene_safecell_minifh_orthogonality(payload, trusted_evidence_store=store)
    check(result["promotion_authorized"] is False, "Synthetic promotion")
    return result


def test_gate34_policy_and_understatement():
    for n, eta, expected in (
        (FLOOR - 1, 1., "HOLD"), (FLOOR, 1., "SYNTHETIC_SELF_TEST_PASS"),
        (599_146_455, .5, "HOLD"), (599_146_456, .5, "SYNTHETIC_SELF_TEST_PASS"),
    ):
        out = gate_case(n, eta=eta)
        check(out["decision"] == expected, (n, out["reasons"]))
    stale = gate_case(1_200_000_000, f=.5, eta=.8, submitted=zero_upper(480_000_000))
    check("FAIL_GATE5_FORGED_OR_UNDERSTATED_CLOPPER_PEARSON_U95" in stale["reasons"], stale)
    check(stale["decision"] == "FAIL", stale["reasons"])
    check(gate_case(1_200_000_000, f=.5, eta=.8)["decision"] == "SYNTHETIC_SELF_TEST_PASS", "Exact control")


def test_finite_recovery_must_support_policy_separately_from_tail():
    cal = {"eta": {"detected": 50, "total": 150}, "f": "fixed"}
    out = gate_case(2_000_000_000, eta=.8, calibration=cal, submitted=1e-8)
    check(out["computed_u95_exact"]["gate5"] < 1e-8, out)
    check(out["decision"] == "HOLD" and FINITE_HOLD in out["reasons"], out["reasons"])
    cal = {"eta": {"detected": 200, "total": 200}, "f": "fixed"}
    for n, decision in ((300_000_000, "HOLD"), (320_000_000, "FAIL"), (500_000_000, "SYNTHETIC_SELF_TEST_PASS")):
        scale = lower(200, 200, .025)
        upper = zero_upper(n, .025) / scale
        out = gate_case(n, calibration=cal, submitted=nextafter(upper, inf))
        close(out["computed_u95_exact"]["gate5"], upper)
        check(out["decision"] == decision, (n, out["reasons"]))
        check((FINITE_HOLD in out["reasons"]) == (n * scale < FLOOR), out["reasons"])


@pytest.mark.parametrize("calibration", (
    None, "absent", {}, {"eta": "fixed"}, {"eta": [], "f": "fixed"},
    {"eta": {"detected": True, "total": 100}, "f": "fixed"},
    {"eta": {"detected": 12, "total": 11}, "f": "fixed"},
    {"eta": {"detected": 0, "total": 100}, "f": "fixed"},
))
def test_missing_or_invalid_calibration_cannot_erase_positive_count(calibration):
    out = gate_case(FLOOR, calibration=calibration)
    check(out["decision"] == "HOLD", out["reasons"])
    check("HOLD_GATE5_OQ012_MISSING_OR_INVALID_FACTOR_CALIBRATION" in out["reasons"], out)
    check(out["computed_u95_exact"].get("gate5") is None, "Unexpected fallback")
    out = gate_case(FLOOR, calibration=calibration, k=1)
    check(out["decision"] == "FAIL", out["reasons"])
    check("FAIL_GATE5_OQ012_NONZERO_SURVIVOR_OR_U95_GT_1E8" in out["reasons"], out)


def test_sorted_lot_requires_both_fractions():
    # Replay the existing synthetic two-fraction arithmetic control with disjoint identifiers.
    scope = dict(product_variant_id="ISLET1_A4_ARM1B", construct_sha256="a" * 64, donor_seedline_id="SYN_BASE",
                 mcb_id="SYN_BANK", lot_id="SYN_LOT", campaign_id="SYN_CAMPAIGN")
    labels = ["enriched_cd31_neg_cd144_neg", "flow_through_and_excluded"]

    def row(index, n, size, successes):
        return dict(
            **scope, endpoint_id="lot_tier6b_sorted_prolif_clonogenic_escape", scope_type="LOT_SCOPE",
            kind="EXACT_INTEGER_COUNT", timepoint="STAGE7_PRE_ASSEMBLY", assay_version="TIER6B_SORTED_LOT_V1",
            unit="clonogenic_opportunities", fraction_id=labels[index], declared_fraction_roster=labels,
            sample_id=f"SYN_{index}", k=0, N=n, w_i=size / 3_000_000_000,
            hpsc_calibrant=[successes, successes], edited_differentiated_calibrant=[successes, successes],
            presort_lineage_panel="CD31_NEG_CD144_NEG_ENDOCRINE_PRE_ASSEMBLY",
            clonogenic_risk_unit="SORTED_SINGLE_CELL_EQUIVALENT_CLONOGENIC_OPPORTUNITY",
            endogenous_denominator_verified=True, endogenous_denominator_basis="MATCHED_UNTREATED_CLONOGENIC_CONTROL",
            untreated_cfu_control=dict(untreated_sample_id=f"SYN_U_{index}", untreated_cfu_colonies_k=4000,
                                       untreated_plated_cells_n=10000),
            presort_mass_balance_reconciled=True, unreconciled_loss_fraction=0.,
            presort_total_input_cells=3_000_000_000, presort_reconciled_loss_cells=0,
            presort_fraction_cells=size, plated_treated_cells_n=(8 * n + 2) // 3,
        )

    def run(records):
        return counts.evaluate_tier6b_per_fraction_thinning_iip0031(records, target_scope=scope, root=ROOT)

    single = row(0, 10_000_000, 3_000_000_000, 20)
    single["declared_fraction_roster"] = labels[:1]
    out = run([single])
    check(out["disposition"] == "HOLD_TIER6B_UNQUALIFIED_FRACTION", out)
    check("FRACTION" in out["reason_code"], out)
    pair = [row(0, 30_000_000, 2_999_700_000, 20), row(1, 100_000, 300_000, 10)]
    out = run(pair)
    check(out["disposition"] == "PASS" and out["m_fractions"] == 2, out)
    close(out["alpha_obs"], .05 / 6)
    close(out["p_lot_U95"], 2.1870701159e-7, 5e-5)
    # Even perfect detection on the larger of two fractions cannot rescue the 10M bound.
    best = zero_upper(10_000_000, out["alpha_obs"])
    close(best, 4.78749e-7, 1e-6)
    check(best > 3e-7, best)
    check(run([pair[0]])["disposition"] == "HOLD_TIER6B_UNQUALIFIED_FRACTION", "Missing second fraction")
    check(run([dict(pair[0], k=1)])["disposition"] == "FAIL_HARD_STOP", "Lost positive-count veto")


def test_per_fraction_rule_in_source_material():
    for rel in ("ISLET-1-BLUEPRINT.md", "docs/STAGE-0-EXECUTION-PLAYBOOK.md", "scripts/rank_islet1_stacks.py"):
        text = (ROOT / rel).read_text(encoding="utf-8")
        check("IIP-0031" in text and "sorted fraction" in text and "10M single pool cannot clear" in text, rel)
        check(re.search(r"30\.1M.{0,110}illustrat", text, re.I), rel)
        check(not re.search(r"routine per-lot quality-control release screen across N_eff\s*=\s*1\.0x10\^7", text, re.I), rel)
        if rel.endswith("PLAYBOOK.md"):
            check(re.search(r"Sorted-Lot Per-Fraction.*30\.1M.*illustrative", text), rel)
        if rel.endswith(".py"):
            check(re.search(r"synthetic benchmark 50/150.*0\.2696103143", text, re.I), rel)


def _raw(eta="0.5", n=599146455, k=0, ident=BANK, **extra):
    obj = dict(version=v1.VERSION, endpoint_id=ident, k=k, n=n,
               controls=dict(eta_spike_recovery_l95="eta", f_clonogenic=1))
    obj.update(extra)
    return json.dumps(obj, sort_keys=True).replace('"eta"', eta).encode()


def test_replay_only_archived_reader_and_both_names():
    old = counts.evaluate_rare_event_count_iip0024(
        gate_id=BANK, k=0, n=599146455, max_u95_fraction=1e-8, require_observed_zero=True,
        eta_spike_recovery_l95=.5, f_clonogenic=1, use_poisson_protocol_floor=True)
    check(old["status"] == "PASS", "historical observation must stay reproducible")
    for ident in (BANK, BANK.lower()):
        receipt = v1.review(_raw(ident=ident))
        check(receipt["count_check"]["status"] == SHORT, receipt)
        check(receipt["status"] == "HOLD" and receipt["release_authorizing"] is False, receipt)


def test_count_reader_requires_original_precision_and_explicit_version():
    for raw in (_raw("0.49999999999999999", 599146456), _raw("1.00000000000000001"),
                _raw(version="other"), _raw(ident="other"), _raw(cap=.01),
                _raw(n=True), _raw(n=599146456.0), _raw(k="0"), _raw(k=False),
                _raw("1e-600"), _raw("NaN"), _raw("Infinity"), _raw("1e-99"),
                _raw(n=599146456).replace(b'{', b'{"k": 0,', 1),
                json.loads(_raw()), None, b''):
        result = v1.review(raw)
        check(result["count_check"]["status"].startswith("HOLD"), result)
        check(not result["release_authorizing"], result)
    for value in ("0.50", "5e-1", "0.5000000000000000000000000001"):
        out = v1.review(_raw(value, 599146456))
        check(out["count_check"]["status"] == "PASS" and out["status"] == "HOLD", out)
    for key in ("1e-600", "1e99999999999999999999", "null", "0", "NaN", "true"):
        out = v1.review(_raw(key, k=1))
        check(out["status"] == "STOP", out)


def test_count_ledger_retains_endpoint_hold_and_stop():
    scope = dict(product_variant_id="ISLET1_A4_ARM1B", construct_sha256="a"*64,
                 donor_seedline_id="SYN_SEED", mcb_id="SYN_BANK")
    target = dict(scope, lot_id="SYN_LOT", device_assembly_id="SYN_DEV", physical_route_id="SUPRAFASCIAL_350UM_CAO2_CATALASE_POUCH")
    for k, n, expected in ((0, 599146455, SHORT), (0, 599146456, "PASS"), (1, 599146456, "FAIL_HARD_STOP")):
        atom = counts.AtomicObservation(
            endpoint_id=BANK.lower(), scope_type="MCB_SCOPE", scope_key=counts.MCBScopeKey(**scope),
            kind="EXACT_INTEGER_COUNT", value_or_k=k, se_or_n=n, campaign_id="SYN_CAMPAIGN",
            sample_unit_id="SYN_UNIT", controls={"eta_spike_recovery_l95": .5, "f_clonogenic": 1})
        def evaluate(raw):
            return v1.review_ledger([{"atoms": [atom]}], target, campaign="SYN_CAMPAIGN",
                                    originals={atom.atom_sha256: raw})
        def source(eta="0.5", **change):
            return _raw(eta, n=n, k=k, atom_sha256=atom.atom_sha256, scope={**scope, **change}, sample_unit_id="SYN_UNIT",
                        campaign_id="SYN_CAMPAIGN")
        out = evaluate(source())
        check(out["count_check"]["status"] == expected, out)
        check(out["status"] == ("STOP" if k else "HOLD") and not out["execution_supported"], out)
        if expected == SHORT:
            check(SHORT + ":" + BANK.lower() in out["holds"], out)
        for bad in (None, source("0.49999999999999999"), source(mcb_id="OTHER")):
            out = evaluate(bad)
            check(out["count_check"]["status"] != "PASS", out)
            if k:
                check(out["status"] == "STOP", out)

        mismatch = evaluate(source().replace(atom.atom_sha256.encode(), b"9"*64))
        check(mismatch["count_check"]["status"] != "PASS", mismatch)
        if k:
            missing = v1.review_ledger([{"atoms": [atom]}], target, campaign="SYN_CAMPAIGN", originals=None)
            check(missing["status"] == "STOP", missing)
        if expected == SHORT:
            positive = counts.AtomicObservation(
                endpoint_id=BANK, scope_type="MCB_SCOPE", scope_key=counts.MCBScopeKey(**scope),
                kind="EXACT_INTEGER_COUNT", value_or_k=1, se_or_n=n, campaign_id="SYN_CAMPAIGN",
                sample_unit_id="SYN_POSITIVE", controls={"eta_spike_recovery_l95": .5, "f_clonogenic": 1})
            for atoms in ([positive, atom], [atom, positive]):
                result = v1.review_ledger([{"atoms": atoms}], target, campaign="SYN_CAMPAIGN",
                                          originals={atom.atom_sha256: source()})
                check(result["status"] == "STOP" and SHORT + ":" + BANK.lower() in result["holds"], result)


def test_exact_decimal_exposure_with_identical_binary_floats():
    below, equal = "0.748933069999999999", "0.74893307"
    check(float(below) == float(equal), "fixture must challenge float rounding")
    for eta, expected in ((below, SHORT), (equal, "PASS")):
        result = v1.review(_raw(eta, 400000000))
        check(result["count_check"]["status"] == expected, result)


def test_duplicate_calibration_holds_without_losing_a_separate_stop():
    for k, status in ((0, 'HOLD'), (1, 'STOP')):
        raw = _raw(n=599146456, k=k).replace(b'"f_clonogenic": 1', b'"f_clonogenic": 1, "f_clonogenic": 1')
        out = v1.review(raw)
        check(out["status"] == status and out["count_check"]["status"] != "PASS", out)
        check(out["inherited_approval"] is False and out["release_authorizing"] is False, out)


def test_replay_import_keeps_a_separately_attributable_stop():
    from scripts import ingest_wetlab_results
    m = ingest_wetlab_results._load_contract_helper_iip0026(ROOT)
    scope = m.MCBScopeKey(product_variant_id="ISLET1_A4_ARM1B", construct_sha256="a"*64,
                          donor_seedline_id="SYN_SEED", mcb_id="SYN_BANK")
    atom = m.AtomicObservation(
        endpoint_id=BANK, scope_type="MCB_SCOPE", scope_key=scope, kind="EXACT_INTEGER_COUNT",
        value_or_k=1, se_or_n=599146456, campaign_id="SYN_CAMPAIGN", sample_unit_id="SYN_UNIT",
        controls={"eta_spike_recovery_l95": .5, "f_clonogenic": 1})
    out = v1.review_atom(None, atom)
    check(out["status"] == "STOP" and out["execution_supported"] is False, out)


@pytest.mark.parametrize("purpose", ["new", "reassess"])
def test_original_json_only_in_either_review_mode(purpose, monkeypatch, capsys):
    import io
    import sys
    for raw, expected in ((_raw(), SHORT), (_raw(n=599146456), 'PASS'), (_raw(k=1), 'FAIL_HARD_STOP')):
        monkeypatch.setattr(sys, 'stdin', io.TextIOWrapper(io.BytesIO(raw)))
        rc = v1.main([purpose])
        out = json.loads(capsys.readouterr().out)
        check(rc == (3 if expected == 'FAIL_HARD_STOP' else 2), out)
        check(out["purpose"] == purpose and out["count_check"]["status"] == expected, out)
        check(not any(out[key] for key in ("inherited_approval", "release_authorizing",
                    "effective_execution_permitted", "bank_qualification_authorized")), out)
