"""Deterministic pytest suite for IIP-0059 / DEC-140 / GATE-38 five-transgene joint coverage gate."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SIDE_CONTRACT_PATH = (
    ROOT / "data" / "protocols" / "iip0059_five_transgene_joint_coverage_side_contract_v0.9.0.json"
)
RECEIPT_PATH = (
    ROOT / "data" / "extracted" / "iip0059_five_transgene_joint_coverage_verification_v0.9.0.json"
)
PROTOCOL_PATH = ROOT / "docs" / "GATE-38-FIVE-TRANSGENE-JOINT-COVERAGE-AND-DEPENDENCE-PROTOCOL.md"
VERIFIER_PATH = ROOT / "scripts" / "verify_iip0059_five_transgene_joint_coverage_gate.py"
ARM_MANIFEST_PATH = ROOT / "data" / "protocols" / "wave6_canonical_arm_manifest.json"
GRAVEYARD_PATH = ROOT / "data" / "graveyard" / "idea_graveyard_v0.5.json"
DECISIONS_PATH = ROOT / "docs" / "PROJECT-DECISIONS-LOG.md"
MANIFEST_PATH = ROOT / "manifest.json"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_iip0059_verifier_passes_all_self_tests_and_matches_receipt():
    for flags in (["-B"], ["-O", "-B"]):
        proc = subprocess.run(
            [sys.executable, *flags, str(VERIFIER_PATH), "--check"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=True,
        )
        assert "PASS: GATE-38 (IIP-0059 / DEC-140) self_tests=21/21" in proc.stdout

    receipt = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    assert receipt["overall_status"] == "PASSED"
    assert receipt["self_tests_passed"] == 21
    assert receipt["self_tests_total"] == 21
    assert receipt["live_odds_delta_pp"] == 0.0
    assert receipt["side_contract_sha256"] == _sha256(SIDE_CONTRACT_PATH)


def test_iip0059_side_contract_matches_wave6_arm_manifest():
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    am = json.loads(ARM_MANIFEST_PATH.read_text(encoding="utf-8"))
    arm_ids = {arm_data["product_id"] for arm_data in am["arms"].values()}
    arm_ids.add(am["arms"]["A"]["v090_hygiene_candidate_id"])
    scoped_ids = set(sc["arm_scoping_table"].keys())
    assert arm_ids.issubset(scoped_ids), f"Missing Wave-6 arm IDs: {arm_ids - scoped_ids}"
    assert sc["arm_scoping_table"]["ISLET1_DESIGN_D1B_LEAN_K2"]["active_axes"] == ["PDL1", "SERPINB9", "iCasp8"]
    assert sc["arm_scoping_table"]["ISLET1_ARM_Z_ENSC_V090"]["scope"] == "FULL_5_TRANSGENE"
    assert sc["mathematical_reconciliation"]["blind_p02_cd47_escalation_prohibited"] is True
    assert "iCasp8" in sc["autologous_axis_specifications"]
    assert sc["autologous_axis_specifications"]["iCasp8"]["threshold"] == 0.05


def test_iip0059_cli_evaluate_lot_mode(tmp_path):
    lot_file = tmp_path / "bad_lot.json"
    lot_file.write_text(
        json.dumps(
            {
                "product_id": "ISLET1_DESIGN_A_V080_REF",
                "obs_hour0_cd47_mean_molecules_per_cell": 500000.0,
            }
        ),
        encoding="utf-8",
    )
    proc = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--evaluate-lot", str(lot_file)],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 2
    out = json.loads(proc.stdout)
    assert out["pass"] is False
    assert out["verdict"] == "BLOCK_GY018_CD47_HOUR0_CEILING_UNQUALIFIED"

    # CLI must reject duplicate JSON keys strictly
    dup_file = tmp_path / "dup.json"
    dup_file.write_text('{"product_id": "ISLET1_DESIGN_A_V080_REF", "product_id": "ISLET1_DESIGN_B_V090"}', encoding="utf-8")
    proc_dup = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--evaluate-lot", str(dup_file)],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    assert proc_dup.returncode != 0

    # Zero-SHA CD47 qualification, conflicting joint SE keys, and 10**400 guard
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from scripts import verify_iip0059_five_transgene_joint_coverage_gate as v59

    assert v59._is_strict_finite_real(10 ** 400) is False
    assert v59._is_sha256_hex("0" * 64) is False
    side38 = json.loads((ROOT / "data/protocols/iip0059_five_transgene_joint_coverage_side_contract_v0.9.0.json").read_text(encoding="utf-8"))
    res_se = v59.evaluate_gate38_lot(
        {
            "product_id": "ISLET1_DESIGN_Y_V3",
            "obs_hypoxic_72h_five_transgene_joint_above_threshold_se": 0.01,
            "obs_hypoxic_72h_joint_above_threshold_se": 0.02,
        },
        side38,
    )
    assert res_se["pass"] is False
    assert any("FAIL_CONFLICTING_JOINT_SE_KEYS" in r for r in res_se["reasons"])


def test_iip0059_protocol_anchors_and_zero_lims_invariants():
    text = PROTOCOL_PATH.read_text(encoding="utf-8")
    for tok in [
        "GATE-38",
        "IIP-0059",
        "DEC-140",
        "outcome:changed-blueprint",
        "0.59049",
        "0.91645",
        "495,166",
        "43,437",
        "0.9369",
        "0.2967",
        "PMID:37156915",
        "PMID:26823435",
        "PMID:11106749",
        "PMID:16467844",
        "PMID:11509594",
        "PMID:31068696",
        "PMID:32768386",
        "+0.00 percentage points",
    ]:
        assert tok in text, f"Missing anchor {tok!r} in GATE-38 protocol"

    gy = json.loads(GRAVEYARD_PATH.read_text(encoding="utf-8"))
    # Historical DEC-140 baseline had 36 rules (10 grid + 26 off-grid); allow additive post-DEC-140 growth while asserting zero removals
    assert len(gy["graveyard_entries"]) == 10
    assert len(gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]) >= 26
    assert len(gy["graveyard_entries"]) + len(gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]) >= 36

    if DECISIONS_PATH.exists():
        pdl = DECISIONS_PATH.read_text(encoding="utf-8")
        assert "## DEC-140 —" in pdl
        assert "IIP-0059" in pdl
        assert "GATE-38" in pdl


def test_iip0059_manifest_pins_all_five_artifacts():
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    arts = manifest.get("tracked_artifacts", manifest.get("artifacts", {}))
    for rel in [
        "data/protocols/iip0059_five_transgene_joint_coverage_side_contract_v0.9.0.json",
        "data/extracted/iip0059_five_transgene_joint_coverage_verification_v0.9.0.json",
        "docs/GATE-38-FIVE-TRANSGENE-JOINT-COVERAGE-AND-DEPENDENCE-PROTOCOL.md",
        "scripts/verify_iip0059_five_transgene_joint_coverage_gate.py",
        "tests/test_iip0059_five_transgene_joint_coverage_gate.py",
    ]:
        assert rel in arts, f"Manifest missing {rel}"


def test_iip0059_low04_nonbool_blind_flag_and_cd47_physical_ceiling():
    import importlib.util
    spec = importlib.util.spec_from_file_location("openislet_v59_low04", VERIFIER_PATH)
    assert spec is not None and spec.loader is not None
    v59 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(v59)
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    base_rec = {
        "product_id": "ISLET1_DESIGN_Y_V3",
        "obs_hypoxic_72h_stress_o2_regime": "1PCT_O2_72H_HYPOXIC_ISR",
        "obs_hypoxic_72h_marginal_stress_o2_regime": "1PCT_O2_72H_HYPOXIC_ISR",
        "obs_hour0_cd47_mean_molecules_per_cell": 250_000.0,
        "blind_p02_cd47_escalation_requested": "true",
    }
    res_nb = v59.evaluate_gate38_lot(base_rec, sc)
    assert res_nb["pass"] is False
    assert any("HOLD_INVALID_BLIND_P02_CD47_FLAG" in r for r in res_nb["reasons"])

    res_int = v59.evaluate_gate38_lot({**base_rec, "blind_p02_cd47_escalation_requested": 1}, sc)
    assert res_int["pass"] is False
    assert any("HOLD_INVALID_BLIND_P02_CD47_FLAG" in r for r in res_int["reasons"])

    res_none = v59.evaluate_gate38_lot({**base_rec, "blind_p02_cd47_escalation_requested": None}, sc)
    assert res_none["pass"] is False
    assert any("HOLD_INVALID_BLIND_P02_CD47_FLAG" in r for r in res_none["reasons"])

    rec_huge = {
        **base_rec,
        "blind_p02_cd47_escalation_requested": False,
        "obs_hour0_cd47_mean_molecules_per_cell": 1e12,
        "hypoxic_tsp1_upr_ceiling_qualification": {
            "qualified": True,
            "tsp1_upr_assay_viability_pct": 94.0,
            "assay_receipt_sha256": "a" * 64,
        },
    }
    res_huge = v59.evaluate_gate38_lot(rec_huge, sc)
    assert res_huge["pass"] is False
    assert any("HOLD_UNPHYSICAL_HOUR0_CD47_DENSITY" in r for r in res_huge["reasons"])

    # S2-LOW-06: Reject whitespace-padded donor_id and explicit None on obs_hypoxic_72h_joint_above_threshold_se
    allowed_regime = sc["stress_regime_matching_rule"]["allowed_matched_regimes"][0]
    full_pass = {
        "product_id": "ISLET1_DESIGN_Y_V3",
        "obs_hypoxic_72h_stress_o2_regime": allowed_regime,
        "obs_hypoxic_72h_marginal_stress_o2_regime": allowed_regime,
        "obs_hour0_cd47_mean_molecules_per_cell": 250_000.0,
        "obs_hypoxic_15mmhg_f_isr_translation_ratio": 0.80,
        "obs_hypoxic_15mmhg_f_isr_translation_ratio_se": 0.03,
        "obs_hypoxic_72h_calibration_chains_verified": {ax: True for ax in sc["arm_scoping_table"]["ISLET1_DESIGN_Y_V3"]["active_axes"]},
        "obs_hypoxic_72h_per_axis_marginals_above_threshold": {ax: 0.99 for ax in sc["arm_scoping_table"]["ISLET1_DESIGN_Y_V3"]["active_axes"]},
        "obs_hypoxic_72h_sigma_ln_by_axis": {ax: 0.25 for ax in sc["arm_scoping_table"]["ISLET1_DESIGN_Y_V3"]["active_axes"]},
        "obs_hypoxic_72h_biological_replicate_donors": [
            {"donor_id": "DON-1", "n_cells": 500, "k_passing": 485},
            {"donor_id": "DON-2", "n_cells": 500, "k_passing": 486},
            {"donor_id": "DON-3", "n_cells": 500, "k_passing": 484},
        ],
    }
    assert v59.evaluate_gate38_lot(full_pass, sc)["pass"] is True

    res_ws_donor = v59.evaluate_gate38_lot(
        {
            **full_pass,
            "obs_hypoxic_72h_biological_replicate_donors": [
                {"donor_id": " DON-1 ", "n_cells": 500, "k_passing": 485},
                {"donor_id": "DON-2", "n_cells": 500, "k_passing": 486},
                {"donor_id": "DON-3", "n_cells": 500, "k_passing": 484},
            ],
        },
        sc,
    )
    assert res_ws_donor["pass"] is False
    assert any("HOLD_MALFORMED_DONOR_REPLICATE_WHITESPACE" in r for r in res_ws_donor["reasons"])

    for se_k in ("obs_hypoxic_72h_joint_above_threshold_se", "obs_hypoxic_72h_five_transgene_joint_above_threshold_se"):
        res_none_se = v59.evaluate_gate38_lot({**full_pass, se_k: None}, sc)
        assert res_none_se["pass"] is False
        assert any("HOLD_INVALID_EXTERNAL_SE" in r for r in res_none_se["reasons"]), (se_k, res_none_se)


def test_iip0059_r2_iipc_04_and_gates_02_exact_frechet_boundaries():
    """R2-IIPC-04: Exact Fréchet upper (1200/1260) and lower (65/70) boundaries do not falsely fail; R2-GATES-02: gate_id emitted."""
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from scripts import verify_iip0059_five_transgene_joint_coverage_gate as v59

    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    axes = sc["arm_scoping_table"]["ISLET1_DESIGN_Y_V3"]["active_axes"]
    allowed_regime = sc["stress_regime_matching_rule"]["allowed_matched_regimes"][0]
    base = {
        "product_id": "ISLET1_DESIGN_Y_V3",
        "lot_id": "LOT-FRECHET-EQ",
        "obs_hypoxic_72h_stress_o2_regime": allowed_regime,
        "obs_hypoxic_72h_marginal_stress_o2_regime": allowed_regime,
        "obs_hour0_cd47_mean_molecules_per_cell": 250_000.0,
        "obs_hypoxic_15mmhg_f_isr_translation_ratio": 0.80,
        "obs_hypoxic_15mmhg_f_isr_translation_ratio_se": 0.03,
        "obs_hypoxic_72h_calibration_chains_verified": {ax: True for ax in axes},
        "obs_hypoxic_72h_sigma_ln_by_axis": {ax: 0.25 for ax in axes},
    }

    # Exact upper Fréchet equality: 1200/1260 = 0.9523809523809523 vs round(hi,8)=0.95238095 (diff 2.38e-9 > 1e-9)
    res_hi = v59.evaluate_gate38_lot(
        {
            **base,
            "obs_hypoxic_72h_per_axis_marginals_above_threshold": {ax: 1200 / 1260 for ax in axes},
            "obs_hypoxic_72h_biological_replicate_donors": [
                {"donor_id": "D1", "n_cells": 420, "k_passing": 400},
                {"donor_id": "D2", "n_cells": 420, "k_passing": 400},
                {"donor_id": "D3", "n_cells": 420, "k_passing": 400},
            ],
        },
        sc,
    )
    assert res_hi["pass"] is True, res_hi
    assert res_hi["gate_id"] == "GATE-38" and res_hi["producer_gate_id"] == "GATE-38"
    assert res_hi["lot_id"] == "LOT-FRECHET-EQ" and res_hi["product_id"] == "ISLET1_DESIGN_Y_V3"

    # Exact lower Fréchet equality: 5*(69/70)-4 = 65/70 = 0.92857142857... vs round(lo,8)=0.92857143
    res_lo = v59.evaluate_gate38_lot(
        {
            **base,
            "obs_hypoxic_72h_per_axis_marginals_above_threshold": {ax: 69 / 70 for ax in axes},
            "obs_hypoxic_72h_biological_replicate_donors": [
                {"donor_id": "D1", "n_cells": 700, "k_passing": 650},
                {"donor_id": "D2", "n_cells": 700, "k_passing": 650},
                {"donor_id": "D3", "n_cells": 700, "k_passing": 650},
            ],
        },
        sc,
    )
    assert res_lo["pass"] is True, res_lo
