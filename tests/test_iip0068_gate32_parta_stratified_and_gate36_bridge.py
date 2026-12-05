"""
CI regression & adversarial verification suite for IIP-0068 / DEC-149 / GATE-45:
Gate 32 Part A Operational Unblocked Definition, Stratified On-Target Clopper-Pearson
Adjudication, Off-Target Specificity Control Validation, Unrelated-Recall Control,
and Live Gate 32 -> Gate 36 Producer-Consumer Round-Trip Bridge.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
VERIFIER_PATH = ROOT / "scripts" / "verify_iip0068_gate32_parta_stratified_and_gate36_bridge.py"
SIDE_CONTRACT_PATH = (
    ROOT / "data" / "protocols" / "iip0068_gate32_parta_stratified_and_gate36_bridge_side_contract_v0.9.0.json"
)
RECEIPT_PATH = (
    ROOT / "data" / "extracted" / "iip0068_gate32_parta_stratified_and_gate36_bridge_verification_v0.9.0.json"
)
PROTOCOL_DOC_PATH = ROOT / "docs" / "GATE-45-GATE32-PARTA-STRATIFIED-PANEL-AND-GATE36-BRIDGE-PROTOCOL.md"
GATE32_DOC_PATH = ROOT / "docs" / "GATE-32-ISLET-SHIELD-EPITOPE-COVERAGE-AND-DEBRIS-RECALL-PROTOCOL.md"
GATE32_SCRIPT_PATH = ROOT / "scripts" / "verify_iip0050_islet_shield_coverage_and_debris_gate.py"
GRAVEYARD_PATH = ROOT / "data" / "graveyard" / "idea_graveyard_v0.5.json"
BLUEPRINT_PATH = ROOT / "ISLET-1-BLUEPRINT.md"
DECISIONS_PATH = ROOT / "docs" / "PROJECT-DECISIONS-LOG.md"
MANIFEST_PATH = ROOT / "manifest.json"


def _load_verifier():
    spec = importlib.util.spec_from_file_location("verify_iip0068_gate45_test", VERIFIER_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_01_verifier_self_tests_and_receipt_parity() -> None:
    mod = _load_verifier()
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    live_receipt = mod.build_receipt(sc)
    disk_receipt = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))

    assert live_receipt["overall_status"] == "PASSED"
    assert live_receipt["self_tests_total"] == 32
    assert live_receipt["self_tests_passed"] == 32
    assert live_receipt["live_odds_delta_pp"] == 0.0
    assert live_receipt["zero_lims_touch_wetlab_contract_not_imported"] is True
    assert live_receipt == disk_receipt


def test_02_determinism_under_minus_B_and_minus_O_B() -> None:
    p1 = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--check"],
        capture_output=True,
        text=True,
        check=True,
    )
    p2 = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--check"],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "PASS: GATE-45 (IIP-0068 / DEC-149)" in p1.stdout
    assert p1.stdout == p2.stdout


def test_03_cli_evaluate_assay_and_gate36_bridge_emission(tmp_path: Path) -> None:
    mod = _load_verifier()
    g36 = mod._load_gate36_module()
    obs_ident = {
        "record_id": "REC-GATE45-CLI-TEST-001",
        "product_id": "ISLET1_DESIGN_B_V090",
        "lot_id": "LOT-CLI-SHIELD-001",
        "bank_id": "MCB-B-CLI-001",
        "bank_origin": "allogeneic_hiPSC",
        "construct_manifest_sha256": g36.EXPECTED_FASTA_SHA256,
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
    }
    obs_pass = mod.build_reference_passing_gate45_observation(assay_identity=obs_ident)
    p_pass = tmp_path / "pass.json"
    p_pass.write_text(json.dumps(obs_pass), encoding="utf-8")

    r_pass = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--evaluate-assay", str(p_pass), "--emit-gate36-record"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_pass.returncode == 0
    out_pass = json.loads(r_pass.stdout)
    assert out_pass["verdict"] == "PASS_GATE_45_STRATIFIED_DEBRIS_RECALL_AND_BRIDGE"
    assert out_pass["trackb_atg_triggered"] is False
    g36_rec = out_pass["live_gate32_debris_recall_record"]
    assert g36_rec == out_pass["gate36_live_gate32_debris_recall_record"]
    assert g36_rec["gate_source"] == "GATE-32"
    assert g36_rec["producer_gate_id"] == "GATE-45"
    assert g36_rec["lot_id"] == "LOT-CLI-SHIELD-001"
    assert g36_rec["decision"] == "PASS_DEBRIS_RECALL_FULL_CREDIT"
    assert g36_rec["debris_recall_verdict"] == "PASS_DEBRIS_RECALL_FULL_CREDIT"
    assert g36_rec["unrelated_recall_preserved"] is True
    assert isinstance(g36_rec.get("source_observation_sha256"), str) and len(g36_rec["source_observation_sha256"]) == 64
    assert isinstance(g36_rec.get("enrollment_roster_sha256"), str) and len(g36_rec["enrollment_roster_sha256"]) == 64
    assert isinstance(g36_rec.get("archive_sha256"), str) and len(g36_rec["archive_sha256"]) == 64

    # REM-10: CLI --emit-gate36-record without assay_identity MUST fail closed (no hardcoded LOT-W6-SHIELD-001!)
    obs_no_ident = mod.build_reference_passing_gate45_observation()
    p_noid = tmp_path / "no_ident.json"
    p_noid.write_text(json.dumps(obs_no_ident), encoding="utf-8")
    r_noid = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--evaluate-assay", str(p_noid), "--emit-gate36-record"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_noid.returncode == 2
    assert json.loads(r_noid.stdout)["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    # Strict JSON duplicate key & NaN fail-closed (exit 2, trackb_atg_triggered=False)
    for fname, body in (("dup.json", '{"a": 1, "a": 2}'), ("nan.json", '{"x": NaN}')):
        fp = tmp_path / fname
        fp.write_text(body, encoding="utf-8")
        r = subprocess.run(
            [sys.executable, "-B", str(VERIFIER_PATH), "--evaluate-assay", str(fp)],
            capture_output=True,
            text=True,
            check=False,
        )
        assert r.returncode == 2
        d = json.loads(r.stdout)
        assert d["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"
        assert d["trackb_atg_triggered"] is False


def test_04_gy010_amended_in_place_37_rules_preserved_and_doc_bugs_repaired() -> None:
    gy = json.loads(GRAVEYARD_PATH.read_text(encoding="utf-8"))
    assert len(gy["graveyard_entries"]) == 10
    assert len(gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]) >= 27
    gy10 = next(
        e for e in gy["graveyard_entries"]
        if e["graveyard_id"] == "GRAVEYARD_010_MHC_NULL_INDIRECT_APC_BYSTANDER_BLINDSPOT"
    )
    assert gy10["severity_level"] == "WARN"
    assert gy10["evaluator_logit_delta"] == -0.25
    assert "Gate 45" in gy10["cheapest_falsification_assay"]
    assert "verify_iip0068_gate32_parta_stratified_and_gate36_bridge.py" in gy10["cheapest_falsification_assay"]

    # Confirm line-922 typo fixed in verify_iip0050 and 783-arms corruption fixed in GATE-32 & Blueprint
    g32_src = GATE32_SCRIPT_PATH.read_text(encoding="utf-8")
    assert "~0.7576" not in g32_src
    assert "0.7547" in g32_src

    g32_doc = GATE32_DOC_PATH.read_text(encoding="utf-8")
    assert "across `783` arms:" not in g32_doc
    assert "across `6` arms:" in g32_doc
    assert "GATE-45" in g32_doc

    bp = BLUEPRINT_PATH.read_text(encoding="utf-8")
    assert "1,259` studies / `783` arms" not in bp
    assert "1,259` studies / `7,975` arms" in bp
    assert "GATE-45" in bp

    claude_md = ROOT / "CLAUDE.md"
    if claude_md.exists():
        cm = claude_md.read_text(encoding="utf-8")
        assert "`29` non-empirical/duplicate, `783` arms" not in cm
        assert "`29` non-empirical/duplicate, `7,975` arms" in cm


def test_05_protocol_decisions_and_manifest_pinning() -> None:
    proto = PROTOCOL_DOC_PATH.read_text(encoding="utf-8")
    assert "GATE-45" in proto and "IIP-0068" in proto and "DEC-149" in proto
    assert "part_a_on_target_unblocked_u95 <= 0.30" in proto
    assert "part_a_off_target_unblocked_u95_non_adjudicating" in proto
    if DECISIONS_PATH.exists():
        dec = DECISIONS_PATH.read_text(encoding="utf-8")
        assert "## DEC-149" in dec and "IIP-0068" in dec

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    arts = manifest.get("artifacts", {})
    for rel in (
        "data/protocols/iip0068_gate32_parta_stratified_and_gate36_bridge_side_contract_v0.9.0.json",
        "data/extracted/iip0068_gate32_parta_stratified_and_gate36_bridge_verification_v0.9.0.json",
        "docs/GATE-45-GATE32-PARTA-STRATIFIED-PANEL-AND-GATE36-BRIDGE-PROTOCOL.md",
        "scripts/verify_iip0068_gate32_parta_stratified_and_gate36_bridge.py",
        "tests/test_iip0068_gate32_parta_stratified_and_gate36_bridge.py",
    ):
        assert rel in arts, f"Missing manifest pin: {rel}"
        actual_sha = hashlib.sha256((ROOT / rel).read_bytes()).hexdigest()
        assert arts[rel]["sha256"] == actual_sha, f"SHA mismatch in manifest for {rel}"


def test_06_red_team_mandatory_intake_identity_design_a_ban_and_overflow() -> None:
    mod = _load_verifier()
    assert mod._is_finite_real(10 ** 400) is False

    # Detached evaluation (no intake assay_identity) cannot be late-sealed with arbitrary lot metadata
    obs_det = mod.build_reference_passing_gate45_observation()
    res_det = mod.evaluate_gate45_stratified_debris_and_bridge(obs_det)
    raised = False
    try:
        mod.export_gate36_live_gate32_record(
            res_det,
            record_id="REC-DET",
            lot_id="LOT-SPOOFED-999",
            product_id="ISLET1_DESIGN_B_V090",
            bank_id="BANK-B",
            bank_origin="allogeneic_hiPSC",
            construct_manifest_sha256="a" * 64,
            canonical_arm_manifest_sha256="b" * 64,
            evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB",
        )
    except ValueError as exc:
        raised = "source_assay_identity" in str(exc)
    assert raised, "Detached export_gate36_live_gate32_record must raise ValueError mentioning source_assay_identity"

    # Design A product_id in assay_identity is rejected under REM-30
    obs_a = mod.build_reference_passing_gate45_observation()
    obs_a["assay_identity"] = {
        "record_id": "REC-A",
        "lot_id": "LOT-A-BAD",
        "product_id": "ISLET1_DESIGN_A_V080_REF",
        "bank_id": "BANK-A",
        "bank_origin": "allogeneic_hiPSC",
        "construct_manifest_sha256": "a" * 64,
        "canonical_arm_manifest_sha256": hashlib.sha256(
            (ROOT / "data/protocols/wave6_canonical_arm_manifest.json").read_bytes()
        ).hexdigest(),
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
    }
    res_a = mod.evaluate_gate45_stratified_debris_and_bridge(obs_a)
    assert res_a["exit_code"] != 0
    assert res_a["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    # MEDIUM-09: Lowercase Design A product_id rejected at both intake (L385) and export (L934)
    obs_a_lc = mod.build_reference_passing_gate45_observation()
    obs_a_lc["assay_identity"] = {**obs_a["assay_identity"], "product_id": "islet1_design_a_v080_ref"}
    res_a_lc = mod.evaluate_gate45_stratified_debris_and_bridge(obs_a_lc)
    assert res_a_lc["exit_code"] != 0 and res_a_lc["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT"

    obs_b = mod.build_reference_passing_gate45_observation()
    obs_b["assay_identity"] = {**obs_a["assay_identity"], "product_id": "ISLET1_DESIGN_B_V090"}
    res_b = mod.evaluate_gate45_stratified_debris_and_bridge(obs_b)
    assert res_b["exit_code"] == 0
    # Tampered trackb_atg_triggered=True (top-level or nested in derived_summary) raises ValueError in export_gate36_live_gate32_record
    for tampered_res in (
        dict(res_b, trackb_atg_triggered=True),
        dict(res_b, derived_summary={**res_b["derived_summary"], "trackb_atg_triggered": True}),
    ):
        tb_raised = False
        try:
            mod.export_gate36_live_gate32_record(tampered_res)
        except ValueError as exc:
            tb_raised = "trackb_atg_triggered" in str(exc)
        assert tb_raised, "export_gate36_live_gate32_record must raise ValueError when trackb_atg_triggered is not False"

    # LOW-01: Part B flare & cytotoxicity verdicts preserved verbatim (not swallowed into HOLD_INVALID_OR_MISSING_INPUT)
    obs_flare = mod.build_reference_passing_gate45_observation()
    for d in obs_flare["part_b_six_arm_deconvolution"]["donors"]:
        d["six_arm_ifng_pg_ml"]["islet_shield_cocktail"] = d["six_arm_ifng_pg_ml"]["no_block_vehicle"] * 1.6
    res_flare = mod.evaluate_gate45_stratified_debris_and_bridge(obs_flare)
    assert res_flare["verdict"] == "HOLD_SHIELD_EXACERBATED_DEBRIS_FLARE"

    obs_cyto = mod.build_reference_passing_gate45_observation()
    for d in obs_cyto["part_b_six_arm_deconvolution"]["donors"]:
        d["six_arm_ifng_pg_ml"]["islet_shield_cocktail"] = 1.0
    res_cyto = mod.evaluate_gate45_stratified_debris_and_bridge(obs_cyto)
    assert res_cyto["verdict"] == "HOLD_SHIELD_CYTOTOXIC_BELOW_PAN_CLASS_II_FLOOR"

    # S2-LOW-03: Raw GATE-45 output emits canonical producer_gate_id="GATE-45"; whitespace-padded assay_identity fields rejected
    assert res_b["producer_gate_id"] == "GATE-45"
    for pad_fld in ("lot_id", "product_id", "bank_id", "record_id", "evidence_tier"):
        obs_ws = mod.build_reference_passing_gate45_observation()
        obs_ws["assay_identity"] = {**obs_b["assay_identity"], pad_fld: f" {obs_b['assay_identity'][pad_fld]} "}
        res_ws = mod.evaluate_gate45_stratified_debris_and_bridge(obs_ws)
        assert res_ws["exit_code"] == 2 and res_ws["verdict"] == "HOLD_INVALID_OR_MISSING_INPUT", (pad_fld, res_ws)
        assert any("whitespace" in r.lower() for r in res_ws["reasons"]), res_ws["reasons"]
