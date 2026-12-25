"""
CI regression & adversarial verification suite for IIP-0093 / DEC-176:
Gate 32 / Gate 45 Stressed-Debris and Insulin C19S Neoepitope Diagnostic Addendum.
"""

from __future__ import annotations

import ast
import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
VERIFIER_PATH = ROOT / "scripts" / "verify_iip0093_gate32_stressed_debris_c19s_diagnostic.py"
SIDE_CONTRACT_PATH = (
    ROOT / "data" / "protocols" / "iip0093_gate32_stressed_debris_c19s_diagnostic_side_contract_v0.9.0.json"
)
RECEIPT_PATH = (
    ROOT / "data" / "extracted" / "iip0093_gate32_stressed_debris_c19s_diagnostic_verification_v0.9.0.json"
)
GATE32_DOC_PATH = ROOT / "docs" / "GATE-32-ISLET-SHIELD-EPITOPE-COVERAGE-AND-DEBRIS-RECALL-PROTOCOL.md"
GATE45_DOC_PATH = ROOT / "docs" / "GATE-45-GATE32-PARTA-STRATIFIED-PANEL-AND-GATE36-BRIDGE-PROTOCOL.md"
GRAVEYARD_PATH = ROOT / "data" / "graveyard" / "idea_graveyard_v0.5.json"
REG_PATH = ROOT / "data" / "protocols" / "blueprint_spec_registry.json"
BLUEPRINT_PATH = ROOT / "ISLET-1-BLUEPRINT.md"
DECISIONS_PATH = ROOT / "docs" / "PROJECT-DECISIONS-LOG.md"
CITATION_CACHE_PATH = ROOT / "data" / "raw" / "doc_citation_metadata_cache.json"
MANIFEST_PATH = ROOT / "manifest.json"


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _load_verifier():
    spec = importlib.util.spec_from_file_location("verify_iip0093_c19s_test", VERIFIER_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_01_verifier_zero_asserts_self_tests_and_receipt_parity() -> None:
    tree = ast.parse(VERIFIER_PATH.read_text(encoding="utf-8"))
    asserts = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
    assert len(asserts) == 0, f"Verifier must contain zero ast.Assert statements (found {len(asserts)})"

    mod = _load_verifier()
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    live_receipt = mod.build_receipt(sc, repo_root=ROOT)
    disk_receipt = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))

    assert live_receipt["overall_status"] == "PASSED"
    assert live_receipt["self_tests_total"] == 20
    assert live_receipt["self_tests_passed"] == 20
    assert live_receipt["adjudicating"] is False
    assert live_receipt["trackb_atg_triggered"] is False
    assert live_receipt["live_odds_delta_pp"] == 0.0
    assert live_receipt["zero_lims_touch_wetlab_contract_not_imported"] is True
    assert live_receipt["frozen_owning_gate_pins"]["all_matched"] is True
    assert live_receipt["uniprot_p01308_c19s_coordinates"]["all_passed"] is True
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
    assert "PASS: IIP-0093 / DEC-176" in p1.stdout
    assert p1.stdout == p2.stdout


def test_03_cli_evaluate_diagnostic_end_to_end_and_fail_closed(tmp_path: Path) -> None:
    mod = _load_verifier()
    obs_ok = {
        "step1_spr_register1_and_c19s": mod._make_step1_screen(c19s_kd=None, r1_kd=42.0),
        "step2_sc_islet_lcms_c19s": mod._make_step2_lcms(),
        "step3a_part_a_diagnostic_only_groups": {"reagent_provenance": "DEFERRED_PENDING_HUMAN_TCR_CLONING"},
        "step3b_part_b_stressed_debris_paired": {
            "apc_priming_state": "UNSTIMULATED_APC",
            "stress_regimen_class": "SRIVASTAVA_16H_50NG_ML_CYTOKINE_SUBLETHAL",
            "live_cell_antioxidant_control_verified": True,
            "ex_vivo_lysis_oxidation_control_verified": True,
            "donors": mod._make_step3b_donors(n_dq8=5, n_nondq8=4, shield_s_dq8=175.0),
        },
    }
    p_ok = tmp_path / "diag_ok.json"
    p_ok.write_text(json.dumps(obs_ok), encoding="utf-8")
    r_ok = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--evaluate-diagnostic", str(p_ok)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_ok.returncode == 0
    out_ok = json.loads(r_ok.stdout)
    assert out_ok["status"] == "DIAGNOSTIC_IIP0093_EVALUATED_NON_ADJUDICATING"
    assert out_ok["adjudicating"] is False
    assert out_ok["trackb_atg_triggered"] is False
    assert out_ok["v2_round5_unified_gate36_bridge_untouched"] is True
    assert out_ok["step2_sc_islet_lcms_c19s"]["escalate_unstimulated_apc_stressed_part_b"] is True

    # Malformed strict JSON (duplicate key / NaN) and missing stressed pan-class-II ceiling fail closed with exit 2
    for fname, body in (("dup.json", '{"a": 1, "a": 2}'), ("nan.json", '{"x": NaN}')):
        fp = tmp_path / fname
        fp.write_text(body, encoding="utf-8")
        r = subprocess.run(
            [sys.executable, "-B", str(VERIFIER_PATH), "--evaluate-diagnostic", str(fp)],
            capture_output=True,
            text=True,
            check=False,
        )
        assert r.returncode == 2
        d = json.loads(r.stdout)
        assert d["status"] == "HOLD_IIP0093_INVALID_OR_MISSING_INPUT"
        assert d["adjudicating"] is False
        assert d["trackb_atg_triggered"] is False


def test_04_gy010_amended_in_place_preserving_44_rules_and_legacy_tokens() -> None:
    gy = json.loads(GRAVEYARD_PATH.read_text(encoding="utf-8"))
    assert len(gy["graveyard_entries"]) == 10
    assert len(gy["off_grid_molecular_dead_end_guardrails"]["guardrails"]) == 34
    gy10 = next(
        e for e in gy["graveyard_entries"]
        if e["graveyard_id"] == "GRAVEYARD_010_MHC_NULL_INDIRECT_APC_BYSTANDER_BLINDSPOT"
    )
    assert gy10["severity_level"] == "WARN"
    assert gy10["evaluator_logit_delta"] == -0.25
    assert gy10["amended_by_contribution_id"] == "IIP-0093"
    assert gy10["amended_by_decision_id"] == "DEC-176"
    assert gy10["amended_date_utc"] == "2026-12-25"
    assert "41315082" in gy10["supporting_pmids"]
    for tok in (
        "IIP-0050",
        "GATE-32",
        "Gate 45",
        "verify_iip0068_gate32_parta_stratified_and_gate36_bridge.py",
        "IIP-0093",
        "verify_iip0093_gate32_stressed_debris_c19s_diagnostic.py",
        "VEALYLVSG",
    ):
        assert tok in (gy10["why_it_fails"] + " " + gy10["cheapest_falsification_assay"]), f"Missing {tok!r} in GY-010"


def test_05_protocols_registry_citation_cache_and_manifest_parity() -> None:
    g32 = GATE32_DOC_PATH.read_text(encoding="utf-8")
    g45 = GATE45_DOC_PATH.read_text(encoding="utf-8")
    assert "IIP-0093" in g32 and "DEC-176" in g32 and "41315082" in g32 and "VEALYLVSG" in g32
    assert "across `6` arms:" in g32 and "across `783` arms:" not in g32
    assert "IIP-0093" in g45 and "DEC-176" in g45 and "DIAGNOSTIC_ONLY_GROUPS" in g45

    reg = json.loads(REG_PATH.read_text(encoding="utf-8"))
    ver = reg["versioning"]
    assert ver["baseline_schema_version"] == "v0.8.0"
    assert ver["baseline_release_date"] == "2026-11-01"
    assert int(ver["latest_iip"].split("-")[1]) >= 93
    assert int(ver["latest_decision"].split("-")[1]) >= 176
    assert ver["draft_revision"] == "v0.8.0-" + ver["latest_iip"].replace("-", "").lower()
    assert ver["last_updated"] >= "2026-12-25"
    assert len(reg["source_sha256"]) == 16

    bp = BLUEPRINT_PATH.read_text(encoding="utf-8")
    assert "IIP-0093" in bp and "DEC-176" in bp and "PMID:41315082" in bp

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    arts = manifest["artifacts"]
    for rel in (
        "data/protocols/iip0093_gate32_stressed_debris_c19s_diagnostic_side_contract_v0.9.0.json",
        "data/extracted/iip0093_gate32_stressed_debris_c19s_diagnostic_verification_v0.9.0.json",
        "scripts/verify_iip0093_gate32_stressed_debris_c19s_diagnostic.py",
        "tests/test_iip0093_gate32_stressed_debris_c19s_diagnostic.py",
    ):
        assert rel in arts, f"Missing {rel!r} in manifest.json"
        assert arts[rel]["sha256"] == _sha256_file(ROOT / rel)

    if DECISIONS_PATH.is_file():
        dec_text = DECISIONS_PATH.read_text(encoding="utf-8")
        assert "## DEC-176 —" in dec_text and "IIP-0093" in dec_text

    if CITATION_CACHE_PATH.is_file():
        cache = json.loads(CITATION_CACHE_PATH.read_text(encoding="utf-8"))
        rec = cache["pmids"].get("41315082")
        assert rec is not None
        assert rec.get("pubdate_year") == "2026"
        assert "srivastava" in (rec.get("first_author") or "").lower()
