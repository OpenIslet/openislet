#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Pytest CI regression suite for IIP-0082 / DEC-164 / GY-044 (staging + post-fold-in path compatible)."""
from __future__ import annotations

import ast
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import pytest

HERE = Path(__file__).resolve().parent


def _resolve_artifact(filename: str, repo_subdir: str) -> Path:
    sibling = HERE / filename
    if sibling.is_file():
        return sibling
    folded = HERE.parent / repo_subdir / filename
    if folded.is_file():
        return folded
    raise FileNotFoundError(f"Could not find {filename} in {HERE} or {HERE.parent / repo_subdir}")


SCRIPT_PATH = _resolve_artifact("verify_iip0082_posttranslational_switch_escape_and_phospho_panel.py", "scripts")
RECEIPT_PATH = _resolve_artifact("iip0082_posttranslational_switch_escape_and_phospho_panel_v0.9.1.json", "data/extracted")
DRAFT_PATH = HERE.parent / "docs" / "IIP-0082-POSTTRANSLATIONAL-SWITCH-ESCAPE-AND-PHOSPHO-PANEL.md"


def _load_mod():
    spec = importlib.util.spec_from_file_location("verify_kw_a_mod", str(SCRIPT_PATH))
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Failed to load {SCRIPT_PATH}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(autouse=True)
def _bind_installed_checkout(monkeypatch):
    """Keep an installed archive and its registry in the same checkout.

    The standalone staging layout still requires its external repository.
    """
    if RECEIPT_PATH.parent == HERE.parent / "data" / "extracted":
        monkeypatch.setenv("OPENISLET_REPO", str(HERE.parent))


def test_zero_ast_assert_and_zero_bare_except():
    tree = ast.parse(SCRIPT_PATH.read_text(encoding="utf-8"))
    assert [n for n in ast.walk(tree) if isinstance(n, ast.Assert)] == []
    assert [n for n in ast.walk(tree) if isinstance(n, ast.ExceptHandler) and n.type is None] == []


def test_cli_check_parity_b_and_ob_with_cleanroom_lint():
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    for flags in (["-B"], ["-O", "-B"]):
        cmd = [sys.executable, *flags, str(SCRIPT_PATH), "--check", str(RECEIPT_PATH)]
        out = subprocess.check_output(cmd, env=env, text=True)
        res = json.loads(out)
        assert res["status"] == "PASS"
        assert res["checked_file_sha256"] == hashlib.sha256(RECEIPT_PATH.read_bytes()).hexdigest()
        if RECEIPT_PATH.parent == HERE.parent / "data" / "extracted":
            assert res["checked_role"] == "archive"
        assert res["self_tests_passed"] == 71
        assert res["live_pdb_checks_passed"] == 12


def test_iip0087_successor_only_changes_registry_hashes_and_receipt_digest():
    mod = _load_mod()
    successor = mod._ranker_successor(RECEIPT_PATH.read_bytes(), mod._resolve_repo_root(None))
    receipt = json.loads(successor)
    # Reversing only the two registry references and derived digest must recover
    # the exact IIP-0085 successor, including every previously verified result.
    for section in (receipt, receipt["design_12_kinase_orthogonality_matrix"]):
        assert section["blueprint_spec_registry_sha256"] == mod.CURRENT_REGISTRY_SHA256
        section["blueprint_spec_registry_sha256"] = "8c5cd23657c8d47db2910571afba3bb19c58db0fc045728f9ea7c32a325982b4"
    del receipt["receipt_sha256"]
    payload = json.dumps(receipt, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False)
    receipt["receipt_sha256"] = hashlib.sha256(payload.encode("utf-8")).hexdigest()
    previous = (json.dumps(receipt, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")
    assert hashlib.sha256(previous).hexdigest() == "5cb133658df09af61fa086682a2d54185ab84922209004111a68719436c9d1f4"


def test_detached_archive_is_not_a_current_successor(tmp_path: Path):
    detached = tmp_path / RECEIPT_PATH.name
    detached.write_bytes(RECEIPT_PATH.read_bytes())
    result = subprocess.run(
        [sys.executable, "-B", str(SCRIPT_PATH), "--check", str(detached)],
        capture_output=True, text=True,
    )
    assert result.returncode != 0
    assert "Checked receipt byte mismatch" in result.stderr


def test_successor_rejects_one_byte_registry_drift(tmp_path: Path):
    mod = _load_mod()
    registry = Path("data/protocols/blueprint_spec_registry.json")
    original = (mod._resolve_repo_root(None) / registry).read_bytes()
    (tmp_path / registry).parent.mkdir(parents=True)
    (tmp_path / registry).write_bytes(original + b" ")
    with pytest.raises(RuntimeError, match="Unexpected registry revision"):
        mod._ranker_successor(RECEIPT_PATH.read_bytes(), tmp_path)


def test_cleanroom_lint_installed_draft(tmp_path: Path):
    mod = _load_mod()
    (tmp_path / DRAFT_PATH.name).write_bytes(DRAFT_PATH.read_bytes())
    expected = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))["gy_tbd_graveyard_spec"]["pmids"]
    assert set(expected) == set(mod.EXPECTED_GY_TBD_PMIDS)
    result = mod.lint_cleanroom_directory(tmp_path, expected_draft_pmids=expected)
    assert result["cleanroom_lint_verified"] is True, result
    assert result["scanned_files"] == 1
    assert result["unique_pmids_found"] == len(set(expected) | {"39382088"})
    assert result["draft_pmid_mismatch"] == []
    assert result["orphan_header_pmids"] == []


def test_cleanroom_lint_rejects_empty_dir_and_manifest_integrity_faults():
    mod = _load_mod()
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        empty_res = mod.lint_cleanroom_directory(root, expected_draft_pmids=mod.EXPECTED_GY_TBD_PMIDS)
        assert empty_res["cleanroom_lint_verified"] is False
        assert "MISSING_REQUIRED_DRAFT:IIP-0082-POSTTRANSLATIONAL-SWITCH-ESCAPE-AND-PHOSPHO-PANEL.md" in empty_res["draft_pmid_mismatch"]

        # Mock manifest with an unsupported .csv public file, duplicate path, resolved-path duplicate,
        # parent-traversal root escape, and tampered hash MUST fail
        outside_file = root / "outside.md"
        outside_bytes = b"# outside\n"
        outside_file.write_bytes(outside_bytes)
        snap_root = root / "snap"
        snap_root.mkdir()
        draft_copy = snap_root / "IIP-0082-POSTTRANSLATIONAL-SWITCH-ESCAPE-AND-PHOSPHO-PANEL.md"
        draft_bytes = DRAFT_PATH.read_bytes()
        draft_copy.write_bytes(draft_bytes)
        csv_file = snap_root / "extra_public.csv"
        csv_bytes = b"col1,col2\n1,2\n"
        csv_file.write_bytes(csv_bytes)
        real_dir = snap_root / "real_dir"
        real_dir.mkdir()
        nested_md = real_dir / "nested.md"
        nested_bytes = b"# nested\n"
        nested_md.write_bytes(nested_bytes)
        sym_dir = snap_root / "sym_dir"
        os.symlink(real_dir, sym_dir)
        manifest = snap_root / "mock_manifest.json"
        manifest.write_text(
            json.dumps(
                {
                    "files": [
                        {"path": "IIP-0082-POSTTRANSLATIONAL-SWITCH-ESCAPE-AND-PHOSPHO-PANEL.md", "bytes": len(draft_bytes), "sha256": mod._sha256_bytes(draft_bytes), "public_exportable": True},
                        {"path": "IIP-0082-POSTTRANSLATIONAL-SWITCH-ESCAPE-AND-PHOSPHO-PANEL.md", "bytes": len(draft_bytes), "sha256": mod._sha256_bytes(draft_bytes), "public_exportable": True},
                        {"path": "./IIP-0082-POSTTRANSLATIONAL-SWITCH-ESCAPE-AND-PHOSPHO-PANEL.md", "bytes": len(draft_bytes), "sha256": mod._sha256_bytes(draft_bytes), "public_exportable": True},
                        {"path": "../outside.md", "bytes": len(outside_bytes), "sha256": mod._sha256_bytes(outside_bytes), "public_exportable": True},
                        {"path": "sym_dir/nested.md", "bytes": len(nested_bytes), "sha256": mod._sha256_bytes(nested_bytes), "public_exportable": True},
                        {"path": "real_dir/../IIP-0082-POSTTRANSLATIONAL-SWITCH-ESCAPE-AND-PHOSPHO-PANEL.md", "bytes": len(draft_bytes), "sha256": mod._sha256_bytes(draft_bytes), "public_exportable": True},
                        {"path": "extra_public.csv", "bytes": len(csv_bytes), "sha256": "0" * 64, "public_exportable": True},
                    ]
                }
            ),
            encoding="utf-8",
        )
        mres = mod.lint_cleanroom_directory(snap_root, expected_draft_pmids=mod.EXPECTED_GY_TBD_PMIDS, manifest_path=manifest)
        assert mres["cleanroom_lint_verified"] is False
        assert mres["manifest_duplicate_paths"] == ["IIP-0082-POSTTRANSLATIONAL-SWITCH-ESCAPE-AND-PHOSPHO-PANEL.md"]
        assert mres["manifest_duplicate_resolved_paths"] == ["./IIP-0082-POSTTRANSLATIONAL-SWITCH-ESCAPE-AND-PHOSPHO-PANEL.md"]
        assert mres["manifest_escaped_root_paths"] == [
            "../outside.md",
            "real_dir/../IIP-0082-POSTTRANSLATIONAL-SWITCH-ESCAPE-AND-PHOSPHO-PANEL.md",
            "sym_dir/nested.md",
        ]
        assert mres["manifest_unsupported_files"] == ["extra_public.csv"]
        assert len(mres["manifest_hash_mismatches"]) == 1


def test_double_common_mode_12_design_matrix_and_design_a_396aa():
    mod = _load_mod()
    repo_root = mod._resolve_repo_root(None)
    sw = mod.audit_locked_switch_dna_and_proteins(repo_root)
    assert sw["total_construct_site_checks"] == 43
    assert sw["design_a_396aa_matches_v090_395aa_plus_1gly_linker"] is True
    da_meta = sw["protein_digests"]["Design_A_v080_AAVS1_iCasp9_396aa"]
    assert da_meta["linker_sequence_design_a_v080"] == "SGGGSG"
    assert da_meta["linker_sequence_v090"] == "SGGGS"
    da_s196 = [c for c in sw["checks"] if c["construct"] == "Design_A_v080_AAVS1_iCasp9_396aa" and c["site"] == "CASP9_S196"][0]
    v090_s196 = [c for c in sw["checks"] if c["construct"] == "V090_PROT_ICASP9_WT_395aa" and c["site"] == "CASP9_S196"][0]
    assert da_s196["aa_pos"] == 176
    assert v090_s196["aa_pos"] == 175
    s195_rows = [c for c in sw["checks"] if c["site"] == "CASP9_S195"]
    assert all(r["pmid"] == "15703181" for r in s195_rows)

    mat = mod.audit_12_design_kinase_orthogonality_matrix(repo_root)
    assert mat["total_designs_audited"] == 12
    assert set(mat["double_common_mode_hypothesis_without_dividing_backup"]) == {
        "Open-S",
        "Open-C",
        "O-miR-Open",
        "Arm-Z-Open-EP",
    }
    assert mat["motif_distinct_dividing_cell_backup_arms"] == ["Y", "Z", "Open-N"]
    assert set(mat["metformin_engineered_pdl1_research_flagged_arms"]) == {"A", "B", "X", "Y", "D", "Z"}
    assert "Open-S" in mat["harmine_pka_research_flagged_arms"]


def test_shadow_evaluator_hardened_bypasses_and_rule_c3():
    mod = _load_mod()
    rec = mod._make_valid_record("Open-S")
    rec["conditions"]["B_akt_pka"]["switch_layer_results"]["OSH2_Switch2"]["kill_log10"] = 4.2
    rec["conditions"]["C_cytokine_p38_ikkb"]["switch_layer_results"]["OSH2_Switch2"]["kill_log10"] = 4.2
    rec["concomitant_medications"] = ["Harmine HCl (10 mg/d)", "  "]
    rec["proposed_backup_mutant"] = "iCasp9-S196A"
    rec["neoepitope_screen"] = {
        "tool": "NetMHCpan-4.1",
        "passed": False,
        "iip0017_swissprot_subtraction_done": False,
        "applicable_product": "Open-S",
        "applicable_product_version": "D-Open-v2",
        "evaluated_backup_mutant": "iCasp9-S196A",
        "screen_evidence_ref": "NEO-BAD-1",
        "screened_hla_alleles": ["HLA-A*02:01"],
    }
    res = mod.evaluate_stressed_switch_record(rec)
    assert res["release_authorizing"] is False
    assert res["live_odds_delta_pp"] == 0.0
    assert res["warning_retirement_status"] == "WARNING_REMAINS_OPEN"
    assert "BLANK_CONCOMITANT_MEDICATION_ENTRY" in res["reasons"]
    assert "RESEARCH_INTERACTION_FLAG_HARMINE_PKA_SWITCH_HYPOTHESIS" in res["reasons"]
    assert any("INCOMPATIBLE_BACKUP_MUTANT_FOR_PRODUCT" in r for r in res["reasons"])
    assert any("RULE_C3_FORBIDDEN_TOOL" in r for r in res["reasons"])
    assert "NEOEPITOPE_SCREEN_NOT_PASSED" in res["reasons"]
    assert "OpenSwitch-2[ESR1-S305A]" in res["triggered_backup_comparators"]
    assert "OpenSwitch-2[CASP3-S150A]" in res["triggered_backup_comparators"]
    assert res["panel_designed_antibody_capacity"] == 10
    assert res["applicable_antibodies_measured_count"] == 9
    assert res["inapplicable_checkpoints"] == ["CASP9_pS196"]

    # Bank/paired-group/construct-linked drug clearances vs mismatched bank/paired group
    linked = mod._make_valid_record("Open-S")
    linked["concomitant_medications"] = ["Harmine HCl"]
    linked["drug_interaction_clearances"] = {
        "harmine_specific_switch_kill_cleared": True,
        "harmine_clearance_binding": {
            "arm_id": "Open-S",
            "product_version": "D-Open-v2",
            "bank_or_clone_id": linked["bank_or_clone_id"],
            "paired_specimen_id": linked["paired_specimen_id"],
            "tested_switch_layer": "OSH2_Switch2",
            "tested_switch_construct_id": "OSH2_Switch2_C_Cterm",
            "specimen_id": "SPEC-HARM-ALIQUOT-02",
            "evidence_id": "ASSAY-HARM-02",
        },
    }
    res_ok = mod.evaluate_stressed_switch_record(linked)
    assert res_ok["verdict"] == "PASS_SHADOW_PER_LAYER_PARITY_AND_ATTESTATIONS"
    assert res_ok["drug_clearance_review_status"] == "DECLARED_LINKED_CLEARANCE_PENDING_INDEPENDENT_REVIEW"
    assert res_ok["declared_evidence_references"]["drug_clearances"]["harmine"]["evidence_id"] == "ASSAY-HARM-02"

    bad_bank = json.loads(json.dumps(linked))
    bad_bank["drug_interaction_clearances"]["harmine_clearance_binding"]["bank_or_clone_id"] = "MCB-WRONG-BANK"
    res_bb = mod.evaluate_stressed_switch_record(bad_bank)
    assert "RESEARCH_INTERACTION_FLAG_HARMINE_PKA_SWITCH_HYPOTHESIS" in res_bb["reasons"]
    assert res_bb["drug_clearance_review_status"] == "FLAG_ACTIVE_UNLINKED_OR_UNCLEARED"

    no_pair = json.loads(json.dumps(linked))
    del no_pair["drug_interaction_clearances"]["harmine_clearance_binding"]["paired_specimen_id"]
    res_np = mod.evaluate_stressed_switch_record(no_pair)
    assert "RESEARCH_INTERACTION_FLAG_HARMINE_PKA_SWITCH_HYPOTHESIS" in res_np["reasons"]

    # Blind-review hardening: mixed ESR1 attribution holds, duplicate specimen IDs hold, harmine aliquot reuse holds
    mixed_rec = mod._make_valid_record("Open-S", attribution_mode="BULK_MIXED_ENDOGENOUS_AND_CHIMERA")
    res_mix = mod.evaluate_stressed_switch_record(mixed_rec)
    assert res_mix["verdict"] == "HOLD_SHADOW_STRESSED_SWITCH_ACTION_REQUIRED"
    assert res_mix["switch_site_occupancy_source_resolved"] is False
    assert res_mix["direct_casp8_s347_casp3_s150_occupancy_measured_by_upstream_p38_panel"] is False

    reuse_h = json.loads(json.dumps(linked))
    reuse_h["drug_interaction_clearances"]["harmine_clearance_binding"]["specimen_id"] = "SPEC-Open-S-A_resting-OSH2_Switch2"
    res_rh = mod.evaluate_stressed_switch_record(reuse_h)
    assert any("HARMINE_CLEARANCE_REUSES_ROUTINE_STRESS_SPECIMEN_ID" in r for r in res_rh["reasons"])
