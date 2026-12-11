#!/usr/bin/env python3
"""Comprehensive Round-4 verification & adversarial test suite for IIP-0047 / DEC-127 / GATE-33 / GY-033:
Visceral R4-Omentum Lead Site, Demoted R4-SARS-Free Backup, & Zero-Credit-Primary H4-6-ExVivo.

Run with:
  PYTHONDONTWRITEBYTECODE=1 /tmp/openislet-py312/bin/python -B -m pytest -p no:cacheprovider \
    /tmp/wave6_build/wave6_46_49/iip0056/tests/test_iip0056_route4_omentum_and_exvivo_rest.py -v
"""
from __future__ import annotations

import ast
import copy
from decimal import Clamped, Decimal, Inexact, InvalidOperation, Overflow, Rounded, Subnormal, Underflow, localcontext
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Optional
from urllib.parse import urlparse

import pytest

PKG_ROOT = Path(__file__).resolve().parents[1]
VERIFIER_PATH = PKG_ROOT / "scripts" / "verify_iip0056_route4_omentum_and_exvivo_rest.py"
RECEIPT_PATH = PKG_ROOT / "data" / "extracted" / "iip0056_route4_omentum_and_exvivo_rest_v0.9.0.json"
SIDE_CONTRACT_PATH = PKG_ROOT / "data" / "protocols" / "iip0056_route4_omentum_exvivo_side_contract_v0.9.0.json"
PROTOCOL_DOC_PATH = PKG_ROOT / "docs" / "GATE-35-ROUTE4-OMENTUM-AND-EXVIVO-REST-PROTOCOL.md"
GY034_PATH = PKG_ROOT / "data" / "protocols" / "iip0056_gy034_entry.json"
DRAFT_PATH = PKG_ROOT / "data" / "dossiers" / "wave6_drafts" / "iip0056_draft.md"
PUBMED_FIXTURE_PATH = PKG_ROOT / "tests" / "fixtures" / "iip0056_verified_pubmed_abstracts.json"
OPENISLET_REPO = Path(__file__).resolve().parents[1]
SHARED_DIR = PKG_ROOT / "data" / "protocols"
MASTER_CONTRACT_PATH = SHARED_DIR / "wave6_master_contract.json"
ARM_MANIFEST_PATH = SHARED_DIR / "wave6_canonical_arm_manifest.json"
EFETCH_CACHE_PATH = PKG_ROOT / "data" / "wave6_sources" / "efetch_60.json"

ALLOWED_HOSTS = {
    "doi.org",
    "pubmed.ncbi.nlm.nih.gov",
    "ncbi.nlm.nih.gov",
    "europepmc.org",
    "biorxiv.org",
    "medrxiv.org",
    "arxiv.org",
    "openislet.org",
    "clinicaltrials.gov",
    "rcsb.org",
    "alphafold.ebi.ac.uk",
}


def _clean_env() -> dict[str, str]:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


def _copy_writable(src: Path, dst: Path, mode: int = 0o644) -> None:
    """Copy file bytes without inheriting read-only bits so tmp_path copies stay writable under chmod -R a-w."""
    shutil.copyfile(src, dst)
    os.chmod(dst, mode)


def _load_verifier() -> Any:
    spec = importlib.util.spec_from_file_location("iip0056_verifier_mod_r5", VERIFIER_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_01_ast_safety_zero_asserts_zero_lims_and_zero_network_imports() -> None:
    src = VERIFIER_PATH.read_text(encoding="utf-8")
    tree = ast.parse(src)
    assert_nodes = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
    assert assert_nodes == [], f"Found disallowed ast.Assert nodes at lines {[n.lineno for n in assert_nodes]}"

    imported = set()
    for n in ast.walk(tree):
        if isinstance(n, ast.Import):
            imported.update(alias.name for alias in n.names)
        elif isinstance(n, ast.ImportFrom) and n.module:
            imported.add(n.module)
    for forbidden in ("wetlab_contract", "ingest_wetlab_results", "urllib", "requests", "http", "socket", "random", "secrets"):
        assert all(forbidden not in mod for mod in imported), f"Forbidden import detected: {forbidden}"
    assert "/tmp/" not in src, "Hardcoded /tmp/ path found in verifier source"


def test_02_cli_standalone_check_and_check_portable_both_optimize_modes() -> None:
    assert RECEIPT_PATH.is_file()
    for extra_py_flags in (["-B"], ["-O", "-B"]):
        for mode_flag in (["--standalone", "--check"], ["--standalone", "--check-portable"]):
            t0 = time.perf_counter()
            proc = subprocess.run(
                [sys.executable, *extra_py_flags, str(VERIFIER_PATH), *mode_flag],
                capture_output=True,
                text=True,
                env=_clean_env(),
                check=False,
            )
            elapsed = time.perf_counter() - t0
            assert proc.returncode == 0, f"CLI failed ({extra_py_flags} {mode_flag}): {proc.stdout}\n{proc.stderr}"
            assert elapsed <= 90.0, f"Verifier exceeded 90s runtime cap: {elapsed:.2f}s"
            assert "PASS" in proc.stdout

    pyc_files = list(PKG_ROOT.rglob("*.pyc"))
    pycache_dirs = [p for p in PKG_ROOT.rglob("__pycache__") if p.is_dir()]
    pytest_caches = [p for p in PKG_ROOT.rglob(".pytest_cache") if p.is_dir()]
    assert pyc_files == [] and pycache_dirs == [] and pytest_caches == [], f"Cache/bytecode leaked: {pyc_files} {pycache_dirs} {pytest_caches}"


def test_03_fail_closed_tamper_detection_including_subdisplay_and_portable_sha256(tmp_path: Path) -> None:
    orig_bytes = RECEIPT_PATH.read_bytes()
    orig_obj = json.loads(orig_bytes.decode("utf-8"))

    # (a) LF -> CRLF mutation MUST fail --check
    crlf_path = tmp_path / "crlf_receipt.json"
    crlf_path.write_bytes(orig_bytes.replace(b"\n", b"\r\n"))
    p_crlf = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--standalone", "--check", "--out", str(crlf_path)],
        capture_output=True, text=True, env=_clean_env(), check=False,
    )
    assert p_crlf.returncode != 0, "--check failed to reject LF->CRLF tamper"

    # (b) Changing ONLY runtime_environment.python_version MUST PASS --check-portable
    alt_py = copy.deepcopy(orig_obj)
    alt_py["runtime_environment"]["python_version"] = "3.12.12 (alt-build-banner-test)"
    alt_py_path = tmp_path / "alt_py_receipt.json"
    alt_py_path.write_text(json.dumps(alt_py, indent=2) + "\n", encoding="utf-8")
    p_port_ok = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--standalone", "--check-portable", "--out", str(alt_py_path)],
        capture_output=True, text=True, env=_clean_env(), check=False,
    )
    assert p_port_ok.returncode == 0, f"--check-portable rejected benign python_version change: {p_port_ok.stderr}"

    # (c) Sub-display 1e-8 drift on modular_exact MUST FAIL --check-portable
    tampered = copy.deepcopy(orig_obj)
    tampered["part_f_exact_2pow20_portfolio"]["reachable_scenarios"]["W6_C2_plus_C1_R4Omentum_zeroRest"]["modular_exact"] += 1e-8
    tamp_path = tmp_path / "tampered_receipt.json"
    tamp_path.write_text(json.dumps(tampered, indent=2) + "\n", encoding="utf-8")
    p_port_fail = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--standalone", "--check-portable", "--out", str(tamp_path)],
        capture_output=True, text=True, env=_clean_env(), check=False,
    )
    assert p_port_fail.returncode != 0, "--check-portable failed to reject 1e-8 sub-display modular_exact drift"

    # (d) DELETING portable_payload_sha256 MUST FAIL --check-portable
    no_sha = copy.deepcopy(orig_obj)
    no_sha.pop("portable_payload_sha256", None)
    no_sha_path = tmp_path / "no_sha_receipt.json"
    no_sha_path.write_text(json.dumps(no_sha, indent=2) + "\n", encoding="utf-8")
    p_no_sha = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--standalone", "--check-portable", "--out", str(no_sha_path)],
        capture_output=True, text=True, env=_clean_env(), check=False,
    )
    assert p_no_sha.returncode != 0, "--check-portable failed to reject omitted portable_payload_sha256"

    # (e) EMPTY & MUTATED portable_payload_sha256 MUST FAIL verify_portable_receipt_file
    mod = _load_verifier()
    empty_sha = copy.deepcopy(orig_obj)
    empty_sha["portable_payload_sha256"] = ""
    empty_sha_path = tmp_path / "empty_sha_receipt.json"
    empty_sha_path.write_text(json.dumps(empty_sha, indent=2) + "\n", encoding="utf-8")
    with pytest.raises(RuntimeError, match="portable_payload_sha256"):
        mod.verify_portable_receipt_file(empty_sha_path, orig_obj)

    bad_sha = copy.deepcopy(orig_obj)
    bad_sha["portable_payload_sha256"] = "0" * 64
    bad_sha_path = tmp_path / "bad_sha_receipt.json"
    bad_sha_path.write_text(json.dumps(bad_sha, indent=2) + "\n", encoding="utf-8")
    with pytest.raises(RuntimeError, match="digest mismatch"):
        mod.verify_portable_receipt_file(bad_sha_path, orig_obj)


def test_04_external_master_contract_and_manifest_fail_closed_tamper_tests(tmp_path: Path) -> None:
    # (a) Missing master contract MUST fail closed
    p_miss_mc = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--standalone", "--check", "--master-contract", str(tmp_path / "missing.json")],
        capture_output=True, text=True, env=_clean_env(), check=False,
    )
    assert p_miss_mc.returncode != 0, "Missing --master-contract was silently skipped!"

    # (b) Missing arm manifest MUST fail closed
    p_miss_am = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--standalone", "--check", "--arm-manifest", str(tmp_path / "missing_manifest.json")],
        capture_output=True, text=True, env=_clean_env(), check=False,
    )
    assert p_miss_am.returncode != 0, "Missing --arm-manifest was silently skipped!"

    # (c) Mutated master contract (H1 lock 88->12) even WITH recomputed embedded hash MUST fail closed
    mod = _load_verifier()
    mc_mut = json.loads(MASTER_CONTRACT_PATH.read_text(encoding="utf-8"))
    mc_mut["strict_invariants"]["h1_allo_locked_pct"] = 12.0
    mc_mut_no_sha = {k: v for k, v in mc_mut.items() if k != "contract_sha256"}
    mc_mut["contract_sha256"] = mod._canonical_json_sha256(mc_mut_no_sha)
    mc_mut_path = tmp_path / "mutated_master.json"
    mc_mut_path.write_text(json.dumps(mc_mut, indent=2) + "\n", encoding="utf-8")
    p_mut_mc = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--standalone", "--check", "--master-contract", str(mc_mut_path)],
        capture_output=True, text=True, env=_clean_env(), check=False,
    )
    assert p_mut_mc.returncode != 0, "Mutated --master-contract passed hash/invariant verification!"

    # (d) Mutated arm manifest MUST fail closed
    am_mut = json.loads(ARM_MANIFEST_PATH.read_text(encoding="utf-8"))
    am_mut["arms"]["D"]["r4_sars_backup_eligible"] = True
    am_mut_path = tmp_path / "mutated_manifest.json"
    am_mut_path.write_text(json.dumps(am_mut, indent=2) + "\n", encoding="utf-8")
    p_mut_am = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--standalone", "--check", "--arm-manifest", str(am_mut_path)],
        capture_output=True, text=True, env=_clean_env(), check=False,
    )
    assert p_mut_am.returncode != 0, "Mutated --arm-manifest passed hash verification!"

    # (e) Review Shared #4: Explicit --master-contract WITHOUT --manifest MUST fail closed if sibling manifest is missing
    isolated_dir = tmp_path / "isolated_master_only"
    isolated_dir.mkdir(parents=True)
    iso_mc = isolated_dir / MASTER_CONTRACT_PATH.name
    _copy_writable(MASTER_CONTRACT_PATH, iso_mc)
    p_no_sib = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--standalone", "--check", "--master-contract", str(iso_mc)],
        capture_output=True, text=True, env=_clean_env(), check=False,
    )
    assert p_no_sib.returncode != 0, "Explicit --master-contract without sibling manifest fell back to stage-relative!"

    # Adding sibling manifest in isolated_dir restores PASS (and --manifest override alias also works!)
    iso_am = isolated_dir / ARM_MANIFEST_PATH.name
    _copy_writable(ARM_MANIFEST_PATH, iso_am)
    p_with_sib = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--standalone", "--check", "--master-contract", str(iso_mc)],
        capture_output=True, text=True, env=_clean_env(), check=False,
    )
    assert p_with_sib.returncode == 0, f"Explicit --master-contract with sibling manifest failed:\n{p_with_sib.stdout}\n{p_with_sib.stderr}"

    p_alias = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--standalone", "--check", "--master-contract", str(iso_mc), "--manifest", str(iso_am)],
        capture_output=True, text=True, env=_clean_env(), check=False,
    )
    assert p_alias.returncode == 0, f"Explicit --manifest alias failed:\n{p_alias.stdout}\n{p_alias.stderr}"


def test_05_flattened_release_relative_checkout_default_cli_passes_without_staging_sibling(tmp_path: Path) -> None:
    """R2-17 closure: flattened install layout (data/protocols/) MUST pass default CLI with NO ../shared/ sibling."""
    flat_root = tmp_path / "flattened_openislet_checkout"
    (flat_root / "scripts").mkdir(parents=True)
    (flat_root / "data" / "extracted").mkdir(parents=True)
    (flat_root / "data" / "protocols").mkdir(parents=True)

    flat_verifier = flat_root / "scripts" / VERIFIER_PATH.name
    _copy_writable(VERIFIER_PATH, flat_verifier, mode=0o755)
    _copy_writable(RECEIPT_PATH, flat_root / "data" / "extracted" / RECEIPT_PATH.name)
    _copy_writable(MASTER_CONTRACT_PATH, flat_root / "data" / "protocols" / MASTER_CONTRACT_PATH.name)
    _copy_writable(ARM_MANIFEST_PATH, flat_root / "data" / "protocols" / ARM_MANIFEST_PATH.name)

    # Confirm NO ../shared sibling exists beside flat_root!
    assert not (flat_root.parent / "shared").exists()

    for flag in ("--check", "--check-portable"):
        proc = subprocess.run(
            [sys.executable, "-O", "-B", str(flat_verifier), "--standalone", flag],
            cwd=str(flat_root),
            capture_output=True,
            text=True,
            env=_clean_env(),
            check=False,
        )
        assert proc.returncode == 0, f"Flattened checkout default CLI {flag} failed:\n{proc.stdout}\n{proc.stderr}"
        assert "PASS" in proc.stdout


def test_06_read_only_openislet_repo_nw08_cross_verification(tmp_path: Path) -> None:
    if not OPENISLET_REPO.is_dir():
        pytest.skip("OpenIslet repo not present on host")
    out_tmp = tmp_path / "repo_xcheck_receipt.json"
    proc = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--repo-root", str(OPENISLET_REPO), "--out", str(out_tmp)],
        capture_output=True, text=True, env=_clean_env(), check=False,
    )
    assert proc.returncode == 0, f"Repo cross-check failed: {proc.stdout}\n{proc.stderr}"
    data = json.loads(out_tmp.read_text(encoding="utf-8"))
    assert data["verification_mode"] == "REPO_CROSS_VERIFIED"
    assert data["nw08_biophysical_constants"]["repo_constants_cross_verified"] is True
    assert data["nw08_biophysical_constants"]["repo_iip0034_refs_cross_verified"] is True


def test_07_route3p_parity_raw_mass_balance_and_equal_ratio_3mesh_diagnostics() -> None:
    r = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    mb = r["global_fvm_mass_balance_audit"]
    assert mb["o2_all_solves_lt_1e10"] is True
    assert mb["transient_solute_all_solves_lt_1e10"] is True
    assert 0.0 < mb["max_raw_o2_rel_mass_balance_error"] < 1e-10
    assert 0.0 < mb["max_raw_transient_solute_rel_mass_balance_error"] < 1e-10

    pa = r["part_a_incumbent_route3p_failure_and_parity"]
    assert pa["exact_iip0034_parity_lt_1e3_mmhg"] is True
    assert abs(pa["clean_35mmHg_65um"]["worst_face_mmhg"] - 20.1252) < 1e-3
    assert abs(pa["fibrin_10um_0p5D_35mmHg_65um_FAIL"]["worst_face_mmhg"] - 14.7151) < 1e-3
    assert pa["fibrin_10um_0p5D_35mmHg_65um_FAIL"]["o2_rel_mass_balance_error"] < 1e-10
    assert pa["insulin_t50_10um_fibrin_65um_FAIL"]["t50_3d_fvm_min"] > 3.0
    assert pa["insulin_t50_10um_fibrin_65um_FAIL"]["cumulative_rel_mass_balance_error"] < 1e-10

    m3 = r["part_0_three_mesh_refinement_checks"]
    assert m3["uniform_refinement_ratio_xyz"] == 1.5
    assert m3["r3p_ladder_nx_nz"] == [[16, 20], [24, 30], [36, 45]]
    assert m3["r4_ladder_nx_nz"] == [[16, 16], [24, 24], [36, 36]]
    for k in (
        "route3p_65um_35mmHg_10umFibrin_face_ALL_FAIL",
        "r4_omentum_65um_p150_40mmHg_20umBar_face_ALL_PASS",
        "r4_omentum_tier1_1200IEQ_35mmHg_10umFib_lowD_KRBH_ALL_PASS",
        "r4_omentum_tier2_1500IEQ_40mmHg_12umFib_lowD_KRBH_ALL_PASS",
        "r4_sars_65um_2500IEQ_35mmHg_10umFib_face_ALL_FAIL",
    ):
        entry = m3[k]
        lo, hi = entry["conservative_bracket_covering_all_grids_mmhg"]
        assert all(lo <= v <= hi for v in entry["coarse_medium_fine_mmhg"]), f"Bracket excludes grid value in {k}"
        assert len(entry["raw_o2_rel_mass_balance_errors"]) == 3
        assert all(e < 1e-10 for e in entry["raw_o2_rel_mass_balance_errors"])

    t1_mesh = m3["r4_omentum_tier1_1200IEQ_35mmHg_10umFib_lowD_KRBH_ALL_PASS"]
    assert t1_mesh["asymptotic_order_resolved"] is False
    assert t1_mesh["observed_order_p"] < 0.0


def test_08_omental_envelope_footprint_and_four_round3_sensitivity_fail_proofs() -> None:
    r = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    pc = r["part_c_lead_visceral_r4_omentum"]
    env = pc["admitted_clinical_bilayer_operating_envelope"]

    t1 = env["tier1_primary_unconditional"]
    assert t1["max_loading_ieq_cm2"] == 1200.0 and t1["min_bed_po2_mmhg"] == 35.0 and t1["max_fibrin_capsule_um"] == 10.0
    assert t1["worst_admitted_corner_face_core_mmhg"][0] >= 15.0
    assert t1["worst_admitted_corner_face_core_mmhg"][1] >= 5.0
    assert t1["max_admitted_t50_min"] < 3.0
    assert all(c["passes_15_and_5"] for c in t1["corners"])

    t2 = env["tier2_high_perfusion_gated"]
    assert t2["max_loading_ieq_cm2"] == 1500.0 and t2["min_measured_bed_po2_mmhg"] == 40.0 and t2["max_fibrin_capsule_um"] == 12.0
    assert t2["worst_admitted_corner_face_core_mmhg"][0] >= 15.0
    assert t2["worst_admitted_corner_face_core_mmhg"][1] >= 5.0
    assert t2["max_admitted_t50_min"] < 3.0
    assert all(c["passes_15_and_5"] for c in t2["corners"])

    # Existing 15 out-of-envelope FAIL proofs + doubled Tier-1 2,400 two-plane overload surrogate FAIL proofs (Audit F16)
    fails = {row["site"]: row for row in pc["out_of_envelope_fail_proofs_ALL_FAIL"]}
    assert len(fails) == 15 and all(not row["passes_15_and_5"] for row in fails.values())
    d2400 = pc["stacked_doubled_tier1_2400_fail_proofs_ALL_FAIL"]
    assert len(d2400) == 2 and all(not row["passes_15_and_5"] for row in d2400)
    assert abs(d2400[0]["worst_face_mmhg"] - 12.0622) < 1e-3 and abs(d2400[0]["worst_core_mmhg"] - 11.3664) < 1e-3
    assert abs(d2400[1]["worst_face_mmhg"] - 4.4184) < 1e-3 and abs(d2400[1]["worst_core_mmhg"] - 3.7651) < 1e-3
    assert "two-plane overload surrogate" in d2400[0]["geometry_model_note"].lower()

    # Round-4 Audit F4 FVM FAIL proofs: implied 500k/300 cm^2 = 1,666.67 IEQ/cm^2 & 0.75x low-D matrix
    r4_f4 = pc["round4_leaf_overload_and_matrix_diffusivity_fail_proofs"]
    assert r4_f4["implied_1666p67_tier1_FAIL"]["passes_15_and_5"] is False
    assert r4_f4["implied_1666p67_tier2_FAIL"]["passes_15_and_5"] is False
    assert r4_f4["degraded_0p75x_lowD_tier1_FAIL"]["passes_15_and_5"] is False
    assert r4_f4["degraded_0p75x_lowD_tier2_FAIL"]["passes_15_and_5"] is False

    # ALL FOUR Round-3 explicit sensitivity/FAIL proofs + 20 um steric overlap
    r3 = pc["round3_physical_placement_ocr_asymmetry_and_layout_fail_proofs"]
    p1 = r3["proof_1_midplane_shift_zc10_FAIL_vs_zc20_floor_PASS"]
    assert abs(p1["tier1_zc10_FAIL"]["worst_face_mmhg"] - 14.6028) < 1e-3 and not p1["tier1_zc10_FAIL"]["passes_15_and_5"]
    assert abs(p1["tier2_zc10_FAIL"]["worst_face_mmhg"] - 13.9908) < 1e-3 and not p1["tier2_zc10_FAIL"]["passes_15_and_5"]
    assert p1["tier1_zc20_floor_PASS"]["passes_15_and_5"] is True and p1["tier2_zc20_floor_PASS"]["passes_15_and_5"] is True

    p2 = r3["proof_2_lot_ocr_plus10pct_FAIL"]
    assert abs(p2["tier1_plus10pct_ocr_FAIL"]["worst_face_mmhg"] - 14.6341) < 1e-3 and not p2["tier1_plus10pct_ocr_FAIL"]["passes_15_and_5"]
    assert abs(p2["tier2_plus10pct_ocr_FAIL"]["worst_face_mmhg"] - 14.3183) < 1e-3 and not p2["tier2_plus10pct_ocr_FAIL"]["passes_15_and_5"]

    p3 = r3["proof_3_asymmetric_bilateral_bed_25_45_mean35_FAIL"]
    assert abs(p3["tier1_25_45_mean35_FAIL"]["worst_face_mmhg"] - 14.9212) < 1e-3 and not p3["tier1_25_45_mean35_FAIL"]["passes_15_and_5"]

    p4 = r3["proof_4_same_load_depth_65um_monolayer_H120_FAIL"]
    assert abs(p4["monolayer_65um_1200_H120_FAIL"]["worst_face_mmhg"] - 14.0490) < 1e-3 and not p4["monolayer_65um_1200_H120_FAIL"]["passes_15_and_5"]
    assert abs(p4["monolayer_65um_1500_H120_FAIL"]["worst_face_mmhg"] - 13.1827) < 1e-3 and not p4["monolayer_65um_1500_H120_FAIL"]["passes_15_and_5"]

    p5 = r3["proof_5_small_cluster_20um_steric_overlap_FAIL"]
    assert p5["d_20um_tier1_1200_pitch_um"] == 19.88 and p5["d_20um_tier2_1500_pitch_um"] == 17.78

    # Matched-pitch monolayer & shutoff ceiling <=25 um vs 30/50 um FAIL
    ins = pc["insulin_shutoff_3d_fvm_matched_pitch_and_envelope_bounds"]
    assert ins["monolayer_p150_H95_25um_CEILING_PASS"]["passes_lt_3p0_min"] is True
    assert ins["monolayer_p150_H95_30um_FAIL"]["passes_lt_3p0_min"] is False
    assert ins["monolayer_p150_H95_50um_FAIL"]["passes_lt_3p0_min"] is False
    assert ins["out_of_envelope_bilayer_1500IEQ_19um_FAIL"]["t50_3d_fvm_min"] > 3.0
    assert ins["out_of_envelope_bilayer_1800IEQ_19um_FAIL"]["t50_3d_fvm_min"] > 3.0

    # Alternate monolayer geometry comparator qualification
    m100 = pc["matched_loading_100um_vs_65um_sieving_audit"]
    assert "alternate monolayer geometry" in m100["geometry_qualification_note"].lower()
    assert m100["matched_1200_tier1_corner_35mmHg_10um_lowD_KRBH_FAIL"]["passes_15_and_5"] is False
    assert m100["matched_1500_tier2_corner_40mmHg_12um_lowD_KRBH_FAIL"]["passes_15_and_5"] is False
    assert m100["matched_361p65_dilute_monolayer_40mmHg_20um_lowD_nom_PASS"]["passes_15_and_5"] is True

    geom = r["part_e_geometry_and_footprint_scaling"]
    assert geom["tier1_1200_IEQ_cm2_500k_total_bilateral_omental_area_cm2"] == 416.7
    assert geom["tier2_1500_IEQ_cm2_500k_total_bilateral_omental_area_cm2"] == 333.3
    assert geom["sars_backup_1200_IEQ_cm2_max_ieq_in_250cm2_adult_rectus"] == 300000


def test_09_demoted_r4_sars_free_collapse_tightened_1200_cap_and_d1b_bar() -> None:
    r = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    pb = r["part_b_demoted_r4_sars_free_audit"]
    assert pb["eligible_arms_canonical_manifest"] == ["ISLET1_DESIGN_Y_V3", "ISLET1_ARM_Z_ENSC_V090"]
    assert "ISLET1_DESIGN_A_V080_REF" in pb["barred_arms_canonical_manifest"]
    assert "ISLET1_DESIGN_D1B_LEAN_K2" in pb["barred_arms_canonical_manifest"]
    rows = pb["clinical_bilayer_3d_fvm_stress"]
    assert rows[0]["worst_face_mmhg"] < 0.25 and rows[1]["worst_face_mmhg"] < 0.05
    assert rows[7]["loading_ieq_cm2"] == 1500.0 and rows[7]["passes_15_and_5"] is False
    assert rows[8]["loading_ieq_cm2"] == 1200.0 and rows[8]["passes_15_and_5"] is True
    assert pb["unilateral_clinical_2500_insulin_t50_FAIL"]["passes_lt_3p0_min"] is False


def test_10_gy014_crank_washout_zero_primary_rest_credit_and_gate5_oq012_decoupling() -> None:
    r = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    pd = r["part_d_gy014_diazoxide_kill_and_h46_exvivo"]
    assert pd["gy014_status"] == "IN_VIVO_72H_DIAZOXIDE_KILLED_BLOCK"
    assert abs(pd["sphere_65um_bare_cluster_washout"]["free_interstitial_5e-6"]["t50_s"] - 0.06453) < 0.0002
    assert pd["exvivo_dose_selectivity_illustration"]["model_scope"] == "SINGLE_POINT_PARAMETRIC_ILLUSTRATION_ANCHORED_TO_GRIMMSMANN_1998_500UM_MINUS_29PCT_ONLY"
    assert "hypoxia-associated apoptosis" in pd["preclinical_evidence_scope_fidelity"]["ma_2013_pmid23935835"].lower()
    assert "not reversed by diazoxide" in pd["preclinical_evidence_scope_fidelity"]["ma_2013_pmid23935835"].lower()

    exv = pd["h46_exvivo_clinical_protocol"]
    assert exv["primary_h4_credit_pp"] == 0.0
    assert exv["prospective_sensitivity_h4_credit_pp"] == 1.5
    assert exv["design_a_strictly_excluded_from_exvivo_rest"] is True
    assert "P04040" in exv["design_a_preexisting_catalase_hydrogel_exception_disclosed"]
    assert exv["day0_invivo_fvm_ocr_credit_pct"] == 0.0
    assert exv["lcms_distinct_supernatant_and_pellet_loq_cap_uM"] == 0.05

    retr = pd["decoupled_retrievability_and_oq012_audit"]
    assert retr["epistemic_status"] == "PROSPECTIVE_STAGE1_ENDPOINT_NOT_YET_ACHIEVED"
    assert "GATE_5" in retr["oq012_governing_gate"]
    r999 = retr["residual_burden_by_recovery_fraction"]["surgical_mass_recovery_99.9pct"]
    assert r999["residual_IEQ_of_500k"] == 500.0
    assert r999["residual_living_cells_of_933p5M"] == 933500
    assert r999["residual_putative_clonogens_at_1e-4"] == 93.35


def test_11_exact_unrounded_2pow20_portfolio_lt_1e12_and_segregated_counterfactuals() -> None:
    r = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    pf = r["part_f_exact_2pow20_portfolio"]
    assert pf["external_master_contract_verified"] is True
    assert pf["exact_parity_lt_1e12"] is True
    assert pf["exact_master_contract_parity_max_abs_err_unrounded"] < 1e-12
    assert pf["display_master_contract_parity_max_abs_err"] == 0.0
    assert pf["h1_allo_locked_pct"] == 88.0
    assert pf["design_a_strictly_invariant_tuple"] == [0.88, 0.78, 0.57, 0.69]
    assert pf["home_route_locked_selector_guard_verified"] is True

    mc = json.loads(MASTER_CONTRACT_PATH.read_text(encoding="utf-8"))
    rs_mc = mc["reachable_scenarios"]
    dc_mc = mc["diagnostic_prerequisite_waived_counterfactuals"]

    rs_rec = pf["reachable_scenarios"]
    dc_rec = pf["diagnostic_prerequisite_waived_counterfactuals"]
    assert dc_rec["released_state_weight_pct"] == 0.0

    for name, src, tgt in [
        ("L1_shipped_IIP0035_phi0", rs_rec["L1_shipped_IIP0035_phi0"], rs_mc["L1_shipped_IIP0035_phi0"]),
        ("Wave5_L3B_audited_caveated", rs_rec["Wave5_L3B_audited_caveated"], rs_mc["Wave5_L3B_audited_caveated"]),
        ("L1_honest_monoculture_phi_inc_0.50", rs_rec["L1_honest_monoculture_phi_inc_0.50"], rs_mc["L1_honest_monoculture_phi_inc_0.50"]),
        ("W6_C2_plus_C1_R4Omentum_zeroRest", rs_rec["W6_C2_plus_C1_R4Omentum_zeroRest"], rs_mc["W6_C2_plus_C1_R4Omentum_zeroRest"]),
        ("Diag_PrereqWaived_C2_isolated_zeroRest", dc_rec["Diag_PrereqWaived_C2_isolated_zeroRest"], dc_mc["Diag_PrereqWaived_C2_isolated_zeroRest"]),
        ("Diag_PrereqWaived_C2_c4univ_held_0.92_site_only", dc_rec["Diag_PrereqWaived_C2_c4univ_held_0.92_site_only"], dc_mc["Diag_PrereqWaived_C2_c4univ_held_0.92_site_only"]),
        ("Diag_PrereqWaived_C2_prospective_rest_1p5pp_all_eligible_BXYD", dc_rec["Diag_PrereqWaived_C2_prospective_rest_1p5pp_all_eligible_BXYD"], dc_mc["Diag_PrereqWaived_C2_prospective_rest_1p5pp_all_eligible_BXYD"]),
    ]:
        for ex_k in ("locked_exact", "modular_exact", "ceiling_exact"):
            assert abs(src[ex_k] - tgt[ex_k]) < 1e-12, f"{name}.{ex_k} drift"
        for dp_k in ("locked_pct", "modular_pct", "ceiling_pct"):
            assert src[dp_k] == tgt[dp_k], f"{name}.{dp_k} display drift"
        if "delta_vs_honest_l1_exact_pp" in tgt:
            assert abs(src["delta_vs_honest_l1_exact_pp"] - tgt["delta_vs_honest_l1_exact_pp"]) < 1e-12
            assert src["delta_vs_honest_l1_pct_pp"] == tgt["delta_vs_honest_l1_pct_pp"]
    assert dc_rec["Diag_PrereqWaived_C2_prospective_rest_1p5pp_all_eligible_BXYD"]["modular_pct"] == 64.0218


def test_12_gate33_physical_placement_tier_union_subject_cohorts_and_safe_numerics() -> None:
    mod = _load_verifier()
    manifest = json.loads(ARM_MANIFEST_PATH.read_text(encoding="utf-8"))
    r = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    st = r["part_g_gate33_synthetic_adjudicator_self_tests"]
    assert st["epistemic_scope"] == "SYNTHETIC_ADJUDICATOR_SELF_TESTS_ONLY_NOT_WETLAB_LOT_RELEASE"
    assert st["synthetic_fixture_isolation_verified"] is True
    assert st["all_synthetic_cases_promotion_authorized_false"] is True
    assert st["all_passed"] is True and st["passed_cases"] == st["total_cases"] == 213

    # Mock authenticated wet-lab payload + trusted store for testing Pass/Fail boundaries cleanly
    auth_valid, store = mod.make_mock_authenticated_wetlab_fixture_and_store(manifest, arm_key="Y", site="R4_OMENTUM_LEAD")
    res_ok = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(auth_valid, arm_manifest=manifest, trusted_evidence_store=store)
    assert res_ok["status"] == "PASS" and res_ok["promotion_authorized"] is True
    assert res_ok["derived_nhp_eligible_diabetic_n"] == 4 and res_ok["derived_nhp_qualified_ii_count"] == 3
    assert res_ok["primary_exvivo_rest_h4_credit_pp"] == 0.0

    # TIER UNION BOUNDARY (Review P1): BOTH 1,200 AND 1,201 IEQ/cm^2 at 40 mmHg / 12 um MUST PASS via Tier-2!
    p_u, n_u = mod._make_subject_cohorts(auth_valid["lot_id"], capsule_um=12.0, retrieval_pct=99.94)
    for boundary_load in (1200.0, 1201.0, 1500.0):
        area_b, leaves_b = mod._make_per_leaf_records(
            loading_ieq_cm2=boundary_load,
            total_ieq=500_000.0,
            bed_bot=40.0,
            bed_top=40.0,
            face_o2=16.53,
            core_o2=14.73,
            thickness_um=120.0,
            d_o2_matrix_m2_s=1.50e-9,
            n_leaves=2,
        )
        b_pay, b_store = mod.sync_gate33_fixture_current_assay_and_store(
            {
                **auth_valid,
                "areal_loading_ieq_cm2": boundary_load,
                "total_implanted_ieq": 500_000.0,
                "total_loaded_area_cm2": area_b,
                "per_leaf_records": leaves_b,
                "bed_face_bot_po2_mmhg": 40.0,
                "bed_face_top_po2_mmhg": 40.0,
                "measured_fibrin_capsule_um": 12.0,
                "porcine_subjects": p_u,
                "nhp_subjects": n_u,
            },
            store,
            arm_manifest=manifest,
        )
        rb = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(b_pay, arm_manifest=manifest, trusted_evidence_store=b_store)
        assert rb["status"] == "PASS" and rb["promotion_authorized"] is True, f"Boundary {boundary_load} @ 40/12 failed: {rb}"

    # Physical placement, packing, OCR, asymmetric bed, slab thickness, layout, & CI consistency FAIL probes
    fail_mutations = [
        ("slab_10um", {"construct_thickness_um": 10.0}, "CONSTRUCT_THICKNESS_OUTSIDE_100_TO_120UM_FAIL"),
        ("slab_99um", {"construct_thickness_um": 99.0}, "CONSTRUCT_THICKNESS_OUTSIDE_100_TO_120UM_FAIL"),
        ("slab_121um", {"construct_thickness_um": 121.0}, "CONSTRUCT_THICKNESS_OUTSIDE_100_TO_120UM_FAIL"),
        ("monolayer_layout", {"construct_layout": "MONOLAYER"}, "CONSTRUCT_LAYOUT_MUST_BE_STAGGERED_BILAYER"),
        ("zc_10um", {"staggered_bilayer_plane_offset_um": 10.0}, "STAGGERED_BILAYER_PLANE_OFFSET_LT_20UM_FAIL"),
        ("zc_protrude", {"construct_thickness_um": 100.0, "staggered_bilayer_plane_offset_um": 20.0, "cluster_max_diam_um": 64.5}, "CLUSTER_PROTRUDES_OUTSIDE_SLAB_THICKNESS_FAIL"),
        ("wall_clear_lt_7p5_gy028", {"construct_thickness_um": 120.0, "staggered_bilayer_plane_offset_um": 22.5, "cluster_max_diam_um": 64.5}, "GY028_WALL_CLEARANCE_LT_7P5UM_FAIL"),
        ("clusters_20um_domain_short_circuit", {"cluster_min_diam_um": 20.0, "cluster_d_rms3_um": 20.0, "cluster_d_p95_um": 20.0, "cluster_max_diam_um": 20.0}, "CLUSTER_D_RMS3_OUTSIDE_40_TO_65UM_FAIL"),
        ("clusters_42_65_1500_overlap", {"areal_loading_ieq_cm2": 1500.0, "bed_face_bot_po2_mmhg": 40.0, "bed_face_top_po2_mmhg": 40.0, "cluster_min_diam_um": 40.0, "cluster_d_rms3_um": 42.0, "cluster_d_p95_um": 60.0, "cluster_max_diam_um": 65.0}, "STERIC_SAME_PLANE_PITCH_OVERLAP_FAIL"),
        ("lot_ocr_1p2067", {"measured_lot_ocr_mult": 1.2067}, "MEASURED_LOT_OCR_MULT_EXCEEDS_1P097_FAIL"),
        ("asym_bed_25_45", {"bed_face_bot_po2_mmhg": 25.0, "bed_face_top_po2_mmhg": 45.0}, "MIN_BILATERAL_BED_PO2_BELOW_35MMHG_ENVELOPE_FLOOR"),
        ("mean_bed_inconsistent", {"bed_face_bot_po2_mmhg": 35.0, "bed_face_top_po2_mmhg": 45.0, "measured_bed_po2_mmhg": 40.0}, "MEASURED_BED_PO2_EXCEEDS_MIN_BILATERAL_FACE_PO2_INCONSISTENT"),
        ("face_o2_14p6", {"measured_worst_face_o2_mmhg": 14.6028}, "MEASURED_WORST_FACE_O2_LT_15MMHG_FAIL"),
        ("core_o2_4p9", {"measured_worst_core_o2_mmhg": 4.9}, "MEASURED_WORST_CORE_O2_LT_5MMHG_FAIL"),
        ("core_gt_face", {"measured_worst_face_o2_mmhg": 16.0, "measured_worst_core_o2_mmhg": 17.0}, "MEASURED_WORST_CORE_O2_EXCEEDS_FACE_O2_INCONSISTENT"),
        ("auc_l95_120_vs_90", {"oq018_post_washout_first_phase_auc_pct_ctrl": 90.0, "oq018_post_washout_first_phase_auc_l95_pct_ctrl": 120.0}, "OQ018_FIRST_PHASE_AUC_L95_EXCEEDS_POINT_ESTIMATE_INCONSISTENT"),
        ("h46e04_secretory_delay", {"h46e04_zero_secretory_delay_verified": False}, "H46E04_SECRETORY_DELAY_DETECTED_FAIL"),
        # Audit F14 / Review C2 #3: underflow/overflow domain short-circuit (ZERO ZeroDivisionError/OverflowError/inf!)
        ("underflow_d_rms3_1e_minus110", {"cluster_d_rms3_um": 1e-110}, "CLUSTER_D_RMS3_OUTSIDE_40_TO_65UM_FAIL"),
        ("underflow_d_rms3_1e_minus150", {"cluster_d_rms3_um": 1e-150}, "CLUSTER_D_RMS3_OUTSIDE_40_TO_65UM_FAIL"),
        ("underflow_loading_1e_minus305", {"areal_loading_ieq_cm2": 1e-305}, "INVALID_AREAL_LOADING"),
        ("underflow_loading_1e_minus310", {"areal_loading_ieq_cm2": 1e-310}, "INVALID_AREAL_LOADING"),
        ("underflow_loading_1e_minus320", {"areal_loading_ieq_cm2": 1e-320}, "INVALID_AREAL_LOADING"),
        # R2-18: huge ints (10**400 & 10**600) MUST NOT raise OverflowError!
        ("huge_int_10p400_loading", {"areal_loading_ieq_cm2": 10 ** 400}, "INVALID_AREAL_LOADING"),
        ("huge_int_10p600_bed_bot", {"bed_face_bot_po2_mmhg": 10 ** 600}, "INVALID_BED_FACE_BOT_PO2_MMHG"),
        ("huge_int_10p400_ocr", {"measured_lot_ocr_mult": 10 ** 400}, "INVALID_MEASURED_LOT_OCR_MULT"),
        ("huge_int_10p600_auc", {"oq018_post_washout_first_phase_auc_pct_ctrl": 10 ** 600}, "OQ018_FIRST_PHASE_AUC_LT_90PCT_CTRL_FAIL"),
        # R2-18: unhashable list/dict IDs MUST NOT raise TypeError!
        ("list_arm_key", {"arm_key": ["Y"]}, "UNREGISTERED_CANONICAL_ARM_KEY"),
        ("dict_site", {"deployment_site": {"id": "R4_OMENTUM_LEAD"}}, "INVALID_OR_UNREGISTERED_DEPLOYMENT_SITE"),
        ("list_evidence_tier", {"evidence_tier": ["AUTHENTICATED_ARCHIVED_WETLAB"]}, "INVALID_EVIDENCE_TIER"),
    ]
    for label, patch, exp_reason in fail_mutations:
        res = mod.evaluate_gate33_route4_omentum_and_exvivo_rest({**auth_valid, **patch}, arm_manifest=manifest, trusted_evidence_store=store)
        json.dumps(res, allow_nan=False)
        assert res["status"] == "FAIL" and res["promotion_authorized"] is False, f"{label} did not FAIL cleanly: {res}"
        assert exp_reason in res["fail_reasons"], f"{label} missing {exp_reason}: {res['fail_reasons']}"
        if label.startswith("underflow_") or label == "clusters_20um_domain_short_circuit":
            assert res["computed_pitch_um"] is None and res["computed_min_cross_plane_dist_um"] is None

    # Round-4 P0 (Audit F4): Per-leaf area/IEQ reconciliation, matrix D_O2 floor, sensor coverage, & scale_mode
    def _leaf_mod(patch: dict[str, Any], idx: Optional[int] = None) -> dict[str, Any]:
        leaves = [dict(lf) for lf in auth_valid["per_leaf_records"]]
        if idx is None:
            leaves = [{**lf, **patch} for lf in leaves]
        else:
            leaves[idx] = {**leaves[idx], **patch}
        return {**auth_valid, "per_leaf_records": leaves}

    audit_f4_500k_300 = {
        **auth_valid,
        "total_implanted_ieq": 500_000.0,
        "total_loaded_area_cm2": 300.0,
        "per_leaf_records": [
            {**auth_valid["per_leaf_records"][0], "loaded_ieq": 250_000.0, "measured_area_cm2": 150.0},
            {**auth_valid["per_leaf_records"][1], "loaded_ieq": 250_000.0, "measured_area_cm2": 150.0},
        ],
    }
    for label, mutated, exp_reason in [
        ("audit_f4_500k_over_300cm2_implied_1666p67", audit_f4_500k_300, "IMPLIED_TOTAL_LOADING_CONTRADICTS_REPORTED_LOADING_GT_2PCT_FAIL"),
        ("audit_f4_leaf_ieq_sum_mismatch_gt_1pct", _leaf_mod({"loaded_ieq": 260_000.0}, idx=0), "PER_LEAF_IEQ_SUM_DISCREPANCY_GT_1PCT_FAIL"),
        ("audit_f4_leaf_area_sum_mismatch_gt_1pct", _leaf_mod({"measured_area_cm2": 180.0}, idx=0), "PER_LEAF_AREA_SUM_DISCREPANCY_GT_1PCT_FAIL"),
        ("audit_f4_single_leaf_overloaded", _leaf_mod({"loaded_ieq": 250_000.0, "measured_area_cm2": 178.0}, idx=1), "PER_LEAF_LOADING_CONTRADICTS_REPORTED_LOADING_GT_2PCT_FAIL"),
        ("audit_f4_degraded_0p75x_matrix_d_o2", _leaf_mod({"measured_d_o2_matrix_m2_s": 0.75 * mod.D_O2_LOW_MODELED_M2_S}), "LEAF_MEASURED_D_O2_MATRIX_BELOW_LOW_D_FLOOR_FAIL"),
        ("audit_f4_sensor_coverage_false", _leaf_mod({"direct_o2_sensor_coverage_verified": False}, idx=1), "LEAF_DIRECT_O2_SENSOR_COVERAGE_UNVERIFIED_FAIL"),
        ("audit_f4_clinical_only_1_leaf", {**auth_valid, "per_leaf_records": [auth_valid["per_leaf_records"][0]]}, "CLINICAL_SCALE_REQUIRES_AT_LEAST_2_SEPARATED_LEAVES"),
    ]:
        res = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(mutated, arm_manifest=manifest, trusted_evidence_store=store)
        assert res["status"] == "FAIL" and res["promotion_authorized"] is False, f"{label} did not FAIL: {res}"
        assert exp_reason in res["fail_reasons"], f"{label} missing {exp_reason}: {res['fail_reasons']}"

    # Round-5 P0 (Review #6 / Audit R4-03): ANIMAL_PRECLINICAL_SCALE is STRICTLY stage-limited!
    # (a) >100,000 IEQ on 1 leaf ALWAYS FAILS regardless of scale_mode!
    animal_120k_area, animal_120k_leaves = mod._make_per_leaf_records(
        loading_ieq_cm2=1200.0, total_ieq=120_000.0, bed_bot=36.0, bed_top=37.0, face_o2=16.53, core_o2=14.73, n_leaves=1,
    )
    pay_an_120k, st_an_120k = mod.sync_gate33_fixture_current_assay_and_store(
        {**auth_valid, "scale_mode": "ANIMAL_PRECLINICAL_SCALE", "total_implanted_ieq": 120_000.0, "total_loaded_area_cm2": animal_120k_area, "per_leaf_records": animal_120k_leaves},
        store, arm_manifest=manifest,
    )
    res_an_120k = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(pay_an_120k, arm_manifest=manifest, trusted_evidence_store=st_an_120k)
    assert res_an_120k["status"] == "FAIL" and res_an_120k["promotion_authorized"] is False
    assert "TOTAL_IEQ_GT_100K_REQUIRES_AT_LEAST_2_SEPARATED_LEAVES" in res_an_120k["fail_reasons"]

    # (b) <=100,000 IEQ on 1 leaf with ANIMAL_PRECLINICAL_SCALE returns STAGE_LIMITED_PRECLINICAL_ONLY (promotion_authorized=False!)
    animal_80k_area, animal_80k_leaves = mod._make_per_leaf_records(
        loading_ieq_cm2=1200.0, total_ieq=80_000.0, bed_bot=36.0, bed_top=37.0, face_o2=16.53, core_o2=14.73, n_leaves=1,
    )
    pay_an_80k, st_an_80k = mod.sync_gate33_fixture_current_assay_and_store(
        {**auth_valid, "scale_mode": "ANIMAL_PRECLINICAL_SCALE", "total_implanted_ieq": 80_000.0, "total_loaded_area_cm2": animal_80k_area, "per_leaf_records": animal_80k_leaves},
        store, arm_manifest=manifest,
    )
    res_animal = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(pay_an_80k, arm_manifest=manifest, trusted_evidence_store=st_an_80k)
    assert res_animal["status"] == "STAGE_LIMITED_PRECLINICAL_ONLY"
    assert res_animal["decision"] == "STAGE_LIMITED_PRECLINICAL_ONLY"
    assert res_animal["promotion_authorized"] is False

    # Round-4 P0 (Review C2 #1 / Audit F5): Diabetic eligibility, observed Day-90 nonresponder vs <90d HOLD,
    # porcine surgical-safety-only, and retrieval/residual reconciliation!
    def _nhp_mod(patch: dict[str, Any]) -> dict[str, Any]:
        return {**auth_valid, "nhp_subjects": [{**s, **patch} for s in auth_valid["nhp_subjects"]]}

    def _pig_mod(patch: dict[str, Any]) -> dict[str, Any]:
        return {**auth_valid, "porcine_subjects": [{**s, **patch} for s in auth_valid["porcine_subjects"]]}

    # Positive: 6 surgical pigs on 0.1 U/kg/d at exact Day-60 boundary MUST PASS surgical safety!
    pay_pig_surg, st_pig_surg = mod.sync_gate33_fixture_current_assay_and_store(
        _pig_mod({
            "followup_duration_days": 60.0,
            "capsule_sampling_day": 60.0,
            "retrieval_assessment_day": 60.0,
            "insulin_indep_day": 60.0,
            "residual_exogenous_insulin_u_kg_d": 0.1,
            "paired_dynamic_gsis_pass": False,
        }),
        store, arm_manifest=manifest,
    )
    res_pig_surg = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
        pay_pig_surg,
        arm_manifest=manifest,
        trusted_evidence_store=st_pig_surg,
    )
    assert res_pig_surg["status"] == "PASS" and res_pig_surg["promotion_authorized"] is True, f"Adequate surgical pigs failed: {res_pig_surg}"
    assert res_pig_surg["derived_porcine_eligible_visit_n"] == 6
    assert res_pig_surg["derived_porcine_zero_complications"] is True

    # Positive: 3/4 qualifying diabetic NHPs + 1/4 observed nonresponder (achieved=False, day=None, followup=90, capsule_day=90) PASSES!
    assert auth_valid["nhp_subjects"][3]["achieved_insulin_independence"] is False
    assert auth_valid["nhp_subjects"][3]["insulin_indep_day"] is None
    assert auth_valid["nhp_subjects"][3]["followup_duration_days"] == 90.0
    assert auth_valid["nhp_subjects"][3]["capsule_sampling_day"] == 90.0

    # HOLD: 1/4 nonresponder censored at Day 60 (< 90d, Month-3 capsule not yet sampled) triggers HOLD!
    nhp_short_fu = [
        *auth_valid["nhp_subjects"][:3],
        {**auth_valid["nhp_subjects"][3], "followup_duration_days": 60.0, "capsule_sampling_day": None},
    ]
    pay_short_fu, st_short_fu = mod.sync_gate33_fixture_current_assay_and_store(
        {**auth_valid, "nhp_subjects": nhp_short_fu}, store, arm_manifest=manifest,
    )
    res_short_fu = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
        pay_short_fu, arm_manifest=manifest, trusted_evidence_store=st_short_fu,
    )
    assert res_short_fu["status"] == "HOLD" and res_short_fu["promotion_authorized"] is False
    assert "HOLD_NHP_RIGHT_CENSORED_FOLLOWUP_LT_90D" in res_short_fu["hold_reasons"]

    for label, mutated, exp_reason in [
        ("nhp_nondiabetic_cohort_0_of_4", _nhp_mod({"preimplant_diabetic_verified": False, "baseline_exogenous_insulin_u_kg_d": 0.0, "insulin_indep_day": 0.0}), "R4O_05_NHP_ELIGIBLE_DIABETIC_N_LT_4_FAIL"),
        ("nhp_low_baseline_insulin", _nhp_mod({"baseline_exogenous_insulin_u_kg_d": 0.2}), "R4O_05_NHP_ELIGIBLE_DIABETIC_N_LT_4_FAIL"),
        ("nhp_high_baseline_cpeptide", _nhp_mod({"baseline_fasting_c_peptide_ng_ml": 0.5}), "R4O_05_NHP_ELIGIBLE_DIABETIC_N_LT_4_FAIL"),
        ("nhp_day90", _nhp_mod({"insulin_indep_day": 90.0}), "R4O_05_NHP_QUALIFIED_INSULIN_INDEPENDENCE_FAIL"),
        ("nhp_day150", _nhp_mod({"followup_duration_days": 180.0, "insulin_indep_day": 150.0}), "R4O_05_NHP_QUALIFIED_INSULIN_INDEPENDENCE_FAIL"),
        ("nhp_15000_ieq_kg", _nhp_mod({"dose_ieq_per_kg": 15000.0}), "R4O_05_NHP_QUALIFIED_INSULIN_INDEPENDENCE_FAIL"),
        ("nhp_18000_ieq_kg", _nhp_mod({"dose_ieq_per_kg": 18000.0}), "R4O_05_NHP_QUALIFIED_INSULIN_INDEPENDENCE_FAIL"),
        ("nhp_30um_capsule", _nhp_mod({"month3_capsule_um": 30.0}), "R4O_05_NHP_MONTH3_CAPSULE_EXCEEDS_TIER_MAX_FAIL"),
        ("nhp_residual_insulin", _nhp_mod({"residual_exogenous_insulin_u_kg_d": 0.10}), "R4O_05_NHP_QUALIFIED_INSULIN_INDEPENDENCE_FAIL"),
        ("nhp_gsis_delay", _nhp_mod({"paired_dynamic_gsis_pass": False}), "R4O_05_NHP_QUALIFIED_INSULIN_INDEPENDENCE_FAIL"),
        ("nhp_wrong_species", _nhp_mod({"species": "MOUSE"}), "R4O_05_NHP_SUBJECT_WRONG_SPECIES_FAIL"),
        ("nhp_wrong_lot", _nhp_mod({"lot_id": "OTHER-LOT"}), "R4O_05_NHP_SUBJECT_LOT_ID_MISMATCH"),
        ("porcine_survival_failed", _pig_mod({"survival_to_endpoint": False}), "R4O_04_PORCINE_SURVIVAL_TO_ENDPOINT_FAILED"),
        ("porcine_hemorrhage", _pig_mod({"major_hemorrhage_or_dehiscence": True}), "R4O_04_PORCINE_MAJOR_HEMORRHAGE_OR_DEHISCENCE_FAIL"),
        ("porcine_surgical_safety_false", _pig_mod({"surgical_safety_pass": False}), "R4O_04_PORCINE_SUBJECT_SURGICAL_SAFETY_FAILED"),
        ("porcine_19um_capsule", _pig_mod({"month3_capsule_um": 19.0}), "R4O_04_PORCINE_MONTH3_CAPSULE_EXCEEDS_TIER_MAX_FAIL"),
        ("porcine_retrieval_98pct", _pig_mod({"retrieval_mass_pct": 98.0}), "PORCINE_ENBLOC_MASS_RETRIEVAL_LT_99P9PCT_FAIL"),
        ("porcine_100pct_with_933p5M_residual", _pig_mod({"retrieval_mass_pct": 100.0, "total_implanted_cells": 933_500_000, "residual_viable_cells_measured": 933_500_000, "residual_sampling_fraction": 1.0}), "PORCINE_RETRIEVAL_100PCT_CONTRADICTS_RESIDUAL_VIABLE_CELLS_FAIL"),
        ("porcine_sampling_denom_inconsistent", _pig_mod({"retrieval_mass_pct": 99.94, "total_implanted_cells": 450_000_000, "residual_viable_cells_measured": 150_000, "residual_sampling_fraction": 0.05}), "PORCINE_RETRIEVAL_VS_RESIDUAL_CELL_DENOMINATOR_INCONSISTENT_FAIL"),
        ("porcine_huge_int_cells", _pig_mod({"residual_viable_cells_measured": 10 ** 400}), "INVALID_PORCINE_RESIDUAL_VIABLE_CELLS_MEASURED"),
        # Round-4 P1 (Review C2 #2): Ex-vivo rest assay conditions, collection day & derived ratios
        ("exvivo_21pct_normoxic_o2", {**auth_valid, "rest_challenge_o2_pct": 21.0}, "H46E03_REST_CHALLENGE_O2_PCT_NOT_2P0_FAIL"),
        ("exvivo_two_pulse_false", {**auth_valid, "rest_two_pulse_gsis_verified": False}, "H46E03_TWO_PULSE_GSIS_NOT_VERIFIED_FAIL"),
        ("exvivo_lot_mismatch", {**auth_valid, "rest_assay_lot_id": "WRONG-REST-LOT"}, "H46E03_REST_ASSAY_LOT_ID_MISMATCH"),
        ("exvivo_day1_for_day14_cpep", {**auth_valid, "rest_endpoint_type": "day14_stimulated_c_peptide", "rest_collection_day": 1.0}, "H46E04_COLLECTION_DAY_LT_14_FOR_DAY14_STIMULATED_CPEPTIDE_FAIL"),
        ("exvivo_day5_for_day7_beta_mass", {**auth_valid, "rest_endpoint_type": "day7_beta_mass", "rest_collection_day": 5.0}, "H46E04_COLLECTION_DAY_LT_7_FOR_DAY7_BETA_MASS_FAIL"),
        ("exvivo_overstated_claimed_ratio", {**auth_valid, "rest_endpoint_rested_value": 1.55, "rest_endpoint_control_value": 1.50, "h46e04_day14_cpeptide_or_mass_fold_ctrl": 1.28}, "H46E04_CLAIMED_FOLD_CONTRADICTS_DERIVED_MEASURED_RATIO_FAIL"),
        ("exvivo_inconsistent_gsis_summary", {**auth_valid, "oq018_post_washout_gsis_si": 4.5}, "OQ018_CLAIMED_GSIS_SI_INCONSISTENT_WITH_TWO_PULSE_MEASUREMENTS"),
    ]:
        res = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(mutated, arm_manifest=manifest, trusted_evidence_store=store)
        assert res["status"] == "FAIL" and res["promotion_authorized"] is False, f"{label} did not FAIL: {res}"
        assert exp_reason in res["fail_reasons"], f"{label} missing {exp_reason}: {res['fail_reasons']}"

    # Positive: day7_beta_mass at rest_collection_day=7.0 with valid derived ratio PASSES (primary credit stays 0.0)!
    pay_d7, st_d7 = mod.sync_gate33_fixture_current_assay_and_store(
        {**auth_valid, "rest_endpoint_type": "day7_beta_mass", "rest_collection_day": 7.0},
        store, arm_manifest=manifest,
    )
    res_d7 = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
        pay_d7,
        arm_manifest=manifest,
        trusted_evidence_store=st_d7,
    )
    assert res_d7["status"] == "PASS" and res_d7["promotion_authorized"] is True and res_d7["primary_exvivo_rest_h4_credit_pp"] == 0.0


def test_13_gate33_trusted_upstream_store_synthetic_isolation_and_manifest_immutability() -> None:
    """Round-5 v2_round5_unified 14-field receipts, bank/scope/authority/prerequisite binding, synthetic isolation, & manifest immutability."""
    mod = _load_verifier()
    manifest = json.loads(ARM_MANIFEST_PATH.read_text(encoding="utf-8"))

    # (a) SYNTHETIC_FIXTURE MUST NEVER return promotion_authorized=True (even with a store!)
    synth_y = mod.make_synthetic_valid_gate33_payload(manifest, arm_key="Y", site="R4_OMENTUM_LEAD")
    _, synth_store = mod._make_upstream_fixture_bundle(manifest, arm_key="Y", lot_id=synth_y["lot_id"], evidence_tier="SYNTHETIC_FIXTURE", bank_id=synth_y["bank_id"])
    synth_store[synth_y["current_assay_evidence_record"]["record_id"]] = dict(synth_y["current_assay_evidence_record"])
    res_synth = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(synth_y, arm_manifest=manifest, trusted_evidence_store=synth_store)
    assert res_synth["status"] == "SYNTHETIC_SELF_TEST_PASS"
    assert res_synth["decision"] == "SYNTHETIC_SELF_TEST_PASS"
    assert res_synth["promotion_authorized"] is False

    # (b) ALL THREE eligible omental arms (Y=allogeneic_hiPSC, D=autologous_hiPSC, Z=allogeneic_EnSC) PASS authentically
    #     under BOTH record_id-keyed AND archive_sha256-keyed trusted_evidence_store!
    for arm_k, exp_origin in (("Y", "allogeneic_hiPSC"), ("D", "autologous_hiPSC"), ("Z", "allogeneic_EnSC")):
        pay_a, st_a = mod.make_mock_authenticated_wetlab_fixture_and_store(manifest, arm_key=arm_k, site="R4_OMENTUM_LEAD")
        assert pay_a["upstream_gate32_record"]["bank_origin"] == exp_origin
        r_id = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(pay_a, arm_manifest=manifest, trusted_evidence_store=st_a)
        assert r_id["status"] == "PASS" and r_id["promotion_authorized"] is True, f"Arm {arm_k} record_id store failed: {r_id}"
        st_by_sha = {v["archive_sha256"]: v for v in st_a.values()}
        r_sha = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(pay_a, arm_manifest=manifest, trusted_evidence_store=st_by_sha)
        assert r_sha["status"] == "PASS" and r_sha["promotion_authorized"] is True, f"Arm {arm_k} archive_sha256 store failed: {r_sha}"

    # (c) AUTHENTICATED_ARCHIVED_WETLAB WITHOUT trusted_evidence_store MUST HOLD (promotion_authorized=False)
    auth_y, store_y = mod.make_mock_authenticated_wetlab_fixture_and_store(manifest, arm_key="Y", site="R4_OMENTUM_LEAD")
    res_no_store = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(auth_y, arm_manifest=manifest, trusted_evidence_store=None)
    assert res_no_store["status"] == "HOLD" and res_no_store["promotion_authorized"] is False

    auth_book, store_book = mod.make_mock_authenticated_wetlab_fixture_and_store(manifest, arm_key="Y", scope="STAGE0_EXPERIMENT_BOOKING")
    res_book = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(auth_book, arm_manifest=manifest, trusted_evidence_store=store_book)
    assert res_book["status"] == "PASS_BOOKING_ONLY" and res_book["experiment_booking_authorized"] is True and res_book["promotion_authorized"] is False

    # (d) Mutated caller-supplied arm_manifest MUST be REJECTED immediately
    mut_manifest = copy.deepcopy(manifest)
    mut_manifest["arms"]["D"]["r4_sars_backup_eligible"] = True
    auth_d_sars, store_d = mod.make_mock_authenticated_wetlab_fixture_and_store(manifest, arm_key="D", site="R4_SARS_FREE_BACKUP")
    res_mut_man = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(auth_d_sars, arm_manifest=mut_manifest, trusted_evidence_store=store_d)
    assert res_mut_man["status"] == "FAIL" and res_mut_man["promotion_authorized"] is False
    assert "MUTATED_OR_UNVERIFIED_CALLER_ARM_MANIFEST_REJECTED" in res_mut_man["fail_reasons"]

    # (e) Audit F1 / Review Shared #1-#2: bank_id binding across ALL 3 upstream records + candidate bank_id!
    # Three individually sealed records with 3 DIFFERENT bank_ids MUST FAIL!
    diff_banks_pay = copy.deepcopy(auth_y)
    diff_banks_store = {}
    for rk, b_alt in (
        ("upstream_gate32_record", "BANK-A-001"),
        ("upstream_gate0v_record", "BANK-B-002"),
        ("upstream_gate5_oq012_record", "BANK-C-003"),
    ):
        sealed_b = mod.seal_upstream_evidence_record({**{k: v for k, v in diff_banks_pay[rk].items() if k != "archive_sha256"}, "bank_id": b_alt})
        diff_banks_pay[rk] = sealed_b
        diff_banks_store[sealed_b["record_id"]] = sealed_b
    res_diff_banks = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(diff_banks_pay, arm_manifest=manifest, trusted_evidence_store=diff_banks_store)
    assert res_diff_banks["status"] == "FAIL" and res_diff_banks["promotion_authorized"] is False
    assert "UPSTREAM_BANK_ID_CROSS_RECORD_MISMATCH" in res_diff_banks["fail_reasons"]

    # Candidate bank_id differing from all 3 identical upstream records MUST FAIL!
    res_cand_bank = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
        {**auth_y, "bank_id": "BANK-CANDIDATE-DIFFERENT"}, arm_manifest=manifest, trusted_evidence_store=store_y,
    )
    assert res_cand_bank["status"] == "FAIL" and "UPSTREAM_GATE34_BANK_ID_MISMATCH" in res_cand_bank["fail_reasons"]

    # Gate 34 with BANK_QUALIFICATION_ONLY or promotion_authorized=False MUST FAIL clinical promotion!
    for label, g32_patch, exp_err in [
        ("g34_bank_only_scope", {"authority_scope": "BANK_QUALIFICATION_ONLY"}, "UPSTREAM_GATE34_AUTHORITY_SCOPE_NOT_CLINICAL_LOT_RELEASE"),
        ("g34_promo_withheld", {"promotion_authorized": False}, "UPSTREAM_GATE34_PROMOTION_AUTHORIZATION_WITHHELD"),
        ("g34_conflated_construct_sha", {"construct_manifest_sha256": mod.EXPECTED_CANONICAL_MANIFEST_SHA256}, "UPSTREAM_GATE34_CONSTRUCT_MANIFEST_SHA256_INVALID_OR_CONFLATED"),
        ("g34_diff_construct_sha", {"construct_manifest_sha256": "a" * 64}, "UPSTREAM_CONSTRUCT_MANIFEST_SHA256_CROSS_RECORD_MISMATCH"),
    ]:
        bad_g32 = mod.seal_upstream_evidence_record({**{k: v for k, v in auth_y["upstream_gate32_record"].items() if k != "archive_sha256"}, **g32_patch})
        st_b = {**store_y, bad_g32["record_id"]: bad_g32}
        rb = mod.evaluate_gate33_route4_omentum_and_exvivo_rest({**auth_y, "upstream_gate32_record": bad_g32}, arm_manifest=manifest, trusted_evidence_store=st_b)
        assert rb["status"] == "FAIL" and rb["promotion_authorized"] is False, f"{label} did not FAIL: {rb}"
        assert exp_err in rb["fail_reasons"], f"{label} missing {exp_err}: {rb['fail_reasons']}"

    # Gate 0V: bank-only decision, opposing allo/auto scope, and legacy non-GY030 lineages MUST FAIL!
    for label, g0v_patch, exp_err in [
        ("g0v_bank_only_decision", {"decision": "PASS_WHOLEGRAFT_BANK_QUALIFICATION"}, "UPSTREAM_GATE0V_BANK_ONLY_DECISION_REJECTED_FOR_CLINICAL_PROMOTION"),
        ("g0v_autologous_on_allogeneic_Y", {"decision": "PASS_WHOLEGRAFT_AUTOLOGOUS_PROCESS_QUAL"}, "UPSTREAM_GATE0V_ORIGIN_DECISION_SCOPE_MISMATCH"),
        ("g0v_missing_plvap_iec", {"lineages_verified": ["alpha", "beta", "delta", "pericyte"]}, "GY030_INCOMPLETE_5LINEAGE_WHOLE_GRAFT_PANEL"),
        ("g0v_legacy_round3_lineage_names", {"lineages_verified": ["ALPHA", "BETA", "DELTA", "DUCTAL_OR_EXOCRINE", "OFF_TARGET_OR_PROGENITOR"]}, "GY030_INCOMPLETE_5LINEAGE_WHOLE_GRAFT_PANEL"),
    ]:
        bad_g0v = mod.seal_upstream_evidence_record({**{k: v for k, v in auth_y["upstream_gate0v_record"].items() if k != "archive_sha256"}, **g0v_patch})
        st_b = {**store_y, bad_g0v["record_id"]: bad_g0v}
        rb = mod.evaluate_gate33_route4_omentum_and_exvivo_rest({**auth_y, "upstream_gate0v_record": bad_g0v}, arm_manifest=manifest, trusted_evidence_store=st_b)
        assert rb["status"] == "FAIL" and rb["promotion_authorized"] is False, f"{label} did not FAIL: {rb}"
        assert exp_err in rb["fail_reasons"], f"{label} missing {exp_err}: {rb['fail_reasons']}"

    # Autologous D1b receiving an allogeneic Gate-0V decision OR allogeneic bank_origin MUST FAIL!
    auth_d, store_d_om = mod.make_mock_authenticated_wetlab_fixture_and_store(manifest, arm_key="D", site="R4_OMENTUM_LEAD")
    allo_g0v_for_d = mod.seal_upstream_evidence_record({
        **{k: v for k, v in auth_d["upstream_gate0v_record"].items() if k != "archive_sha256"},
        "decision": "PASS_WHOLEGRAFT_LOT_RELEASE_SURROGATE",
    })
    res_allo_g0v_d = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
        {**auth_d, "upstream_gate0v_record": allo_g0v_for_d}, arm_manifest=manifest, trusted_evidence_store={**store_d_om, allo_g0v_for_d["record_id"]: allo_g0v_for_d},
    )
    assert res_allo_g0v_d["status"] == "FAIL" and "UPSTREAM_GATE0V_ORIGIN_DECISION_SCOPE_MISMATCH" in res_allo_g0v_d["fail_reasons"]

    allo_for_d = mod.seal_upstream_evidence_record({
        **{k: v for k, v in auth_d["upstream_gate32_record"].items() if k != "archive_sha256"},
        "bank_origin": "allogeneic_hiPSC",
    })
    res_allo_d = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
        {**auth_d, "upstream_gate32_record": allo_for_d}, arm_manifest=manifest, trusted_evidence_store={**store_d_om, allo_for_d["record_id"]: allo_for_d},
    )
    assert res_allo_d["status"] == "FAIL" and "UPSTREAM_GATE34_BANK_ORIGIN_MISMATCH" in res_allo_d["fail_reasons"]

    # Gate 5: swapping to a different valid Gate 5 record WITHOUT updating Gate 34 prerequisite digest MUST FAIL (Review #3);
    # updating Gate 34 prerequisite_archive_sha256s["GATE-5"] to bind g5_short restores PASS!
    g5_short = mod.seal_upstream_evidence_record({**{k: v for k, v in auth_y["upstream_gate5_oq012_record"].items() if k != "archive_sha256"}, "decision": "PASS_GATE5_OQ012"})
    res_g5_unbound = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
        {**auth_y, "upstream_gate5_oq012_record": g5_short}, arm_manifest=manifest, trusted_evidence_store={**store_y, g5_short["record_id"]: g5_short},
    )
    assert res_g5_unbound["status"] == "FAIL" and "UPSTREAM_GATE34_PREREQUISITE_GATE5_SHA256_MISMATCH" in res_g5_unbound["fail_reasons"]

    g32_bound_g5 = mod.seal_upstream_evidence_record({
        **{k: v for k, v in auth_y["upstream_gate32_record"].items() if k != "archive_sha256"},
        "prerequisite_archive_sha256s": {
            "GATE-0V": auth_y["upstream_gate0v_record"]["archive_sha256"],
            "GATE-5": g5_short["archive_sha256"],
        },
    })
    res_g5_ok = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
        {**auth_y, "upstream_gate32_record": g32_bound_g5, "upstream_gate5_oq012_record": g5_short},
        arm_manifest=manifest,
        trusted_evidence_store={**store_y, g32_bound_g5["record_id"]: g32_bound_g5, g5_short["record_id"]: g5_short},
    )
    assert res_g5_ok["status"] == "PASS" and res_g5_ok["promotion_authorized"] is True

    g5_withheld = mod.seal_upstream_evidence_record({**{k: v for k, v in auth_y["upstream_gate5_oq012_record"].items() if k != "archive_sha256"}, "promotion_authorized": False})
    res_g5_fail = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
        {**auth_y, "upstream_gate5_oq012_record": g5_withheld}, arm_manifest=manifest, trusted_evidence_store={**store_y, g5_withheld["record_id"]: g5_withheld},
    )
    assert res_g5_fail["status"] == "FAIL" and "UPSTREAM_GATE5_OQ012_PROMOTION_AUTHORIZATION_WITHHELD" in res_g5_fail["fail_reasons"]

    # Zero digest, tampered store body, and missing store entry MUST FAIL!
    bad_zero = copy.deepcopy(auth_y)
    bad_zero["upstream_gate32_record"]["archive_sha256"] = "0" * 64
    assert mod.evaluate_gate33_route4_omentum_and_exvivo_rest(bad_zero, arm_manifest=manifest, trusted_evidence_store=store_y)["status"] == "FAIL"

    tampered_store = copy.deepcopy(store_y)
    g32_id = auth_y["upstream_gate32_record"]["record_id"]
    tampered_store[g32_id]["lot_id"] = "TAMPERED-LOT"
    res_tamp_st = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(auth_y, arm_manifest=manifest, trusted_evidence_store=tampered_store)
    assert res_tamp_st["status"] == "FAIL" and "UPSTREAM_GATE34_TRUSTED_ARCHIVE_BODY_TAMPERED" in res_tamp_st["fail_reasons"]

    empty_store: dict[str, Any] = {}
    res_empty_st = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(auth_y, arm_manifest=manifest, trusted_evidence_store=empty_store)
    assert res_empty_st["status"] == "FAIL" and "UPSTREAM_GATE34_RECORD_NOT_FOUND_IN_TRUSTED_STORE" in res_empty_st["fail_reasons"]

    # Every top-level mandatory key deletion MUST withhold promotion (HOLD or FAIL, never PASS)
    for k in list(auth_y.keys()):
        dropped = {kk: vv for kk, vv in auth_y.items() if kk != k}
        rd = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(dropped, arm_manifest=manifest, trusted_evidence_store=store_y)
        assert rd["promotion_authorized"] is False and rd["status"] in ("HOLD", "FAIL"), f"Dropping {k} did not withhold promotion: {rd}"

    # Strict JSON duplicate-key & NaN rejection
    with pytest.raises(ValueError, match="Duplicate JSON key"):
        mod.load_strict_json_text('{"a": 1, "a": 2}', "dup_test")
    with pytest.raises(ValueError, match="Non-finite JSON constant"):
        mod.load_strict_json_text('{"x": NaN}', "nan_test")


def test_14_clinical_fidelity_side_contract_gy034_protocol_draft_and_fail_closed_10_quotes() -> None:
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    gy = json.loads(GY034_PATH.read_text(encoding="utf-8"))
    doc = PROTOCOL_DOC_PATH.read_text(encoding="utf-8")
    rec = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))

    assert sc["staged_slot_id"] == "IIP-0047" and sc["contribution_id"] == "IIP-0056" and sc["decision_id"] == "DEC-137" and sc["gate_id"] == "GATE-35"
    assert sc["canonical_wave6_contract_pins"]["canonical_arm_manifest_sha256"] == rec["canonical_contract_provenance"]["arm_manifest_sha256"]
    assert sc["canonical_wave6_contract_pins"]["wave6_master_contract_sha256"] == rec["canonical_contract_provenance"]["master_contract_sha256"]
    assert sc["canonical_wave6_contract_pins"]["wave6_master_contract_file_sha256"] == rec["canonical_contract_provenance"]["master_contract_file_sha256"]
    assert sc["computational_odds_policy"]["design_a_zero_post_transplant_drugs_and_exvivo_rest"] is True
    assert sc["computational_odds_policy"]["design_a_zero_additional_biologics_beyond_v080_catalase_hydrogel"] is True
    assert sc["computational_odds_policy"]["design_a_contains_preexisting_p04040_catalase_hydrogel"] is True
    assert sc["computational_odds_policy"]["design_a_strictly_zero_protein_biologics"] is False
    # Audit F16 P2: Stacked-load 2,400 row accurately labeled as two-plane overload surrogate with exact 0/10 um face/core
    assert "two-plane overload surrogate" in doc.lower()
    assert "12.0622/11.3664" in doc and "4.4184/3.7651" in doc
    assert gy["graveyard_card_id"] == "GY-034" and gy["severity_level"] == "BLOCK"
    assert set(rec["verified_pmids"]) == set(sc["primary_citations"]["pmids"])
    assert set(gy["pmids"]).issubset(set(rec["verified_pmids"]))

    # Zero retired CDK1p::hTMPK switch drift or unsubstantiated toxicity ratio claims (public artifacts)
    for text_blob in (SIDE_CONTRACT_PATH.read_text(encoding="utf-8"), GY034_PATH.read_text(encoding="utf-8"), doc):
        assert "cdk1p::htmpk" not in text_blob.lower() and "cdk1::htmpk" not in text_blob.lower(), "Retired CDK1p::hTMPK switch drift found"
        assert "14-29x toxic" not in text_blob.lower() and "14 to 29x toxic" not in text_blob.lower(), "Unsubstantiated toxicity ratio found"
        assert "blueprint gate 5" in text_blob.lower() or "gate-5" in text_blob.lower(), "Missing Blueprint Gate 5 OQ-012 attribution"

    # Clinical fidelity assertions (R2-21, R2-24, Review P1)
    clin = rec["part_c_lead_visceral_r4_omentum"]["clinical_and_nhp_evidence_fidelity"]
    assert clin["nct02213003_miami_trial_results_2025_08_12"]["enrollment_n"] == 3
    assert clin["nct02213003_miami_trial_results_2025_08_12"]["calendar_study_duration_years"] == 10
    assert clin["nct02213003_miami_trial_results_2025_08_12"]["serious_adverse_events"] == "0/3 (0%)"
    assert clin["verhoeff_2022_pmid35676866"]["extrahepatic_n"] == 9
    assert "stimulated c-peptide" in clin["verhoeff_2022_pmid35676866"]["stimulated_c_peptide_comparison"].lower()
    assert clin["burke_2024_pmid38848367"]["ppcn_only_biocompatibility_cohort_n"] == 4
    assert clin["burke_2024_pmid38848367"]["autologous_graft_cohort_n"] == 2
    assert "partial pancreatectomy" in clin["burke_2024_pmid38848367"]["autologous_graft_model"].lower()
    assert "scenario parameter" in clin["c4_r4_route_cap_assumption_disclosure"].lower()

    if (PKG_ROOT / ".openislet_public_bundle").is_file():
        pytest.skip("Public contract/protocol/graveyard/clinical-fidelity checks passed; private Wave-6 draft dossier and PubMed abstract fixture are excluded from .openislet_public_bundle.")

    txt = DRAFT_PATH.read_text(encoding="utf-8")
    lines = txt.splitlines()
    assert "cdk1p::htmpk" not in txt.lower() and "cdk1::htmpk" not in txt.lower(), "Retired CDK1p::hTMPK switch drift found"
    assert "14-29x toxic" not in txt.lower() and "14 to 29x toxic" not in txt.lower(), "Unsubstantiated toxicity ratio found"
    assert "blueprint gate 5" in txt.lower() or "gate-5" in txt.lower(), "Missing Blueprint Gate 5 OQ-012 attribution"

    # Exact draft length, line length, and template.ts structure
    assert 16000 <= len(txt) <= 24000, f"Draft length {len(txt)} outside [16000, 24000]"
    assert max(len(l) for l in lines) <= 1800, f"Max line length {max(len(l) for l in lines)} > 1800"
    h1s = [l for l in lines if l.startswith("# ") and not l.startswith("## ")]
    h2s = [l[3:].strip() for l in lines if l.startswith("## ") and not l.startswith("### ")]
    assert len(h1s) == 1
    assert h2s == ["Evidence", "What I propose changing", "How this could be wrong", "Cheapest way to check it", "AI tools used"]
    header = txt.split("## Evidence", 1)[0]
    for field in ("**Type:**", "**Claim in one sentence:**", "**In plain English:**", "**Affects test:**", "**Affects design:**"):
        assert field in header
    assert "**Type:** Improvement" in header

    # Allowed URLs, zero local paths, zero emails, zero phone false positives
    assert ("/" + "Users/") not in txt and "/tmp/" not in txt, "Local path leaked into draft"
    urls = re.findall(r"https?://[^\s<>()\[\]\"'`]+", txt)
    assert len(urls) >= 20
    for u in urls:
        host = (urlparse(u).hostname or "").lower().removeprefix("www.")
        assert any(host == a or host.endswith("." + a) for a in ALLOWED_HOSTS), f"Disallowed link host: {u}"
    for w in txt.split():
        if "@" in w and len(w) <= 254:
            w2 = w.strip("(\"'<[)\"'>].,;:")
            if w2.count("@") == 1:
                at = w2.index("@")
                assert not (at > 0 and re.match(r"^[^\s@]+\.[A-Za-z]{2,}$", w2[at + 1 :])), f"Email found: {w2}"
    scrub = re.sub(r"https?://[^\s<>()\[\]\"'`]+", " ", txt, flags=re.I)
    scrub = re.sub(r"\b10\.\d{4,9}/[^\s<>()\[\]\"'`]+", " ", scrub, flags=re.I)
    scrub = re.sub(r"\b\d{4}-\d{4}-\d{4}-\d{3}[\dX]\b", " ", scrub, flags=re.I)
    scrub = re.sub(r"\bPMC\d{5,9}\b", " ", scrub, flags=re.I)
    scrub = re.sub(r"\b\d{5,9}\b", " ", scrub)
    assert re.findall(r"(?<!\d)(?:\+?\d[\s().-]?){9,14}\d(?!\d)", scrub) == []

    # FAIL-CLOSED PER-SPAN PUBMED QUOTE VERIFICATION (R2-23: NEVER skip; check ALL 10 quotes!)
    assert PUBMED_FIXTURE_PATH.is_file(), f"Missing mandatory verified PubMed fixture: {PUBMED_FIXTURE_PATH}"
    fixture_rows = json.loads(PUBMED_FIXTURE_PATH.read_text(encoding="utf-8"))

    def _norm(s: str | None) -> str:
        s = s or ""
        return re.sub(
            r"\s+",
            " ",
            s.replace("\u2265", ">=")
            .replace("\u2264", "<=")
            .replace("\u03bc", "mu")
            .replace("\u00b5", "mu")
            .replace("\u03b1", "alpha")
            .replace("\u03b2", "beta")
            .replace("\u2013", "-")
            .replace("\u2014", "-")
            .replace("%", " percent"),
        ).strip().lower()

    fixture_map = {str(item["pmid"]): _norm(item["abstract"]) for item in fixture_rows if isinstance(item, dict) and item.get("pmid")}
    assert set(fixture_map.keys()) == set(rec["verified_pmids"]), "PubMed fixture PMID set mismatch"

    efetch_map: dict[str, str] = {}
    if EFETCH_CACHE_PATH.is_file():
        for item in json.loads(EFETCH_CACHE_PATH.read_text(encoding="utf-8")):
            if isinstance(item, dict) and item.get("pmid") and item.get("abstract"):
                efetch_map[str(item["pmid"])] = _norm(item["abstract"])

    checked_quotes = 0
    for li, line in enumerate(lines, 1):
        for m in re.finditer(r'"([^"]{25,})"', line):
            q_raw = m.group(1)
            q_norm = _norm(q_raw)
            pre = line[max(0, m.start() - 400) : m.start()]
            pre_pmids = re.findall(r"PMID:\s*(\d{5,9})", pre)
            assert pre_pmids, f"Line {li} verbatim quote lacks immediately preceding same-line PMID: {q_raw!r}"
            attributed_pmid = pre_pmids[-1]
            assert attributed_pmid in fixture_map, f"Line {li} unknown attributed PMID:{attributed_pmid}"
            assert q_norm in fixture_map[attributed_pmid], (
                f"Fail-closed per-span quote match FAILED on line {li} for PMID:{attributed_pmid}: {q_raw!r}"
            )
            if attributed_pmid in efetch_map:
                assert q_norm in efetch_map[attributed_pmid], (
                    f"Per-span quote FAILED against shared efetch_60.json on line {li} for PMID:{attributed_pmid}: {q_raw!r}"
                )
            checked_quotes += 1

    assert checked_quotes == 10, f"Expected all 10 verbatim quotes verified fail-closed, found {checked_quotes}"

    cited_pmids = set(re.findall(r"PMID:\s*(\d{5,9})", txt))
    assert cited_pmids == set(rec["verified_pmids"])
    # Review #22: Ceiling column explicitly labeled as independent-block product of hurdle caps
    assert "independent-block product of hurdle caps" in txt.lower()
    assert any("Cap-Prod% (Indep.-Block Ceiling)" in l and l.startswith("| ") for l in lines)


def test_15_round5_final_closures_all_review_and_sol_findings() -> None:
    """Exhaustive Round-5..14 regression tests for Review (#3, #4, #5, #6, #7, #10) & Audit (R4-01, R4-02, R4-03, R4-04)."""
    mod = _load_verifier()
    manifest = json.loads(ARM_MANIFEST_PATH.read_text(encoding="utf-8"))
    auth_y, store_y = mod.make_mock_authenticated_wetlab_fixture_and_store(manifest, arm_key="Y", site="R4_OMENTUM_LEAD")

    def _with_sealed_g5(
        base_pay: dict[str, Any],
        base_st: dict[str, Any],
        k_s: int,
        n_t: int,
        u95_rep: float,
        *,
        f_clon: float = 0.50,
        eta_det: float = 0.80,
        n_eff: int | None = None,
    ) -> tuple[dict[str, Any], dict[str, Any]]:
        eff_n = int(n_t * f_clon * eta_det) if n_eff is None else n_eff
        g5 = mod.seal_upstream_evidence_record({
            **{k: v for k, v in base_pay["upstream_gate5_oq012_record"].items() if k != "archive_sha256"},
            "survivor_count_k": k_s,
            "tested_cells_n": n_t,
            "clonogenic_fraction_f": f_clon,
            "spike_in_detection_efficiency_eta": eta_det,
            "effective_clonogenic_trials_n_eff": eff_n,
            "u95_exact": u95_rep,
        })
        g34 = mod.seal_upstream_evidence_record({
            **{k: v for k, v in base_pay["upstream_gate32_record"].items() if k != "archive_sha256"},
            "prerequisite_archive_sha256s": {
                "GATE-0V": base_pay["upstream_gate0v_record"]["archive_sha256"],
                "GATE-5": g5["archive_sha256"],
            },
        })
        pay = {**base_pay, "upstream_gate32_record": g34, "upstream_gate5_oq012_record": g5}
        st = {**base_st, g34["record_id"]: g34, g5["record_id"]: g5}
        return pay, st

    # 1. Live Blueprint Section 7 OQ-012 exact 75-digit Decimal Clopper-Pearson U95 (k==0, n_eff>=299,573,228, U95<=1e-8)!
    u95_pass_bound = mod.clopper_pearson_u95(0, 299_573_228)
    assert u95_pass_bound <= 1.0e-8
    p_b_ok, s_b_ok = _with_sealed_g5(auth_y, store_y, 0, 1_000_000_000, u95_pass_bound, f_clon=0.50, eta_det=0.60, n_eff=299_573_228)
    r_b_ok = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_b_ok, arm_manifest=manifest, trusted_evidence_store=s_b_ok)
    assert r_b_ok["status"] == "PASS" and r_b_ok["promotion_authorized"] is True

    for label, k_s, n_t, u95_rep, exp_err in [
        ("99983553_of_1e12_survivor_fail", 99_983_553, 10 ** 12, 1.0e-4, "FAIL_GATE5_OQ012_NONZERO_SURVIVOR_OR_U95_GT_1E8"),
        ("100k_of_1005216927_survivor_fail", 100_000, 1_005_216_927, 1.0e-4, "FAIL_GATE5_OQ012_NONZERO_SURVIVOR_OR_U95_GT_1E8"),
        ("10_of_100k_forged_1e6", 10, 100_000, 1.0e-6, "FAIL_GATE5_OQ012_NONZERO_SURVIVOR_OR_U95_GT_1E8"),
        ("100k_of_100k_forged_1e6", 100_000, 100_000, 1.0e-6, "FAIL_GATE5_OQ012_NONZERO_SURVIVOR_OR_U95_GT_1E8"),
        ("1_of_100k_survivor_fail", 1, 100_000, 4.74e-5, "FAIL_GATE5_OQ012_NONZERO_SURVIVOR_OR_U95_GT_1E8"),
        ("0_of_1e12_plus_1_above_domain", 0, 10 ** 12 + 1, 3.0e-12, "INVALID_UPSTREAM_GATE5_TESTED_CELLS_N"),
    ]:
        pb, sb = _with_sealed_g5(auth_y, store_y, k_s, n_t, u95_rep)
        rb = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(pb, arm_manifest=manifest, trusted_evidence_store=sb)
        assert rb["status"] == "FAIL" and rb["promotion_authorized"] is False, f"{label} did not FAIL: {rb}"
        assert exp_err in rb["fail_reasons"], f"{label} missing {exp_err}: {rb['fail_reasons']}"

    # Understated u95_exact on a passing (0, 400M) effective-trial count pair MUST FAIL!
    pb_under, sb_under = _with_sealed_g5(auth_y, store_y, 0, 1_000_000_000, 1.0e-9, f_clon=0.50, eta_det=0.80, n_eff=400_000_000)
    rb_under = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(pb_under, arm_manifest=manifest, trusted_evidence_store=sb_under)
    assert rb_under["status"] == "FAIL" and "GATE5_UNDERSTATED_OR_FORGED_U95_EXACT" in rb_under["fail_reasons"]

    # Prerequisite digest mismatch on Gate 0V & omitted prerequisite_archive_sha256s on Gate 34 MUST FAIL!
    g34_no_pr = mod.seal_upstream_evidence_record({k: v for k, v in auth_y["upstream_gate32_record"].items() if k not in ("archive_sha256", "prerequisite_archive_sha256s")})
    r_no_pr = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
        {**auth_y, "upstream_gate32_record": g34_no_pr}, arm_manifest=manifest, trusted_evidence_store={**store_y, g34_no_pr["record_id"]: g34_no_pr},
    )
    assert r_no_pr["status"] == "FAIL" and "UPSTREAM_GATE34_MISSING_PREREQUISITE_ARCHIVE_SHA256S" in r_no_pr["fail_reasons"]

    g34_bad_0v = mod.seal_upstream_evidence_record({
        **{k: v for k, v in auth_y["upstream_gate32_record"].items() if k != "archive_sha256"},
        "prerequisite_archive_sha256s": {"GATE-0V": "f" * 64, "GATE-5": auth_y["upstream_gate5_oq012_record"]["archive_sha256"]},
    })
    r_bad_0v = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
        {**auth_y, "upstream_gate32_record": g34_bad_0v}, arm_manifest=manifest, trusted_evidence_store={**store_y, g34_bad_0v["record_id"]: g34_bad_0v},
    )
    assert r_bad_0v["status"] == "FAIL" and "UPSTREAM_GATE34_PREREQUISITE_GATE0V_SHA256_MISMATCH" in r_bad_0v["fail_reasons"]

    # 2. Audit R4-01: Contradictory physical/release/modeled authority flags rejected on EVERY upstream & current record!
    for rk, pfx in (
        ("upstream_gate0v_record", "UPSTREAM_GATE0V"),
        ("upstream_gate32_record", "UPSTREAM_GATE34"),
        ("upstream_gate5_oq012_record", "UPSTREAM_GATE5_OQ012"),
        ("current_assay_evidence_record", "CURRENT_ASSAY_GATE35"),
    ):
        for flag_k, flag_v, exp_suf in (
            ("physical_qualification_complete", False, "PHYSICAL_QUALIFICATION_INCOMPLETE_REJECTED"),
            ("release_authorizing", False, "RELEASE_AUTHORIZING_FALSE_REJECTED"),
            ("modeled_qualification_only", True, "MODELED_QUALIFICATION_ONLY_REJECTED"),
            ("qualification_scope", "MODELED_PENDING_PHYSICAL", "MODELED_OR_PENDING_QUALIFICATION_SCOPE_REJECTED"),
        ):
            bad_rec = mod.seal_upstream_evidence_record({**{k: v for k, v in auth_y[rk].items() if k != "archive_sha256"}, flag_k: flag_v})
            pay_f = {**auth_y, rk: bad_rec}
            st_f = {**store_y, bad_rec["record_id"]: bad_rec}
            if rk in ("upstream_gate0v_record", "upstream_gate5_oq012_record"):
                g32_upd = mod.seal_upstream_evidence_record({
                    **{k: v for k, v in auth_y["upstream_gate32_record"].items() if k != "archive_sha256"},
                    "prerequisite_archive_sha256s": {
                        "GATE-0V": pay_f["upstream_gate0v_record"]["archive_sha256"],
                        "GATE-5": pay_f["upstream_gate5_oq012_record"]["archive_sha256"],
                    },
                })
                pay_f["upstream_gate32_record"] = g32_upd
                st_f[g32_upd["record_id"]] = g32_upd
            rf = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(pay_f, arm_manifest=manifest, trusted_evidence_store=st_f)
            assert rf["status"] == "FAIL" and rf["promotion_authorized"] is False, f"{rk}.{flag_k} did not FAIL: {rf}"
            assert f"{pfx}_{exp_suf}" in rf["fail_reasons"], f"{rk}.{flag_k} missing {pfx}_{exp_suf}: {rf['fail_reasons']}"

    # 3. Review #5: Conflicting trusted_evidence_store aliases (record_id vs archive_sha256) MUST FAIL CLOSED!
    # First confirm consistent dual-keyed store PASSES cleanly:
    dual_ok_store = {}
    for rec in store_y.values():
        dual_ok_store[rec["record_id"]] = copy.deepcopy(rec)
        dual_ok_store[rec["archive_sha256"]] = copy.deepcopy(rec)
    r_dual_ok = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(auth_y, arm_manifest=manifest, trusted_evidence_store=dual_ok_store)
    assert r_dual_ok["status"] == "PASS" and r_dual_ok["promotion_authorized"] is True

    # Now conflict bank_qualified on the archive_sha256 alias across ALL 4 records -> ALL 4 MUST FAIL!
    for rk, exp_code in (
        ("upstream_gate32_record", "UPSTREAM_GATE34_CONFLICTING_STORE_INDEX_ALIASES"),
        ("upstream_gate0v_record", "UPSTREAM_GATE0V_CONFLICTING_STORE_INDEX_ALIASES"),
        ("upstream_gate5_oq012_record", "UPSTREAM_GATE5_OQ012_CONFLICTING_STORE_INDEX_ALIASES"),
        ("current_assay_evidence_record", "CURRENT_ASSAY_GATE35_CONFLICTING_STORE_INDEX_ALIASES"),
    ):
        conf_store = copy.deepcopy(dual_ok_store)
        conf_store[auth_y[rk]["archive_sha256"]]["bank_qualified"] = False
        r_conf = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(auth_y, arm_manifest=manifest, trusted_evidence_store=conf_store)
        assert r_conf["status"] == "FAIL" and r_conf["promotion_authorized"] is False
        assert exp_code in r_conf["fail_reasons"], f"{rk} alias conflict missing {exp_code}: {r_conf['fail_reasons']}"

    # 4. Review #4: Mandatory current_assay_evidence_record governs ALL current safety/physical/Stage-1/rest cutoffs across Y, D, Z!
    for arm_k in ("Y", "D", "Z"):
        pa, sa = mod.make_mock_authenticated_wetlab_fixture_and_store(manifest, arm_key=arm_k, site="R4_OMENTUM_LEAD")
        # 4a. Archived endotoxin=3.0 vs parent endotoxin=0.12 -> MUST FAIL!
        pa_adv_arch, sa_adv_arch = mod.sync_gate33_fixture_current_assay_and_store({**pa, "endotoxin_eu_per_ml": 3.0}, sa, arm_manifest=manifest)
        pa_spoof = {**pa_adv_arch, "endotoxin_eu_per_ml": 0.12}
        r_spoof = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(pa_spoof, arm_manifest=manifest, trusted_evidence_store=sa_adv_arch)
        assert r_spoof["status"] == "FAIL" and r_spoof["promotion_authorized"] is False
        assert "CURRENT_ASSAY_ARCHIVE_FIELD_MISMATCH:endotoxin_eu_per_ml" in r_spoof["fail_reasons"]
        assert "R4O_01_ENDOTOXIN_GE_0P5_EU_ML_FAIL" in r_spoof["fail_reasons"]

        # 4b. Omitting current_assay_evidence_record -> MUST FAIL!
        pa_no_cur = {k: v for k, v in pa.items() if k != "current_assay_evidence_record"}
        r_no_cur = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(pa_no_cur, arm_manifest=manifest, trusted_evidence_store=sa)
        assert r_no_cur["status"] == "FAIL" and "MISSING_CURRENT_ASSAY_EVIDENCE_RECORD" in r_no_cur["fail_reasons"]

        # 4c. Store containing only upstream Gate 34/0V/5 (missing current_assay_evidence_record) -> MUST FAIL!
        sa_up_only = {k: v for k, v in sa.items() if k != pa["current_assay_evidence_record"]["record_id"]}
        r_up_only = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(pa, arm_manifest=manifest, trusted_evidence_store=sa_up_only)
        assert r_up_only["status"] == "FAIL" and "CURRENT_ASSAY_GATE35_RECORD_NOT_FOUND_IN_TRUSTED_STORE" in r_up_only["fail_reasons"]

    # Archived sterility=False / mycoplasma=False with favorable parent -> MUST FAIL!
    for fk, exp_code in (("sterility_pass", "R4O_01_STERILITY_FAILED"), ("mycoplasma_negative", "R4O_01_MYCOPLASMA_POSITIVE_FAIL")):
        pa_bad, sa_bad = mod.sync_gate33_fixture_current_assay_and_store({**auth_y, fk: False}, store_y, arm_manifest=manifest)
        r_bad = mod.evaluate_gate33_route4_omentum_and_exvivo_rest({**pa_bad, fk: True}, arm_manifest=manifest, trusted_evidence_store=sa_bad)
        assert r_bad["status"] == "FAIL" and exp_code in r_bad["fail_reasons"]
        assert f"CURRENT_ASSAY_ARCHIVE_FIELD_MISMATCH:{fk}" in r_bad["fail_reasons"]

    # 5. Review #6 / Audit R4-03: Actual max-leaf steric packing (BOTH exact boundary cases!) & single-leaf 500k relabeled animal
    p_t2_c, n_t2_c = mod._make_subject_cohorts(auth_y["lot_id"], capsule_um=11.5, retrieval_pct=99.94)
    audit_r403_pay, audit_r403_st = mod.sync_gate33_fixture_current_assay_and_store(
        {
            **auth_y,
            "cluster_min_diam_um": 40.0,
            "cluster_d_rms3_um": 47.2981,
            "cluster_d_p95_um": 60.0,
            "cluster_max_diam_um": 65.0,
            "areal_loading_ieq_cm2": 1475.0,
            "total_implanted_ieq": 500_000.0,
            "total_loaded_area_cm2": 500_000.0 / 1500.0,
            "bed_face_bot_po2_mmhg": 41.0,
            "bed_face_top_po2_mmhg": 42.0,
            "measured_fibrin_capsule_um": 11.5,
            "porcine_subjects": p_t2_c,
            "nhp_subjects": n_t2_c,
            "per_leaf_records": [
                {**auth_y["per_leaf_records"][0], "loaded_ieq": 250_000.0, "measured_area_cm2": 250_000.0 / 1500.0, "bed_face_bot_po2_mmhg": 41.0, "bed_face_top_po2_mmhg": 42.0},
                {**auth_y["per_leaf_records"][1], "loaded_ieq": 250_000.0, "measured_area_cm2": 250_000.0 / 1500.0, "bed_face_bot_po2_mmhg": 41.0, "bed_face_top_po2_mmhg": 42.0},
            ],
        },
        store_y, arm_manifest=manifest,
    )
    r_sol403 = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(audit_r403_pay, arm_manifest=manifest, trusted_evidence_store=audit_r403_st)
    assert r_sol403["status"] == "FAIL" and r_sol403["promotion_authorized"] is False
    assert "STERIC_SAME_PLANE_PITCH_OVERLAP_FAIL" in r_sol403["fail_reasons"]
    assert r_sol403["computed_pitch_um"] <= 65.0

    review6_pay, review6_st = mod.sync_gate33_fixture_current_assay_and_store(
        {
            **auth_y,
            "cluster_min_diam_um": 40.0,
            "cluster_d_rms3_um": 43.9551,
            "cluster_d_p95_um": 60.0,
            "cluster_max_diam_um": 65.0,
            "areal_loading_ieq_cm2": 1180.0,
            "total_implanted_ieq": 500_000.0,
            "total_loaded_area_cm2": 500_000.0 / 1199.9999,
            "per_leaf_records": [
                {**auth_y["per_leaf_records"][0], "loaded_ieq": 250_000.0, "measured_area_cm2": 250_000.0 / 1199.9999},
                {**auth_y["per_leaf_records"][1], "loaded_ieq": 250_000.0, "measured_area_cm2": 250_000.0 / 1199.9999},
            ],
        },
        store_y, arm_manifest=manifest,
    )
    r_review6 = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(review6_pay, arm_manifest=manifest, trusted_evidence_store=review6_st)
    assert r_review6["status"] == "FAIL" and r_review6["promotion_authorized"] is False
    assert "STERIC_SAME_PLANE_PITCH_OVERLAP_FAIL" in r_review6["fail_reasons"]
    assert r_review6["computed_pitch_um"] <= 65.0

    # Single 500,000 IEQ leaf on ~416.67 cm^2 relabeled ANIMAL_PRECLINICAL_SCALE -> MUST FAIL!
    s500_pay, s500_st = mod.sync_gate33_fixture_current_assay_and_store(
        {
            **auth_y,
            "scale_mode": "ANIMAL_PRECLINICAL_SCALE",
            "total_implanted_ieq": 500_000.0,
            "total_loaded_area_cm2": 500_000.0 / 1200.0,
            "per_leaf_records": [{**auth_y["per_leaf_records"][0], "loaded_ieq": 500_000.0, "measured_area_cm2": 500_000.0 / 1200.0}],
        },
        store_y, arm_manifest=manifest,
    )
    r_s500 = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(s500_pay, arm_manifest=manifest, trusted_evidence_store=s500_st)
    assert r_s500["status"] == "FAIL" and r_s500["promotion_authorized"] is False
    assert "TOTAL_IEQ_GT_100K_REQUIRES_AT_LEAST_2_SEPARATED_LEAVES" in r_s500["fail_reasons"]

    # 6. Review #7, #10 / Audit R4-04: Month-3 follow-up >=90d, nonresponder event ban, >=1% sampling, rest zero-div guard
    # 6a. Responders ending follow-up at Days 32/36/40 (Audit R4-04) and Day 41 (Review #7) -> FAIL!
    nhp_32_36_40 = [
        {**auth_y["nhp_subjects"][0], "followup_duration_days": 32.0},
        {**auth_y["nhp_subjects"][1], "followup_duration_days": 36.0},
        {**auth_y["nhp_subjects"][2], "followup_duration_days": 40.0},
        auth_y["nhp_subjects"][3],
    ]
    p_fu32, s_fu32 = mod.sync_gate33_fixture_current_assay_and_store({**auth_y, "nhp_subjects": nhp_32_36_40}, store_y, arm_manifest=manifest)
    r_fu32 = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_fu32, arm_manifest=manifest, trusted_evidence_store=s_fu32)
    assert r_fu32["status"] == "FAIL" and "R4O_05_NHP_RESPONDER_FOLLOWUP_LT_90D_MONTH3_INCONSISTENT_FAIL" in r_fu32["fail_reasons"]

    nhp_day41 = [{**s, "followup_duration_days": 41.0} if s["achieved_insulin_independence"] else s for s in auth_y["nhp_subjects"]]
    p_fu41, s_fu41 = mod.sync_gate33_fixture_current_assay_and_store({**auth_y, "nhp_subjects": nhp_day41}, store_y, arm_manifest=manifest)
    r_fu41 = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_fu41, arm_manifest=manifest, trusted_evidence_store=s_fu41)
    assert r_fu41["status"] == "FAIL" and "R4O_05_NHP_RESPONDER_FOLLOWUP_LT_90D_MONTH3_INCONSISTENT_FAIL" in r_fu41["fail_reasons"]

    # 6b. Nonresponder with Day-32 or Day-120 insulin_indep_day -> FAIL!
    for bad_day in (32.0, 120.0):
        nhp_nr = [*auth_y["nhp_subjects"][:3], {**auth_y["nhp_subjects"][3], "insulin_indep_day": bad_day}]
        p_nr, s_nr = mod.sync_gate33_fixture_current_assay_and_store({**auth_y, "nhp_subjects": nhp_nr}, store_y, arm_manifest=manifest)
        r_nr = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_nr, arm_manifest=manifest, trusted_evidence_store=s_nr)
        assert r_nr["status"] == "FAIL" and "R4O_05_NHP_NONRESPONDER_CONTRADICTORY_INSULIN_INDEP_DAY_FAIL" in r_nr["fail_reasons"]

    # 6c. Responder with insulin_indep_day > followup_duration_days -> FAIL!
    nhp_gt = [{**auth_y["nhp_subjects"][0], "followup_duration_days": 90.0, "insulin_indep_day": 95.0}, *auth_y["nhp_subjects"][1:]]
    p_gt, s_gt = mod.sync_gate33_fixture_current_assay_and_store({**auth_y, "nhp_subjects": nhp_gt}, store_y, arm_manifest=manifest)
    r_gt = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_gt, arm_manifest=manifest, trusted_evidence_store=s_gt)
    assert r_gt["status"] == "FAIL" and "INVALID_NHP_SUBJECT_INSULIN_INDEP_DAY_EXCEEDS_FOLLOWUP" in r_gt["fail_reasons"]

    # 6d. Residual sampling fraction < 1% (1e-320 and 0.005) on porcine & NHP -> FAIL!
    for tiny_f in (1e-320, 0.005):
        p_tiny_p, s_tiny_p = mod.sync_gate33_fixture_current_assay_and_store(
            {**auth_y, "porcine_subjects": [{**s, "residual_viable_cells_measured": 0, "residual_sampling_fraction": tiny_f} for s in auth_y["porcine_subjects"]]},
            store_y, arm_manifest=manifest,
        )
        r_tp = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_tiny_p, arm_manifest=manifest, trusted_evidence_store=s_tiny_p)
        assert r_tp["status"] == "FAIL" and "INVALID_PORCINE_RESIDUAL_SAMPLING_FRACTION_OUT_OF_0P01_TO_1P0" in r_tp["fail_reasons"]

        p_tiny_n, s_tiny_n = mod.sync_gate33_fixture_current_assay_and_store(
            {**auth_y, "nhp_subjects": [{**s, "residual_viable_cells_measured": 0, "residual_sampling_fraction": tiny_f} for s in auth_y["nhp_subjects"]]},
            store_y, arm_manifest=manifest,
        )
        r_tn = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_tiny_n, arm_manifest=manifest, trusted_evidence_store=s_tiny_n)
        assert r_tn["status"] == "FAIL" and "INVALID_NHP_RESIDUAL_SAMPLING_FRACTION_OUT_OF_0P01_TO_1P0" in r_tn["fail_reasons"]

    # 6e. Review #10: Ex-vivo rest ratio underflow (1e-320 / 1e6 -> 0.0) returns structured FAIL, NEVER ZeroDivisionError!
    p_zdiv, s_zdiv = mod.sync_gate33_fixture_current_assay_and_store(
        {**auth_y, "rest_endpoint_rested_value": 1e-320, "rest_endpoint_control_value": 1e6},
        store_y, arm_manifest=manifest,
    )
    r_zdiv = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_zdiv, arm_manifest=manifest, trusted_evidence_store=s_zdiv)
    json.dumps(r_zdiv, allow_nan=False)
    assert r_zdiv["status"] == "FAIL" and r_zdiv["promotion_authorized"] is False
    assert "INVALID_H46E04_DERIVED_RATIO_NONFINITE_OR_UNDERFLOW_ZERO" in r_zdiv["fail_reasons"]


def test_16_round6_sol_r504_subject_visit_dates_and_typed_monitored_complications() -> None:
    """Round-6 final closure for Audit R5-04: matching-archive subject-level measurement dates,
    typed monitored complications, alias defense, archive reconciliation, and HOLD on missing evidence.
    """
    mod = _load_verifier()
    manifest = json.loads(ARM_MANIFEST_PATH.read_text(encoding="utf-8"))
    auth_y, store_y = mod.make_mock_authenticated_wetlab_fixture_and_store(manifest, arm_key="Y", site="R4_OMENTUM_LEAD")

    def _sync_porcine_one(idx: int, patch: dict[str, Any], *, drop_keys: tuple[str, ...] = ()) -> tuple[dict[str, Any], dict[str, Any]]:
        subjs = [dict(s) for s in auth_y["porcine_subjects"]]
        subjs[idx] = {**subjs[idx], **patch}
        for dk in drop_keys:
            subjs[idx].pop(dk, None)
        return mod.sync_gate33_fixture_current_assay_and_store(
            {**auth_y, "porcine_subjects": subjs}, store_y, arm_manifest=manifest,
        )

    def _sync_nhp_one(idx: int, patch: dict[str, Any], *, drop_keys: tuple[str, ...] = ()) -> tuple[dict[str, Any], dict[str, Any]]:
        subjs = [dict(s) for s in auth_y["nhp_subjects"]]
        subjs[idx] = {**subjs[idx], **patch}
        for dk in drop_keys:
            subjs[idx].pop(dk, None)
        return mod.sync_gate33_fixture_current_assay_and_store(
            {**auth_y, "nhp_subjects": subjs}, store_y, arm_manifest=manifest,
        )

    # (e) Positive baseline: 3/4 NHP responders + 1 Day-90 nonresponder (responder-only dates None, capsule_day=90)
    #     and 6 porcine subjects (both Day-90 default and Day-60 lower boundary) PASS cleanly!
    r_base = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(auth_y, arm_manifest=manifest, trusted_evidence_store=store_y)
    assert r_base["status"] == "PASS" and r_base["promotion_authorized"] is True
    assert r_base["derived_porcine_eligible_visit_n"] == 6
    assert r_base["derived_porcine_zero_complications"] is True
    assert r_base["derived_nhp_eligible_visit_n"] == 4
    assert r_base["derived_nhp_zero_complications"] is True
    assert auth_y["nhp_subjects"][3]["achieved_insulin_independence"] is False
    assert auth_y["nhp_subjects"][3]["cpeptide_extinction_assessment_day"] is None
    assert auth_y["nhp_subjects"][3]["portal_gradient_assessment_day"] is None
    assert auth_y["nhp_subjects"][3]["capsule_sampling_day"] == 90.0

    # (a) Audit R5-04 Probe 1: Day-1 porcine follow-up, Day-1 capsule sampling, Day-1 retrieval, >followup, & date aliases (matching archive!) -> FAIL!
    for label, patch, exp_reason in [
        ("porcine_day1_all", {"followup_duration_days": 1.0, "capsule_sampling_day": 1.0, "retrieval_assessment_day": 1.0}, "R4O_04_PORCINE_FOLLOWUP_LT_60D_FAIL"),
        ("porcine_day1_followup_only", {"followup_duration_days": 1.0}, "R4O_04_PORCINE_FOLLOWUP_LT_60D_FAIL"),
        ("porcine_day1_capsule_with_90d_fu", {"capsule_sampling_day": 1.0}, "R4O_04_PORCINE_CAPSULE_SAMPLING_DAY_LT_60D_FAIL"),
        ("porcine_day1_retrieval_with_90d_fu", {"retrieval_assessment_day": 1.0}, "R4O_04_PORCINE_RETRIEVAL_ASSESSMENT_DAY_LT_60D_FAIL"),
        ("porcine_capsule_gt_followup", {"followup_duration_days": 60.0, "capsule_sampling_day": 90.0, "retrieval_assessment_day": 60.0}, "R4O_04_PORCINE_CAPSULE_SAMPLING_DAY_EXCEEDS_FOLLOWUP_FAIL"),
        ("porcine_retrieval_gt_followup", {"followup_duration_days": 60.0, "capsule_sampling_day": 60.0, "retrieval_assessment_day": 75.0}, "R4O_04_PORCINE_RETRIEVAL_ASSESSMENT_DAY_EXCEEDS_FOLLOWUP_FAIL"),
        ("porcine_bool_followup", {"followup_duration_days": True}, "INVALID_PORCINE_FOLLOWUP_DURATION_DAYS"),
        ("porcine_bool_capsule_day", {"capsule_sampling_day": True}, "INVALID_PORCINE_CAPSULE_SAMPLING_DAY"),
        ("porcine_alias_followup_days_1", {"followup_days": 1.0}, "R4O_04_PORCINE_FOLLOWUP_DATE_ALIAS_LT_60D_FAIL:followup_days"),
        ("porcine_alias_capsule_day_1", {"capsule_day": 1.0}, "R4O_04_PORCINE_CAPSULE_DATE_ALIAS_LT_60D_FAIL:capsule_day"),
        ("porcine_alias_capsule_histology_day_1", {"capsule_histology_day": 1.0}, "R4O_04_PORCINE_CAPSULE_DATE_ALIAS_LT_60D_FAIL:capsule_histology_day"),
        ("porcine_alias_capsule_day_contradiction_75", {"capsule_day": 75.0}, "R4O_04_PORCINE_CAPSULE_DATE_ALIAS_CONTRADICTION:capsule_day"),
    ]:
        p_mut, s_mut = _sync_porcine_one(0, patch)
        res = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_mut, arm_manifest=manifest, trusted_evidence_store=s_mut)
        json.dumps(res, allow_nan=False)
        assert res["status"] == "FAIL" and res["promotion_authorized"] is False, f"{label} did not FAIL: {res}"
        assert exp_reason in res["fail_reasons"], f"{label} missing {exp_reason}: {res['fail_reasons']}"

    # (b) Audit R5-04 Probe 2: Explicit porcine bowel obstruction (canonical AND aliases) alongside aggregate True (matching archive!) -> FAIL!
    for label, patch, exp_reason in [
        ("porcine_bowel_obstruction_event_true", {"bowel_obstruction_event": True}, "R4O_04_PORCINE_BOWEL_OBSTRUCTION_EVENT_FAIL"),
        ("porcine_omental_torsion_event_true", {"omental_torsion_event": True}, "R4O_04_PORCINE_OMENTAL_TORSION_EVENT_FAIL"),
        ("porcine_grade3_adhesion_event_true", {"grade3_adhesion_event": True}, "R4O_04_PORCINE_GRADE3_ADHESION_EVENT_FAIL"),
        ("porcine_monitored_complications_list", {"monitored_complications": ["bowel_obstruction"]}, "R4O_04_PORCINE_MONITORED_COMPLICATIONS_NONEMPTY_FAIL"),
        ("porcine_monitored_complications_malformed", {"monitored_complications": [123]}, "INVALID_PORCINE_MONITORED_COMPLICATIONS_LIST"),
        ("porcine_nonbool_bowel_event", {"bowel_obstruction_event": 1}, "INVALID_PORCINE_BOWEL_OBSTRUCTION_EVENT_BOOL"),
        ("porcine_alias_bowel_obstruction_true", {"bowel_obstruction": True}, "R4O_04_PORCINE_COMPLICATION_ALIAS_TRUE_FAIL:bowel_obstruction"),
        ("porcine_alias_omental_torsion_true", {"omental_torsion": True}, "R4O_04_PORCINE_COMPLICATION_ALIAS_TRUE_FAIL:omental_torsion"),
        ("porcine_alias_torsion_true", {"torsion": True}, "R4O_04_PORCINE_COMPLICATION_ALIAS_TRUE_FAIL:torsion"),
        ("porcine_alias_grade3_adhesion_true", {"grade3_adhesion": True}, "R4O_04_PORCINE_COMPLICATION_ALIAS_TRUE_FAIL:grade3_adhesion"),
        ("porcine_alias_grade3_adhesions_true", {"grade3_adhesions": True}, "R4O_04_PORCINE_COMPLICATION_ALIAS_TRUE_FAIL:grade3_adhesions"),
        ("porcine_alias_adverse_events_nonempty", {"adverse_events": ["bowel_obstruction"]}, "R4O_04_PORCINE_COMPLICATION_ALIAS_LIST_NONEMPTY_FAIL:adverse_events"),
        ("porcine_alias_complications_nonempty", {"complications": ["omental_torsion"]}, "R4O_04_PORCINE_COMPLICATION_ALIAS_LIST_NONEMPTY_FAIL:complications"),
    ]:
        p_mut, s_mut = _sync_porcine_one(0, patch)
        assert p_mut["porcine_r4o04_zero_bowel_obstruction_torsion_grade3_adhesions"] is True
        res = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_mut, arm_manifest=manifest, trusted_evidence_store=s_mut)
        json.dumps(res, allow_nan=False)
        assert res["status"] == "FAIL" and res["promotion_authorized"] is False, f"{label} did not FAIL: {res}"
        assert exp_reason in res["fail_reasons"], f"{label} missing {exp_reason}: {res['fail_reasons']}"
        assert "PORCINE_COMPLICATION_CONTRADICTS_AGGREGATE_ATTESTATION" in res["fail_reasons"], f"{label} missing aggregate contradiction: {res['fail_reasons']}"
        assert res["derived_porcine_zero_complications"] is False

    # (c) Audit R5-04 Probe 3: Day-1 NHP capsule sampling alongside 90-day follow-up, responder dates, aliases & complications (matching archive!) -> FAIL!
    for label, subj_idx, patch, exp_reason in [
        ("nhp_responder_day1_capsule_with_90d_fu", 0, {"capsule_sampling_day": 1.0}, "R4O_05_NHP_CAPSULE_SAMPLING_DAY_LT_90D_FAIL"),
        ("nhp_nonresponder_day1_capsule_with_90d_fu", 3, {"capsule_sampling_day": 1.0}, "R4O_05_NHP_CAPSULE_SAMPLING_DAY_LT_90D_FAIL"),
        ("nhp_capsule_gt_followup", 0, {"followup_duration_days": 90.0, "capsule_sampling_day": 95.0}, "R4O_05_NHP_CAPSULE_SAMPLING_DAY_EXCEEDS_FOLLOWUP_FAIL"),
        ("nhp_responder_day1_cpeptide_extinction", 0, {"cpeptide_extinction_assessment_day": 1.0}, "R4O_05_NHP_C_PEPTIDE_EXTINCTION_DAY_LT_90D_FAIL"),
        ("nhp_responder_day1_portal_gradient", 0, {"portal_gradient_assessment_day": 1.0}, "R4O_05_NHP_PORTAL_GRADIENT_DAY_LT_90D_FAIL"),
        ("nhp_responder_cpeptide_gt_followup", 0, {"cpeptide_extinction_assessment_day": 100.0}, "R4O_05_NHP_C_PEPTIDE_EXTINCTION_DAY_EXCEEDS_FOLLOWUP_FAIL"),
        ("nhp_responder_portal_gt_followup", 0, {"portal_gradient_assessment_day": 100.0}, "R4O_05_NHP_PORTAL_GRADIENT_DAY_EXCEEDS_FOLLOWUP_FAIL"),
        ("nhp_nonresponder_day1_cpeptide_when_set", 3, {"cpeptide_extinction_assessment_day": 1.0}, "R4O_05_NHP_C_PEPTIDE_EXTINCTION_DAY_LT_90D_FAIL"),
        ("nhp_alias_capsule_histology_day_1", 0, {"capsule_histology_day": 1.0}, "R4O_05_NHP_CAPSULE_DATE_ALIAS_LT_90D_FAIL:capsule_histology_day"),
        ("nhp_alias_capsule_day_1", 0, {"capsule_day": 1.0}, "R4O_05_NHP_CAPSULE_DATE_ALIAS_LT_90D_FAIL:capsule_day"),
        ("nhp_alias_followup_days_1", 0, {"followup_days": 1.0}, "R4O_05_NHP_FOLLOWUP_DATE_ALIAS_LT_90D_FAIL:followup_days"),
        ("nhp_bowel_obstruction_event_true", 0, {"bowel_obstruction_event": True}, "R4O_05_NHP_BOWEL_OBSTRUCTION_EVENT_FAIL"),
        ("nhp_omental_torsion_event_true", 0, {"omental_torsion_event": True}, "R4O_05_NHP_OMENTAL_TORSION_EVENT_FAIL"),
        ("nhp_grade3_adhesion_event_true", 0, {"grade3_adhesion_event": True}, "R4O_05_NHP_GRADE3_ADHESION_EVENT_FAIL"),
        ("nhp_monitored_complications_nonempty", 0, {"monitored_complications": ["grade3_adhesion"]}, "R4O_05_NHP_MONITORED_COMPLICATIONS_NONEMPTY_FAIL"),
        ("nhp_alias_bowel_obstruction_true", 3, {"bowel_obstruction": True}, "R4O_05_NHP_COMPLICATION_ALIAS_TRUE_FAIL:bowel_obstruction"),
        ("nhp_alias_adverse_events_nonempty", 3, {"adverse_events": ["omental_torsion"]}, "R4O_05_NHP_COMPLICATION_ALIAS_LIST_NONEMPTY_FAIL:adverse_events"),
    ]:
        p_mut, s_mut = _sync_nhp_one(subj_idx, patch)
        res = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_mut, arm_manifest=manifest, trusted_evidence_store=s_mut)
        json.dumps(res, allow_nan=False)
        assert res["status"] == "FAIL" and res["promotion_authorized"] is False, f"{label} did not FAIL: {res}"
        assert exp_reason in res["fail_reasons"], f"{label} missing {exp_reason}: {res['fail_reasons']}"

    # (d) Missing subject-level measurement dates or complication fields (both None AND omitted key, matching archive!) -> HOLD + promotion_authorized=False!
    for fkey in (
        "followup_duration_days",
        "capsule_sampling_day",
        "retrieval_assessment_day",
        "bowel_obstruction_event",
        "omental_torsion_event",
        "grade3_adhesion_event",
        "monitored_complications",
    ):
        for mode_label, p_pair in (
            ("none", _sync_porcine_one(0, {fkey: None})),
            ("omitted", _sync_porcine_one(0, {}, drop_keys=(fkey,))),
        ):
            p_mut, s_mut = p_pair
            res = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_mut, arm_manifest=manifest, trusted_evidence_store=s_mut)
            assert res["status"] == "HOLD" and res["promotion_authorized"] is False, f"porcine.{fkey} ({mode_label}) did not HOLD: {res}"
            assert f"MISSING_PORCINE_SUBJECT_FIELD:{fkey}" in res["hold_reasons"], f"porcine.{fkey} missing hold reason: {res['hold_reasons']}"

    for fkey, exp_hold in (
        ("followup_duration_days", "MISSING_NHP_SUBJECT_FIELD:followup_duration_days"),
        ("capsule_sampling_day", "MISSING_NHP_SUBJECT_FIELD:capsule_sampling_day"),
        ("cpeptide_extinction_assessment_day", "MISSING_NHP_RESPONDER_C_PEPTIDE_EXTINCTION_ASSESSMENT_DAY"),
        ("portal_gradient_assessment_day", "MISSING_NHP_RESPONDER_PORTAL_GRADIENT_ASSESSMENT_DAY"),
        ("bowel_obstruction_event", "MISSING_NHP_SUBJECT_FIELD:bowel_obstruction_event"),
        ("omental_torsion_event", "MISSING_NHP_SUBJECT_FIELD:omental_torsion_event"),
        ("grade3_adhesion_event", "MISSING_NHP_SUBJECT_FIELD:grade3_adhesion_event"),
        ("monitored_complications", "MISSING_NHP_SUBJECT_FIELD:monitored_complications"),
    ):
        for mode_label, p_pair in (
            ("none", _sync_nhp_one(0, {fkey: None})),
            ("omitted", _sync_nhp_one(0, {}, drop_keys=(fkey,))),
        ):
            p_mut, s_mut = p_pair
            res = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_mut, arm_manifest=manifest, trusted_evidence_store=s_mut)
            assert res["status"] == "HOLD" and res["promotion_authorized"] is False, f"nhp.{fkey} ({mode_label}) did not HOLD: {res}"
            assert exp_hold in res["hold_reasons"], f"nhp.{fkey} missing hold reason {exp_hold}: {res['hold_reasons']}"

    # Missing field combined with an adverse event MUST still FAIL (FAIL takes precedence over HOLD)!
    p_mix, s_mix = _sync_porcine_one(0, {"retrieval_assessment_day": None, "bowel_obstruction_event": True})
    r_mix = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_mix, arm_manifest=manifest, trusted_evidence_store=s_mix)
    assert r_mix["status"] == "FAIL" and r_mix["promotion_authorized"] is False
    assert "R4O_04_PORCINE_BOWEL_OBSTRUCTION_EVENT_FAIL" in r_mix["fail_reasons"]
    assert "PORCINE_COMPLICATION_CONTRADICTS_AGGREGATE_ATTESTATION" in r_mix["fail_reasons"]

    # Archive-vs-caller tampering: archived porcine bowel obstruction or Day-1 NHP capsule with spoofed clean caller MUST FAIL!
    p_arch_pig, s_arch_pig = _sync_porcine_one(0, {"bowel_obstruction_event": True})
    r_spoof_pig = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
        {**p_arch_pig, "porcine_subjects": auth_y["porcine_subjects"]},
        arm_manifest=manifest, trusted_evidence_store=s_arch_pig,
    )
    assert r_spoof_pig["status"] == "FAIL" and r_spoof_pig["promotion_authorized"] is False
    assert "CURRENT_ASSAY_ARCHIVE_FIELD_MISMATCH:porcine_subjects" in r_spoof_pig["fail_reasons"]
    assert "R4O_04_PORCINE_BOWEL_OBSTRUCTION_EVENT_FAIL" in r_spoof_pig["fail_reasons"]
    assert "PORCINE_COMPLICATION_CONTRADICTS_AGGREGATE_ATTESTATION" in r_spoof_pig["fail_reasons"]

    p_arch_nhp, s_arch_nhp = _sync_nhp_one(0, {"capsule_sampling_day": 1.0})
    r_spoof_nhp = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
        {**p_arch_nhp, "nhp_subjects": auth_y["nhp_subjects"]},
        arm_manifest=manifest, trusted_evidence_store=s_arch_nhp,
    )
    assert r_spoof_nhp["status"] == "FAIL" and r_spoof_nhp["promotion_authorized"] is False
    assert "CURRENT_ASSAY_ARCHIVE_FIELD_MISMATCH:nhp_subjects" in r_spoof_nhp["fail_reasons"]
    assert "R4O_05_NHP_CAPSULE_SAMPLING_DAY_LT_90D_FAIL" in r_spoof_nhp["fail_reasons"]


def test_17_round7_sol_r605_nhp_omentectomy_chronology_and_binding() -> None:
    """Round-7 final closure for Audit R6-05: subject-level NHP omentectomy procedure binding,
    strict chronology (90 <= portal <= omentectomy <= extinction <= followup), procedure-date aliases,
    HOLD on missing supporting event/date/binding, canonical subject_id deduplication, and archive parity.
    """
    mod = _load_verifier()
    manifest = json.loads(ARM_MANIFEST_PATH.read_text(encoding="utf-8"))
    auth_y, store_y = mod.make_mock_authenticated_wetlab_fixture_and_store(manifest, arm_key="Y", site="R4_OMENTUM_LEAD")

    def _sync_nhp_one(idx: int, patch: dict[str, Any], *, drop_keys: tuple[str, ...] = ()) -> tuple[dict[str, Any], dict[str, Any]]:
        subjs = [dict(s) for s in auth_y["nhp_subjects"]]
        subjs[idx] = {**subjs[idx], **patch}
        for dk in drop_keys:
            subjs[idx].pop(dk, None)
        return mod.sync_gate33_fixture_current_assay_and_store(
            {**auth_y, "nhp_subjects": subjs}, store_y, arm_manifest=manifest,
        )

    def _sync_porcine_one(idx: int, patch: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
        subjs = [dict(s) for s in auth_y["porcine_subjects"]]
        subjs[idx] = {**subjs[idx], **patch}
        return mod.sync_gate33_fixture_current_assay_and_store(
            {**auth_y, "porcine_subjects": subjs}, store_y, arm_manifest=manifest,
        )

    # (a) Audit's exact attack (matching archive!): omentectomy_day=120, cpeptide_extinction_assessment_day=90, followup=120 -> FAIL!
    p_sol, s_sol = _sync_nhp_one(0, {
        "omentectomy_day": 120.0,
        "cpeptide_extinction_assessment_day": 90.0,
        "followup_duration_days": 120.0,
    })
    r_sol = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_sol, arm_manifest=manifest, trusted_evidence_store=s_sol)
    json.dumps(r_sol, allow_nan=False)
    assert r_sol["status"] == "FAIL" and r_sol["promotion_authorized"] is False
    assert "NHP_CPEP_EXTINCTION_PRECEDES_OMENTECTOMY_PROCEDURE" in r_sol["fail_reasons"]

    # Nonresponder with reversed omentectomy/extinction chronology MUST ALSO FAIL!
    p_nr_rev, s_nr_rev = _sync_nhp_one(3, {
        "followup_duration_days": 120.0,
        "omentectomy_performed": True,
        "omentectomy_procedure_id": "OMENT-NHP-04",
        "omentectomy_day": 120.0,
        "cpeptide_extinction_subject_id": "NHP-04",
        "cpeptide_extinction_procedure_id": "OMENT-NHP-04",
        "cpeptide_extinction_assessment_day": 90.0,
    })
    r_nr_rev = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_nr_rev, arm_manifest=manifest, trusted_evidence_store=s_nr_rev)
    assert r_nr_rev["status"] == "FAIL" and r_nr_rev["promotion_authorized"] is False
    assert "NHP_CPEP_EXTINCTION_PRECEDES_OMENTECTOMY_PROCEDURE" in r_nr_rev["fail_reasons"]

    # (b) Procedure-date alias attacks (procedure_day, explant_day, omentectomy_procedure_day, explant_omentectomy_day, graft_explant_day) -> FAIL!
    for akey in (
        "procedure_day",
        "explant_day",
        "omentectomy_procedure_day",
        "explant_omentectomy_day",
        "graft_explant_day",
    ):
        p_al, s_al = _sync_nhp_one(0, {
            akey: 120.0,
            "cpeptide_extinction_assessment_day": 90.0,
            "followup_duration_days": 120.0,
        })
        r_al = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_al, arm_manifest=manifest, trusted_evidence_store=s_al)
        assert r_al["status"] == "FAIL" and r_al["promotion_authorized"] is False, f"{akey} did not FAIL: {r_al}"
        assert "NHP_CPEP_EXTINCTION_PRECEDES_OMENTECTOMY_PROCEDURE" in r_al["fail_reasons"]
        assert f"R4O_05_NHP_OMENTECTOMY_DATE_ALIAS_CONTRADICTION:{akey}" in r_al["fail_reasons"]

        # Even if canonical omentectomy_day is None/omitted, reversed procedure alias vs day-90 extinction STILL FAILS!
        p_al2, s_al2 = _sync_nhp_one(0, {
            akey: 120.0,
            "cpeptide_extinction_assessment_day": 90.0,
            "followup_duration_days": 120.0,
        }, drop_keys=("omentectomy_day",))
        r_al2 = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_al2, arm_manifest=manifest, trusted_evidence_store=s_al2)
        assert r_al2["status"] == "FAIL" and r_al2["promotion_authorized"] is False
        assert "NHP_CPEP_EXTINCTION_PRECEDES_OMENTECTOMY_PROCEDURE" in r_al2["fail_reasons"]

    # (c) Cross-subject or cross-procedure mismatch, duplicate procedure ID, omentectomy_performed=False, malformed IDs -> FAIL!
    for label, patch, exp_reason in [
        ("cross_subject_mismatch", {"cpeptide_extinction_subject_id": "NHP-02"}, "NHP_EXTINCTION_SUBJECT_ID_MISMATCH"),
        ("cross_procedure_mismatch", {"cpeptide_extinction_procedure_id": "OMENT-NHP-02"}, "NHP_EXTINCTION_PROCEDURE_ID_MISMATCH"),
        ("duplicate_omentectomy_procedure_id", {"omentectomy_procedure_id": "OMENT-NHP-02", "cpeptide_extinction_procedure_id": "OMENT-NHP-02"}, "DUPLICATE_NHP_OMENTECTOMY_PROCEDURE_ID"),
        ("responder_omentectomy_performed_false", {"omentectomy_performed": False}, "R4O_05_NHP_RESPONDER_OMENTECTOMY_NOT_PERFORMED_FAIL"),
        ("nonbool_omentectomy_performed", {"omentectomy_performed": 1}, "INVALID_NHP_OMENTECTOMY_PERFORMED_BOOL"),
        ("whitespace_omentectomy_procedure_id", {"omentectomy_procedure_id": " OMENT-NHP-01 ", "cpeptide_extinction_procedure_id": " OMENT-NHP-01 "}, "INVALID_NHP_OMENTECTOMY_PROCEDURE_ID"),
        ("omentectomy_day_lt_90", {"omentectomy_day": 45.0}, "R4O_05_NHP_OMENTECTOMY_DAY_LT_90D_FAIL"),
        ("omentectomy_day_gt_followup", {"omentectomy_day": 120.0, "followup_duration_days": 95.0}, "R4O_05_NHP_OMENTECTOMY_DAY_EXCEEDS_FOLLOWUP_FAIL"),
        ("bool_omentectomy_day", {"omentectomy_day": True}, "INVALID_NHP_OMENTECTOMY_DAY"),
    ]:
        p_mut, s_mut = _sync_nhp_one(0, patch)
        r_mut = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_mut, arm_manifest=manifest, trusted_evidence_store=s_mut)
        json.dumps(r_mut, allow_nan=False)
        assert r_mut["status"] == "FAIL" and r_mut["promotion_authorized"] is False, f"{label} did not FAIL: {r_mut}"
        assert exp_reason in r_mut["fail_reasons"], f"{label} missing {exp_reason}: {r_mut['fail_reasons']}"

    # (d) Portal gradient measured AFTER omentectomy (portal=125 > omentectomy=120) -> FAIL!
    p_port, s_port = _sync_nhp_one(0, {
        "omentectomy_day": 120.0,
        "portal_gradient_assessment_day": 125.0,
        "cpeptide_extinction_assessment_day": 125.0,
        "followup_duration_days": 125.0,
    })
    r_port = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_port, arm_manifest=manifest, trusted_evidence_store=s_port)
    assert r_port["status"] == "FAIL" and r_port["promotion_authorized"] is False
    assert "NHP_PORTAL_GRADIENT_POST_OMENTECTOMY_INVALID" in r_port["fail_reasons"]

    # (e) Missing omentectomy_day, omentectomy_procedure_id, omentectomy_performed,
    #     cpeptide_extinction_subject_id, or cpeptide_extinction_procedure_id (both None and omitted, matching archive!) -> HOLD!
    for fkey, exp_hold in (
        ("omentectomy_day", "MISSING_NHP_RESPONDER_OMENTECTOMY_DAY"),
        ("omentectomy_procedure_id", "MISSING_NHP_RESPONDER_OMENTECTOMY_PROCEDURE_ID"),
        ("omentectomy_performed", "MISSING_NHP_RESPONDER_OMENTECTOMY_PERFORMED"),
        ("cpeptide_extinction_subject_id", "MISSING_NHP_RESPONDER_C_PEPTIDE_EXTINCTION_SUBJECT_ID"),
        ("cpeptide_extinction_procedure_id", "MISSING_NHP_RESPONDER_C_PEPTIDE_EXTINCTION_PROCEDURE_ID"),
    ):
        for mode_label, p_pair in (
            ("none", _sync_nhp_one(0, {fkey: None})),
            ("omitted", _sync_nhp_one(0, {}, drop_keys=(fkey,))),
        ):
            p_h, s_h = p_pair
            r_h = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_h, arm_manifest=manifest, trusted_evidence_store=s_h)
            assert r_h["status"] == "HOLD" and r_h["promotion_authorized"] is False, f"nhp.{fkey} ({mode_label}) did not HOLD: {r_h}"
            assert exp_hold in r_h["hold_reasons"], f"nhp.{fkey} missing {exp_hold}: {r_h['hold_reasons']}"

    # Nonresponder claiming dated extinction endpoint with missing supporting omentectomy_day -> HOLD!
    p_nr_h, s_nr_h = _sync_nhp_one(3, {"followup_duration_days": 95.0, "cpeptide_extinction_assessment_day": 95.0})
    r_nr_h = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_nr_h, arm_manifest=manifest, trusted_evidence_store=s_nr_h)
    assert r_nr_h["status"] == "HOLD" and r_nr_h["promotion_authorized"] is False
    assert "MISSING_NHP_OMENTECTOMY_DAY" in r_nr_h["hold_reasons"]

    # (f) Whitespace & casefold duplicate subject_id on both NHP and porcine -> FAIL!
    for label, p_pair, exp_reasons in [
        ("nhp_trailing_ws_dup", _sync_nhp_one(1, {"subject_id": "NHP-01 ", "cpeptide_extinction_subject_id": "NHP-01 "}), ("INVALID_NHP_SUBJECT_ID", "DUPLICATE_NHP_SUBJECT_ID")),
        ("nhp_leading_ws_dup_row0", _sync_nhp_one(0, {"subject_id": " NHP-02 ", "cpeptide_extinction_subject_id": " NHP-02 "}), ("INVALID_NHP_SUBJECT_ID", "DUPLICATE_NHP_SUBJECT_ID")),
        ("nhp_casefold_dup", _sync_nhp_one(1, {"subject_id": "nhp-01", "cpeptide_extinction_subject_id": "nhp-01"}), ("DUPLICATE_NHP_SUBJECT_ID",)),
        ("porcine_trailing_ws_dup", _sync_porcine_one(1, {"subject_id": "PIG-01 "}), ("INVALID_PORCINE_SUBJECT_ID", "DUPLICATE_PORCINE_SUBJECT_ID")),
        ("porcine_casefold_dup", _sync_porcine_one(1, {"subject_id": "pig-01"}), ("DUPLICATE_PORCINE_SUBJECT_ID",)),
    ]:
        p_dup, s_dup = p_pair
        r_dup = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_dup, arm_manifest=manifest, trusted_evidence_store=s_dup)
        assert r_dup["status"] == "FAIL" and r_dup["promotion_authorized"] is False, f"{label} did not FAIL: {r_dup}"
        for er in exp_reasons:
            assert er in r_dup["fail_reasons"], f"{label} missing {er}: {r_dup['fail_reasons']}"

    # Archive-vs-caller tampering on reversed chronology: archived day-120 omentectomy / day-90 extinction vs spoofed clean caller -> FAIL!
    r_spoof_rev = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
        {**p_sol, "nhp_subjects": auth_y["nhp_subjects"]},
        arm_manifest=manifest, trusted_evidence_store=s_sol,
    )
    assert r_spoof_rev["status"] == "FAIL" and r_spoof_rev["promotion_authorized"] is False
    assert "CURRENT_ASSAY_ARCHIVE_FIELD_MISMATCH:nhp_subjects" in r_spoof_rev["fail_reasons"]
    assert "NHP_CPEP_EXTINCTION_PRECEDES_OMENTECTOMY_PROCEDURE" in r_spoof_rev["fail_reasons"]

    # (g) Clean chronological responder (omentectomy=120, portal=118, extinction=121, followup=125) + documented Day-90 nonresponder -> PASS!
    p_ok, s_ok = _sync_nhp_one(0, {
        "omentectomy_day": 120.0,
        "portal_gradient_assessment_day": 118.0,
        "cpeptide_extinction_assessment_day": 121.0,
        "followup_duration_days": 125.0,
    })
    r_ok = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_ok, arm_manifest=manifest, trusted_evidence_store=s_ok)
    json.dumps(r_ok, allow_nan=False)
    assert r_ok["status"] == "PASS" and r_ok["promotion_authorized"] is True
    assert r_ok["derived_nhp_eligible_visit_n"] == 4
    assert r_ok["derived_nhp_eligible_diabetic_n"] == 4
    assert r_ok["derived_nhp_qualified_ii_count"] == 3
    assert p_ok["nhp_subjects"][3]["achieved_insulin_independence"] is False
    assert p_ok["nhp_subjects"][3]["omentectomy_day"] is None
    assert p_ok["nhp_subjects"][3]["cpeptide_extinction_assessment_day"] is None


def test_18_round8_sol_r708_r713_nonresponder_partial_tuples_alias_conflicts_and_14d_window() -> None:
    """Round-8 final closure for Audit R7-08 (nonresponder partial procedure/extinction evidence,
    intra-group alias conflicts across all date/ID/outcome/complication groups, strict ASCII canonical IDs)
    and Audit R7-13 (governed 14.0-day prompt post-omentectomy assessment window).
    """
    mod = _load_verifier()
    manifest = json.loads(ARM_MANIFEST_PATH.read_text(encoding="utf-8"))
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    doc = PROTOCOL_DOC_PATH.read_text(encoding="utf-8")
    auth_y, store_y = mod.make_mock_authenticated_wetlab_fixture_and_store(manifest, arm_key="Y", site="R4_OMENTUM_LEAD")

    assert mod.MAX_POST_OMENTECTOMY_CPEP_EXTINCTION_WINDOW_DAYS == 14.0
    assert sc["executable_stage0_and_stage1_gates"]["stage1_subject_roster_schema"]["nhp_subjects_r4o05"]["max_post_omentectomy_cpeptide_extinction_window_days"] == 14.0
    r4o05_gate = [g for g in sc["executable_stage0_and_stage1_gates"]["lead_r4_omentum_gates"] if g["gate_id"] == "R4O-05"][0]
    assert r4o05_gate["max_post_omentectomy_cpeptide_extinction_window_days"] == 14.0
    assert "prompt c-peptide extinction" not in r4o05_gate["pass_criteria"].lower()
    assert "14.0" in r4o05_gate["pass_criteria"] and "NHP_CPEP_EXTINCTION_EXCEEDS_14D_PROMPT_WINDOW" in doc

    def _sync_nhp_one(idx: int, patch: dict[str, Any], *, drop_keys: tuple[str, ...] = ()) -> tuple[dict[str, Any], dict[str, Any]]:
        subjs = [dict(s) for s in auth_y["nhp_subjects"]]
        subjs[idx] = {**subjs[idx], **patch}
        for dk in drop_keys:
            subjs[idx].pop(dk, None)
        return mod.sync_gate33_fixture_current_assay_and_store(
            {**auth_y, "nhp_subjects": subjs}, store_y, arm_manifest=manifest,
        )

    def _sync_porcine_one(idx: int, patch: dict[str, Any], *, drop_keys: tuple[str, ...] = ()) -> tuple[dict[str, Any], dict[str, Any]]:
        subjs = [dict(s) for s in auth_y["porcine_subjects"]]
        subjs[idx] = {**subjs[idx], **patch}
        for dk in drop_keys:
            subjs[idx].pop(dk, None)
        return mod.sync_gate33_fixture_current_assay_and_store(
            {**auth_y, "porcine_subjects": subjs}, store_y, arm_manifest=manifest,
        )

    # (a) Audit R7-08: ALL 4 nonresponder partial-field cases (synchronized archive+caller) MUST withhold promotion
    #     and MUST NOT report 4 eligible visits!
    for label, patch, exp_status, exp_reason in [
        ("nr_only_omentectomy_day", {"omentectomy_day": 90.0}, "HOLD", "NHP_INCOMPLETE_PROCEDURE_OR_EXTINCTION_TUPLE"),
        ("nr_only_procedure_day_alias", {"procedure_day": 90.0}, "HOLD", "NHP_INCOMPLETE_PROCEDURE_OR_EXTINCTION_TUPLE"),
        ("nr_only_explant_day_alias", {"explant_day": 90.0}, "HOLD", "NHP_INCOMPLETE_PROCEDURE_OR_EXTINCTION_TUPLE"),
        ("nr_only_omentectomy_procedure_id", {"omentectomy_procedure_id": "OMENT-NHP-04"}, "HOLD", "NHP_INCOMPLETE_PROCEDURE_OR_EXTINCTION_TUPLE"),
        ("nr_only_procedure_id_alias", {"procedure_id": "OMENT-NHP-04"}, "HOLD", "NHP_INCOMPLETE_PROCEDURE_OR_EXTINCTION_TUPLE"),
        ("nr_only_extinction_procedure_id", {"cpeptide_extinction_procedure_id": "OMENT-NHP-04"}, "HOLD", "NHP_INCOMPLETE_PROCEDURE_OR_EXTINCTION_TUPLE"),
        ("nr_only_positive_post_oment_extinguished", {"post_omentectomy_cpeptide_extinguished": True}, "HOLD", "NHP_INCOMPLETE_PROCEDURE_OR_EXTINCTION_TUPLE"),
        ("nr_only_positive_cpeptide_extinguished", {"cpeptide_extinguished": True}, "HOLD", "NHP_INCOMPLETE_PROCEDURE_OR_EXTINCTION_TUPLE"),
        ("nr_only_positive_extinction_verified", {"cpeptide_extinction_verified": True}, "HOLD", "NHP_INCOMPLETE_PROCEDURE_OR_EXTINCTION_TUPLE"),
        ("nr_only_extinction_subject_id", {"cpeptide_extinction_subject_id": "NHP-04"}, "HOLD", "NHP_INCOMPLETE_PROCEDURE_OR_EXTINCTION_TUPLE"),
        ("nr_only_extinction_subject_id_alias", {"extinction_subject_id": "NHP-04"}, "HOLD", "NHP_INCOMPLETE_PROCEDURE_OR_EXTINCTION_TUPLE"),
        ("nr_only_omentectomy_performed_true", {"omentectomy_performed": True}, "HOLD", "NHP_INCOMPLETE_PROCEDURE_OR_EXTINCTION_TUPLE"),
        ("nr_performed_false_with_procedure_day_alias", {"omentectomy_performed": False, "procedure_day": 90.0}, "FAIL", "R4O_05_NHP_OMENTECTOMY_PERFORMED_FALSE_CONTRADICTS_PROCEDURE_DATA_FAIL"),
        ("nr_performed_false_with_positive_extinction", {"omentectomy_performed": False, "post_omentectomy_cpeptide_extinguished": True}, "FAIL", "R4O_05_NHP_OMENTECTOMY_PERFORMED_FALSE_CONTRADICTS_PROCEDURE_DATA_FAIL"),
    ]:
        p_mut, s_mut = _sync_nhp_one(3, patch)
        res = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_mut, arm_manifest=manifest, trusted_evidence_store=s_mut)
        json.dumps(res, allow_nan=False)
        assert res["status"] == exp_status and res["promotion_authorized"] is False, f"{label} unexpected status: {res}"
        assert res["derived_nhp_eligible_visit_n"] == 3, f"{label} counted partial nonresponder as visit-eligible: {res}"
        assert exp_reason in res["reasons"], f"{label} missing {exp_reason}: {res['reasons']}"

    # Caller-only unsynced tampering for all 4 nonresponder partial-field cases MUST FAIL CLOSED!
    for label, patch in [
        ("caller_only_nr_proc_date", {"omentectomy_day": 90.0}),
        ("caller_only_nr_proc_id", {"omentectomy_procedure_id": "OMENT-NHP-04"}),
        ("caller_only_nr_pos_result", {"post_omentectomy_cpeptide_extinguished": True}),
        ("caller_only_nr_ext_sid", {"cpeptide_extinction_subject_id": "NHP-04"}),
    ]:
        caller_subjs = [dict(s) for s in auth_y["nhp_subjects"]]
        caller_subjs[3] = {**caller_subjs[3], **patch}
        r_call = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
            {**auth_y, "nhp_subjects": caller_subjs}, arm_manifest=manifest, trusted_evidence_store=store_y,
        )
        assert r_call["status"] == "FAIL" and r_call["promotion_authorized"] is False, f"{label} did not FAIL: {r_call}"
        assert "CURRENT_ASSAY_ARCHIVE_FIELD_MISMATCH:nhp_subjects" in r_call["fail_reasons"]

    # Clean nonresponder controls:
    # (1) omentectomy_performed=False + post_omentectomy_cpeptide_extinguished=False with all dates/IDs None -> PASS!
    p_nr_clean, s_nr_clean = _sync_nhp_one(3, {"omentectomy_performed": False, "post_omentectomy_cpeptide_extinguished": False})
    r_nr_clean = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_nr_clean, arm_manifest=manifest, trusted_evidence_store=s_nr_clean)
    assert r_nr_clean["status"] == "PASS" and r_nr_clean["promotion_authorized"] is True
    assert r_nr_clean["derived_nhp_eligible_visit_n"] == 4

    # (2) Complete internally consistent nonresponder procedure/extinction tuple (with negative outcome) -> PASS!
    p_nr_full, s_nr_full = _sync_nhp_one(3, {
        "followup_duration_days": 91.0,
        "omentectomy_performed": True,
        "omentectomy_procedure_id": "OMENT-NHP-04",
        "omentectomy_day": 90.0,
        "cpeptide_extinction_subject_id": "NHP-04",
        "cpeptide_extinction_procedure_id": "OMENT-NHP-04",
        "cpeptide_extinction_assessment_day": 91.0,
        "post_omentectomy_cpeptide_extinguished": False,
    })
    r_nr_full = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_nr_full, arm_manifest=manifest, trusted_evidence_store=s_nr_full)
    assert r_nr_full["status"] == "PASS" and r_nr_full["promotion_authorized"] is True
    assert r_nr_full["derived_nhp_eligible_visit_n"] == 4

    # (b) Audit R7-08: Conflicting values inside ANY alias group (even when canonical key is absent!) -> FAIL!
    for label, p_pair, exp_reason in [
        ("nhp_nr_conflicting_proc_date_aliases_100_120", _sync_nhp_one(3, {"followup_duration_days": 120.0, "procedure_day": 100.0, "explant_day": 120.0}), "NHP_CONFLICTING_DATE_ALIAS_GROUP"),
        ("nhp_resp_conflicting_proc_date_aliases", _sync_nhp_one(0, {"followup_duration_days": 105.0, "procedure_day": 90.0, "explant_day": 100.0}), "NHP_CONFLICTING_DATE_ALIAS_GROUP"),
        ("nhp_resp_conflicting_cpep_date_aliases", _sync_nhp_one(0, {"followup_duration_days": 100.0, "cpeptide_extinction_day": 91.0, "extinction_assessment_day": 95.0}), "NHP_CONFLICTING_DATE_ALIAS_GROUP"),
        ("nhp_resp_conflicting_portal_date_aliases", _sync_nhp_one(0, {"followup_duration_days": 95.0, "omentectomy_day": 92.0, "cpeptide_extinction_assessment_day": 93.0, "portal_gradient_day": 90.0, "portal_insulin_gradient_day": 91.0}), "NHP_CONFLICTING_DATE_ALIAS_GROUP"),
        ("nhp_resp_conflicting_outcome_aliases", _sync_nhp_one(0, {"post_omentectomy_cpeptide_extinguished": True, "cpeptide_extinguished": False}), "NHP_CONFLICTING_EXTINCTION_OUTCOME_ALIAS_GROUP"),
        ("nhp_resp_conflicting_performed_aliases", _sync_nhp_one(0, {"omentectomy_performed": True, "explant_performed": False}), "NHP_CONFLICTING_OMENTECTOMY_PERFORMED_ALIAS_GROUP"),
        ("nhp_nr_conflicting_proc_id_aliases_no_canon", _sync_nhp_one(3, {"procedure_id": "OMENT-NHP-04", "explant_procedure_id": "OMENT-NHP-99"}), "NHP_CONFLICTING_PROCEDURE_ID_ALIAS_GROUP"),
        ("nhp_nr_conflicting_ext_sid_aliases_no_canon", _sync_nhp_one(3, {"extinction_subject_id": "NHP-04", "cpeptide_subject_id": "NHP-02"}), "NHP_CONFLICTING_EXTINCTION_SUBJECT_ID_ALIAS_GROUP"),
        ("porcine_conflicting_capsule_date_90_vs_95", _sync_porcine_one(0, {"followup_duration_days": 95.0, "capsule_sampling_day": 90.0, "capsule_histology_day": 95.0}), "PORCINE_CONFLICTING_DATE_ALIAS_GROUP"),
        ("porcine_conflicting_capsule_aliases_no_canon", _sync_porcine_one(0, {"capsule_sampling_day": None, "capsule_day": 70.0, "capsule_histology_day": 80.0}), "PORCINE_CONFLICTING_DATE_ALIAS_GROUP"),
        ("porcine_conflicting_retrieval_aliases_no_canon", _sync_porcine_one(0, {"retrieval_assessment_day": None, "retrieval_day": 65.0, "explant_day": 75.0}), "PORCINE_CONFLICTING_DATE_ALIAS_GROUP"),
        ("porcine_conflicting_complication_alias_group", _sync_porcine_one(0, {"bowel_obstruction_event": False, "intestinal_obstruction": True}), "PORCINE_CONFLICTING_COMPLICATION_ALIAS_GROUP"),
    ]:
        p_mut, s_mut = p_pair
        res = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_mut, arm_manifest=manifest, trusted_evidence_store=s_mut)
        json.dumps(res, allow_nan=False)
        assert res["status"] == "FAIL" and res["promotion_authorized"] is False, f"{label} did not FAIL: {res}"
        assert exp_reason in res["fail_reasons"], f"{label} missing {exp_reason}: {res['fail_reasons']}"

    # (c) Audit R7-08: Strict ASCII canonical ID grammar on subject_id and omentectomy_procedure_id -> FAIL!
    for label, p_pair, exp_reason in [
        ("nhp_zwsp_subject_id", _sync_nhp_one(0, {"subject_id": "NHP-01\u200b", "cpeptide_extinction_subject_id": "NHP-01\u200b"}), "INVALID_NHP_SUBJECT_ID"),
        ("nhp_fullwidth_subject_id", _sync_nhp_one(0, {"subject_id": "\uff2e\uff28\uff30-01", "cpeptide_extinction_subject_id": "\uff2e\uff28\uff30-01"}), "INVALID_NHP_SUBJECT_ID"),
        ("nhp_combining_mark_subject_id", _sync_nhp_one(0, {"subject_id": "NHP\u0301-01", "cpeptide_extinction_subject_id": "NHP\u0301-01"}), "INVALID_NHP_SUBJECT_ID"),
        ("nhp_internal_space_subject_id", _sync_nhp_one(0, {"subject_id": "NHP 01", "cpeptide_extinction_subject_id": "NHP 01"}), "INVALID_NHP_SUBJECT_ID"),
        ("nhp_leading_hyphen_subject_id", _sync_nhp_one(0, {"subject_id": "-NHP-01", "cpeptide_extinction_subject_id": "-NHP-01"}), "INVALID_NHP_SUBJECT_ID"),
        ("nhp_overlong_65char_subject_id", _sync_nhp_one(0, {"subject_id": "N" * 65, "cpeptide_extinction_subject_id": "N" * 65}), "INVALID_NHP_SUBJECT_ID"),
        ("nhp_zwsp_proc_id", _sync_nhp_one(0, {"omentectomy_procedure_id": "OMENT-NHP-01\u200b", "cpeptide_extinction_procedure_id": "OMENT-NHP-01\u200b"}), "INVALID_NHP_OMENTECTOMY_PROCEDURE_ID"),
        ("porcine_zwsp_subject_id", _sync_porcine_one(0, {"subject_id": "PIG-01\u200b"}), "INVALID_PORCINE_SUBJECT_ID"),
        ("porcine_fullwidth_subject_id", _sync_porcine_one(0, {"subject_id": "\uff30\uff29\uff27-01"}), "INVALID_PORCINE_SUBJECT_ID"),
        ("porcine_internal_space_subject_id", _sync_porcine_one(0, {"subject_id": "PIG 01"}), "INVALID_PORCINE_SUBJECT_ID"),
    ]:
        p_mut, s_mut = p_pair
        res = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_mut, arm_manifest=manifest, trusted_evidence_store=s_mut)
        json.dumps(res, allow_nan=False)
        assert res["status"] == "FAIL" and res["promotion_authorized"] is False, f"{label} did not FAIL: {res}"
        assert exp_reason in res["fail_reasons"], f"{label} missing {exp_reason}: {res['fail_reasons']}"

    # (d) Audit R7-13: Governed 14.0-day prompt post-omentectomy assessment window boundaries!
    # 0-day (90 -> 90) and exact 14-day (90 -> 104) MUST PASS!
    for ext_day in (90.0, 104.0):
        p_w_ok, s_w_ok = _sync_nhp_one(0, {
            "omentectomy_day": 90.0,
            "cpeptide_extinction_assessment_day": ext_day,
            "followup_duration_days": ext_day,
        })
        r_w_ok = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_w_ok, arm_manifest=manifest, trusted_evidence_store=s_w_ok)
        assert r_w_ok["status"] == "PASS" and r_w_ok["promotion_authorized"] is True, f"Window day {ext_day} failed: {r_w_ok}"
        assert r_w_ok["derived_nhp_eligible_visit_n"] == 4

    # 14.5-day (90 -> 104.5), 15-day (90 -> 105), 90-day (90 -> 180), and alias-based 90-day delay MUST FAIL!
    for label, p_pair in [
        ("window_14p5d_fail", _sync_nhp_one(0, {"omentectomy_day": 90.0, "cpeptide_extinction_assessment_day": 104.5, "followup_duration_days": 105.0})),
        ("window_15d_fail", _sync_nhp_one(0, {"omentectomy_day": 90.0, "cpeptide_extinction_assessment_day": 105.0, "followup_duration_days": 105.0})),
        ("window_90d_sol_r713_fail", _sync_nhp_one(0, {"omentectomy_day": 90.0, "cpeptide_extinction_assessment_day": 180.0, "followup_duration_days": 180.0})),
        ("window_90d_alias_only_fail", _sync_nhp_one(0, {"procedure_day": 90.0, "cpeptide_extinction_assessment_day": 180.0, "followup_duration_days": 180.0}, drop_keys=("omentectomy_day",))),
    ]:
        p_w_fail, s_w_fail = p_pair
        r_w_fail = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_w_fail, arm_manifest=manifest, trusted_evidence_store=s_w_fail)
        json.dumps(r_w_fail, allow_nan=False)
        assert r_w_fail["status"] == "FAIL" and r_w_fail["promotion_authorized"] is False, f"{label} did not FAIL: {r_w_fail}"
        assert "NHP_CPEP_EXTINCTION_EXCEEDS_14D_PROMPT_WINDOW" in r_w_fail["fail_reasons"], f"{label} missing 14d window fail: {r_w_fail['fail_reasons']}"
        assert r_w_fail["derived_nhp_eligible_visit_n"] == 3


def test_19_round9_sol_r804_r805_nonresponder_omitted_outcome_and_strict_decimal_14d() -> None:
    """Round-9 final closure for Audit R8-04 (nonresponder claimed procedure tuple with omitted
    extinction outcome must HOLD and NOT count visit) and Audit R8-05 (exact decimal.Decimal [0, 14] d
    post-omentectomy window and chronological boundaries with ZERO ungoverned tolerance).
    """
    mod = _load_verifier()
    manifest = json.loads(ARM_MANIFEST_PATH.read_text(encoding="utf-8"))
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    doc = PROTOCOL_DOC_PATH.read_text(encoding="utf-8")
    auth_y, store_y = mod.make_mock_authenticated_wetlab_fixture_and_store(manifest, arm_key="Y", site="R4_OMENTUM_LEAD")

    nhp_schema = sc["executable_stage0_and_stage1_gates"]["stage1_subject_roster_schema"]["nhp_subjects_r4o05"]
    assert nhp_schema["date_boundary_arithmetic_precision"] == "EXACT_DECIMAL_ZERO_TOLERANCE"
    assert "post_omentectomy_cpeptide_extinguished" in nhp_schema["required_responder_omentectomy_procedure_and_binding_fields"]
    assert "MISSING_NHP_POST_OMENTECTOMY_EXTINCTION_OUTCOME" in nhp_schema["required_procedure_and_extinction_tuple_rule"]
    assert "MISSING_NHP_POST_OMENTECTOMY_EXTINCTION_OUTCOME" in doc
    assert "ZERO ungoverned tolerance" in doc

    def _sync_nhp_one(idx: int, patch: dict[str, Any], *, drop_keys: tuple[str, ...] = ()) -> tuple[dict[str, Any], dict[str, Any]]:
        subjs = [dict(s) for s in auth_y["nhp_subjects"]]
        subjs[idx] = {**subjs[idx], **patch}
        for dk in drop_keys:
            subjs[idx].pop(dk, None)
        return mod.sync_gate33_fixture_current_assay_and_store(
            {**auth_y, "nhp_subjects": subjs}, store_y, arm_manifest=manifest,
        )

    def _sync_porcine_one(idx: int, patch: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
        subjs = [dict(s) for s in auth_y["porcine_subjects"]]
        subjs[idx] = {**subjs[idx], **patch}
        return mod.sync_gate33_fixture_current_assay_and_store(
            {**auth_y, "porcine_subjects": subjs}, store_y, arm_manifest=manifest,
        )

    full_nr_proc_tuple = {
        "followup_duration_days": 91.0,
        "omentectomy_performed": True,
        "omentectomy_procedure_id": "OMENT-NHP-04",
        "omentectomy_day": 90.0,
        "cpeptide_extinction_subject_id": "NHP-04",
        "cpeptide_extinction_procedure_id": "OMENT-NHP-04",
        "cpeptide_extinction_assessment_day": 91.0,
    }

    # (a) Audit R8-04: Nonresponder complete date+ID procedure tuple with ALL extinction outcome keys omitted
    #     (or set to None, or alias-only without canonical key) -> HOLD, derived_nhp_eligible_visit_n == 3, promotion_authorized=False!
    for label, p_pair in [
        ("nr_full_tuple_outcome_key_omitted", _sync_nhp_one(3, full_nr_proc_tuple, drop_keys=("post_omentectomy_cpeptide_extinguished",))),
        ("nr_full_tuple_outcome_none", _sync_nhp_one(3, {**full_nr_proc_tuple, "post_omentectomy_cpeptide_extinguished": None})),
        ("nr_full_tuple_alias_only_canonical_omitted", _sync_nhp_one(3, {**full_nr_proc_tuple, "cpeptide_extinguished": False}, drop_keys=("post_omentectomy_cpeptide_extinguished",))),
        ("resp_outcome_key_omitted", _sync_nhp_one(0, {}, drop_keys=("post_omentectomy_cpeptide_extinguished",))),
        ("resp_outcome_none", _sync_nhp_one(0, {"post_omentectomy_cpeptide_extinguished": None})),
        ("nr_no_proc_noncanonical_alias_without_canonical", _sync_nhp_one(3, {"cpeptide_extinguished": False}, drop_keys=("post_omentectomy_cpeptide_extinguished",))),
    ]:
        p_h, s_h = p_pair
        r_h = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_h, arm_manifest=manifest, trusted_evidence_store=s_h)
        json.dumps(r_h, allow_nan=False)
        assert r_h["status"] == "HOLD" and r_h["promotion_authorized"] is False, f"{label} did not HOLD: {r_h}"
        assert r_h["decision"].startswith("HOLD_"), f"{label} unexpected decision: {r_h['decision']}"
        assert r_h["derived_nhp_eligible_visit_n"] == 3, f"{label} counted unverified outcome visit: {r_h}"
        assert "NHP_INCOMPLETE_PROCEDURE_OR_EXTINCTION_TUPLE" in r_h["hold_reasons"], f"{label} missing tuple hold: {r_h['hold_reasons']}"
        assert "MISSING_NHP_POST_OMENTECTOMY_EXTINCTION_OUTCOME" in r_h["hold_reasons"], f"{label} missing outcome hold: {r_h['hold_reasons']}"

    # Archive omits outcome on nonresponder procedure tuple while caller injects explicit False -> FAIL closed!
    p_arch_miss, s_arch_miss = _sync_nhp_one(3, full_nr_proc_tuple, drop_keys=("post_omentectomy_cpeptide_extinguished",))
    caller_injected = [dict(s) for s in p_arch_miss["nhp_subjects"]]
    caller_injected[3]["post_omentectomy_cpeptide_extinguished"] = False
    r_spoof = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
        {**p_arch_miss, "nhp_subjects": caller_injected}, arm_manifest=manifest, trusted_evidence_store=s_arch_miss,
    )
    assert r_spoof["status"] == "FAIL" and r_spoof["promotion_authorized"] is False
    assert r_spoof["derived_nhp_eligible_visit_n"] == 3
    assert "CURRENT_ASSAY_ARCHIVE_FIELD_MISMATCH:nhp_subjects" in r_spoof["fail_reasons"]
    assert "MISSING_NHP_POST_OMENTECTOMY_EXTINCTION_OUTCOME" in r_spoof["hold_reasons"]

    # Explicit negative outcome (False) on complete nonresponder procedure tuple -> PASS cleanly (4 eligible visits)!
    p_nr_ok, s_nr_ok = _sync_nhp_one(3, {**full_nr_proc_tuple, "post_omentectomy_cpeptide_extinguished": False})
    r_nr_ok = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_nr_ok, arm_manifest=manifest, trusted_evidence_store=s_nr_ok)
    assert r_nr_ok["status"] == "PASS" and r_nr_ok["promotion_authorized"] is True
    assert r_nr_ok["derived_nhp_eligible_visit_n"] == 4

    # Explicit positive outcome (True) on complete partial-responder procedure tuple WITHOUT paired C-peptide/LLOQ -> HOLD;
    # WITH valid paired pre>LLOQ & post<=LLOQ -> PASSES localization cleanly WITHOUT inflating full II count (3)!
    p_nr_pos_hold, s_nr_pos_hold = _sync_nhp_one(3, {**full_nr_proc_tuple, "post_omentectomy_cpeptide_extinguished": True})
    r_nr_pos_hold = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_nr_pos_hold, arm_manifest=manifest, trusted_evidence_store=s_nr_pos_hold)
    assert r_nr_pos_hold["status"] == "HOLD" and r_nr_pos_hold["promotion_authorized"] is False
    assert r_nr_pos_hold["derived_nhp_eligible_visit_n"] == 3
    assert "MISSING_NHP_PAIRED_STIMULATED_CPEPTIDE_OR_LLOQ" in r_nr_pos_hold["hold_reasons"]

    p_nr_pos_ok, s_nr_pos_ok = _sync_nhp_one(3, {
        **full_nr_proc_tuple,
        "post_omentectomy_cpeptide_extinguished": True,
        "lloq_c_peptide_ng_ml": 0.05,
        "pre_explant_stimulated_c_peptide_ng_ml": 0.45,
        "post_explant_stimulated_c_peptide_ng_ml": 0.02,
    })
    r_nr_pos_ok = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_nr_pos_ok, arm_manifest=manifest, trusted_evidence_store=s_nr_pos_ok)
    assert r_nr_pos_ok["status"] == "PASS" and r_nr_pos_ok["promotion_authorized"] is True
    assert r_nr_pos_ok["derived_nhp_cpeptide_extinction_verified_count"] == 4
    assert r_nr_pos_ok["derived_nhp_qualified_ii_count"] == 3

    # Clean nonresponder with NO procedure claimed (performed in (None, False), all dates/IDs/outcome aliases None) -> PASS!
    for label, patch, drop_k in [
        ("nr_no_proc_all_none", {"omentectomy_performed": None}, ("post_omentectomy_cpeptide_extinguished",)),
        ("nr_no_proc_performed_false_outcome_omitted", {"omentectomy_performed": False}, ("post_omentectomy_cpeptide_extinguished",)),
    ]:
        p_cl, s_cl = _sync_nhp_one(3, patch, drop_keys=drop_k)
        r_cl = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_cl, arm_manifest=manifest, trusted_evidence_store=s_cl)
        assert r_cl["status"] == "PASS" and r_cl["promotion_authorized"] is True, f"{label} unexpectedly blocked: {r_cl}"
        assert r_cl["derived_nhp_eligible_visit_n"] == 4

    # (b) Audit R8-05: Strict exact decimal.Decimal [0, 14] d post-omentectomy window & chronological boundaries (ZERO ungoverned tolerance)!
    # Exact 0.0 d (90.0 -> 90.0), exact 14.0 d (90.0 -> 104.0), and power-of-2 decimal boundary 127.1 -> 141.1 -> PASS!
    for label, patch in [
        ("exact_0d_90_to_90", {"omentectomy_day": 90.0, "cpeptide_extinction_assessment_day": 90.0, "followup_duration_days": 90.0}),
        ("exact_14d_90_to_104", {"omentectomy_day": 90.0, "cpeptide_extinction_assessment_day": 104.0, "followup_duration_days": 104.0}),
        ("exact_14d_decimal_127p1_to_141p1", {"omentectomy_day": 127.1, "portal_gradient_assessment_day": 127.0, "cpeptide_extinction_assessment_day": 141.1, "followup_duration_days": 141.1}),
    ]:
        p_ok, s_ok = _sync_nhp_one(0, patch)
        r_ok = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_ok, arm_manifest=manifest, trusted_evidence_store=s_ok)
        assert r_ok["status"] == "PASS" and r_ok["promotion_authorized"] is True, f"{label} failed: {r_ok}"
        assert r_ok["derived_nhp_eligible_visit_n"] == 4

    # 14.0 + 5e-10 d (43.2 us over 14d), 14.0 + 2e-9 d (172.8 us over 14d), alias 14.0 + 5e-10 d, and -5e-10 d (43.2 us before) -> FAIL!
    for label, p_pair, exp_reason in [
        ("over_14d_by_5e10_43p2us", _sync_nhp_one(0, {"omentectomy_day": 90.0, "cpeptide_extinction_assessment_day": 104.0 + 5e-10, "followup_duration_days": 105.0}), "NHP_CPEP_EXTINCTION_EXCEEDS_14D_PROMPT_WINDOW"),
        ("over_14d_by_2e9_172p8us", _sync_nhp_one(0, {"omentectomy_day": 90.0, "cpeptide_extinction_assessment_day": 104.0 + 2e-9, "followup_duration_days": 105.0}), "NHP_CPEP_EXTINCTION_EXCEEDS_14D_PROMPT_WINDOW"),
        ("over_14d_by_5e10_alias_path", _sync_nhp_one(0, {"procedure_day": 90.0, "cpeptide_extinction_day": 104.0 + 5e-10, "followup_duration_days": 105.0}, drop_keys=("omentectomy_day", "cpeptide_extinction_assessment_day")), "NHP_CPEP_EXTINCTION_EXCEEDS_14D_PROMPT_WINDOW"),
        ("before_omentectomy_by_5e10_at_95d", _sync_nhp_one(0, {"omentectomy_day": 95.0, "portal_gradient_assessment_day": 94.0, "cpeptide_extinction_assessment_day": 95.0 - 5e-10, "followup_duration_days": 105.0}), "NHP_CPEP_EXTINCTION_PRECEDES_OMENTECTOMY_PROCEDURE"),
        ("before_omentectomy_by_5e10_at_90d", _sync_nhp_one(0, {"omentectomy_day": 90.0, "cpeptide_extinction_assessment_day": 90.0 - 5e-10, "followup_duration_days": 105.0}), "NHP_CPEP_EXTINCTION_PRECEDES_OMENTECTOMY_PROCEDURE"),
        ("portal_exceeds_omentectomy_by_5e10", _sync_nhp_one(0, {"omentectomy_day": 95.0, "portal_gradient_assessment_day": 95.0 + 5e-10, "cpeptide_extinction_assessment_day": 96.0, "followup_duration_days": 105.0}), "NHP_PORTAL_GRADIENT_POST_OMENTECTOMY_INVALID"),
        ("nhp_capsule_exceeds_followup_by_5e10", _sync_nhp_one(3, {"followup_duration_days": 90.0, "capsule_sampling_day": 90.0 + 5e-10}), "R4O_05_NHP_CAPSULE_SAMPLING_DAY_EXCEEDS_FOLLOWUP_FAIL"),
        ("nhp_extinction_exceeds_followup_by_5e10", _sync_nhp_one(0, {"omentectomy_day": 90.0, "cpeptide_extinction_assessment_day": 91.0 + 5e-10, "followup_duration_days": 91.0}), "R4O_05_NHP_C_PEPTIDE_EXTINCTION_DAY_EXCEEDS_FOLLOWUP_FAIL"),
    ]:
        p_f, s_f = p_pair
        r_f = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_f, arm_manifest=manifest, trusted_evidence_store=s_f)
        json.dumps(r_f, allow_nan=False)
        assert r_f["status"] == "FAIL" and r_f["promotion_authorized"] is False, f"{label} did not FAIL: {r_f}"
        assert exp_reason in r_f["fail_reasons"], f"{label} missing {exp_reason}: {r_f['fail_reasons']}"
        assert r_f["derived_nhp_eligible_visit_n"] == 3, f"{label} counted violating visit: {r_f}"

    # Porcine strict chronological bounds (zero +1e-9 tolerance): +5e-10 over follow-up -> FAIL!
    for label, patch, exp_reason in [
        ("porcine_capsule_exceeds_followup_by_5e10", {"followup_duration_days": 60.0, "capsule_sampling_day": 60.0 + 5e-10, "retrieval_assessment_day": 60.0}, "R4O_04_PORCINE_CAPSULE_SAMPLING_DAY_EXCEEDS_FOLLOWUP_FAIL"),
        ("porcine_retrieval_exceeds_followup_by_5e10", {"followup_duration_days": 60.0, "capsule_sampling_day": 60.0, "retrieval_assessment_day": 60.0 + 5e-10}, "R4O_04_PORCINE_RETRIEVAL_ASSESSMENT_DAY_EXCEEDS_FOLLOWUP_FAIL"),
    ]:
        p_pf, s_pf = _sync_porcine_one(0, patch)
        r_pf = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_pf, arm_manifest=manifest, trusted_evidence_store=s_pf)
        json.dumps(r_pf, allow_nan=False)
        assert r_pf["status"] == "FAIL" and r_pf["promotion_authorized"] is False, f"{label} did not FAIL: {r_pf}"
        assert exp_reason in r_pf["fail_reasons"], f"{label} missing {exp_reason}: {r_pf['fail_reasons']}"
        assert r_pf["derived_porcine_eligible_visit_n"] == 5, f"{label} counted violating porcine visit: {r_pf}"


def test_20_round10_sol_r906_raw_json_lexical_decimal_86p4ps_both_store_modes() -> None:
    """Round-10 final closure for Audit R9-06: preserve exact lexical JSON decimal tokens via
    parse_float=Decimal across JSON loading, canonical hashing, record_id & archive_sha256
    trusted-store resolution, normalization, and [0, 14]-day chronological window checks so
    86.4 picoseconds (1e-15 d, e.g. 104.000000000000001 vs 90) NEVER rounds to 14.0.
    """
    mod = _load_verifier()
    manifest_f = json.loads(ARM_MANIFEST_PATH.read_text(encoding="utf-8"))
    manifest_d = mod.load_strict_json_text(ARM_MANIFEST_PATH.read_text(encoding="utf-8"), ARM_MANIFEST_PATH.name)
    sc = mod.load_strict_json_text(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"), SIDE_CONTRACT_PATH.name)
    doc = PROTOCOL_DOC_PATH.read_text(encoding="utf-8")

    # Authoritative input precision contract declared in side contract & GATE-33 protocol doc
    nhp_schema = sc["executable_stage0_and_stage1_gates"]["stage1_subject_roster_schema"]["nhp_subjects_r4o05"]
    assert nhp_schema["date_boundary_arithmetic_precision"] == "EXACT_DECIMAL_ZERO_TOLERANCE"
    assert nhp_schema["json_input_precision_contract"] == "EXACT_LEXICAL_DECIMAL_PARSE_FLOAT_DECIMAL"
    assert "parse_float=Decimal" in nhp_schema["authoritative_input_precision_rule"]
    assert "EXACT_LEXICAL_DECIMAL_PARSE_FLOAT_DECIMAL" in doc
    assert "parse_float=Decimal" in doc

    # 1. Fail-closed load_strict_json_text checks: exact Decimal preservation + non-finite / dup-key / overflow rejection
    parsed_tok = mod.load_strict_json_text(
        '{"over14": 14.000000000000001, "over104": 104.000000000000001, "exact14": 14.000000000000000, "neg_ps": -0.000000000000001, "int90": 90}',
        "r10_tok_check",
    )
    assert type(parsed_tok["over14"]) is Decimal and parsed_tok["over14"] == Decimal("14.000000000000001")
    assert type(parsed_tok["over104"]) is Decimal and parsed_tok["over104"] == Decimal("104.000000000000001")
    assert type(parsed_tok["exact14"]) is Decimal and parsed_tok["exact14"] == Decimal("14.000000000000000")
    assert type(parsed_tok["neg_ps"]) is Decimal and parsed_tok["neg_ps"] == Decimal("-0.000000000000001")
    assert type(parsed_tok["int90"]) is int and parsed_tok["int90"] == 90

    # Verify _to_exact_decimal preserves Decimal, int, and exact decimal str WITHOUT float()
    assert mod._to_exact_decimal(Decimal("14.000000000000001")) == Decimal("14.000000000000001")
    assert mod._to_exact_decimal("14.000000000000001") == Decimal("14.000000000000001")
    assert mod._to_exact_decimal("-0.000000000000001") == Decimal("-0.000000000000001")
    assert mod._to_exact_decimal(90) == Decimal("90")
    assert mod._dec_diff_exceeds(Decimal("14.000000000000001"), Decimal("0"), Decimal("14")) is True
    assert mod._dec_diff_exceeds(Decimal("14.000000000000000"), Decimal("0"), Decimal("14")) is False

    for bad_json, match_pat in (
        ('{"x": NaN}', "Non-finite JSON constant"),
        ('{"x": Infinity}', "Non-finite JSON constant"),
        ('{"x": -Infinity}', "Non-finite JSON constant"),
        ('{"a": 1, "a": 2}', "Duplicate JSON key"),
        ('{"x": 1e9999999999999999999}', "Out-of-range or invalid JSON decimal"),
    ):
        with pytest.raises(ValueError, match=match_pat):
            mod.load_strict_json_text(bad_json, "r10_bad_json")

    auth_y, store_y = mod.make_mock_authenticated_wetlab_fixture_and_store(manifest_d, arm_key="Y", site="R4_OMENTUM_LEAD")

    def _build_raw_json_case(
        cohort_key: str,
        idx: int,
        raw_tokens: dict[str, str],
        *,
        drop_keys: tuple[str, ...] = (),
        store_mode: str = "record_id",
    ) -> tuple[dict[str, Any], dict[str, Any]]:
        """Inject exact raw lexical JSON tokens, parse through load_strict_json_text, seal archive_sha256,
        round-trip BOTH payload and trusted_evidence_store through raw JSON text, and parse back with load_strict_json_text.
        """
        subjs = [dict(s) for s in auth_y[cohort_key]]
        for dk in drop_keys:
            subjs[idx].pop(dk, None)
        sentinels: dict[str, int] = {}
        for i, k in enumerate(raw_tokens.keys()):
            sent_val = 987654321 + i
            subjs[idx][k] = sent_val
            sentinels[k] = sent_val

        seeded = {**auth_y, cohort_key: subjs}
        raw_payload_txt = mod.canonical_json_dumps(seeded)
        for k, tok in raw_tokens.items():
            sent_str = f'"{k}":{sentinels[k]}'
            assert sent_str in raw_payload_txt, f"Sentinel {sent_str} missing in raw JSON"
            raw_payload_txt = raw_payload_txt.replace(sent_str, f'"{k}":{tok}')

        parsed_payload = mod.load_strict_json_text(raw_payload_txt, f"r10_{store_mode}_payload")
        # Rebuild store keyed strictly by record_id or archive_sha256 (or both)
        synced_payload, _ = mod.sync_gate33_fixture_current_assay_and_store(
            parsed_payload, store_y, arm_manifest=manifest_d, index_by_sha=(store_mode == "archive_sha256"),
        )
        all_recs = [
            synced_payload["upstream_gate32_record"],
            synced_payload["upstream_gate0v_record"],
            synced_payload["upstream_gate5_oq012_record"],
            synced_payload["current_assay_evidence_record"],
        ]
        raw_store: dict[str, Any] = {}
        for r in all_recs:
            if store_mode in ("record_id", "dual"):
                raw_store[r["record_id"]] = dict(r)
            if store_mode in ("archive_sha256", "dual"):
                raw_store[r["archive_sha256"]] = dict(r)

        # Round-trip BOTH sealed payload and sealed trusted store through raw JSON text -> load_strict_json_text!
        payload_rt = mod.load_strict_json_text(mod.canonical_json_dumps(synced_payload), f"r10_{store_mode}_payload_rt")
        store_rt = mod.load_strict_json_text(mod.canonical_json_dumps(raw_store), f"r10_{store_mode}_store_rt")
        return payload_rt, store_rt

    # 2. POSITIVE exact-boundary raw JSON lexical cases MUST PASS in BOTH record_id & archive_sha256 (and dual) modes!
    for store_mode in ("record_id", "archive_sha256", "dual"):
        for man in (manifest_f, manifest_d):
            for label, toks in (
                ("exact_14d_104p000000000000000", {"omentectomy_day": "90", "cpeptide_extinction_assessment_day": "104.000000000000000", "followup_duration_days": "105"}),
                ("exact_0d_90p000000000000000", {"omentectomy_day": "90.000000000000000", "cpeptide_extinction_assessment_day": "90.000000000000000", "followup_duration_days": "90.000000000000000"}),
                ("exact_14d_shifted_ps", {"omentectomy_day": "90.000000000000001", "cpeptide_extinction_assessment_day": "104.000000000000001", "followup_duration_days": "105"}),
            ):
                p_ok, s_ok = _build_raw_json_case("nhp_subjects", 0, toks, store_mode=store_mode)
                r_ok = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_ok, arm_manifest=man, trusted_evidence_store=s_ok)
                json.dumps(r_ok, allow_nan=False)
                assert r_ok["status"] == "PASS" and r_ok["promotion_authorized"] is True, f"{store_mode}/{label} failed: {r_ok}"
                assert r_ok["derived_nhp_eligible_visit_n"] == 4

    # 3. NEGATIVE sub-ULP lexical JSON cases (86.4 ps = 1e-15 d AND 150-digit sub-yoctosecond overage) MUST FAIL
    #    in BOTH record_id AND archive_sha256 (and dual) store lookup modes!
    deep_150_over = "104." + ("0" * 150) + "1"
    neg_nhp_cases = [
        ("over_14d_86p4ps_104p000000000000001", 0, {"omentectomy_day": "90", "cpeptide_extinction_assessment_day": "104.000000000000001", "followup_duration_days": "105"}, (), "NHP_CPEP_EXTINCTION_EXCEEDS_14D_PROMPT_WINDOW"),
        ("over_14d_86p4ps_shifted_90p1e15_to_104p2e15", 0, {"omentectomy_day": "90.000000000000001", "cpeptide_extinction_assessment_day": "104.000000000000002", "followup_duration_days": "105"}, (), "NHP_CPEP_EXTINCTION_EXCEEDS_14D_PROMPT_WINDOW"),
        ("over_14d_deep_150_digits", 0, {"omentectomy_day": "90", "cpeptide_extinction_assessment_day": deep_150_over, "followup_duration_days": "105"}, (), "NHP_CPEP_EXTINCTION_EXCEEDS_14D_PROMPT_WINDOW"),
        ("over_14d_86p4ps_alias_path", 0, {"procedure_day": "90", "cpeptide_extinction_day": "104.000000000000001", "followup_duration_days": "105"}, ("omentectomy_day", "cpeptide_extinction_assessment_day"), "NHP_CPEP_EXTINCTION_EXCEEDS_14D_PROMPT_WINDOW"),
        ("before_omentectomy_86p4ps_89p999999999999999", 0, {"omentectomy_day": "90", "cpeptide_extinction_assessment_day": "89.999999999999999", "followup_duration_days": "105"}, (), "NHP_CPEP_EXTINCTION_PRECEDES_OMENTECTOMY_PROCEDURE"),
        ("before_omentectomy_86p4ps_95_to_94p999999999999999", 0, {"omentectomy_day": "95", "portal_gradient_assessment_day": "94", "cpeptide_extinction_assessment_day": "94.999999999999999", "followup_duration_days": "105"}, (), "NHP_CPEP_EXTINCTION_PRECEDES_OMENTECTOMY_PROCEDURE"),
        ("portal_after_omentectomy_86p4ps", 0, {"omentectomy_day": "95", "portal_gradient_assessment_day": "95.000000000000001", "cpeptide_extinction_assessment_day": "96", "followup_duration_days": "105"}, (), "NHP_PORTAL_GRADIENT_POST_OMENTECTOMY_INVALID"),
        ("nhp_capsule_over_followup_86p4ps", 3, {"followup_duration_days": "90", "capsule_sampling_day": "90.000000000000001"}, (), "R4O_05_NHP_CAPSULE_SAMPLING_DAY_EXCEEDS_FOLLOWUP_FAIL"),
        ("quoted_str_date_rejected_fail_closed", 0, {"omentectomy_day": "90", "cpeptide_extinction_assessment_day": '"104.000000000000001"', "followup_duration_days": "105"}, (), "INVALID_NHP_C_PEPTIDE_EXTINCTION_ASSESSMENT_DAY"),
    ]
    for store_mode in ("record_id", "archive_sha256", "dual"):
        for label, idx, toks, drops, exp_reason in neg_nhp_cases:
            p_f, s_f = _build_raw_json_case("nhp_subjects", idx, toks, drop_keys=drops, store_mode=store_mode)
            r_f = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_f, arm_manifest=manifest_d, trusted_evidence_store=s_f)
            json.dumps(r_f, allow_nan=False)
            assert r_f["status"] == "FAIL" and r_f["promotion_authorized"] is False, f"{store_mode}/{label} did not FAIL: {r_f}"
            assert exp_reason in r_f["fail_reasons"], f"{store_mode}/{label} missing {exp_reason}: {r_f['fail_reasons']}"
            assert r_f["derived_nhp_eligible_visit_n"] == 3, f"{store_mode}/{label} counted violating NHP visit: {r_f}"

        # Porcine capsule +86.4 ps over followup in BOTH store modes -> FAIL!
        p_pf, s_pf = _build_raw_json_case(
            "porcine_subjects", 0,
            {"followup_duration_days": "60", "capsule_sampling_day": "60.000000000000001", "retrieval_assessment_day": "60"},
            store_mode=store_mode,
        )
        r_pf = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_pf, arm_manifest=manifest_d, trusted_evidence_store=s_pf)
        json.dumps(r_pf, allow_nan=False)
        assert r_pf["status"] == "FAIL" and r_pf["promotion_authorized"] is False
        assert "R4O_04_PORCINE_CAPSULE_SAMPLING_DAY_EXCEEDS_FOLLOWUP_FAIL" in r_pf["fail_reasons"]
        assert r_pf["derived_porcine_eligible_visit_n"] == 5

    # 4. Archive (104.000000000000001) vs caller spoof (104.0) MUST detect exact Decimal mismatch AND FAIL!
    for store_mode in ("record_id", "archive_sha256"):
        p_arch, s_arch = _build_raw_json_case(
            "nhp_subjects", 0,
            {"omentectomy_day": "90", "cpeptide_extinction_assessment_day": "104.000000000000001", "followup_duration_days": "105"},
            store_mode=store_mode,
        )
        p_spoof = copy.deepcopy(p_arch)
        p_spoof["nhp_subjects"][0]["cpeptide_extinction_assessment_day"] = 104.0
        r_sp = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_spoof, arm_manifest=manifest_d, trusted_evidence_store=s_arch)
        assert r_sp["status"] == "FAIL" and r_sp["promotion_authorized"] is False
        assert "CURRENT_ASSAY_ARCHIVE_FIELD_MISMATCH:nhp_subjects" in r_sp["fail_reasons"]
        assert "NHP_CPEP_EXTINCTION_EXCEEDS_14D_PROMPT_WINDOW" in r_sp["fail_reasons"]

    # 5. Store alias conflict at 86.4 ps (record_id entry = 104.000000000000001 vs archive_sha256 entry = 104.0) -> FAIL!
    p_ps, s_ps = _build_raw_json_case(
        "nhp_subjects", 0,
        {"omentectomy_day": "90", "cpeptide_extinction_assessment_day": "104.000000000000001", "followup_duration_days": "105"},
        store_mode="dual",
    )
    cur_sha = p_ps["current_assay_evidence_record"]["archive_sha256"]
    s_conf = copy.deepcopy(s_ps)
    s_conf[cur_sha]["nhp_subjects"][0]["cpeptide_extinction_assessment_day"] = Decimal("104.0")
    r_conf = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_ps, arm_manifest=manifest_d, trusted_evidence_store=s_conf)
    assert r_conf["status"] == "FAIL" and r_conf["promotion_authorized"] is False
    assert "CURRENT_ASSAY_GATE35_CONFLICTING_STORE_INDEX_ALIASES" in r_conf["fail_reasons"]


def test_21_round11_sol_r1005_extreme_finite_decimal_structured_fail_both_modes() -> None:
    """Round-11 final closure for Audit R10-05: 100% context-independent Decimal bounds rejecting
    extreme finite JSON exponents (1e1000, 1e99999999, -1e99999999, 1e-99999999,
    9.999999999999999e+99999999) with structured FAIL (promotion_authorized=False) and ZERO
    uncaught decimal.Overflow in BOTH record_id and archive_sha256 store lookup modes (and
    even under hostile caller Decimal contexts), while preserving exact Day-14 / +86.4 ps /
    150-digit sub-yoctosecond controls.
    """
    mod = _load_verifier()
    manifest_d = mod.load_strict_json_text(ARM_MANIFEST_PATH.read_text(encoding="utf-8"), ARM_MANIFEST_PATH.name)
    auth_y, store_y = mod.make_mock_authenticated_wetlab_fixture_and_store(manifest_d, arm_key="Y", site="R4_OMENTUM_LEAD")

    extreme_tokens = (
        "1e1000",
        "1e99999999",
        "-1e99999999",
        "1e-99999999",
        "9.999999999999999e+99999999",
    )
    all_traps = (Overflow, Underflow, Subnormal, Inexact, InvalidOperation, Clamped, Rounded)

    # 1. Context-independent unit verification of numeric helpers under BOTH default & hostile caller context
    for hostile_ctx in (False, True):
        with localcontext() as ctx:
            if hostile_ctx:
                ctx.prec = 5
                ctx.Emax = 50
                ctx.Emin = -50
                for tr in all_traps:
                    ctx.traps[tr] = True
            for tok in extreme_tokens:
                d = mod.load_strict_json_text(f'{{"v":{tok}}}', "r11_unit")["v"]
                assert type(d) is Decimal
                assert mod._is_finite_number(d) is False
                assert mod._strict_json_equal(d, d) is False
                assert mod._strict_json_equal(d, Decimal("90")) is False
                with pytest.raises(ValueError):
                    mod._to_exact_decimal(d)
                # canonical_json_dumps must serialize ANY finite Decimal cleanly without float() or Overflow!
                serialized = mod.canonical_json_dumps({"v": d})
                reparsed = mod.load_strict_json_text(serialized, "r11_reparse")["v"]
                assert reparsed == d
                # _dec_diff_exceeds must never raise Overflow/Underflow even on extreme direct Decimal operands
                assert isinstance(mod._dec_diff_exceeds(d, Decimal("90"), Decimal("14")), bool)
                assert isinstance(mod._dec_diff_exceeds(Decimal("104"), d, Decimal("14")), bool)
            # Non-finite Decimals (including sNaN) return False cleanly without trapping InvalidOperation
            for nf in ("NaN", "-NaN", "sNaN", "Infinity", "-Infinity"):
                assert mod._is_finite_number(Decimal(nf)) is False
            # Boundary controls: exact 1e100 and -1e100 accepted; 1.0000000000000001e100 rejected
            assert mod._is_finite_number(Decimal("1e100")) is True
            assert mod._is_finite_number(Decimal("-1e100")) is True
            assert mod._is_finite_number(Decimal("1.0000000000000001e100")) is False
            assert mod._is_finite_number(Decimal("0e99999999")) is True
            assert mod._to_exact_decimal(Decimal("0e99999999")) == Decimal(0)
            assert mod.canonical_json_dumps({"z": Decimal("0e99999999"), "nz": Decimal("-0e-99999999")}) == '{"nz":-0.0,"z":0.0}'
            # Sub-ULP & 150-digit exact controls remain exact under hostile context too
            assert mod._dec_diff_exceeds(Decimal("104.000000000000000"), Decimal("90"), Decimal("14")) is False
            assert mod._dec_diff_exceeds(Decimal("104.000000000000001"), Decimal("90"), Decimal("14")) is True
            assert mod._dec_diff_exceeds(Decimal("104." + ("0" * 150) + "1"), Decimal("90"), Decimal("14")) is True

    def _build_raw_store_case(
        patch_fn: Any,
        *,
        store_mode: str,
    ) -> tuple[dict[str, Any], dict[str, Any]]:
        mut = copy.deepcopy(auth_y)
        patch_fn(mut)
        synced, _ = mod.sync_gate33_fixture_current_assay_and_store(
            mut, store_y, arm_manifest=manifest_d, index_by_sha=(store_mode == "archive_sha256"),
        )
        all_recs = [
            synced["upstream_gate32_record"],
            synced["upstream_gate0v_record"],
            synced["upstream_gate5_oq012_record"],
            synced["current_assay_evidence_record"],
        ]
        raw_store: dict[str, Any] = {}
        for rec in all_recs:
            if store_mode in ("record_id", "dual"):
                raw_store[rec["record_id"]] = dict(rec)
            if store_mode in ("archive_sha256", "dual"):
                raw_store[rec["archive_sha256"]] = dict(rec)
        p_rt = mod.load_strict_json_text(mod.canonical_json_dumps(synced), f"r11_{store_mode}_payload")
        s_rt = mod.load_strict_json_text(mod.canonical_json_dumps(raw_store), f"r11_{store_mode}_store")
        return p_rt, s_rt

    def _set_g5_u95(p: dict[str, Any], val: Decimal) -> None:
        g5 = dict(p["upstream_gate5_oq012_record"])
        g5["u95_exact"] = val
        g5 = mod.seal_upstream_evidence_record(g5)
        g32 = dict(p["upstream_gate32_record"])
        g32["prerequisite_archive_sha256s"] = {
            "GATE-0V": p["upstream_gate0v_record"]["archive_sha256"],
            "GATE-5": g5["archive_sha256"],
        }
        g32 = mod.seal_upstream_evidence_record(g32)
        p["upstream_gate5_oq012_record"] = g5
        p["upstream_gate32_record"] = g32

    # 2. End-to-end raw-JSON round-tripped extreme Decimal tests across ALL target fields & BOTH store lookup modes
    field_specs = [
        ("omentectomy_day", lambda p, d: p["nhp_subjects"][0].__setitem__("omentectomy_day", d), "INVALID_NHP_OMENTECTOMY_DAY", True),
        ("cpeptide_extinction_assessment_day", lambda p, d: p["nhp_subjects"][0].__setitem__("cpeptide_extinction_assessment_day", d), "INVALID_NHP_C_PEPTIDE_EXTINCTION_ASSESSMENT_DAY", True),
        ("post_omentectomy_cpeptide_assessment_day", lambda p, d: p["nhp_subjects"][0].__setitem__("post_omentectomy_cpeptide_assessment_day", d), "INVALID_NHP_DATE_ALIAS:post_omentectomy_cpeptide_assessment_day", True),
        ("procedure_day", lambda p, d: p["nhp_subjects"][0].__setitem__("procedure_day", d), "INVALID_NHP_DATE_ALIAS:procedure_day", True),
        ("u95_exact", _set_g5_u95, "GATE5_U95_EXACT_EXCEEDS_LIMIT_OR_INVALID", False),
        ("areal_loading_ieq_cm2", lambda p, d: p.__setitem__("areal_loading_ieq_cm2", d), "INVALID_AREAL_LOADING", False),
    ]

    for store_mode in ("record_id", "archive_sha256", "dual"):
        for tok in extreme_tokens:
            dec_val = mod.load_strict_json_text(f'{{"x":{tok}}}', f"r11_tok_{tok}")["x"]
            for fname, mutator, exp_reason, check_nhp_visit in field_specs:
                p_case, s_case = _build_raw_store_case(
                    lambda m, _fn=mutator, _dv=dec_val: _fn(m, _dv),
                    store_mode=store_mode,
                )
                res = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
                    p_case, arm_manifest=manifest_d, trusted_evidence_store=s_case,
                )
                json.dumps(res, allow_nan=False)
                assert res["status"] == "FAIL" and res["promotion_authorized"] is False, f"{store_mode}/{fname}/{tok}: {res}"
                assert exp_reason in res["fail_reasons"], f"{store_mode}/{fname}/{tok} missing {exp_reason}: {res['fail_reasons']}"
                assert not any(r.startswith("GATE33_NUMERIC_OR_DECIMAL_EVALUATION_ERROR") for r in res["fail_reasons"])
                if check_nhp_visit:
                    assert res["derived_nhp_eligible_visit_n"] == 3, f"{store_mode}/{fname}/{tok} counted invalid NHP visit: {res}"

        # 3. Caller-only unsynced extreme Decimal (1e99999999) vs clean archive -> structured FAIL (no Overflow!)
        p_clean, s_clean = _build_raw_store_case(lambda _m: None, store_mode=store_mode)
        p_caller_bad = copy.deepcopy(p_clean)
        p_caller_bad["nhp_subjects"][0]["omentectomy_day"] = mod.load_strict_json_text('{"x":1e99999999}', "r11_caller")["x"]
        r_cb = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
            p_caller_bad, arm_manifest=manifest_d, trusted_evidence_store=s_clean,
        )
        json.dumps(r_cb, allow_nan=False)
        assert r_cb["status"] == "FAIL" and r_cb["promotion_authorized"] is False
        assert "CURRENT_ASSAY_ARCHIVE_FIELD_MISMATCH:nhp_subjects" in r_cb["fail_reasons"]
        assert "INVALID_NHP_OMENTECTOMY_DAY" in r_cb["fail_reasons"]

        # 4. Exact controls preserved in BOTH store modes (Day 14 PASS, +86.4 ps FAIL, 150-digit FAIL, AND hostile caller ctx!)
        p_d14, s_d14 = _build_raw_store_case(
            lambda m: m["nhp_subjects"][0].update({
                "omentectomy_day": Decimal("90"),
                "cpeptide_extinction_assessment_day": Decimal("104.000000000000000"),
                "followup_duration_days": Decimal("105"),
            }),
            store_mode=store_mode,
        )
        with localcontext() as ctx:
            ctx.prec = 5
            ctx.Emax = 50
            ctx.Emin = -50
            for tr in all_traps:
                ctx.traps[tr] = True
            r_d14 = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
                p_d14, arm_manifest=manifest_d, trusted_evidence_store=s_d14,
            )
            assert r_d14["status"] == "PASS" and r_d14["promotion_authorized"] is True
            assert r_d14["derived_nhp_eligible_visit_n"] == 4

        for ctl_label, ext_tok in (
            ("86p4ps_over_14d", "104.000000000000001"),
            ("150digit_over_14d", "104." + ("0" * 150) + "1"),
        ):
            ext_dec = mod.load_strict_json_text(f'{{"x":{ext_tok}}}', ctl_label)["x"]
            p_ctl, s_ctl = _build_raw_store_case(
                lambda m, _ed=ext_dec: m["nhp_subjects"][0].update({
                    "omentectomy_day": Decimal("90"),
                    "cpeptide_extinction_assessment_day": _ed,
                    "followup_duration_days": Decimal("105"),
                }),
                store_mode=store_mode,
            )
            r_ctl = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
                p_ctl, arm_manifest=manifest_d, trusted_evidence_store=s_ctl,
            )
            assert r_ctl["status"] == "FAIL" and r_ctl["promotion_authorized"] is False
            assert "NHP_CPEP_EXTINCTION_EXCEEDS_14D_PROMPT_WINDOW" in r_ctl["fail_reasons"]
            assert r_ctl["derived_nhp_eligible_visit_n"] == 3


def test_22_round13_sol_r1204_all_gate33_thresholds_exact_decimal_no_float_rounding() -> None:
    """Round-13 final closure for Audit R12-04: ALL Gate-33 policy threshold comparisons (strict limits,
    exact-zero limits including 1e-350, inclusive ceilings, lower thresholds, per-leaf & per-subject
    thresholds, and steric packing) execute in exact context-independent Decimal through policy
    adjudication with ZERO float() casts before any policy decision across record_id, archive_sha256,
    and dual trusted_evidence_store lookup modes.
    """
    mod = _load_verifier()
    manifest_d = mod.load_strict_json_text(ARM_MANIFEST_PATH.read_text(encoding="utf-8"), ARM_MANIFEST_PATH.name)
    sc = mod.load_strict_json_text(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"), SIDE_CONTRACT_PATH.name)
    doc = PROTOCOL_DOC_PATH.read_text(encoding="utf-8")

    # 1. Side contract & protocol doc declare exact Decimal policy threshold precision
    gates_sec = sc["executable_stage0_and_stage1_gates"]
    assert gates_sec["gate33_policy_threshold_arithmetic_precision"] == "EXACT_DECIMAL_ZERO_FLOAT_BEFORE_POLICY_DECISION"
    assert "ZERO float() conversion" in gates_sec["gate33_policy_threshold_precision_rule"]
    assert "EXACT_DECIMAL_ZERO_FLOAT_BEFORE_POLICY_DECISION" in doc

    # 2. AST verification: ZERO float(...) calls inside Gate-33 policy adjudicator functions!
    tree = ast.parse(VERIFIER_PATH.read_text(encoding="utf-8"))
    policy_funcs = {
        "_check_retrieval_residual_reconciliation",
        "_validate_gate5_counts_and_u95",
        "_extract_areal_loading_with_alias",
        "_evaluate_gate33_measurements",
        "_evaluate_gate33_route4_omentum_and_exvivo_rest_impl",
    }
    found_funcs: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) and node.name in policy_funcs:
            found_funcs.add(node.name)
            for sub in ast.walk(node):
                if isinstance(sub, ast.Call) and isinstance(sub.func, ast.Name) and sub.func.id == "float":
                    raise AssertionError(f"Disallowed raw float() call in Gate-33 policy function {node.name} at line {sub.lineno}")
    assert found_funcs == policy_funcs

    auth_y, store_y = mod.make_mock_authenticated_wetlab_fixture_and_store(manifest_d, arm_key="Y", site="R4_OMENTUM_LEAD")

    def _raw_dec(tok: str) -> Decimal:
        val = mod.load_strict_json_text(f'{{"x":{tok}}}', f"r13_tok_{tok}")["x"]
        assert type(val) in (Decimal, int)
        return Decimal(val) if type(val) is int else val

    def _build_raw_store_case(
        mutator: Any,
        *,
        store_mode: str,
    ) -> tuple[dict[str, Any], dict[str, Any]]:
        mut = copy.deepcopy(auth_y)
        mutator(mut)
        synced, _ = mod.sync_gate33_fixture_current_assay_and_store(
            mut, store_y, arm_manifest=manifest_d, index_by_sha=(store_mode == "archive_sha256"),
        )
        all_recs = [
            synced["upstream_gate32_record"],
            synced["upstream_gate0v_record"],
            synced["upstream_gate5_oq012_record"],
            synced["current_assay_evidence_record"],
        ]
        raw_store: dict[str, Any] = {}
        for rec in all_recs:
            if store_mode in ("record_id", "dual"):
                raw_store[rec["record_id"]] = dict(rec)
            if store_mode in ("archive_sha256", "dual"):
                raw_store[rec["archive_sha256"]] = dict(rec)
        p_rt = mod.load_strict_json_text(mod.canonical_json_dumps(synced), f"r13_{store_mode}_payload")
        s_rt = mod.load_strict_json_text(mod.canonical_json_dumps(raw_store), f"r13_{store_mode}_store")
        return p_rt, s_rt

    def _set_top(k: str, tok: str) -> Any:
        d = _raw_dec(tok)
        return lambda m, _k=k, _d=d: m.__setitem__(_k, _d)

    def _set_leaf0(k: str, tok: str) -> Any:
        d = _raw_dec(tok)
        return lambda m, _k=k, _d=d: m["per_leaf_records"][0].__setitem__(_k, _d)

    def _set_all_leaves_and_top(top_k: str, leaf_k: str, tok: str) -> Any:
        d = _raw_dec(tok)
        def _mut(m: dict[str, Any]) -> None:
            m[top_k] = d
            for lf in m["per_leaf_records"]:
                lf[leaf_k] = d
        return _mut

    def _set_pig0(k: str, tok: str) -> Any:
        d = _raw_dec(tok)
        return lambda m, _k=k, _d=d: m["porcine_subjects"][0].__setitem__(_k, _d)

    def _set_nhp0(k: str, tok: str) -> Any:
        d = _raw_dec(tok)
        return lambda m, _k=k, _d=d: m["nhp_subjects"][0].__setitem__(_k, _d)

    def _set_rest_endpoint(rested_tok: str, ctrl_tok: str, fold_tok: str) -> Any:
        dr, dc, df = _raw_dec(rested_tok), _raw_dec(ctrl_tok), _raw_dec(fold_tok)
        def _mut(m: dict[str, Any]) -> None:
            m["rest_endpoint_rested_value"] = dr
            m["rest_endpoint_control_value"] = dc
            m["h46e04_day14_cpeptide_or_mass_fold_ctrl"] = df
        return _mut

    # 3. POSITIVE raw-JSON sub-ULP & exact-boundary cases MUST PASS with promotion_authorized=True
    #    across ALL THREE lookup modes (record_id, archive_sha256, dual)!
    pos_cases: list[tuple[str, Any]] = [
        ("strict_ductal_1p99999999999999999", _set_top("ductal_cytokeratin_impurity_pct", "1.99999999999999999")),
        ("strict_endotoxin_0p49999999999999999", _set_top("endotoxin_eu_per_ml", "0.49999999999999999")),
        ("strict_clean_t50_2p5999999999999999", _set_top("route_specific_clean_t50_min", "2.5999999999999999")),
        ("strict_fibrin_t50_2p9999999999999999", _set_top("route_specific_fibrin_t50_min", "2.9999999999999999")),
        ("strict_oq018_t50_2p9999999999999999", _set_top("oq018_post_washout_t50_min", "2.9999999999999999")),
        ("zero_fasl_exact_0p00000000000000000", _set_top("analytical_fasl_ug", "0.00000000000000000")),
        ("zero_nhp_res_ins_exact_0p00000000000000000", _set_nhp0("residual_exogenous_insulin_u_kg_d", "0.00000000000000000")),
        ("eq_rest_o2_exact_2p00000000000000000", _set_top("rest_challenge_o2_pct", "2.00000000000000000")),
        ("ceil_caspase37_exact_1p15", _set_top("hepatocyte_72h_caspase37_u95_fold", "1.15")),
        ("ceil_alt_ldh_exact_1p15", _set_top("hepatocyte_72h_alt_ldh_u95_fold", "1.15")),
        ("ceil_lot_ocr_exact_1p097", _set_top("measured_lot_ocr_mult", "1.097")),
        ("ceil_fibrin_exact_10", _set_top("measured_fibrin_capsule_um", "10.0")),
        ("ceil_lcms_sup_exact_0p05", _set_top("lcms_supernatant_diazoxide_uM", "0.05")),
        ("ceil_lcms_pel_exact_0p05", _set_top("lcms_pellet_diazoxide_uM", "0.05")),
        ("ceil_t50_fold_exact_1p10", _set_top("oq018_post_washout_t50_fold_ctrl", "1.10")),
        ("lower_face_o2_exact_15", _set_all_leaves_and_top("measured_worst_face_o2_mmhg", "measured_face_o2_mmhg", "15.0")),
        ("lower_core_o2_exact_5", _set_all_leaves_and_top("measured_worst_core_o2_mmhg", "measured_core_o2_mmhg", "5.0")),
        ("lower_bed_bot_exact_35", _set_all_leaves_and_top("bed_face_bot_po2_mmhg", "bed_face_bot_po2_mmhg", "35.0")),
        ("lower_route_gsis_exact_3", _set_top("route_specific_gsis_si", "3.0")),
        ("lower_portal_grad_exact_1p5", _set_top("nhp_r4o05_portal_peripheral_insulin_gradient", "1.5")),
        ("lower_fccp_exact_85", _set_top("h46e01_fccp_max_reserve_pct_ctrl", "85.0")),
        ("lower_auc_exact_90", _set_top("oq018_post_washout_first_phase_auc_pct_ctrl", "90.0")),
        ("lower_auc_l95_exact_85", _set_top("oq018_post_washout_first_phase_auc_l95_pct_ctrl", "85.0")),
        ("lower_glucagon_exact_85", _set_top("oq018_post_washout_glucagon_pct_ctrl", "85.0")),
        ("lower_necrosis_exact_35", _set_top("h46e03_paired_hypoxic_necrosis_reduction_pct", "35.0")),
        ("lower_rest_endpoint_exact_1p20", _set_rest_endpoint("1.80", "1.50", "1.20")),
        ("row_leaf_d_o2_exact_9p40254e_minus10", _set_leaf0("measured_d_o2_matrix_m2_s", "9.40254e-10")),
        ("row_porcine_retrieval_exact_99p9", _set_pig0("retrieval_mass_pct", "99.9")),
        ("row_porcine_capsule_exact_10", _set_pig0("month3_capsule_um", "10.0")),
        ("row_nhp_base_ins_exact_0p5", _set_nhp0("baseline_exogenous_insulin_u_kg_d", "0.5")),
        ("row_nhp_base_cpep_exact_0p2", _set_nhp0("baseline_fasting_c_peptide_ng_ml", "0.2")),
        ("row_nhp_dose_exact_10000", _set_nhp0("dose_ieq_per_kg", "10000.0")),
        ("row_nhp_retrieval_exact_99p9", _set_nhp0("retrieval_mass_pct", "99.9")),
    ]

    # 4. NEGATIVE raw-JSON sub-ULP & tiny-exponent cases MUST FAIL with promotion_authorized=False
    #    across ALL THREE lookup modes (record_id, archive_sha256, dual)!
    neg_cases: list[tuple[str, Any, str]] = [
        # Strict limits (line 3974/3984/4495/4501/5592)
        ("strict_ductal_exact_2p0", _set_top("ductal_cytokeratin_impurity_pct", "2.0"), "DUCTAL_IMPURITY_GE_2PCT_FAIL"),
        ("strict_ductal_neg_1e_minus350", _set_top("ductal_cytokeratin_impurity_pct", "-1e-350"), "INVALID_DUCTAL_IMPURITY_PCT"),
        ("strict_endotoxin_exact_0p5", _set_top("endotoxin_eu_per_ml", "0.5"), "R4O_01_ENDOTOXIN_GE_0P5_EU_ML_FAIL"),
        ("strict_endotoxin_neg_1e_minus350", _set_top("endotoxin_eu_per_ml", "-1e-350"), "INVALID_ENDOTOXIN_ASSAY"),
        ("strict_clean_t50_exact_2p60", _set_top("route_specific_clean_t50_min", "2.60"), "R4O_03_CLEAN_T50_GE_2P60MIN_FAIL"),
        ("strict_fibrin_t50_exact_3p00", _set_top("route_specific_fibrin_t50_min", "3.00"), "R4O_03_FIBRIN_T50_GE_3P00MIN_FAIL"),
        ("strict_oq018_t50_exact_3p0", _set_top("oq018_post_washout_t50_min", "3.0"), "OQ018_INSULIN_SHUTOFF_T50_GE_3P0MIN_FAIL"),
        # Exact-zero & exact-equality limits (line 4006 / 5365 / 5534)
        ("zero_fasl_1e_minus350", _set_top("analytical_fasl_ug", "1e-350"), "R4O_02_ANALYTICAL_FASL_NONZERO_VETO"),
        ("zero_fasl_1e_minus10000", _set_top("analytical_fasl_ug", "1e-10000"), "R4O_02_ANALYTICAL_FASL_NONZERO_VETO"),
        ("zero_fasl_1e_minus20000_out_of_domain", _set_top("analytical_fasl_ug", "1e-20000"), "INVALID_ANALYTICAL_FASL_UG"),
        ("zero_fasl_neg_1e_minus350", _set_top("analytical_fasl_ug", "-1e-350"), "INVALID_ANALYTICAL_FASL_UG"),
        ("zero_nhp_res_ins_1e_minus350", _set_nhp0("residual_exogenous_insulin_u_kg_d", "1e-350"), "R4O_05_NHP_QUALIFIED_INSULIN_INDEPENDENCE_FAIL"),
        ("zero_nhp_res_ins_neg_1e_minus350", _set_nhp0("residual_exogenous_insulin_u_kg_d", "-1e-350"), "INVALID_NHP_SUBJECT_RESIDUAL_INSULIN"),
        ("eq_rest_o2_2p00000000000000001", _set_top("rest_challenge_o2_pct", "2.00000000000000001"), "H46E03_REST_CHALLENGE_O2_PCT_NOT_2P0_FAIL"),
        # Inclusive ceilings (line 4016 / 4024 / 4188 / 4444 / 5517 / 5522 / 5597)
        ("ceil_caspase37_1p15000000000000001", _set_top("hepatocyte_72h_caspase37_u95_fold", "1.15000000000000001"), "R4O_02_HEPATOCYTE_CASPASE37_EXCEEDS_1P15X_FAIL"),
        ("ceil_alt_ldh_1p15000000000000001", _set_top("hepatocyte_72h_alt_ldh_u95_fold", "1.15000000000000001"), "R4O_02_HEPATOCYTE_ALT_LDH_EXCEEDS_1P15X_FAIL"),
        ("ceil_lot_ocr_1p09700000000000001", _set_top("measured_lot_ocr_mult", "1.09700000000000001"), "MEASURED_LOT_OCR_MULT_EXCEEDS_1P097_FAIL"),
        ("ceil_fibrin_10p000000000000001", _set_top("measured_fibrin_capsule_um", "10.000000000000001"), "TIER1_FIBRIN_CAPSULE_EXCEEDS_10UM_CEILING_AT_BED_LT_40MMHG"),
        ("ceil_loading_1200p000000000000001", _set_top("areal_loading_ieq_cm2", "1200.000000000000001"), "TIER2_LOADING_GT_1200_REQUIRES_MIN_BILATERAL_BED_PO2_GE_40MMHG"),
        ("ceil_lcms_sup_0p050000000000000001", _set_top("lcms_supernatant_diazoxide_uM", "0.050000000000000001"), "GY014_LCMS_SUPERNATANT_DIAZOXIDE_EXCEEDS_0P05UM_LOQ"),
        ("ceil_lcms_pel_0p050000000000000001", _set_top("lcms_pellet_diazoxide_uM", "0.050000000000000001"), "GY014_LCMS_PELLET_DIAZOXIDE_EXCEEDS_0P05UM_LOQ"),
        ("ceil_t50_fold_1p10000000000000001", _set_top("oq018_post_washout_t50_fold_ctrl", "1.10000000000000001"), "OQ018_INSULIN_SHUTOFF_T50_FOLD_CTRL_GT_1P10_FAIL"),
        ("ceil_thickness_120p000000000000001", _set_top("construct_thickness_um", "120.000000000000001"), "CONSTRUCT_THICKNESS_OUTSIDE_100_TO_120UM_FAIL"),
        ("ceil_cluster_max_65p000000000000001", _set_top("cluster_max_diam_um", "65.000000000000001"), "CLUSTER_MAX_DIAM_EXCEEDS_65UM_SIEVING_LAW"),
        # Lower thresholds (line 4168 / 4178 / 4145 / 4507 / 5427 / 5507 / 5612 / 5617 / 5625 / 5632 / 5671 / 5682)
        ("lower_face_o2_14p9999999999999999", _set_all_leaves_and_top("measured_worst_face_o2_mmhg", "measured_face_o2_mmhg", "14.9999999999999999"), "MEASURED_WORST_FACE_O2_LT_15MMHG_FAIL"),
        ("lower_core_o2_4p9999999999999999", _set_all_leaves_and_top("measured_worst_core_o2_mmhg", "measured_core_o2_mmhg", "4.9999999999999999"), "MEASURED_WORST_CORE_O2_LT_5MMHG_FAIL"),
        ("lower_bed_bot_34p999999999999999", _set_all_leaves_and_top("bed_face_bot_po2_mmhg", "bed_face_bot_po2_mmhg", "34.999999999999999"), "MIN_BILATERAL_BED_PO2_BELOW_35MMHG_ENVELOPE_FLOOR"),
        ("lower_route_gsis_2p9999999999999999", _set_top("route_specific_gsis_si", "2.9999999999999999"), "R4O_03_GSIS_SI_LT_3P0_FAIL"),
        ("lower_portal_grad_1p4999999999999999", _set_top("nhp_r4o05_portal_peripheral_insulin_gradient", "1.4999999999999999"), "R4O_05_PORTAL_INSULIN_GRADIENT_LT_1P5X_FAIL"),
        ("lower_fccp_84p999999999999999", _set_top("h46e01_fccp_max_reserve_pct_ctrl", "84.999999999999999"), "H46E01_FCCP_MAX_RESERVE_LT_85PCT_COMPLEX_II_TOXICITY_FAIL"),
        ("lower_auc_89p999999999999999", _set_top("oq018_post_washout_first_phase_auc_pct_ctrl", "89.999999999999999"), "OQ018_FIRST_PHASE_AUC_LT_90PCT_CTRL_FAIL"),
        ("lower_auc_l95_84p999999999999999", _set_top("oq018_post_washout_first_phase_auc_l95_pct_ctrl", "84.999999999999999"), "OQ018_FIRST_PHASE_AUC_L95_LT_85PCT_FAIL"),
        ("lower_glucagon_84p999999999999999", _set_top("oq018_post_washout_glucagon_pct_ctrl", "84.999999999999999"), "OQ018_GLUCAGON_RECOVERY_LT_85PCT_FAIL"),
        ("lower_necrosis_34p999999999999999", _set_top("h46e03_paired_hypoxic_necrosis_reduction_pct", "34.999999999999999"), "H46E03_HYPOXIC_NECROSIS_REDUCTION_LT_35PCT_FAIL"),
        ("lower_rest_derived_ratio_1p79999999999999999_over_1p5", _set_rest_endpoint("1.79999999999999999", "1.50", "1.20"), "H46E04_DERIVED_ENDPOINT_RATIO_LT_1P20X_FAIL"),
        ("lower_rest_claimed_fold_1p19999999999999999", _set_rest_endpoint("1.80", "1.50", "1.19999999999999999"), "H46E04_DAY14_EFFICACY_LT_1P20X_DROP_REST_CREDIT"),
        # Per-row lower & upper thresholds (line 4320 / 4327 / 4306 / 3058 / 3078 / 4678 / 5303 / 5304 / 5363 / 5369)
        ("row_leaf_face_o2_14p9999999999999999", _set_leaf0("measured_face_o2_mmhg", "14.9999999999999999"), "LEAF_MEASURED_FACE_O2_LT_15MMHG_FAIL"),
        ("row_leaf_core_o2_4p9999999999999999", _set_leaf0("measured_core_o2_mmhg", "4.9999999999999999"), "LEAF_MEASURED_CORE_O2_LT_5MMHG_FAIL"),
        ("row_leaf_d_o2_9p40253999999999999e_minus10", _set_leaf0("measured_d_o2_matrix_m2_s", "9.40253999999999999e-10"), "LEAF_MEASURED_D_O2_MATRIX_BELOW_LOW_D_FLOOR_FAIL"),
        ("row_porcine_retrieval_99p89999999999999999", _set_pig0("retrieval_mass_pct", "99.89999999999999999"), "PORCINE_ENBLOC_MASS_RETRIEVAL_LT_99P9PCT_FAIL"),
        ("row_porcine_sampling_0p0099999999999999999", _set_pig0("residual_sampling_fraction", "0.0099999999999999999"), "INVALID_PORCINE_RESIDUAL_SAMPLING_FRACTION_OUT_OF_0P01_TO_1P0"),
        ("row_porcine_capsule_10p000000000000001", _set_pig0("month3_capsule_um", "10.000000000000001"), "R4O_04_PORCINE_MONTH3_CAPSULE_EXCEEDS_TIER_MAX_FAIL"),
        ("row_nhp_base_ins_0p49999999999999999", _set_nhp0("baseline_exogenous_insulin_u_kg_d", "0.49999999999999999"), "R4O_05_NHP_ELIGIBLE_DIABETIC_N_LT_4_FAIL"),
        ("row_nhp_base_cpep_0p20000000000000001", _set_nhp0("baseline_fasting_c_peptide_ng_ml", "0.20000000000000001"), "R4O_05_NHP_ELIGIBLE_DIABETIC_N_LT_4_FAIL"),
        ("row_nhp_dose_10000p000000000000001", _set_nhp0("dose_ieq_per_kg", "10000.000000000000001"), "R4O_05_NHP_QUALIFIED_INSULIN_INDEPENDENCE_FAIL"),
        ("row_nhp_retrieval_99p89999999999999999", _set_nhp0("retrieval_mass_pct", "99.89999999999999999"), "R4O_05_NHP_QUALIFIED_INSULIN_INDEPENDENCE_FAIL"),
        ("row_nhp_capsule_10p000000000000001", _set_nhp0("month3_capsule_um", "10.000000000000001"), "R4O_05_NHP_MONTH3_CAPSULE_EXCEEDS_TIER_MAX_FAIL"),
    ]

    for store_mode in ("record_id", "archive_sha256", "dual"):
        for label, mutator in pos_cases:
            p_ok, s_ok = _build_raw_store_case(mutator, store_mode=store_mode)
            r_ok = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
                p_ok, arm_manifest=manifest_d, trusted_evidence_store=s_ok,
            )
            json.dumps(r_ok, allow_nan=False)
            assert r_ok["status"] == "PASS" and r_ok["promotion_authorized"] is True, (
                f"False FAIL in {store_mode}/{label}: {r_ok}"
            )

        for label, mutator, exp_reason in neg_cases:
            p_f, s_f = _build_raw_store_case(mutator, store_mode=store_mode)
            r_f = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(
                p_f, arm_manifest=manifest_d, trusted_evidence_store=s_f,
            )
            json.dumps(r_f, allow_nan=False)
            assert r_f["status"] == "FAIL" and r_f["promotion_authorized"] is False, (
                f"False PASS in {store_mode}/{label}: {r_f}"
            )
            assert exp_reason in r_f["fail_reasons"], (
                f"Missing {exp_reason} in {store_mode}/{label}: {r_f['fail_reasons']}"
            )
            assert not any(r.startswith("GATE33_NUMERIC_OR_DECIMAL_EVALUATION_ERROR") for r in r_f["fail_reasons"])

    # 5. Hostile caller Decimal context (prec=5, Emax=50, Emin=-50, all traps enabled) MUST NOT break
    #    either exact PASS or sub-ULP / 1e-350 FAIL decisions!
    all_traps = (Overflow, Underflow, Subnormal, Inexact, InvalidOperation, Clamped, Rounded)
    p_h_ok, s_h_ok = _build_raw_store_case(_set_top("ductal_cytokeratin_impurity_pct", "1.99999999999999999"), store_mode="dual")
    p_h_fail, s_h_fail = _build_raw_store_case(_set_top("analytical_fasl_ug", "1e-350"), store_mode="dual")
    p_h_leaf, s_h_leaf = _build_raw_store_case(_set_leaf0("measured_core_o2_mmhg", "4.9999999999999999"), store_mode="archive_sha256")
    with localcontext() as ctx:
        ctx.prec = 5
        ctx.Emax = 50
        ctx.Emin = -50
        for tr in all_traps:
            ctx.traps[tr] = True
        r_h_ok = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_h_ok, arm_manifest=manifest_d, trusted_evidence_store=s_h_ok)
        assert r_h_ok["status"] == "PASS" and r_h_ok["promotion_authorized"] is True
        r_h_fail = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_h_fail, arm_manifest=manifest_d, trusted_evidence_store=s_h_fail)
        assert r_h_fail["status"] == "FAIL" and r_h_fail["promotion_authorized"] is False
        assert "R4O_02_ANALYTICAL_FASL_NONZERO_VETO" in r_h_fail["fail_reasons"]
        r_h_leaf = mod.evaluate_gate33_route4_omentum_and_exvivo_rest(p_h_leaf, arm_manifest=manifest_d, trusted_evidence_store=s_h_leaf)
        assert r_h_leaf["status"] == "FAIL" and r_h_leaf["promotion_authorized"] is False
        assert "LEAF_MEASURED_CORE_O2_LT_5MMHG_FAIL" in r_h_leaf["fail_reasons"]


def test_23_round14_review_closure_live_oq012_gate34_gate35_gy028_partial_extinction_dec009() -> None:
    """Round-14 Blueprint-Alignment Closure: live Section 7 OQ-012 (k=0, n_eff>=299,573,228, eta>=0.30, U95<=1e-8),
    collision-free GATE-34 / GATE-35 / GY-034 / IIP-0056 / DEC-137, live GY-028 wall clearance >= 7.5 um minimum,
    decoupled partial-responder paired C-peptide/LLOQ extinction, live DEC-009 0-NHP primary pathway vs conditional
    FDA CBER NHP exception, and Proposal scientific honesty & conditional-vs-combined delta transparency.
    """
    mod = _load_verifier()
    manifest_d = mod.load_strict_json_text(ARM_MANIFEST_PATH.read_text(encoding="utf-8"), ARM_MANIFEST_PATH.name)
    rec = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    txt = None if (PKG_ROOT / ".openislet_public_bundle").is_file() else DRAFT_PATH.read_text(encoding="utf-8")

    # 1. Round-14 canonical shared SHA pins & collision-free identifiers
    assert mod.EXPECTED_CANONICAL_MANIFEST_SHA256 == "0a051b69687bd791feeaf55e97c07d993e27cdd7c453e6e3b67b599d243a4235"
    assert mod.EXPECTED_MASTER_CONTRACT_FILE_SHA256 == "2108aa272bfe657c2767ba0f10961443fa280d5f074a84d5578d42c204fff35a"
    assert mod.EXPECTED_MASTER_CONTRACT_SHA256 == "53f90447f1f32213adff883f26d30aa1268f4848e6d3d1d946c03d9c7c8a8b42"
    assert mod.GATE_ID == "GATE-35" and mod.UPSTREAM_W6C1_GATE_SOURCE == "GATE-34"
    assert mod.GRAVEYARD_ID == "GY-034" and mod.CONTRIBUTION_ID == "IIP-0056" and mod.DECISION_ID == "DEC-137"

    auth_y, store_y = mod.make_mock_authenticated_wetlab_fixture_and_store(manifest_d, arm_key="Y", site="R4_OMENTUM_LEAD")
    assert auth_y["upstream_gate32_record"]["gate_source"] == "GATE-34"
    assert auth_y["current_assay_evidence_record"]["gate_source"] == "GATE-35"

    # Both upstream_gate34_record and legacy-compatible upstream_gate32_record work; conflicting dual keys FAIL
    pay_g34_key = {k: v for k, v in auth_y.items() if k != "upstream_gate32_record"}
    pay_g34_key["upstream_gate34_record"] = copy.deepcopy(auth_y["upstream_gate32_record"])
    r_g34_key = mod.evaluate_gate35_route4_omentum_and_exvivo_rest(pay_g34_key, arm_manifest=manifest_d, trusted_evidence_store=store_y)
    assert r_g34_key["status"] == "PASS" and r_g34_key["promotion_authorized"] is True and r_g34_key["decision"] == "PASS_GATE35_CLINICAL_PROMOTION_AUTHORIZED"

    pay_dual_conflict = {**auth_y, "upstream_gate34_record": {**auth_y["upstream_gate32_record"], "lot_id": "OTHER"}}
    r_dual_conf = mod.evaluate_gate35_route4_omentum_and_exvivo_rest(pay_dual_conflict, arm_manifest=manifest_d, trusted_evidence_store=store_y)
    assert r_dual_conf["status"] == "FAIL" and "UPSTREAM_GATE34_CONFLICTING_RECORD_KEY_ALIAS" in r_dual_conf["fail_reasons"]

    # Live GATE-32 & GATE-33 role collisions MUST FAIL CLOSED!
    bad_g32_col = mod.seal_upstream_evidence_record({
        **{k: v for k, v in auth_y["upstream_gate32_record"].items() if k != "archive_sha256"},
        "gate_source": "GATE-32",
    })
    r_g32_col = mod.evaluate_gate35_route4_omentum_and_exvivo_rest(
        {**auth_y, "upstream_gate32_record": bad_g32_col},
        arm_manifest=manifest_d,
        trusted_evidence_store={**store_y, bad_g32_col["record_id"]: bad_g32_col},
    )
    assert r_g32_col["status"] == "FAIL" and "UPSTREAM_GATE34_LIVE_GATE32_ROLE_COLLISION_REJECTED" in r_g32_col["fail_reasons"]

    bad_g33_col = mod.seal_upstream_evidence_record({
        **{k: v for k, v in auth_y["current_assay_evidence_record"].items() if k != "archive_sha256"},
        "gate_source": "GATE-33",
    })
    r_g33_col = mod.evaluate_gate35_route4_omentum_and_exvivo_rest(
        {**auth_y, "current_assay_evidence_record": bad_g33_col},
        arm_manifest=manifest_d,
        trusted_evidence_store={**store_y, bad_g33_col["record_id"]: bad_g33_col},
    )
    assert r_g33_col["status"] == "FAIL" and "CURRENT_ASSAY_GATE35_LIVE_GATE33_ROLE_COLLISION_REJECTED" in r_g33_col["fail_reasons"]

    # 2. Live Blueprint Section 7 Gate 5 OQ-012 exact stringency (k==0, f, eta>=0.30, n_eff>=299,573,228, U95<=1e-8)
    def _with_g5_r14(
        k_s: int,
        n_t: int,
        f_v: Any,
        eta_v: Any,
        n_eff_v: Any,
        u95_v: Any,
        *,
        drop_keys: tuple[str, ...] = (),
    ) -> tuple[dict[str, Any], dict[str, Any]]:
        body = {
            **{k: v for k, v in auth_y["upstream_gate5_oq012_record"].items() if k != "archive_sha256"},
            "survivor_count_k": k_s,
            "tested_cells_n": n_t,
            "clonogenic_fraction_f": f_v,
            "spike_in_detection_efficiency_eta": eta_v,
            "effective_clonogenic_trials_n_eff": n_eff_v,
            "u95_exact": u95_v,
        }
        for dk in drop_keys:
            body.pop(dk, None)
        g5 = mod.seal_upstream_evidence_record(body)
        g34 = mod.seal_upstream_evidence_record({
            **{k: v for k, v in auth_y["upstream_gate32_record"].items() if k != "archive_sha256"},
            "prerequisite_archive_sha256s": {
                "GATE-0V": auth_y["upstream_gate0v_record"]["archive_sha256"],
                "GATE-5": g5["archive_sha256"],
            },
        })
        return {**auth_y, "upstream_gate32_record": g34, "upstream_gate5_oq012_record": g5}, {**store_y, g34["record_id"]: g34, g5["record_id"]: g5}

    p_299m_ok, s_299m_ok = _with_g5_r14(0, 1_000_000_000, Decimal("0.50"), Decimal("0.60"), 299_573_228, mod.clopper_pearson_u95(0, 299_573_228))
    r_299m_ok = mod.evaluate_gate35_route4_omentum_and_exvivo_rest(p_299m_ok, arm_manifest=manifest_d, trusted_evidence_store=s_299m_ok)
    assert r_299m_ok["status"] == "PASS" and r_299m_ok["promotion_authorized"] is True

    for label, pair, exp_status, exp_reason in [
        ("neff_299573227_hold", _with_g5_r14(0, 1_000_000_000, Decimal("0.50"), Decimal("0.60"), 299_573_227, mod.clopper_pearson_u95(0, 299_573_227)), "HOLD", "HOLD_GATE5_OQ012_UNDERPOWERED_BELOW_299573228_EFFECTIVE_TRIALS"),
        ("0_of_100k_hold", _with_g5_r14(0, 100_000, Decimal("0.50"), Decimal("0.80"), 40_000, mod.clopper_pearson_u95(0, 40_000)), "HOLD", "HOLD_GATE5_OQ012_UNDERPOWERED_BELOW_299573228_EFFECTIVE_TRIALS"),
        ("1_of_100k_fail", _with_g5_r14(1, 100_000, Decimal("0.50"), Decimal("0.80"), 40_000, mod.clopper_pearson_u95(1, 40_000)), "FAIL", "FAIL_GATE5_OQ012_NONZERO_SURVIVOR_OR_U95_GT_1E8"),
        ("1_of_1e9_fail", _with_g5_r14(1, 1_000_000_000, Decimal("0.50"), Decimal("0.80"), 400_000_000, mod.clopper_pearson_u95(1, 400_000_000)), "FAIL", "FAIL_GATE5_OQ012_NONZERO_SURVIVOR_OR_U95_GT_1E8"),
        ("eta_0p29_fail", _with_g5_r14(0, 2_000_000_000, Decimal("0.50"), Decimal("0.29"), 290_000_000, mod.clopper_pearson_u95(0, 290_000_000)), "FAIL", "FAIL_GATE5_OQ012_DETECTION_EFFICIENCY_ETA_LT_0P30"),
        ("eta_sub_ulp_below_0p30_fail", _with_g5_r14(0, 2_000_000_000, Decimal("0.50"), Decimal("0.29999999999999999"), 299_573_228, mod.clopper_pearson_u95(0, 299_573_228)), "FAIL", "FAIL_GATE5_OQ012_DETECTION_EFFICIENCY_ETA_LT_0P30"),
        ("neff_exceeds_floor_fail", _with_g5_r14(0, 1_000_000_000, Decimal("0.50"), Decimal("0.80"), 400_000_001, mod.clopper_pearson_u95(0, 400_000_001)), "FAIL", "FAIL_GATE5_OQ012_EFFECTIVE_TRIALS_EXCEEDS_FLOOR_N_F_ETA"),
        ("omit_f_hold", _with_g5_r14(0, 1_000_000_000, Decimal("0.50"), Decimal("0.80"), 400_000_000, mod.clopper_pearson_u95(0, 400_000_000), drop_keys=("clonogenic_fraction_f",)), "HOLD", "HOLD_GATE5_OQ012_INCOMPLETE_RECOVERY_DENOMINATOR"),
        ("omit_eta_hold", _with_g5_r14(0, 1_000_000_000, Decimal("0.50"), Decimal("0.80"), 400_000_000, mod.clopper_pearson_u95(0, 400_000_000), drop_keys=("spike_in_detection_efficiency_eta",)), "HOLD", "HOLD_GATE5_OQ012_INCOMPLETE_RECOVERY_DENOMINATOR"),
        ("omit_neff_hold", _with_g5_r14(0, 1_000_000_000, Decimal("0.50"), Decimal("0.80"), 400_000_000, mod.clopper_pearson_u95(0, 400_000_000), drop_keys=("effective_clonogenic_trials_n_eff",)), "HOLD", "HOLD_GATE5_OQ012_INCOMPLETE_RECOVERY_DENOMINATOR"),
    ]:
        p_t, s_t = pair
        r_t = mod.evaluate_gate35_route4_omentum_and_exvivo_rest(p_t, arm_manifest=manifest_d, trusted_evidence_store=s_t)
        assert r_t["status"] == exp_status and r_t["promotion_authorized"] is False, f"{label}: {r_t}"
        assert exp_reason in r_t["reasons"], f"{label} missing {exp_reason}: {r_t['reasons']}"

    # 3. Live GY-028 confocal wall clearance >= 7.5 um minimum (slab & leaf & sub-ULP exact Decimal)
    p_gy_ok, s_gy_ok = mod.sync_gate33_fixture_current_assay_and_store(
        {**auth_y, "construct_thickness_um": Decimal("120.0"), "staggered_bilayer_plane_offset_um": Decimal("20.0"), "cluster_max_diam_um": Decimal("65.0")},
        store_y, arm_manifest=manifest_d,
    )
    r_gy_ok = mod.evaluate_gate35_route4_omentum_and_exvivo_rest(p_gy_ok, arm_manifest=manifest_d, trusted_evidence_store=s_gy_ok)
    assert r_gy_ok["status"] == "PASS" and r_gy_ok["promotion_authorized"] is True

    p_gy_sub, s_gy_sub = mod.sync_gate33_fixture_current_assay_and_store(
        {**auth_y, "construct_thickness_um": Decimal("120.0"), "staggered_bilayer_plane_offset_um": Decimal("20.000000000000001"), "cluster_max_diam_um": Decimal("65.0")},
        store_y, arm_manifest=manifest_d,
    )
    r_gy_sub = mod.evaluate_gate35_route4_omentum_and_exvivo_rest(p_gy_sub, arm_manifest=manifest_d, trusted_evidence_store=s_gy_sub)
    assert r_gy_sub["status"] == "FAIL" and "GY028_WALL_CLEARANCE_LT_7P5UM_FAIL" in r_gy_sub["fail_reasons"]

    thin_leaves = [dict(lf) for lf in auth_y["per_leaf_records"]]
    thin_leaves[0]["measured_thickness_um"] = Decimal("119.0")
    p_gy_lf, s_gy_lf = mod.sync_gate33_fixture_current_assay_and_store({**auth_y, "per_leaf_records": thin_leaves}, store_y, arm_manifest=manifest_d)
    r_gy_lf = mod.evaluate_gate35_route4_omentum_and_exvivo_rest(p_gy_lf, arm_manifest=manifest_d, trusted_evidence_store=s_gy_lf)
    assert r_gy_lf["status"] == "FAIL" and "LEAF_GY028_WALL_CLEARANCE_LT_7P5UM_FAIL" in r_gy_lf["fail_reasons"]

    env = rec["part_c_lead_visceral_r4_omentum"]["admitted_clinical_bilayer_operating_envelope"]
    assert env["tier1_primary_unconditional"]["min_wall_clearance_um"] == 7.5
    assert env["tier1_primary_unconditional"]["gy028_zc20_7p5um_face_core_mmhg"][0] >= 15.0
    assert env["tier1_primary_unconditional"]["gy028_zc20_7p5um_t50_min"] < 3.0
    assert env["tier2_high_perfusion_gated"]["gy028_zc20_7p5um_face_core_mmhg"][0] >= 15.0
    assert env["tier2_high_perfusion_gated"]["gy028_zc20_7p5um_t50_min"] < 3.0

    # 4. Decoupled partial-responder paired pre/post-explant C-peptide/LLOQ extinction
    nhp_pr = [dict(s) for s in auth_y["nhp_subjects"]]
    nhp_pr[3].update({
        "achieved_insulin_independence": False,
        "residual_exogenous_insulin_u_kg_d": Decimal("0.25"),
        "followup_duration_days": Decimal("91.0"),
        "omentectomy_performed": True,
        "omentectomy_procedure_id": "OMENT-NHP-04",
        "omentectomy_day": Decimal("90.0"),
        "cpeptide_extinction_subject_id": "NHP-04",
        "cpeptide_extinction_procedure_id": "OMENT-NHP-04",
        "cpeptide_extinction_assessment_day": Decimal("91.0"),
        "post_omentectomy_cpeptide_extinguished": True,
        "lloq_c_peptide_ng_ml": Decimal("0.05"),
        "pre_explant_stimulated_c_peptide_ng_ml": Decimal("0.45"),
        "post_explant_stimulated_c_peptide_ng_ml": Decimal("0.02"),
    })
    p_pr, s_pr = mod.sync_gate33_fixture_current_assay_and_store({**auth_y, "nhp_subjects": nhp_pr}, store_y, arm_manifest=manifest_d)
    r_pr = mod.evaluate_gate35_route4_omentum_and_exvivo_rest(p_pr, arm_manifest=manifest_d, trusted_evidence_store=s_pr)
    assert r_pr["status"] == "PASS" and r_pr["promotion_authorized"] is True
    assert r_pr["derived_nhp_cpeptide_extinction_verified_count"] == 4
    assert r_pr["derived_nhp_qualified_ii_count"] == 3

    nhp_pre_fail = copy.deepcopy(nhp_pr)
    nhp_pre_fail[3]["pre_explant_stimulated_c_peptide_ng_ml"] = Decimal("0.05")
    p_pref, s_pref = mod.sync_gate33_fixture_current_assay_and_store({**auth_y, "nhp_subjects": nhp_pre_fail}, store_y, arm_manifest=manifest_d)
    r_pref = mod.evaluate_gate35_route4_omentum_and_exvivo_rest(p_pref, arm_manifest=manifest_d, trusted_evidence_store=s_pref)
    assert r_pref["status"] == "FAIL" and "R4O_05_NHP_PRE_EXPLANT_CPEPTIDE_NOT_ABOVE_LLOQ_FAIL" in r_pref["fail_reasons"]

    nhp_post_fail = copy.deepcopy(nhp_pr)
    nhp_post_fail[3]["post_explant_stimulated_c_peptide_ng_ml"] = Decimal("0.05000000000000001")
    p_postf, s_postf = mod.sync_gate33_fixture_current_assay_and_store({**auth_y, "nhp_subjects": nhp_post_fail}, store_y, arm_manifest=manifest_d)
    r_postf = mod.evaluate_gate35_route4_omentum_and_exvivo_rest(p_postf, arm_manifest=manifest_d, trusted_evidence_store=s_postf)
    assert r_postf["status"] == "FAIL" and "R4O_05_NHP_POST_EXPLANT_CPEPTIDE_EXCEEDS_LLOQ_FAIL" in r_postf["fail_reasons"]

    # 5. Live DEC-009 (0-NHP primate-free primary pathway vs conditional FDA CBER exception NHP cohort)
    auth_pf, store_pf = mod.make_mock_authenticated_wetlab_fixture_and_store(manifest_d, arm_key="Y", site="R4_OMENTUM_LEAD", dec009_primate_free=True)
    assert "nhp_subjects" not in auth_pf
    r_pf = mod.evaluate_gate35_route4_omentum_and_exvivo_rest(auth_pf, arm_manifest=manifest_d, trusted_evidence_store=store_pf)
    assert r_pf["status"] == "PASS" and r_pf["promotion_authorized"] is True
    assert r_pf["large_animal_pathway"] == "DEC009_0_NHP_PRIMATE_FREE_PRIMARY"

    p_miss_p2, s_miss_p2 = mod.sync_gate33_fixture_current_assay_and_store(
        {k: v for k, v in auth_pf.items() if k != "dec009_pillar2_chandler_loop_50donor_pass"}, store_pf, arm_manifest=manifest_d,
    )
    r_miss_p2 = mod.evaluate_gate35_route4_omentum_and_exvivo_rest(p_miss_p2, arm_manifest=manifest_d, trusted_evidence_store=s_miss_p2)
    assert r_miss_p2["status"] == "HOLD" and "MISSING_DEC009_PILLAR2_CHANDLER_LOOP_EVIDENCE" in r_miss_p2["hold_reasons"]

    p_fail_p2, s_fail_p2 = mod.sync_gate33_fixture_current_assay_and_store(
        {**auth_pf, "dec009_pillar2_chandler_loop_50donor_pass": False}, store_pf, arm_manifest=manifest_d,
    )
    r_fail_p2 = mod.evaluate_gate35_route4_omentum_and_exvivo_rest(p_fail_p2, arm_manifest=manifest_d, trusted_evidence_store=s_fail_p2)
    assert r_fail_p2["status"] == "FAIL" and "DEC009_PILLAR2_CHANDLER_LOOP_FAILED" in r_fail_p2["fail_reasons"]

    p_pf_nhp, s_pf_nhp = mod.sync_gate33_fixture_current_assay_and_store(
        {**auth_pf, "nhp_subjects": auth_y["nhp_subjects"]}, store_pf, arm_manifest=manifest_d,
    )
    r_pf_nhp = mod.evaluate_gate35_route4_omentum_and_exvivo_rest(p_pf_nhp, arm_manifest=manifest_d, trusted_evidence_store=s_pf_nhp)
    assert r_pf_nhp["status"] == "FAIL" and "DEC009_PRIMATE_FREE_PATHWAY_CONTRADICTS_NHP_COHORT_WITHOUT_FDA_EXCEPTION" in r_pf_nhp["fail_reasons"]

    p_unauth_nhp, s_unauth_nhp = mod.sync_gate33_fixture_current_assay_and_store(
        {**auth_y, "dec009_fda_cber_nhp_exception_authorized": False}, store_y, arm_manifest=manifest_d,
    )
    r_unauth_nhp = mod.evaluate_gate35_route4_omentum_and_exvivo_rest(p_unauth_nhp, arm_manifest=manifest_d, trusted_evidence_store=s_unauth_nhp)
    assert r_unauth_nhp["status"] == "FAIL" and "DEC009_UNAUTHORIZED_NHP_COHORT_REJECTED" in r_unauth_nhp["fail_reasons"]

    p_hold_nhp, s_hold_nhp = mod.sync_gate33_fixture_current_assay_and_store(
        {k: v for k, v in auth_y.items() if k != "dec009_fda_cber_nhp_exception_authorized"}, store_y, arm_manifest=manifest_d,
    )
    r_hold_nhp = mod.evaluate_gate35_route4_omentum_and_exvivo_rest(p_hold_nhp, arm_manifest=manifest_d, trusted_evidence_store=s_hold_nhp)
    assert r_hold_nhp["status"] == "HOLD" and "MISSING_DEC009_FDA_CBER_NHP_EXCEPTION_AUTHORIZATION" in r_hold_nhp["hold_reasons"]

    # 6. Scientific honesty: +0.00 pp live odds today, conditional +4.4782 pp vs combined +6.4772 pp, pilot bounds, Gate 0S
    port = rec["part_f_exact_2pow20_portfolio"]
    assert port["live_odds_credit_today_pp"] == 0.0
    assert port["reachable_scenarios"]["W6_C1_standalone_over_honest_L1"]["modular_pct"] == 61.2934
    assert port["reachable_scenarios"]["W6_C2_plus_C1_R4Omentum_zeroRest"]["conditional_c2_given_c1_pct_pp"] == 4.4782
    if txt is not None:
        assert "+0.00 pp" in txt and "+4.4782 pp" in txt and "39.3%" in txt and "24.9%" in txt and "gate 0s" in txt.lower()




