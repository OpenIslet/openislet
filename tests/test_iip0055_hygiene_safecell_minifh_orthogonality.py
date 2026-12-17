#!/usr/bin/env python3
"""Comprehensive Round-5 verification & adversarial test suite for IIP-0055 / DEC-136 / GATE-34 / GY-033:
v0.9.0 Authentic Genomic Hygiene, cHS4 FI VEZF1 Reclassification & Construct-Digest-Bound Barrier Qualification,
Fixed Disjoint-Repeat Detector, 75-Digit Decimal Exact Clopper-Pearson U95 (to n=10^12), Exact Frechet
Dependence Bounds & Unified v2_round5_unified Gate 0V/Gate 5/Gate 32/GATE-32-FUNCTIONAL Scope Separation,
Verified Lot Construct switch_registry_by_id & Dual-Switch Component Resolution, Prerequisite Archive Digests,
Alias-Consistent Store Lookup, Contradictory Physical-Qualification Flag Rejection, Comparator Type Guards,
Viral-Receptor-Avoidance TM-mini-FH-mono-v2 + CD59 on 5-Edited-Locus Y-v3/Z, Single-Layer D1b-Lean-K2,
Fail-Closed Flat-Release Contract Checks, Dual Physical-Identity & Functional-Family 6-Arm Orthogonality,
3-Way Governed Benchmarks, 100/100 Gate 32 Self-Tests, & Per-Span Quote Attribution.

Run with:
  PYTHONDONTWRITEBYTECODE=1 /tmp/openislet-py312/bin/python -B -m pytest -p no:cacheprovider \
    /tmp/wave6_build/wave6_46_49/iip0055/tests/test_iip0055_hygiene_safecell_minifh_orthogonality.py -v
"""
from __future__ import annotations

import ast
import copy
from decimal import Decimal
import hashlib
import importlib.util
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any
from urllib.parse import urlparse

import pytest

PKG_ROOT = Path(__file__).resolve().parents[1]
VERIFIER_PATH = PKG_ROOT / "scripts" / "verify_iip0055_hygiene_safecell_minifh_orthogonality.py"
RECEIPT_PATH = PKG_ROOT / "data" / "extracted" / "iip0055_hygiene_safecell_minifh_orthogonality_v0.9.0.json"
SIDE_CONTRACT_PATH = PKG_ROOT / "data" / "protocols" / "iip0055_v090_hygiene_safecell_orthogonality_side_contract_v0.9.0.json"
PROTOCOL_DOC_PATH = PKG_ROOT / "docs" / "GATE-34-V090-HYGIENE-SAFECELL-MINIFH-ORTHOGONALITY-PROTOCOL.md"
FASTA_PATH = PKG_ROOT / "data" / "constructs" / "islet1_v090_repaired_safecell_minifh_d1bk2_v0.9.0.fasta"
GY033_PATH = PKG_ROOT / "data" / "protocols" / "iip0055_gy033_entry.json"
DRAFT_PATH = PKG_ROOT / "data" / "dossiers" / "wave6_drafts" / "iip0055_draft.md"
PUBMED_FIXTURE_PATH = PKG_ROOT / "tests" / "fixtures" / "iip0055_verified_pubmed_abstracts.json"

OPENISLET_REPO = Path(__file__).resolve().parents[1]
SHARED_DIR = PKG_ROOT / "data" / "protocols"
MASTER_CONTRACT_PATH = SHARED_DIR / "wave6_master_contract.json"
ARM_MANIFEST_PATH = SHARED_DIR / "wave6_canonical_arm_manifest.json"
PUBMED_EFETCH_60 = PKG_ROOT / "data" / "wave6_sources" / "efetch_60.json"

EXPECTED_ARM_MANIFEST_SHA256 = "0a051b69687bd791feeaf55e97c07d993e27cdd7c453e6e3b67b599d243a4235"
EXPECTED_ARM_MANIFEST_CANONICAL_SHA256 = "9e84e0b64925f9fdeb9450b364728a4076fa43cf8b46085ba2215722541f0d50"
EXPECTED_MASTER_CONTRACT_FILE_SHA256 = "2108aa272bfe657c2767ba0f10961443fa280d5f074a84d5578d42c204fff35a"
EXPECTED_MASTER_CONTRACT_SHA256 = "53f90447f1f32213adff883f26d30aa1268f4848e6d3d1d946c03d9c7c8a8b42"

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
    """Copy file bytes without propagating read-only source permissions (safe under OS chmod -R a-w)."""
    shutil.copyfile(src, dst)
    os.chmod(dst, mode)


def _reseal_func_assays(mod: Any, payload: dict[str, Any], store: dict[str, Any], mutate_fn: Any) -> tuple[dict[str, Any], dict[str, Any]]:
    p = copy.deepcopy(payload)
    s = copy.deepcopy(store)
    mutate_fn(p["functional_assays"])
    rec = copy.deepcopy(p["current_functional_assays_record"])
    mutate_fn(rec["functional_assays"])
    sealed = mod.seal_upstream_evidence_record_v1(rec)
    p["current_functional_assays_record"] = sealed
    s[sealed["archive_sha256"]] = sealed
    return p, s


def _load_verifier() -> Any:
    spec = importlib.util.spec_from_file_location("iip0055_v090_r2_verifier_mod", VERIFIER_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _rc(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def test_01_ast_safety_zero_asserts_pure_stdlib_and_zero_lims_imports() -> None:
    src = VERIFIER_PATH.read_text(encoding="utf-8")
    tree = ast.parse(src)
    assert_nodes = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
    assert assert_nodes == [], f"Found disallowed ast.Assert nodes at lines {[n.lineno for n in assert_nodes]}"
    assert "/tmp/" not in src, "Production verifier must not contain hardcoded /tmp/ literals"
    assert ("/" + "Users/") not in src, "Production verifier must not contain hardcoded <user-home>/ literals"

    imported = set()
    for n in ast.walk(tree):
        if isinstance(n, ast.Import):
            imported.update(alias.name for alias in n.names)
        elif isinstance(n, ast.ImportFrom) and n.module:
            imported.add(n.module)

    for forbidden in ("numpy", "scipy", "requests", "urllib", "http", "random", "wetlab_contract", "ingest_wetlab_results"):
        assert all(forbidden not in mod for mod in imported), f"Forbidden import detected: {forbidden}"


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
            assert elapsed <= 10.0, f"Pure-stdlib verifier too slow: {elapsed:.2f}s"
            assert "PASS" in proc.stdout

    pyc_files = list(PKG_ROOT.rglob("*.pyc"))
    pycache_dirs = [p for p in PKG_ROOT.rglob("__pycache__") if p.is_dir()]
    pytest_caches = [p for p in PKG_ROOT.rglob(".pytest_cache") if p.is_dir()]
    assert pyc_files == [] and pycache_dirs == [] and pytest_caches == [], (
        f"Cache artifacts leaked: {pyc_files} {pycache_dirs} {pytest_caches}"
    )


def test_03_fail_closed_receipt_and_external_contract_tamper_detection(tmp_path: Path) -> None:
    orig_bytes = RECEIPT_PATH.read_bytes()
    orig_obj = json.loads(orig_bytes.decode("utf-8"))

    # (a) LF -> CRLF mutation MUST fail --check under -O -B
    crlf_path = tmp_path / "crlf_receipt.json"
    crlf_path.write_bytes(orig_bytes.replace(b"\n", b"\r\n"))
    p_crlf = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--standalone", "--check", "--out", str(crlf_path)],
        capture_output=True,
        text=True,
        env=_clean_env(),
        check=False,
    )
    assert p_crlf.returncode != 0, "--check failed to reject LF->CRLF tamper"

    # (b) Benign runtime_environment.python_version change MUST PASS --check-portable
    alt_py = copy.deepcopy(orig_obj)
    alt_py["runtime_environment"]["python_version"] = "3.12.99 (cross-host-portable-banner)"
    alt_py_path = tmp_path / "alt_py_receipt.json"
    alt_py_path.write_text(json.dumps(alt_py, indent=2) + "\n", encoding="utf-8")
    p_port_ok = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--standalone", "--check-portable", "--out", str(alt_py_path)],
        capture_output=True,
        text=True,
        env=_clean_env(),
        check=False,
    )
    assert p_port_ok.returncode == 0, f"--check-portable rejected benign python_version change: {p_port_ok.stderr}"

    # (c) Semantic float tamper MUST FAIL --check-portable
    tampered = copy.deepcopy(orig_obj)
    tampered["part_f_exact_2pow20_portfolio"]["scenarios"]["W6_C1_standalone_over_honest_L1"]["modular_pct"] = 61.5000
    tamp_path = tmp_path / "tampered_receipt.json"
    tamp_path.write_text(json.dumps(tampered, indent=2) + "\n", encoding="utf-8")
    p_port_fail = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--standalone", "--check-portable", "--out", str(tamp_path)],
        capture_output=True,
        text=True,
        env=_clean_env(),
        check=False,
    )
    assert p_port_fail.returncode != 0, "--check-portable failed to reject semantic tamper"

    # (d) Missing external master contract MUST fail closed under -O -B
    p_miss_mc = subprocess.run(
        [
            sys.executable, "-O", "-B", str(VERIFIER_PATH),
            "--standalone", "--master-contract", str(tmp_path / "missing_master.json"),
            "--out", str(tmp_path / "out_miss_mc.json"),
        ],
        capture_output=True,
        text=True,
        env=_clean_env(),
        check=False,
    )
    assert p_miss_mc.returncode != 0, "Verifier did not fail closed on missing master contract"

    # (e) Missing external arm manifest MUST fail closed under -O -B
    p_miss_am = subprocess.run(
        [
            sys.executable, "-O", "-B", str(VERIFIER_PATH),
            "--standalone", "--arm-manifest", str(tmp_path / "missing_manifest.json"),
            "--out", str(tmp_path / "out_miss_am.json"),
        ],
        capture_output=True,
        text=True,
        env=_clean_env(),
        check=False,
    )
    assert p_miss_am.returncode != 0, "Verifier did not fail closed on missing arm manifest"

    # (f) Tampered wave6_master_contract.json MUST fail closed under -O -B
    mc_tamp = json.loads(MASTER_CONTRACT_PATH.read_text(encoding="utf-8"))
    mc_tamp["reachable_scenarios"]["W6_C1_standalone_over_honest_L1"]["modular_pct"] = 62.0
    mc_tamp_path = tmp_path / "tampered_master_contract.json"
    mc_tamp_path.write_text(json.dumps(mc_tamp, indent=2) + "\n", encoding="utf-8")
    p_tamp_mc = subprocess.run(
        [
            sys.executable, "-O", "-B", str(VERIFIER_PATH),
            "--standalone", "--master-contract", str(mc_tamp_path),
            "--out", str(tmp_path / "out_tamp_mc.json"),
        ],
        capture_output=True,
        text=True,
        env=_clean_env(),
        check=False,
    )
    assert p_tamp_mc.returncode != 0, "Verifier did not fail closed on tampered master contract"

    # (f2) Release-relative sibling manifest discovery (R2-17 / R4): copied contract WITHOUT sibling manifest MUST fail closed
    iso_dir = tmp_path / "isolated_contract_no_manifest"
    iso_dir.mkdir()
    iso_mc = iso_dir / "wave6_master_contract.json"
    iso_mc.write_bytes(MASTER_CONTRACT_PATH.read_bytes())
    p_no_sib = subprocess.run(
        [
            sys.executable, "-O", "-B", str(VERIFIER_PATH),
            "--standalone", "--contract", str(iso_mc),
            "--out", str(tmp_path / "out_no_sib.json"),
        ],
        capture_output=True,
        text=True,
        env=_clean_env(),
        check=False,
    )
    assert p_no_sib.returncode != 0, "Verifier silently fell back instead of requiring release-relative sibling manifest!"

    # Copying sibling manifest into iso_dir makes --contract succeed cleanly!
    (iso_dir / "wave6_canonical_arm_manifest.json").write_bytes(ARM_MANIFEST_PATH.read_bytes())
    p_with_sib = subprocess.run(
        [
            sys.executable, "-O", "-B", str(VERIFIER_PATH),
            "--standalone", "--contract", str(iso_mc),
            "--out", str(tmp_path / "out_with_sib.json"),
        ],
        capture_output=True,
        text=True,
        env=_clean_env(),
        check=False,
    )
    assert p_with_sib.returncode == 0, f"Release-relative --contract sibling discovery failed: {p_with_sib.stderr}"

    # (f3) Flattened release checkout discovery (Review Shared #4 / Audit F13):
    # Placing wave6_master_contract.json + wave6_canonical_arm_manifest.json under data/protocols/
    # (with NO ../shared/ directory) MUST pass default CLI --standalone --check-portable with ZERO explicit flags!
    flat_root = tmp_path / "flat_release_checkout"
    (flat_root / "scripts").mkdir(parents=True)
    (flat_root / "data" / "constructs").mkdir(parents=True)
    (flat_root / "data" / "extracted").mkdir(parents=True)
    (flat_root / "data" / "protocols").mkdir(parents=True)
    flat_verifier = flat_root / "scripts" / VERIFIER_PATH.name
    _copy_writable(VERIFIER_PATH, flat_verifier, mode=0o755)
    _copy_writable(FASTA_PATH, flat_root / "data" / "constructs" / FASTA_PATH.name)
    _copy_writable(RECEIPT_PATH, flat_root / "data" / "extracted" / RECEIPT_PATH.name)
    _copy_writable(MASTER_CONTRACT_PATH, flat_root / "data" / "protocols" / "wave6_master_contract.json")
    _copy_writable(ARM_MANIFEST_PATH, flat_root / "data" / "protocols" / "wave6_canonical_arm_manifest.json")
    p_flat_ok = subprocess.run(
        [sys.executable, "-O", "-B", str(flat_verifier), "--standalone", "--check-portable"],
        capture_output=True,
        text=True,
        env=_clean_env(),
        check=False,
    )
    assert p_flat_ok.returncode == 0, f"Flat data/protocols/ discovery failed: {p_flat_ok.stdout}\n{p_flat_ok.stderr}"
    # Removing the sibling arm manifest from data/protocols/ MUST fail closed!
    (flat_root / "data" / "protocols" / "wave6_canonical_arm_manifest.json").unlink()
    p_flat_miss = subprocess.run(
        [sys.executable, "-O", "-B", str(flat_verifier), "--standalone", "--check-portable"],
        capture_output=True,
        text=True,
        env=_clean_env(),
        check=False,
    )
    assert p_flat_miss.returncode != 0, "Flat data/protocols/ checkout without paired sibling manifest did not fail closed!"

    # (f4) Sub-display 1e-8 pp unrounded drift in master contract MUST fail closed!
    mod = _load_verifier()
    mc_drift = json.loads(MASTER_CONTRACT_PATH.read_text(encoding="utf-8"))
    mc_drift["reachable_scenarios"]["W6_C1_standalone_over_honest_L1"]["modular_exact"] += 1.0e-8
    with pytest.raises(RuntimeError, match="unrounded external contract parity drift"):
        mod.compute_part_f_portfolio_verification(mc_drift, None)

    # (g) Tampered wave6_canonical_arm_manifest.json MUST fail closed under -O -B
    am_tamp = json.loads(ARM_MANIFEST_PATH.read_text(encoding="utf-8"))
    am_tamp["arms"]["A"]["product_id"] = "TAMPERED_ARM_A"
    am_tamp_path = tmp_path / "tampered_arm_manifest.json"
    am_tamp_path.write_text(json.dumps(am_tamp, indent=2) + "\n", encoding="utf-8")
    p_tamp_am = subprocess.run(
        [
            sys.executable, "-O", "-B", str(VERIFIER_PATH),
            "--standalone", "--arm-manifest", str(am_tamp_path),
            "--out", str(tmp_path / "out_tamp_am.json"),
        ],
        capture_output=True,
        text=True,
        env=_clean_env(),
        check=False,
    )
    assert p_tamp_am.returncode != 0, "Verifier did not fail closed on tampered arm manifest"

    # (h) GY-027.1 guard: eval_5_or_6_arm_scenario MUST reject unhardened INC arm assigned home route R4
    mod = _load_verifier()
    five_arms = [(0.80, 0.60, 0.70, 0.70)] * 5
    with pytest.raises(RuntimeError, match="Home-route violation"):
        mod.eval_5_or_6_arm_scenario(
            five_arms,
            c4_r4=0.85,
            routes=("R4", "R2", "R1", "R3P", "R3P"),
            cell_classes=("INC", "INC", "INC", "STAGED_HARDENED", "STAGED_HARDENED"),
        )


def test_04a_repo_drift_detector_synthetic_fixtures_and_partial_dir_fail_closed(tmp_path: Path) -> None:
    """Split immutable historical-drift fixture test from live post-fold-in repo check."""
    mod = _load_verifier()
    am = json.loads(ARM_MANIFEST_PATH.read_text(encoding="utf-8"))

    # (1) Empty directory MUST FAIL CLOSED (never return repo_cross_checked=True!)
    empty_dir = tmp_path / "empty_repo"
    empty_dir.mkdir()
    with pytest.raises(RuntimeError, match="FAIL_CLOSED"):
        mod.verify_part_d_d1bk2_and_repo_hygiene(am, empty_dir)

    p_empty = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--repo-root", str(empty_dir), "--out", str(tmp_path / "e.json")],
        capture_output=True,
        text=True,
        env=_clean_env(),
        check=False,
    )
    assert p_empty.returncode != 0, "CLI accepted empty --repo-root instead of failing closed!"

    # (2) Partial directory (missing mandatory protocol & crosswalk files) MUST FAIL CLOSED
    partial_dir = tmp_path / "partial_repo"
    (partial_dir / "scripts").mkdir(parents=True)
    (partial_dir / "scripts" / "wetlab_contract.py").write_text("# clean\n", encoding="utf-8")
    with pytest.raises(RuntimeError, match="FAIL_CLOSED"):
        mod.verify_part_d_d1bk2_and_repo_hygiene(am, partial_dir)

    # (3) Synthetic historical v0.8.0 pre-fold-in fixture detects ALL 3 historical drift bugs
    hist_dir = tmp_path / "historical_v080_repo"
    (hist_dir / "scripts").mkdir(parents=True)
    (hist_dir / "data" / "protocols").mkdir(parents=True)
    (hist_dir / "data" / "extracted").mkdir(parents=True)
    (hist_dir / "scripts" / "wetlab_contract.py").write_text(
        'DECISION = "LOCK_RNLS_WT_AND_TXNIP_KO"\n', encoding="utf-8"
    )
    (hist_dir / "data" / "protocols" / "islet1_product_definitions_v0.8.0.json").write_text(
        json.dumps({
            "product_definitions": {
                "ISLET1_D1_AUTO_V2_L1A_CIITA_CD64T_IL1RN": {
                    "family": "A",
                    "K": 1,
                    "B": 2,
                    "donor_lineage": {"derivative_lineages": ["beta", "alpha", "delta"]},
                }
            }
        }),
        encoding="utf-8",
    )
    (hist_dir / "data" / "extracted" / "iip0042_master_multilayer_portfolio_crosswalk_v0.8.0.json").write_text(
        "{}\n", encoding="utf-8"
    )
    res_hist = mod.verify_part_d_d1bk2_and_repo_hygiene(am, hist_dir)["repo_and_blueprint_hygiene_remediation_spec"]["live_repo_drift_audit"]
    assert res_hist["repo_cross_checked"] is True
    assert res_hist["wetlab_contract_txnip_ko_bug_detected"] is True
    assert res_hist["d1b_v2_mislabeled_K1_B2_familyA_detected"] is True
    assert res_hist["d1b_v2_3lineage_vs_gy030_5lineage_detected"] is True
    assert len(res_hist["mandatory_files_verified"]) == 3

    # (4) Clean post-fold-in synthetic fixture reports ALL 3 drift flags False
    clean_dir = tmp_path / "post_foldin_clean_repo"
    (clean_dir / "scripts").mkdir(parents=True)
    (clean_dir / "data" / "protocols").mkdir(parents=True)
    (clean_dir / "data" / "extracted").mkdir(parents=True)
    (clean_dir / "scripts" / "wetlab_contract.py").write_text(
        'DECISION = "LOCK_RNLS_WT_TXNIP_WT_GY026_COMPLIANT"\n', encoding="utf-8"
    )
    (clean_dir / "data" / "protocols" / "islet1_product_definitions_v0.8.0.json").write_text(
        json.dumps({
            "product_definitions": {
                "ISLET1_D1_AUTO_V2_L1A_CIITA_CD64T_IL1RN": {
                    "family": "D",
                    "K": 4,
                    "B": 2,
                    "donor_lineage": {"derivative_lineages": ["beta", "alpha", "delta", "plvap_iec", "pericyte"]},
                }
            }
        }),
        encoding="utf-8",
    )
    (clean_dir / "data" / "extracted" / "iip0042_master_multilayer_portfolio_crosswalk_v0.8.0.json").write_text(
        "{}\n", encoding="utf-8"
    )
    res_clean = mod.verify_part_d_d1bk2_and_repo_hygiene(am, clean_dir)["repo_and_blueprint_hygiene_remediation_spec"]["live_repo_drift_audit"]
    assert res_clean["repo_cross_checked"] is True
    assert res_clean["wetlab_contract_txnip_ko_bug_detected"] is False
    assert res_clean["d1b_v2_mislabeled_K1_B2_familyA_detected"] is False
    assert res_clean["d1b_v2_3lineage_vs_gy030_5lineage_detected"] is False


def test_04b_live_openislet_repo_readonly_cross_verification(tmp_path: Path) -> None:
    """Live read-only verification against OpenIslet (works pre- or post-fold-in)."""
    if not OPENISLET_REPO.is_dir():
        pytest.skip("OpenIslet repo not present on host")
    out_tmp = tmp_path / "repo_xcheck_receipt.json"
    proc = subprocess.run(
        [sys.executable, "-O", "-B", str(VERIFIER_PATH), "--repo-root", str(OPENISLET_REPO), "--out", str(out_tmp)],
        capture_output=True,
        text=True,
        env=_clean_env(),
        check=False,
    )
    assert proc.returncode == 0, f"Repo cross-check failed: {proc.stdout}\n{proc.stderr}"
    data = json.loads(out_tmp.read_text(encoding="utf-8"))
    assert data["verification_mode"] == "REPO_CROSS_VERIFIED"
    drift = data["part_d_d1bk2_and_repo_hygiene"]["repo_and_blueprint_hygiene_remediation_spec"]["live_repo_drift_audit"]
    assert drift["repo_cross_checked"] is True
    assert len(drift["mandatory_files_verified"]) == 3
    for rel, digest in drift["mandatory_files_verified"].items():
        assert len(digest) == 64, f"Bad SHA-256 for {rel}"
    assert data["part_f_exact_2pow20_portfolio"]["repo_iip0042_cross_check_max_abs_err"] == 0.0


def test_05_disjoint_repeat_detector_unit_tests_and_exhaustive_fasta_hygiene() -> None:
    mod = _load_verifier()

    # --- Synthetic unit tests proving the Round-2 disjoint-before-extension fix ---
    a20 = "ACGTACCTGGAATCGGCTAT"  # 20 bp non-palindromic
    assert len(a20) == 20 and a20 != _rc(a20)

    # Direct repeat probes (tandem, tandem+tail, homopolymer run, spaced)
    dr_tandem = mod.find_disjoint_dr(a20 + a20, min_len=20)
    assert len(dr_tandem) >= 1 and dr_tandem[0]["length"] == 20
    assert dr_tandem[0]["pos1"] + dr_tandem[0]["length"] <= dr_tandem[0]["pos2"]

    dr_tail = mod.find_disjoint_dr(a20 + a20 + a20[:7], min_len=20)
    assert len(dr_tail) >= 1 and dr_tail[0]["length"] >= 20
    assert dr_tail[0]["pos1"] + dr_tail[0]["length"] <= dr_tail[0]["pos2"]

    dr_homo = mod.find_disjoint_dr("A" * 40, min_len=20)
    assert len(dr_homo) >= 1 and dr_homo[0]["length"] == 20
    assert dr_homo[0]["pos1"] + dr_homo[0]["length"] <= dr_homo[0]["pos2"]

    dr_spaced = mod.find_disjoint_dr(a20 + "CCCCC" + a20, min_len=20)
    assert len(dr_spaced) >= 1 and dr_spaced[0]["length"] == 20
    assert dr_spaced[0]["pos2"] - dr_spaced[0]["pos1"] == 25 and dr_spaced[0]["gap_bp"] == 5

    # Sub-threshold 19-mer tandem MUST return 0
    assert mod.find_disjoint_dr(a20[:19] + a20[:19], min_len=20) == []

    # Inverted repeat probes (perfect 40-bp palindrome, palindromic spacer, non-palindromic spacer)
    ir_pal = mod.find_disjoint_ir(a20 + _rc(a20), min_len=20)
    assert len(ir_pal) >= 1 and ir_pal[0]["length"] == 20
    assert ir_pal[0]["pos1"] + ir_pal[0]["length"] <= ir_pal[0]["pos2"]

    ir_pal_spacer = mod.find_disjoint_ir(a20 + "AT" + _rc(a20), min_len=20)
    assert len(ir_pal_spacer) >= 1 and ir_pal_spacer[0]["length"] == 21  # "AT" is self-complementary -> maximal 21-bp disjoint IR
    assert ir_pal_spacer[0]["pos1"] + ir_pal_spacer[0]["length"] <= ir_pal_spacer[0]["pos2"]

    ir_spaced = mod.find_disjoint_ir(a20 + "GGGGG" + _rc(a20), min_len=20)
    assert len(ir_spaced) >= 1 and ir_spaced[0]["length"] == 20
    assert ir_spaced[0]["spacer_bp"] == 5

    # Sub-threshold 19-bp IR MUST return 0
    assert mod.find_disjoint_ir(a20[:19] + "G" + _rc(a20[:19]), min_len=20) == []

    # --- Exhaustive brute-force 20-mer verification on ALL 17 staged DNA records in FASTA ---
    rec = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    pa = rec["part_a_authentic_sequences_and_dna_repairs"]
    assert FASTA_PATH.is_file()
    assert hashlib.sha256(FASTA_PATH.read_bytes()).hexdigest() == pa["fasta_sha256"]

    recs = mod.parse_fasta_text(FASTA_PATH.read_text(encoding="utf-8"))
    assert len(recs) == 26
    assert len(pa["fasta_26_record_provenance_manifest"]) == 26
    by_id = {hdr.split()[0]: (hdr, seq) for hdr, seq in recs}

    dna_count = 0
    aav6_count = 0
    for hdr, seq in recs:
        if "| DNA |" in hdr:
            dna_count += 1
            assert "T" * 20 not in seq, f"T20 found in {hdr}"
            seen_pos: dict[str, int] = {}
            for i in range(len(seq) - 19):
                kmer = seq[i : i + 20]
                if kmer in seen_pos and i - seen_pos[kmer] >= 20:
                    raise AssertionError(f"Brute-force found disjoint 20-mer DR in {hdr} at {seen_pos[kmer]} & {i}")
                rk = _rc(kmer)
                if rk in seen_pos and i - seen_pos[rk] >= 20:
                    raise AssertionError(f"Brute-force found disjoint 20-mer IR in {hdr} at {seen_pos[rk]} & {i}")
                if kmer not in seen_pos:
                    seen_pos[kmer] = i
            if "AAV6_pkg=" in hdr:
                aav6_count += 1
                assert len(seq) + 290 <= 4700, f"AAV6 arithmetic headroom > 4700 bp in {hdr}"
    assert dna_count == 17 and aav6_count >= 7

    # cHS4: exact contiguous ENA U78775.2:1-250(+), 0 unresolved flanks, FI VEZF1 reclassified UNQUALIFIED
    chs4_seq = by_id["V090_REG_CHS4_0C9_U78775_2_250bp"][1]
    assert len(chs4_seq) == 250 and "CCCCCCCCC" not in chs4_seq
    assert mod.audit_dna_hygiene(chs4_seq)["max_homopolymer_nt"] <= 6
    assert "CGCTAGGGGGC" in chs4_seq and "GGGACAGCCCGGGCACGGGGAAGGTGGCACGGG" in chs4_seq
    chs4_meta = pa["authentic_regulatory_modules"]["cHS4_0C9_U78775_2"]
    assert chs4_meta["unresolved_flanking_bases"] == 0
    assert chs4_meta["native_bases_matched"] == 246
    assert chs4_meta["footprint_i_vezf1_altered"] is True
    assert "UNQUALIFIED" in chs4_meta["functional_qualification_status"]
    assert chs4_meta["inherited_anti_silencing_credit_withdrawn"] is True
    assert "20062523" in chs4_meta["vezf1_primary_reference"]

    # EEF1A1: 230 bp, TATATAA motif, NO literal TATAAA hexamer!
    eef_seq = by_id["V090_REG_EEF1A1_CORE_GRCh38_230bp"][1]
    assert len(eef_seq) == 230 and mod.audit_dna_hygiene(eef_seq)["gc_global_pct"] == 60.0
    assert "TATATAA" in eef_seq and "TATAAA" not in eef_seq
    assert "TATATAA" in pa["authentic_regulatory_modules"]["EEF1A1_core_GRCh38_230bp"]["tata_motif_observed"]

    # CBX3: 700 bp vs 674 bp disclosure
    cbx3_seq = by_id["V090_REG_CBX3_A2UCOE_GRCh38_700bp"][1]
    assert len(cbx3_seq) == 700 and mod.audit_dna_hygiene(cbx3_seq)["max_homopolymer_nt"] <= 6
    assert "674" in pa["authentic_regulatory_modules"]["CBX3_A2UCOE_GRCh38_700bp"]["interval_vs_literature_disclosure"]

    # ARM5: BOTH full-donor (dynamically recomputed 400 -> 134 aa) and PD-L1 CDS (286 -> 19 aa) antisense ORFs reported
    r3 = pa["phase1a_repairs"]["repair_3_locus3_arm5_multimir_pdl1_syn6plus"]
    assert r3["before_full_arm5_antisense_orf_aa"] == 400
    assert r3["before_full_arm5_antisense_orf_dynamically_recomputed"] is True
    assert r3["after_full_arm5_antisense_orf_aa"] == 134
    assert r3["full_donor_passes_le_25aa_cap"] is False
    assert r3["before_pdl1_cds_antisense_orf_aa"] == 286
    assert r3["after_pdl1_cds_antisense_orf_aa"] == 19
    assert r3["pdl1_cds_segment_passes_le_25aa_cap"] is True
    assert r3["after_packaged_aav6_arithmetic_bp"] == 4538

    # Repair 2: 1 representative post-patch segment in FASTA; all 9/9 dynamically recomputed; 9 full donors pending fold-in
    r2 = pa["phase1a_repairs"]["repair_2_ubc_pa_t20_all_9_constructs"]
    assert r2["representative_post_patch_segments_in_fasta"] == 1
    assert r2["segment_digests_verified_count"] == 9
    assert r2["segment_digests_dynamically_recomputed_count"] == 9
    assert all(row["dynamically_recomputed"] is True and row["after_passes_synthetic_v090_gates"] is True for row in r2["constructs_verified"])
    assert "PENDING" in r2["full_9_post_patch_donors_status"].upper()

    # Protein sequence integrity (0 unpaired ECD Cys on BOTH leads + CD59; WT CAT & SERPINB9)
    pdg_prot = by_id["V090_PROT_TM_MINIFH_MONO_V2_PDGFRB_MATURE_438aa"][1]
    cd8_prot = by_id["V090_PROT_TM_MINIFH_MONO_V2_CD8A_MATURE_461aa"][1]
    cd59_prot = by_id["V090_PROT_CD59_MATURE_77aa"][1]
    cat_prot = by_id["V090_PROT_CATALASE_WT_527aa"][1]
    sb9_prot = by_id["V090_PROT_SERPINB9_WT_376aa"][1]
    assert len(pdg_prot) == 438 and pdg_prot.count("C") == 24
    assert len(cd8_prot) == 461 and cd8_prot[: 247 + 20 + 125 + 45].count("C") == 24
    assert len(cd59_prot) == 77 and cd59_prot.count("C") == 10
    assert len(cat_prot) == 527 and cat_prot[74] == "H" and cat_prot[147] == "N" and cat_prot[357] == "Y"
    assert len(sb9_prot) == 376 and sb9_prot[339] == "E" and sb9_prot[329:350] == "AAASSCFVVAECCMESGPRFC"


def test_06_dual_safecell_frechet_bounds_exact_clopper_pearson_pk_and_citations() -> None:
    mod = _load_verifier()
    r = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    pb = r["part_b_dual_safecell_escape_and_pk"]

    # Exact high-precision 75-digit Decimal Clopper-Pearson benchmarks (R2-02 + R4 Review C1 #1 / Audit F2)
    u_wund = mod.clopper_pearson_u95(0, 800_000_000, alpha=0.05)
    u_k0 = mod.clopper_pearson_u95(0, 100_000, alpha=0.05)
    u_k4 = mod.clopper_pearson_u95(4, 100_000, alpha=0.05)
    u_k5 = mod.clopper_pearson_u95(5, 100_000, alpha=0.05)
    u_k10 = mod.clopper_pearson_u95(10, 100_000, alpha=0.05)
    assert abs(u_wund - 3.74466533493123e-9) < 1e-17
    assert abs(u_k0 - (-math.expm1(math.log(0.05) / 100_000))) < 1e-17
    assert u_k4 <= 1.0e-4
    assert abs(u_k5 - 0.000105127451172471) < 1e-11 and u_k5 > 1.0e-4
    assert abs(u_k10 - 0.000169616287626368) < 1e-11 and u_k10 > 1.0e-4
    assert mod.clopper_pearson_u95(100, 100) == 1.0

    # Round-4 P0 high-n precision & strict monotonicity boundaries (Review C1 #1 / Audit F2)
    d_52 = mod.clopper_pearson_u95_decimal(99_983_552, 10**12, alpha=0.05)
    f_52 = mod.clopper_pearson_u95(99_983_552, 10**12, alpha=0.05)
    assert d_52 <= Decimal("1e-4") and f_52 <= 1.0e-4
    assert abs(f_52 - 9.999999992960521e-5) < 1e-15
    assert Decimal.from_float(f_52) >= d_52  # upward IEEE-754 rounding never understates!

    d_53 = mod.clopper_pearson_u95_decimal(99_983_553, 10**12, alpha=0.05)
    f_53 = mod.clopper_pearson_u95(99_983_553, 10**12, alpha=0.05)
    assert d_53 > Decimal("1e-4") and f_53 > 1.0e-4
    assert abs(f_53 - 1.0000000092968744e-4) < 1e-15
    assert Decimal.from_float(f_53) >= d_53

    d_1005m = mod.clopper_pearson_u95_decimal(100_000, 1_005_216_927, alpha=0.05)
    f_1005m = mod.clopper_pearson_u95(100_000, 1_005_216_927, alpha=0.05)
    assert d_1005m > Decimal("1e-4") and f_1005m > 1.0e-4
    assert abs(f_1005m - 1.0000000009521337e-4) < 1e-15
    assert Decimal.from_float(f_1005m) >= d_1005m

    # Strict adjacent monotonicity sweep around k~10^5 and k~10^8
    seq_1e5 = [mod.clopper_pearson_u95_decimal(k, 1_005_216_927, alpha=0.05) for k in range(99_996, 100_005)]
    assert all(seq_1e5[i] < seq_1e5[i + 1] for i in range(len(seq_1e5) - 1)), "Non-monotone U95 around k=1e5!"
    seq_1e8 = [mod.clopper_pearson_u95_decimal(k, 10**12, alpha=0.05) for k in range(99_983_549, 99_983_557)]
    assert all(seq_1e8[i] < seq_1e8[i + 1] for i in range(len(seq_1e8) - 1)), "Non-monotone U95 around k=1e8!"
    seq_1e8_f = [mod.clopper_pearson_u95(k, 10**12, alpha=0.05) for k in range(99_983_549, 99_983_557)]
    assert all(seq_1e8_f[i] < seq_1e8_f[i + 1] for i in range(len(seq_1e8_f) - 1)), "Non-monotone float U95 at n=1e12!"

    # Explicit domain rejection (n > 10^12, k > n, negative, non-int)
    for bad_k, bad_n in [(0, 0), (-1, 100), (101, 100), (0, 10**12 + 1)]:
        with pytest.raises((RuntimeError, ValueError)):
            mod.clopper_pearson_u95(bad_k, bad_n)

    # Independent direct binomial-CDF tail check P(X <= k | p = u95) == 0.05
    for k, n, u in [(0, 100_000, u_k0), (4, 100_000, u_k4), (5, 100_000, u_k5), (10, 100_000, u_k10)]:
        lp = math.log(u)
        lq = math.log1p(-u)
        tail = sum(
            math.exp(math.log(math.comb(n, i)) + (i * lp if i else 0.0) + (n - i) * lq)
            for i in range(k + 1)
        )
        assert abs(tail - 0.05) < 1e-11, f"Clopper-Pearson tail mismatch for k={k}, n={n}: {tail}"

    # Exact Frechet dependence bounds cleanly separated from independence 0.001 reference point (R2-20)
    dm = pb["dual_layer_mutation_escape_dependence_analysis"]
    assert dm["applicable_manifest_arms_only"] == ["Y", "Z"]
    assert set(dm["single_switch_arms_excluded_from_dual_claim"]) == {"A", "B", "X", "D"}
    assert dm["frechet_dependence_interval_joint_escape"] == [0.0, 1.0e-6]
    assert dm["independence_sensitivity_only_joint_escape"] == 1.0e-12
    assert dm["release_level_1e12_bound_withdrawn"] is True
    assert dm["empirical_1e16_claim_removed"] is True
    assert dm["expected_escapes_at_1e9_cells"]["frechet_full_interval"] == [0.0, 1000.0]
    assert dm["expected_escapes_at_1e9_cells"]["independence_reference_point_only"] == 0.001

    # Exact Wunderlich 0/0.8e9 one-sided 95% Clopper-Pearson binomial upper bound = 3.744665335e-9
    w = dm["wunderlich_2022_pmid35795779_exact_u95"]
    assert abs(w["exact_binomial_clopper_pearson_u95"] - 3.74466533493123e-9) < 1e-17
    assert w["exact_binomial_u95_scientific"] == "3.744665335e-09"
    assert w["one_sided_95pct_u95_scientific_3sf"] == "3.74e-09"

    # Citation accuracy: Yi 2000 (HAV IRES), 1NW9 (64 vs 159), Hu & Shi shared author, AP1903 11504275, GCV trough < IC90
    assert "HAV" in pb["yi_2000_ires_scope_correction"]
    p112 = pb["pmid_11242052_integrity_pairing"]
    assert p112["paired_caution_pmid"] == "23572523"
    assert "Yigong Shi" in p112["shared_author_and_construct_disclosure"]
    assert pb["pdb_1nw9_benchmark"]["ibm_4residue_motif_heavy_atom_contacts_le_4A"] == 64
    assert pb["pdb_1nw9_benchmark"]["full_cross_chain_heavy_atom_contacts_le_4A"] == 159
    assert pb["pdb_1nw9_benchmark"]["full_cross_chain_residue_pairs_le_4A"] == 52

    pk = pb["clinical_pk_clearance_audit"]
    assert "11504275" in pk["rimiducid_AP1903"]["reference_pmids"]
    assert "11508821" not in pk["rimiducid_AP1903"]["reference_pmids"]
    assert pk["rimiducid_AP1903"]["iuliucci_2001_multiphasic_human_pk_pct_of_peak"] == {
        "at_0p5h": 18.0, "at_2h": 7.0, "at_10h": 1.0
    }
    assert pk["ganciclovir_GCV"]["ctrough_uM"] == 3.0
    assert pk["ganciclovir_GCV"]["ctrough_below_upper_ic90_5uM"] is True
    assert pk["ganciclovir_GCV"]["ctrough_pct_of_upper_ic90_5uM"] == 60.0
    assert pb["protein_specs"]["hTMPK_F105Y_neoepitope_ban"]["mut_9mer"] == "RYAFSGVAY"
    assert all(d["packaged_aav6_arithmetic_bp"] <= 4700 for d in pb["essential_locus_aav6_donors_arithmetic_headroom"].values())


def test_07_complement_split_5locus_yv3_harboe_5o32_and_d1b_lean_k2() -> None:
    r = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    pc = r["part_c_minifh_complement_split_and_design_yv3"]
    pd = r["part_d_d1bk2_and_repo_hygiene"]

    assert pc["tm_minifh_mono_v2_pdgfrb_lead"]["expected_ecd_unpaired_cys"] == 0
    assert pc["tm_minifh_mono_v2_cd8a_comparator"]["expected_ecd_unpaired_cys"] == 0
    assert pc["cd59_terminal_mac_partner"]["expected_ecd_unpaired_cys"] == 0
    assert "PENDING" in pc["tm_minifh_mono_v2_pdgfrb_lead"]["disulfide_topology_status"].upper()
    assert "linker" in pc["pdb_structural_benchmarks"]["PDB_5O32"]["lys265_pdb_annotation"].lower()
    assert "FACTOR D" in pc["canonical_manifest_complement_alignment"]["harboe_2004_citation_scope_correction"].upper()

    yv3 = pc["design_y_v3_and_z_5locus_inventory"]
    assert yv3["knockin_locus_count"] == 4
    assert yv3["rnp_knockout_locus_count"] == 1
    assert yv3["total_edited_locus_count"] == 5
    assert "NON_SINGLE_AAV6" in yv3["delivery_category_and_deposition_status"]["chr15_b2m_7550bp"]
    assert "NON_SINGLE_AAV6" in yv3["delivery_category_and_deposition_status"]["chr13_clybl_5860bp"]
    assert yv3["total_pigk_gpi_load"] == 1
    assert yv3["rt2_gapdh_7p2kb_3utr_nmd_option_killed"] is True

    d1b = pd["d1b_lean_k2_architecture"]
    tm = d1b["truthful_registry_metadata"]
    assert tm["K"] == 2 and tm["B"] == 0 and tm["family"] == "D"
    assert tm["bank_origin"] == "autologous_hiPSC"
    assert tm["dual_switch_required_for_release"] is False
    assert tm["dual_switch_wetlab_qualified"] is False
    assert tm["gy030_required_release_lineages"] == ["alpha", "beta", "delta", "pericyte", "plvap_iec"]
    assert "ZERO inherited dual-escape scalar" in d1b["edit_1_safety"]
    assert d1b["edit_2_ctl_defense"]["packaged_aav6_arithmetic_bp"] <= 4700
    assert d1b["edit_2_ctl_defense"]["serpinb9_wt_intact"] is True
    assert d1b["edit_2_ctl_defense"]["pdl1_syn6plus_intact"] is True
    assert "3 identical-twin" in d1b["rt2_kill_rationale_for_k1"] and "2 functioning twin" in d1b["rt2_kill_rationale_for_k1"]
    assert pd["repo_and_blueprint_hygiene_remediation_spec"]["gy026_txnip_ko_removal"]["status"] == "PENDING_ATOMIC_FOLDIN_MIGRATION"


def test_08_manifest_driven_orthogonality_and_unrounded_master_contract_parity() -> None:
    r = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    ext = r["external_contracts_verification"]
    assert ext["arm_manifest_sha256"] == EXPECTED_ARM_MANIFEST_SHA256
    assert ext["arm_manifest_canonical_sha256"] == EXPECTED_ARM_MANIFEST_CANONICAL_SHA256
    assert ext["master_contract_file_sha256"] == EXPECTED_MASTER_CONTRACT_FILE_SHA256
    assert ext["master_contract_sha256"] == EXPECTED_MASTER_CONTRACT_SHA256
    assert ext["external_contracts_hash_verified"] is True
    assert ext["strict_invariants_verified"] is True
    assert ext["manifest_resolution_mode"] == "RELEASE_RELATIVE_PAIRED_SIBLING_NO_HARDCODED_FALLBACK"

    pe = r["part_e_honest_orthogonality_matrix"]
    abx = pe["incumbent_ABX_structural_jaccard_comparison"]
    assert pe["derived_strictly_from_canonical_manifest"] is True
    assert pe["zero_silent_exemptions_verified"] is True
    assert pe["zero_biologic_fake_token_excluded"] is True
    assert pe["design_a_zero_additional_biologics_beyond_v080_catalase_hydrogel"] is True
    assert pe["design_a_contains_preexisting_p04040_catalase_hydrogel"] is True
    assert pe["design_a_strictly_zero_protein_biologics"] is False
    assert "design_a_biologic_free_verified" not in pe
    assert "P04040" in pe["design_a_preexisting_catalase_hydrogel_exception"]
    assert "ISLET1_DESIGN_A_V080_REF" in pe["design_a_reference_vs_hygiene_candidate_policy"]
    assert "ISLET1_DESIGN_A_V090_TBP_CANDIDATE" in pe["design_a_reference_vs_hygiene_candidate_policy"]
    assert pe["shared_gp2_sorting_process_disclosed"] is True
    assert pe["gy027_1_r4_compatibility_verified"] is True
    assert pe["gy030_5lineage_all_6_arms_verified"] is True
    assert isinstance(pe["token_equality_semantics"], dict)
    assert "physical_identity_mode" in pe["token_equality_semantics"]
    assert "functional_family_mode" in pe["token_equality_semantics"]
    assert "NOT an empirical estimator" in pe["epistemic_scope_statement"]
    assert abx["wave5_h2_comp_h3_mean"] == 0.7185
    assert abx["wave6_canonical_intrinsic_h2_comp_h3_mean"] == 0.3152
    assert abs(abx["wave6_canonical_intrinsic_h2_comp_h3_mean_exact"] - 0.3151515151515151) < 1e-15
    assert abx["wave6_canonical_intrinsic_h2_comp_h3_physical_identity_mean"] == 0.2727
    assert abx["relative_reduction_intrinsic_pct"] == 56.14
    assert abx["wave6_canonical_h2_comp_h3_plus_opt_mean"] == 0.3181
    assert abx["wave6_canonical_h2_comp_h3_plus_opt_physical_identity_mean"] == 0.2917
    assert abx["relative_reduction_with_opt_pct"] == 55.73
    assert abx["wave6_canonical_full_8axis_a_v090_tbp_candidate_mean"] == 0.4754
    assert abx["wave6_canonical_full_8axis_a_v090_tbp_candidate_with_shared_gp2_mean"] == 0.4935
    # Both physical-identity (Review C1 #3) AND functional-family Reference A v0.8.0 metrics explicitly verified!
    assert abx["wave6_canonical_full_8axis_a_v080_ref_physical_identity_mean"] == 0.395
    assert abs(abx["wave6_canonical_full_8axis_a_v080_ref_physical_identity_mean_exact"] - 0.3950191570881226) < 1e-12
    assert abx["wave6_canonical_full_8axis_a_v080_ref_physical_identity_with_shared_gp2_mean"] == 0.4147
    assert abs(abx["wave6_canonical_full_8axis_a_v080_ref_physical_identity_with_shared_gp2_mean_exact"] - 0.41469534050179213) < 1e-12
    assert abx["wave6_canonical_full_8axis_a_v080_ref_functional_family_mean"] == 0.4103
    assert abx["wave6_canonical_full_8axis_a_v080_ref_functional_family_with_shared_gp2_mean"] == 0.4297

    # Distinct v0.8.0 ARM1B physical token on ISLET1_DESIGN_A_V080_REF vs v0.9.0 ARM5 repair candidate token
    assert "H3:CXCL10_SERPINB9_P2A_PDL1_v080_ARM1B_ref" in pe["arm_token_sets_canonical_a_v080_ref_physical_identity_with_gp2"]["A"]
    assert "H3:CXCL10_SERPINB9_PDL1_SYN6plus_ARM5_v090" not in pe["arm_token_sets_canonical_a_v080_ref_physical_identity_with_gp2"]["A"]
    assert "H3:CXCL10_SERPINB9_PDL1_SYN6plus_ARM5_v090" in pe["arm_token_sets_canonical_a_v090_tbp_candidate"]["A"]

    # Verify zero fake "zero biologic" token in any canonical arm token bag
    for bag_key in (
        "arm_token_sets_canonical_a_v080_ref_physical_identity_with_gp2",
        "arm_token_sets_canonical_a_v080_ref_functional_family_with_gp2",
        "arm_token_sets_canonical_a_v090_tbp_candidate",
    ):
        for arm_id, toks in pe[bag_key].items():
            assert not any("zero_biologic" in t.lower() or "zero biologic" in t.lower() for t in toks), (
                f"Fake zero-biologic token leaked in {bag_key}[{arm_id}]: {toks}"
            )

    # Exact unrounded (<1e-12) AND 4-dp (==0.0) master contract parity across ALL 9 C1/6-Arm cells
    pf = r["part_f_exact_2pow20_portfolio"]
    sc = pf["scenarios"]
    assert pf["exact_unrounded_parity_max_abs_err"] < 1.0e-12
    assert pf["display_4dp_parity_max_abs_err"] == 0.0
    assert pf["h1_allo_locked_pct"] == 88.0
    assert sc["L0_core_3arm"]["modular_pct"] == 54.1163
    assert sc["L1_shipped_IIP0035_phi0"]["modular_pct"] == 61.5921
    assert sc["L1_honest_monoculture_phi_inc_0.50"]["modular_pct"] == 59.2944
    assert sc["Sens_C1_marginals_only_at_phi_inc_0.50"]["modular_pct"] == 60.3000
    assert sc["Sens_C1_marginals_only_at_phi_inc_0.75"]["modular_pct"] == 59.3226
    assert sc["W6_C1_standalone_over_honest_L1"]["modular_pct"] == 61.2934
    assert sc["Wave6_6Arm_Central_EnSC_H1_88_LOCKED"]["modular_pct"] == 71.7864
    assert sc["Sens_6Arm_Central_at_phi_inc_0.50"]["modular_pct"] == 71.2377

    # Direct unrounded (<1e-12) + 4-dp verification against shared wave6_master_contract.json
    mc = json.loads(MASTER_CONTRACT_PATH.read_text(encoding="utf-8"))
    for key in (
        "L0_core_3arm",
        "L1_shipped_IIP0035_phi0",
        "Wave5_L3B_audited_caveated",
        "L1_honest_monoculture_phi_inc_0.50",
        "W6_C1_standalone_over_honest_L1",
        "Wave6_6Arm_Central_EnSC_H1_88_LOCKED",
    ):
        ref = mc["reachable_scenarios"][key]
        assert abs(sc[key]["modular_exact"] - ref["modular_exact"]) < 1.0e-12, f"Unrounded modular drift on {key}"
        assert abs(sc[key]["locked_exact"] - ref["locked_exact"]) < 1.0e-12, f"Unrounded locked drift on {key}"
        assert abs(sc[key]["ceiling_exact"] - ref["ceiling_exact"]) < 1.0e-12, f"Unrounded ceiling drift on {key}"
        assert sc[key]["modular_pct"] == ref["modular_pct"], f"Display modular mismatch on {key}"
    for key in (
        "Sens_C1_marginals_only_at_phi_inc_0.50",
        "Sens_C1_marginals_only_at_phi_inc_0.75",
        "Sens_6Arm_Central_at_phi_inc_0.50",
    ):
        ref = mc["mandatory_audit_sensitivities"][key]
        assert abs(sc[key]["modular_exact"] - ref["modular_exact"]) < 1.0e-12
        assert sc[key]["modular_pct"] == ref["modular_pct"]


def test_09_gate32_round4_archive_isolation_clopper_pearson_g32_04_and_r2_18_probes(tmp_path: Path) -> None:
    mod = _load_verifier()
    r = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    st = r["part_g_gate32_executable_adjudicator_self_tests"]
    assert st["all_passed"] is True and st["passed_cases"] == st["total_cases"] == 115
    assert st["synthetic_fixtures_authorized_promotion_count"] == 0

    # Non-dict payload -> FAIL + valid v2_round5_unified 14-field receipt
    bad = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality("not-a-dict")
    assert bad["verdict"] == "FAIL" and bad["decision"] == "FAIL" and bad["promotion_authorized"] is False
    assert bad["authority_scope"] == "REJECTED_OR_HELD" and bad["bank_qualified"] is False
    assert "NON_DICT_PAYLOAD" in bad["reasons"]

    # 1. HARD SYNTHETIC FIXTURE ISOLATION: ALL 6 positive synthetic arms MUST return SYNTHETIC_SELF_TEST_PASS & promotion_authorized=False!
    for arm_id in ("A", "B", "X", "Y", "D", "Z"):
        fx, store = mod.make_valid_gate32_bundle(arm_id, evidence_tier="SYNTHETIC_FIXTURE")
        res = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(fx, trusted_evidence_store=store)
        assert res["decision"] == "SYNTHETIC_SELF_TEST_PASS" and res["verdict"] == "SYNTHETIC_SELF_TEST_PASS", f"Arm {arm_id}: {res}"
        assert res["promotion_authorized"] is False and res["bank_qualified"] is False, f"SYNTHETIC_FIXTURE leaked auth on arm {arm_id}!"
        assert res["authority_scope"] == "SYNTHETIC_SELF_TEST"
        rec_v1 = res["upstream_lot_evidence_record_v1"]
        assert rec_v1["schema_revision"] == "v2_round5_unified"
        assert all(f in rec_v1 for f in mod.UPSTREAM_RECEIPT_SCHEMA_V1_REQUIRED_FIELDS)
        assert rec_v1["decision"] == "SYNTHETIC_SELF_TEST_PASS" and rec_v1["promotion_authorized"] is False
        assert rec_v1["bank_qualified"] is False and rec_v1["authority_scope"] == "SYNTHETIC_SELF_TEST"
        assert rec_v1["canonical_arm_manifest_sha256"] == EXPECTED_ARM_MANIFEST_SHA256
        assert rec_v1["construct_manifest_sha256"] != EXPECTED_ARM_MANIFEST_SHA256
        assert mod.compute_canonical_record_sha256(rec_v1) == rec_v1["archive_sha256"]

    # 2. AUTHENTICATED ARCHIVED WETLAB positive path (in-memory dict store & on-disk Path store) -> PASS & promotion_authorized=True!
    for arm_id in ("A", "B", "X", "Y", "D", "Z"):
        wl_pl, wl_store = mod.make_valid_gate32_bundle(arm_id, evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")
        res = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(wl_pl, trusted_evidence_store=wl_store)
        assert res["decision"] == "PASS" and res["promotion_authorized"] is True and res["bank_qualified"] is True, f"Valid wetlab arm {arm_id} failed: {res}"
        assert res["authority_scope"] == "CLINICAL_LOT_RELEASE"
        rec_v1 = res["upstream_lot_evidence_record_v1"]
        assert rec_v1["schema_revision"] == "v2_round5_unified"
        assert all(f in rec_v1 for f in mod.UPSTREAM_RECEIPT_SCHEMA_V1_REQUIRED_FIELDS)
        assert rec_v1["gate_source"] == "GATE-34" and rec_v1["gate_role"] == "W6_HYGIENE_DUAL_FAILSAFE"
        assert rec_v1["evidence_tier"] == "AUTHENTICATED_ARCHIVED_WETLAB"
        assert rec_v1["decision"] == "PASS" and rec_v1["authority_scope"] == "CLINICAL_LOT_RELEASE"
        assert rec_v1["bank_qualified"] is True and rec_v1["promotion_authorized"] is True
        assert rec_v1["canonical_arm_manifest_sha256"] == EXPECTED_ARM_MANIFEST_SHA256
        assert rec_v1["construct_manifest_sha256"] != EXPECTED_ARM_MANIFEST_SHA256
        assert rec_v1["archive_sha256"] != mod.ZERO_SHA256
        assert rec_v1["prerequisite_archive_sha256s"] == {
            "GATE-0V": wl_pl["gate0v_5lineage_record"]["archive_sha256"],
            "GATE-5": wl_pl["gate5_panlineage_clonogenic_record"]["archive_sha256"],
        }
        assert rec_v1["dual_switch_lot_qualified"] is (arm_id in ("Y", "Z"))
        assert rec_v1["dual_switch_qualified"] is (arm_id in ("Y", "Z"))
        if arm_id == "Z":
            assert rec_v1["bank_origin"] == "allogeneic_EnSC"
        assert mod.compute_canonical_record_sha256(rec_v1) == rec_v1["archive_sha256"]
        # Without trusted_evidence_store -> HOLD & promotion_authorized=False!
        res_nostore = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(wl_pl, trusted_evidence_store=None)
        assert res_nostore["decision"] == "HOLD" and res_nostore["promotion_authorized"] is False

    # Verify Path-backed trusted_evidence_store resolution
    store_dir = tmp_path / "trusted_archive"
    store_dir.mkdir()
    wl_y, wl_y_store = mod.make_valid_gate32_bundle("Y", evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")
    for sha_k, arch_obj in wl_y_store.items():
        (store_dir / f"{sha_k}.json").write_text(json.dumps(arch_obj, indent=2) + "\n", encoding="utf-8")
    res_path = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(wl_y, trusted_evidence_store=store_dir)
    assert res_path["decision"] == "PASS" and res_path["promotion_authorized"] is True

    # 3. Caller-supplied tampered arm_manifest dict MUST return structured FAIL (R2-01 / Review P0-1)
    tampered_am = json.loads(ARM_MANIFEST_PATH.read_text(encoding="utf-8"))
    tampered_am["arms"]["D"]["product_id"] = "SPOOFED_D_PRODUCT"
    res_tamp_am = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(wl_y, arm_manifest=tampered_am, trusted_evidence_store=wl_y_store)
    assert res_tamp_am["decision"] == "FAIL" and res_tamp_am["promotion_authorized"] is False
    assert "FAIL_CALLER_SUPPLIED_ARM_MANIFEST_HASH_MISMATCH" in res_tamp_am["reasons"]

    # 4. Placeholder all-zero digests, tampered archive digest, inline spoofing, cross-lot, cross-product, wrong bank_origin
    wl_d, wl_d_store = mod.make_valid_gate32_bundle("D", evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")
    for zero_probe_mut in [
        lambda p: p.__setitem__("construct_manifest_sha256", mod.ZERO_SHA256),
        lambda p: p["gate0v_5lineage_record"].__setitem__("archive_sha256", mod.ZERO_SHA256),
        lambda p: p["gate5_panlineage_clonogenic_record"].__setitem__("archive_sha256", mod.ZERO_SHA256),
    ]:
        zp = copy.deepcopy(wl_d)
        zero_probe_mut(zp)
        zres = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(zp, trusted_evidence_store=wl_d_store)
        assert zres["decision"] == "FAIL" and zres["promotion_authorized"] is False

    # Tampered archived record inside trusted store -> FAIL
    tamp_store = copy.deepcopy(wl_d_store)
    g5_sha = wl_d["gate5_panlineage_clonogenic_record"]["archive_sha256"]
    tamp_store[g5_sha]["survivor_count_k"] = 1  # Mutates content without matching archive_sha256!
    res_tamp_arch = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(wl_d, trusted_evidence_store=tamp_store)
    assert res_tamp_arch["decision"] == "FAIL" and res_tamp_arch["promotion_authorized"] is False
    assert "FAIL_GATE5_CLONOGENIC_RECORD_ARCHIVED_DIGEST_TAMPER_OR_MISMATCH" in res_tamp_arch["reasons"]

    # Allogeneic bank on autologous D -> FAIL; allogeneic_hiPSC or legacy passage enum on Z -> FAIL
    d_allo = copy.deepcopy(wl_d)
    d_allo["bank_origin"] = "allogeneic_hiPSC"
    res_d_allo = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(d_allo, trusted_evidence_store=wl_d_store)
    assert res_d_allo["decision"] == "FAIL" and res_d_allo["promotion_authorized"] is False
    assert "FAIL_BANK_ORIGIN_ARM_MANIFEST_MISMATCH" in res_d_allo["reasons"]

    wl_z, wl_z_store = mod.make_valid_gate32_bundle("Z", evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")
    for bad_z_origin in ("allogeneic_hiPSC", "allogeneic_EnSC_single_pass_le_P20"):
        z_bad_bank = copy.deepcopy(wl_z)
        z_bad_bank["bank_origin"] = bad_z_origin
        res_z_bad = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(z_bad_bank, trusted_evidence_store=wl_z_store)
        assert res_z_bad["decision"] == "FAIL" and res_z_bad["promotion_authorized"] is False

    # 5. Exact Clopper-Pearson U95 enforcement: k=10/100k, k=5/100k, and understated U95 MUST FAIL (ZERO 1% fudge!)
    for k_bad, u_sub in [(10, 1.0e-4), (5, 1.0e-4), (0, 2.98e-5), (4, 9.10e-5)]:
        p_g5 = copy.deepcopy(wl_y)
        s_g5 = copy.deepcopy(wl_y_store)
        rec = dict(p_g5["gate5_panlineage_clonogenic_record"])
        rec["tested_cells_n"] = 100_000
        rec["clonogenic_fraction_f"] = 1.0
        rec["spike_in_detection_efficiency_eta"] = 1.0
        rec["effective_clonogenic_trials_n_eff"] = 100_000
        rec["survivor_count_k"] = k_bad
        rec["u95_exact"] = u_sub
        sealed = mod.seal_upstream_evidence_record_v1(rec)
        p_g5["gate5_panlineage_clonogenic_record"] = sealed
        s_g5[sealed["archive_sha256"]] = sealed
        rg5 = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_g5, trusted_evidence_store=s_g5)
        assert rg5["decision"] == "FAIL" and rg5["promotion_authorized"] is False, f"Gate 5 k={k_bad} u={u_sub} leaked: {rg5}"

        p_hk = copy.deepcopy(wl_y)
        p_hk["functional_assays"]["hypoxic_kill_and_cleavage"]["cells_assayed"] = 100_000
        p_hk["functional_assays"]["hypoxic_kill_and_cleavage"]["survivors_observed"] = k_bad
        p_hk["functional_assays"]["hypoxic_kill_and_cleavage"]["hypoxic_escape_u95"] = u_sub
        rhk = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_hk, trusted_evidence_store=wl_y_store)
        assert rhk["decision"] == "FAIL" and rhk["promotion_authorized"] is False, f"Hypoxia k={k_bad} u={u_sub} leaked: {rhk}"

    # 6. Construct-bound cHS4 FI VEZF1 barrier check (bare caller boolean MUST NOT clear hold!)
    c_hold_p, c_hold_s = mod.make_valid_gate32_bundle("Y", evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB", include_chs4_fi=True, include_chs4_barrier_pass=False)
    c_hold_p["chs4_variant_barrier_assay_passed"] = True  # Bare boolean ignored!
    rc_hold = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(c_hold_p, trusted_evidence_store=c_hold_s)
    assert rc_hold["decision"] == "HOLD" and rc_hold["promotion_authorized"] is False
    c_pass_p, c_pass_s = mod.make_valid_gate32_bundle("Y", evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB", include_chs4_fi=True, include_chs4_barrier_pass=True)
    rc_pass = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(c_pass_p, trusted_evidence_store=c_pass_s)
    assert rc_pass["decision"] == "PASS" and rc_pass["promotion_authorized"] is True

    # 7. Side-contract enforcement: hypoxia_o2_pct=2.0 -> FAIL; AAV homogeneity 94.9% -> FAIL; D1b G32-04 missing/failing -> HOLD / STAGE_LIMITED_PASS / FAIL
    p_o2 = copy.deepcopy(wl_d)
    p_o2["functional_assays"]["hypoxic_kill_and_cleavage"]["hypoxia_o2_pct"] = 2.0
    assert mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_o2, trusted_evidence_store=wl_d_store)["decision"] == "FAIL"

    p_o2_leg = copy.deepcopy(wl_d)
    del p_o2_leg["functional_assays"]["hypoxic_kill_and_cleavage"]["hypoxia_o2_pct"]
    p_o2_leg["functional_assays"]["hypoxic_kill_and_cleavage"]["oxygen_pct"] = 2.0
    assert mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_o2_leg, trusted_evidence_store=wl_d_store)["decision"] == "FAIL"

    p_hom = copy.deepcopy(wl_y)
    p_hom["functional_assays"]["aav_vector_homogeneity"]["intact_itr_to_itr_homogeneity_pct"] = 94.9
    assert mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_hom, trusted_evidence_store=wl_y_store)["decision"] == "FAIL"

    p_d_part, s_d_part = _reseal_func_assays(
        mod, wl_d, wl_d_store, lambda fa_d: fa_d.pop("d1b_g32_04_autologous_cohort", None)
    )
    r_d_hold = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_d_part, trusted_evidence_store=s_d_part)
    assert r_d_hold["decision"] == "HOLD" and r_d_hold["promotion_authorized"] is False
    p_d_part["evaluation_scope"] = "STAGE0_ONLY_NO_CLINICAL_PROMOTION"
    r_d_stg = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_d_part, trusted_evidence_store=s_d_part)
    assert r_d_stg["decision"] == "STAGE_LIMITED_PASS" and r_d_stg["promotion_authorized"] is False

    for bad_key, bad_val in [
        ("d1b_t1d_donor_count", 9),
        ("d1b_ah81_hlac07_donor_count", 2),
        ("d1b_differentiation_release_yield_pct", 79.0),
        ("d1b_ah81_edit_exclusion_pct", 1.0),
        ("d1b_manufacturing_duration_weeks", 20.5),
        ("d1b_bcor_tp53_chr6p21_sv_count", 1),
        ("d1b_ryafsgvay_neoepitope_count", 1),
        ("d1b_autologous_cd8_coculture_beta_lysis_pct", 15.1),
    ]:
        p_g32 = copy.deepcopy(wl_d)
        p_g32["functional_assays"]["d1b_g32_04_autologous_cohort"][bad_key] = bad_val
        r_g32 = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_g32, trusted_evidence_store=wl_d_store)
        assert r_g32["decision"] == "FAIL" and r_g32["promotion_authorized"] is False, f"G32-04 {bad_key}={bad_val} did not FAIL"

    # 8. R2-18 Regression Tests: unhashable list/dict IDs & 10**400 / 10**600 huge integers MUST NEVER raise TypeError or OverflowError!
    for id_field in (
        "arm_id", "product_id", "lot_id", "bank_id", "bank_origin",
        "evidence_tier", "submission_type", "evaluation_scope",
        "pan_lineage_switch_locus", "complement_protection_mode",
        "construct_manifest_sha256", "canonical_arm_manifest_sha256",
    ):
        for unhash in (["Y"], {"k": "v"}, 10**600):
            p_unh = copy.deepcopy(wl_y)
            p_unh[id_field] = unhash
            ru = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_unh, trusted_evidence_store=wl_y_store)
            assert ru["decision"] == "FAIL" and ru["promotion_authorized"] is False, f"Unhashable {id_field}={unhash!r} did not return clean FAIL"

    for huge_val in (10**400, 10**600, -(10**600)):
        for num_field in (
            "max_single_aav6_packaged_bp", "synthetic_payload_max_homopolymer_nt",
            "synthetic_payload_max_gc100_pct", "synthetic_payload_max_gc50_pct",
            "modeled_phi_inc", "ecd_unpaired_cysteine_count",
        ):
            p_ov = copy.deepcopy(wl_y)
            p_ov[num_field] = huge_val
            ro = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_ov, trusted_evidence_store=wl_y_store)
            assert ro["decision"] == "FAIL" and ro["promotion_authorized"] is False, f"Overflow {num_field}={huge_val} did not FAIL"

        p_ov_hk = copy.deepcopy(wl_y)
        p_ov_hk["functional_assays"]["hypoxic_kill_and_cleavage"]["hypoxia_o2_pct"] = huge_val
        p_ov_hk["functional_assays"]["hypoxic_kill_and_cleavage"]["cells_assayed"] = huge_val
        p_ov_hk["functional_assays"]["aav_vector_homogeneity"]["intact_itr_to_itr_homogeneity_pct"] = huge_val
        ro2 = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_ov_hk, trusted_evidence_store=wl_y_store)
        assert ro2["decision"] == "FAIL" and ro2["promotion_authorized"] is False

    # 9. EXHAUSTIVE missing top-level & nested sub-key torture test on AUTHENTICATED_ARCHIVED_WETLAB bundles (Y, D, A)
    for arm_id in ("Y", "D", "A"):
        base, base_store = mod.make_valid_gate32_bundle(arm_id, evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")
        for key in list(base.keys()):
            if key == "evaluation_scope":
                continue  # optional with safe default FULL_CLINICAL_PROMOTION
            probe = copy.deepcopy(base)
            del probe[key]
            res = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(probe, trusted_evidence_store=base_store)
            assert res["promotion_authorized"] is False, f"Arm {arm_id} omitting {key!r} leaked promotion_authorized=True!"
            assert res["decision"] in ("HOLD", "FAIL"), f"Arm {arm_id} omitting {key!r} returned {res['decision']}"
        for group_name, group_dict in base["functional_assays"].items():
            probe_grp = copy.deepcopy(base)
            del probe_grp["functional_assays"][group_name]
            res_grp = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(probe_grp, trusted_evidence_store=base_store)
            assert res_grp["promotion_authorized"] is False and res_grp["decision"] in ("HOLD", "FAIL")
            for subkey in list(group_dict.keys()):
                probe = copy.deepcopy(base)
                del probe["functional_assays"][group_name][subkey]
                res = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(probe, trusted_evidence_store=base_store)
                assert res["promotion_authorized"] is False and res["decision"] in ("HOLD", "FAIL"), (
                    f"Arm {arm_id} omitting functional_assays.{group_name}.{subkey} leaked PASS!"
                )

    # Strict bool type enforcement: string "false"/"true" and int 0/1 MUST NEVER PASS
    for bool_field, wrong_val in [
        ("txnip_ko_present", "false"),
        ("txnip_ko_present", 0),
        ("design_a_strict_zero_drug", "true"),
        ("design_a_strict_zero_drug", 1),
        ("authentic_genomic_provenance_only", "true"),
        ("authentic_genomic_provenance_only", 1),
        ("pmid_11242052_paired_with_23572523", "true"),
        ("orthogonality_zero_silent_exemptions", 1),
        ("dual_layer_escape_claim_present", "false"),
    ]:
        probe = copy.deepcopy(wl_y)
        probe[bool_field] = wrong_val
        res = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(probe, trusted_evidence_store=wl_y_store)
        assert res["promotion_authorized"] is False and res["decision"] == "FAIL", (
            f"Non-bool {bool_field}={wrong_val!r} was not rejected as FAIL: {res}"
        )

    # Strict JSON parser checks
    with pytest.raises(ValueError, match="Duplicate JSON key"):
        mod.load_strict_json_text('{"a": 1, "a": 2}', "dup_test")
    with pytest.raises(ValueError, match="Non-finite JSON constant"):
        mod.load_strict_json_text('{"x": Infinity}', "inf_test")


def test_09b_round4_decimal_clopper_pearson_boundary_gate32_end_to_end() -> None:
    """Round-4/14 P0: Acute 10^12 Clopper-Pearson U95<=1e-4 boundaries on hypoxic/normoxic & strict k==0 OQ-012 on Gate 5."""
    mod = _load_verifier()
    wl_y, wl_y_store = mod.make_valid_gate32_bundle("Y", evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")

    # (a) Acute hypoxic+normoxic k=99_983_552, n=10^12 -> exact U95 = 9.999999992960521e-5 <= 1e-4 -> PASS!
    #     (with Gate 5 holding valid live Blueprint Section 7 OQ-012 k=0, n_eff=400M!)
    u_52 = mod.clopper_pearson_u95(99_983_552, 10**12, alpha=0.05)
    p_pass = copy.deepcopy(wl_y)
    s_pass = copy.deepcopy(wl_y_store)
    p_pass, s_pass = _reseal_func_assays(
        mod,
        p_pass,
        s_pass,
        lambda fa_d: (
            fa_d["hypoxic_kill_and_cleavage"].update({
                "cells_assayed": 10**12,
                "survivors_observed": 99_983_552,
                "hypoxic_escape_u95": u_52,
            }),
            fa_d["hypoxic_kill_and_cleavage"]["matched_normoxic_comparator"].update({
                "cells_assayed": 10**12,
                "survivors_observed": 99_983_552,
                "normoxic_escape_u95": u_52,
            }),
        ),
    )
    r_pass = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_pass, trusted_evidence_store=s_pass)
    assert r_pass["decision"] == "PASS" and r_pass["promotion_authorized"] is True, f"k=99_983_552/1e12 false fail: {r_pass}"

    # (b) k=99_983_553, n=10^12 AND k=100_000, n=1_005_216_927 MUST FAIL on Gate 5 (OQ-012 k>=1), hypoxic, and normoxic paths!
    for k_fail, n_fail in [(99_983_553, 10**12), (100_000, 1_005_216_927)]:
        # Gate 5 (nonzero survivors ALWAYS FAIL under live Blueprint Section 7 OQ-012!)
        p_g5 = copy.deepcopy(wl_y)
        s_g5 = copy.deepcopy(wl_y_store)
        g5 = dict(p_g5["gate5_panlineage_clonogenic_record"])
        g5["tested_cells_n"] = n_fail
        g5["clonogenic_fraction_f"] = 1.0
        g5["spike_in_detection_efficiency_eta"] = 1.0
        g5["effective_clonogenic_trials_n_eff"] = n_fail
        g5["survivor_count_k"] = k_fail
        g5["u95_exact"] = 9.9999999e-5
        g5s = mod.seal_upstream_evidence_record_v1(g5)
        p_g5["gate5_panlineage_clonogenic_record"] = g5s
        s_g5[g5s["archive_sha256"]] = g5s
        rg5 = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_g5, trusted_evidence_store=s_g5)
        assert rg5["decision"] == "FAIL" and rg5["promotion_authorized"] is False
        assert "FAIL_GATE5_OQ012_NONZERO_SURVIVOR_OR_U95_GT_1E8" in rg5["reasons"]

        # Hypoxic
        p_hk = copy.deepcopy(wl_y)
        p_hk["functional_assays"]["hypoxic_kill_and_cleavage"]["cells_assayed"] = n_fail
        p_hk["functional_assays"]["hypoxic_kill_and_cleavage"]["survivors_observed"] = k_fail
        p_hk["functional_assays"]["hypoxic_kill_and_cleavage"]["hypoxic_escape_u95"] = 9.9999999e-5
        rhk = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_hk, trusted_evidence_store=wl_y_store)
        assert rhk["decision"] == "FAIL" and rhk["promotion_authorized"] is False
        assert "FAIL_HYPOXIC_EXACT_CLOPPER_PEARSON_U95_EXCEEDS_1E_MINUS_4" in rhk["reasons"]

        # Normoxic
        p_nc = copy.deepcopy(wl_y)
        p_nc["functional_assays"]["hypoxic_kill_and_cleavage"]["matched_normoxic_comparator"]["cells_assayed"] = n_fail
        p_nc["functional_assays"]["hypoxic_kill_and_cleavage"]["matched_normoxic_comparator"]["survivors_observed"] = k_fail
        p_nc["functional_assays"]["hypoxic_kill_and_cleavage"]["matched_normoxic_comparator"]["normoxic_escape_u95"] = 9.9999999e-5
        rnc = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_nc, trusted_evidence_store=wl_y_store)
        assert rnc["decision"] == "FAIL" and rnc["promotion_authorized"] is False
        assert "FAIL_NORMOXIC_EXACT_CLOPPER_PEARSON_U95_EXCEEDS_1E_MINUS_4" in rnc["reasons"]

    # (c) Domain ceiling n = 10^12 + 1 cleanly rejected as FAIL
    p_dom = copy.deepcopy(wl_y)
    s_dom = copy.deepcopy(wl_y_store)
    g5_dom = dict(p_dom["gate5_panlineage_clonogenic_record"])
    g5_dom["tested_cells_n"] = 10**12 + 1
    g5_dom["survivor_count_k"] = 0
    g5_dom_s = mod.seal_upstream_evidence_record_v1(g5_dom)
    p_dom["gate5_panlineage_clonogenic_record"] = g5_dom_s
    s_dom[g5_dom_s["archive_sha256"]] = g5_dom_s
    r_dom = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_dom, trusted_evidence_store=s_dom)
    assert r_dom["decision"] == "FAIL" and r_dom["promotion_authorized"] is False


def test_09c_round4_gate0v_bank_vs_clinical_scope_separation_and_cross_scope() -> None:
    """Round-4 P0 (Audit F1 C1): Bank-only Gate 0V NEVER authorizes clinical promotion; cross-scope auto/allo FAILS."""
    mod = _load_verifier()

    # 1. All 5 allogeneic arms with bank-only Gate 0V decisions -> STAGE_LIMITED_BANK_QUALIFIED (NEVER PASS!)
    for arm_id in ("A", "B", "X", "Y", "Z"):
        for bank_dec in ("PASS_WHOLEGRAFT_BANK_QUALIFICATION", "PASS_COMPOSITE_BANK_QUALIFICATION"):
            pl, st = mod.make_valid_gate32_bundle(arm_id, evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")
            g0v = dict(pl["gate0v_5lineage_record"])
            g0v["decision"] = bank_dec
            g0v["authority_scope"] = "BANK_QUALIFICATION_ONLY"
            g0v["bank_qualified"] = True
            g0v["promotion_authorized"] = False
            g0v_s = mod.seal_upstream_evidence_record_v1(g0v)
            pl["gate0v_5lineage_record"] = g0v_s
            st[g0v_s["archive_sha256"]] = g0v_s
            res = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl, trusted_evidence_store=st)
            assert res["decision"] == "STAGE_LIMITED_BANK_QUALIFIED", f"Arm {arm_id} {bank_dec}: {res}"
            assert res["authority_scope"] == "BANK_QUALIFICATION_ONLY"
            assert res["bank_qualified"] is True
            assert res["promotion_authorized"] is False
            rec_v1 = res["upstream_lot_evidence_record_v1"]
            assert rec_v1["decision"] == "STAGE_LIMITED_BANK_QUALIFIED"
            assert rec_v1["authority_scope"] == "BANK_QUALIFICATION_ONLY"
            assert rec_v1["bank_qualified"] is True and rec_v1["promotion_authorized"] is False

    # 2. Bank-only Gate 0V forging promotion_authorized=True MUST FAIL!
    pl_forge, st_forge = mod.make_valid_gate32_bundle("Y", evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")
    g0v_f = dict(pl_forge["gate0v_5lineage_record"])
    g0v_f["decision"] = "PASS_WHOLEGRAFT_BANK_QUALIFICATION"
    g0v_f["authority_scope"] = "BANK_QUALIFICATION_ONLY"
    g0v_f["bank_qualified"] = True
    g0v_f["promotion_authorized"] = True
    g0v_fs = mod.seal_upstream_evidence_record_v1(g0v_f)
    pl_forge["gate0v_5lineage_record"] = g0v_fs
    st_forge[g0v_fs["archive_sha256"]] = g0v_fs
    r_forge = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl_forge, trusted_evidence_store=st_forge)
    assert r_forge["decision"] == "FAIL" and r_forge["promotion_authorized"] is False

    # 3. Cross-scope: allogeneic clinical Gate 0V on autologous D MUST FAIL; autologous on A/B/X/Y/Z MUST FAIL!
    pl_d, st_d = mod.make_valid_gate32_bundle("D", evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")
    g0v_d = dict(pl_d["gate0v_5lineage_record"])
    g0v_d["decision"] = "PASS_WHOLEGRAFT_LOT_RELEASE_SURROGATE"
    g0v_ds = mod.seal_upstream_evidence_record_v1(g0v_d)
    pl_d["gate0v_5lineage_record"] = g0v_ds
    st_d[g0v_ds["archive_sha256"]] = g0v_ds
    r_d_cross = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl_d, trusted_evidence_store=st_d)
    assert r_d_cross["decision"] == "FAIL" and r_d_cross["promotion_authorized"] is False
    assert "FAIL_GATE0V_CROSS_SCOPE_ALLOGENEIC_DECISION_ON_AUTOLOGOUS_ARM" in r_d_cross["reasons"]

    for arm_id in ("A", "B", "X", "Y", "Z"):
        pl_a, st_a = mod.make_valid_gate32_bundle(arm_id, evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")
        g0v_a = dict(pl_a["gate0v_5lineage_record"])
        g0v_a["decision"] = "PASS_WHOLEGRAFT_AUTOLOGOUS_PROCESS_QUAL"
        g0v_as = mod.seal_upstream_evidence_record_v1(g0v_a)
        pl_a["gate0v_5lineage_record"] = g0v_as
        st_a[g0v_as["archive_sha256"]] = g0v_as
        r_a_cross = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl_a, trusted_evidence_store=st_a)
        assert r_a_cross["decision"] == "FAIL" and r_a_cross["promotion_authorized"] is False
        assert "FAIL_GATE0V_CROSS_SCOPE_AUTOLOGOUS_DECISION_ON_ALLOGENEIC_ARM" in r_a_cross["reasons"]

    # 4. Conflating construct_manifest_sha256 with canonical_arm_manifest_sha256 MUST FAIL!
    pl_conf, st_conf = mod.make_valid_gate32_bundle("Y", evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")
    pl_conf["construct_manifest_sha256"] = EXPECTED_ARM_MANIFEST_SHA256
    r_conf = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl_conf, trusted_evidence_store=st_conf)
    assert r_conf["decision"] == "FAIL" and r_conf["promotion_authorized"] is False
    assert "FAIL_CONSTRUCT_MANIFEST_SHA256_CONFLATED_WITH_ARM_MANIFEST_SHA256" in r_conf["reasons"]


def test_09d_round4_three_way_h2h_comparators_and_chs4_construct_digest_binding() -> None:
    """Round-4 P0 (Review C1 #2 / Audit F2): All 3 governed H2H comparators (incl. D315A) across all 6 arms & cHS4 construct-ID digest binding."""
    mod = _load_verifier()

    # 1. Dropping ANY of the 3 governed benchmark comparator arms (including D315A) MUST FAIL on ALL 6 arms!
    for arm_id in ("A", "B", "X", "Y", "D", "Z"):
        pl, st = mod.make_valid_gate32_bundle(arm_id, evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")
        for drop_arm in ("TBP_iCasp9_D315A", "TBP_iCasp9_WT", "ACTB_iCasp8"):
            p_drop = copy.deepcopy(pl)
            s_drop = copy.deepcopy(st)
            h2h = p_drop["functional_assays"]["head_to_head_switch_comparator"] if "head_to_head_switch_comparator" in p_drop["functional_assays"] else p_drop["functional_assays"]["hypoxic_kill_and_cleavage"]["head_to_head_switch_comparator"]
            h2h["comparator_arms_benchmarked"] = [a for a in h2h["comparator_arms_benchmarked"] if a != drop_arm]
            h2h["per_arm_observations"].pop(drop_arm, None)
            arch = dict(h2h["archived_benchmark_record"])
            arch["comparator_arms_benchmarked"] = list(h2h["comparator_arms_benchmarked"])
            arch["per_arm_observations"] = copy.deepcopy(h2h["per_arm_observations"])
            arch_s = mod.seal_upstream_evidence_record_v1(arch)
            h2h["archived_benchmark_record"] = arch_s
            s_drop[arch_s["archive_sha256"]] = arch_s
            res_drop = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_drop, trusted_evidence_store=s_drop)
            assert res_drop["decision"] == "FAIL" and res_drop["promotion_authorized"] is False, (
                f"Arm {arm_id} dropping {drop_arm} did not FAIL: {res_drop}"
            )
            assert "FAIL_HEAD_TO_HEAD_COMPARATOR_INCOMPLETE_GOVERNED_3WAY_SET" in res_drop["reasons"]

        # Mismatched run_id on D315A observation MUST FAIL
        p_run = copy.deepcopy(pl)
        s_run = copy.deepcopy(st)
        h2h_r = p_run["functional_assays"]["hypoxic_kill_and_cleavage"]["head_to_head_switch_comparator"]
        h2h_r["per_arm_observations"]["TBP_iCasp9_D315A"]["run_id"] = "RUN_DIFFERENT_999"
        arch_r = dict(h2h_r["archived_benchmark_record"])
        arch_r["per_arm_observations"] = copy.deepcopy(h2h_r["per_arm_observations"])
        arch_rs = mod.seal_upstream_evidence_record_v1(arch_r)
        h2h_r["archived_benchmark_record"] = arch_rs
        s_run[arch_rs["archive_sha256"]] = arch_rs
        res_run = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_run, trusted_evidence_store=s_run)
        assert res_run["decision"] == "FAIL" and res_run["promotion_authorized"] is False
        assert "FAIL_HEAD_TO_HEAD_RUN_ID_MISMATCH_TBP_ICASP9_D315A" in res_run["reasons"]

        # Missing archived_benchmark_record MUST HOLD/FAIL
        p_noarch = copy.deepcopy(pl)
        del p_noarch["functional_assays"]["hypoxic_kill_and_cleavage"]["head_to_head_switch_comparator"]["archived_benchmark_record"]
        res_noarch = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_noarch, trusted_evidence_store=st)
        assert res_noarch["decision"] in ("HOLD", "FAIL") and res_noarch["promotion_authorized"] is False

    # 2. Barrier assay construct-ID digest binding: tested_construct_id mapped to non-cHS4 digest MUST FAIL!
    c_p, c_s = mod.make_valid_gate32_bundle("Y", evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB", include_chs4_fi=True, include_chs4_barrier_pass=True)
    # (a) Valid cHS4 barrier passes
    assert mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(c_p, trusted_evidence_store=c_s)["decision"] == "PASS"

    # (b) Point tested_construct_id at another construct in construct_manifest_record (whose digest != cHS4 0C9)
    c_wrong_id = copy.deepcopy(c_p)
    s_wrong_id = copy.deepcopy(c_s)
    b_rec = dict(c_wrong_id["chs4_barrier_assay_record"])
    b_rec["tested_construct_id"] = "V090_SAFECELL_TBP_CHR6_3UTR_IRES_ICASP9_WT_3380bp"
    b_rec_s = mod.seal_upstream_evidence_record_v1(b_rec)
    c_wrong_id["chs4_barrier_assay_record"] = b_rec_s
    s_wrong_id[b_rec_s["archive_sha256"]] = b_rec_s
    r_wid = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(c_wrong_id, trusted_evidence_store=s_wrong_id)
    assert r_wid["decision"] == "FAIL" and r_wid["promotion_authorized"] is False
    assert "FAIL_CHS4_BARRIER_ASSAY_CONSTRUCT_ID_REGISTERED_DIGEST_MISMATCH" in r_wid["reasons"]

    # (c) Mismatched tested_construct_sha256 MUST FAIL
    c_wrong_sha = copy.deepcopy(c_p)
    s_wrong_sha = copy.deepcopy(c_s)
    b_rec2 = dict(c_wrong_sha["chs4_barrier_assay_record"])
    b_rec2["tested_construct_sha256"] = "a" * 64
    b_rec2_s = mod.seal_upstream_evidence_record_v1(b_rec2)
    c_wrong_sha["chs4_barrier_assay_record"] = b_rec2_s
    s_wrong_sha[b_rec2_s["archive_sha256"]] = b_rec2_s
    r_wsha = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(c_wrong_sha, trusted_evidence_store=s_wrong_sha)
    assert r_wsha["decision"] == "FAIL" and r_wsha["promotion_authorized"] is False
    assert "FAIL_CHS4_BARRIER_ASSAY_CONSTRUCT_SHA256_MISMATCH" in r_wsha["reasons"]


def test_09e_round5_switch_registry_locus_active_comparator_and_dual_switch_closures() -> None:
    """Round-5 P0 (Review #1): Active switch, locus, & dual-switch component resolution from verified lot construct registry."""
    mod = _load_verifier()

    # 1. On A, B, Y, Z: archived TBP_iCasp9_WT observation fails (10/100k, 1x cleavage); swapping caller active-switch declaration MUST STILL FAIL!
    for arm_id in ("A", "B", "Y", "Z"):
        pl, st = mod.make_valid_gate32_bundle(arm_id, evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")
        h2h = pl["functional_assays"]["hypoxic_kill_and_cleavage"]["head_to_head_switch_comparator"]
        bad_wt = {
            "run_id": h2h["run_id"],
            "lot_id": h2h["lot_id"],
            "hypoxia_o2_pct": 1.0,
            "cells_assayed": 100_000,
            "survivors_observed": 10,
            "escape_u95": 0.00017,
            "caspase_cleavage_fold_vs_vehicle": 1.0,
        }
        h2h["per_arm_observations"]["TBP_iCasp9_WT"] = dict(bad_wt)
        arch = copy.deepcopy(h2h["archived_benchmark_record"])
        arch["per_arm_observations"]["TBP_iCasp9_WT"] = dict(bad_wt)
        arch_s = mod.seal_upstream_evidence_record_v1(arch)
        h2h["archived_benchmark_record"] = arch_s
        st[arch_s["archive_sha256"]] = arch_s

        # Caller flips uses_icasp9_d315a=True + active_switch="TBP_iCasp9_D315A" while construct registry stays WT
        pl_swap_d315a = copy.deepcopy(pl)
        pl_swap_d315a["uses_icasp9_d315a"] = True
        pl_swap_d315a["active_switch"] = "TBP_iCasp9_D315A"
        r_swap = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl_swap_d315a, trusted_evidence_store=st)
        assert r_swap["decision"] == "FAIL" and r_swap["promotion_authorized"] is False, f"Arm {arm_id} swap leaked: {r_swap}"
        assert "FAIL_HEAD_TO_HEAD_CANDIDATE_SWITCH_U95_EXCEEDS_1E_MINUS_4" in r_swap["reasons"]
        assert "FAIL_HEAD_TO_HEAD_CANDIDATE_SWITCH_CLEAVAGE_LT_5X" in r_swap["reasons"]
        assert "FAIL_CALLER_D315A_CONTRADICTS_CONSTRUCT_SWITCH_REGISTRY" in r_swap["reasons"]

        # On Arm A, swapping to uses_icasp8=True + ACTB_CHR7_3UTR_IRES MUST ALSO FAIL!
        if arm_id == "A":
            pl_swap_c8 = copy.deepcopy(pl)
            pl_swap_c8["uses_icasp8"] = True
            pl_swap_c8["pan_lineage_switch_locus"] = "ACTB_CHR7_3UTR_IRES"
            pl_swap_c8["active_switch"] = "ACTB_iCasp8"
            r_c8 = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl_swap_c8, trusted_evidence_store=st)
            assert r_c8["decision"] == "FAIL" and r_c8["promotion_authorized"] is False
            assert "FAIL_PAN_LINEAGE_LOCUS_ARM_MANIFEST_MISMATCH" in r_c8["reasons"]
            assert "FAIL_HEAD_TO_HEAD_CANDIDATE_SWITCH_U95_EXCEEDS_1E_MINUS_4" in r_c8["reasons"]

    # 2. Arm A product_id <-> locus binding: V080_REF rejects chr6:TBP_iCasp9; V090_TBP_CANDIDATE rejects chr19:AAVS1_iCasp9!
    pl_a, st_a = mod.make_valid_gate32_bundle("A", evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")
    p_a_v080 = copy.deepcopy(pl_a)
    s_a_v080 = copy.deepcopy(st_a)
    p_a_v080["product_id"] = "ISLET1_DESIGN_A_V080_REF"
    cm_v080 = copy.deepcopy(p_a_v080["construct_manifest_record"])
    cm_v080["product_id"] = "ISLET1_DESIGN_A_V080_REF"
    cm_v080_s = mod.seal_upstream_evidence_record_v1(cm_v080)
    p_a_v080["construct_manifest_record"] = cm_v080_s
    s_a_v080[cm_v080_s["archive_sha256"]] = cm_v080_s
    r_v080 = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_a_v080, trusted_evidence_store=s_a_v080)
    assert r_v080["decision"] == "FAIL" and r_v080["promotion_authorized"] is False
    assert "FAIL_CONSTRUCT_PRIMARY_SWITCH_LOCUS_PRODUCT_MISMATCH" in r_v080["reasons"]
    assert "FAIL_CONSTRUCT_PRIMARY_SWITCH_ID_PRODUCT_MISMATCH" in r_v080["reasons"]

    p_a_aavs1 = copy.deepcopy(pl_a)
    s_a_aavs1 = copy.deepcopy(st_a)
    cm_aavs1 = copy.deepcopy(p_a_aavs1["construct_manifest_record"])
    cm_aavs1["switch_registry_by_id"]["TBP::iCasp9"]["locus"] = "chr19:AAVS1_iCasp9"
    cm_aavs1_s = mod.seal_upstream_evidence_record_v1(cm_aavs1)
    p_a_aavs1["construct_manifest_record"] = cm_aavs1_s
    s_a_aavs1[cm_aavs1_s["archive_sha256"]] = cm_aavs1_s
    r_aavs1 = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(p_a_aavs1, trusted_evidence_store=s_a_aavs1)
    assert r_aavs1["decision"] == "FAIL" and r_aavs1["promotion_authorized"] is False
    assert "FAIL_CONSTRUCT_PRIMARY_SWITCH_LOCUS_PRODUCT_MISMATCH" in r_aavs1["reasons"]

    # 3. Lot construct registry containing ONLY a non-switch item MUST FAIL on ALL 6 arms!
    for arm_id in ("A", "B", "X", "Y", "D", "Z"):
        pl, st = mod.make_valid_gate32_bundle(arm_id, evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")
        cm = copy.deepcopy(pl["construct_manifest_record"])
        nonsw_sha = mod.sha256_str(f"SEQ:NON_SWITCH_ONLY:{arm_id}")
        cm["construct_ids"] = ["V090_NON_SWITCH_REPORTER_ONLY"]
        cm["sequence_sha256_by_construct_id"] = {"V090_NON_SWITCH_REPORTER_ONLY": nonsw_sha}
        cm["switch_registry_by_id"] = {
            "NON_SWITCH_ITEM": {"locus": "chr1:SAFE_NONE", "sequence_sha256": nonsw_sha, "role": "primary"}
        }
        cm_s = mod.seal_upstream_evidence_record_v1(cm)
        pl["construct_manifest_record"] = cm_s
        st[cm_s["archive_sha256"]] = cm_s
        r_ns = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl, trusted_evidence_store=st)
        assert r_ns["decision"] == "FAIL" and r_ns["promotion_authorized"] is False, f"Arm {arm_id} non-switch registry leaked: {r_ns}"
        assert r_ns["upstream_lot_evidence_record_v1"]["dual_switch_lot_qualified"] is False

    # 4. Dual-switch arms Y/Z require BOTH primary + secondary switch in construct registry AND passing archived GCV assay!
    for arm_id in ("Y", "Z"):
        pl, st = mod.make_valid_gate32_bundle(arm_id, evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")
        # 4a. Remove secondary switch from switch_registry_by_id -> FAIL & dual_switch_lot_qualified=False
        pl_nosec = copy.deepcopy(pl)
        st_nosec = copy.deepcopy(st)
        cm_ns = copy.deepcopy(pl_nosec["construct_manifest_record"])
        cm_ns["switch_registry_by_id"].pop("B2M-/-_CDK1::HSV-TK", None)
        cm_ns_s = mod.seal_upstream_evidence_record_v1(cm_ns)
        pl_nosec["construct_manifest_record"] = cm_ns_s
        st_nosec[cm_ns_s["archive_sha256"]] = cm_ns_s
        r_ns = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl_nosec, trusted_evidence_store=st_nosec)
        assert r_ns["decision"] == "FAIL" and r_ns["promotion_authorized"] is False
        assert r_ns["upstream_lot_evidence_record_v1"]["dual_switch_lot_qualified"] is False
        assert "FAIL_DUAL_SWITCH_ARM_MISSING_SECONDARY_SWITCH_IN_REGISTRY" in r_ns["reasons"]

        # 4b. Secondary CDK1::HSV-TK GCV assay fails U95 (10/100k) -> FAIL & dual_switch_lot_qualified=False
        pl_badsec, st_badsec = _reseal_func_assays(
            mod, pl, st,
            lambda fa_d: fa_d["secondary_switch_cdk1_hsv_tk_assay"].update({
                "dividing_survivors_observed": 10,
                "dividing_escape_u95": 0.00017,
            }),
        )
        r_bs = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl_badsec, trusted_evidence_store=st_badsec)
        assert r_bs["decision"] == "FAIL" and r_bs["promotion_authorized"] is False
        assert r_bs["upstream_lot_evidence_record_v1"]["dual_switch_lot_qualified"] is False
        assert "FAIL_SECONDARY_SWITCH_ASSAY_U95_EXCEEDS_1E_MINUS_4" in r_bs["reasons"]


def test_09f_round5_supporting_archive_scope_coherence_and_adverse_producer_flags() -> None:
    """Round-5 P0 (Review #2 / Audit R4-01): Supporting archive scope coherence & contradictory producer physical-qualification flags."""
    mod = _load_verifier()
    pl_base, st_base = mod.make_valid_gate32_bundle(
        "Y", evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB", include_chs4_fi=True, include_chs4_barrier_pass=True
    )

    # 1. Supporting archives (construct, H2H benchmark, cHS4 barrier, current functional assays) carrying
    #    REJECTED_OR_HELD, BANK_QUALIFICATION_ONLY, STAGE_LIMITED_SORT_ONLY, COMPONENT_SORT_QUALIFICATION_ONLY, or WAVE7_RESERVE_ONLY MUST NEVER promote!
    for bad_scope in ("REJECTED_OR_HELD", "BANK_QUALIFICATION_ONLY", "STAGE_LIMITED_SORT_ONLY", "COMPONENT_SORT_QUALIFICATION_ONLY", "WAVE7_RESERVE_ONLY"):
        for rec_key in ("construct_manifest_record", "chs4_barrier_assay_record", "current_functional_assays_record"):
            pl = copy.deepcopy(pl_base)
            st = copy.deepcopy(st_base)
            rec = copy.deepcopy(pl[rec_key])
            rec["authority_scope"] = bad_scope
            rec_s = mod.seal_upstream_evidence_record_v1(rec)
            pl[rec_key] = rec_s
            st[rec_s["archive_sha256"]] = rec_s
            res = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl, trusted_evidence_store=st)
            assert res["decision"] == "FAIL" and res["promotion_authorized"] is False, (
                f"{rec_key} with authority_scope={bad_scope} promoted: {res}"
            )

        # H2H benchmark record inside functional_assays
        pl_h = copy.deepcopy(pl_base)
        st_h = copy.deepcopy(st_base)
        h2h = pl_h["functional_assays"]["hypoxic_kill_and_cleavage"]["head_to_head_switch_comparator"]
        hrec = copy.deepcopy(h2h["archived_benchmark_record"])
        hrec["authority_scope"] = bad_scope
        hrec_s = mod.seal_upstream_evidence_record_v1(hrec)
        h2h["archived_benchmark_record"] = hrec_s
        st_h[hrec_s["archive_sha256"]] = hrec_s
        res_h = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl_h, trusted_evidence_store=st_h)
        assert res_h["decision"] == "FAIL" and res_h["promotion_authorized"] is False, (
            f"H2H benchmark with authority_scope={bad_scope} promoted: {res_h}"
        )

    # 2. Contradictory adverse producer physical-qualification flags on Gate 0V, Gate 5, & supporting archives -> immediate FAIL!
    adverse_flags = [
        {"physical_qualification_complete": False},
        {"release_authorizing": False},
        {"modeled_qualification_only": True},
        {"qualification_scope": "CONDITIONAL_ON_MODELED_ASSUMPTIONS_PENDING_PHYSICAL_QUALIFICATION"},
    ]
    for rec_key in ("gate0v_5lineage_record", "gate5_panlineage_clonogenic_record", "construct_manifest_record", "current_functional_assays_record"):
        for flag_mut in adverse_flags:
            pl = copy.deepcopy(pl_base)
            st = copy.deepcopy(st_base)
            rec = copy.deepcopy(pl[rec_key])
            rec.update(flag_mut)
            rec_s = mod.seal_upstream_evidence_record_v1(rec)
            pl[rec_key] = rec_s
            st[rec_s["archive_sha256"]] = rec_s
            res = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl, trusted_evidence_store=st)
            assert res["decision"] == "FAIL" and res["promotion_authorized"] is False, (
                f"{rec_key} with adverse flag {flag_mut} did not FAIL: {res}"
            )

    # 3. Properly paired bank-only Gate 0V STILL returns STAGE_LIMITED_BANK_QUALIFIED (bank_qualified=True, promotion_authorized=False) on ALL 6 arms!
    for arm_id in ("A", "B", "X", "Y", "D", "Z"):
        pl_b, st_b = mod.make_valid_gate32_bundle(arm_id, evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB", gate0v_scope="BANK_QUALIFICATION_ONLY")
        r_b = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl_b, trusted_evidence_store=st_b)
        assert r_b["decision"] == "STAGE_LIMITED_BANK_QUALIFIED", f"Arm {arm_id} bank-only failed: {r_b}"
        assert r_b["authority_scope"] == "BANK_QUALIFICATION_ONLY"
        assert r_b["bank_qualified"] is True and r_b["promotion_authorized"] is False


def test_09g_round5_functional_assays_archive_prereq_digests_aliases_and_comparator_guards(tmp_path: Path) -> None:
    """Round-5 P0/P1/P2 (Audit R4-01, R4-15; Review #3, #5, #10): GATE-32-FUNCTIONAL verification, prereq digests, alias consistency, & comparator type guards."""
    mod = _load_verifier()

    # 1. Replacing all 6 inline functional-assay evidence_ref strings with an unresolved string MUST FAIL & set all_required_archives_verified=False on ALL 6 arms!
    for arm_id in ("A", "B", "X", "Y", "D", "Z"):
        pl, st = mod.make_valid_gate32_bundle(arm_id, evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")
        for _k, sec in pl["functional_assays"].items():
            if isinstance(sec, dict) and "evidence_ref" in sec:
                sec["evidence_ref"] = "UNRESOLVED_STRING_999"
        res = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl, trusted_evidence_store=st)
        assert res["decision"] == "FAIL" and res["promotion_authorized"] is False, f"Arm {arm_id} unresolved refs passed: {res}"
        assert res["all_required_archives_verified"] is False
        assert "FAIL_CURRENT_FUNCTIONAL_ASSAYS_PARENT_VS_ARCHIVE_MISMATCH" in res["reasons"]

    # 2. Adverse archived GATE-32-FUNCTIONAL values vs passing parent MUST FAIL & set all_required_archives_verified=False!
    pl_y, st_y = mod.make_valid_gate32_bundle("Y", evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")
    for label, mut_fn in [
        ("hypoxic_k10", lambda fa: fa["hypoxic_kill_and_cleavage"].update({"survivors_observed": 10, "hypoxic_escape_u95": 0.00017})),
        ("normoxic_k10", lambda fa: fa["hypoxic_kill_and_cleavage"]["matched_normoxic_comparator"].update({"survivors_observed": 10, "normoxic_escape_u95": 0.00017})),
        ("cytokine_false", lambda fa: fa["hypoxic_kill_and_cleavage"].update({"cytokine_stress_panel_applied": False})),
        ("pyroptosis_high", lambda fa: fa["pyroptosis_and_cflip_clearance"].update({"il1beta_gsdmd_fold_vs_ctrl": 3.5})),
        ("aav_hom_low", lambda fa: fa["aav_vector_homogeneity"].update({"intact_itr_to_itr_homogeneity_pct": 89.0})),
        ("lcms_false", lambda fa: fa["complement_expression_and_topology"].update({"disulfide_connectivity_lcms_verified": False})),
    ]:
        pl = copy.deepcopy(pl_y)
        st = copy.deepcopy(st_y)
        frec = copy.deepcopy(pl["current_functional_assays_record"])
        mut_fn(frec["functional_assays"])
        frec_s = mod.seal_upstream_evidence_record_v1(frec)
        pl["current_functional_assays_record"] = frec_s
        st[frec_s["archive_sha256"]] = frec_s
        r_adv = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl, trusted_evidence_store=st)
        assert r_adv["decision"] == "FAIL" and r_adv["promotion_authorized"] is False, f"{label} leaked: {r_adv}"
        assert r_adv["all_required_archives_verified"] is False
        assert "FAIL_CURRENT_FUNCTIONAL_ASSAYS_PARENT_VS_ARCHIVE_MISMATCH" in r_adv["reasons"]

    # 3. Two distinct qualifying live OQ-012 Gate 5 archives for the SAME lot MUST emit DISTINCT Gate 34 archive_sha256 digests with exact prerequisite_archive_sha256s!
    r_g5_a = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl_y, trusted_evidence_store=st_y)
    assert r_g5_a["decision"] == "PASS" and r_g5_a["promotion_authorized"] is True
    pl_y2 = copy.deepcopy(pl_y)
    st_y2 = copy.deepcopy(st_y)
    g5_alt = copy.deepcopy(pl_y2["gate5_panlineage_clonogenic_record"])
    g5_alt["survivor_count_k"] = 0
    g5_alt["tested_cells_n"] = 1_200_000_000
    g5_alt["clonogenic_fraction_f"] = 0.50
    g5_alt["spike_in_detection_efficiency_eta"] = 0.80
    g5_alt["effective_clonogenic_trials_n_eff"] = 480_000_000
    g5_alt["u95_exact"] = mod.math.nextafter(mod.clopper_pearson_u95(0, 1_200_000_000) / 0.4, mod.math.inf)
    g5_alt_s = mod.seal_upstream_evidence_record_v1(g5_alt)
    pl_y2["gate5_panlineage_clonogenic_record"] = g5_alt_s
    st_y2[g5_alt_s["archive_sha256"]] = g5_alt_s
    r_g5_b = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl_y2, trusted_evidence_store=st_y2)
    assert r_g5_b["decision"] == "PASS" and r_g5_b["promotion_authorized"] is True
    rec_a = r_g5_a["upstream_lot_evidence_record_v1"]
    rec_b = r_g5_b["upstream_lot_evidence_record_v1"]
    assert rec_a["gate_source"] == "GATE-34" and rec_a["gate_role"] == "W6_HYGIENE_DUAL_FAILSAFE"
    assert rec_a["archive_sha256"] != rec_b["archive_sha256"], "Distinct Gate 5 archives yielded identical Gate 34 archive_sha256!"
    assert rec_a["prerequisite_archive_sha256s"]["GATE-5"] == pl_y["gate5_panlineage_clonogenic_record"]["archive_sha256"]
    assert rec_b["prerequisite_archive_sha256s"]["GATE-5"] == g5_alt_s["archive_sha256"]
    assert rec_a["prerequisite_archive_sha256s"]["GATE-0V"] == pl_y["gate0v_5lineage_record"]["archive_sha256"]

    # 4. Trusted store lookup: record_id-only works, consistent dual-keyed works, conflicting dual-keyed aliases MUST FAIL CLOSED!
    pl_z, st_z = mod.make_valid_gate32_bundle("Z", evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")
    st_z_by_id = {v["record_id"]: copy.deepcopy(v) for v in st_z.values()}
    r_id_only = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl_z, trusted_evidence_store=st_z_by_id)
    assert r_id_only["decision"] == "PASS" and r_id_only["promotion_authorized"] is True

    st_z_dual_ok = dict(copy.deepcopy(st_z))
    st_z_dual_ok.update(copy.deepcopy(st_z_by_id))
    r_dual_ok = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl_z, trusted_evidence_store=st_z_dual_ok)
    assert r_dual_ok["decision"] == "PASS" and r_dual_ok["promotion_authorized"] is True

    st_z_conflict = copy.deepcopy(st_z_dual_ok)
    g0v_rid = pl_z["gate0v_5lineage_record"]["record_id"]
    st_z_conflict[g0v_rid]["bank_qualified"] = False  # Conflicting alias body!
    r_conflict = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl_z, trusted_evidence_store=st_z_conflict)
    assert r_conflict["decision"] == "FAIL" and r_conflict["promotion_authorized"] is False
    assert "FAIL_CONFLICTING_TRUSTED_STORE_INDEX_ALIASES" in r_conflict["reasons"]

    # Also test conflicting aliases in Path-backed store!
    alias_dir = tmp_path / "alias_conflict_store"
    alias_dir.mkdir()
    for k_sha, v_obj in st_z.items():
        (alias_dir / f"{k_sha}.json").write_text(json.dumps(v_obj, indent=2) + "\n", encoding="utf-8")
    g5_obj = copy.deepcopy(pl_z["gate5_panlineage_clonogenic_record"])
    g5_obj["bank_qualified"] = False
    (alias_dir / f"{g5_obj['record_id']}.json").write_text(json.dumps(g5_obj, indent=2) + "\n", encoding="utf-8")
    r_path_conflict = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl_z, trusted_evidence_store=alias_dir)
    assert r_path_conflict["decision"] == "FAIL" and r_path_conflict["promotion_authorized"] is False
    assert "FAIL_CONFLICTING_TRUSTED_STORE_INDEX_ALIASES" in r_path_conflict["reasons"]

    # 5. Malformed JSON object {} in comparator_arms_benchmarked MUST NEVER raise TypeError (inline, archived, and both)!
    for placement in ("inline", "archived", "both"):
        pl_m = copy.deepcopy(pl_y)
        st_m = copy.deepcopy(st_y)
        h2h_m = pl_m["functional_assays"]["hypoxic_kill_and_cleavage"]["head_to_head_switch_comparator"]
        if placement in ("inline", "both"):
            h2h_m["comparator_arms_benchmarked"].append({"unexpected": "object"})
        if placement in ("archived", "both"):
            arch_m = copy.deepcopy(h2h_m["archived_benchmark_record"])
            arch_m["comparator_arms_benchmarked"].append({"unexpected": "object"})
            arch_ms = mod.seal_upstream_evidence_record_v1(arch_m)
            h2h_m["archived_benchmark_record"] = arch_ms
            st_m[arch_ms["archive_sha256"]] = arch_ms
        r_m = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl_m, trusted_evidence_store=st_m)
        assert r_m["decision"] == "FAIL" and r_m["promotion_authorized"] is False, (
            f"Malformed comparator object ({placement}) did not return structured FAIL: {r_m}"
        )


def test_09h_round14_review_oq012_cbx3_and_collision_free_gate34_closures() -> None:
    """Round-14 Review closure: Live Blueprint Section 7 OQ-012 Gate 5 stringency, construct-linked CBX3 700-bp UCOE barrier/splicing gating, & collision-free GATE-34 / W6_HYGIENE_DUAL_FAILSAFE receipts."""
    mod = _load_verifier()
    wl_y, wl_y_store = mod.make_valid_gate32_bundle("Y", evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB")

    def _eval_g5_mut(muts: dict[str, Any], *, drop_keys: tuple[str, ...] = ()) -> dict[str, Any]:
        pl = copy.deepcopy(wl_y)
        st = copy.deepcopy(wl_y_store)
        g5 = copy.deepcopy(pl["gate5_panlineage_clonogenic_record"])
        for dk in drop_keys:
            g5.pop(dk, None)
        g5.update(muts)
        g5_s = mod.seal_upstream_evidence_record_v1(g5)
        pl["gate5_panlineage_clonogenic_record"] = g5_s
        st[g5_s["archive_sha256"]] = g5_s
        return mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl, trusted_evidence_store=st)

    # 1. Live Blueprint Section 7 OQ-012 Gate 5 exact boundaries
    # (a) k=0, n_eff=299,573,228 -> PASS (promotion_authorized=True)
    r_228 = _eval_g5_mut({
        "survivor_count_k": 0,
        "tested_cells_n": 299_573_228,
        "clonogenic_fraction_f": 1.0,
        "spike_in_detection_efficiency_eta": 1.0,
        "effective_clonogenic_trials_n_eff": 299_573_228,
        "u95_exact": mod.clopper_pearson_u95(0, 299_573_228, alpha=0.05),
    })
    assert r_228["decision"] == "PASS" and r_228["promotion_authorized"] is True and r_228["bank_qualified"] is True
    assert r_228["computed_u95_exact"]["gate5"] <= 1.0e-8

    # (b) k=0, n_eff=299,573,227 -> HOLD (promotion_authorized=False, bank_qualified=False)
    r_227 = _eval_g5_mut({
        "survivor_count_k": 0,
        "tested_cells_n": 299_573_227,
        "clonogenic_fraction_f": 1.0,
        "spike_in_detection_efficiency_eta": 1.0,
        "effective_clonogenic_trials_n_eff": 299_573_227,
        "u95_exact": mod.clopper_pearson_u95(0, 299_573_227, alpha=0.05),
    })
    assert r_227["decision"] == "HOLD" and r_227["promotion_authorized"] is False and r_227["bank_qualified"] is False
    assert "HOLD_GATE5_OQ012_UNDERPOWERED_BELOW_299573228_EFFECTIVE_TRIALS" in r_227["reasons"]

    # (c) k=0, n=100,000 acute potency screen (both with f=eta=1 AND omitting recovery fields!) -> HOLD (NEVER clinical PASS!)
    r_100k_with_rec = _eval_g5_mut({
        "survivor_count_k": 0,
        "tested_cells_n": 100_000,
        "clonogenic_fraction_f": 1.0,
        "spike_in_detection_efficiency_eta": 1.0,
        "effective_clonogenic_trials_n_eff": 100_000,
        "u95_exact": mod.clopper_pearson_u95(0, 100_000, alpha=0.05),
    })
    assert r_100k_with_rec["decision"] == "HOLD" and r_100k_with_rec["promotion_authorized"] is False and r_100k_with_rec["bank_qualified"] is False
    assert "HOLD_GATE5_OQ012_UNDERPOWERED_BELOW_299573228_EFFECTIVE_TRIALS" in r_100k_with_rec["reasons"]

    r_100k_legacy = _eval_g5_mut(
        {"survivor_count_k": 0, "tested_cells_n": 100_000, "u95_exact": 3.0e-5},
        drop_keys=("clonogenic_fraction_f", "spike_in_detection_efficiency_eta", "effective_clonogenic_trials_n_eff"),
    )
    assert r_100k_legacy["decision"] == "HOLD" and r_100k_legacy["promotion_authorized"] is False and r_100k_legacy["bank_qualified"] is False
    assert "HOLD_GATE5_OQ012_INCOMPLETE_RECOVERY_DENOMINATOR" in r_100k_legacy["reasons"]
    assert "HOLD_GATE5_OQ012_UNDERPOWERED_BELOW_299573228_EFFECTIVE_TRIALS" in r_100k_legacy["reasons"]

    # (d) k=1, n=100,000 AND k=1, n_eff=400,000,000 AND k=1, n_eff=10^12 -> FAIL (strict k==0!)
    for n_tot, f_v, eta_v, n_eff_v in [
        (100_000, 1.0, 1.0, 100_000),
        (1_000_000_000, 0.50, 0.80, 400_000_000),
        (10**12, 1.0, 1.0, 10**12),
    ]:
        r_k1 = _eval_g5_mut({
            "survivor_count_k": 1,
            "tested_cells_n": n_tot,
            "clonogenic_fraction_f": f_v,
            "spike_in_detection_efficiency_eta": eta_v,
            "effective_clonogenic_trials_n_eff": n_eff_v,
            "u95_exact": mod.clopper_pearson_u95(1, n_eff_v, alpha=0.05),
        })
        assert r_k1["decision"] == "FAIL" and r_k1["promotion_authorized"] is False
        assert "FAIL_GATE5_OQ012_NONZERO_SURVIVOR_OR_U95_GT_1E8" in r_k1["reasons"]

    # (e) eta=0.25 < 0.30 -> FAIL
    r_eta = _eval_g5_mut({
        "survivor_count_k": 0,
        "tested_cells_n": 2_000_000_000,
        "clonogenic_fraction_f": 0.80,
        "spike_in_detection_efficiency_eta": 0.25,
        "effective_clonogenic_trials_n_eff": 400_000_000,
        "u95_exact": mod.clopper_pearson_u95(0, 400_000_000, alpha=0.05),
    })
    assert r_eta["decision"] == "FAIL" and r_eta["promotion_authorized"] is False
    assert "FAIL_GATE5_OQ012_DETECTION_EFFICIENCY_ETA_LT_0P30" in r_eta["reasons"]

    # (f) n_eff > floor(n * f * eta) -> FAIL
    r_floor = _eval_g5_mut({
        "survivor_count_k": 0,
        "tested_cells_n": 1_000_000_000,
        "clonogenic_fraction_f": 0.50,
        "spike_in_detection_efficiency_eta": 0.80,
        "effective_clonogenic_trials_n_eff": 400_000_001,
        "u95_exact": mod.clopper_pearson_u95(0, 400_000_001, alpha=0.05),
    })
    assert r_floor["decision"] == "FAIL" and r_floor["promotion_authorized"] is False
    assert "FAIL_GATE5_OQ012_EFFECTIVE_TRIALS_EXCEEDS_RECOVERY_FLOOR" in r_floor["reasons"]

    # (g) Missing recovery fields on k=0, n=1e9 -> HOLD
    r_miss = _eval_g5_mut(
        {"survivor_count_k": 0, "tested_cells_n": 1_000_000_000, "u95_exact": mod.clopper_pearson_u95(0, 1_000_000_000, alpha=0.05)},
        drop_keys=("clonogenic_fraction_f", "spike_in_detection_efficiency_eta", "effective_clonogenic_trials_n_eff"),
    )
    assert r_miss["decision"] == "HOLD" and r_miss["promotion_authorized"] is False and r_miss["bank_qualified"] is False
    assert "HOLD_GATE5_OQ012_INCOMPLETE_RECOVERY_DENOMINATOR" in r_miss["reasons"]

    # 2. Construct-linked CBX3 700-bp UCOE barrier & aberrant-splicing/promoter-leakage gating (PMID:25605798)
    cbx3_pass_p, cbx3_pass_s = mod.make_valid_gate32_bundle(
        "Y", evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB", include_cbx3_ucoe=True, include_cbx3_barrier_pass=True
    )
    r_cbx3_ok = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(cbx3_pass_p, trusted_evidence_store=cbx3_pass_s)
    assert r_cbx3_ok["decision"] == "PASS" and r_cbx3_ok["promotion_authorized"] is True

    cbx3_hold_p, cbx3_hold_s = mod.make_valid_gate32_bundle(
        "Y", evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB", include_cbx3_ucoe=True, include_cbx3_barrier_pass=False
    )
    r_cbx3_hold = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(cbx3_hold_p, trusted_evidence_store=cbx3_hold_s)
    assert r_cbx3_hold["decision"] == "HOLD" and r_cbx3_hold["promotion_authorized"] is False
    assert "HOLD_CBX3_700BP_UCOE_UNQUALIFIED_PENDING_ARCHIVED_BARRIER_AND_SPLICING_ASSAY" in r_cbx3_hold["reasons"]

    for mut_label, cbx3_mut, expected_code in [
        ("bad_construct_sha", {"tested_construct_sha256": "c" * 64}, "FAIL_CBX3_BARRIER_ASSAY_CONSTRUCT_SHA256_MISMATCH"),
        ("bad_construct_id_digest", {"tested_construct_id": "V090_SAFECELL_TBP_CHR6_3UTR_IRES_ICASP9_WT_3380bp"}, "FAIL_CBX3_BARRIER_ASSAY_CONSTRUCT_ID_REGISTERED_DIGEST_MISMATCH"),
        ("aberrant_splicing", {"aberrant_splicing_detected": True}, "FAIL_CBX3_PROMOTER_ORIGINATING_ABERRANT_SPLICING_DETECTED"),
        ("high_splice_junction", {"aberrant_splice_junction_pct": 2.4}, "FAIL_CBX3_ABERRANT_SPLICE_JUNCTION_GT_1PCT"),
        ("promoter_leakage", {"promoter_leakage_readthrough_clear": False}, "FAIL_CBX3_PROMOTER_LEAKAGE_READTHROUGH_DETECTED"),
        ("low_stability", {"long_term_expression_stability_pct": 72.0}, "FAIL_CBX3_EXPRESSION_STABILITY_LT_80PCT"),
        ("short_duration", {"differentiation_stability_days": 14}, "FAIL_CBX3_STABILITY_DURATION_LT_28D"),
    ]:
        pl_c = copy.deepcopy(cbx3_pass_p)
        st_c = copy.deepcopy(cbx3_pass_s)
        brec = copy.deepcopy(pl_c["cbx3_barrier_assay_record"])
        brec.update(cbx3_mut)
        brec_s = mod.seal_upstream_evidence_record_v1(brec)
        pl_c["cbx3_barrier_assay_record"] = brec_s
        st_c[brec_s["archive_sha256"]] = brec_s
        r_c = mod.evaluate_gate32_hygiene_safecell_minifh_orthogonality(pl_c, trusted_evidence_store=st_c)
        assert r_c["decision"] == "FAIL" and r_c["promotion_authorized"] is False, f"CBX3 {mut_label} leaked: {r_c}"
        assert expected_code in r_c["reasons"], f"CBX3 {mut_label} missing {expected_code}: {r_c['reasons']}"

    # 3. Collision-free GATE-34 / W6_HYGIENE_DUAL_FAILSAFE / GATE-34-FUNCTIONAL receipt & constants verification
    assert mod.CONTRIBUTION_ID == "IIP-0055" and mod.DECISION_ID == "DEC-136"
    assert mod.GATE_ID == "GATE-34" and mod.GATE_ROLE == "W6_HYGIENE_DUAL_FAILSAFE" and mod.GRAVEYARD_ID == "GY-033"
    assert mod.CURRENT_FUNCTIONAL_GATE_SOURCE == "GATE-34-FUNCTIONAL"
    assert wl_y["current_functional_assays_record"]["gate_source"] == "GATE-34-FUNCTIONAL"
    assert r_228["gate_id"] == "GATE-34" and r_228["gate_role"] == "W6_HYGIENE_DUAL_FAILSAFE"
    rec_228 = r_228["upstream_lot_evidence_record_v1"]
    assert rec_228["gate_source"] == "GATE-34" and rec_228["gate_role"] == "W6_HYGIENE_DUAL_FAILSAFE"
    assert rec_228["record_id"].startswith("G34:")


def test_10_side_contract_gy033_and_protocol_doc_alignment() -> None:
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    gy = json.loads(GY033_PATH.read_text(encoding="utf-8"))
    doc = PROTOCOL_DOC_PATH.read_text(encoding="utf-8")
    rec = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))

    assert sc["contribution_id"] == "IIP-0055" and sc["decision_id"] == "DEC-136" and sc["gate_id"] == "GATE-34"
    assert sc["gate_role"] == "W6_HYGIENE_DUAL_FAILSAFE" and sc["graveyard_card_id"] == "GY-033"
    assert sc["computational_odds_policy"]["gy_026_txnip_ko_removal_status"] == "PENDING_ATOMIC_FOLDIN_MIGRATION"
    assert sc["computational_odds_policy"]["synthetic_fixtures_cannot_authorize_clinical_promotion"] is True
    assert sc["repo_hygiene_and_orthogonality_contract"]["gy026_txnip_ko_removal_status"] == "PENDING_ATOMIC_FOLDIN_MIGRATION"
    assert sc["computational_odds_policy"]["design_a_zero_additional_biologics_beyond_v080_catalase_hydrogel"] is True
    assert sc["computational_odds_policy"]["design_a_contains_preexisting_p04040_catalase_hydrogel"] is True
    assert sc["computational_odds_policy"]["design_a_strictly_zero_protein_biologics"] is False
    assert "biologic_free" not in json.dumps(sc)
    assert gy["graveyard_card_id"] == "GY-033" and gy["severity_level"] == "BLOCK" and gy["contribution_id"] == "IIP-0055"
    assert gy["gate_id"] == "GATE-34" and gy["gate_role"] == "W6_HYGIENE_DUAL_FAILSAFE"
    assert len(rec["verified_pmids"]) == 37
    assert set(rec["verified_pmids"]) == set(sc["primary_citations"]["pmids"])
    assert set(rec["primary_12_pmids"]) == set(sc["primary_citations"]["primary_12_pmids"])
    assert set(gy["pmids"]).issubset(set(rec["verified_pmids"]))
    assert "20062523" in set(rec["verified_pmids"]) and "11504275" in set(rec["verified_pmids"])
    for bad_pmid in ("22229122", "1317371", "11508821"):
        assert bad_pmid not in set(rec["verified_pmids"])
        assert bad_pmid not in set(gy["pmids"])

    for token in (
        "U78775.2",
        "VEZF1",
        "20062523",
        "11504275",
        "TATATAA",
        "674-bp",
        "400",
        "134 aa",
        "3.744665335e-9",
        "299,573,228",
        "G34-01-CBX3-BARRIER",
        "GY-030",
        "GY-033",
        "GATE-34",
        "W6_HYGIENE_DUAL_FAILSAFE",
        "IIP-0055",
        "DEC-136",
        "5-lineage",
        "Factor D",
        "Lys265",
        "4` knock-in loci",
        "TM-mini-FH-mono-v2",
        "Prospective Viral-Receptor-Avoidance",
        "D1b-Lean-K2",
        "61.2934%",
        "60.3000%",
        "0.3152",
        "0.3950",
        "0.4147",
        "0.4935",
        "ISLET1_DESIGN_A_V080_REF",
        "ISLET1_DESIGN_A_V090_TBP_CANDIDATE",
        "PENDING_ATOMIC_FOLDIN_MIGRATION",
        "SYNTHETIC_SELF_TEST_PASS",
        "STAGE_LIMITED_BANK_QUALIFIED",
        "115/115",
        "v2_round5_unified",
        "switch_registry_by_id",
        "GATE-34-FUNCTIONAL",
        "prerequisite_archive_sha256s",
        "FAIL_CONFLICTING_TRUSTED_STORE_INDEX_ALIASES",
        "0a051b69687bd791feeaf55e97c07d993e27cdd7c453e6e3b67b599d243a4235",
        "53f90447f1f32213adff883f26d30aa1268f4848e6d3d1d946c03d9c7c8a8b42",
    ):
        assert token in doc, f"Protocol doc missing required Round-14 token: {token}"
    assert "Viral-Receptor-Free" not in doc


def test_11_iip0055_draft_template_safety_and_per_span_quote_attribution() -> None:
    if (PKG_ROOT / ".openislet_public_bundle").is_file():
        pytest.skip("Private Wave-6 draft dossier and PubMed abstract fixture are excluded from .openislet_public_bundle.")
    txt = DRAFT_PATH.read_text(encoding="utf-8")
    lines = txt.splitlines()

    assert 16000 <= len(txt) <= 24000, f"Draft length {len(txt)} outside [16000, 24000]"
    assert max(len(l) for l in lines) <= 1800, f"Max line length {max(len(l) for l in lines)} > 1800"

    # Single H1 and exact 5 template.ts H2 headings
    h1s = [l for l in lines if l.startswith("# ") and not l.startswith("## ")]
    h2s = [l[3:].strip() for l in lines if l.startswith("## ") and not l.startswith("### ")]
    assert len(h1s) == 1
    assert h2s == ["Evidence", "What I propose changing", "How this could be wrong", "Cheapest way to check it", "AI tools used"]

    # Exact 5 required template.ts header fields
    header = txt.split("## Evidence", 1)[0]
    for field in ("**Type:**", "**Claim in one sentence:**", "**In plain English:**", "**Affects test:**", "**Affects design:**"):
        assert field in header, f"Missing required template.ts field: {field}"
    assert "**Type:** Improvement" in header

    # Allowed hosts only
    urls = re.findall(r"https?://[^\s<>()\[\]\"'`]+", txt)
    assert len(urls) >= 20
    for u in urls:
        host = (urlparse(u).hostname or "").lower().removeprefix("www.")
        assert any(host == a or host.endswith("." + a) for a in ALLOWED_HOSTS), f"Disallowed link host in draft: {u}"

    # Zero local paths or emails
    assert ("/" + "Users/") not in txt and "/tmp/" not in txt, "Local filesystem path leaked into draft"
    for w in txt.split():
        if "@" in w and len(w) <= 254:
            w2 = w.strip("(\"'<[)\"'>].,;:")
            if w2.count("@") == 1:
                at = w2.index("@")
                assert not (at > 0 and re.match(r"^[^\s@]+\.[A-Za-z]{2,}$", w2[at + 1 :])), f"Email found in draft: {w2}"

    # Zero phone-number false positives (matching OpenIslet draft.ts)
    scrub = re.sub(r"https?://[^\s<>()\[\]\"'`]+", " ", txt, flags=re.I)
    scrub = re.sub(r"\b10\.\d{4,9}/[^\s<>()\[\]\"'`]+", " ", scrub, flags=re.I)
    scrub = re.sub(r"\b\d{4}-\d{4}-\d{4}-\d{3}[\dX]\b", " ", scrub, flags=re.I)
    scrub = re.sub(r"\bPMC\d{5,9}\b", " ", scrub, flags=re.I)
    scrub = re.sub(r"\b\d{5,9}\b", " ", scrub)
    assert re.findall(r"(?<!\d)(?:\+?\d[\s().-]?){9,14}\d(?!\d)", scrub) == []

    # All 37 cited PMIDs verified, all 12 primary PMIDs cited, zero wrong PMIDs
    rec = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    cited_pmids = set(re.findall(r"PMID:\s*(\d{5,9})", txt))
    assert cited_pmids == set(rec["verified_pmids"]), (
        f"Draft PMID mismatch: extra={cited_pmids - set(rec['verified_pmids'])}, missing={set(rec['verified_pmids']) - cited_pmids}"
    )
    assert set(rec["primary_12_pmids"]).issubset(cited_pmids)
    for bad_pmid in ("22229122", "1317371", "11508821"):
        assert bad_pmid not in cited_pmids

    # STRICT PER-SPAN PMID QUOTE ATTRIBUTION (no concatenated corpus!)
    assert PUBMED_FIXTURE_PATH.is_file(), "Missing verified 37-PMID PubMed abstract fixture"
    fixture_rows = json.loads(PUBMED_FIXTURE_PATH.read_text(encoding="utf-8"))
    all_fixture_pmids = {str(row["pmid"]) for row in fixture_rows if row.get("pmid")}
    assert all_fixture_pmids == set(rec["verified_pmids"])
    abstracts_by_pmid = {
        str(row["pmid"]): re.sub(r"\s+", " ", row["abstract"]).strip()
        for row in fixture_rows
        if row.get("pmid") and row.get("abstract")
    }
    # All 35 non-ORI-notice PMIDs have abstracts; 12449950 & 12449965 are NIH ORI notices without PubMed abstracts
    assert set(rec["verified_pmids"]) - set(abstracts_by_pmid.keys()) == {"12449950", "12449965"}

    # Cross-check shared PMIDs against shared/pubmed_raw_cache/efetch_60.json
    efetch_by_pmid: dict[str, str] = {}
    if PUBMED_EFETCH_60.is_file():
        for row in json.loads(PUBMED_EFETCH_60.read_text(encoding="utf-8")):
            if row.get("pmid") and row.get("abstract"):
                efetch_by_pmid[str(row["pmid"])] = re.sub(r"\s+", " ", row["abstract"]).strip()

    checked_quotes = 0
    for li, line in enumerate(lines, 1):
        for m in re.finditer(r'"([^"]{35,})"', line):
            q_norm = re.sub(r"\s+", " ", m.group(1)).strip()
            # Resolve the SPECIFIC PMID immediately preceding this quote on the same line
            pre = line[max(0, m.start() - 260) : m.start()]
            pre_pmids = re.findall(r"PMID:\s*(\d{5,9})", pre)
            assert pre_pmids, f"Line {li} verbatim quote lacks an immediately preceding PMID citation: {q_norm!r}"
            attributed_pmid = pre_pmids[-1]
            assert attributed_pmid in abstracts_by_pmid, f"Unknown attributed PMID:{attributed_pmid} on line {li}"
            assert q_norm in abstracts_by_pmid[attributed_pmid], (
                f"Per-span quote attribution FAILED on line {li} for PMID:{attributed_pmid}: {q_norm!r}"
            )
            if attributed_pmid in efetch_by_pmid:
                assert q_norm in efetch_by_pmid[attributed_pmid], (
                    f"Per-span quote FAILED against shared efetch_60.json for PMID:{attributed_pmid}: {q_norm!r}"
                )
            checked_quotes += 1

    assert "Viral-Receptor-Free" not in txt, "Draft must use prospective Viral-Receptor-Avoidance Architecture heading"
    assert "TM-mini-FH Viral-Receptor-Avoidance Architecture (Prospective Stage-0 Qualification)" in txt
    assert "Prod-of-Caps%" in txt and "77.4094%" in txt, "Draft must label product-of-caps column distinctly from 77.4094% H2/H3 LP max"
    assert checked_quotes == 17, f"Expected exact 17 per-span verified verbatim quotes across 37 bibliographic records, found {checked_quotes}"
