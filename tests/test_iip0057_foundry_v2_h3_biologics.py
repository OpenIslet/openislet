#!/usr/bin/env python3
"""Exhaustive Round-5 Final Closure test suite for IIP-0048 / DEC-128 / GATE-34 / GY-034:
- SHIELD Conservative Lower-Bound Selectivity (off_target_kd_l95_um >= 15.0 uM & >= 15,000x),
  Strict Compartment Trough Ordering (peak >= plasma_trough >= dln_trough > 0), 1 fM Calibrated Floor,
  Finite Outputs, and Q84D Archived Study/Regimen Binding
- Exact 6-State Mass-Conserving Coupled Nonlinear TMDD (< 1e-10 Mass Ledger) & Free-Ligand RO
- Verified Canonical Manifest Context, Unified v2_round5_unified 14-Field Dual-Record Evidence Envelope
  (GATE-32 Upstream + Independent GATE-34-<MODULE> Current Assay) with Complete-Body SHA-256 Recomputation,
  Alias-Consistent Trusted Store Lookup (Review #5), Contradictory Producer-Flag Rejection & Coherent
  Authority Tuples (Audit R4-01), Exact Archive-Derived Governing Cutoffs with ZERO Threshold-Crossing
  Tolerance Across All 4 Modules (Review #4 / Audit R4-05), Arm Z (allogeneic_EnSC) Interoperability, &
  Strict Synthetic Fixture Promotion Isolation
- Complete Product Qualification Across INS (Governed Kit Catalogs, Governed Per-Allele Analytes,
  Archived Unique Donor Deduplication 12 vs 4 => 22.0922% vs 52.7129%, Archive-Bound Peptidomics),
  Cuff v2.0 (Exact 3-Protein Assembly, CD200R Accessibility, GY-023/025 Complement, Exact-Stack
  Efferocytosis >= 80% Abs / >= 70% WT & Pericyte >= 70% WT, Vascular Safety, 7AL7 Nuance),
  and InvVax (Exact 3-Dose Pre-Tx Schedule, Distinct Governed Plasma vs Lymph-Node Assay Registries,
  LLOD <= 1.0 Ceilings, Archive-Bound Strict < LLOD Quantitative Clearance)
- Exhaustive Recursive Single-Key Deletion Audit Across All 4 Modules
- Release-Relative Shared Contract Discovery, < 1e-12 Unrounded External Parity, & Malformed/Overflow Guards
- Draft Scope Hardening (viral-receptor-avoidance, Product-of-Caps label, in-silico pre-screened) &
  Fail-Closed 16-Quote PubMed Attribution
"""
from __future__ import annotations

import ast
import copy
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from typing import Any

import pytest

ROOT = Path(__file__).resolve().parents[1]
SHARED_DIR = ROOT / "data" / "protocols"
VERIFIER_PATH = ROOT / "scripts" / "verify_iip0057_foundry_v2_shield_invvax_insl82i_cuffv2.py"
RECEIPT_PATH = ROOT / "data" / "extracted" / "iip0057_foundry_v2_shield_invvax_insl82i_cuffv2_v0.9.0.json"
SIDE_CONTRACT_PATH = ROOT / "data" / "protocols" / "iip0057_foundry_v2_h3_side_contract_v0.9.0.json"
PROTOCOL_PATH = ROOT / "docs" / "GATE-36-FOUNDRY-V2-SHIELD-INVVAX-INSL82I-CUFFV2-PROTOCOL.md"
FASTA_PATH = ROOT / "data" / "constructs" / "openislet_foundry_v2_cuff_v2_and_shield_fc_v0.9.0.fasta"
COORDS_PATH = ROOT / "data" / "structures" / "rcsb_shield_interface_coords_v0.9.0.json"
GY035_PATH = ROOT / "data" / "protocols" / "iip0057_gy035_entry.json"
DRAFT_PATH = ROOT / "data" / "dossiers" / "wave6_drafts" / "iip0057_draft.md"
PUBMED_FIXTURE_PATH = ROOT / "tests" / "fixtures" / "iip0057_verified_pubmed_abstracts.json"
ARM_MANIFEST_PATH = SHARED_DIR / "wave6_canonical_arm_manifest.json"
MASTER_CONTRACT_PATH = SHARED_DIR / "wave6_master_contract.json"
SHARED_EFETCH_60_PATH = ROOT / "data" / "wave6_sources" / "efetch_60.json"

EXPECTED_FASTA_SHA256 = "e64235d3e510715a11a4793acaf99723e4e791bb934fb7d94abaaaa603c285ba"
EXPECTED_COORDS_SHA256 = "fa33b321eb9fd5b3abaa427769c4086716919c712bf288e1966b86a760bb8627"
EXPECTED_ARM_MANIFEST_SHA256 = "0a051b69687bd791feeaf55e97c07d993e27cdd7c453e6e3b67b599d243a4235"
EXPECTED_ARM_MANIFEST_CANON_SHA256 = "9e84e0b64925f9fdeb9450b364728a4076fa43cf8b46085ba2215722541f0d50"
EXPECTED_MASTER_CONTRACT_SHA256 = "53f90447f1f32213adff883f26d30aa1268f4848e6d3d1d946c03d9c7c8a8b42"
EXPECTED_MASTER_CONTRACT_FILE_SHA256 = "2108aa272bfe657c2767ba0f10961443fa280d5f074a84d5578d42c204fff35a"
EXPECTED_PUBMED_FIXTURE_SHA256 = "28d33e4afbb07a665f3d366d68909be8a0bd9dd1110796b5e2255516620f4b30"


def _load_verifier() -> Any:
    spec = importlib.util.spec_from_file_location("openislet_v48_r5_mod", VERIFIER_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _clean_env() -> dict[str, str]:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


def _reseal_current_assay(mod: Any, obs: dict[str, Any], updates: dict[str, Any]) -> dict[str, Any]:
    out = copy.deepcopy(obs)
    cur = copy.deepcopy(out["current_assay_evidence_record"])
    cur.update(updates)
    out["current_assay_evidence_record"] = mod.seal_evidence_record(cur)
    return out


def _iter_leaf_paths(obj: Any, prefix: tuple[str, ...] = ()) -> list[tuple[str, ...]]:
    paths: list[tuple[str, ...]] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            p = (*prefix, k)
            paths.append(p)
            if isinstance(v, dict):
                paths.extend(_iter_leaf_paths(v, p))
    return paths


def _delete_path(obj: dict[str, Any], path: tuple[str, ...]) -> dict[str, Any]:
    out = copy.deepcopy(obj)
    cur: Any = out
    for k in path[:-1]:
        cur = cur[k]
    del cur[path[-1]]
    return out


def test_01_verifier_ast_zero_asserts_stdlib_only_no_rng_no_wetlab_no_tmp_paths() -> None:
    assert VERIFIER_PATH.is_file()
    src = VERIFIER_PATH.read_text(encoding="utf-8")
    tree = ast.parse(src)
    assert sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert)) == 0
    forbidden_modules = {"wetlab_contract", "numpy", "scipy", "requests", "urllib", "http", "random", "secrets"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert alias.name.split(".")[0] not in forbidden_modules
        elif isinstance(node, ast.ImportFrom):
            mod_name = (node.module or "").split(".")[0]
            assert mod_name not in forbidden_modules
    assert "/tmp/" not in src and ("/" + "Users/") not in src


def test_02_cli_modes_check_portable_release_relative_discovery_and_unrounded_drift(tmp_path: Path) -> None:
    assert RECEIPT_PATH.is_file()
    pinned_bytes = RECEIPT_PATH.read_bytes()
    generated: list[bytes] = []

    for flags in (["-B"], ["-O", "-B"]):
        r_chk = subprocess.run(
            [sys.executable, *flags, str(VERIFIER_PATH), "--standalone", "--check", "--repo-root", str(ROOT)],
            env=_clean_env(), capture_output=True, text=True, check=True,
        )
        assert "PASS (--check byte-exact)" in r_chk.stdout

        r_port = subprocess.run(
            [sys.executable, *flags, str(VERIFIER_PATH), "--standalone", "--check-portable", "--repo-root", str(ROOT)],
            env=_clean_env(), capture_output=True, text=True, check=True,
        )
        assert "PASS (--check-portable semantic match)" in r_port.stdout

        out_p = tmp_path / f"receipt_{''.join(flags).replace('-', '')}.json"
        r_gen = subprocess.run(
            [sys.executable, *flags, str(VERIFIER_PATH), "--standalone", "--repo-root", str(ROOT), "--output", str(out_p)],
            env=_clean_env(), capture_output=True, text=True, check=True,
        )
        assert "PASS (wrote receipt)" in r_gen.stdout
        b = out_p.read_bytes()
        assert b == pinned_bytes
        generated.append(b)
    assert generated[0] == generated[1]

    # Distinct REPO_CROSSCHECK mode fails when frozen LIMS files are absent
    r_no_standalone = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--check", "--repo-root", str(ROOT)],
        env=_clean_env(), capture_output=True, text=True,
    )
    assert r_no_standalone.returncode != 0

    def _make_tree_writable(root_dir: Path) -> None:
        os.chmod(root_dir, 0o700)
        for p in root_dir.rglob("*"):
            os.chmod(p, 0o700 if p.is_dir() else 0o600)

    # Release-relative isolated checkout test (sibling shared/ directory)
    iso_root = tmp_path / "isolated_release"
    iso_pkg = iso_root / "iip0057"
    iso_shared = iso_root / "shared"
    shutil.copytree(ROOT, iso_pkg, copy_function=shutil.copyfile)
    _make_tree_writable(iso_pkg)
    iso_shared.mkdir(parents=True)
    shutil.copyfile(ARM_MANIFEST_PATH, iso_shared / "wave6_canonical_arm_manifest.json")
    shutil.copyfile(MASTER_CONTRACT_PATH, iso_shared / "wave6_master_contract.json")
    r_iso = subprocess.run(
        [sys.executable, "-O", "-B", str(iso_pkg / "scripts" / VERIFIER_PATH.name), "--standalone", "--check-portable"],
        env=_clean_env(), capture_output=True, text=True,
    )
    assert r_iso.returncode == 0, f"Isolated release-relative checkout failed: {r_iso.stderr}"

    # Flattened release layout (both pinned contracts inside data/protocols/)
    flat_pkg = tmp_path / "flat_release"
    shutil.copytree(ROOT, flat_pkg, copy_function=shutil.copyfile)
    _make_tree_writable(flat_pkg)
    shutil.copyfile(ARM_MANIFEST_PATH, flat_pkg / "data" / "protocols" / "wave6_canonical_arm_manifest.json")
    shutil.copyfile(MASTER_CONTRACT_PATH, flat_pkg / "data" / "protocols" / "wave6_master_contract.json")
    r_flat = subprocess.run(
        [sys.executable, "-O", "-B", str(flat_pkg / "scripts" / VERIFIER_PATH.name), "--standalone", "--check-portable"],
        env=_clean_env(), capture_output=True, text=True,
    )
    assert r_flat.returncode == 0, f"Flattened data/protocols release failed: {r_flat.stderr}"

    # Orphaned contract WITHOUT sibling manifest MUST fail closed (no staging fallback!)
    orphan_dir = tmp_path / "orphan_contract"
    orphan_dir.mkdir()
    shutil.copyfile(MASTER_CONTRACT_PATH, orphan_dir / "wave6_master_contract.json")
    r_orphan = subprocess.run(
        [sys.executable, "-O", "-B", str(iso_pkg / "scripts" / VERIFIER_PATH.name), "--standalone", "--master-contract", str(orphan_dir / "wave6_master_contract.json")],
        env=_clean_env(), capture_output=True, text=True,
    )
    assert r_orphan.returncode != 0

    # Deleting portable_payload_sha256 fails --check-portable; benign python_version passes --check-portable & fails --check
    no_psha = json.loads(pinned_bytes.decode("utf-8"))
    no_psha.pop("portable_payload_sha256")
    no_psha_p = tmp_path / "no_psha.json"
    no_psha_p.write_text(json.dumps(no_psha, indent=2) + "\n", encoding="utf-8")
    assert subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", "--check-portable", "--repo-root", str(ROOT), "--output", str(no_psha_p)],
        env=_clean_env(), capture_output=True, text=True,
    ).returncode != 0

    pyver = json.loads(pinned_bytes.decode("utf-8"))
    pyver["runtime_environment"]["python_version"] = "3.11.99"
    pyver_p = tmp_path / "pyver.json"
    pyver_p.write_text(json.dumps(pyver, indent=2) + "\n", encoding="utf-8")
    assert subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", "--check-portable", "--repo-root", str(ROOT), "--output", str(pyver_p)],
        env=_clean_env(), capture_output=True, text=True,
    ).returncode == 0
    assert subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", "--check", "--repo-root", str(ROOT), "--output", str(pyver_p)],
        env=_clean_env(), capture_output=True, text=True,
    ).returncode != 0

    # Mutated master contract or manifest MUST fail closed
    bad_mc = json.loads(MASTER_CONTRACT_PATH.read_text(encoding="utf-8"))
    bad_mc["strict_invariants"]["h1_allo_locked_pct"] = 12.0
    bad_mc_p = tmp_path / "bad_master.json"
    bad_mc_p.write_text(json.dumps(bad_mc, indent=2) + "\n", encoding="utf-8")
    assert subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", "--repo-root", str(ROOT), "--master-contract", str(bad_mc_p)],
        env=_clean_env(), capture_output=True, text=True,
    ).returncode != 0

    bad_am = json.loads(ARM_MANIFEST_PATH.read_text(encoding="utf-8"))
    bad_am["arms"]["A"]["shield_eligible"] = True
    bad_am_p = tmp_path / "bad_manifest.json"
    bad_am_p.write_text(json.dumps(bad_am, indent=2) + "\n", encoding="utf-8")
    assert subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", "--repo-root", str(ROOT), "--arm-manifest", str(bad_am_p)],
        env=_clean_env(), capture_output=True, text=True,
    ).returncode != 0

    # Sub-display 1e-8 pp drift in modular_exact (leaving 4-decimal modular_pct identical!) MUST FAIL!
    mod = _load_verifier()
    mc_raw = json.loads(MASTER_CONTRACT_PATH.read_text(encoding="utf-8"))
    drifted_mc = copy.deepcopy(mc_raw)
    drifted_mc["reachable_scenarios"]["W6_C3_full_standalone_A_frozen"]["modular_exact"] += 1e-8
    with pytest.raises(RuntimeError, match="Unrounded master contract parity drift"):
        mod.verify_part_d(drifted_mc, EXPECTED_MASTER_CONTRACT_SHA256, EXPECTED_ARM_MANIFEST_SHA256)


def test_03_fasta_authenticity_scoped_disulfides_il1rn_il18bp_7al7_and_retired_constructs() -> None:
    assert FASTA_PATH.is_file()
    assert hashlib.sha256(FASTA_PATH.read_bytes()).hexdigest() == EXPECTED_FASTA_SHA256
    mod = _load_verifier()
    recs = mod.parse_fasta_text(FASTA_PATH.read_text(encoding="utf-8"))
    assert len(recs) == 13

    knob = recs["IGHG1_LALAPG_LS_Knob"][1]
    hole = recs["IGHG1_LALAPG_LS_Hole"][1]
    assert len(knob) == 226 and len(hole) == 226
    assert knob.endswith("SLSLSPG") and hole.endswith("SLSLSPG")
    assert knob.count("C") == 7 and hole.count("C") == 7

    cuff_res = mod.verify_part_c(FASTA_PATH, recs)
    assert cuff_res["cmc_pruned_core_covalent_cuff_proteins"] == 3
    assert cuff_res["adipoq_hexa_fasl_permanently_retired"] is True
    assert cuff_res["cfh_19_445_permanently_retired_from_primary_cuff"] is True
    assert "contour length" in cuff_res["peg_20kda_steric_reach_disclosure"]

    for rid in (
        "sCR1_v2_CSL040_LHR_ABC_Intein0aa",
        "sCR1_v2_CSL040_LHR_ABC_GGS_LPETG",
        "THBD_363_497_M406L_S490A_S492A_Intein0aa",
        "THBD_363_497_M406L_S490A_S492A_GGS_LPETG_CSnull",
        "THBD_363_497_M406L_GGS_LPETG_CSplus_comparator",
        "CD200_ECD_Intein0aa",
        "CD200_ECD_GGS_LPETG",
        "CFH_19_445_GGS_LPETG_Archived_Backup",
        "CCL22_Mature_O00626",
    ):
        bp = cuff_res["construct_profiles"][rid]["biophysics"]
        assert bp["expected_unpaired_cys"] == 0
        assert bp["disulfide_status"] == "EXPECTED_TOPOLOGY_PENDING_EXPRESSED_LCMS_ELLMAN_QC"

    il1rn_bp = cuff_res["construct_profiles"]["IL1RN_Mature_P18510"]["biophysics"]
    assert il1rn_bp["cys_total"] == 4 and il1rn_bp["expected_intramolecular_disulfides"] == 0 and il1rn_bp["expected_unpaired_cys"] == 4

    il18_entry = cuff_res["construct_profiles"]["IL18BP_Mature_O95998"]
    assert il18_entry["biophysics"]["cys_total"] == 6 and il18_entry["biophysics"]["met_count"] == 0
    note = il18_entry["cys_bookkeeping_note"]
    assert "residue 63" in note and "Cys51" in note and "2.21 A" in note and "Cys131" in note and "Cys74" in note and "LC-MS" in note

    for label in ("sCR1_v2", "THBD_M406L_CSnull", "CD200_ECD"):
        row = cuff_res["split_intein_0aa_co_lead_vs_esrta_kmer_audit"][label]
        assert row["esrta_LPET_GGG_foreign_8_11mers"] == 40
        assert row["split_intein_0aa_foreign_8_11mers"] == 0


def test_04_converged_periodic_shield_pk_unambiguous_15k_policy_and_free_ligand_ro() -> None:
    rec = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    pa = rec["part_a_foundry_v2_islet_shield"]
    pk_map = {r["modality"]: r for r in pa["linear_periodic_pk_simulations"]}
    assert all(r["occupancy_convention"] == "FREE_LIGAND_LANGMUIR_C_FREE_OVER_C_FREE_PLUS_KD" for r in pk_map.values())

    assert pk_map["v1.3_Miniprotein_6.5kDa_SC_150mg_Q28D_CL195"]["periodic_ss_trough_dLN_RO_pct"]["Kd_1nM"] == 0.0
    assert pk_map["v1.3_Miniprotein_6.5kDa_SC_150mg_Q28D_PureRenal_CL52p7"]["periodic_ss_trough_dLN_RO_pct"]["Kd_1nM"] == 0.0
    assert abs(pk_map["v1.3_Miniprotein_6.5kDa_SC_10mg_DAILY_Q1D_CL195"]["t_half_beta_min"] - 27.43) < 0.05
    assert abs(pk_map["v1.3_Miniprotein_6.5kDa_SC_10mg_DAILY_Q1D_PureRenal_CL52p7"]["t_half_beta_min"] - 88.82) < 0.05

    q28_300 = pk_map["v2.0_Fab_KiH_LALAPG_LS_150kDa_SC_300mg_Q28D"]
    assert abs(q28_300["periodic_ss_Cmax_plasma_nM"] - 611.3188) < 1e-3
    assert abs(q28_300["periodic_ss_trough_plasma_nM"] - 431.1056) < 1e-2
    assert abs(q28_300["periodic_ss_trough_dLN_nM"] - 109.4573) < 1e-2
    assert abs(q28_300["periodic_ss_trough_dLN_RO_pct"]["Kd_1nM"] - 99.0947) < 0.01

    q84 = pk_map["v2.0_Fab_KiH_LALAPG_LS_150kDa_SC_300mg_Q84D_Quarterly"]
    q84_st = pk_map["v2.0_Fab_KiH_LALAPG_LS_150kDa_SC_300mg_Q84D_Stress_2xCL_Kp0p15"]
    assert abs(q84["periodic_ss_trough_dLN_RO_pct"]["Kd_1nM"] - 95.7374) < 0.01
    assert abs(q84["periodic_ss_trough_dLN_RO_pct"]["Kd_5nM"] - 81.7915) < 0.01
    assert abs(q84_st["periodic_ss_trough_dLN_RO_pct"]["Kd_5nM"] - 39.4509) < 0.02

    sel = pa["converged_pan_dq_selectivity_proof"]
    assert sel["elevated_gate34_shield_sel_min_Kd_off_l95_nM"] == 15000.0
    assert sel["elevated_gate34_shield_sel_min_Kd_off_l95_uM"] == 15.0
    assert sel["elevated_gate34_shield_sel_min_selectivity_fold"] == 15000.0
    assert "off_target_kd_l95_um" in sel["unambiguous_selectivity_policy"]
    assert abs(sel["withdrawn_10uM_300mg_Q28D_converged_peak_RO_pct"] - 5.7610) < 1e-3
    assert abs(sel["exact_razor_Kd_off_uM_at_300mg_for_5p6_pct"] - 10.3051) < 0.01
    assert abs(sel["elevated_15uM_300mg_Q28D_peak_plasma_RO_pct"] - 3.9159) < 1e-3
    for reg_key in ("Fab_KiH_LALAPG_LS_150mg_Q28D", "Fab_KiH_LALAPG_LS_300mg_Q28D"):
        for row in sel["selectivity_occupancy_tables"][reg_key]:
            if row["Kd_off_nM"] < 15000.0:
                assert row["gate34_shield_sel_verdict"] == "FAIL"
            else:
                assert row["gate34_shield_sel_verdict"] == "PASS"


def test_05_coupled_nonlinear_tmdd_mass_ledger_conservation_r2_14() -> None:
    mod = _load_verifier()
    rec = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    tmdd_rows = rec["part_a_foundry_v2_islet_shield"]["coupled_nonlinear_tmdd_ode_simulations"]
    tmdd = {r["scenario"]: r for r in tmdd_rows}

    for r in tmdd_rows:
        assert r["occupancy_convention"] == "FREE_LIGAND_LANGMUIR_C_FREE_OVER_C_FREE_PLUS_KD"
        ml = r["mass_ledger_nmol"]
        assert ml["mass_conserved_lt_1e10"] is True
        assert ml["max_rel_mass_conservation_err"] < 1e-10
        assert ml["final_rel_mass_conservation_err"] < 1e-10
        ledger_sum = (
            ml["A_sc_nmol"]
            + ml["A_central_nmol"]
            + ml["A_periph_nmol"]
            + ml["A_dln_nmol"]
            + ml["A_eliminated_lin_nmol"]
            + ml["A_eliminated_tmdd_nmol"]
        )
        assert abs(ledger_sum - ml["dose_cumulative_nmol"]) / ml["dose_cumulative_nmol"] < 1e-7
        expected_pk_ro = 100.0 * r["periodic_Cmax_plasma_nM"] / (r["periodic_Cmax_plasma_nM"] + r["kd_off_uM"] * 1000.0)
        assert abs(r["off_target_plasma_peak_RO_pct"] - expected_pk_ro) < 1e-3

    r15 = tmdd["300mg_Q28D_15000x_KdOff15uM_1xSink"]
    assert abs(r15["periodic_Cmax_plasma_nM"] - 607.9646) < 1e-3
    assert abs(r15["off_target_plasma_peak_RO_pct"] - 3.8952) < 1e-3
    assert r15["passes_5p6_peak_gate"] is True
    assert tmdd["300mg_Q28D_100x_KdOff100nM_1xSink"]["passes_5p6_peak_gate"] is False
    assert tmdd["300mg_Q28D_10000x_KdOff10uM_1xSink"]["passes_5p6_peak_gate"] is False

    stress = mod.simulate_coupled_nonlinear_tmdd_periodic(
        "stress_50x_dln_5x_off", 300.0, 28.0, 15000.0, 1.0, r_off_nmol=5.0 * 16.60539, b_max_dln_nM=4.15
    )
    assert stress["mass_ledger_nmol"]["max_rel_mass_conservation_err"] < 1e-10


def test_06_deterministic_coordinate_based_rcsb_pdb_contacts() -> None:
    assert COORDS_PATH.is_file()
    assert hashlib.sha256(COORDS_PATH.read_bytes()).hexdigest() == EXPECTED_COORDS_SHA256
    rec = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    pdb = rec["part_a_foundry_v2_islet_shield"]["deterministic_rcsb_pdb_contact_audits"]
    assert pdb["coordinate_subset_sha256"] == EXPECTED_COORDS_SHA256
    cx = pdb["complexes"]
    assert cx["8W84_DONQ52_parent_DQ25_glia_a2"]["contacts_le_4p5A"]["peptide_pairs"] == 141
    assert cx["8W84_DONQ52_parent_DQ25_glia_a2"]["contacts_le_4p5A"]["total_contact_pairs"] == 341
    assert cx["8W84_DONQ52_parent_DQ25_glia_a2"]["contacts_le_4p0A"]["peptide_pairs"] == 69
    assert cx["6DFX_T1D3_TCR_DQ8_InsB_R3_copy1"]["contacts_le_4p5A"]["peptide_pairs"] == 102
    assert cx["6DFX_T1D3_TCR_DQ8_InsB_R3_copy1"]["contacts_le_4p5A"]["total_contact_pairs"] == 340
    assert cx["6XP6_3C11_Fab_DQ25_glia_a2_copy1"]["contacts_le_4p5A"]["peptide_pairs"] == 66
    assert cx["6XP6_3C11_Fab_DQ25_glia_a2_copy1"]["contacts_le_4p5A"]["total_contact_pairs"] == 298
    assert cx["8VD2_ET650_4_TCR_DQ8_HIP"]["contacts_le_4p5A"]["peptide_pairs"] == 123
    assert cx["8VD2_ET650_4_TCR_DQ8_HIP"]["contacts_le_4p5A"]["total_contact_pairs"] == 398

    mod = _load_verifier()
    raw = json.loads(COORDS_PATH.read_text(encoding="utf-8"))
    b_shifted = [[a[0], a[1], a[2], a[3], a[4] + 50.0, a[5], a[6]] for a in raw["complexes"]["8W84_DONQ52_parent_DQ25_glia_a2"]["binder_atoms"]]
    n_cnt, _, _ = mod._count_heavy_atom_contacts(b_shifted, raw["complexes"]["8W84_DONQ52_parent_DQ25_glia_a2"]["peptide_atoms"], 4.5)
    assert n_cnt == 0


def test_07_ins_provenance_mercodia_0p10_4p00_k562_surrogate_and_clinvar_gnomad() -> None:
    rec = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    pb = rec["part_b_ins_pLeu82Ile_pe2max_elisa_dr4_a1101"]
    assert pb["wt_codon_82"] == "CTG" and pb["edited_codon_82"] == "ATC"
    assert pb["single_nt_ile_outcomes"] == 0 and pb["base_editors_disqualified"] is True
    assert pb["mhci_alleles_scanned_count"] == 9 and "HLA-A*11:01" in pb["mhci_alleles_scanned"]

    a11 = pb["hla_a1101_surrogate_ppi80_88_audit"]
    assert a11["primary_pmid"] == "PMID:29343547"
    assert a11["biological_system"] == "TRANSFECTED_K562_SURROGATE_CELLS"
    assert "PROSPECTIVE" in a11["endogenous_product_cell_elution_status"]
    assert a11["peptide_wt"] == "LALEGSLQK" and a11["peptide_mut"] == "LAIEGSLQK"

    eg = pb["day1_pre_edit_cpeptide_elisa_gate"]
    assert eg["mercodia_10_1136_01_published_operating_range_nmol_L"] == [0.10, 4.00]
    assert "0.10-4.00" in eg["mercodia_spec_note"] and "1.4-1.5" not in eg["mercodia_spec_note"]

    dpb = pb["donor_panel_statistical_bound"]
    assert abs(dpb["exact_one_sided_95pct_U95_for_0_of_12_pct"] - 22.0922) < 1e-3
    assert abs(dpb["exact_one_sided_95pct_U95_for_0_of_4_duplicate_panel_pct"] - 52.7129) < 1e-3

    vdb = pb["external_variant_db_provenance"]
    assert vdb["query_date_utc"] == "2026-12-01"
    cv = vdb["clinvar_query"]
    assert cv["gene_total_variation_ids"] == 255
    assert cv["exact_codon82_variation_count"] == 0
    assert cv["flanking_control_variation_count"] == 6
    assert len(cv["flanking_retrievable_variation_ids"]) == 6
    gn = vdb["gnomad_v4p1_query"]
    assert gn["dataset"].startswith("gnomad_r4")
    assert gn["target_mnv_observed_records"] == 0
    assert len(gn["codon82_covered_alleles"]) == 4
    assert gn["codon82_exome_an_denominator_range"][0] > 1_400_000


def test_08_invvax_preproinsulin_h3_common_cap_and_unrounded_master_parity() -> None:
    rec = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    pd = rec["part_d_invvax_h3_sensitivity_and_master_parity"]
    iv = pd["invvax_evidence_fidelity"]
    assert iv["cnp103_sponsor_antigen_panel"] == ["preproinsulin", "GAD65", "IGRP", "ZnT8"]
    assert "PROSPECTIVE" in iv["prospective_clearance_requirement"]
    assert iv["tak101_7day_half_lives_range"] == [34.3, 84.0]
    assert iv["stage0_prior_strictly_bounded_pct"] == [10.0, 17.0]
    assert all(10.0 <= v <= 17.0 for v in iv["master_contract_invvax_priors_pct"].values())

    led = pd["h3_scenario_input_ledger"]
    assert led["shared_common_h3_cap_baseline_pct"] == 89.0
    assert led["shared_common_h3_cap_full_pct"] == 94.2
    assert abs(led["common_cap_scenario_effect_pct_pp"] - 2.2381) < 1e-4

    p20 = pd["exact_2pow20_parity_wave6_master_contract"]
    assert p20["external_master_contract_verified"] is True
    assert p20["external_master_contract_sha256"] == EXPECTED_MASTER_CONTRACT_SHA256
    assert p20["external_arm_manifest_sha256"] == EXPECTED_ARM_MANIFEST_SHA256
    assert p20["max_unrounded_parity_error_all_c3_scenarios"] < 1e-12
    assert p20["W6_C3_noinv_standalone_A_frozen"]["modular_pct"] == 62.1160
    assert p20["W6_C3_full_standalone_A_frozen"]["modular_pct"] == 63.2079
    assert p20["Sens_C3_full_c3cap_held_0.89"]["modular_pct"] == 60.9698


def test_09_gate34_dual_record_v2_envelope_complete_body_digest_arm_z_and_overflow_guards() -> None:
    mod = _load_verifier()
    arm_manifest, _ = mod.load_and_verify_arm_manifest(ARM_MANIFEST_PATH)
    fx_all = mod._canonical_synthetic_gate34_fixtures()
    evaluators = (
        ("shield", mod.evaluate_gate34_shield_sel),
        ("ins", mod.evaluate_gate34_ins_l82i_elisa_pe2max),
        ("cuff", mod.evaluate_gate34_cuff_v2),
        ("invvax", mod.evaluate_gate34_invvax_recall),
    )

    for name, fn in evaluators:
        fx = fx_all[name]
        # 1. Synthetic fixture MUST NEVER authorize clinical promotion!
        r_syn = fn(fx, arm_manifest)
        assert r_syn["decision"] == "SYNTHETIC_SELF_TEST_PASS" and r_syn["promotion_authorized"] is False

        # 2. Authenticated dual-record WITHOUT store -> HOLD, promotion_authorized=False
        auth_obs, store_rid = mod.make_authenticated_gate34_fixture_and_store(name, arm_manifest=arm_manifest, store_key_mode="record_id")
        r_nostore = fn(auth_obs, arm_manifest, trusted_evidence_store=None)
        assert r_nostore["verdict"] == "HOLD" and r_nostore["promotion_authorized"] is False

        # 3. Upstream-only store (missing current_assay_evidence_record!) -> HOLD, promotion_authorized=False!
        up_rid = auth_obs["upstream_lot_evidence_record"]["record_id"]
        cur_rid = auth_obs["current_assay_evidence_record"]["record_id"]
        r_up_only = fn(auth_obs, arm_manifest, trusted_evidence_store={up_rid: copy.deepcopy(store_rid[up_rid])})
        assert r_up_only["verdict"] == "HOLD" and r_up_only["promotion_authorized"] is False
        r_cur_only = fn(auth_obs, arm_manifest, trusted_evidence_store={cur_rid: copy.deepcopy(store_rid[cur_rid])})
        assert r_cur_only["verdict"] == "HOLD" and r_cur_only["promotion_authorized"] is False

        # 4. Authenticated dual-record WITH verified store (BOTH record_id AND archive_sha256 keying) -> PASS!
        r_auth_rid = fn(auth_obs, arm_manifest, trusted_evidence_store=store_rid)
        assert r_auth_rid["verdict"] == "PASS" and r_auth_rid["decision"] == "PASS" and r_auth_rid["promotion_authorized"] is True
        auth_obs_sha, store_sha = mod.make_authenticated_gate34_fixture_and_store(name, arm_manifest=arm_manifest, store_key_mode="archive_sha256")
        r_auth_sha = fn(auth_obs_sha, arm_manifest, trusted_evidence_store=store_sha)
        assert r_auth_sha["verdict"] == "PASS" and r_auth_sha["promotion_authorized"] is True

        # 5. Arm Z (allogeneic_EnSC) canonical bank_origin interoperability -> PASS!
        z_obs, z_store = mod.make_authenticated_gate34_fixture_and_store(name, arm_id="Z", arm_manifest=arm_manifest)
        assert z_obs["bank_origin"] == "allogeneic_EnSC"
        r_z = fn(z_obs, arm_manifest, trusted_evidence_store=z_store)
        assert r_z["verdict"] == "PASS" and r_z["promotion_authorized"] is True

        # 6. Parent evidence_tier mismatch vs upstream / current assay -> FAIL!
        tier_mis = copy.deepcopy(auth_obs)
        tier_mis["evidence_tier"] = "SYNTHETIC_FIXTURE"
        assert fn(tier_mis, arm_manifest, trusted_evidence_store=store_rid)["verdict"] == "FAIL"
        assert fn(tier_mis, arm_manifest, trusted_evidence_store=store_rid)["promotion_authorized"] is False

        # 7. Parent bank_id mismatch vs upstream / current assay -> FAIL!
        bank_mis = copy.deepcopy(auth_obs)
        bank_mis["bank_id"] = "MCB_DIFFERENT_BANK_999"
        assert fn(bank_mis, arm_manifest, trusted_evidence_store=store_rid)["verdict"] == "FAIL"

        # 8. Arbitrary gate_source on upstream (not GATE-34! Explicitly reject GATE-32 live role collision!) or wrong gate_source on current assay -> FAIL!
        for bad_up_src in ("GATE-0V", "GATE-32"):
            bad_gs_up = copy.deepcopy(auth_obs)
            bad_gs_up["upstream_lot_evidence_record"]["gate_source"] = bad_up_src
            bad_gs_up["upstream_lot_evidence_record"] = mod.seal_evidence_record(bad_gs_up["upstream_lot_evidence_record"])
            s_bad_gs = {**store_rid, bad_gs_up["upstream_lot_evidence_record"]["record_id"]: copy.deepcopy(bad_gs_up["upstream_lot_evidence_record"])}
            r_bad_up = fn(bad_gs_up, arm_manifest, trusted_evidence_store=s_bad_gs)
            assert r_bad_up["verdict"] == "FAIL" and r_bad_up["promotion_authorized"] is False
            if bad_up_src == "GATE-32":
                assert any("LIVE_GATE32_ROLE_COLLISION_REJECTED" in r for r in r_bad_up["reasons"])

        for bad_cur_src in ("GATE-32", "GATE-34", f"GATE-34-{name.upper()}"):
            bad_gs_cur = copy.deepcopy(auth_obs)
            bad_gs_cur["current_assay_evidence_record"]["gate_source"] = bad_cur_src
            bad_gs_cur["current_assay_evidence_record"] = mod.seal_evidence_record(bad_gs_cur["current_assay_evidence_record"])
            s_bad_cur = {**store_rid, bad_gs_cur["current_assay_evidence_record"]["record_id"]: copy.deepcopy(bad_gs_cur["current_assay_evidence_record"])}
            assert fn(bad_gs_cur, arm_manifest, trusted_evidence_store=s_bad_cur)["verdict"] == "FAIL"

        # 9. Conflated construct_manifest_sha256 == canonical_arm_manifest_sha256 -> FAIL!
        confl = copy.deepcopy(auth_obs)
        confl["construct_manifest_sha256"] = EXPECTED_ARM_MANIFEST_SHA256
        assert fn(confl, arm_manifest, trusted_evidence_store=store_rid)["verdict"] == "FAIL"

        # 10. Store-only tamper withholding promotion_authorized=False -> FAIL! (Audit F1 C3 probe)
        tamp_promo = copy.deepcopy(store_rid)
        tamp_promo[up_rid]["promotion_authorized"] = False
        r_tp = fn(auth_obs, arm_manifest, trusted_evidence_store=tamp_promo)
        assert r_tp["verdict"] == "FAIL" and r_tp["promotion_authorized"] is False

        # 11. Re-sealed upstream record with promotion_authorized=False OR authority_scope=BANK_QUALIFICATION_ONLY -> FAIL!
        for mut_fld, mut_val in (("promotion_authorized", False), ("authority_scope", "BANK_QUALIFICATION_ONLY")):
            bad_auth = copy.deepcopy(auth_obs)
            bad_auth["upstream_lot_evidence_record"][mut_fld] = mut_val
            bad_auth["upstream_lot_evidence_record"] = mod.seal_evidence_record(bad_auth["upstream_lot_evidence_record"])
            s_mut = {**store_rid, up_rid: copy.deepcopy(bad_auth["upstream_lot_evidence_record"])}
            r_ba = fn(bad_auth, arm_manifest, trusted_evidence_store=s_mut)
            assert r_ba["verdict"] == "FAIL" and r_ba["promotion_authorized"] is False

        # 12. Complete body digest recomputation: single-field tamper inside stored current_assay record -> FAIL!
        tamp_cur = copy.deepcopy(store_rid)
        tamp_cur[cur_rid]["study_id"] = "TAMPERED_STUDY_ID"
        r_tc = fn(auth_obs, arm_manifest, trusted_evidence_store=tamp_cur)
        assert r_tc["verdict"] == "FAIL" and r_tc["promotion_authorized"] is False

        # 13. Zero-digest, cross-product, cross-lot, bank-origin mismatch -> FAIL!
        zero_dig = copy.deepcopy(auth_obs)
        zero_dig["upstream_lot_evidence_record"]["archive_sha256"] = "0" * 64
        assert fn(zero_dig, arm_manifest, trusted_evidence_store=store_rid)["promotion_authorized"] is False

        cross_prod = copy.deepcopy(auth_obs)
        cross_prod["upstream_lot_evidence_record"]["product_id"] = "ISLET1_WRONG_PRODUCT"
        assert fn(cross_prod, arm_manifest, trusted_evidence_store=store_rid)["verdict"] == "FAIL"

        cross_lot = copy.deepcopy(auth_obs)
        cross_lot["upstream_lot_evidence_record"]["lot_id"] = "DIFFERENT_LOT_999"
        assert fn(cross_lot, arm_manifest, trusted_evidence_store=store_rid)["verdict"] == "FAIL"

        bad_origin = copy.deepcopy(auth_obs)
        bad_origin["upstream_lot_evidence_record"]["bank_origin"] = "wrong_origin_type"
        assert fn(bad_origin, arm_manifest, trusted_evidence_store=store_rid)["verdict"] == "FAIL"

        # 14. Missing manifest, mutated manifest dict, wrong manifest_sha256 -> FAIL!
        assert fn(auth_obs, None, trusted_evidence_store=store_rid)["verdict"] == "FAIL"
        mut_manifest = copy.deepcopy(arm_manifest)
        mut_manifest["arms"]["A"]["shield_eligible"] = True
        assert fn(auth_obs, mut_manifest, trusted_evidence_store=store_rid)["verdict"] == "FAIL"
        bad_msha = copy.deepcopy(auth_obs)
        bad_msha["manifest_sha256"] = "e57a58f682cc3a0045faa1f687ee4acbe309e432599fb741a87e1eb3fa00c150"
        assert fn(bad_msha, arm_manifest, trusted_evidence_store=store_rid)["verdict"] == "FAIL"

        # 15. Design A arm & design_a_exposed=True blocked on ALL FOUR evaluators
        assert fn({**auth_obs, "target_arm_id": "A"}, arm_manifest, trusted_evidence_store=store_rid)["verdict"] == "FAIL"
        assert fn({**auth_obs, "design_a_exposed": True}, arm_manifest, trusted_evidence_store=store_rid)["verdict"] == "FAIL"

        # 16. Malformed IDs, non-dict obs, and 10**400 / 10**600 integer overflow -> structured FAIL (NO exception!)
        for bad_arm in (["B"], {"arm": "B"}, 123):
            r_bad_arm = fn({**auth_obs, "target_arm_id": bad_arm}, arm_manifest, trusted_evidence_store=store_rid)
            assert r_bad_arm["verdict"] == "FAIL" and r_bad_arm["decision"] == "FAIL_MALFORMED_INPUT" and r_bad_arm["promotion_authorized"] is False
        r_nondict = fn([], arm_manifest, trusted_evidence_store=store_rid)  # type: ignore[arg-type]
        assert r_nondict["verdict"] == "FAIL" and r_nondict["promotion_authorized"] is False

    assert mod.evaluate_gate34_shield_sel({**fx_all["shield"], "peak_free_nm": 10 ** 400}, arm_manifest)["decision"] == "FAIL_MALFORMED_INPUT"
    assert mod.evaluate_gate34_ins_l82i_elisa_pe2max({**fx_all["ins"], "gsis_si": 10 ** 600}, arm_manifest)["decision"] == "FAIL_MALFORMED_INPUT"
    assert mod.evaluate_gate34_cuff_v2({**fx_all["cuff"], "monomer_pct": 10 ** 400}, arm_manifest)["decision"] == "FAIL_MALFORMED_INPUT"
    assert mod.evaluate_gate34_invvax_recall({**fx_all["invvax"], "plasma_llod_ng_ml": 10 ** 400}, arm_manifest)["decision"] == "FAIL_MALFORMED_INPUT"


def test_10_gate34_shield_l95_direction_trough_order_1fm_floor_and_q84d_archive_binding() -> None:
    mod = _load_verifier()
    arm_manifest, _ = mod.load_and_verify_arm_manifest(ARM_MANIFEST_PATH)
    fx = mod._canonical_synthetic_gate34_fixtures()["shield"]
    assert mod.evaluate_gate34_shield_sel(fx, arm_manifest)["decision"] == "SYNTHETIC_SELF_TEST_PASS"

    # P0 Review C3 #1 / Audit F6 EXACT PROBE: [7.5, 15.0] uM off-target Kd, 0.5 nM on-target, 611.3188 nM peak -> RO = 7.5366% > 5.6% -> FAIL!
    # Internally consistent archive-driven biological cutoff FAIL legitimately emits official RO = 7.5366%!
    review_probe = _reseal_current_assay(
        mod,
        {
            **fx,
            "on_target_kd_u95_nm": 0.5,
            "off_target_kd_l95_um": 7.5,
            "off_target_kd_u95_um": 15.0,
            "selectivity_ratio_l95": 15000.0,
            "reported_off_target_peak_ro_pct": 7.5366,
        },
        {
            "on_target_kd_u95_nm": 0.5,
            "off_target_kd_l95_um": 7.5,
            "off_target_kd_u95_um": 15.0,
            "selectivity_ratio_l95": 15000.0,
            "reported_off_target_peak_ro_pct": 7.5366,
        },
    )
    r_review = mod.evaluate_gate34_shield_sel(review_probe, arm_manifest)
    assert r_review["verdict"] == "FAIL" and r_review["promotion_authorized"] is False
    assert abs(r_review["pan_dq_peak_ro_pct"] - 7.5366) < 1e-3
    assert any("OFF_TARGET_KD_L95_BELOW_15UM_FAIL" in r for r in r_review["reasons"])
    assert any("PAN_DQ_PEAK_RO_L95_EXCEEDS_5P6_FAIL" in r for r in r_review["reasons"])

    # Audit F6 probe: internally consistent 10.0 uM L95 bound archive -> 5.7610% > 5.6% -> FAIL!
    sol_10um = _reseal_current_assay(
        mod,
        {
            **fx,
            "off_target_kd_l95_um": 10.0,
            "off_target_kd_u95_um": 18.0,
            "selectivity_ratio_l95": 10000.0,
            "reported_off_target_peak_ro_pct": 5.7610,
        },
        {
            "off_target_kd_l95_um": 10.0,
            "off_target_kd_u95_um": 18.0,
            "selectivity_ratio_l95": 10000.0,
            "reported_off_target_peak_ro_pct": 5.7610,
        },
    )
    r_sol10 = mod.evaluate_gate34_shield_sel(sol_10um, arm_manifest)
    assert r_sol10["verdict"] == "FAIL" and abs(r_sol10["pan_dq_peak_ro_pct"] - 5.7610) < 1e-3

    # Optional off_target_kd_u95_um: valid [15.0, 22.0] PASSES, inverted [20.0, 15.0] FAILS!
    assert mod.evaluate_gate34_shield_sel({**fx, "off_target_kd_u95_um": 22.0}, arm_manifest)["decision"] == "SYNTHETIC_SELF_TEST_PASS"
    inv_ci = _reseal_current_assay(
        mod,
        {**fx, "off_target_kd_l95_um": 20.0, "off_target_kd_u95_um": 15.0, "reported_off_target_peak_ro_pct": 2.9659},
        {"off_target_kd_l95_um": 20.0, "off_target_kd_u95_um": 15.0, "reported_off_target_peak_ro_pct": 2.9659},
    )
    r_inv_ci = mod.evaluate_gate34_shield_sel(inv_ci, arm_manifest)
    assert r_inv_ci["verdict"] == "FAIL" and any("OFF_TARGET_KD_INTERVAL_INVERTED_FAIL" in r for r in r_inv_ci["reasons"])
    assert r_inv_ci["pan_dq_peak_ro_pct"] is None
    assert r_inv_ci["shield_statistics_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"

    # Deprecated wrong-direction kd_off_u95_nm field MUST FAIL!
    assert mod.evaluate_gate34_shield_sel({**fx, "kd_off_u95_nm": 15000.0}, arm_manifest)["verdict"] == "FAIL"

    # Strict compartment trough ordering: peak_free_nm >= plasma_trough_free_nm >= dln_trough_free_nm > 0 (Audit F6 & Review C3 #2)
    # Round-11/12 archive-only official statistics: caller-only mutation NEVER contaminates official archive RO (stays 3.9159%), while caller RO (>11.7%) is isolated!
    r_inv1_caller = mod.evaluate_gate34_shield_sel({**fx, "peak_free_nm": 1.0, "plasma_trough_free_nm": 2000.0}, arm_manifest)
    assert r_inv1_caller["verdict"] == "FAIL" and abs(r_inv1_caller["pan_dq_peak_ro_pct"] - 3.9159) < 1e-3
    assert r_inv1_caller["caller_reported_unverified_pan_dq_peak_ro_pct"] > 11.7
    assert r_inv1_caller["shield_statistics_derivation_source"] == "SYNTHETIC_FIXTURE_ARCHIVE_ONLY_CALLER_CONFLICT"
    # Round-12 Audit R11-04: Archive-matched trough inversion (archived trough > peak) is an INTERNAL ARCHIVE CONTRADICTION -> official RO withheld as None!
    inv1_arch = _reseal_current_assay(
        mod,
        {**fx, "peak_free_nm": 1.0, "plasma_trough_free_nm": 2000.0},
        {"peak_free_nm": 1.0, "plasma_trough_free_nm": 2000.0},
    )
    r_inv1 = mod.evaluate_gate34_shield_sel(inv1_arch, arm_manifest)
    assert r_inv1["verdict"] == "FAIL" and r_inv1["pan_dq_peak_ro_pct"] is None
    assert r_inv1["shield_statistics_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
    assert r_inv1["caller_reported_unverified_pan_dq_peak_ro_pct"] > 11.7
    r_inv2 = mod.evaluate_gate34_shield_sel({**fx, "peak_free_nm": 611.3188, "plasma_trough_free_nm": 2000.0}, arm_manifest)
    assert r_inv2["verdict"] == "FAIL" and any("EXPOSURE_ORDERING" in r for r in r_inv2["reasons"])
    # Audit F6 probe: plasma_trough=80 nM, dln_trough=150 nM -> FAIL!
    r_trough_sol = mod.evaluate_gate34_shield_sel({**fx, "plasma_trough_free_nm": 80.0, "dln_trough_free_nm": 150.0}, arm_manifest)
    assert r_trough_sol["verdict"] == "FAIL" and any("PLASMA_TROUGH_LT_DLN_TROUGH" in r for r in r_trough_sol["reasons"])
    # Review C3 #2 probe: plasma_trough=50 nM, dln_trough=109.4573 nM -> FAIL!
    r_trough_review = mod.evaluate_gate34_shield_sel({**fx, "plasma_trough_free_nm": 50.0, "dln_trough_free_nm": 109.4573}, arm_manifest)
    assert r_trough_review["verdict"] == "FAIL" and any("PLASMA_TROUGH_LT_DLN_TROUGH" in r for r in r_trough_review["reasons"])

    # Audit F14 calibrated lower measurement limit & strict finite outputs: on_target_kd_u95_nm = 1e-320 -> FAIL, ZERO inf!
    r_underflow_caller = mod.evaluate_gate34_shield_sel({**fx, "on_target_kd_u95_nm": 1e-320}, arm_manifest)
    assert r_underflow_caller["verdict"] == "FAIL" and r_underflow_caller["promotion_authorized"] is False
    assert r_underflow_caller["caller_reported_unverified_recomputed_selectivity_ratio"] is None
    assert abs(r_underflow_caller["recomputed_selectivity_ratio"] - 15000.0) < 1e-3
    assert any("CALIBRATED_LIMIT" in r for r in r_underflow_caller["reasons"])
    json.dumps(r_underflow_caller, allow_nan=False)  # MUST serialize strictly without NaN/Inf!
    underflow_arch = _reseal_current_assay(
        mod,
        {**fx, "on_target_kd_u95_nm": 1e-320},
        {"on_target_kd_u95_nm": 1e-320},
    )
    r_underflow = mod.evaluate_gate34_shield_sel(underflow_arch, arm_manifest)
    assert r_underflow["verdict"] == "FAIL" and r_underflow["promotion_authorized"] is False
    assert r_underflow["recomputed_selectivity_ratio"] is None
    assert any("CALIBRATED_LIMIT" in r for r in r_underflow["reasons"])
    json.dumps(r_underflow, allow_nan=False)  # MUST serialize strictly without NaN/Inf!
    assert mod.evaluate_gate34_shield_sel({**fx, "on_target_kd_u95_nm": 9.9e-7}, arm_manifest)["verdict"] == "FAIL"

    # Caller-supplied off-target RO deviating from recomputed RO MUST FAIL!
    r_dev = mod.evaluate_gate34_shield_sel({**fx, "reported_off_target_peak_ro_pct": 1.0}, arm_manifest)
    assert r_dev["verdict"] == "FAIL" and any("REPORTED_OFF_TARGET_RO_DEVIATES" in r for r in r_dev["reasons"])

    # Valid Q28D at 2.0 nM requires off_target_kd_l95_um >= 30.0 uM to preserve >= 15,000x conservative ratio
    q28_2nm = _reseal_current_assay(
        mod,
        {**fx, "on_target_kd_u95_nm": 2.0, "off_target_kd_l95_um": 30.0, "selectivity_ratio_l95": 15000.0, "reported_off_target_peak_ro_pct": 1.9970},
        {"on_target_kd_u95_nm": 2.0, "off_target_kd_l95_um": 30.0, "selectivity_ratio_l95": 15000.0, "reported_off_target_peak_ro_pct": 1.9970},
    )
    assert mod.evaluate_gate34_shield_sel(q28_2nm, arm_manifest)["decision"] == "SYNTHETIC_SELF_TEST_PASS"
    assert mod.evaluate_gate34_shield_sel({**fx, "on_target_kd_u95_nm": 2.0, "off_target_kd_l95_um": 15.0}, arm_manifest)["verdict"] == "FAIL"

    # Q84D archive-bound study/regimen check (Review C3 #2): relabeled Q28D dataset MUST FAIL!
    assert mod.evaluate_gate34_shield_sel({**fx, "regimen_id": "Q84D"}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_shield_sel({**fx, "regimen_id": "Q84D", "timed_pk_day": 84}, arm_manifest)["verdict"] == "FAIL"
    q84_ok = _reseal_current_assay(
        mod,
        {
            **fx,
            "study_id": "SHIELD_HUMAN_PK_Q84D_SYNTH_001",
            "regimen_id": "Q84D",
            "timed_pk_day": 84,
            "on_target_kd_u95_nm": 1.0,
            "off_target_kd_l95_um": 15.0,
            "selectivity_ratio_l95": 15000.0,
            "measured_human_pk_verified": True,
            "peak_free_nm": 296.6861,
            "plasma_trough_free_nm": 88.4747,
            "dln_trough_free_nm": 22.4596,
            "reported_off_target_peak_ro_pct": 1.9395,
        },
        {
            "study_id": "SHIELD_HUMAN_PK_Q84D_SYNTH_001",
            "dosing_regimen": "Q84D",
            "human_pk_qualified": True,
            "timed_pk_day": 84,
            "peak_free_nm": 296.6861,
            "plasma_trough_free_nm": 88.4747,
            "dln_trough_free_nm": 22.4596,
            "on_target_kd_u95_nm": 1.0,
            "off_target_kd_l95_um": 15.0,
            "selectivity_ratio_l95": 15000.0,
            "reported_off_target_peak_ro_pct": 1.9395,
        },
    )
    assert mod.evaluate_gate34_shield_sel(q84_ok, arm_manifest)["decision"] == "SYNTHETIC_SELF_TEST_PASS"
    assert mod.evaluate_gate34_shield_sel({**q84_ok, "on_target_kd_u95_nm": 2.0}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_shield_sel({**q84_ok, "measured_human_pk_verified": False}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_shield_sel({**q84_ok, "dln_trough_free_nm": 5.0}, arm_manifest)["verdict"] == "FAIL"

    # Exhaustive recursive single-key deletion audit across ALL SHIELD keys (top-level + nested!)
    paths = _iter_leaf_paths(fx)
    assert len(paths) >= 50
    for p in paths:
        r_del = mod.evaluate_gate34_shield_sel(_delete_path(fx, p), arm_manifest)
        assert r_del["verdict"] in ("HOLD", "FAIL") and r_del["promotion_authorized"] is False, f"SHIELD key deletion did not block: {p}"


def test_11_gate34_ins_governed_kits_analytes_unique_donor_dedup_and_peptidomics_binding() -> None:
    mod = _load_verifier()
    arm_manifest, _ = mod.load_and_verify_arm_manifest(ARM_MANIFEST_PATH)
    fx = mod._canonical_synthetic_gate34_fixtures()["ins"]
    r_ok = mod.evaluate_gate34_ins_l82i_elisa_pe2max(fx, arm_manifest)
    assert r_ok["decision"] == "SYNTHETIC_SELF_TEST_PASS" and r_ok["promotion_authorized"] is False
    assert r_ok["unique_hla_donors_verified"] == 12
    assert abs(r_ok["exact_one_sided_95pct_u95_pct"] - 22.0922) < 1e-3

    # Governed kit catalog allowlist rejects unregistered random kit IDs across ALL 3 platforms (Audit F7)!
    for kit in ("Roche Elecsys", "Mercodia", "Siemens"):
        bad_cat = copy.deepcopy(fx)
        bad_cat["day1_cpeptide_elisa_kit_records"][kit]["kit_catalog_id"] = "RANDOM-UNREGISTERED-KIT-999"
        r_cat = mod.evaluate_gate34_ins_l82i_elisa_pe2max(bad_cat, arm_manifest)
        assert r_cat["verdict"] == "FAIL" and any("UNREGISTERED_CPEP_KIT_CATALOG_ID" in r for r in r_cat["reasons"])

    # Per-kit range checks
    bad_lo = copy.deepcopy(fx)
    bad_lo["day1_cpeptide_elisa_kit_records"]["Mercodia"]["low_conc_nmol_L"] = 0.10
    assert mod.evaluate_gate34_ins_l82i_elisa_pe2max(bad_lo, arm_manifest)["verdict"] == "FAIL"
    bad_hi = copy.deepcopy(fx)
    bad_hi["day1_cpeptide_elisa_kit_records"]["Mercodia"]["diluted_high_conc_nmol_L"] = 4.00
    assert mod.evaluate_gate34_ins_l82i_elisa_pe2max(bad_hi, arm_manifest)["verdict"] == "FAIL"
    bad_rec = copy.deepcopy(fx)
    bad_rec["day1_cpeptide_elisa_kit_records"]["Roche Elecsys"]["diluted_high_conc_recovery_pct"] = 118.0
    assert mod.evaluate_gate34_ins_l82i_elisa_pe2max(bad_rec, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_ins_l82i_elisa_pe2max({**fx, "mercodia_low_end_0p05_verified": False}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_ins_l82i_elisa_pe2max({**fx, "mercodia_dilution_linearity_5p00_verified": False}, arm_manifest)["verdict"] == "FAIL"

    # Governed per-allele target analyte check: arbitrary unrelated string on HLA-A*02:01 MUST FAIL (Review C3 #3 / Audit F7)!
    for bad_pep in ("ARBITRARY_UNRELATED_ANALYTE", "LAIEGSLQKR", "HLVEAIYLV"):
        bad_a02 = copy.deepcopy(fx)
        bad_a02["hla_allele_panel_records"]["HLA-A*02:01"]["peptide_tested"] = bad_pep
        r_pep = mod.evaluate_gate34_ins_l82i_elisa_pe2max(bad_a02, arm_manifest)
        assert r_pep["verdict"] == "FAIL" and any("WRONG_PEPTIDE_TESTED:HLA-A*02:01" in r for r in r_pep["reasons"])

    # EXACT Review C3 #3 / Audit F7 PROBE: 4 donors repeated across all 3 allele panels => len(unique)==4 < 12 -> FAIL, U95 == 52.7129%!
    dup4 = copy.deepcopy(fx)
    shared4 = ["T1D_DUP_001", "T1D_DUP_002", "T1D_DUP_003", "T1D_DUP_004"]
    for al in ("HLA-DRB1*04:01", "HLA-A*02:01", "HLA-A*11:01"):
        dup4["hla_allele_panel_records"][al]["donor_ids"] = list(shared4)
        dup4["hla_allele_panel_records"][al]["donor_count"] = 4
    dup4 = _reseal_current_assay(
        mod,
        dup4,
        {"unique_hla_donor_count": 4, "hla_allele_panel_records": copy.deepcopy(dup4["hla_allele_panel_records"])},
    )
    r_dup4 = mod.evaluate_gate34_ins_l82i_elisa_pe2max(dup4, arm_manifest)
    assert r_dup4["verdict"] == "FAIL" and r_dup4["promotion_authorized"] is False
    assert r_dup4["unique_hla_donors_verified"] == 4
    assert r_dup4["total_hla_donors_verified"] == 4
    assert r_dup4["pooled_allele_panel_observations"] == 12
    assert abs(r_dup4["exact_one_sided_95pct_u95_pct"] - 52.7129) < 1e-3
    assert any("INSUFFICIENT_UNIQUE_HLA_DONORS_AFTER_DEDUPLICATION_FAIL" in r for r in r_dup4["reasons"])

    # Duplicate donor ID inside a single allele panel -> FAIL!
    dup_in = copy.deepcopy(fx)
    dup_in["hla_allele_panel_records"]["HLA-A*11:01"]["donor_ids"] = ["D9", "D9", "D10", "D11"]
    assert mod.evaluate_gate34_ins_l82i_elisa_pe2max(dup_in, arm_manifest)["verdict"] == "FAIL"

    # Insufficient per-allele donors & missing HLA-A*11:01 -> FAIL!
    bad_a11_don = copy.deepcopy(fx)
    bad_a11_don["hla_allele_panel_records"]["HLA-A*11:01"]["donor_ids"] = ["T1D_DON_009"]
    bad_a11_don["hla_allele_panel_records"]["HLA-A*11:01"]["donor_count"] = 1
    assert mod.evaluate_gate34_ins_l82i_elisa_pe2max(bad_a11_don, arm_manifest)["verdict"] == "FAIL"
    miss_a11 = copy.deepcopy(fx)
    miss_a11["hla_allele_panel_records"].pop("HLA-A*11:01")
    assert mod.evaluate_gate34_ins_l82i_elisa_pe2max(miss_a11, arm_manifest)["verdict"] == "FAIL"

    # product_cell_peptidomics_verified mismatch vs current_assay_evidence_record -> FAIL; both False -> HOLD!
    assert mod.evaluate_gate34_ins_l82i_elisa_pe2max({**fx, "product_cell_peptidomics_verified": False}, arm_manifest)["verdict"] == "FAIL"
    pcp_hold = _reseal_current_assay(mod, {**fx, "product_cell_peptidomics_verified": False}, {"product_cell_peptidomics_verified": False})
    assert mod.evaluate_gate34_ins_l82i_elisa_pe2max(pcp_hold, arm_manifest)["verdict"] == "HOLD"

    # GY-021 PE2max-only & HLA binding checks
    assert mod.evaluate_gate34_ins_l82i_elisa_pe2max({**fx, "hla_binding_verified": False}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_ins_l82i_elisa_pe2max({**fx, "mlh1dn_used": True}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_ins_l82i_elisa_pe2max({**fx, "editor_class": "PE4max"}, arm_manifest)["verdict"] == "FAIL"

    # Exhaustive recursive single-key deletion audit across ALL INS keys!
    paths = _iter_leaf_paths(fx)
    assert len(paths) >= 100
    for p in paths:
        r_del = mod.evaluate_gate34_ins_l82i_elisa_pe2max(_delete_path(fx, p), arm_manifest)
        assert r_del["verdict"] in ("HOLD", "FAIL") and r_del["promotion_authorized"] is False, f"INS key deletion did not block: {p}"


def test_12_gate34_cuff_3protein_cd200r_gy023_gy025_efferocytosis_pericyte_and_vascular_probes() -> None:
    mod = _load_verifier()
    arm_manifest, _ = mod.load_and_verify_arm_manifest(ARM_MANIFEST_PATH)
    fx = mod._canonical_synthetic_gate34_fixtures()["cuff"]
    assert mod.evaluate_gate34_cuff_v2(fx, arm_manifest)["decision"] == "SYNTHETIC_SELF_TEST_PASS"

    # Exact 3-protein core assembly manifest required
    assert mod.evaluate_gate34_cuff_v2({**fx, "core_cuff_proteins": ["sCR1_v2"]}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_cuff_v2({**fx, "core_cuff_proteins": ["sCR1_v2", "THBD-M406L"]}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_cuff_v2({**fx, "core_cuff_proteins": ["sCR1_v2", "THBD-M406L", "UNNAMED"]}, arm_manifest)["verdict"] == "FAIL"

    # Audit F7 / Live GY-025 EXACT PROBES: explicit 0% efferocytosis or 0% pericyte MUST FAIL (even if archive matches)!
    for fld, bad_val, exp_reason in (
        ("exact_stack_efferocytosis_abs_pct", 0.0, "GY025_EXACT_STACK_EFFEROCYTOSIS_ABS_FAIL"),
        ("exact_stack_efferocytosis_abs_pct", 79.9, "GY025_EXACT_STACK_EFFEROCYTOSIS_ABS_FAIL"),
        ("exact_stack_efferocytosis_pct_of_wt", 0.0, "GY025_EXACT_STACK_EFFEROCYTOSIS_WT_FAIL"),
        ("exact_stack_efferocytosis_pct_of_wt", 69.9, "GY025_EXACT_STACK_EFFEROCYTOSIS_WT_FAIL"),
        ("exact_stack_pericyte_recruitment_pct_of_wt", 0.0, "GY025_EXACT_STACK_PERICYTE_RECRUITMENT_WT_FAIL"),
        ("exact_stack_pericyte_recruitment_pct_of_wt", 69.9, "GY025_EXACT_STACK_PERICYTE_RECRUITMENT_WT_FAIL"),
    ):
        probe = _reseal_current_assay(mod, {**fx, fld: bad_val}, {fld: bad_val})
        res = mod.evaluate_gate34_cuff_v2(probe, arm_manifest)
        assert res["verdict"] == "FAIL" and res["promotion_authorized"] is False
        assert any(exp_reason in r for r in res["reasons"])

    # Exact GY-025 thresholds (80.0 / 70.0 / 70.0) PASS when archive-bound; archive mismatch FAILS!
    edge_ok = _reseal_current_assay(
        mod,
        {**fx, "exact_stack_efferocytosis_abs_pct": 80.0, "exact_stack_efferocytosis_pct_of_wt": 70.0, "exact_stack_pericyte_recruitment_pct_of_wt": 70.0},
        {"exact_stack_efferocytosis_abs_pct": 80.0, "exact_stack_efferocytosis_pct_of_wt": 70.0, "exact_stack_pericyte_recruitment_pct_of_wt": 70.0},
    )
    assert mod.evaluate_gate34_cuff_v2(edge_ok, arm_manifest)["decision"] == "SYNTHETIC_SELF_TEST_PASS"
    assert mod.evaluate_gate34_cuff_v2({**fx, "exact_stack_efferocytosis_abs_pct": 90.0}, arm_manifest)["verdict"] == "FAIL"

    # Co-immobilized CD200R, conjugation yield, fractional unpaired Cys, GY-023, GY-025 complement & vascular
    assert mod.evaluate_gate34_cuff_v2({**fx, "coimmobilized_cd200r_accessibility_verified": False}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_cuff_v2({**fx, "coimmobilized_cd200r_binding_pct_of_unhindered": 40.0}, arm_manifest)["verdict"] == "FAIL"
    bad_cys = copy.deepcopy(fx)
    bad_cys["per_protein_conjugation_records"]["sCR1_v2"]["unpaired_ecd_cys"] = 0.9
    assert mod.evaluate_gate34_cuff_v2(bad_cys, arm_manifest)["decision"] == "FAIL_MALFORMED_INPUT"
    bad_yld = copy.deepcopy(fx)
    bad_yld["per_protein_conjugation_records"]["CD200-ECD"]["conjugation_yield_pct"] = 45.0
    assert mod.evaluate_gate34_cuff_v2(bad_yld, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_cuff_v2({**fx, "paired_igg_depleted_control_included": False}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_cuff_v2({**fx, "intact_serum_total_killing_u95_pct": 18.0}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_cuff_v2({**fx, "paired_igg_attributable_cd16_adcc_u95_pct": 18.0}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_cuff_v2({**fx, "classical_c4b2a_residual_l95_pct": 12.0, "classical_c4b2a_residual_u95_pct": 14.0}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_cuff_v2({**fx, "lectin_c4b2a_residual_l95_pct": 9.0, "lectin_c4b2a_residual_u95_pct": 6.0}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_cuff_v2({**fx, "alternative_c5b9_residual_u95_pct": 20.0}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_cuff_v2({**fx, "overall_20pct_nhs_c5b9_residual_u95_pct": 20.0}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_cuff_v2({**fx, "plvap_iec_morphogenesis_t50_h": 52.0}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_cuff_v2({**fx, "plvap_iec_viability_pct": 60.0}, arm_manifest)["verdict"] == "FAIL"

    # Exhaustive recursive single-key deletion audit across ALL Cuff keys!
    paths = _iter_leaf_paths(fx)
    assert len(paths) >= 80
    for p in paths:
        r_del = mod.evaluate_gate34_cuff_v2(_delete_path(fx, p), arm_manifest)
        assert r_del["verdict"] in ("HOLD", "FAIL") and r_del["promotion_authorized"] is False, f"Cuff key deletion did not block: {p}"


def test_13_gate34_invvax_3dose_schedule_distinct_matrix_assays_and_archive_washout() -> None:
    mod = _load_verifier()
    arm_manifest, _ = mod.load_and_verify_arm_manifest(ARM_MANIFEST_PATH)
    fx = mod._canonical_synthetic_gate34_fixtures()["invvax"]
    assert mod.evaluate_gate34_invvax_recall(fx, arm_manifest)["decision"] == "SYNTHETIC_SELF_TEST_PASS"

    # Review C3 #4 EXACT PROBE: single-dose [-7] or 2-dose [-21, -7] MUST FAIL (even if archive matches)!
    for bad_sched in ([-7], [-21, -7], [-35, -28, -21, -7]):
        probe = _reseal_current_assay(
            mod,
            {**fx, "administration_days": bad_sched, "last_dose_day": max(bad_sched)},
            {"administration_days": bad_sched},
        )
        r_bs = mod.evaluate_gate34_invvax_recall(probe, arm_manifest)
        assert r_bs["verdict"] == "FAIL" and any("EXACTLY_3_ADMINISTRATIONS" in r for r in r_bs["reasons"])

    # Valid alternate 3-dose pre-transplant schedules ([-28, -21, -14], [-21, -14, -7]) PASS when archive-bound!
    for valid_sched in ([-28, -21, -14], [-21, -14, -7]):
        ok_alt = _reseal_current_assay(
            mod,
            {**fx, "administration_days": valid_sched, "last_dose_day": max(valid_sched)},
            {"administration_days": valid_sched, "last_dose_day": max(valid_sched)},
        )
        assert mod.evaluate_gate34_invvax_recall(ok_alt, arm_manifest)["decision"] == "SYNTHETIC_SELF_TEST_PASS"

    # Audit F7 EXACT PROBE: shared assay ID for both matrices OR unregistered assay ID MUST FAIL!
    for p_aid, ln_aid in (
        ("LCMS_INVVAX_PLASMA_V1", "LCMS_INVVAX_PLASMA_V1"),
        ("GENERIC_UNQUALIFIED_ASSAY", "GENERIC_UNQUALIFIED_ASSAY"),
        ("LCMS_INVVAX_LYMPH_NODE_V1", "LCMS_INVVAX_PLASMA_V1"),
        ("RANDOM_PLASMA_ASSAY", "LCMS_INVVAX_LYMPH_NODE_V1"),
        ("LCMS_INVVAX_PLASMA_V1", "RANDOM_LN_ASSAY"),
    ):
        bad_aid = _reseal_current_assay(
            mod,
            {**fx, "plasma_assay_id": p_aid, "lymph_node_assay_id": ln_aid},
            {"plasma_assay_id": p_aid, "lymph_node_assay_id": ln_aid},
        )
        assert mod.evaluate_gate34_invvax_recall(bad_aid, arm_manifest)["verdict"] == "FAIL"

    # Post-transplant / late dosing, bad clearance day, insensitive LLODs, quantitative conc >= LLOD, bad AE grades
    assert mod.evaluate_gate34_invvax_recall({**fx, "administration_days": [-28, -21, 1], "last_dose_day": 1}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_invvax_recall({**fx, "administration_days": [-28, -21, -6], "last_dose_day": -6}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_invvax_recall({**fx, "clearance_sample_day": -7}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_invvax_recall({**fx, "clearance_sample_day": -2}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_invvax_recall({**fx, "plasma_llod_ng_ml": 1e6}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_invvax_recall({**fx, "plasma_llod_ng_ml": 1e9}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_invvax_recall({**fx, "tissue_llod_ng_g": 1e6}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_invvax_recall({**fx, "tissue_llod_ng_g": 1.5}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_invvax_recall({**fx, "measured_plasma_conc_ng_ml": 0.05}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_invvax_recall({**fx, "measured_tissue_conc_ng_g": 0.10}, arm_manifest)["verdict"] == "FAIL"
    assert mod.evaluate_gate34_invvax_recall({**fx, "max_ae_grade": -1}, arm_manifest)["decision"] == "FAIL_MALFORMED_INPUT"
    assert mod.evaluate_gate34_invvax_recall({**fx, "max_ae_grade": 6}, arm_manifest)["decision"] == "FAIL_MALFORMED_INPUT"
    assert mod.evaluate_gate34_invvax_recall({**fx, "max_ae_grade": 0.5}, arm_manifest)["decision"] == "FAIL_MALFORMED_INPUT"

    # Exhaustive recursive single-key deletion audit across ALL InvVax keys!
    paths = _iter_leaf_paths(fx)
    assert len(paths) >= 50
    for p in paths:
        r_del = mod.evaluate_gate34_invvax_recall(_delete_path(fx, p), arm_manifest)
        assert r_del["verdict"] in ("HOLD", "FAIL") and r_del["promotion_authorized"] is False, f"InvVax key deletion did not block: {p}"


def test_14_strict_json_cross_surface_draft_scope_and_per_span_pubmed_quotes() -> None:
    mod = _load_verifier()
    with pytest.raises(ValueError):
        mod.load_strict_json_text('{"a": 1, "a": 2}', "dup")
    with pytest.raises(ValueError):
        mod.load_strict_json_text('{"a": NaN}', "nan")
    with pytest.raises(ValueError):
        mod.load_strict_json_text('{"a": 1e350}', "overflow")

    sc = mod.load_strict_json(SIDE_CONTRACT_PATH)
    gy = mod.load_strict_json(GY035_PATH)
    proto = PROTOCOL_PATH.read_text(encoding="utf-8")
    assert sc["proposal_id"] == "IIP-0057" and sc["decision_id"] == "DEC-138" and sc["gate_id"] == "GATE-36" and sc["graveyard_card_id"] == "GY-035"
    assert gy["graveyard_card_id"] == "GY-035" and gy["severity_level"] == "BLOCK"
    assert sc["zero_lims_touch_compliance"]["deposited_fasta_sha256"] == EXPECTED_FASTA_SHA256
    assert sc["zero_lims_touch_compliance"]["rcsb_coords_sha256"] == EXPECTED_COORDS_SHA256
    assert sc["zero_lims_touch_compliance"]["canonical_arm_manifest_sha256"] == EXPECTED_ARM_MANIFEST_SHA256
    assert sc["zero_lims_touch_compliance"]["canonical_arm_manifest_canonical_json_sha256"] == EXPECTED_ARM_MANIFEST_CANON_SHA256
    assert sc["zero_lims_touch_compliance"]["wave6_master_contract_sha256"] == EXPECTED_MASTER_CONTRACT_SHA256
    assert sc["zero_lims_touch_compliance"]["wave6_master_contract_file_sha256"] == EXPECTED_MASTER_CONTRACT_FILE_SHA256
    for term in (
        "off_target_kd_l95_um", "15,000", "0.10", "4.00", "K562", "7AL7",
        "607.9646", "62.1160", "63.2079", "60.9698", "2.2381",
        "efferocytosis", "pericyte", "lymph_node_assay_id", "v2_round5_unified",
        "viral-receptor-avoidance", "CONFLICTING_TRUSTED_STORE_INDEX_ALIASES", "Product-of-Caps",
    ):
        assert term in proto
    assert "kd_off_u95_nm" not in proto and "Viral-Safe" not in proto

    # Draft length, max line, Review Text #7 / #22 scope hardening, exact template.ts structure & safety checks
    if (ROOT / ".openislet_public_bundle").is_file():
        pytest.skip("Public contract/protocol/graveyard checks passed; private Wave-6 draft dossier and PubMed abstract fixture are excluded from .openislet_public_bundle.")
    assert DRAFT_PATH.is_file()
    txt = DRAFT_PATH.read_text(encoding="utf-8")
    lines = txt.splitlines()
    assert 16000 <= len(txt) <= 24000, f"Draft length {len(txt)} outside [16000, 24000]"
    assert max(len(l) for l in lines) <= 1800
    assert "viral-receptor-avoidance" in txt
    assert "in-silico pre-screened (pending Stage-0 wet-lab qualification)" in txt
    assert "Product-of-Caps (%)" in txt and "74.9586%" in txt and "77.4094%" in txt
    assert "independent-block product of hurdle caps" in txt
    assert "Viral-Safe" not in txt and "viral-safe" not in txt and "pre-checked" not in txt and "kd_off_u95_nm" not in txt

    h1s = [l for l in lines if l.startswith("# ") and not l.startswith("## ")]
    h2s = [l[3:].strip() for l in lines if l.startswith("## ") and not l.startswith("### ")]
    assert len(h1s) == 1
    assert h2s == ["Evidence", "What I propose changing", "How this could be wrong", "Cheapest way to check it", "AI tools used"]
    for fld in ("**Type:**", "**Claim in one sentence:**", "**In plain English:**", "**Affects test:**", "**Affects design:**"):
        assert fld in txt

    assert not [w for w in txt.split() if "@" in w and "." in w.split("@")[-1]]
    assert not re.search(r'(?:(?:US|AU|CA|NZ)?\$|\u20ac|\u00a3)\s?\d|\b(?:USD|EUR|GBP)\b\s*\d', txt)
    assert not re.search(r'(?:/' + r'Users/|/' + r'home/|/' + r'tmp/)', txt)

    allowed_hosts = {
        "doi.org", "pubmed.ncbi.nlm.nih.gov", "ncbi.nlm.nih.gov", "europepmc.org",
        "biorxiv.org", "medrxiv.org", "arxiv.org", "openislet.org",
        "clinicaltrials.gov", "rcsb.org", "alphafold.ebi.ac.uk",
    }
    for host, path in re.findall(r'https?://([^\s/?#<>()[\]"\'`]+)([^\s<>()[\]"\'`]*)', txt):
        h = host.lower().removeprefix("www.")
        ok = any(h == a or h.endswith("." + a) for a in allowed_hosts) or (
            h in {"github.com", "raw.githubusercontent.com"} and path.lower().startswith("/openislet")
        )
        assert ok, f"Disallowed URL host in draft: {host}{path}"

    scrubbed = re.sub(r"https?://\S+|\b10\.\d{4,9}/\S+|\bPMC\d{5,9}\b|\b\d{5,9}\b", " ", txt)
    assert not re.search(r"(?<!\d)(?:\+?\d[\s().-]?){9,14}\d(?!\d)", scrubbed)

    # FAIL-CLOSED SOURCE-BOUND PER-SPAN PUBMED QUOTE ATTRIBUTION TEST (R2-23)
    assert PUBMED_FIXTURE_PATH.is_file(), "Missing verified PubMed abstract fixture (fail-closed)"
    assert hashlib.sha256(PUBMED_FIXTURE_PATH.read_bytes()).hexdigest() == EXPECTED_PUBMED_FIXTURE_SHA256
    fixture_rows = json.loads(PUBMED_FIXTURE_PATH.read_text(encoding="utf-8"))
    abstracts_by_pmid = {
        str(row["pmid"]): re.sub(r"\s+", " ", row["abstract"]).strip()
        for row in fixture_rows
        if row.get("pmid") and row.get("abstract")
    }
    assert len(abstracts_by_pmid) == 31

    cited_pmids = set(re.findall(r"\bPMID:(\d{5,9})\b", txt))
    assert len(cited_pmids) >= 20
    assert cited_pmids.issubset(set(abstracts_by_pmid.keys())), f"Draft cites unverified PMIDs: {cited_pmids - set(abstracts_by_pmid.keys())}"

    efetch_by_pmid: dict[str, str] = {}
    if SHARED_EFETCH_60_PATH.is_file():
        for row in json.loads(SHARED_EFETCH_60_PATH.read_text(encoding="utf-8")):
            if row.get("pmid") and row.get("abstract"):
                efetch_by_pmid[str(row["pmid"])] = re.sub(r"\s+", " ", row["abstract"]).strip()

    checked_quotes = 0
    for li, line in enumerate(lines, 1):
        for m in re.finditer(r'"([^"]{25,})"', line):
            q_norm = re.sub(r"\s+", " ", m.group(1)).strip()
            pre = line[: m.start()]
            pre_pmids = re.findall(r"PMID:(\d{5,9})", pre)
            assert pre_pmids, f"Line {li} verbatim quote lacks immediately preceding PMID: {q_norm!r}"
            attributed_pmid = pre_pmids[-1]
            assert attributed_pmid in abstracts_by_pmid, f"Unknown PMID:{attributed_pmid} on line {li}"
            assert q_norm in abstracts_by_pmid[attributed_pmid], (
                f"Per-span quote mismatch on line {li} for PMID:{attributed_pmid}: {q_norm!r}"
            )
            if attributed_pmid in efetch_by_pmid:
                assert q_norm in efetch_by_pmid[attributed_pmid], (
                    f"Per-span quote mismatch vs shared efetch_60.json for PMID:{attributed_pmid}: {q_norm!r}"
                )
            checked_quotes += 1
    assert checked_quotes == 16, f"Expected exactly 16 source-bound verified quotes, found {checked_quotes}"

    # Zero bytecode or pytest cache leakage inside package tree
    assert list(ROOT.rglob("*.pyc")) == []
    assert [p for p in ROOT.rglob("__pycache__") if p.is_dir()] == []
    assert [p for p in ROOT.rglob(".pytest_cache") if p.is_dir()] == []


def test_15_round5_archive_derived_zero_tolerance_and_contradiction_closures() -> None:
    """Exact Round-5 regression suite closing Review #4 and Audit R4-05 across ALL 4 Gate 34 evaluators."""
    mod = _load_verifier()
    arm_manifest, _ = mod.load_and_verify_arm_manifest(ARM_MANIFEST_PATH)

    def _reseal_auth_cur(
        obs_base: dict[str, Any],
        cur_updates: dict[str, Any],
        *,
        parent_updates: dict[str, Any] | None = None,
    ) -> tuple[dict[str, Any], dict[str, dict[str, Any]]]:
        o = copy.deepcopy(obs_base)
        if parent_updates:
            o.update(copy.deepcopy(parent_updates))
        c = copy.deepcopy(o["current_assay_evidence_record"])
        c.update(copy.deepcopy(cur_updates))
        o["current_assay_evidence_record"] = mod.seal_evidence_record(c)
        st = mod.build_trusted_store_for_obs(o, store_key_mode="record_id")
        return o, st

    # --- 1. SHIELD (GATE-34-SHIELD): Review #4 (100% vs 1.2%) + Audit R4-05 (10% vs 1.2%; 14.9999999995 uM vs 15.0 uM) ---
    sh_ok, sh_st = mod.make_authenticated_gate34_fixture_and_store("shield", arm_manifest=arm_manifest)
    assert mod.evaluate_gate34_shield_sel(sh_ok, arm_manifest, trusted_evidence_store=sh_st)["promotion_authorized"] is True

    for adv_cur in (
        {"apc_cytotoxicity_u95_pct": 10.0},
        {"apc_cytotoxicity_u95_pct": 100.0},
        {"off_target_apc_killing_u95_pct": 10.0},
        {"fc_adcc_cdc_pct": 5.0},
        {"tcell_inhibition_l95_pct": 40.0},
        {"sec_mals_monomer_pct": 80.0},
        {"ce_sds_heterodimer_pct": 80.0},
        {"format_id": "UNFORMULATED_6P5KDA_MINIPROTEIN"},
        {"periodic_pk_converged": False},
        {"gmp_lot_count": 0},
        {"donor_hla_dq_panel_n": 0},
        {"off_target_negative_states_tested": 0},
    ):
        o, st = _reseal_auth_cur(sh_ok, adv_cur)
        r = mod.evaluate_gate34_shield_sel(o, arm_manifest, trusted_evidence_store=st)
        assert r["verdict"] in ("FAIL", "HOLD") and r["promotion_authorized"] is False, f"SHIELD archive bypass: {adv_cur}"
        if "periodic_pk_converged" not in adv_cur:
            assert r["verdict"] == "FAIL", f"SHIELD adverse archive should FAIL: {adv_cur}"

    # Zero threshold-crossing tolerance on SHIELD off_target_kd_l95_um = 14.9999999995 (archive only AND both!)
    for p_upd in (None, {"off_target_kd_l95_um": 14.9999999995}):
        o_eps, st_eps = _reseal_auth_cur(sh_ok, {"off_target_kd_l95_um": 14.9999999995}, parent_updates=p_upd)
        r_eps = mod.evaluate_gate34_shield_sel(o_eps, arm_manifest, trusted_evidence_store=st_eps)
        assert r_eps["verdict"] == "FAIL" and r_eps["promotion_authorized"] is False
        assert any("OFF_TARGET_KD_L95_BELOW_15UM_FAIL" in reason for reason in r_eps["reasons"])

    # --- 2. INS (GATE-34-INS): Review #4 (bystander 100% vs 0%) + Audit R4-05 (GSIS 1.0 vs 3.4; 4 archived unique donors vs 12) ---
    ins_ok, ins_st = mod.make_authenticated_gate34_fixture_and_store("ins", arm_manifest=arm_manifest)
    assert mod.evaluate_gate34_ins_l82i_elisa_pe2max(ins_ok, arm_manifest, trusted_evidence_store=ins_st)["promotion_authorized"] is True

    bad_elisa_cur = copy.deepcopy(ins_ok["current_assay_evidence_record"]["day1_cpeptide_elisa_kit_records"])
    bad_elisa_cur["Mercodia"]["low_conc_recovery_pct"] = 50.0
    for adv_cur in (
        {"gsis_si": 1.0},
        {"gsis_stimulation_index": 1.0},
        {"per_lot_bystander_edit_pct": 100.0},
        {"bystander_edit_rate_pct": 100.0},
        {"rna_splicing_delta_psi_pct": 10.0},
        {"proinsulin_to_insulin_ratio_vs_wt": 3.0},
        {"gsis_pct_of_wt": 50.0},
        {"hip_reduction_pct": 20.0},
        {"mlh1dn_used": True},
        {"editor_class": "PE4max"},
        {"mercodia_low_end_0p05_verified": False},
        {"mercodia_dilution_linearity_5p00_verified": False},
        {"day1_cpeptide_elisa_kit_records": bad_elisa_cur},
        {"elisa_recovery_pct": 50.0},
        {"dilution_linearity_pct": 50.0},
        {"elisa_kit_id": "UNREGISTERED-KIT-999"},
    ):
        o, st = _reseal_auth_cur(ins_ok, adv_cur)
        r = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o, arm_manifest, trusted_evidence_store=st)
        assert r["verdict"] == "FAIL" and r["promotion_authorized"] is False, f"INS archive bypass: {adv_cur}"

    # EXACT Audit R4-05 INS archived donor-roster probe: archive has 4 unique donors while summary & caller claim 12!
    arch4_panels = copy.deepcopy(ins_ok["current_assay_evidence_record"]["hla_allele_panel_records"])
    for al in ("HLA-DRB1*04:01", "HLA-A*02:01", "HLA-A*11:01"):
        arch4_panels[al]["donor_ids"] = ["ARCH_DON_1", "ARCH_DON_2", "ARCH_DON_3", "ARCH_DON_4"]
        arch4_panels[al]["donor_count"] = 4
    for roster_key in ("hla_allele_panel_records", "per_allele_panels"):
        o4, st4 = _reseal_auth_cur(ins_ok, {roster_key: copy.deepcopy(arch4_panels), "unique_hla_donor_count": 12})
        r4 = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o4, arm_manifest, trusted_evidence_store=st4)
        assert r4["verdict"] == "FAIL" and r4["promotion_authorized"] is False
        if roster_key == "hla_allele_panel_records":
            assert r4["unique_hla_donors_verified"] == 4
            assert r4["total_hla_donors_verified"] == 4
            assert abs(r4["exact_one_sided_95pct_u95_pct"] - 52.7129) < 1e-3
            assert r4["ins_statistics_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"
        else:
            # Round-11 Audit R10-03 State 2: conflicting primary (12) vs alias (4) rosters inside the SAME archive withholds verified stats!
            assert r4["unique_hla_donors_verified"] is None
            assert r4["total_hla_donors_verified"] is None
            assert r4["exact_one_sided_95pct_u95_pct"] is None
            assert r4["ins_statistics_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
        assert any("INSUFFICIENT_UNIQUE_HLA_DONORS_AFTER_DEDUPLICATION_FAIL" in reason for reason in r4["reasons"])
        assert any("INS_ARCHIVE_SUMMARY_UNIQUE_DONOR_COUNT_MISMATCH" in reason for reason in r4["reasons"])

    # --- 3. CUFF (GATE-34-CUFF): Review #4 (serum killing 100% vs 3.2%) + Audit R4-05 (C4b2a 14% vs 2%; efferocytosis 79.9999995% vs 80%) ---
    cuff_ok, cuff_st = mod.make_authenticated_gate34_fixture_and_store("cuff", arm_manifest=arm_manifest)
    assert mod.evaluate_gate34_cuff_v2(cuff_ok, arm_manifest, trusted_evidence_store=cuff_st)["promotion_authorized"] is True

    bad_conj_cur = copy.deepcopy(cuff_ok["current_assay_evidence_record"]["per_protein_conjugation_records"])
    bad_conj_cur["sCR1_v2"]["unpaired_ecd_cys"] = 2
    for adv_cur in (
        {"intact_serum_total_killing_u95_pct": 100.0},
        {"serum_killing_u95_pct": 100.0},
        {"classical_c4b2a_residual_l95_pct": 14.0},
        {"classical_c4b2a_l95_pct": 14.0},
        {"paired_igg_attributable_cd16_adcc_u95_pct": 25.0},
        {"cd16_adcc_u95_pct": 25.0},
        {"coimmobilized_cd200r_binding_pct_of_unhindered": 40.0},
        {"cd200r_binding_pct": 40.0},
        {"core_proteins": ["sCR1_v2"]},
        {"fasl_present": True},
        {"fasl_lcms_below_llod": False},
        {"retired_cfh_19_445_absent": False},
        {"bulk_aptt_ratio": 1.50},
        {"pmn_residual_lysis_pct": 25.0},
        {"per_protein_conjugation_records": bad_conj_cur},
    ):
        o, st = _reseal_auth_cur(cuff_ok, adv_cur)
        r = mod.evaluate_gate34_cuff_v2(o, arm_manifest, trusted_evidence_store=st)
        assert r["verdict"] == "FAIL" and r["promotion_authorized"] is False, f"Cuff archive bypass: {adv_cur}"

    # Zero threshold-crossing tolerance on Cuff efferocytosis = 79.9999995% (vs 80.0% parent AND matching both!)
    for p_upd in ({"exact_stack_efferocytosis_abs_pct": 80.0}, {"exact_stack_efferocytosis_abs_pct": 79.9999995}):
        o_eff, st_eff = _reseal_auth_cur(cuff_ok, {"exact_stack_efferocytosis_abs_pct": 79.9999995}, parent_updates=p_upd)
        r_eff = mod.evaluate_gate34_cuff_v2(o_eff, arm_manifest, trusted_evidence_store=st_eff)
        assert r_eff["verdict"] == "FAIL" and r_eff["promotion_authorized"] is False
        assert any("GY025_EXACT_STACK_EFFEROCYTOSIS_ABS_FAIL" in reason for reason in r_eff["reasons"])

    # --- 4. INVVAX (GATE-34-INVVAX): Review #4 (AE 5 vs 0) + Audit R4-05 (AE 2 vs 0; conc 0.05 at LLOD 0.05) ---
    iv_ok, iv_st = mod.make_authenticated_gate34_fixture_and_store("invvax", arm_manifest=arm_manifest)
    assert mod.evaluate_gate34_invvax_recall(iv_ok, arm_manifest, trusted_evidence_store=iv_st)["promotion_authorized"] is True

    for adv_cur in (
        {"max_ae_grade": 2},
        {"max_ae_grade": 5},
        {"day90_cpeptide_retention_pct": 40.0},
        {"lymphocyte_count_pct_of_baseline": 60.0},
        {"treg_tr1_fold_expansion": 0.5},
        {"islet_antigens_suppressed_count": 1},
        {"islet_ag_elispot_drop_pct": 30.0},
        {"viral_vaccine_recall_retention_pct": 50.0},
        {"plasma_conc_day0_ng_ml": 0.05},
        {"lymph_node_conc_day0_ng_ml": 0.10},
        {"lymph_node_llod_ng_ml": 5.0},
    ):
        o, st = _reseal_auth_cur(iv_ok, adv_cur)
        r = mod.evaluate_gate34_invvax_recall(o, arm_manifest, trusted_evidence_store=st)
        assert r["verdict"] == "FAIL" and r["promotion_authorized"] is False, f"InvVax archive bypass: {adv_cur}"

    # Zero threshold-crossing tolerance on InvVax plasma=0.05 at LLOD 0.05 & tissue=0.10 at LLOD 0.10!
    for fld, llod_val, sub_val in (
        ("measured_plasma_conc_ng_ml", 0.05, 0.0499999995),
        ("measured_tissue_conc_ng_g", 0.10, 0.0999999995),
    ):
        for p_upd in ({fld: sub_val}, {fld: llod_val}):
            o_ll, st_ll = _reseal_auth_cur(iv_ok, {fld: llod_val}, parent_updates=p_upd)
            r_ll = mod.evaluate_gate34_invvax_recall(o_ll, arm_manifest, trusted_evidence_store=st_ll)
            assert r_ll["verdict"] == "FAIL" and r_ll["promotion_authorized"] is False
            assert any("CLEARANCE_NOT_BELOW_LLOD" in reason for reason in r_ll["reasons"])


def test_16_round5_alias_consistency_producer_flags_authority_tuples_and_40x_matrix() -> None:
    """Exact Round-5 regression suite closing Review #5, Audit R4-01, and verifying 40/40 eligible + 8/8 Design A matrix."""
    mod = _load_verifier()
    arm_manifest, _ = mod.load_and_verify_arm_manifest(ARM_MANIFEST_PATH)
    evaluators = (
        ("shield", mod.evaluate_gate34_shield_sel),
        ("ins", mod.evaluate_gate34_ins_l82i_elisa_pe2max),
        ("cuff", mod.evaluate_gate34_cuff_v2),
        ("invvax", mod.evaluate_gate34_invvax_recall),
    )

    # 1. Full 40/40 eligible matrix (5 arms x 4 modules x 2 lookup modes) + 20/20 'both' alias mode + 8/8 Design A blocked
    for arm_id in ("B", "X", "Y", "D", "Z"):
        for mod_name, fn in evaluators:
            for mode in ("record_id", "archive_sha256", "both"):
                obs, st = mod.make_authenticated_gate34_fixture_and_store(
                    mod_name, arm_id=arm_id, arm_manifest=arm_manifest, store_key_mode=mode
                )
                r = fn(obs, arm_manifest, trusted_evidence_store=st)
                assert r["decision"] == "PASS" and r["promotion_authorized"] is True, (
                    f"Matrix failure arm={arm_id} mod={mod_name} mode={mode}: {r}"
                )

    for mod_name, fn in evaluators:
        for mode in ("record_id", "archive_sha256"):
            obs_a, st_a = mod.make_authenticated_gate34_fixture_and_store(
                mod_name, arm_id="B", arm_manifest=arm_manifest, store_key_mode=mode
            )
            obs_a["target_arm_id"] = "A"
            r_a = fn(obs_a, arm_manifest, trusted_evidence_store=st_a)
            assert r_a["verdict"] == "FAIL" and r_a["promotion_authorized"] is False

    # 2. Review #5: Conflicting trusted_evidence_store index aliases (record_id vs archive_sha256) MUST FAIL CLOSED!
    for mod_name, fn in evaluators:
        obs_z, st_both = mod.make_authenticated_gate34_fixture_and_store(
            mod_name, arm_id="Z", arm_manifest=arm_manifest, store_key_mode="both"
        )
        assert fn(obs_z, arm_manifest, trusted_evidence_store=st_both)["promotion_authorized"] is True
        for rec_key in ("upstream_lot_evidence_record", "current_assay_evidence_record"):
            rec = obs_z[rec_key]
            for mutate_key in (rec["record_id"], rec["archive_sha256"]):
                bad_st = copy.deepcopy(st_both)
                bad_st[mutate_key]["bank_qualified"] = False
                r_conf = fn(obs_z, arm_manifest, trusted_evidence_store=bad_st)
                assert r_conf["verdict"] == "FAIL" and r_conf["promotion_authorized"] is False
                assert any("CONFLICTING_TRUSTED_STORE_INDEX_ALIASES" in reason for reason in r_conf["reasons"])

    # 3. Audit R4-01: Contradictory producer flags & incoherent authority tuples rejected on BOTH upstream & current records!
    for mod_name, fn in evaluators:
        obs_base, _ = mod.make_authenticated_gate34_fixture_and_store(mod_name, arm_id="Z", arm_manifest=arm_manifest)
        for rec_key in ("upstream_lot_evidence_record", "current_assay_evidence_record"):
            # Affirmative producer flags PASS cleanly
            o_pos = copy.deepcopy(obs_base)
            r_pos_body = copy.deepcopy(o_pos[rec_key])
            r_pos_body.update({
                "physical_qualification_complete": True,
                "release_authorizing": True,
                "modeled_qualification_only": False,
            })
            o_pos[rec_key] = mod.seal_evidence_record(r_pos_body)
            st_pos = mod.build_trusted_store_for_obs(o_pos, store_key_mode="record_id")
            assert fn(o_pos, arm_manifest, trusted_evidence_store=st_pos)["promotion_authorized"] is True

            # Contradictory producer flags MUST ALL FAIL CLOSED!
            for bad_flags in (
                {"physical_qualification_complete": False},
                {"release_authorizing": False},
                {"modeled_qualification_only": True},
                {"qualification_scope": "MODELED_PENDING_PHYSICAL_QUALIFICATION"},
            ):
                o_neg = copy.deepcopy(obs_base)
                r_neg_body = copy.deepcopy(o_neg[rec_key])
                r_neg_body.update(bad_flags)
                o_neg[rec_key] = mod.seal_evidence_record(r_neg_body)
                st_neg = mod.build_trusted_store_for_obs(o_neg, store_key_mode="record_id")
                r_neg = fn(o_neg, arm_manifest, trusted_evidence_store=st_neg)
                assert r_neg["verdict"] == "FAIL" and r_neg["promotion_authorized"] is False, (
                    f"Contradictory flag bypassed mod={mod_name} rec={rec_key} flags={bad_flags}: {r_neg}"
                )

            # Incoherent (decision, authority_scope, bank_qualified, promotion_authorized) tuples MUST ALL FAIL CLOSED!
            for bad_tuple in (
                {"decision": "PASS", "authority_scope": "BANK_QUALIFICATION_ONLY", "bank_qualified": True, "promotion_authorized": True},
                {"decision": "STAGE_LIMITED_SORT_ONLY", "authority_scope": "CLINICAL_LOT_RELEASE", "bank_qualified": True, "promotion_authorized": True},
                {"decision": "PASS", "authority_scope": "CLINICAL_LOT_RELEASE", "bank_qualified": False, "promotion_authorized": True},
                {"decision": "FAIL", "authority_scope": "CLINICAL_LOT_RELEASE", "bank_qualified": True, "promotion_authorized": True},
            ):
                o_inc = copy.deepcopy(obs_base)
                r_inc_body = copy.deepcopy(o_inc[rec_key])
                r_inc_body.update(bad_tuple)
                o_inc[rec_key] = mod.seal_evidence_record(r_inc_body)
                st_inc = mod.build_trusted_store_for_obs(o_inc, store_key_mode="record_id")
                r_inc = fn(o_inc, arm_manifest, trusted_evidence_store=st_inc)
                assert r_inc["verdict"] == "FAIL" and r_inc["promotion_authorized"] is False
                assert any("INCOHERENT_AUTHORITY_TUPLE" in reason for reason in r_inc["reasons"])

    # Synthetic record claiming bank_qualified=True MUST FAIL CLOSED!
    fx_sh = mod._canonical_synthetic_gate34_fixtures()["shield"]
    syn_bq = copy.deepcopy(fx_sh)
    cur_syn = copy.deepcopy(syn_bq["current_assay_evidence_record"])
    cur_syn["bank_qualified"] = True
    syn_bq["current_assay_evidence_record"] = mod.seal_evidence_record(cur_syn)
    r_syn_bq = mod.evaluate_gate34_shield_sel(syn_bq, arm_manifest)
    assert r_syn_bq["verdict"] == "FAIL" and r_syn_bq["promotion_authorized"] is False
    assert any("SYNTHETIC_CANNOT_QUALIFY_BANK" in reason for reason in r_syn_bq["reasons"])


def test_17_round8_sol_r705_ins_donor_canonical_id_grammar_and_dedup() -> None:
    """Round-8 Audit R7-05 closure: strict canonical ASCII donor ID grammar, formatting normalization & deduplication."""
    mod = _load_verifier()
    arm_manifest, _ = mod.load_and_verify_arm_manifest(ARM_MANIFEST_PATH)
    ins_ok, ins_st = mod.make_authenticated_gate34_fixture_and_store("ins", arm_manifest=arm_manifest)

    def _build_matched_ins(
        panel_donor_map: dict[str, list[str]],
        *,
        reactive_map: dict[str, list[str]] | None = None,
        archive_roster_key: str = "hla_allele_panel_records",
        keep_parent_distinct_12: bool = False,
        claimed_unique_count: int = 12,
    ) -> tuple[dict[str, Any], dict[str, dict[str, Any]]]:
        o = copy.deepcopy(ins_ok)
        panels = copy.deepcopy(o["hla_allele_panel_records"])
        for al, dids in panel_donor_map.items():
            panels[al]["donor_ids"] = list(dids)
            panels[al]["donor_count"] = len(dids)
            if reactive_map is not None and al in reactive_map:
                panels[al]["reactive_donor_ids"] = list(reactive_map[al])
                panels[al]["reactive_donors"] = len(reactive_map[al])
        if not keep_parent_distinct_12:
            o["hla_allele_panel_records"] = copy.deepcopy(panels)
        cur = copy.deepcopy(o["current_assay_evidence_record"])
        cur[archive_roster_key] = copy.deepcopy(panels)
        cur["unique_hla_donor_count"] = claimed_unique_count
        o["current_assay_evidence_record"] = mod.seal_evidence_record(cur)
        up = o["upstream_lot_evidence_record"]
        st = {
            up["record_id"]: copy.deepcopy(up),
            o["current_assay_evidence_record"]["record_id"]: copy.deepcopy(o["current_assay_evidence_record"]),
        }
        return o, st

    # (e) Distinct 12 canonical ASCII donors -> PASS (unique==12, U95==22.0922%)
    r_ctrl = mod.evaluate_gate34_ins_l82i_elisa_pe2max(ins_ok, arm_manifest, trusted_evidence_store=ins_st)
    assert r_ctrl["verdict"] == "PASS" and r_ctrl["decision"] == "PASS" and r_ctrl["promotion_authorized"] is True
    assert r_ctrl["unique_hla_donors_verified"] == 12
    assert r_ctrl["total_hla_donors_verified"] == 12
    assert abs(r_ctrl["exact_one_sided_95pct_u95_pct"] - 22.0922) < 1e-3

    # Distinct 12 canonical donors using allowed ASCII grammar chars [A-Za-z0-9._:-] -> PASS!
    o_alt12, st_alt12 = _build_matched_ins({
        "HLA-DRB1*04:01": ["DONOR-01", "DONOR-02", "DONOR-03", "DONOR-04"],
        "HLA-A*02:01": ["donor.05", "donor.06", "donor.07", "donor.08"],
        "HLA-A*11:01": ["Subj:09", "Subj:10", "Subj:11", "Subj:12"],
    })
    r_alt12 = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_alt12, arm_manifest, trusted_evidence_store=st_alt12)
    assert r_alt12["verdict"] == "PASS" and r_alt12["promotion_authorized"] is True
    assert r_alt12["unique_hla_donors_verified"] == 12
    assert abs(r_alt12["exact_one_sided_95pct_u95_pct"] - 22.0922) < 1e-3

    # (a) 4 donors repeated across 3 panels with whitespace padding -> FAIL (unique==4, U95==52.7129%, NOT 22.0922%)!
    for ws_panels in (
        {
            "HLA-DRB1*04:01": ["DONOR_01", "DONOR_02", "DONOR_03", "DONOR_04"],
            "HLA-A*02:01": [" DONOR_01 ", " DONOR_02 ", " DONOR_03 ", " DONOR_04 "],
            "HLA-A*11:01": ["DONOR_01\t", "DONOR_02\t", "DONOR_03\t", "DONOR_04\t"],
        },
        {
            "HLA-DRB1*04:01": ["DONOR-01", "DONOR-02", "DONOR-03", "DONOR-04"],
            "HLA-A*02:01": ["DONOR 01", "DONOR 02", "DONOR 03", "DONOR 04"],
            "HLA-A*11:01": ["\u00a0DONOR-01\n", "\u00a0DONOR-02\n", "\u00a0DONOR-03\n", "\u00a0DONOR-04\n"],
        },
    ):
        o_ws, st_ws = _build_matched_ins(ws_panels)
        r_ws = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_ws, arm_manifest, trusted_evidence_store=st_ws)
        assert r_ws["verdict"] == "FAIL" and r_ws["promotion_authorized"] is False
        assert r_ws["unique_hla_donors_verified"] == 4
        assert r_ws["total_hla_donors_verified"] == 4
        assert abs(r_ws["exact_one_sided_95pct_u95_pct"] - 52.7129) < 1e-3
        assert any("INS_NONCANONICAL_DONOR_ID_REJECTED" in r for r in r_ws["reasons"])
        assert any("INSUFFICIENT_UNIQUE_HLA_DONORS_AFTER_DEDUPLICATION_FAIL" in r for r in r_ws["reasons"])

    # (b) 4 donors repeated across 3 panels with case variants & separator variants -> FAIL (unique==4, U95==52.7129%)!
    for variant_panels in (
        {
            "HLA-DRB1*04:01": ["DONOR_01", "DONOR_02", "DONOR_03", "DONOR_04"],
            "HLA-A*02:01": ["donor_01", "donor_02", "donor_03", "donor_04"],
            "HLA-A*11:01": ["Donor_01", "Donor_02", "Donor_03", "Donor_04"],
        },
        {
            "HLA-DRB1*04:01": ["DONOR_01", "DONOR_02", "DONOR_03", "DONOR_04"],
            "HLA-A*02:01": ["DONOR-01", "DONOR-02", "DONOR-03", "DONOR-04"],
            "HLA-A*11:01": ["DONOR.01", "DONOR.02", "DONOR.03", "DONOR.04"],
        },
        {
            "HLA-DRB1*04:01": ["DONOR_01", "DONOR_02", "DONOR_03", "DONOR_04"],
            "HLA-A*02:01": ["donor:01", "donor:02", "donor:03", "donor:04"],
            "HLA-A*11:01": ["DONOR01", "DONOR02", "DONOR03", "DONOR04"],
        },
        {
            "HLA-DRB1*04:01": ["DONOR_1", "DONOR_2", "DONOR_3", "DONOR_4"],
            "HLA-A*02:01": ["DONOR_01", "DONOR_02", "DONOR_03", "DONOR_04"],
            "HLA-A*11:01": ["DONOR_001", "DONOR_002", "DONOR_003", "DONOR_004"],
        },
    ):
        o_cv, st_cv = _build_matched_ins(variant_panels)
        r_cv = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_cv, arm_manifest, trusted_evidence_store=st_cv)
        assert r_cv["verdict"] == "FAIL" and r_cv["promotion_authorized"] is False
        assert r_cv["unique_hla_donors_verified"] == 4
        assert r_cv["total_hla_donors_verified"] == 4
        assert abs(r_cv["exact_one_sided_95pct_u95_pct"] - 52.7129) < 1e-3
        assert any("INSUFFICIENT_UNIQUE_HLA_DONORS_AFTER_DEDUPLICATION_FAIL" in r for r in r_cv["reasons"])

    # Case-variant duplicate across panels even with 12 unique donors total NEVER counts as 13 and MUST FAIL!
    o_12plus_case, st_12plus_case = _build_matched_ins(
        {
            "HLA-DRB1*04:01": ["DONOR_01", "DONOR_02", "DONOR_03", "DONOR_04"],
            "HLA-A*02:01": ["donor_01", "DONOR_05", "DONOR_06", "DONOR_07", "DONOR_08"],
            "HLA-A*11:01": ["DONOR_09", "DONOR_10", "DONOR_11", "DONOR_12"],
        },
        claimed_unique_count=12,
    )
    r_12plus = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_12plus_case, arm_manifest, trusted_evidence_store=st_12plus_case)
    assert r_12plus["verdict"] == "FAIL" and r_12plus["promotion_authorized"] is False
    assert r_12plus["unique_hla_donors_verified"] == 12
    assert any("INS_INCONSISTENT_DONOR_ID_FORMATTING_VARIANT" in r for r in r_12plus["reasons"])

    # Within-panel case-variant duplicate MUST FAIL!
    o_inpanel, st_inpanel = _build_matched_ins({
        "HLA-DRB1*04:01": ["DONOR_01", "donor_01", "DONOR_02", "DONOR_03"],
        "HLA-A*02:01": ["DONOR_05", "DONOR_06", "DONOR_07", "DONOR_08"],
        "HLA-A*11:01": ["DONOR_09", "DONOR_10", "DONOR_11", "DONOR_12"],
    })
    r_inpanel = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_inpanel, arm_manifest, trusted_evidence_store=st_inpanel)
    assert r_inpanel["verdict"] == "FAIL" and r_inpanel["promotion_authorized"] is False
    assert r_inpanel["unique_hla_donors_verified"] == 11
    assert any("DUPLICATE_DONOR_ID_WITHIN_ALLELE_PANEL" in r for r in r_inpanel["reasons"])

    # (c) 4 donors repeated with Unicode/NFKC/soft-hyphen/zero-width/Unicode-hyphen variants in BOTH archived roster forms -> FAIL (unique==4, U95==52.7129%)!
    unicode_panel_sets = (
        {
            "HLA-DRB1*04:01": ["DONOR_01", "DONOR_02", "DONOR_03", "DONOR_04"],
            "HLA-A*02:01": ["DONOR_01\u200b", "DONOR_02\u00ad", "DONOR_03\u2060", "DONOR_04\ufeff"],
            "HLA-A*11:01": [
                "\uff24\uff2f\uff2e\uff2f\uff32_\uff10\uff11",
                "\uff24\uff2f\uff2e\uff2f\uff32_\uff10\uff12",
                "\uff24\uff2f\uff2e\uff2f\uff32_\uff10\uff13",
                "\uff24\uff2f\uff2e\uff2f\uff32_\uff10\uff14",
            ],
        },
        {
            "HLA-DRB1*04:01": ["DONOR-01", "DONOR-02", "DONOR-03", "DONOR-04"],
            "HLA-A*02:01": ["DONOR\u201001", "DONOR\u201002", "DONOR\u201003", "DONOR\u201004"],
            "HLA-A*11:01": ["DONOR\u221201\u0301", "DONOR\u221202\u0301", "DONOR\u221203\u0301", "DONOR\u221204\u0301"],
        },
    )
    for roster_key in ("hla_allele_panel_records", "per_allele_panels"):
        for upanels in unicode_panel_sets:
            o_u, st_u = _build_matched_ins(
                upanels,
                archive_roster_key=roster_key,
                keep_parent_distinct_12=(roster_key == "per_allele_panels"),
            )
            r_u = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_u, arm_manifest, trusted_evidence_store=st_u)
            assert r_u["verdict"] == "FAIL" and r_u["promotion_authorized"] is False
            if roster_key == "hla_allele_panel_records":
                assert r_u["unique_hla_donors_verified"] == 4
                assert r_u["total_hla_donors_verified"] == 4
                assert abs(r_u["exact_one_sided_95pct_u95_pct"] - 52.7129) < 1e-3
            else:
                # Round-11 Audit R10-03 State 2: archive has primary (12) vs alias (4) conflict -> withholds official verified stats!
                assert r_u["unique_hla_donors_verified"] is None
                assert r_u["total_hla_donors_verified"] is None
                assert r_u["exact_one_sided_95pct_u95_pct"] is None
                assert r_u["ins_statistics_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
            assert any("INS_NONCANONICAL_DONOR_ID_REJECTED" in r for r in r_u["reasons"])
            assert any("INSUFFICIENT_UNIQUE_HLA_DONORS_AFTER_DEDUPLICATION_FAIL" in r for r in r_u["reasons"])

    # (d) Reactive subset mismatch & noncanonical reactive donor IDs -> FAIL!
    # Also verify Cyrillic homoglyph, leading punctuation, and >64-char donor IDs fail closed!
    for bad_id in ("D\u041eNOR_01", "_DONOR_01", "-DONOR_01", "A" * 65):
        o_badid, st_badid = _build_matched_ins({
            "HLA-DRB1*04:01": [bad_id, "T1D_DON_002", "T1D_DON_003", "T1D_DON_004"],
            "HLA-A*02:01": ["T1D_DON_005", "T1D_DON_006", "T1D_DON_007", "T1D_DON_008"],
            "HLA-A*11:01": ["T1D_DON_009", "T1D_DON_010", "T1D_DON_011", "T1D_DON_012"],
        })
        r_badid = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_badid, arm_manifest, trusted_evidence_store=st_badid)
        assert r_badid["verdict"] == "FAIL" and r_badid["promotion_authorized"] is False
        assert any("INS_NONCANONICAL_DONOR_ID_REJECTED" in r for r in r_badid["reasons"])
    base12 = {
        "HLA-DRB1*04:01": ["T1D_DON_001", "T1D_DON_002", "T1D_DON_003", "T1D_DON_004"],
        "HLA-A*02:01": ["T1D_DON_005", "T1D_DON_006", "T1D_DON_007", "T1D_DON_008"],
        "HLA-A*11:01": ["T1D_DON_009", "T1D_DON_010", "T1D_DON_011", "T1D_DON_012"],
    }
    for bad_react, exp_tok in (
        ([" T1D_DON_001 "], "INS_NONCANONICAL_DONOR_ID_REJECTED"),
        (["T1D_DON_001\u200b"], "INS_NONCANONICAL_DONOR_ID_REJECTED"),
        (["T1D_DON_999\u200b"], "REACTIVE_DONOR_NOT_IN_PANEL_DONOR_IDS"),
        (["T1D-DON-001"], "REACTIVE_DONOR_NOT_IN_PANEL_DONOR_IDS"),
        (["T1D_DON_001", "t1d_don_001"], "DUPLICATE_REACTIVE_DONOR_ID_WITHIN_ALLELE_PANEL"),
    ):
        o_r, st_r = _build_matched_ins(base12, reactive_map={"HLA-DRB1*04:01": bad_react})
        r_r = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_r, arm_manifest, trusted_evidence_store=st_r)
        assert r_r["verdict"] == "FAIL" and r_r["promotion_authorized"] is False
        assert any(exp_tok in reason for reason in r_r["reasons"]), f"Missing {exp_tok} in {r_r['reasons']}"

    # (f) Non-INS Gate 34 modules: noncanonical padded study/assay IDs & optional donor/subject ID lists rejected!
    sh_ok, sh_st = mod.make_authenticated_gate34_fixture_and_store("shield", arm_manifest=arm_manifest)
    sh_pad = copy.deepcopy(sh_ok)
    sh_pad["study_id"] = " SHIELD_PK_SEL_Q28D_SYNTH_001 "
    assert mod.evaluate_gate34_shield_sel(sh_pad, arm_manifest, trusted_evidence_store=sh_st)["verdict"] == "FAIL"
    sh_dup_ids = copy.deepcopy(sh_ok)
    sh_dup_ids["donor_hla_dq_ids"] = ["DQ_D1", "dq_d1", "DQ_D2", "DQ_D3", "DQ_D4", "DQ_D5", "DQ_D6", "DQ_D7"]
    assert mod.evaluate_gate34_shield_sel(sh_dup_ids, arm_manifest, trusted_evidence_store=sh_st)["verdict"] == "FAIL"

    cuff_ok, cuff_st = mod.make_authenticated_gate34_fixture_and_store("cuff", arm_manifest=arm_manifest)
    cuff_uni = copy.deepcopy(cuff_ok)
    cuff_uni["adcc_donor_ids"] = ["ADCC_1", "ADCC_2", "ADCC_3", "ADCC_4", "ADCC_5", "ADCC_6", "ADCC_7", "ADCC_8\u200b"]
    assert mod.evaluate_gate34_cuff_v2(cuff_uni, arm_manifest, trusted_evidence_store=cuff_st)["verdict"] == "FAIL"

    iv_ok, iv_st = mod.make_authenticated_gate34_fixture_and_store("invvax", arm_manifest=arm_manifest)
    iv_pad = copy.deepcopy(iv_ok)
    iv_pad["plasma_assay_id"] = "LCMS_INVVAX_PLASMA_V1 "
    assert mod.evaluate_gate34_invvax_recall(iv_pad, arm_manifest, trusted_evidence_store=iv_st)["verdict"] == "FAIL"
    iv_dup_subj = copy.deepcopy(iv_ok)
    iv_dup_subj["subject_ids"] = ["SUBJ_01", "subj-01"]
    assert mod.evaluate_gate34_invvax_recall(iv_dup_subj, arm_manifest, trusted_evidence_store=iv_st)["verdict"] == "FAIL"

    # (g) Protocol doc & side contract document canonical ASCII donor ID grammar!
    sc = mod.load_strict_json(SIDE_CONTRACT_PATH)
    ins_gate = sc["executable_gate_34_subgates"]["Gate_34_INS_L82I_ELISA_PE2MAX"]
    assert ins_gate["canonical_donor_id_grammar"] == mod.CANONICAL_DONOR_ID_PATTERN
    assert ins_gate["canonical_donor_id_ascii_nfkc_no_czm_required"] is True
    assert ins_gate["canonical_donor_id_casefold_and_separator_deduplication_required"] is True
    assert ins_gate["noncanonical_donor_id_fail_code"] == "INS_NONCANONICAL_DONOR_ID_REJECTED"
    proto = PROTOCOL_PATH.read_text(encoding="utf-8")
    assert mod.CANONICAL_DONOR_ID_PATTERN in proto and "INS_NONCANONICAL_DONOR_ID_REJECTED" in proto


def test_18_round9_sol_r806_ins_digit_separator_equivalence_and_roster_issuer() -> None:
    """Round-9 Audit R8-06 closure: separator-first -> numeric-padding-second canonical identity key & shared issuer across both roster forms."""
    mod = _load_verifier()
    arm_manifest, _ = mod.load_and_verify_arm_manifest(ARM_MANIFEST_PATH)

    # 1. Direct unit checks on _canonical_donor_identity_key (strip separators FIRST, normalize leading zeros SECOND!)
    for eq_group, expected_key in (
        (("DONOR_01", "DONOR_0-1", "DONOR_0.1", "DONOR:00-1", "DONOR_0-0-1", "donor_01"), "donor1"),
        (("D-101", "D-10-1", "D-1-01", "D:010-1", "D_1.0.1", "d-101"), "d101"),
        (("0001", "00-01", "0.0.0.1", "0:1", "1"), "1"),
        (("000", "0-0-0", "0"), "0"),
    ):
        for raw_s in eq_group:
            assert mod._canonical_donor_identity_key(raw_s) == expected_key, (
                f"Expected {raw_s!r} -> {expected_key!r}, got {mod._canonical_donor_identity_key(raw_s)!r}"
            )
    assert mod._canonical_donor_identity_key("DONOR_01") != mod._canonical_donor_identity_key("DONOR_10")
    distinct12_keys = {mod._canonical_donor_identity_key(f"DONOR_{i:02d}") for i in range(1, 13)}
    assert len(distinct12_keys) == 12

    def _build_both_mode_ins(
        primary_donor_map: dict[str, list[str]],
        *,
        alias_donor_map: dict[str, list[str]] | None = None,
        include_alias_on_parent: bool = False,
        include_alias_on_archive: bool = True,
        drop_primary_on_archive: bool = False,
        parent_primary_donor_map: dict[str, list[str]] | None = None,
        top_parent_issuer: str | None = None,
        top_archive_issuer: str | None = None,
        primary_issuer: str | None = None,
        alias_issuer: str | None = None,
        per_allele_issuers: dict[str, str] | None = None,
        primary_registry_issuer: str | None = None,
        claimed_unique: int = 12,
        store_key_mode: str = "both",
    ) -> tuple[dict[str, Any], dict[str, dict[str, Any]]]:
        o, _ = mod.make_authenticated_gate34_fixture_and_store(
            "ins", arm_manifest=arm_manifest, store_key_mode=store_key_mode
        )
        base_panels = copy.deepcopy(o["hla_allele_panel_records"])

        def _make_panels(dmap: dict[str, list[str]], issuer: str | None, reg_issuer: str | None = None) -> dict[str, Any]:
            p = copy.deepcopy(base_panels)
            for ifld in mod.INS_DONOR_ISSUER_FIELDS:
                p.pop(ifld, None)
            for al, dids in dmap.items():
                p[al]["donor_ids"] = list(dids)
                p[al]["donor_count"] = len(dids)
                for ifld in mod.INS_DONOR_ISSUER_FIELDS:
                    p[al].pop(ifld, None)
                if per_allele_issuers is not None and al in per_allele_issuers:
                    p[al]["donor_issuer_id"] = per_allele_issuers[al]
            if issuer is not None:
                p["donor_issuer_id"] = issuer
            if reg_issuer is not None:
                p["registry_issuer_id"] = reg_issuer
            return p

        p_arch_main = _make_panels(primary_donor_map, primary_issuer, primary_registry_issuer)
        p_parent_main = _make_panels(
            parent_primary_donor_map if parent_primary_donor_map is not None else primary_donor_map,
            primary_issuer,
            primary_registry_issuer,
        )
        o["hla_allele_panel_records"] = copy.deepcopy(p_parent_main)
        if top_parent_issuer is not None:
            o["donor_issuer_id"] = top_parent_issuer

        p_alias = _make_panels(
            alias_donor_map if alias_donor_map is not None else primary_donor_map,
            alias_issuer,
        )
        if include_alias_on_parent:
            o["per_allele_panels"] = copy.deepcopy(p_alias)

        cur = copy.deepcopy(o["current_assay_evidence_record"])
        if drop_primary_on_archive:
            cur.pop("hla_allele_panel_records", None)
        else:
            cur["hla_allele_panel_records"] = copy.deepcopy(p_arch_main)
        if include_alias_on_archive:
            cur["per_allele_panels"] = copy.deepcopy(p_alias)
        if top_archive_issuer is not None:
            cur["donor_issuer_id"] = top_archive_issuer
        cur["unique_hla_donor_count"] = claimed_unique
        o["current_assay_evidence_record"] = mod.seal_evidence_record(cur)

        u = o["upstream_lot_evidence_record"]
        c = o["current_assay_evidence_record"]
        if store_key_mode == "both":
            st = {
                u["record_id"]: copy.deepcopy(u),
                u["archive_sha256"]: copy.deepcopy(u),
                c["record_id"]: copy.deepcopy(c),
                c["archive_sha256"]: copy.deepcopy(c),
            }
        elif store_key_mode == "archive_sha256":
            st = {u["archive_sha256"]: copy.deepcopy(u), c["archive_sha256"]: copy.deepcopy(c)}
        else:
            st = {u["record_id"]: copy.deepcopy(u), c["record_id"]: copy.deepcopy(c)}
        return o, st

    distinct12_map = {
        "HLA-DRB1*04:01": ["DONOR_01", "DONOR_02", "DONOR_03", "DONOR_04"],
        "HLA-A*02:01": ["DONOR_05", "DONOR_06", "DONOR_07", "DONOR_08"],
        "HLA-A*11:01": ["DONOR_09", "DONOR_10", "DONOR_11", "DONOR_12"],
    }

    # 2. Exact Audit R8-06 probes: 4 donors with ASCII separator placement inside digit strings -> FAIL (4 donors, U95 52.7129%)!
    digit_sep_4donor_maps = (
        {
            "HLA-DRB1*04:01": ["DONOR_01", "DONOR_02", "DONOR_03", "DONOR_04"],
            "HLA-A*02:01": ["DONOR_0-1", "DONOR_0-2", "DONOR_0-3", "DONOR_0-4"],
            "HLA-A*11:01": ["DONOR_0.1", "DONOR_0.2", "DONOR_0.3", "DONOR_0.4"],
        },
        {
            "HLA-DRB1*04:01": ["D-101", "D-102", "D-103", "D-104"],
            "HLA-A*02:01": ["D-10-1", "D-10-2", "D-10-3", "D-10-4"],
            "HLA-A*11:01": ["D-1-01", "D-1-02", "D-1-03", "D-1-04"],
        },
        {
            "HLA-DRB1*04:01": ["DONOR_01", "DONOR_02", "DONOR_03", "DONOR_04"],
            "HLA-A*02:01": ["DONOR:00-1", "DONOR:00-2", "DONOR:00-3", "DONOR:00-4"],
            "HLA-A*11:01": ["DONOR_0-0-1", "DONOR_0-0-2", "DONOR_0-0-3", "DONOR_0-0-4"],
        },
    )
    for dmap in digit_sep_4donor_maps:
        for mode in ("both", "record_id", "archive_sha256"):
            # (a) hla_allele_panel_records only (with explicit positive archived issuer)
            o_pri, st_pri = _build_both_mode_ins(
                dmap,
                include_alias_on_archive=False,
                primary_issuer=mod.DEFAULT_INS_CANONICAL_ISSUER_ID,
                store_key_mode=mode,
            )
            r_pri = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_pri, arm_manifest, trusted_evidence_store=st_pri)
            assert r_pri["verdict"] == "FAIL" and r_pri["promotion_authorized"] is False
            assert r_pri["unique_hla_donors_verified"] == 4 and r_pri["total_hla_donors_verified"] == 4
            assert abs(r_pri["exact_one_sided_95pct_u95_pct"] - 52.7129) < 1e-3
            assert any("INS_INCONSISTENT_DONOR_ID_FORMATTING_VARIANT" in r for r in r_pri["reasons"])
            assert any("INSUFFICIENT_UNIQUE_HLA_DONORS_AFTER_DEDUPLICATION_FAIL" in r for r in r_pri["reasons"])

            # (b) BOTH hla_allele_panel_records AND per_allele_panels simultaneously (agreeing dual rosters + explicit positive issuer)
            o_both, st_both = _build_both_mode_ins(
                dmap,
                alias_donor_map=dmap,
                include_alias_on_parent=True,
                include_alias_on_archive=True,
                primary_issuer=mod.DEFAULT_INS_CANONICAL_ISSUER_ID,
                alias_issuer=mod.DEFAULT_INS_CANONICAL_ISSUER_ID,
                store_key_mode=mode,
            )
            r_both = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_both, arm_manifest, trusted_evidence_store=st_both)
            assert r_both["verdict"] == "FAIL" and r_both["promotion_authorized"] is False
            assert r_both["unique_hla_donors_verified"] == 4 and r_both["total_hla_donors_verified"] == 4
            assert abs(r_both["exact_one_sided_95pct_u95_pct"] - 52.7129) < 1e-3
            assert any("INS_INCONSISTENT_DONOR_ID_FORMATTING_VARIANT" in r for r in r_both["reasons"])

        # (c) per_allele_panels carries the 4-donor digit-separator variant while primary claims 12 distinct donors (internal archive conflict -> FAIL + official stats withheld as None!)
        o_al, st_al = _build_both_mode_ins(
            distinct12_map,
            alias_donor_map=dmap,
            include_alias_on_archive=True,
            primary_issuer=mod.DEFAULT_INS_CANONICAL_ISSUER_ID,
            alias_issuer=mod.DEFAULT_INS_CANONICAL_ISSUER_ID,
        )
        r_al = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_al, arm_manifest, trusted_evidence_store=st_al)
        assert r_al["verdict"] == "FAIL" and r_al["promotion_authorized"] is False
        assert r_al["unique_hla_donors_verified"] is None and r_al["total_hla_donors_verified"] is None
        assert r_al["exact_one_sided_95pct_u95_pct"] is None
        assert r_al["ins_statistics_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
        assert any("PER_ALLELE_PANELS_CANONICAL_DONOR_SET_MISMATCH" in r for r in r_al["reasons"])

        # (d) per_allele_panels replacing archived hla_allele_panel_records (incomplete archive missing primary roster -> FAIL + official stats withheld as None!)
        o_rep, st_rep = _build_both_mode_ins(
            distinct12_map,
            alias_donor_map=dmap,
            include_alias_on_archive=True,
            drop_primary_on_archive=True,
            primary_issuer=mod.DEFAULT_INS_CANONICAL_ISSUER_ID,
            alias_issuer=mod.DEFAULT_INS_CANONICAL_ISSUER_ID,
        )
        r_rep = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_rep, arm_manifest, trusted_evidence_store=st_rep)
        assert r_rep["verdict"] == "FAIL" and r_rep["promotion_authorized"] is False
        assert r_rep["unique_hla_donors_verified"] is None and r_rep["exact_one_sided_95pct_u95_pct"] is None
        assert any("INSUFFICIENT_UNIQUE_HLA_DONORS_AFTER_DEDUPLICATION_FAIL" in r for r in r_rep["reasons"])

    # 3. Within-panel, 12+1 cross-panel, cross-roster, & parent-vs-archive digit-separator variants ALL FAIL!
    o_wp, st_wp = _build_both_mode_ins(
        {
            "HLA-DRB1*04:01": ["DONOR_01", "DONOR_0-1", "DONOR_02", "DONOR_03"],
            "HLA-A*02:01": ["DONOR_05", "DONOR_06", "DONOR_07", "DONOR_08"],
            "HLA-A*11:01": ["DONOR_09", "DONOR_10", "DONOR_11", "DONOR_12"],
        },
        include_alias_on_archive=False,
        primary_issuer=mod.DEFAULT_INS_CANONICAL_ISSUER_ID,
    )
    r_wp = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_wp, arm_manifest, trusted_evidence_store=st_wp)
    assert r_wp["verdict"] == "FAIL" and r_wp["promotion_authorized"] is False
    assert r_wp["unique_hla_donors_verified"] == 11
    assert any("DUPLICATE_DONOR_ID_WITHIN_ALLELE_PANEL" in r for r in r_wp["reasons"])
    assert any("INS_INCONSISTENT_DONOR_ID_FORMATTING_VARIANT" in r for r in r_wp["reasons"])

    o_12p1, st_12p1 = _build_both_mode_ins(
        {
            "HLA-DRB1*04:01": ["DONOR_01", "DONOR_02", "DONOR_03", "DONOR_04"],
            "HLA-A*02:01": ["DONOR_0-1", "DONOR_05", "DONOR_06", "DONOR_07", "DONOR_08"],
            "HLA-A*11:01": ["DONOR_09", "DONOR_10", "DONOR_11", "DONOR_12"],
        },
        include_alias_on_archive=False,
        primary_issuer=mod.DEFAULT_INS_CANONICAL_ISSUER_ID,
    )
    r_12p1 = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_12p1, arm_manifest, trusted_evidence_store=st_12p1)
    assert r_12p1["verdict"] == "FAIL" and r_12p1["promotion_authorized"] is False
    assert r_12p1["unique_hla_donors_verified"] == 12
    assert any("INS_INCONSISTENT_DONOR_ID_FORMATTING_VARIANT" in r for r in r_12p1["reasons"])

    # Cross-roster formatting discrepancy (same 12 canonical donors, different separator/case between rosters -> FAIL!)
    for alt_fmt_map in (
        {
            "HLA-DRB1*04:01": ["DONOR_0-1", "DONOR_0-2", "DONOR_0-3", "DONOR_0-4"],
            "HLA-A*02:01": ["DONOR_05", "DONOR_06", "DONOR_07", "DONOR_08"],
            "HLA-A*11:01": ["DONOR_09", "DONOR_10", "DONOR_11", "DONOR_12"],
        },
        {
            "HLA-DRB1*04:01": ["donor_01", "donor_02", "donor_03", "donor_04"],
            "HLA-A*02:01": ["DONOR_05", "DONOR_06", "DONOR_07", "DONOR_08"],
            "HLA-A*11:01": ["DONOR_09", "DONOR_10", "DONOR_11", "DONOR_12"],
        },
    ):
        o_xr, st_xr = _build_both_mode_ins(distinct12_map, alias_donor_map=alt_fmt_map, include_alias_on_archive=True)
        r_xr = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_xr, arm_manifest, trusted_evidence_store=st_xr)
        assert r_xr["verdict"] == "FAIL" and r_xr["promotion_authorized"] is False
        assert any("INS_INCONSISTENT_DONOR_ID_FORMATTING_VARIANT" in r for r in r_xr["reasons"])
        assert any("PER_ALLELE_PANELS_ALIAS_MISMATCH" in r for r in r_xr["reasons"])

        # Parent vs archive formatting discrepancy -> FAIL!
        o_pa, st_pa = _build_both_mode_ins(
            distinct12_map, parent_primary_donor_map=alt_fmt_map, include_alias_on_archive=False
        )
        r_pa = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_pa, arm_manifest, trusted_evidence_store=st_pa)
        assert r_pa["verdict"] == "FAIL" and r_pa["promotion_authorized"] is False
        assert any("INS_INCONSISTENT_DONOR_ID_FORMATTING_VARIANT" in r for r in r_pa["reasons"])

    # 4. Positive control: 12 genuinely distinct canonical donors (DONOR_01..DONOR_12) across BOTH rosters & shared issuer -> PASS!
    o_ok, st_ok = _build_both_mode_ins(
        distinct12_map,
        alias_donor_map=distinct12_map,
        include_alias_on_parent=True,
        include_alias_on_archive=True,
        top_parent_issuer="BIOREPO_T1D_V1",
        top_archive_issuer="BIOREPO_T1D_V1",
        primary_issuer="BIOREPO_T1D_V1",
        alias_issuer="BIOREPO_T1D_V1",
        primary_registry_issuer="BIOREPO_T1D_V1",
        store_key_mode="both",
    )
    r_ok = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_ok, arm_manifest, trusted_evidence_store=st_ok)
    assert r_ok["verdict"] == "PASS" and r_ok["decision"] == "PASS" and r_ok["promotion_authorized"] is True
    assert r_ok["unique_hla_donors_verified"] == 12 and r_ok["total_hla_donors_verified"] == 12
    assert abs(r_ok["exact_one_sided_95pct_u95_pct"] - 22.0922) < 1e-3

    # 5. Shared donor issuer identity enforcement across panels, BOTH roster forms, and parent vs archive
    for bad_issuer_kwargs, exp_verdict, exp_reason in (
        ({"primary_issuer": "BIOREPO_A", "alias_issuer": "BIOREPO_B"}, "FAIL", "INS_ROSTER_DONOR_ISSUER_ID_MISMATCH"),
        ({"primary_issuer": "BIOREPO_01", "alias_issuer": "BIOREPO_0-1"}, "FAIL", "INS_ROSTER_DONOR_ISSUER_ID_MISMATCH"),
        ({"primary_issuer": "BIOREPO_A", "alias_issuer": None}, "HOLD", "HOLD_MISSING_ARCHIVED_HLA_REGISTRY_ISSUER:per_allele_panels"),
        ({"primary_issuer": None, "alias_issuer": "BIOREPO_A"}, "HOLD", "HOLD_MISSING_ARCHIVED_HLA_REGISTRY_ISSUER:hla_allele_panel_records"),
        ({"primary_issuer": "BIOREPO_A", "alias_issuer": "BIOREPO_A", "primary_registry_issuer": "BIOREPO_B"}, "FAIL", "INS_INCONSISTENT_DONOR_ISSUER_ID_FAIL"),
        ({"per_allele_issuers": {"HLA-DRB1*04:01": "BIOREPO_A", "HLA-A*02:01": "BIOREPO_B", "HLA-A*11:01": "BIOREPO_A"}}, "FAIL", "INS_INCONSISTENT_DONOR_ISSUER_ID_FAIL"),
        ({"per_allele_issuers": {"HLA-DRB1*04:01": "BIOREPO_A"}}, "FAIL", "INS_PARTIAL_PANEL_DONOR_ISSUER_ID_FAIL"),
        ({"primary_issuer": " BIOREPO_A ", "alias_issuer": " BIOREPO_A "}, "FAIL", "INS_NONCANONICAL_DONOR_ISSUER_ID_REJECTED"),
        ({"primary_issuer": "BIOREPO\u200b_A", "alias_issuer": "BIOREPO\u200b_A"}, "FAIL", "INS_NONCANONICAL_DONOR_ISSUER_ID_REJECTED"),
        ({"primary_issuer": "BIOREPO_B", "alias_issuer": "BIOREPO_B", "top_parent_issuer": "BIOREPO_A", "top_archive_issuer": "BIOREPO_B"}, "FAIL", "INS_ASSAY_BINDING_MISMATCH:donor_issuer_id"),
        ({"primary_issuer": "BIOREPO_B", "alias_issuer": "BIOREPO_B", "top_parent_issuer": "BIOREPO_A", "top_archive_issuer": None}, "FAIL", "INS_ASSAY_BINDING_MISMATCH:donor_issuer_id"),
    ):
        o_iss, st_iss = _build_both_mode_ins(distinct12_map, include_alias_on_archive=True, **bad_issuer_kwargs)
        r_iss = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_iss, arm_manifest, trusted_evidence_store=st_iss)
        assert r_iss["verdict"] == exp_verdict and r_iss["promotion_authorized"] is False, (
            f"Issuer probe unexpected result for {bad_issuer_kwargs}: {r_iss}"
        )
        assert any(exp_reason in reason for reason in r_iss["reasons"]), f"Expected {exp_reason} in {r_iss['reasons']}"

    # 6. Non-INS Gate 34 modules also apply separator-first -> numeric-padding-second canonical identity key!
    sh_ok, sh_st = mod.make_authenticated_gate34_fixture_and_store("shield", arm_manifest=arm_manifest)
    sh_dsep = copy.deepcopy(sh_ok)
    sh_dsep["donor_hla_dq_ids"] = ["DQ_01", "DQ_0-1", "DQ_02", "DQ_03", "DQ_04", "DQ_05", "DQ_06", "DQ_07"]
    assert mod.evaluate_gate34_shield_sel(sh_dsep, arm_manifest, trusted_evidence_store=sh_st)["verdict"] == "FAIL"

    cuff_ok, cuff_st = mod.make_authenticated_gate34_fixture_and_store("cuff", arm_manifest=arm_manifest)
    cuff_dsep = copy.deepcopy(cuff_ok)
    cuff_dsep["adcc_donor_ids"] = ["ADCC_01", "ADCC_0.1", "ADCC_02", "ADCC_03", "ADCC_04", "ADCC_05", "ADCC_06", "ADCC_07"]
    assert mod.evaluate_gate34_cuff_v2(cuff_dsep, arm_manifest, trusted_evidence_store=cuff_st)["verdict"] == "FAIL"

    iv_ok, iv_st = mod.make_authenticated_gate34_fixture_and_store("invvax", arm_manifest=arm_manifest)
    iv_dsep = copy.deepcopy(iv_ok)
    iv_dsep["subject_ids"] = ["SUBJ-101", "SUBJ-10-1"]
    assert mod.evaluate_gate34_invvax_recall(iv_dsep, arm_manifest, trusted_evidence_store=iv_st)["verdict"] == "FAIL"

    # 7. Side contract & protocol doc document Round-9 ordered equivalence & shared roster issuer identity!
    sc = mod.load_strict_json(SIDE_CONTRACT_PATH)
    ins_gate = sc["executable_gate_34_subgates"]["Gate_34_INS_L82I_ELISA_PE2MAX"]
    assert ins_gate["canonical_donor_id_equivalence_order"] == mod.CANONICAL_DONOR_EQUIVALENCE_ORDER
    assert ins_gate["inconsistent_donor_id_formatting_fail_code"] == "INS_INCONSISTENT_DONOR_ID_FORMATTING_VARIANT"
    assert ins_gate["shared_donor_issuer_identity_across_rosters_required"] is True
    assert ins_gate["roster_forms_reconciled"] == ["hla_allele_panel_records", "per_allele_panels"]
    proto = PROTOCOL_PATH.read_text(encoding="utf-8")
    assert "INS_INCONSISTENT_DONOR_ID_FORMATTING_VARIANT" in proto and "donor_issuer_id" in proto


def test_19_round10_sol_r904_ins_mandatory_positive_canonical_issuer_and_archive_hold() -> None:
    """Round-10 Audit R9-04 closure: require a positive canonical ASCII issuer on EVERY present INS roster form; HOLD if archive omits (never treat None == None as equivalent)."""
    mod = _load_verifier()
    arm_manifest, _ = mod.load_and_verify_arm_manifest(ARM_MANIFEST_PATH)

    distinct12_map = {
        "HLA-DRB1*04:01": ["DONOR_01", "DONOR_02", "DONOR_03", "DONOR_04"],
        "HLA-A*02:01": ["DONOR_05", "DONOR_06", "DONOR_07", "DONOR_08"],
        "HLA-A*11:01": ["DONOR_09", "DONOR_10", "DONOR_11", "DONOR_12"],
    }

    _OMIT = object()

    def _strip_issuers(d: dict[str, Any]) -> None:
        for fld in mod.INS_DONOR_ISSUER_FIELDS:
            d.pop(fld, None)

    def _apply_roster_issuer(
        panels: dict[str, Any],
        issuer_val: Any,
        *,
        field_name: str = "hla_registry_issuer",
        extra_field: tuple[str, Any] | None = None,
        per_allele_val: Any = _OMIT,
    ) -> dict[str, Any]:
        p = copy.deepcopy(panels)
        _strip_issuers(p)
        for al in mod.MANDATORY_INS_HLA_ALLELES:
            _strip_issuers(p[al])
            if per_allele_val is not _OMIT:
                p[al][field_name] = per_allele_val
        if issuer_val is not _OMIT:
            p[field_name] = issuer_val
        if extra_field is not None:
            p[extra_field[0]] = extra_field[1]
        return p

    def _build_r10_ins(
        *,
        store_key_mode: str = "record_id",
        obs_primary_issuer: Any = _OMIT,
        obs_alias_issuer: Any = _OMIT,
        cur_primary_issuer: Any = _OMIT,
        cur_alias_issuer: Any = _OMIT,
        include_obs_primary: bool = True,
        include_obs_alias: bool = True,
        include_cur_primary: bool = True,
        include_cur_alias: bool = True,
        obs_primary_field: str = "hla_registry_issuer",
        obs_alias_field: str = "registry_issuer",
        cur_primary_field: str = "hla_registry_issuer",
        cur_alias_field: str = "registry_issuer",
        cur_primary_extra: tuple[str, Any] | None = None,
        cur_primary_per_allele: Any = _OMIT,
        obs_primary_per_allele: Any = _OMIT,
        top_obs_issuer: Any = _OMIT,
        top_cur_issuer: Any = _OMIT,
    ) -> tuple[dict[str, Any], dict[str, dict[str, Any]]]:
        o, _ = mod.make_authenticated_gate34_fixture_and_store(
            "ins", arm_manifest=arm_manifest, store_key_mode=store_key_mode
        )
        _strip_issuers(o)
        base_panels = copy.deepcopy(o["hla_allele_panel_records"])
        _strip_issuers(base_panels)
        for al, dids in distinct12_map.items():
            base_panels[al]["donor_ids"] = list(dids)
            base_panels[al]["donor_count"] = len(dids)
            _strip_issuers(base_panels[al])

        if include_obs_primary:
            o["hla_allele_panel_records"] = _apply_roster_issuer(
                base_panels,
                obs_primary_issuer,
                field_name=obs_primary_field,
                per_allele_val=obs_primary_per_allele,
            )
        else:
            o.pop("hla_allele_panel_records", None)

        if include_obs_alias:
            o["per_allele_panels"] = _apply_roster_issuer(
                base_panels, obs_alias_issuer, field_name=obs_alias_field
            )
        else:
            o.pop("per_allele_panels", None)

        if top_obs_issuer is not _OMIT:
            o["hla_registry_issuer"] = top_obs_issuer

        cur = copy.deepcopy(o["current_assay_evidence_record"])
        _strip_issuers(cur)
        if include_cur_primary:
            cur["hla_allele_panel_records"] = _apply_roster_issuer(
                base_panels,
                cur_primary_issuer,
                field_name=cur_primary_field,
                extra_field=cur_primary_extra,
                per_allele_val=cur_primary_per_allele,
            )
        else:
            cur.pop("hla_allele_panel_records", None)

        if include_cur_alias:
            cur["per_allele_panels"] = _apply_roster_issuer(
                base_panels, cur_alias_issuer, field_name=cur_alias_field
            )
        else:
            cur.pop("per_allele_panels", None)

        if top_cur_issuer is not _OMIT:
            cur["hla_registry_issuer"] = top_cur_issuer

        cur["unique_hla_donor_count"] = 12
        o["current_assay_evidence_record"] = mod.seal_evidence_record(cur)
        u = o["upstream_lot_evidence_record"]
        c = o["current_assay_evidence_record"]
        if store_key_mode == "both":
            st = {
                u["record_id"]: copy.deepcopy(u),
                u["archive_sha256"]: copy.deepcopy(u),
                c["record_id"]: copy.deepcopy(c),
                c["archive_sha256"]: copy.deepcopy(c),
            }
        elif store_key_mode == "archive_sha256":
            st = {u["archive_sha256"]: copy.deepcopy(u), c["archive_sha256"]: copy.deepcopy(c)}
        else:
            st = {u["record_id"]: copy.deepcopy(u), c["record_id"]: copy.deepcopy(c)}
        return o, st

    # 1. Exact Audit R9-04 defect: BOTH current and archived hla_allele_panel_records AND per_allele_panels omit every issuer
    #    across BOTH record_id and archive_sha256 (and both) lookup modes -> MUST HOLD (promotion_authorized=False)!
    for mode in ("record_id", "archive_sha256", "both"):
        for missing_val in (_OMIT, None, ""):
            o_both_omit, st_both_omit = _build_r10_ins(
                store_key_mode=mode,
                obs_primary_issuer=missing_val,
                obs_alias_issuer=missing_val,
                cur_primary_issuer=missing_val,
                cur_alias_issuer=missing_val,
                include_obs_primary=True,
                include_obs_alias=True,
                include_cur_primary=True,
                include_cur_alias=True,
            )
            r = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_both_omit, arm_manifest, trusted_evidence_store=st_both_omit)
            assert r["verdict"] == "HOLD" and r["decision"] == "HOLD", f"Expected HOLD for mode={mode} val={missing_val!r}: {r}"
            assert r["promotion_authorized"] is False
            # Round-11 Audit R10-03 State 1: missing archived issuer HOLD MUST withhold official verified stats as None!
            assert r["unique_hla_donors_verified"] is None
            assert r["total_hla_donors_verified"] is None
            assert r["total_reactive_donors"] is None
            assert r["exact_one_sided_95pct_u95_pct"] is None
            assert r["ins_statistics_derivation_source"] == "UNVERIFIED_HOLD_MISSING_ARCHIVED_ISSUER"
            assert r["caller_reported_unverified_unique_donors"] == 12
            assert abs(r["caller_reported_unverified_u95_pct"] - 22.0922) < 1e-3
            assert any("HOLD_MISSING_ARCHIVED_HLA_REGISTRY_ISSUER:hla_allele_panel_records" in x for x in r["reasons"])
            assert any("HOLD_MISSING_ARCHIVED_HLA_REGISTRY_ISSUER:per_allele_panels" in x for x in r["reasons"])

    # 2. Single-form archived roster (hla_allele_panel_records ONLY, and per_allele_panels ONLY) omitting issuer -> MUST HOLD!
    for mode in ("record_id", "archive_sha256"):
        for missing_val in (_OMIT, None, ""):
            # (a) hla_allele_panel_records only
            o_pri_only, st_pri_only = _build_r10_ins(
                store_key_mode=mode,
                obs_primary_issuer=missing_val,
                cur_primary_issuer=missing_val,
                include_obs_primary=True,
                include_obs_alias=False,
                include_cur_primary=True,
                include_cur_alias=False,
            )
            r_pri = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_pri_only, arm_manifest, trusted_evidence_store=st_pri_only)
            assert r_pri["verdict"] == "HOLD" and r_pri["decision"] == "HOLD" and r_pri["promotion_authorized"] is False
            assert any("HOLD_MISSING_ARCHIVED_HLA_REGISTRY_ISSUER:hla_allele_panel_records" in x for x in r_pri["reasons"])

            # (b) per_allele_panels only on archive
            o_al_only, st_al_only = _build_r10_ins(
                store_key_mode=mode,
                obs_primary_issuer=missing_val,
                obs_alias_issuer=missing_val,
                cur_alias_issuer=missing_val,
                include_obs_primary=True,
                include_obs_alias=True,
                include_cur_primary=False,
                include_cur_alias=True,
            )
            r_al = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_al_only, arm_manifest, trusted_evidence_store=st_al_only)
            assert r_al["verdict"] == "HOLD" and r_al["decision"] == "HOLD" and r_al["promotion_authorized"] is False
            assert any("HOLD_MISSING_ARCHIVED_HLA_REGISTRY_ISSUER:per_allele_panels" in x for x in r_al["reasons"])

        # (c) Top-level issuer alone WITHOUT roster-level issuer on archived roster -> STILL HOLD!
        o_top_only, st_top_only = _build_r10_ins(
            store_key_mode=mode,
            include_obs_alias=False,
            include_cur_alias=False,
            top_obs_issuer="BIOREPO_T1D_V1",
            top_cur_issuer="BIOREPO_T1D_V1",
        )
        r_top = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_top_only, arm_manifest, trusted_evidence_store=st_top_only)
        assert r_top["verdict"] == "HOLD" and r_top["decision"] == "HOLD" and r_top["promotion_authorized"] is False
        assert any("HOLD_MISSING_ARCHIVED_HLA_REGISTRY_ISSUER:hla_allele_panel_records" in x for x in r_top["reasons"])

    # 3. One form has valid issuer while second present form omits issuer:
    #    - Archive omits on either form -> HOLD!
    #    - Current omits on either form (or single form) when archive establishes one -> FAIL!
    for mode in ("record_id", "archive_sha256"):
        for missing_val in (_OMIT, None, ""):
            # Archive omits per_allele_panels issuer (both when current supplies it and when current mirrors archive)
            for obs_al_val in ("BIOREPO_T1D_V1", missing_val):
                o_a1, st_a1 = _build_r10_ins(
                    store_key_mode=mode,
                    obs_primary_issuer="BIOREPO_T1D_V1",
                    obs_alias_issuer=obs_al_val,
                    cur_primary_issuer="BIOREPO_T1D_V1",
                    cur_alias_issuer=missing_val,
                )
                r_a1 = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_a1, arm_manifest, trusted_evidence_store=st_a1)
                assert r_a1["verdict"] == "HOLD" and r_a1["decision"] == "HOLD" and r_a1["promotion_authorized"] is False
                assert any("HOLD_MISSING_ARCHIVED_HLA_REGISTRY_ISSUER:per_allele_panels" in x for x in r_a1["reasons"])

            # Archive omits hla_allele_panel_records issuer while per_allele_panels carries valid issuer
            for obs_pr_val in ("BIOREPO_T1D_V1", missing_val):
                o_a2, st_a2 = _build_r10_ins(
                    store_key_mode=mode,
                    obs_primary_issuer=obs_pr_val,
                    obs_alias_issuer="BIOREPO_T1D_V1",
                    cur_primary_issuer=missing_val,
                    cur_alias_issuer="BIOREPO_T1D_V1",
                )
                r_a2 = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_a2, arm_manifest, trusted_evidence_store=st_a2)
                assert r_a2["verdict"] == "HOLD" and r_a2["decision"] == "HOLD" and r_a2["promotion_authorized"] is False
                assert any("HOLD_MISSING_ARCHIVED_HLA_REGISTRY_ISSUER:hla_allele_panel_records" in x for x in r_a2["reasons"])

            # Current omits per_allele_panels issuer when archive establishes BIOREPO_T1D_V1 on both -> FAIL!
            o_c1, st_c1 = _build_r10_ins(
                store_key_mode=mode,
                obs_primary_issuer="BIOREPO_T1D_V1",
                obs_alias_issuer=missing_val,
                cur_primary_issuer="BIOREPO_T1D_V1",
                cur_alias_issuer="BIOREPO_T1D_V1",
            )
            r_c1 = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_c1, arm_manifest, trusted_evidence_store=st_c1)
            assert r_c1["verdict"] == "FAIL" and r_c1["promotion_authorized"] is False
            assert any("INS_MISSING_CURRENT_HLA_REGISTRY_ISSUER:per_allele_panels" in x for x in r_c1["reasons"])
            assert any("INS_ROSTER_DONOR_ISSUER_ID_MISMATCH" in x for x in r_c1["reasons"])

            # Current omits hla_allele_panel_records issuer when archive establishes BIOREPO_T1D_V1 on both -> FAIL!
            o_c2, st_c2 = _build_r10_ins(
                store_key_mode=mode,
                obs_primary_issuer=missing_val,
                obs_alias_issuer="BIOREPO_T1D_V1",
                cur_primary_issuer="BIOREPO_T1D_V1",
                cur_alias_issuer="BIOREPO_T1D_V1",
            )
            r_c2 = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_c2, arm_manifest, trusted_evidence_store=st_c2)
            assert r_c2["verdict"] == "FAIL" and r_c2["promotion_authorized"] is False
            assert any("INS_MISSING_CURRENT_HLA_REGISTRY_ISSUER:hla_allele_panel_records" in x for x in r_c2["reasons"])
            assert any("INS_ROSTER_DONOR_ISSUER_ID_MISMATCH" in x for x in r_c2["reasons"])

            # Single-form current omits issuer when single-form archive establishes BIOREPO_T1D_V1 -> FAIL!
            o_c3, st_c3 = _build_r10_ins(
                store_key_mode=mode,
                obs_primary_issuer=missing_val,
                cur_primary_issuer="BIOREPO_T1D_V1",
                include_obs_alias=False,
                include_cur_alias=False,
            )
            r_c3 = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_c3, arm_manifest, trusted_evidence_store=st_c3)
            assert r_c3["verdict"] == "FAIL" and r_c3["promotion_authorized"] is False
            assert any("INS_MISSING_CURRENT_HLA_REGISTRY_ISSUER:hla_allele_panel_records" in x for x in r_c3["reasons"])

    # 4. Archived or current malformed / noncanonical / conflicting issuers -> FAIL!
    for bad_str in ("   ", " BIOREPO_V1 ", "BIOREPO\u200b_V1", "BIOREP\u00d6_V1", "-BIOREPO", "A" * 65):
        o_bad_arch, st_bad_arch = _build_r10_ins(
            obs_primary_issuer=bad_str,
            obs_alias_issuer=bad_str,
            cur_primary_issuer=bad_str,
            cur_alias_issuer=bad_str,
        )
        r_ba = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_bad_arch, arm_manifest, trusted_evidence_store=st_bad_arch)
        assert r_ba["verdict"] == "FAIL" and r_ba["promotion_authorized"] is False
        assert any("INS_NONCANONICAL_DONOR_ISSUER_ID_REJECTED" in x for x in r_ba["reasons"])

    for bad_non_str in (123, True, ["BIOREPO_V1"]):
        o_ns, st_ns = _build_r10_ins(
            obs_primary_issuer="BIOREPO_T1D_V1",
            cur_primary_issuer=bad_non_str,
            include_obs_alias=False,
            include_cur_alias=False,
        )
        r_ns = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_ns, arm_manifest, trusted_evidence_store=st_ns)
        assert r_ns["verdict"] == "FAIL" and r_ns["decision"] == "FAIL_MALFORMED_INPUT" and r_ns["promotion_authorized"] is False

    # Conflicting archived issuers (empty + nonempty on same form, or differing across forms, or current != archive) -> FAIL!
    o_mix_empty, st_mix_empty = _build_r10_ins(
        obs_primary_issuer="BIOREPO_T1D_V1",
        obs_alias_issuer="BIOREPO_T1D_V1",
        cur_primary_issuer="BIOREPO_T1D_V1",
        cur_primary_extra=("registry_issuer", ""),
        cur_alias_issuer="BIOREPO_T1D_V1",
    )
    r_me = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_mix_empty, arm_manifest, trusted_evidence_store=st_mix_empty)
    assert r_me["verdict"] == "FAIL" and r_me["promotion_authorized"] is False
    assert any("INS_INCONSISTENT_DONOR_ISSUER_ID_FAIL" in x for x in r_me["reasons"])

    o_dis, st_dis = _build_r10_ins(
        obs_primary_issuer="BIOREPO_T1D_B",
        obs_alias_issuer="BIOREPO_T1D_B",
        cur_primary_issuer="BIOREPO_T1D_A",
        cur_alias_issuer="BIOREPO_T1D_A",
    )
    r_dis = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_dis, arm_manifest, trusted_evidence_store=st_dis)
    assert r_dis["verdict"] == "FAIL" and r_dis["promotion_authorized"] is False
    assert any("INS_ASSAY_BINDING_MISMATCH:donor_issuer_id" in x for x in r_dis["reasons"])

    # 5. Positive controls: equal explicit positive canonical ASCII issuer on ALL present forms -> PASS!
    for mode in ("record_id", "archive_sha256", "both"):
        # (a) Dual-form matching across hla_registry_issuer / registry_issuer / donor_issuer_id
        for p_fld, a_fld in (
            ("hla_registry_issuer", "hla_registry_issuer"),
            ("registry_issuer", "registry_issuer"),
            ("hla_registry_issuer", "registry_issuer"),
            ("donor_issuer_id", "registry_issuer_id"),
        ):
            o_ok, st_ok = _build_r10_ins(
                store_key_mode=mode,
                obs_primary_issuer="BIOREPO_T1D_V1",
                obs_alias_issuer="BIOREPO_T1D_V1",
                cur_primary_issuer="BIOREPO_T1D_V1",
                cur_alias_issuer="BIOREPO_T1D_V1",
                obs_primary_field=p_fld,
                obs_alias_field=a_fld,
                cur_primary_field=p_fld,
                cur_alias_field=a_fld,
            )
            r_ok = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_ok, arm_manifest, trusted_evidence_store=st_ok)
            assert r_ok["verdict"] == "PASS" and r_ok["decision"] == "PASS" and r_ok["promotion_authorized"] is True
            assert r_ok["unique_hla_donors_verified"] == 12 and abs(r_ok["exact_one_sided_95pct_u95_pct"] - 22.0922) < 1e-3

        # (b) Single-form matching (hla_allele_panel_records only)
        o_s_ok, st_s_ok = _build_r10_ins(
            store_key_mode=mode,
            obs_primary_issuer="BIOREPO_T1D_V1",
            cur_primary_issuer="BIOREPO_T1D_V1",
            include_obs_alias=False,
            include_cur_alias=False,
        )
        r_s_ok = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_s_ok, arm_manifest, trusted_evidence_store=st_s_ok)
        assert r_s_ok["verdict"] == "PASS" and r_s_ok["decision"] == "PASS" and r_s_ok["promotion_authorized"] is True

        # (c) Per-allele positive issuers on all 3 mandatory alleles matching container issuer on alias
        o_pa_ok, st_pa_ok = _build_r10_ins(
            store_key_mode=mode,
            obs_primary_per_allele="BIOREPO_T1D_V1",
            cur_primary_per_allele="BIOREPO_T1D_V1",
            obs_alias_issuer="BIOREPO_T1D_V1",
            cur_alias_issuer="BIOREPO_T1D_V1",
        )
        r_pa_ok = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_pa_ok, arm_manifest, trusted_evidence_store=st_pa_ok)
        assert r_pa_ok["verdict"] == "PASS" and r_pa_ok["decision"] == "PASS" and r_pa_ok["promotion_authorized"] is True

    # 6. Side contract, protocol doc, GY-034, and draft document Round-10 mandatory positive issuer & archive HOLD semantics!
    sc = mod.load_strict_json(SIDE_CONTRACT_PATH)
    ins_gate = sc["executable_gate_34_subgates"]["Gate_34_INS_L82I_ELISA_PE2MAX"]
    assert ins_gate["positive_canonical_issuer_required_every_present_roster_form"] is True
    assert ins_gate["none_equals_none_issuer_equivalence_prohibited"] is True
    assert ins_gate["omitted_archived_issuer_decision"] == "HOLD"
    assert ins_gate["omitted_archived_issuer_hold_code"] == "HOLD_MISSING_ARCHIVED_HLA_REGISTRY_ISSUER"
    assert ins_gate["omitted_current_issuer_vs_archived_fail_code"] == "INS_MISSING_CURRENT_HLA_REGISTRY_ISSUER"
    assert "hla_registry_issuer" in ins_gate["accepted_issuer_fields"]
    assert "registry_issuer" in ins_gate["accepted_issuer_fields"]
    proto = PROTOCOL_PATH.read_text(encoding="utf-8")
    assert "HOLD_MISSING_ARCHIVED_HLA_REGISTRY_ISSUER" in proto and "hla_registry_issuer" in proto
    gy = mod.load_strict_json(GY035_PATH)
    assert "positive canonical ASCII HLA registry issuer" in gy["summary"]
    if not (ROOT / ".openislet_public_bundle").is_file():
        draft_txt = DRAFT_PATH.read_text(encoding="utf-8")
        assert "positive canonical ASCII HLA registry issuer" in draft_txt


def test_20_round11_sol_r1003_ins_archive_only_verified_stats_and_null_on_hold() -> None:
    """Round-11 Audit R10-03 closure: strict 4-state archive-only official statistics (INS + symmetric SHIELD/Cuff/InvVax audit)."""
    mod = _load_verifier()
    arm_manifest, _ = mod.load_and_verify_arm_manifest(ARM_MANIFEST_PATH)

    def _reseal_ins(
        obs_base: dict[str, Any],
        cur_updates: dict[str, Any],
        *,
        store_key_mode: str = "record_id",
        parent_updates: dict[str, Any] | None = None,
    ) -> tuple[dict[str, Any], dict[str, dict[str, Any]]]:
        o = copy.deepcopy(obs_base)
        if parent_updates:
            o.update(copy.deepcopy(parent_updates))
        c = copy.deepcopy(o["current_assay_evidence_record"])
        c.update(copy.deepcopy(cur_updates))
        o["current_assay_evidence_record"] = mod.seal_evidence_record(c)
        st = mod.build_trusted_store_for_obs(o, store_key_mode=store_key_mode)
        return o, st

    for mode in ("record_id", "archive_sha256", "both"):
        # --- State 3: Clean matched positive (0/12 archive == 0/12 caller with explicit issuer) -> PASS ---
        o_clean, st_clean = mod.make_authenticated_gate34_fixture_and_store(
            "ins", arm_manifest=arm_manifest, store_key_mode=mode
        )
        r_clean = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_clean, arm_manifest, trusted_evidence_store=st_clean)
        assert r_clean["verdict"] == "PASS" and r_clean["decision"] == "PASS" and r_clean["promotion_authorized"] is True
        assert r_clean["unique_hla_donors_verified"] == 12
        assert r_clean["total_hla_donors_verified"] == 12
        assert r_clean["pooled_allele_panel_observations"] == 12
        assert r_clean["total_reactive_donors"] == 0
        assert abs(r_clean["exact_one_sided_95pct_u95_pct"] - 22.0922) < 1e-3
        assert r_clean["ins_statistics_derivation_source"] == "AUTHENTICATED_ARCHIVE_ROSTER_VERIFIED"
        assert r_clean["caller_roster_reconciliation_status"] == "MATCHED"
        assert r_clean["caller_reported_unverified_unique_donors"] is None
        assert r_clean["caller_reported_unverified_reactive_donors"] is None
        assert r_clean["caller_reported_unverified_u95_pct"] is None

        # --- State 3b: Archive-driven FAIL (archive itself has 1/12 reactive donors, matching caller) -> FAIL with archive 33.8681% ---
        for auth_envelope_updates in (
            {},
            {
                "decision": "FAIL",
                "authority_scope": "REJECTED_OR_HELD",
                "bank_qualified": False,
                "promotion_authorized": False,
            },
        ):
            p_1of12 = copy.deepcopy(o_clean["hla_allele_panel_records"])
            p_1of12["HLA-DRB1*04:01"]["reactive_donor_ids"] = ["T1D_DON_001"]
            p_1of12["HLA-DRB1*04:01"]["reactive_donors"] = 1
            p_1of12["HLA-DRB1*04:01"]["max_elispot_sfu"] = 65.0
            o_1of12, st_1of12 = _reseal_ins(
                o_clean,
                {"hla_allele_panel_records": copy.deepcopy(p_1of12), **auth_envelope_updates},
                store_key_mode=mode,
                parent_updates={"hla_allele_panel_records": copy.deepcopy(p_1of12)},
            )
            r_1of12 = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_1of12, arm_manifest, trusted_evidence_store=st_1of12)
            assert r_1of12["verdict"] == "FAIL" and r_1of12["promotion_authorized"] is False
            assert r_1of12["unique_hla_donors_verified"] == 12
            assert r_1of12["total_reactive_donors"] == 1
            assert abs(r_1of12["exact_one_sided_95pct_u95_pct"] - 33.8681) < 1e-3
            assert r_1of12["ins_statistics_derivation_source"] == "AUTHENTICATED_ARCHIVE_ROSTER_VERIFIED"
            assert r_1of12["caller_roster_reconciliation_status"] == "MATCHED"
            assert r_1of12["caller_reported_unverified_u95_pct"] is None

        # --- State 4 (EXACT Audit R10-03 #1): Verified archive 0/12 + caller-only reactive donor (1/12) -> official U95 stays 22.0922% (NEVER 33.8681%)! ---
        o_caller_react = copy.deepcopy(o_clean)
        o_caller_react["hla_allele_panel_records"]["HLA-DRB1*04:01"]["reactive_donor_ids"] = ["T1D_DON_001"]
        o_caller_react["hla_allele_panel_records"]["HLA-DRB1*04:01"]["reactive_donors"] = 1
        r_cr = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_caller_react, arm_manifest, trusted_evidence_store=st_clean)
        assert r_cr["verdict"] == "FAIL" and r_cr["decision"] == "FAIL" and r_cr["promotion_authorized"] is False
        assert r_cr["unique_hla_donors_verified"] == 12
        assert r_cr["total_hla_donors_verified"] == 12
        assert r_cr["pooled_allele_panel_observations"] == 12
        assert r_cr["total_reactive_donors"] == 0
        assert abs(r_cr["exact_one_sided_95pct_u95_pct"] - 22.0922) < 1e-3
        assert r_cr["ins_statistics_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"
        assert r_cr["caller_roster_reconciliation_status"] == "CONFLICT_CALLER_MISMATCH"
        assert r_cr["caller_reported_unverified_unique_donors"] == 12
        assert r_cr["caller_reported_unverified_reactive_donors"] == 1
        assert abs(r_cr["caller_reported_unverified_u95_pct"] - 33.8681) < 1e-3

        # Also check caller-only reactive donor placed in caller's per_allele_panels alias AND caller-only 4-donor collapse!
        o_caller_alias_react = copy.deepcopy(o_clean)
        alias_react = copy.deepcopy(o_clean["hla_allele_panel_records"])
        alias_react["HLA-DRB1*04:01"]["reactive_donor_ids"] = ["T1D_DON_001"]
        alias_react["HLA-DRB1*04:01"]["reactive_donors"] = 1
        o_caller_alias_react["per_allele_panels"] = alias_react
        r_car = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_caller_alias_react, arm_manifest, trusted_evidence_store=st_clean)
        assert r_car["verdict"] == "FAIL" and r_car["promotion_authorized"] is False
        assert r_car["unique_hla_donors_verified"] == 12 and r_car["total_reactive_donors"] == 0
        assert abs(r_car["exact_one_sided_95pct_u95_pct"] - 22.0922) < 1e-3
        assert r_car["ins_statistics_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"
        assert r_car["caller_reported_unverified_reactive_donors"] == 1
        assert abs(r_car["caller_reported_unverified_u95_pct"] - 33.8681) < 1e-3

        o_caller_4don = copy.deepcopy(o_clean)
        for al in mod.MANDATORY_INS_HLA_ALLELES:
            o_caller_4don["hla_allele_panel_records"][al]["donor_ids"] = ["CALLER_D1", "CALLER_D2", "CALLER_D3", "CALLER_D4"]
            o_caller_4don["hla_allele_panel_records"][al]["donor_count"] = 4
        r_c4 = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_caller_4don, arm_manifest, trusted_evidence_store=st_clean)
        assert r_c4["verdict"] == "FAIL" and r_c4["promotion_authorized"] is False
        assert r_c4["unique_hla_donors_verified"] == 12 and abs(r_c4["exact_one_sided_95pct_u95_pct"] - 22.0922) < 1e-3
        assert r_c4["ins_statistics_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"
        assert r_c4["caller_reported_unverified_unique_donors"] == 4
        assert abs(r_c4["caller_reported_unverified_u95_pct"] - 52.7129) < 1e-3

        # --- State 1a (EXACT Audit R10-03 #2): Missing archive record -> HOLD with ALL official verified stats None! ---
        o_no_arch = copy.deepcopy(o_clean)
        o_no_arch.pop("current_assay_evidence_record")
        r_na = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_no_arch, arm_manifest, trusted_evidence_store=st_clean)
        assert r_na["verdict"] == "HOLD" and r_na["promotion_authorized"] is False
        assert r_na["unique_hla_donors_verified"] is None
        assert r_na["total_hla_donors_verified"] is None
        assert r_na["pooled_allele_panel_observations"] is None
        assert r_na["total_reactive_donors"] is None
        assert r_na["exact_one_sided_95pct_u95_pct"] is None
        assert r_na["ins_statistics_derivation_source"] == "UNVERIFIED_HOLD_NO_AUTHENTICATED_ARCHIVE"
        assert r_na["caller_roster_reconciliation_status"] == "UNVERIFIED_ARCHIVE_UNAVAILABLE"
        assert r_na["caller_reported_unverified_unique_donors"] == 12
        assert r_na["caller_reported_unverified_reactive_donors"] == 0
        assert abs(r_na["caller_reported_unverified_u95_pct"] - 22.0922) < 1e-3

        # --- State 1a: Missing trusted store (None, {}, upstream-only, current-only) -> HOLD with ALL official stats None! ---
        up_key = o_clean["upstream_lot_evidence_record"]["archive_sha256" if mode == "archive_sha256" else "record_id"]
        cur_key = o_clean["current_assay_evidence_record"]["archive_sha256" if mode == "archive_sha256" else "record_id"]
        for partial_store in (
            None,
            {},
            {up_key: copy.deepcopy(st_clean[up_key])},
            {cur_key: copy.deepcopy(st_clean[cur_key])},
        ):
            r_ns = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_clean, arm_manifest, trusted_evidence_store=partial_store)
            assert r_ns["verdict"] == "HOLD" and r_ns["decision"] == "HOLD_UNRESOLVED_TRUSTED_EVIDENCE_STORE"
            assert r_ns["promotion_authorized"] is False
            assert r_ns["unique_hla_donors_verified"] is None
            assert r_ns["total_hla_donors_verified"] is None
            assert r_ns["pooled_allele_panel_observations"] is None
            assert r_ns["total_reactive_donors"] is None
            assert r_ns["exact_one_sided_95pct_u95_pct"] is None
            assert r_ns["ins_statistics_derivation_source"] == "UNVERIFIED_HOLD_NO_AUTHENTICATED_ARCHIVE"
            assert r_ns["caller_roster_reconciliation_status"] == "UNVERIFIED_ARCHIVE_UNAVAILABLE"
            assert r_ns["caller_reported_unverified_unique_donors"] == 12
            assert abs(r_ns["caller_reported_unverified_u95_pct"] - 22.0922) < 1e-3

        # Unauthenticated store (None) + caller-only reactive donor -> FAIL AND official stats STILL None (Audit R12-07: NEVER *_HOLD_* on FAIL!)
        r_unauth_cr = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_caller_react, arm_manifest, trusted_evidence_store=None)
        assert r_unauth_cr["verdict"] == "FAIL" and r_unauth_cr["promotion_authorized"] is False
        assert r_unauth_cr["unique_hla_donors_verified"] is None
        assert r_unauth_cr["total_reactive_donors"] is None
        assert r_unauth_cr["exact_one_sided_95pct_u95_pct"] is None
        assert r_unauth_cr["ins_statistics_derivation_source"] == "WITHHELD_NO_AUTHENTICATED_ARCHIVE_WITH_INDEPENDENT_FAIL"
        assert "_HOLD_" not in r_unauth_cr["ins_statistics_derivation_source"]
        assert r_unauth_cr["caller_reported_unverified_reactive_donors"] == 1
        assert abs(r_unauth_cr["caller_reported_unverified_u95_pct"] - 33.8681) < 1e-3

        # Tampered store entry -> FAIL AND official stats STILL None (Audit R12-07: NEVER *_HOLD_* on FAIL!)
        bad_st = copy.deepcopy(st_clean)
        bad_st[cur_key]["gsis_si"] = 9.9
        r_tamp = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_clean, arm_manifest, trusted_evidence_store=bad_st)
        assert r_tamp["verdict"] == "FAIL" and r_tamp["promotion_authorized"] is False
        assert r_tamp["unique_hla_donors_verified"] is None and r_tamp["exact_one_sided_95pct_u95_pct"] is None
        assert r_tamp["ins_statistics_derivation_source"] == "WITHHELD_NO_AUTHENTICATED_ARCHIVE_WITH_INDEPENDENT_FAIL"
        assert "_HOLD_" not in r_tamp["ins_statistics_derivation_source"]

        # --- State 1b: Missing archived issuer -> HOLD with ALL official verified stats None! ---
        p_no_iss = copy.deepcopy(o_clean["hla_allele_panel_records"])
        for ifld in mod.INS_DONOR_ISSUER_FIELDS:
            p_no_iss.pop(ifld, None)
        o_no_iss, st_no_iss = _reseal_ins(
            o_clean,
            {"hla_allele_panel_records": copy.deepcopy(p_no_iss)},
            store_key_mode=mode,
            parent_updates={"hla_allele_panel_records": copy.deepcopy(p_no_iss)},
        )
        r_ni = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_no_iss, arm_manifest, trusted_evidence_store=st_no_iss)
        assert r_ni["verdict"] == "HOLD" and r_ni["decision"] == "HOLD" and r_ni["promotion_authorized"] is False
        assert r_ni["unique_hla_donors_verified"] is None
        assert r_ni["total_hla_donors_verified"] is None
        assert r_ni["pooled_allele_panel_observations"] is None
        assert r_ni["total_reactive_donors"] is None
        assert r_ni["exact_one_sided_95pct_u95_pct"] is None
        assert r_ni["ins_statistics_derivation_source"] == "UNVERIFIED_HOLD_MISSING_ARCHIVED_ISSUER"
        assert r_ni["caller_roster_reconciliation_status"] == "UNVERIFIED_ARCHIVE_UNAVAILABLE"
        assert r_ni["caller_reported_unverified_unique_donors"] == 12

        # --- State 2: Internally conflicting archive -> FAIL with ALL official verified stats None! ---
        # (a) Two archive roster forms disagreeing on reactivity (0/12 vs 1/12)
        alias_1react = copy.deepcopy(o_clean["current_assay_evidence_record"]["hla_allele_panel_records"])
        alias_1react["HLA-DRB1*04:01"]["reactive_donor_ids"] = ["T1D_DON_001"]
        alias_1react["HLA-DRB1*04:01"]["reactive_donors"] = 1
        o_conf_react, st_conf_react = _reseal_ins(o_clean, {"per_allele_panels": alias_1react}, store_key_mode=mode)
        r_icr = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_conf_react, arm_manifest, trusted_evidence_store=st_conf_react)
        assert r_icr["verdict"] == "FAIL" and r_icr["promotion_authorized"] is False
        assert r_icr["unique_hla_donors_verified"] is None
        assert r_icr["total_hla_donors_verified"] is None
        assert r_icr["pooled_allele_panel_observations"] is None
        assert r_icr["total_reactive_donors"] is None
        assert r_icr["exact_one_sided_95pct_u95_pct"] is None
        assert r_icr["ins_statistics_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
        assert r_icr["caller_roster_reconciliation_status"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
        assert any("PER_ALLELE_PANELS_CANONICAL_REACTIVE_SET_MISMATCH" in x for x in r_icr["reasons"])

        # (b) Two archive roster forms disagreeing on donor set (12 vs 4)
        alias_4don = copy.deepcopy(o_clean["current_assay_evidence_record"]["hla_allele_panel_records"])
        for al in mod.MANDATORY_INS_HLA_ALLELES:
            alias_4don[al]["donor_ids"] = ["ARCH_X1", "ARCH_X2", "ARCH_X3", "ARCH_X4"]
            alias_4don[al]["donor_count"] = 4
        o_conf_don, st_conf_don = _reseal_ins(o_clean, {"per_allele_panels": alias_4don}, store_key_mode=mode)
        r_icd = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_conf_don, arm_manifest, trusted_evidence_store=st_conf_don)
        assert r_icd["verdict"] == "FAIL" and r_icd["promotion_authorized"] is False
        assert r_icd["unique_hla_donors_verified"] is None and r_icd["exact_one_sided_95pct_u95_pct"] is None
        assert r_icd["ins_statistics_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"

        # (c) Per-allele internal contradiction inside archive (reactive_donor_ids not subset of donor_ids)
        bad_subset = copy.deepcopy(o_clean["current_assay_evidence_record"]["hla_allele_panel_records"])
        bad_subset["HLA-DRB1*04:01"]["reactive_donor_ids"] = ["GHOST_DONOR_999"]
        bad_subset["HLA-DRB1*04:01"]["reactive_donors"] = 1
        o_bad_sub, st_bad_sub = _reseal_ins(o_clean, {"hla_allele_panel_records": bad_subset}, store_key_mode=mode)
        r_bs = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_bad_sub, arm_manifest, trusted_evidence_store=st_bad_sub)
        assert r_bs["verdict"] == "FAIL" and r_bs["promotion_authorized"] is False
        assert r_bs["unique_hla_donors_verified"] is None and r_bs["exact_one_sided_95pct_u95_pct"] is None
        assert r_bs["ins_statistics_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"

        # --- Symmetric SHIELD, Cuff, and InvVax audit ---
        sh_clean, sh_st = mod.make_authenticated_gate34_fixture_and_store(
            "shield", arm_manifest=arm_manifest, store_key_mode=mode
        )
        r_sh_ok = mod.evaluate_gate34_shield_sel(sh_clean, arm_manifest, trusted_evidence_store=sh_st)
        assert r_sh_ok["verdict"] == "PASS" and r_sh_ok["promotion_authorized"] is True
        assert abs(r_sh_ok["pan_dq_peak_ro_pct"] - 3.9159) < 1e-3
        assert r_sh_ok["shield_statistics_derivation_source"] == "AUTHENTICATED_ARCHIVE_VERIFIED"
        assert r_sh_ok["caller_reported_unverified_pan_dq_peak_ro_pct"] is None

        # SHIELD caller-only adverse mutation NEVER contaminates official archive RO/selectivity!
        sh_caller_bad = copy.deepcopy(sh_clean)
        sh_caller_bad["off_target_kd_l95_um"] = 7.5
        r_sh_cb = mod.evaluate_gate34_shield_sel(sh_caller_bad, arm_manifest, trusted_evidence_store=sh_st)
        assert r_sh_cb["verdict"] == "FAIL" and r_sh_cb["promotion_authorized"] is False
        assert abs(r_sh_cb["pan_dq_peak_ro_pct"] - 3.9159) < 1e-3
        assert abs(r_sh_cb["recomputed_selectivity_ratio"] - 15000.0) < 1e-3
        assert r_sh_cb["shield_statistics_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"
        assert abs(r_sh_cb["caller_reported_unverified_pan_dq_peak_ro_pct"] - 7.5366) < 1e-3

        # SHIELD missing trusted store or missing archive -> HOLD with ALL 5 official numeric stats None!
        r_sh_ns = mod.evaluate_gate34_shield_sel(sh_clean, arm_manifest, trusted_evidence_store=None)
        assert r_sh_ns["verdict"] == "HOLD" and r_sh_ns["promotion_authorized"] is False
        for sfld in (
            "pan_dq_peak_ro_pct",
            "pan_dq_plasma_trough_ro_pct",
            "pan_dq_dln_trough_ro_pct",
            "dln_trough_on_target_ro_pct",
            "recomputed_selectivity_ratio",
        ):
            assert r_sh_ns[sfld] is None
        assert r_sh_ns["shield_statistics_derivation_source"] == "UNVERIFIED_HOLD_NO_AUTHENTICATED_ARCHIVE"
        assert abs(r_sh_ns["caller_reported_unverified_pan_dq_peak_ro_pct"] - 3.9159) < 1e-3

        sh_no_arch = copy.deepcopy(sh_clean)
        sh_no_arch.pop("current_assay_evidence_record")
        r_sh_na = mod.evaluate_gate34_shield_sel(sh_no_arch, arm_manifest, trusted_evidence_store=sh_st)
        assert r_sh_na["verdict"] == "HOLD" and r_sh_na["pan_dq_peak_ro_pct"] is None
        assert r_sh_na["shield_statistics_derivation_source"] == "UNVERIFIED_HOLD_NO_AUTHENTICATED_ARCHIVE"

    # Cuff & InvVax emit ZERO verified summary statistics fields (only standard verdict envelope)
    std_keys = {"verdict", "decision", "promotion_authorized", "evidence_tier", "reasons", "missing_fields"}
    for mname, fn in (("cuff", mod.evaluate_gate34_cuff_v2), ("invvax", mod.evaluate_gate34_invvax_recall)):
        m_obs, _ = mod.make_authenticated_gate34_fixture_and_store(mname, arm_manifest=arm_manifest)
        r_m_hold = fn(m_obs, arm_manifest, trusted_evidence_store=None)
        assert r_m_hold["verdict"] == "HOLD" and set(r_m_hold.keys()) == std_keys

    # Side contract, protocol doc, GY-034, and draft document Round-11 Audit R10-03 archive-only official statistics discipline!
    sc = mod.load_strict_json(SIDE_CONTRACT_PATH)
    ins_gate = sc["executable_gate_34_subgates"]["Gate_34_INS_L82I_ELISA_PE2MAX"]
    sh_gate = sc["executable_gate_34_subgates"]["Gate_34_SHIELD_SEL"]
    assert ins_gate["official_statistics_strictly_authenticated_archive_only"] is True
    assert ins_gate["null_official_statistics_on_unverified_hold_or_internal_conflict"] is True
    assert ins_gate["caller_statistics_isolated_in_unverified_fields"] is True
    assert set(ins_gate["ins_statistics_derivation_sources"]) == set(mod.INS_STATISTICS_DERIVATION_SOURCES)
    assert sh_gate["official_statistics_strictly_authenticated_archive_only"] is True
    assert sh_gate["null_official_statistics_on_unverified_or_conflict"] is True
    proto = PROTOCOL_PATH.read_text(encoding="utf-8")
    for tok in (
        "AUTHENTICATED_ARCHIVE_ROSTER_VERIFIED",
        "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT",
        "UNVERIFIED_HOLD_NO_AUTHENTICATED_ARCHIVE",
        "UNVERIFIED_HOLD_MISSING_ARCHIVED_ISSUER",
        "WITHHELD_INTERNAL_ARCHIVE_CONFLICT",
        "caller_reported_unverified_u95_pct",
    ):
        assert tok in proto
    gy = mod.load_strict_json(GY035_PATH)
    assert "caller_reported_unverified_*" in gy["summary"]
    if not (ROOT / ".openislet_public_bundle").is_file():
        draft_txt = DRAFT_PATH.read_text(encoding="utf-8")
        assert "archive-only official stats" in draft_txt


def test_21_round12_sol_r1104_shield_complete_and_consistent_archive_gating() -> None:
    """Round-12 Audit R11-04 closure: gate ALL official SHIELD (and INS) statistics on complete authenticated archive + every internal consistency check; keep caller reconciliation separate across ALL 3 lookup modes."""
    mod = _load_verifier()
    arm_manifest, _ = mod.load_and_verify_arm_manifest(ARM_MANIFEST_PATH)

    shield_official_keys = (
        "pan_dq_peak_ro_pct",
        "pan_dq_plasma_trough_ro_pct",
        "pan_dq_dln_trough_ro_pct",
        "dln_trough_on_target_ro_pct",
        "recomputed_selectivity_ratio",
    )
    shield_caller_keys = (
        "caller_reported_unverified_pan_dq_peak_ro_pct",
        "caller_reported_unverified_pan_dq_plasma_trough_ro_pct",
        "caller_reported_unverified_pan_dq_dln_trough_ro_pct",
        "caller_reported_unverified_dln_trough_on_target_ro_pct",
        "caller_reported_unverified_recomputed_selectivity_ratio",
    )
    ins_official_keys = (
        "unique_hla_donors_verified",
        "pooled_allele_panel_observations",
        "total_hla_donors_verified",
        "total_reactive_donors",
        "exact_one_sided_95pct_u95_pct",
    )

    def _build_resealed(
        module_name: str,
        *,
        store_key_mode: str,
        cur_mutator: Any = None,
        parent_mutator: Any = None,
    ) -> tuple[dict[str, Any], dict[str, dict[str, Any]]]:
        o, _ = mod.make_authenticated_gate34_fixture_and_store(
            module_name, arm_manifest=arm_manifest, store_key_mode=store_key_mode
        )
        if parent_mutator is not None:
            parent_mutator(o)
        c = copy.deepcopy(o["current_assay_evidence_record"])
        if cur_mutator is not None:
            cur_mutator(c)
        o["current_assay_evidence_record"] = mod.seal_evidence_record(c)
        st = mod.build_trusted_store_for_obs(o, store_key_mode=store_key_mode)
        return o, st

    for mode in ("record_id", "archive_sha256", "both"):
        # --- 1. Exact Audit R11-04 #1: Omitted archived study_id (deleted OR None; archive-only AND both) -> HOLD, ALL official SHIELD stats strictly None (NOT 3.9159%!) ---
        for omit_fn in (
            lambda c: c.pop("study_id", None),
            lambda c: c.__setitem__("study_id", None),
        ):
            for p_fn in (None, lambda p: p.pop("study_id", None)):
                o_nosid, st_nosid = _build_resealed("shield", store_key_mode=mode, cur_mutator=omit_fn, parent_mutator=p_fn)
                r = mod.evaluate_gate34_shield_sel(o_nosid, arm_manifest, trusted_evidence_store=st_nosid)
                assert r["verdict"] == "HOLD" and r["decision"] == "HOLD", f"mode={mode}: {r}"
                assert r["promotion_authorized"] is False
                for k in shield_official_keys:
                    assert r[k] is None, f"Omitted archived study_id leaked official {k}={r[k]!r} (mode={mode})"
                assert r["shield_statistics_derivation_source"] == "UNVERIFIED_HOLD_INCOMPLETE_ARCHIVE"
                assert r["caller_measurements_reconciliation_status"] == "UNVERIFIED_ARCHIVE_UNAVAILABLE"
                assert abs(r["caller_reported_unverified_pan_dq_peak_ro_pct"] - 3.9159) < 1e-3
                assert "current_assay_evidence_record.study_id" in r["missing_fields"]

        # Omitted ANY mandatory archived SHIELD field OR unconverged periodic_pk_converged=False -> ALL official SHIELD stats strictly None!
        for omit_key in (
            "format_id",
            "dosing_regimen",
            "timed_pk_day",
            "human_pk_qualified",
            "periodic_pk_converged",
            "gmp_lot_count",
            "donor_hla_dq_panel_n",
            "off_target_negative_states_tested",
            "selectivity_ratio_l95",
            "reported_off_target_peak_ro_pct",
            "fc_adcc_cdc_pct",
            "tcell_inhibition_l95_pct",
            "apc_cytotoxicity_u95_pct",
            "sec_mals_monomer_pct",
            "ce_sds_heterodimer_pct",
        ):
            o_miss, st_miss = _build_resealed(
                "shield", store_key_mode=mode, cur_mutator=lambda c, k=omit_key: c.pop(k, None)
            )
            r_m = mod.evaluate_gate34_shield_sel(o_miss, arm_manifest, trusted_evidence_store=st_miss)
            assert r_m["verdict"] == "HOLD" and r_m["promotion_authorized"] is False, f"omit {omit_key} ({mode}): {r_m}"
            for k in shield_official_keys:
                assert r_m[k] is None, f"Omitted archived {omit_key} leaked {k}={r_m[k]!r}"
            assert r_m["shield_statistics_derivation_source"] == "UNVERIFIED_HOLD_INCOMPLETE_ARCHIVE"

        # Omitted archived dosing_regimen EVEN WHEN optional regimen_id alias is present -> STILL incomplete archive -> HOLD with None official stats!
        o_reg_alias_only, st_reg_alias_only = _build_resealed(
            "shield",
            store_key_mode=mode,
            cur_mutator=lambda c: (c.pop("dosing_regimen", None), c.__setitem__("regimen_id", "Q28D")),
        )
        r_rao = mod.evaluate_gate34_shield_sel(o_reg_alias_only, arm_manifest, trusted_evidence_store=st_reg_alias_only)
        assert r_rao["verdict"] == "HOLD" and r_rao["promotion_authorized"] is False
        for k in shield_official_keys:
            assert r_rao[k] is None
        assert r_rao["shield_statistics_derivation_source"] == "UNVERIFIED_HOLD_INCOMPLETE_ARCHIVE"

        # Unconverged periodic PK inside archive -> HOLD (when matching) or FAIL (when mismatched), ALL official stats strictly None, NEVER pairing FAIL with *_HOLD_*!
        o_unconv, st_unconv = _build_resealed(
            "shield",
            store_key_mode=mode,
            cur_mutator=lambda c: c.__setitem__("periodic_pk_converged", False),
            parent_mutator=lambda p: p.__setitem__("periodic_pk_converged", False),
        )
        r_uc = mod.evaluate_gate34_shield_sel(o_unconv, arm_manifest, trusted_evidence_store=st_unconv)
        assert r_uc["verdict"] == "HOLD" and r_uc["promotion_authorized"] is False
        for k in shield_official_keys:
            assert r_uc[k] is None
        assert r_uc["shield_statistics_derivation_source"] == "UNVERIFIED_HOLD_INCOMPLETE_ARCHIVE"

        # Omitted archived study_id + independent hard FAIL -> FAIL with WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL (NEVER *_HOLD_* on FAIL!)
        o_nosid_fail, st_nosid_fail = _build_resealed(
            "shield",
            store_key_mode=mode,
            cur_mutator=lambda c: c.pop("study_id", None),
            parent_mutator=lambda p: p.__setitem__("off_target_kd_l95_um", 7.5),
        )
        r_nsf = mod.evaluate_gate34_shield_sel(o_nosid_fail, arm_manifest, trusted_evidence_store=st_nosid_fail)
        assert r_nsf["verdict"] == "FAIL" and r_nsf["promotion_authorized"] is False
        for k in shield_official_keys:
            assert r_nsf[k] is None
        assert r_nsf["shield_statistics_derivation_source"] == "WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL"
        assert "_HOLD_" not in r_nsf["shield_statistics_derivation_source"]

        # Unauthenticated/tampered store + FAIL -> NEVER *_HOLD_* on FAIL!
        sh_clean, sh_st = mod.make_authenticated_gate34_fixture_and_store("shield", arm_manifest=arm_manifest, store_key_mode=mode)
        sh_bad_caller = copy.deepcopy(sh_clean)
        sh_bad_caller["off_target_kd_l95_um"] = 7.5
        r_unauth_fail = mod.evaluate_gate34_shield_sel(sh_bad_caller, arm_manifest, trusted_evidence_store=None)
        assert r_unauth_fail["verdict"] == "FAIL" and r_unauth_fail["promotion_authorized"] is False
        for k in shield_official_keys:
            assert r_unauth_fail[k] is None
        assert r_unauth_fail["shield_statistics_derivation_source"] == "WITHHELD_NO_AUTHENTICATED_ARCHIVE_WITH_INDEPENDENT_FAIL"
        assert "_HOLD_" not in r_unauth_fail["shield_statistics_derivation_source"]

        # --- 2. Exact Audit R11-04 #2: EVERY internally contradictory archived interval, regimen, exposure, alias, or metric measurement -> FAIL, ALL official SHIELD stats strictly None (NEVER 7.5366%, 3.9159%, or 11.7647%!) ---
        internal_conflict_cases = [
            # Archived trough > peak
            ("trough_gt_peak", {"peak_free_nm": 1.0, "plasma_trough_free_nm": 2000.0}, {"peak_free_nm": 1.0, "plasma_trough_free_nm": 2000.0}),
            # Archived plasma_trough < dln_trough (including with 7.5 uM Kd -> would have been 7.5366%!)
            (
                "plasma_trough_lt_dln_trough_7p5uM",
                {"off_target_kd_l95_um": 7.5, "on_target_kd_u95_nm": 0.5, "reported_off_target_peak_ro_pct": 7.5366, "plasma_trough_free_nm": 80.0, "dln_trough_free_nm": 150.0},
                {"off_target_kd_l95_um": 7.5, "on_target_kd_u95_nm": 0.5, "reported_off_target_peak_ro_pct": 7.5366, "plasma_trough_free_nm": 80.0, "dln_trough_free_nm": 150.0},
            ),
            # Archived peak < dln_trough
            ("peak_lt_dln_trough", {"peak_free_nm": 50.0, "plasma_trough_free_nm": 50.0, "dln_trough_free_nm": 100.0}, {"peak_free_nm": 50.0, "plasma_trough_free_nm": 50.0, "dln_trough_free_nm": 100.0}),
            # Zero exposures
            ("zero_peak", {"peak_free_nm": 0.0, "plasma_trough_free_nm": 0.0, "dln_trough_free_nm": 0.0}, {"peak_free_nm": 0.0, "plasma_trough_free_nm": 0.0, "dln_trough_free_nm": 0.0}),
            # Contradictory archived interval / regimen measurements
            ("q28d_day84", {"dosing_regimen": "Q28D", "timed_pk_day": 84}, {"regimen_id": "Q28D", "timed_pk_day": 84}),
            ("q84d_day28", {"dosing_regimen": "Q84D", "timed_pk_day": 28}, {"regimen_id": "Q84D", "timed_pk_day": 28}),
            ("unsupported_regimen_q14d", {"dosing_regimen": "Q14D", "timed_pk_day": 14}, {"regimen_id": "Q14D", "timed_pk_day": 14}),
            ("q84d_unqualified_human_pk", {"dosing_regimen": "Q84D", "timed_pk_day": 84, "human_pk_qualified": False}, {"regimen_id": "Q84D", "timed_pk_day": 84, "measured_human_pk_verified": False}),
            ("regimen_alias_conflict", {"dosing_regimen": "Q28D", "regimen_id": "Q84D"}, None),
            ("human_pk_alias_conflict", {"human_pk_qualified": True, "measured_human_pk_verified": False}, None),
            ("apc_alias_conflict", {"apc_cytotoxicity_u95_pct": 1.2, "off_target_apc_killing_u95_pct": 2.4}, None),
            # Inverted Kd confidence interval (L95 > U95) at 7.5 uM -> NOT 7.5366%!
            ("inverted_kd_interval_7p5uM", {"off_target_kd_l95_um": 7.5, "off_target_kd_u95_um": 5.0, "on_target_kd_u95_nm": 0.5, "reported_off_target_peak_ro_pct": 7.5366}, {"off_target_kd_l95_um": 7.5, "off_target_kd_u95_um": 5.0, "on_target_kd_u95_nm": 0.5, "reported_off_target_peak_ro_pct": 7.5366}),
            # Reported RO deviates from recomputed RO at 7.5 uM (stale 3.9159% vs 7.5366%!) -> NOT 7.5366%!
            ("reported_ro_deviates_7p5uM", {"off_target_kd_l95_um": 7.5, "on_target_kd_u95_nm": 0.5, "reported_off_target_peak_ro_pct": 3.9159}, {"off_target_kd_l95_um": 7.5, "on_target_kd_u95_nm": 0.5, "reported_off_target_peak_ro_pct": 3.9159}),
            # Selectivity ratio self-contradiction at 7.5 uM (15000x > 7500/1.0 = 7500x!) -> NOT 7.5366%!
            ("selectivity_ratio_exceeds_kd_ratio_7p5uM", {"off_target_kd_l95_um": 7.5, "on_target_kd_u95_nm": 1.0, "selectivity_ratio_l95": 15000.0, "reported_off_target_peak_ro_pct": 7.5366}, {"off_target_kd_l95_um": 7.5, "on_target_kd_u95_nm": 1.0, "selectivity_ratio_l95": 15000.0, "reported_off_target_peak_ro_pct": 7.5366}),
            # Deprecated field, noncanonical archived study_id, calibrated floor underflow, contradictory donor_hla_dq_ids
            ("deprecated_kd_off_u95_nm", {"kd_off_u95_nm": 15000.0}, None),
            ("noncanonical_archived_study_id", {"study_id": " SHIELD_PK_SEL_Q28D_SYNTH_001 "}, None),
            ("calibrated_floor_underflow", {"on_target_kd_u95_nm": 1e-320}, {"on_target_kd_u95_nm": 1e-320}),
            ("contradictory_archived_donor_ids", {"donor_hla_dq_ids": ["DQ_01", "DQ_0-1", "DQ_02", "DQ_03", "DQ_04", "DQ_05", "DQ_06", "DQ_07"]}, None),
        ]
        for label, cur_upd, par_upd in internal_conflict_cases:
            o_ic, st_ic = _build_resealed(
                "shield",
                store_key_mode=mode,
                cur_mutator=lambda c, u=cur_upd: c.update(copy.deepcopy(u)),
                parent_mutator=(lambda p, u=par_upd: p.update(copy.deepcopy(u))) if par_upd is not None else None,
            )
            r_ic = mod.evaluate_gate34_shield_sel(o_ic, arm_manifest, trusted_evidence_store=st_ic)
            assert r_ic["verdict"] == "FAIL" and r_ic["promotion_authorized"] is False, f"{label} ({mode}): {r_ic}"
            for k in shield_official_keys:
                assert r_ic[k] is None, f"Internal archive conflict {label} ({mode}) leaked official {k}={r_ic[k]!r}"
            assert r_ic["shield_statistics_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT", f"{label} ({mode}): {r_ic}"
            assert r_ic["caller_measurements_reconciliation_status"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"

        # --- 3. Complete, internally consistent archive failing biological cutoff (consistent 7.5 uM -> 7.5366%) -> FAIL with exact archive 7.5366% ---
        consistent_7p5 = {
            "on_target_kd_u95_nm": 0.5,
            "off_target_kd_l95_um": 7.5,
            "off_target_kd_u95_um": 15.0,
            "selectivity_ratio_l95": 15000.0,
            "reported_off_target_peak_ro_pct": 7.5366,
        }
        o_c75, st_c75 = _build_resealed(
            "shield",
            store_key_mode=mode,
            cur_mutator=lambda c: c.update(copy.deepcopy(consistent_7p5)),
            parent_mutator=lambda p: p.update(copy.deepcopy(consistent_7p5)),
        )
        r_c75 = mod.evaluate_gate34_shield_sel(o_c75, arm_manifest, trusted_evidence_store=st_c75)
        assert r_c75["verdict"] == "FAIL" and r_c75["promotion_authorized"] is False
        assert abs(r_c75["pan_dq_peak_ro_pct"] - 7.5366) < 1e-3
        assert abs(r_c75["recomputed_selectivity_ratio"] - 15000.0) < 1e-3
        assert r_c75["shield_statistics_derivation_source"] == "AUTHENTICATED_ARCHIVE_VERIFIED"
        assert r_c75["caller_measurements_reconciliation_status"] == "MATCHED"
        for ck in shield_caller_keys:
            assert r_c75[ck] is None

        # --- 4. Complete, internally consistent archive contradicted ONLY by caller -> FAIL, exact archive values preserved, caller isolated! ---
        for caller_mut, exp_caller_ro in (
            ({"off_target_kd_l95_um": 7.5}, 7.5366),
            ({"peak_free_nm": 1.0, "plasma_trough_free_nm": 2000.0}, 11.7647),
            ({"regimen_id": "Q84D", "timed_pk_day": 28}, 3.9159),
            ({"study_id": " SHIELD_PK_SEL_Q28D_SYNTH_001 "}, 3.9159),
        ):
            sh_cm = copy.deepcopy(sh_clean)
            sh_cm.update(caller_mut)
            r_cm = mod.evaluate_gate34_shield_sel(sh_cm, arm_manifest, trusted_evidence_store=sh_st)
            assert r_cm["verdict"] == "FAIL" and r_cm["promotion_authorized"] is False, f"{caller_mut} ({mode}): {r_cm}"
            assert abs(r_cm["pan_dq_peak_ro_pct"] - 3.9159) < 1e-3
            assert abs(r_cm["pan_dq_plasma_trough_ro_pct"] - 2.7937) < 1e-3
            assert abs(r_cm["pan_dq_dln_trough_ro_pct"] - 0.7244) < 1e-3
            assert abs(r_cm["dln_trough_on_target_ro_pct"] - 99.0947) < 1e-3
            assert abs(r_cm["recomputed_selectivity_ratio"] - 15000.0) < 1e-3
            assert r_cm["shield_statistics_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"
            assert r_cm["caller_measurements_reconciliation_status"] == "CONFLICT_CALLER_MISMATCH"
            assert abs(r_cm["caller_reported_unverified_pan_dq_peak_ro_pct"] - exp_caller_ro) < 1e-3

        # --- 5. Complete, internally consistent archive matching caller -> PASS, promotion_authorized=True, exact archive values! ---
        r_pass = mod.evaluate_gate34_shield_sel(sh_clean, arm_manifest, trusted_evidence_store=sh_st)
        assert r_pass["verdict"] == "PASS" and r_pass["decision"] == "PASS" and r_pass["promotion_authorized"] is True
        assert abs(r_pass["pan_dq_peak_ro_pct"] - 3.9159) < 1e-3
        assert abs(r_pass["pan_dq_plasma_trough_ro_pct"] - 2.7937) < 1e-3
        assert abs(r_pass["pan_dq_dln_trough_ro_pct"] - 0.7244) < 1e-3
        assert abs(r_pass["dln_trough_on_target_ro_pct"] - 99.0947) < 1e-3
        assert abs(r_pass["recomputed_selectivity_ratio"] - 15000.0) < 1e-3
        assert r_pass["shield_statistics_derivation_source"] == "AUTHENTICATED_ARCHIVE_VERIFIED"
        assert r_pass["caller_measurements_reconciliation_status"] == "MATCHED"
        for ck in shield_caller_keys:
            assert r_pass[ck] is None

        # --- 6. Symmetric INS audit across all 3 lookup modes: omitted archived study_id / mandatory field & non-roster archive conflicts withhold ALL official INS stats! ---
        for ins_omit_key in ("study_id", "editor_class", "gsis_si", "kit_catalog_ids"):
            ins_m, ins_m_st = _build_resealed("ins", store_key_mode=mode, cur_mutator=lambda c, k=ins_omit_key: c.pop(k, None))
            r_im = mod.evaluate_gate34_ins_l82i_elisa_pe2max(ins_m, arm_manifest, trusted_evidence_store=ins_m_st)
            assert r_im["verdict"] == "HOLD" and r_im["promotion_authorized"] is False
            for ik in ins_official_keys:
                assert r_im[ik] is None, f"INS omitted archived {ins_omit_key} leaked {ik}={r_im[ik]!r}"
            assert r_im["ins_statistics_derivation_source"] == "UNVERIFIED_HOLD_INCOMPLETE_ARCHIVE"

        ins_sid_fail, ins_sid_fail_st = _build_resealed(
            "ins",
            store_key_mode=mode,
            cur_mutator=lambda c: c.pop("study_id", None),
            parent_mutator=lambda p: p.__setitem__("gsis_si", 1.0),
        )
        r_isf = mod.evaluate_gate34_ins_l82i_elisa_pe2max(ins_sid_fail, arm_manifest, trusted_evidence_store=ins_sid_fail_st)
        assert r_isf["verdict"] == "FAIL" and r_isf["promotion_authorized"] is False
        for ik in ins_official_keys:
            assert r_isf[ik] is None
        assert r_isf["ins_statistics_derivation_source"] == "WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL"
        assert "_HOLD_" not in r_isf["ins_statistics_derivation_source"]

        ins_alias_conf, ins_alias_st = _build_resealed(
            "ins",
            store_key_mode=mode,
            cur_mutator=lambda c: c.__setitem__("gsis_stimulation_index", 1.0),
        )
        r_iac = mod.evaluate_gate34_ins_l82i_elisa_pe2max(ins_alias_conf, arm_manifest, trusted_evidence_store=ins_alias_st)
        assert r_iac["verdict"] == "FAIL" and r_iac["promotion_authorized"] is False
        for ik in ins_official_keys:
            assert r_iac[ik] is None
        assert r_iac["ins_statistics_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"

    # --- 7. Side contract, protocol doc, & GY-034 document Round-12 complete + consistent archive gating ---
    sc = mod.load_strict_json(SIDE_CONTRACT_PATH)
    sh_gate = sc["executable_gate_34_subgates"]["Gate_34_SHIELD_SEL"]
    assert sh_gate["archive_completeness_required_before_official_statistics"] is True
    assert sh_gate["all_internal_archive_consistency_checks_required_before_official_statistics"] is True
    assert sh_gate["caller_reconciliation_separated_from_archive_gating"] is True
    assert set(sh_gate["shield_statistics_derivation_sources"]) == set(mod.SHIELD_STATISTICS_DERIVATION_SOURCES)
    ins_gate = sc["executable_gate_34_subgates"]["Gate_34_INS_L82I_ELISA_PE2MAX"]
    assert ins_gate["archive_completeness_required_before_official_statistics"] is True
    assert set(ins_gate["ins_statistics_derivation_sources"]) == set(mod.INS_STATISTICS_DERIVATION_SOURCES)
    proto = PROTOCOL_PATH.read_text(encoding="utf-8")
    for tok in (
        "UNVERIFIED_HOLD_INCOMPLETE_ARCHIVE",
        "WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL",
        "WITHHELD_NO_AUTHENTICATED_ARCHIVE_WITH_INDEPENDENT_FAIL",
        "WITHHELD_INTERNAL_ARCHIVE_CONFLICT",
    ):
        assert tok in proto
    gy = mod.load_strict_json(GY035_PATH)
    assert "complete+consistent archive gating" in gy["cheapest_falsification_assay"]


def test_22_round13_sol_r1207_shield_omitted_peak_hold_and_ins_fail_source_label() -> None:
    """Round-13 Audit R12-07 closure:
    (1) SHIELD omitting ONLY archived peak_free_nm (and EVERY mandatory archived SHIELD field one-by-one)
        across all 3 lookup modes MUST return governed HOLD / UNVERIFIED_HOLD_INCOMPLETE_ARCHIVE with ALL 5
        official stats None (NEVER substituting trough exposure into peak-RO agreement -> 0 false conflict FAILs!).
    (2) INS ALL missing-archive / missing-store / tampered-store / broken-upstream / missing-issuer /
        missing-roster + independent caller/upstream FAIL combinations across all 3 lookup modes MUST return
        FAIL with ALL 5 official stats None and NEVER emit any *_HOLD_* derivation source label!
    """
    mod = _load_verifier()
    arm_manifest, _ = mod.load_and_verify_arm_manifest(ARM_MANIFEST_PATH)

    shield_official_keys = (
        "pan_dq_peak_ro_pct",
        "pan_dq_plasma_trough_ro_pct",
        "pan_dq_dln_trough_ro_pct",
        "dln_trough_on_target_ro_pct",
        "recomputed_selectivity_ratio",
    )
    ins_official_keys = (
        "unique_hla_donors_verified",
        "pooled_allele_panel_observations",
        "total_hla_donors_verified",
        "total_reactive_donors",
        "exact_one_sided_95pct_u95_pct",
    )
    all_21_shield_archive_fields = (
        "study_id",
        "format_id",
        "dosing_regimen",
        "timed_pk_day",
        "human_pk_qualified",
        "periodic_pk_converged",
        "gmp_lot_count",
        "donor_hla_dq_panel_n",
        "off_target_negative_states_tested",
        "on_target_kd_u95_nm",
        "off_target_kd_l95_um",
        "selectivity_ratio_l95",
        "peak_free_nm",
        "plasma_trough_free_nm",
        "dln_trough_free_nm",
        "reported_off_target_peak_ro_pct",
        "fc_adcc_cdc_pct",
        "tcell_inhibition_l95_pct",
        "apc_cytotoxicity_u95_pct",
        "sec_mals_monomer_pct",
        "ce_sds_heterodimer_pct",
    )
    shield_archive_to_parent_key = {
        "dosing_regimen": "regimen_id",
        "human_pk_qualified": "measured_human_pk_verified",
    }

    def _build_resealed(
        module_name: str,
        *,
        store_key_mode: str,
        cur_mutator: Any = None,
        parent_mutator: Any = None,
    ) -> tuple[dict[str, Any], dict[str, dict[str, Any]]]:
        o, _ = mod.make_authenticated_gate34_fixture_and_store(
            module_name, arm_manifest=arm_manifest, store_key_mode=store_key_mode
        )
        if parent_mutator is not None:
            parent_mutator(o)
        c = copy.deepcopy(o["current_assay_evidence_record"])
        if cur_mutator is not None:
            cur_mutator(c)
        o["current_assay_evidence_record"] = mod.seal_evidence_record(c)
        st = mod.build_trusted_store_for_obs(o, store_key_mode=store_key_mode)
        return o, st

    for mode in ("record_id", "archive_sha256", "both"):
        # === PART 1: SHIELD omitted peak_free_nm (pop AND explicit None; archive-only AND both; Q28D AND Q84D) ===
        for omit_kind, omit_fn in (
            ("pop", lambda c: c.pop("peak_free_nm", None)),
            ("none", lambda c: c.__setitem__("peak_free_nm", None)),
        ):
            for p_kind, p_fn in (
                ("archive_only", None),
                ("archive_and_parent", lambda p: p.pop("peak_free_nm", None)),
            ):
                o_np, st_np = _build_resealed(
                    "shield", store_key_mode=mode, cur_mutator=omit_fn, parent_mutator=p_fn
                )
                r_np = mod.evaluate_gate34_shield_sel(o_np, arm_manifest, trusted_evidence_store=st_np)
                assert r_np["verdict"] == "HOLD" and r_np["decision"] == "HOLD", (
                    f"SHIELD omitted peak ({omit_kind}/{p_kind}/{mode}) caused false FAIL: {r_np}"
                )
                assert r_np["promotion_authorized"] is False
                for k in shield_official_keys:
                    assert r_np[k] is None, f"SHIELD omitted peak leaked official {k}={r_np[k]!r}"
                assert r_np["shield_statistics_derivation_source"] == "UNVERIFIED_HOLD_INCOMPLETE_ARCHIVE"
                assert r_np["caller_measurements_reconciliation_status"] == "UNVERIFIED_ARCHIVE_UNAVAILABLE"
                assert "current_assay_evidence_record.peak_free_nm" in r_np["missing_fields"]
                assert not any("REPORTED_OFF_TARGET_RO_DEVIATES" in r for r in r_np["reasons"])
                if p_kind == "archive_and_parent":
                    # Must NEVER substitute plasma trough (2.7937%) into caller peak RO!
                    assert r_np["caller_reported_unverified_pan_dq_peak_ro_pct"] is None
                    assert abs(r_np["caller_reported_unverified_pan_dq_plasma_trough_ro_pct"] - 2.7937) < 1e-3
                else:
                    assert abs(r_np["caller_reported_unverified_pan_dq_peak_ro_pct"] - 3.9159) < 1e-3

        # Exhaustive single-field omission across ALL 21 mandatory archived SHIELD fields (Q28D): 0 false conflict FAILs!
        assert len(all_21_shield_archive_fields) == 21
        for omit_field in all_21_shield_archive_fields:
            p_field = shield_archive_to_parent_key.get(omit_field, omit_field)
            for p_mut in (None, lambda p, pf=p_field: p.pop(pf, None)):
                o_1, st_1 = _build_resealed(
                    "shield",
                    store_key_mode=mode,
                    cur_mutator=lambda c, f=omit_field: c.pop(f, None),
                    parent_mutator=p_mut,
                )
                r_1 = mod.evaluate_gate34_shield_sel(o_1, arm_manifest, trusted_evidence_store=st_1)
                assert r_1["verdict"] == "HOLD" and r_1["decision"] == "HOLD", (
                    f"Single-field omission of SHIELD {omit_field} ({mode}) falsely triggered non-HOLD: {r_1}"
                )
                assert r_1["promotion_authorized"] is False
                for k in shield_official_keys:
                    assert r_1[k] is None, f"SHIELD omitted {omit_field} ({mode}) leaked official {k}={r_1[k]!r}"
                assert r_1["shield_statistics_derivation_source"] == "UNVERIFIED_HOLD_INCOMPLETE_ARCHIVE"
                assert f"current_assay_evidence_record.{omit_field}" in r_1["missing_fields"]

        # Valid Q84D archive omitting peak_free_nm or human_pk_qualified or timed_pk_day -> HOLD (not false conflict FAIL!)
        q84_updates_cur = {
            "study_id": "SHIELD_HUMAN_PK_Q84D_AUTH_001",
            "dosing_regimen": "Q84D",
            "timed_pk_day": 84,
            "human_pk_qualified": True,
            "on_target_kd_u95_nm": 1.0,
            "off_target_kd_l95_um": 15.0,
            "selectivity_ratio_l95": 15000.0,
            "peak_free_nm": 296.6861,
            "plasma_trough_free_nm": 88.4747,
            "dln_trough_free_nm": 22.4596,
            "reported_off_target_peak_ro_pct": 1.9395,
        }
        q84_updates_par = {
            "study_id": "SHIELD_HUMAN_PK_Q84D_AUTH_001",
            "regimen_id": "Q84D",
            "timed_pk_day": 84,
            "measured_human_pk_verified": True,
            "on_target_kd_u95_nm": 1.0,
            "off_target_kd_l95_um": 15.0,
            "selectivity_ratio_l95": 15000.0,
            "peak_free_nm": 296.6861,
            "plasma_trough_free_nm": 88.4747,
            "dln_trough_free_nm": 22.4596,
            "reported_off_target_peak_ro_pct": 1.9395,
        }
        for q84_omit in ("peak_free_nm", "human_pk_qualified", "timed_pk_day", "dosing_regimen", "on_target_kd_u95_nm"):
            o_q84, st_q84 = _build_resealed(
                "shield",
                store_key_mode=mode,
                cur_mutator=lambda c, f=q84_omit: (c.update(copy.deepcopy(q84_updates_cur)), c.pop(f, None)),
                parent_mutator=lambda p: p.update(copy.deepcopy(q84_updates_par)),
            )
            r_q84 = mod.evaluate_gate34_shield_sel(o_q84, arm_manifest, trusted_evidence_store=st_q84)
            assert r_q84["verdict"] == "HOLD" and r_q84["promotion_authorized"] is False, f"Q84D omit {q84_omit}: {r_q84}"
            for k in shield_official_keys:
                assert r_q84[k] is None
            assert r_q84["shield_statistics_derivation_source"] == "UNVERIFIED_HOLD_INCOMPLETE_ARCHIVE"

        # Omitted archived peak_free_nm + independent hard FAIL (caller Kd=7.5 OR archived plasma_trough=2000 nM) -> FAIL with WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL (NOT internal conflict, NEVER *_HOLD_*!)
        for lbl_pf, c_mut_pf, p_mut_pf in (
            (
                "omit_peak_plus_caller_kd_fail",
                lambda c: c.pop("peak_free_nm", None),
                lambda p: p.__setitem__("off_target_kd_l95_um", 7.5),
            ),
            (
                "omit_peak_plus_archive_trough_ro_fail",
                lambda c: (c.pop("peak_free_nm", None), c.__setitem__("plasma_trough_free_nm", 2000.0)),
                None,
            ),
        ):
            o_pf, st_pf = _build_resealed("shield", store_key_mode=mode, cur_mutator=c_mut_pf, parent_mutator=p_mut_pf)
            r_pf = mod.evaluate_gate34_shield_sel(o_pf, arm_manifest, trusted_evidence_store=st_pf)
            assert r_pf["verdict"] == "FAIL" and r_pf["promotion_authorized"] is False, f"{lbl_pf} ({mode}): {r_pf}"
            for k in shield_official_keys:
                assert r_pf[k] is None
            assert r_pf["shield_statistics_derivation_source"] == "WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL"
            assert "_HOLD_" not in r_pf["shield_statistics_derivation_source"]

        # Genuine contradiction between TWO PRESENT archived values STILL fails with WITHHELD_INTERNAL_ARCHIVE_CONFLICT!
        o_gen_conf, st_gen_conf = _build_resealed(
            "shield",
            store_key_mode=mode,
            cur_mutator=lambda c: c.__setitem__("reported_off_target_peak_ro_pct", 1.0),
            parent_mutator=lambda p: p.__setitem__("reported_off_target_peak_ro_pct", 1.0),
        )
        r_gc = mod.evaluate_gate34_shield_sel(o_gen_conf, arm_manifest, trusted_evidence_store=st_gen_conf)
        assert r_gc["verdict"] == "FAIL" and r_gc["promotion_authorized"] is False
        for k in shield_official_keys:
            assert r_gc[k] is None
        assert r_gc["shield_statistics_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
        assert any("ARCHIVE_REPORTED_OFF_TARGET_RO_DEVIATES_FROM_RECOMPUTED" in r for r in r_gc["reasons"])

        # === PART 2: INS ALL 6+ missing-archive / missing-store / tampered-store / broken-upstream / missing-issuer / incomplete-archive + independent FAIL combinations ===
        ins_clean, ins_st = mod.make_authenticated_gate34_fixture_and_store(
            "ins", arm_manifest=arm_manifest, store_key_mode=mode
        )
        up_key = ins_clean["upstream_lot_evidence_record"]["archive_sha256" if mode == "archive_sha256" else "record_id"]
        cur_key = ins_clean["current_assay_evidence_record"]["archive_sha256" if mode == "archive_sha256" else "record_id"]

        def _assert_ins_fail_no_hold_label(res: dict[str, Any], expected_src: str, case_name: str) -> None:
            assert res["verdict"] == "FAIL" and res["promotion_authorized"] is False, f"{case_name} ({mode}): {res}"
            for ik in ins_official_keys:
                assert res[ik] is None, f"{case_name} ({mode}) leaked official {ik}={res[ik]!r}"
            src = res["ins_statistics_derivation_source"]
            assert src in mod.INS_STATISTICS_DERIVATION_SOURCES, f"Undeclared source {src!r}"
            assert src == expected_src, f"{case_name} ({mode}): expected {expected_src!r}, got {src!r}"
            assert "_HOLD_" not in src and not src.startswith("UNVERIFIED_HOLD"), (
                f"{case_name} ({mode}) paired FAIL with HOLD source label {src!r}"
            )

        # Case 1: Missing current_assay_evidence_record + independent caller FAIL (reactive donor, gsis_si=1.0, PE4max, Design A)
        for c_lbl, c_mut in (
            ("missing_cur_caller_gsis_fail", lambda o: o.__setitem__("gsis_si", 1.0)),
            ("missing_cur_caller_pe4max_fail", lambda o: o.__setitem__("editor_class", "PE4max")),
            ("missing_cur_design_a_fail", lambda o: o.__setitem__("design_a_exposed", True)),
            (
                "missing_cur_caller_reactive_fail",
                lambda o: o["hla_allele_panel_records"]["HLA-DRB1*04:01"].update(
                    {"reactive_donor_ids": ["T1D_DON_001"], "reactive_donors": 1, "max_elispot_sfu": 65.0}
                ),
            ),
        ):
            o_1 = copy.deepcopy(ins_clean)
            o_1.pop("current_assay_evidence_record")
            c_mut(o_1)
            r_1 = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_1, arm_manifest, trusted_evidence_store=ins_st)
            _assert_ins_fail_no_hold_label(r_1, "WITHHELD_NO_AUTHENTICATED_ARCHIVE_WITH_INDEPENDENT_FAIL", c_lbl)

        # Case 2: Missing/partial trusted_evidence_store (None, {}, upstream-only, current-only) + independent caller FAIL
        ins_caller_fail = copy.deepcopy(ins_clean)
        ins_caller_fail["hla_allele_panel_records"]["HLA-DRB1*04:01"]["reactive_donor_ids"] = ["T1D_DON_001"]
        ins_caller_fail["hla_allele_panel_records"]["HLA-DRB1*04:01"]["reactive_donors"] = 1
        for st_lbl, st_obj in (
            ("store_none_caller_fail", None),
            ("store_empty_caller_fail", {}),
            ("store_up_only_caller_fail", {up_key: copy.deepcopy(ins_st[up_key])}),
            ("store_cur_only_caller_fail", {cur_key: copy.deepcopy(ins_st[cur_key])}),
        ):
            r_2 = mod.evaluate_gate34_ins_l82i_elisa_pe2max(ins_caller_fail, arm_manifest, trusted_evidence_store=st_obj)
            _assert_ins_fail_no_hold_label(r_2, "WITHHELD_NO_AUTHENTICATED_ARCHIVE_WITH_INDEPENDENT_FAIL", st_lbl)

        # Case 3: Tampered trusted_evidence_store (current tamper, upstream tamper, conflicting aliases in both mode)
        st_cur_tamp = copy.deepcopy(ins_st)
        st_cur_tamp[cur_key]["gsis_si"] = 9.9
        r_3a = mod.evaluate_gate34_ins_l82i_elisa_pe2max(ins_clean, arm_manifest, trusted_evidence_store=st_cur_tamp)
        _assert_ins_fail_no_hold_label(r_3a, "WITHHELD_NO_AUTHENTICATED_ARCHIVE_WITH_INDEPENDENT_FAIL", "store_cur_tamper")

        st_up_tamp = copy.deepcopy(ins_st)
        st_up_tamp[up_key]["bank_qualified"] = False
        r_3b = mod.evaluate_gate34_ins_l82i_elisa_pe2max(ins_clean, arm_manifest, trusted_evidence_store=st_up_tamp)
        _assert_ins_fail_no_hold_label(r_3b, "WITHHELD_NO_AUTHENTICATED_ARCHIVE_WITH_INDEPENDENT_FAIL", "store_up_tamper")

        if mode == "both":
            st_alias_conf = copy.deepcopy(ins_st)
            st_alias_conf[ins_clean["current_assay_evidence_record"]["archive_sha256"]]["bank_qualified"] = False
            r_3c = mod.evaluate_gate34_ins_l82i_elisa_pe2max(ins_clean, arm_manifest, trusted_evidence_store=st_alias_conf)
            _assert_ins_fail_no_hold_label(r_3c, "WITHHELD_NO_AUTHENTICATED_ARCHIVE_WITH_INDEPENDENT_FAIL", "store_alias_conflict")

        # Case 4: Missing/broken upstream_lot_evidence_record or missing manifest + independent FAIL
        o_no_up_fail = copy.deepcopy(ins_clean)
        o_no_up_fail.pop("upstream_lot_evidence_record")
        o_no_up_fail["gsis_si"] = 1.0
        r_4a = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_no_up_fail, arm_manifest, trusted_evidence_store=ins_st)
        _assert_ins_fail_no_hold_label(r_4a, "WITHHELD_NO_AUTHENTICATED_ARCHIVE_WITH_INDEPENDENT_FAIL", "missing_upstream_caller_fail")

        o_bad_up = copy.deepcopy(ins_clean)
        o_bad_up["upstream_lot_evidence_record"]["archive_sha256"] = "1" * 64
        r_4b = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_bad_up, arm_manifest, trusted_evidence_store=ins_st)
        _assert_ins_fail_no_hold_label(r_4b, "WITHHELD_NO_AUTHENTICATED_ARCHIVE_WITH_INDEPENDENT_FAIL", "tampered_upstream_digest")

        r_4c = mod.evaluate_gate34_ins_l82i_elisa_pe2max(ins_clean, None, trusted_evidence_store=ins_st)
        _assert_ins_fail_no_hold_label(r_4c, "WITHHELD_NO_AUTHENTICATED_ARCHIVE_WITH_INDEPENDENT_FAIL", "missing_manifest_fail")

        # Case 5: Authenticated archive missing HLA registry issuer + independent caller FAIL -> WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL!
        def _strip_iss(c: dict[str, Any]) -> None:
            for ifld in mod.INS_DONOR_ISSUER_FIELDS:
                c["hla_allele_panel_records"].pop(ifld, None)

        o_noiss_fail, st_noiss_fail = _build_resealed(
            "ins",
            store_key_mode=mode,
            cur_mutator=_strip_iss,
            parent_mutator=lambda p: p.__setitem__("gsis_si", 1.0),
        )
        r_5a = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_noiss_fail, arm_manifest, trusted_evidence_store=st_noiss_fail)
        _assert_ins_fail_no_hold_label(r_5a, "WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL", "missing_issuer_caller_fail")

        # Unauthenticated store (None) + missing archived issuer + caller FAIL -> WITHHELD_NO_AUTHENTICATED_ARCHIVE_WITH_INDEPENDENT_FAIL!
        r_5b = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_noiss_fail, arm_manifest, trusted_evidence_store=None)
        _assert_ins_fail_no_hold_label(r_5b, "WITHHELD_NO_AUTHENTICATED_ARCHIVE_WITH_INDEPENDENT_FAIL", "unauth_missing_issuer_caller_fail")

        # Case 6: Authenticated archive missing primary HLA roster or donor_ids + independent caller FAIL -> WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL!
        o_norost_fail, st_norost_fail = _build_resealed(
            "ins",
            store_key_mode=mode,
            cur_mutator=lambda c: c.pop("hla_allele_panel_records", None),
            parent_mutator=lambda p: p.__setitem__("mlh1dn_used", True),
        )
        r_6a = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_norost_fail, arm_manifest, trusted_evidence_store=st_norost_fail)
        _assert_ins_fail_no_hold_label(r_6a, "WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL", "missing_primary_roster_caller_fail")

        # Authenticated archive missing primary HLA roster WITHOUT independent FAIL -> governed HOLD / UNVERIFIED_HOLD_INCOMPLETE_ARCHIVE!
        o_norost_hold, st_norost_hold = _build_resealed(
            "ins",
            store_key_mode=mode,
            cur_mutator=lambda c: c.pop("hla_allele_panel_records", None),
        )
        r_6b = mod.evaluate_gate34_ins_l82i_elisa_pe2max(o_norost_hold, arm_manifest, trusted_evidence_store=st_norost_hold)
        assert r_6b["verdict"] == "HOLD" and r_6b["promotion_authorized"] is False
        for ik in ins_official_keys:
            assert r_6b[ik] is None
        assert r_6b["ins_statistics_derivation_source"] == "UNVERIFIED_HOLD_INCOMPLETE_ARCHIVE"

    # Synthetic fixture INS missing archive + caller FAIL -> NEVER *_HOLD_*!
    fx_ins = mod._canonical_synthetic_gate34_fixtures()["ins"]
    fx_ins_no_arch_fail = copy.deepcopy(fx_ins)
    fx_ins_no_arch_fail.pop("current_assay_evidence_record")
    fx_ins_no_arch_fail["editor_class"] = "PE4max"
    r_syn_fail = mod.evaluate_gate34_ins_l82i_elisa_pe2max(fx_ins_no_arch_fail, arm_manifest)
    assert r_syn_fail["verdict"] == "FAIL" and r_syn_fail["promotion_authorized"] is False
    for ik in ins_official_keys:
        assert r_syn_fail[ik] is None
    assert r_syn_fail["ins_statistics_derivation_source"] == "WITHHELD_NO_AUTHENTICATED_ARCHIVE_WITH_INDEPENDENT_FAIL"
    assert "_HOLD_" not in r_syn_fail["ins_statistics_derivation_source"]

    # Companion side contract & protocol doc declare Round-13 Audit R12-07 invariants & tags symmetrically!
    sc = mod.load_strict_json(SIDE_CONTRACT_PATH)
    sh_gate = sc["executable_gate_34_subgates"]["Gate_34_SHIELD_SEL"]
    ins_gate = sc["executable_gate_34_subgates"]["Gate_34_INS_L82I_ELISA_PE2MAX"]
    assert sh_gate["omitted_peak_never_substitutes_trough_for_ro_agreement"] is True
    assert sh_gate["fail_verdict_never_emits_hold_derivation_source"] is True
    assert ins_gate["fail_verdict_never_emits_hold_derivation_source"] is True
    assert "WITHHELD_NO_AUTHENTICATED_ARCHIVE_WITH_INDEPENDENT_FAIL" in ins_gate["ins_statistics_derivation_sources"]
    assert set(ins_gate["ins_statistics_derivation_sources"]) == set(mod.INS_STATISTICS_DERIVATION_SOURCES)
    assert set(sh_gate["shield_statistics_derivation_sources"]) == set(mod.SHIELD_STATISTICS_DERIVATION_SOURCES)
    proto = PROTOCOL_PATH.read_text(encoding="utf-8")
    assert "Audit R12-07" in proto
    assert "WITHHELD_NO_AUTHENTICATED_ARCHIVE_WITH_INDEPENDENT_FAIL" in proto


def test_23_round14_review_live_gate32_debris_recall_and_gate34_gate36_decollision() -> None:
    """Round-14 Review Blueprint-Alignment Closure:
    (1) Upstream W6-C1 lot-release authority MUST be GATE-34 across ALL 4 modules, explicitly rejecting
        GATE-32 as a live DEC-130 role collision;
    (2) Module current-assay gate_sources MUST be collision-free GATE-36-{SHIELD,INS,CUFF,INVVAX};
    (3) SHIELD MUST enforce mandatory authenticated live GATE-32 (DEC-130 / GY-010) whole-islet-debris
        recall co-prerequisite across record_id, archive_sha256, and both store lookup modes
        (missing -> HOLD_MISSING_LIVE_GATE32_WHOLE_DEBRIS_RECALL; missing + FAIL -> FAIL without *_HOLD_*;
        coherent partial coverage -> HOLD_LIVE_GATE32_PARTIAL_EPITOPE_COVERAGE_GRADED_CAP;
        l95 < 0.70 / residual > 0.30 / unrelated_recall_preserved=False / wrong lot / tamper / alias conflict -> FAIL;
        valid PASS_DEBRIS_RECALL_FULL_CREDIT -> PASS with promotion_authorized=True);
    (4) Direct W6-C1 GATE-34 upstream_record relay auto-seals & stores live_gate32_debris_recall_record;
    (5) Draft, protocol, side contract, and GY-035 align Blueprint test labels (Test 2B, 2A, 3, 1, 4 & 5 / GY-032)
        and prospective +0.00 pp live framing with all Review scientific caveats.
    """
    mod = _load_verifier()
    arm_manifest, _ = mod.load_and_verify_arm_manifest(ARM_MANIFEST_PATH)

    # 1. Exported canonical gate source bindings (including Wave-6 fold-in compatibility aliases)
    assert mod.CANONICAL_UPSTREAM_GATE34_SOURCE == "GATE-34"
    assert mod.CANONICAL_GATE32_SOURCE == "GATE-34"
    assert mod.CANONICAL_LIVE_GATE32_DEBRIS_RECALL_SOURCE == "GATE-32"
    expected_mod_sources = {
        "shield": "GATE-36-SHIELD",
        "ins": "GATE-36-INS",
        "cuff": "GATE-36-CUFF",
        "invvax": "GATE-36-INVVAX",
    }
    assert dict(mod.CANONICAL_GATE36_MODULE_SOURCES) == expected_mod_sources
    assert dict(mod.CANONICAL_GATE34_MODULE_SOURCES) == expected_mod_sources

    evaluators = (
        ("shield", mod.evaluate_gate34_shield_sel),
        ("ins", mod.evaluate_gate34_ins_l82i_elisa_pe2max),
        ("cuff", mod.evaluate_gate34_cuff_v2),
        ("invvax", mod.evaluate_gate34_invvax_recall),
    )
    shield_official_keys = (
        "pan_dq_peak_ro_pct",
        "pan_dq_plasma_trough_ro_pct",
        "pan_dq_dln_trough_ro_pct",
        "dln_trough_on_target_ro_pct",
        "recomputed_selectivity_ratio",
    )

    # 2. All 4 modules enforce upstream GATE-34 + current GATE-36-<MODULE> and explicitly reject GATE-32 role collision
    for mode in ("record_id", "archive_sha256", "both"):
        for mod_name, fn in evaluators:
            obs, st = mod.make_authenticated_gate34_fixture_and_store(
                mod_name, arm_manifest=arm_manifest, store_key_mode=mode
            )
            assert obs["upstream_lot_evidence_record"]["gate_source"] == "GATE-34"
            assert obs["current_assay_evidence_record"]["gate_source"] == expected_mod_sources[mod_name]
            r_ok = fn(obs, arm_manifest, trusted_evidence_store=st)
            assert r_ok["decision"] == "PASS" and r_ok["promotion_authorized"] is True

            # Reject live GATE-32 role collision on upstream_lot_evidence_record
            o_coll = copy.deepcopy(obs)
            up_coll = copy.deepcopy(o_coll["upstream_lot_evidence_record"])
            up_coll["gate_source"] = "GATE-32"
            o_coll["upstream_lot_evidence_record"] = mod.seal_evidence_record(up_coll)
            st_coll = mod.build_trusted_store_for_obs(o_coll, store_key_mode=mode)
            r_coll = fn(o_coll, arm_manifest, trusted_evidence_store=st_coll)
            assert r_coll["verdict"] == "FAIL" and r_coll["promotion_authorized"] is False
            assert any("LIVE_GATE32_ROLE_COLLISION_REJECTED" in r for r in r_coll["reasons"])

            # Reject legacy GATE-34-<MODULE> current-assay gate_source
            o_leg = copy.deepcopy(obs)
            cur_leg = copy.deepcopy(o_leg["current_assay_evidence_record"])
            cur_leg["gate_source"] = f"GATE-34-{mod_name.upper()}"
            o_leg["current_assay_evidence_record"] = mod.seal_evidence_record(cur_leg)
            st_leg = mod.build_trusted_store_for_obs(o_leg, store_key_mode=mode)
            r_leg = fn(o_leg, arm_manifest, trusted_evidence_store=st_leg)
            assert r_leg["verdict"] == "FAIL" and r_leg["promotion_authorized"] is False
            assert any("CURRENT_ASSAY_EVIDENCE_RECORD_GATE_SOURCE_MISMATCH" in r for r in r_leg["reasons"])

        # 3. SHIELD mandatory live GATE-32 whole-islet-debris recall co-prerequisite (all 3 lookup modes)
        sh_ok, st_ok = mod.make_authenticated_gate34_fixture_and_store(
            "shield", arm_manifest=arm_manifest, store_key_mode=mode
        )
        assert sh_ok["live_gate32_debris_recall_record"]["gate_source"] == "GATE-32"
        assert sh_ok["live_gate32_debris_recall_record"]["decision"] == "PASS_DEBRIS_RECALL_FULL_CREDIT"

        # Exact threshold boundary (l95 == 0.70, residual == 0.30, unrelated == True) -> PASS!
        sh_bnd = copy.deepcopy(sh_ok)
        g32_bnd = copy.deepcopy(sh_bnd["live_gate32_debris_recall_record"])
        g32_bnd.update({
            "debris_recall_l95_suppressed_frac": 0.70,
            "residual_class2_recall_u95_frac": 0.30,
            "unrelated_recall_preserved": True,
        })
        sh_bnd["live_gate32_debris_recall_record"] = mod.seal_evidence_record(g32_bnd)
        st_bnd = mod.build_trusted_store_for_obs(sh_bnd, store_key_mode=mode)
        r_bnd = mod.evaluate_gate34_shield_sel(sh_bnd, arm_manifest, trusted_evidence_store=st_bnd)
        assert r_bnd["decision"] == "PASS" and r_bnd["promotion_authorized"] is True

        # Missing live_gate32_debris_recall_record (deleted OR None) -> HOLD (HOLD_MISSING_LIVE_GATE32_WHOLE_DEBRIS_RECALL)
        for omit_kind in ("pop", "none"):
            sh_miss = copy.deepcopy(sh_ok)
            if omit_kind == "pop":
                sh_miss.pop("live_gate32_debris_recall_record")
            else:
                sh_miss["live_gate32_debris_recall_record"] = None
            r_miss = mod.evaluate_gate34_shield_sel(sh_miss, arm_manifest, trusted_evidence_store=st_ok)
            assert r_miss["verdict"] == "HOLD" and r_miss["decision"] == "HOLD"
            assert r_miss["promotion_authorized"] is False
            assert "HOLD_MISSING_LIVE_GATE32_WHOLE_DEBRIS_RECALL" in r_miss["reasons"]
            assert "live_gate32_debris_recall_record" in r_miss["missing_fields"]
            for k in shield_official_keys:
                assert r_miss[k] is None
            assert r_miss["shield_statistics_derivation_source"] == "UNVERIFIED_HOLD_NO_AUTHENTICATED_ARCHIVE"

            # Coexisting with independent FAIL -> FAIL (NEVER *_HOLD_* derivation source!)
            sh_miss_fail = copy.deepcopy(sh_miss)
            sh_miss_fail["off_target_kd_l95_um"] = 7.5
            r_mf = mod.evaluate_gate34_shield_sel(sh_miss_fail, arm_manifest, trusted_evidence_store=st_ok)
            assert r_mf["verdict"] == "FAIL" and r_mf["promotion_authorized"] is False
            for k in shield_official_keys:
                assert r_mf[k] is None
            assert r_mf["shield_statistics_derivation_source"] == "WITHHELD_NO_AUTHENTICATED_ARCHIVE_WITH_INDEPENDENT_FAIL"
            assert "_HOLD_" not in r_mf["shield_statistics_derivation_source"]

        # Unresolved live_gate32_debris_recall_record in store (store has only up + cur) -> HOLD_UNRESOLVED_TRUSTED_EVIDENCE_STORE!
        st_no_g32 = copy.deepcopy(st_ok)
        st_no_g32.pop(sh_ok["live_gate32_debris_recall_record"]["record_id"], None)
        st_no_g32.pop(sh_ok["live_gate32_debris_recall_record"]["archive_sha256"], None)
        r_unres = mod.evaluate_gate34_shield_sel(sh_ok, arm_manifest, trusted_evidence_store=st_no_g32)
        assert r_unres["verdict"] == "HOLD" and r_unres["decision"] == "HOLD_UNRESOLVED_TRUSTED_EVIDENCE_STORE"
        assert r_unres["promotion_authorized"] is False
        assert any("live_gate32_debris_recall_record" in r for r in r_unres["reasons"])
        for k in shield_official_keys:
            assert r_unres[k] is None

        # Coherent partial-epitope-coverage HOLD_PARTIAL_EPITOPE_COVERAGE_GRADED_CAP -> HOLD, promotion_authorized=False
        sh_part = copy.deepcopy(sh_ok)
        g32_part = copy.deepcopy(sh_part["live_gate32_debris_recall_record"])
        g32_part.update({
            "decision": "HOLD_PARTIAL_EPITOPE_COVERAGE_GRADED_CAP",
            "authority_scope": "REJECTED_OR_HELD",
            "bank_qualified": False,
            "promotion_authorized": False,
            "debris_recall_verdict": "HOLD_PARTIAL_EPITOPE_COVERAGE_GRADED_CAP",
            "debris_recall_l95_suppressed_frac": 0.55,
            "residual_class2_recall_u95_frac": 0.45,
            "unrelated_recall_preserved": True,
        })
        sh_part["live_gate32_debris_recall_record"] = mod.seal_evidence_record(g32_part)
        st_part = mod.build_trusted_store_for_obs(sh_part, store_key_mode=mode)
        r_part = mod.evaluate_gate34_shield_sel(sh_part, arm_manifest, trusted_evidence_store=st_part)
        assert r_part["verdict"] == "HOLD" and r_part["decision"] == "HOLD"
        assert r_part["promotion_authorized"] is False
        assert "HOLD_LIVE_GATE32_PARTIAL_EPITOPE_COVERAGE_GRADED_CAP" in r_part["reasons"]

        # Partial-coverage HOLD with unrelated_recall_preserved=False OR promotion_authorized=True -> FAIL!
        for bad_part_upd in (
            {"unrelated_recall_preserved": False},
            {"promotion_authorized": True},
            {"debris_recall_verdict": "PASS_DEBRIS_RECALL_FULL_CREDIT"},
        ):
            sh_bp = copy.deepcopy(sh_part)
            g32_bp = copy.deepcopy(sh_bp["live_gate32_debris_recall_record"])
            g32_bp.update(bad_part_upd)
            sh_bp["live_gate32_debris_recall_record"] = mod.seal_evidence_record(g32_bp)
            st_bp = mod.build_trusted_store_for_obs(sh_bp, store_key_mode=mode)
            r_bp = mod.evaluate_gate34_shield_sel(sh_bp, arm_manifest, trusted_evidence_store=st_bp)
            assert r_bp["verdict"] == "FAIL" and r_bp["promotion_authorized"] is False

        # Below-threshold zero-tolerance failures, adverse verdict, wrong gate_source/lot/product, producer flags -> FAIL!
        for adv_upd, exp_substr in (
            ({"debris_recall_l95_suppressed_frac": 0.6999999995}, "LIVE_GATE32_DEBRIS_RECALL_L95_BELOW_0P70_FAIL"),
            ({"residual_class2_recall_u95_frac": 0.3000000005}, "LIVE_GATE32_RESIDUAL_CLASS2_RECALL_U95_GT_0P30_FAIL"),
            ({"unrelated_recall_preserved": False}, "LIVE_GATE32_UNRELATED_RECALL_NOT_PRESERVED_FAIL"),
            ({"debris_recall_verdict": "FAIL_DEBRIS_RECALL"}, "LIVE_GATE32_DEBRIS_RECALL_VERDICT_FAIL"),
            ({"gate_source": "GATE-34"}, "LIVE_GATE32_DEBRIS_RECALL_RECORD_GATE_SOURCE_MISMATCH"),
            ({"lot_id": "WRONG_LOT_999"}, "LIVE_GATE32_DEBRIS_RECALL_RECORD_CROSS_LOT_MISMATCH"),
            ({"product_id": "ISLET1_WRONG_PRODUCT"}, "LIVE_GATE32_DEBRIS_RECALL_RECORD_CROSS_PRODUCT_MISMATCH"),
            ({"physical_qualification_complete": False}, "PHYSICAL_QUALIFICATION_COMPLETE_FALSE_REJECTED"),
            ({"modeled_qualification_only": True}, "MODELED_QUALIFICATION_ONLY_TRUE_REJECTED"),
        ):
            sh_adv = copy.deepcopy(sh_ok)
            g32_adv = copy.deepcopy(sh_adv["live_gate32_debris_recall_record"])
            g32_adv.update(adv_upd)
            sh_adv["live_gate32_debris_recall_record"] = mod.seal_evidence_record(g32_adv)
            st_adv = mod.build_trusted_store_for_obs(sh_adv, store_key_mode=mode)
            r_adv = mod.evaluate_gate34_shield_sel(sh_adv, arm_manifest, trusted_evidence_store=st_adv)
            assert r_adv["verdict"] == "FAIL" and r_adv["promotion_authorized"] is False, f"{adv_upd}: {r_adv}"
            assert any(exp_substr in r for r in r_adv["reasons"]), f"Missing {exp_substr} in {r_adv['reasons']}"

        # Missing individual biological fields inside live_gate32_debris_recall_record -> HOLD!
        for bio_fld in (
            "debris_recall_verdict",
            "debris_recall_l95_suppressed_frac",
            "residual_class2_recall_u95_frac",
            "unrelated_recall_preserved",
        ):
            sh_mb = copy.deepcopy(sh_ok)
            g32_mb = copy.deepcopy(sh_mb["live_gate32_debris_recall_record"])
            g32_mb.pop(bio_fld)
            sh_mb["live_gate32_debris_recall_record"] = mod.seal_evidence_record(g32_mb)
            st_mb = mod.build_trusted_store_for_obs(sh_mb, store_key_mode=mode)
            r_mb = mod.evaluate_gate34_shield_sel(sh_mb, arm_manifest, trusted_evidence_store=st_mb)
            assert r_mb["verdict"] == "HOLD" and r_mb["promotion_authorized"] is False
            assert f"live_gate32_debris_recall_record.{bio_fld}" in r_mb["missing_fields"]

        # Store tamper & conflicting alias on live_gate32_debris_recall_record -> FAIL (NEVER *_HOLD_*!)
        g32_key = sh_ok["live_gate32_debris_recall_record"]["archive_sha256" if mode == "archive_sha256" else "record_id"]
        st_tamp = copy.deepcopy(st_ok)
        st_tamp[g32_key]["debris_recall_l95_suppressed_frac"] = 0.99
        r_tamp = mod.evaluate_gate34_shield_sel(sh_ok, arm_manifest, trusted_evidence_store=st_tamp)
        assert r_tamp["verdict"] == "FAIL" and r_tamp["promotion_authorized"] is False
        assert "_HOLD_" not in r_tamp["shield_statistics_derivation_source"]
        if mode == "both":
            assert any("CONFLICTING_TRUSTED_STORE_INDEX_ALIASES:live_gate32_debris_recall_record" in r for r in r_tamp["reasons"])

        # Direct W6-C1 GATE-34 upstream_record relay auto-builds & stores matching live GATE-32 record!
        custom_csha = hashlib.sha256(f"custom_w6_c1_relay_{mode}".encode()).hexdigest()
        custom_up = mod._make_evidence_record_v2(
            record_id=f"G34:ISLET1_DESIGN_Y_V3:LOT_relay_{mode.upper()}:MCB_Y_01",
            gate_source="GATE-34",
            product_id="ISLET1_DESIGN_Y_V3",
            lot_id=f"LOT_relay_{mode.upper()}",
            bank_id="MCB_Y_01",
            bank_origin="allogeneic_hiPSC",
            construct_manifest_sha256=custom_csha,
            evidence_tier="AUTHENTICATED_ARCHIVED_WETLAB",
            decision="PASS",
            authority_scope="CLINICAL_LOT_RELEASE",
            bank_qualified=True,
            promotion_authorized=True,
        )
        sh_ho, st_ho = mod.make_authenticated_gate34_fixture_and_store(
            "shield", arm_id="Y", arm_manifest=arm_manifest, upstream_record=custom_up, store_key_mode=mode
        )
        assert sh_ho["live_gate32_debris_recall_record"]["lot_id"] == custom_up["lot_id"]
        assert sh_ho["live_gate32_debris_recall_record"]["construct_manifest_sha256"] == custom_csha
        r_ho = mod.evaluate_gate34_shield_sel(sh_ho, arm_manifest, trusted_evidence_store=st_ho)
        assert r_ho["decision"] == "PASS" and r_ho["promotion_authorized"] is True

    # Malformed live_gate32_debris_recall_record & biological fields -> FAIL_MALFORMED_INPUT (NO unhandled exception)
    sh_syn = mod._canonical_synthetic_gate34_fixtures()["shield"]
    assert mod.evaluate_gate34_shield_sel({**sh_syn, "live_gate32_debris_recall_record": []}, arm_manifest)["decision"] == "FAIL_MALFORMED_INPUT"
    for bad_bio in (
        {"debris_recall_l95_suppressed_frac": True},
        {"debris_recall_l95_suppressed_frac": 1.5},
        {"residual_class2_recall_u95_frac": -0.1},
        {"unrelated_recall_preserved": "True"},
    ):
        o_mf = copy.deepcopy(sh_syn)
        g_mf = copy.deepcopy(o_mf["live_gate32_debris_recall_record"])
        g_mf.update(bad_bio)
        o_mf["live_gate32_debris_recall_record"] = mod.seal_evidence_record(g_mf)
        assert mod.evaluate_gate34_shield_sel(o_mf, arm_manifest)["decision"] == "FAIL_MALFORMED_INPUT"

    # 4. Cross-surface alignment of Blueprint test labels & Review prospective scientific honesty
    if not (ROOT / ".openislet_public_bundle").is_file():
        draft_txt = DRAFT_PATH.read_text(encoding="utf-8")
        for required_tok in (
            "IIP-0057", "DEC-138", "GATE-36", "GY-035", "GATE-34", "GATE-32",
            "Test 2B (Recurrent autoimmunity)", "Test 2A (Rejection of donor cells)",
            "Test 3 (Early innate/NK/macrophage/blood-contact attack)", "Test 1 (Insulin response)",
            "Tests 4 & 5", "GY-032", "+0.00 pp", "57%", "76.51%", "77.64%",
            "PASS_DEBRIS_RECALL_FULL_CREDIT",
        ):
            assert required_tok in draft_txt, f"Draft missing required Round-14 Review alignment token: {required_tok}"

    sc = mod.load_strict_json(SIDE_CONTRACT_PATH)
    assert sc["governance_and_invariants"]["live_odds_credit_before_wetlab_pp"] == 0.0
    assert sc["executable_gate_34_subgates"]["common_promotion_and_manifest_invariants"]["upstream_lot_release_gate_source"] == "GATE-34"
    assert sc["executable_gate_34_subgates"]["common_promotion_and_manifest_invariants"]["rejected_upstream_role_collision_source"] == "GATE-32"
    assert sc["executable_gate_34_subgates"]["Gate_34_SHIELD_SEL"]["live_gate32_debris_recall_required"] is True
    assert "Test_2B_Recurrent_Autoimmunity" in sc["official_blueprint_test_alignment"]
    assert "Test_1_Insulin_Response" in sc["official_blueprint_test_alignment"]


def test_24_mercodia_10_1113_01_insulin_elisa_rejected_for_c_peptide() -> None:
    """Post-review fix: Mercodia 10-1113-01 is an Insulin ELISA (<0.01% C-peptide
    cross-reactivity) and MUST be excluded from the authorized C-peptide assay allowlist."""
    mod = _load_verifier()
    allowed = mod.GOVERNED_CPEP_ELISA_KIT_CATALOGS["Mercodia"]
    assert "MERCODIA-10-1136-01" in allowed
    assert "MERCODIA-10-1141-01" in allowed
    assert "MERCODIA-10-1113-01" not in allowed
    sc = mod.load_strict_json(SIDE_CONTRACT_PATH)
    sc_mercodia = sc["executable_gate_34_subgates"]["Gate_34_INS_L82I_ELISA_PE2MAX"]["governed_kit_catalog_allowlist"]["Mercodia"]
    assert "MERCODIA-10-1113-01" not in sc_mercodia
    assert "MERCODIA-10-1136-01" in sc_mercodia


def test_25_rem08_rem09_rem28_rem33_gate45_gate39_free_thiol_and_canonical_aliases() -> None:
    """Phase-3 Audit Remediations REM-08, REM-09, REM-10, REM-13, REM-28, REM-33 on GATE-36."""
    mod = _load_verifier()
    arm_manifest, _ = mod.load_and_verify_arm_manifest(ARM_MANIFEST_PATH)

    # REM-13: wetlab_contract.py pin updated to canonical v0.9.0 DEC-136 digest
    assert mod.FROZEN_LIMS_SHA256["scripts/wetlab_contract.py"] == (
        "6bb3955530f8f05d3b2e88f7a36c507804ddae2476dd1ebd685e39a945666de2"
    )

    # REM-33: Canonical GATE-36 evaluator aliases exported cleanly
    assert mod.evaluate_gate36_shield_sel is mod.evaluate_gate34_shield_sel
    assert mod.evaluate_gate36_ins_l82i is mod.evaluate_gate34_ins_l82i_elisa_pe2max
    assert mod.evaluate_gate36_cuff_v2 is mod.evaluate_gate34_cuff_v2
    assert mod.evaluate_gate36_invvax is mod.evaluate_gate34_invvax_recall

    # REM-08 & REM-10: SHIELD requires producer_gate_id == GATE-45, part_a_on_target_unblocked_u95 <= 0.30, & provenance hashes
    sh_ok, st_ok = mod.make_authenticated_gate34_fixture_and_store("shield", arm_manifest=arm_manifest, store_key_mode="both")
    assert mod.evaluate_gate36_shield_sel(sh_ok, arm_manifest, trusted_evidence_store=st_ok)["promotion_authorized"] is True
    for bad_upd, exp_substr in (
        ({"producer_gate_id": "GATE-32"}, "LIVE_GATE32_PRODUCER_GATE_NOT_GATE45_FAIL"),
        ({"part_a_on_target_unblocked_u95": 0.4291}, "LIVE_GATE32_PART_A_ONTARGET_U95_GT_0P30_FAIL"),
        ({"source_observation_sha256": "0" * 64}, "LIVE_GATE32_INVALID_SOURCE_OBSERVATION_SHA256_FAIL"),
        ({"enrollment_roster_sha256": "not-a-sha"}, "LIVE_GATE32_INVALID_ENROLLMENT_ROSTER_SHA256_FAIL"),
    ):
        o = copy.deepcopy(sh_ok)
        g = copy.deepcopy(o["live_gate32_debris_recall_record"])
        g.update(bad_upd)
        o["live_gate32_debris_recall_record"] = mod.seal_evidence_record(g)
        st = mod.build_trusted_store_for_obs(o, store_key_mode="both")
        r = mod.evaluate_gate36_shield_sel(o, arm_manifest, trusted_evidence_store=st)
        assert r["verdict"] == "FAIL" and r["promotion_authorized"] is False
        assert any(exp_substr in x for x in r["reasons"]), r["reasons"]

    # REM-09 & REM-28: Cuff v2.0 requires authenticated GATE-39 anti-PEG strata AND enforces free_thiol_um bounds
    cf_ok, cf_st = mod.make_authenticated_gate34_fixture_and_store("cuff", arm_manifest=arm_manifest, store_key_mode="both")
    assert mod.evaluate_gate36_cuff_v2(cf_ok, arm_manifest, trusted_evidence_store=cf_st)["promotion_authorized"] is True

    # Missing GATE-39 -> HOLD_MISSING_GATE39_CUFF_STRATUM_COVERAGE
    cf_miss = copy.deepcopy(cf_ok)
    cf_miss.pop("gate39_cuff_stratum_coverage_record")
    r_miss = mod.evaluate_gate36_cuff_v2(cf_miss, arm_manifest, trusted_evidence_store=cf_st)
    assert r_miss["verdict"] == "HOLD" and "HOLD_MISSING_GATE39_CUFF_STRATUM_COVERAGE" in r_miss["reasons"]

    # Anti-PEG stratum failures -> FAIL
    for bad_g39, exp_substr in (
        ({"high_anti_peg_sera_n": 6}, "GATE39_HIGH_ANTI_PEG_SERA_N_LT_12_FAIL"),
        ({"high_anti_peg_sera_fail": 1}, "GATE39_HIGH_ANTI_PEG_SERA_FAIL_NONZERO"),
        ({"high_anti_peg_donors_ge_1000ng_ml": 2}, "GATE39_HIGH_ANTI_PEG_DONORS_GE_1000_LT_3_FAIL"),
        ({"residual_sa_ng_per_cm2": 0.25}, "GATE39_RESIDUAL_SA_GT_0P1_NG_CM2_FAIL"),
        ({"lot_id": "OTHER_LOT"}, "GATE39_CUFF_STRATUM_COVERAGE_RECORD_CROSS_LOT_MISMATCH"),
    ):
        o = copy.deepcopy(cf_ok)
        g = copy.deepcopy(o["gate39_cuff_stratum_coverage_record"])
        g.update(bad_g39)
        o["gate39_cuff_stratum_coverage_record"] = mod.seal_evidence_record(g)
        st = mod.build_trusted_store_for_obs(o, store_key_mode="both")
        r = mod.evaluate_gate36_cuff_v2(o, arm_manifest, trusted_evidence_store=st)
        assert r["verdict"] == "FAIL" and r["promotion_authorized"] is False
        assert any(exp_substr in x for x in r["reasons"]), r["reasons"]

    # REM-28: free_thiol_um > 5.0 -> FAIL; 1.0 < free_thiol_um <= 5.0 -> HOLD
    cf_ft_hold = _reseal_current_assay(mod, {**cf_ok, "free_thiol_um": 2.5}, {"free_thiol_um": 2.5})
    r_fth = mod.evaluate_gate36_cuff_v2(cf_ft_hold, arm_manifest, trusted_evidence_store=mod.build_trusted_store_for_obs(cf_ft_hold, store_key_mode="both"))
    assert r_fth["verdict"] == "HOLD" and any("FREE_THIOL_UM_INTERMEDIATE" in x for x in r_fth["reasons"])

    cf_ft_fail = _reseal_current_assay(mod, {**cf_ok, "free_thiol_um": 8.0}, {"free_thiol_um": 8.0})
    r_ftf = mod.evaluate_gate36_cuff_v2(cf_ft_fail, arm_manifest, trusted_evidence_store=mod.build_trusted_store_for_obs(cf_ft_fail, store_key_mode="both"))
    assert r_ftf["verdict"] == "FAIL" and any("FREE_THIOL_UM_FAIL" in x for x in r_ftf["reasons"])


def test_26_stage1_redteam_high01_trackb_firewall_and_high15_gate39_cuff_flags() -> None:
    """HIGH-01 (mandatory trackb_atg_triggered is False) & HIGH-15 (GATE-39 cuff_present / streptavidin_free_cuff_verified)."""
    mod = _load_verifier()
    arm_manifest, _ = mod.load_and_verify_arm_manifest(ARM_MANIFEST_PATH)

    # HIGH-01: trackb_atg_triggered=True -> FAIL; omitted -> HOLD (missing_fields)
    sh_ok, _ = mod.make_authenticated_gate34_fixture_and_store("shield", arm_manifest=arm_manifest, store_key_mode="both")

    sh_tb_true = copy.deepcopy(sh_ok)
    g32_t = copy.deepcopy(sh_tb_true["live_gate32_debris_recall_record"])
    g32_t["trackb_atg_triggered"] = True
    sh_tb_true["live_gate32_debris_recall_record"] = mod.seal_evidence_record(g32_t)
    r_tb_t = mod.evaluate_gate36_shield_sel(
        sh_tb_true, arm_manifest, trusted_evidence_store=mod.build_trusted_store_for_obs(sh_tb_true, store_key_mode="both")
    )
    assert r_tb_t["verdict"] == "FAIL" and r_tb_t["promotion_authorized"] is False
    assert any("LIVE_GATE32_TRACKB_ATG_TRIGGERED_FAIL" in x for x in r_tb_t["reasons"])

    sh_tb_omit = copy.deepcopy(sh_ok)
    g32_o = copy.deepcopy(sh_tb_omit["live_gate32_debris_recall_record"])
    g32_o.pop("trackb_atg_triggered", None)
    sh_tb_omit["live_gate32_debris_recall_record"] = mod.seal_evidence_record(g32_o)
    r_tb_o = mod.evaluate_gate36_shield_sel(
        sh_tb_omit, arm_manifest, trusted_evidence_store=mod.build_trusted_store_for_obs(sh_tb_omit, store_key_mode="both")
    )
    assert r_tb_o["verdict"] == "HOLD" and r_tb_o["promotion_authorized"] is False
    assert "live_gate32_debris_recall_record.trackb_atg_triggered" in r_tb_o["missing_fields"]

    # HIGH-15: cuff_present=False / None and streptavidin_free_cuff_verified=False / None -> FAIL
    cf_ok, _ = mod.make_authenticated_gate34_fixture_and_store("cuff", arm_manifest=arm_manifest, store_key_mode="both")
    for bad_upd, exp_substr in (
        ({"cuff_present": False}, "GATE39_CUFF_PRESENT_NOT_TRUE_FAIL"),
        ({"cuff_present": None}, "GATE39_CUFF_PRESENT_NOT_TRUE_FAIL"),
        ({"streptavidin_free_cuff_verified": False}, "GATE39_STREPTAVIDIN_FREE_CUFF_VERIFIED_FALSE_FAIL"),
        ({"streptavidin_free_cuff_verified": None}, "GATE39_STREPTAVIDIN_FREE_CUFF_VERIFIED_FALSE_FAIL"),
    ):
        o = copy.deepcopy(cf_ok)
        g = copy.deepcopy(o["gate39_cuff_stratum_coverage_record"])
        g.update(bad_upd)
        o["gate39_cuff_stratum_coverage_record"] = mod.seal_evidence_record(g)
        st = mod.build_trusted_store_for_obs(o, store_key_mode="both")
        r = mod.evaluate_gate36_cuff_v2(o, arm_manifest, trusted_evidence_store=st)
        assert r["verdict"] == "FAIL" and r["promotion_authorized"] is False, f"{bad_upd}: {r}"
        assert any(exp_substr in x for x in r["reasons"]), r["reasons"]

    # Declared cuff_present=True and streptavidin_free_cuff_verified=True still passes cleanly
    o_ok = copy.deepcopy(cf_ok)
    g_ok = copy.deepcopy(o_ok["gate39_cuff_stratum_coverage_record"])
    g_ok.update({"cuff_present": True, "streptavidin_free_cuff_verified": True})
    o_ok["gate39_cuff_stratum_coverage_record"] = mod.seal_evidence_record(g_ok)
    r_ok = mod.evaluate_gate36_cuff_v2(
        o_ok, arm_manifest, trusted_evidence_store=mod.build_trusted_store_for_obs(o_ok, store_key_mode="both")
    )
    assert r_ok["promotion_authorized"] is True


def test_27_stage2_redteam_s2_high03_gate39_non_promotion_and_low01_whitespace() -> None:
    """S2-HIGH-03: DEC-150 non-promotion alignment on gate39_cuff_stratum_coverage_record; S2-LOW-01: reject whitespace-padded strings."""
    mod = _load_verifier()
    arm_manifest, _ = mod.load_and_verify_arm_manifest(ARM_MANIFEST_PATH)

    # Default authenticated Cuff fixture aligns with DEC-150 non-promotion
    cf_ok, cf_st = mod.make_authenticated_gate34_fixture_and_store("cuff", arm_manifest=arm_manifest, store_key_mode="both")
    g39_def = cf_ok["gate39_cuff_stratum_coverage_record"]
    assert g39_def["authority_scope"] == "COMPONENT_QUALIFICATION_ONLY"
    assert g39_def["promotion_authorized"] is False
    assert g39_def["cuff_present"] is True
    assert mod.evaluate_gate36_cuff_v2(cf_ok, arm_manifest, trusted_evidence_store=cf_st)["promotion_authorized"] is True

    # COMPANION_CUFF_STRATUM_COVERAGE with promotion_authorized=False and release_authorizing=False also passes cleanly
    o_comp = copy.deepcopy(cf_ok)
    g_comp = copy.deepcopy(o_comp["gate39_cuff_stratum_coverage_record"])
    g_comp["authority_scope"] = "COMPANION_CUFF_STRATUM_COVERAGE"
    g_comp["release_authorizing"] = False
    o_comp["gate39_cuff_stratum_coverage_record"] = mod.seal_evidence_record(g_comp)
    assert mod.evaluate_gate36_cuff_v2(
        o_comp, arm_manifest, trusted_evidence_store=mod.build_trusted_store_for_obs(o_comp, store_key_mode="both")
    )["promotion_authorized"] is True

    # Self-promoted GATE-39 (CLINICAL_LOT_RELEASE, promotion_authorized=True, or release_authorizing=True) MUST FAIL
    for bad_promo in (
        {"authority_scope": "CLINICAL_LOT_RELEASE", "bank_qualified": True, "promotion_authorized": True},
        {"authority_scope": "COMPONENT_QUALIFICATION_ONLY", "promotion_authorized": True},
        {"authority_scope": "COMPONENT_QUALIFICATION_ONLY", "release_authorizing": True},
    ):
        o_bad = copy.deepcopy(cf_ok)
        g_bad = copy.deepcopy(o_bad["gate39_cuff_stratum_coverage_record"])
        g_bad.update(bad_promo)
        o_bad["gate39_cuff_stratum_coverage_record"] = mod.seal_evidence_record(g_bad)
        r_bad = mod.evaluate_gate36_cuff_v2(
            o_bad, arm_manifest, trusted_evidence_store=mod.build_trusted_store_for_obs(o_bad, store_key_mode="both")
        )
        assert r_bad["verdict"] == "FAIL" and r_bad["promotion_authorized"] is False, (bad_promo, r_bad)

    # Omitted cuff_present -> HOLD (mandatory field)
    o_omit_cp = copy.deepcopy(cf_ok)
    g_omit_cp = copy.deepcopy(o_omit_cp["gate39_cuff_stratum_coverage_record"])
    g_omit_cp.pop("cuff_present", None)
    o_omit_cp["gate39_cuff_stratum_coverage_record"] = mod.seal_evidence_record(g_omit_cp)
    r_omit_cp = mod.evaluate_gate36_cuff_v2(
        o_omit_cp, arm_manifest, trusted_evidence_store=mod.build_trusted_store_for_obs(o_omit_cp, store_key_mode="both")
    )
    assert r_omit_cp["verdict"] == "HOLD" and "gate39_cuff_stratum_coverage_record.cuff_present" in r_omit_cp["missing_fields"]

    # S2-LOW-01: Leading/trailing whitespace rejected on producer_gate_id, source_observation_sha256, enrollment_roster_sha256, cuff_stratum_verdict
    sh_ok, _ = mod.make_authenticated_gate34_fixture_and_store("shield", arm_manifest=arm_manifest, store_key_mode="both")
    for fld in ("producer_gate_id", "source_observation_sha256", "enrollment_roster_sha256"):
        o_ws = copy.deepcopy(sh_ok)
        g_ws = copy.deepcopy(o_ws["live_gate32_debris_recall_record"])
        g_ws[fld] = f" {g_ws[fld]} "
        o_ws["live_gate32_debris_recall_record"] = mod.seal_evidence_record(g_ws)
        r_ws = mod.evaluate_gate36_shield_sel(
            o_ws, arm_manifest, trusted_evidence_store=mod.build_trusted_store_for_obs(o_ws, store_key_mode="both")
        )
        assert r_ws["verdict"] == "FAIL" and r_ws["promotion_authorized"] is False, (fld, r_ws)

    for fld in ("cuff_stratum_verdict", "source_observation_sha256"):
        o_ws = copy.deepcopy(cf_ok)
        g_ws = copy.deepcopy(o_ws["gate39_cuff_stratum_coverage_record"])
        g_ws[fld] = f" {g_ws[fld]} "
        o_ws["gate39_cuff_stratum_coverage_record"] = mod.seal_evidence_record(g_ws)
        r_ws = mod.evaluate_gate36_cuff_v2(
            o_ws, arm_manifest, trusted_evidence_store=mod.build_trusted_store_for_obs(o_ws, store_key_mode="both")
        )
        assert r_ws["verdict"] == "FAIL" and r_ws["promotion_authorized"] is False, (fld, r_ws)

    # S3-LOW-01: Reject leading/trailing whitespace on parent lot_id, bank_id, construct_manifest_sha256 & nested v2 records
    for fld in ("lot_id", "bank_id", "construct_manifest_sha256"):
        o_pws = copy.deepcopy(sh_ok)
        o_pws[fld] = f" {o_pws[fld]} "
        r_pws = mod.evaluate_gate36_shield_sel(
            o_pws, arm_manifest, trusted_evidence_store=mod.build_trusted_store_for_obs(sh_ok, store_key_mode="both")
        )
        assert r_pws["verdict"] == "FAIL" and r_pws["promotion_authorized"] is False, (fld, r_pws)
        assert any("leading/trailing whitespace" in x for x in r_pws["reasons"]), r_pws["reasons"]

        o_rws = copy.deepcopy(sh_ok)
        up_r = copy.deepcopy(o_rws["upstream_lot_evidence_record"])
        up_r[fld] = f" {up_r[fld]} "
        o_rws["upstream_lot_evidence_record"] = mod.seal_evidence_record(up_r)
        r_rws = mod.evaluate_gate36_shield_sel(
            o_rws, arm_manifest, trusted_evidence_store=mod.build_trusted_store_for_obs(o_rws, store_key_mode="both")
        )
        assert r_rws["verdict"] == "FAIL" and r_rws["promotion_authorized"] is False, (fld, r_rws)
        assert any("leading/trailing whitespace" in x for x in r_rws["reasons"]), r_rws["reasons"]

    # S3-LOW-05: Reject bank_qualified=True on non-promoting COMPONENT_QUALIFICATION_ONLY / COMPANION_CUFF_STRATUM_COVERAGE GATE-39 records
    for non_promo_scope in ("COMPONENT_QUALIFICATION_ONLY", "COMPANION_CUFF_STRATUM_COVERAGE"):
        o_bq = copy.deepcopy(cf_ok)
        g_bq = copy.deepcopy(o_bq["gate39_cuff_stratum_coverage_record"])
        g_bq["authority_scope"] = non_promo_scope
        g_bq["bank_qualified"] = True
        g_bq["promotion_authorized"] = False
        o_bq["gate39_cuff_stratum_coverage_record"] = mod.seal_evidence_record(g_bq)
        r_bq = mod.evaluate_gate36_cuff_v2(
            o_bq, arm_manifest, trusted_evidence_store=mod.build_trusted_store_for_obs(o_bq, store_key_mode="both")
        )
        assert r_bq["verdict"] == "FAIL" and r_bq["promotion_authorized"] is False, (non_promo_scope, r_bq)
        assert any("CANNOT_QUALIFY_BANK" in x or "INCOHERENT_AUTHORITY_TUPLE" in x for x in r_bq["reasons"]), r_bq["reasons"]

    # S3-LOW-01 deepening: Whitespace-padded manifest_sha256, canonical_arm_manifest_sha256, target_arm_id, qualification_scope, and editor_class fail closed without uncaught RuntimeError
    sh_store = mod.build_trusted_store_for_obs(sh_ok, store_key_mode="both")
    for k_ws, v_ws in (
        ("manifest_sha256", f" {sh_ok['manifest_sha256']} "),
        ("canonical_arm_manifest_sha256", f" {mod.EXPECTED_ARM_MANIFEST_SHA256} "),
        ("target_arm_id", f" {sh_ok['target_arm_id']} "),
        ("qualification_scope", " VALID_SCOPE "),
    ):
        o_mws = copy.deepcopy(sh_ok)
        o_mws[k_ws] = v_ws
        r_mws = mod.evaluate_gate36_shield_sel(o_mws, arm_manifest, trusted_evidence_store=sh_store)
        assert r_mws["verdict"] == "FAIL" and r_mws["promotion_authorized"] is False, (k_ws, r_mws)
        assert any("leading/trailing whitespace" in x for x in r_mws["reasons"]), r_mws["reasons"]

    ins_ok, ins_store = mod.make_authenticated_gate34_fixture_and_store("ins", arm_manifest=arm_manifest, store_key_mode="both")
    o_ews = copy.deepcopy(ins_ok)
    o_ews["editor_class"] = f" {o_ews['editor_class']} "
    r_ews = mod.evaluate_gate36_ins_l82i(o_ews, arm_manifest, trusted_evidence_store=ins_store)
    assert r_ews["verdict"] == "FAIL" and r_ews["promotion_authorized"] is False, r_ews
    assert any("leading/trailing whitespace" in x for x in r_ews["reasons"]), r_ews["reasons"]


def test_r2_ref_08_h3_ledger_uses_canonical_gate36_sources() -> None:
    mod = _load_verifier()
    rec = json.loads((ROOT / "data/extracted/iip0057_foundry_v2_shield_invvax_insl82i_cuffv2_v0.9.0.json").read_text(encoding="utf-8"))
    expected = list(mod.CANONICAL_GATE36_MODULE_SOURCES.values())
    rows = rec["part_d_invvax_h3_sensitivity_and_master_parity"]["h3_scenario_input_ledger"]["arm_level_inputs_and_gates"]
    for row in rows:
        if row["arm"] == "A":
            assert row["qualifying_gates"] == ["FROZEN_INVARIANT"]
        else:
            assert row["qualifying_gates"] == expected
            assert all(g.startswith("GATE-36-") for g in row["qualifying_gates"])
            assert "legacy_qualifying_gate_aliases" in row and len(row["legacy_qualifying_gate_aliases"]) == 4
