#!/usr/bin/env python3
"""Permanent CI regression suite for IIP-0080 / DEC-162 / GY-042 (OFFGRID_GUARD_031).

Enforces:
  1. Pure-stdlib / zero-ast.Assert / zero-bare-except AST hygiene on
     `scripts/verify_iip0080_shared_switch_promoter_phi_sensitivity.py`.
  2. Strict Zero-LIMS-Touch and immutable Track 2 v2 wave SHA-256 preservation.
  3. Exact read-only Track 2 v2 `phi_inc in {0.00, 0.25, 0.50, 0.75, 1.00}` replay
     via `evaluate_earned_track2_v2_portfolio` plus maximum mixing and nested H1-H3
     across all 10 canonical non-AE `Model 1b` scenarios (`0.000000 pp` drift at
     `phi_inc=0.25/0.50`, single-rounded locked deltas, monotonicity, exact 2-arm
     affine linearity, smooth multi-arm convexity).
  4. Direct DNA sequence-identity proof of 300-bp `PGK1_300` (38 CpGs, 70.0% GC),
     `itr_sha256` across all 8 donors, byte-identical DNA for flanking `PD4` CTCF
     insulators & `BGH_PA_225_HARD`, and `Switch2_C`/`Switch2_D` diploid occupancy.
  5. `GY-042` (`OFFGRID_GUARD_031`) schema, parent metadata (`DEC-162`, `IIP-0080`),
     uniqueness across all 42 rules, `WARN` severity, and verified PMIDs.
  6. Fail-closed additive `G48-02` paired-clone shadow evaluator CLI & unit probes
     (uniform `Switch2_D`, mixed `C/D` bank rejection, Anakok-style co-silencing CLI,
     `CDK1_300` vs `INSULATED_ACTB_300` token-level `GY-002` guard, silenced control,
     hPSC subthreshold watch, past/duplicate/unsorted longitudinal plan rejection,
     duplicate-key/`NaN` JSON CLI rejection, deferred Tier-2 scoping).
  7. Byte-exact `-B` vs `-O -B` CLI determinism, manifest pinning, and `DEC-162` log.
"""
from __future__ import annotations

import ast
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent.parent
SCRIPT_PATH = ROOT / "scripts" / "verify_iip0080_shared_switch_promoter_phi_sensitivity.py"
RECEIPT_PATH = ROOT / "data" / "extracted" / "iip0080_shared_switch_promoter_phi_sensitivity_v0.9.1.json"
MANIFEST_PATH = ROOT / "manifest.json"
DECISIONS_LOG = ROOT / "docs" / "PROJECT-DECISIONS-LOG.md"


def _load_mod():
    spec = importlib.util.spec_from_file_location("openislet_iip0080_ci", str(SCRIPT_PATH))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["openislet_iip0080_ci"] = mod
    spec.loader.exec_module(mod)
    return mod


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_01_ast_pure_stdlib_zero_assert_and_zero_bare_except() -> None:
    tree = ast.parse(SCRIPT_PATH.read_text(encoding="utf-8"), filename=str(SCRIPT_PATH))
    asserts = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
    assert asserts == [], f"Forbidden ast.Assert nodes found: {len(asserts)}"
    bare_excepts = [
        n for n in ast.walk(tree) if isinstance(n, ast.ExceptHandler) and n.type is None
    ]
    assert bare_excepts == [], f"Forbidden bare except handlers found: {len(bare_excepts)}"

    allowed_stdlib = {
        "__future__",
        "argparse",
        "hashlib",
        "importlib",
        "json",
        "math",
        "pathlib",
        "re",
        "sys",
        "typing",
    }
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert alias.name.split(".")[0] in allowed_stdlib, f"Unexpected import: {alias.name}"
        elif isinstance(node, ast.ImportFrom):
            top = (node.module or "").split(".")[0]
            assert top in allowed_stdlib, f"Unexpected from-import: {node.module}"


def test_02_receipt_parity_phi_curves_and_comparators_and_dna_audit() -> None:
    mod = _load_mod()
    rec = mod.build_verification_receipt(ROOT)
    assert rec["all_checks_passed"] is True
    assert rec["mode"] == "READ_ONLY_SHADOW_MODE"
    assert rec["release_authorizing"] is False
    assert rec["authority_scope"] == "SHADOW_DIAGNOSTIC_ONLY"
    assert rec["live_odds_delta_pp"] == 0.0
    assert rec["proposal_4_numeric_gate48_penalty_pp"] == 0.0
    assert len(rec["portable_payload_sha256"]) == 64

    # Frozen Zero-LIMS-Touch + Track 2 v2 wave pins
    assert rec["frozen_pins_verification"]["all_frozen_pins_verified"] is True

    # Source code audit on verify_track2_v2_open80.py
    ca = rec["ws7_code_audit"]
    assert ca["code_audit_verified"] is True
    assert ca["g48_02_occurrence_count"] == 0
    assert ca["pgk1_line_count"] == 5
    assert ca["all_pgk1_occurrences_are_diag_donor_name"] is True
    assert ca["phi_0p75_occurrence_count"] == 0
    assert len(ca["affine_frechet_mix_line_numbers"]) == 3

    # Exact PGK1_300 & flanking DNA identity audit across ws3_public_section9p1_metadata.json
    sa = rec["ws3_pgk1_sequence_identity_audit"]
    assert sa["pgk1_sequence_audit_verified"] is True
    assert sa["all_8_donor_itr_sha256_verified"] is True
    assert sa["all_8_donor_promoter_fields_agree"] is True
    assert sa["pgk1_300_donor_count"] == 6
    assert sa["pgk1_300_byte_identical_across_all_6_donors"] is True
    assert sa["pgk1_300_length_bp"] == 300
    assert sa["pgk1_300_gc_pct"] == 70.0
    assert sa["pgk1_300_cpg_dinucleotide_count"] == 38
    assert sa["all_8_donors_share_byte_identical_pd4_ctcf_and_bgh_pa_dna"] is True
    assert sa["co_lead_switch2_d_verified_across_all_genotypes"] is True
    assert sa["genotype_pgk1_occupancy"]["D-Open-v2"]["pgk1_300_allele_count"] == 4
    assert sa["genotype_pgk1_occupancy"]["X-Open-v2"]["pgk1_300_allele_count"] == 3
    assert sa["genotype_pgk1_occupancy"]["O-Null-v2"]["pgk1_300_allele_count"] == 2
    assert sa["sole_constitutive_non_pgk1_donor_in_frozen_registry"] == ["OSH1_VTCN1"]
    assert sa["cell_cycle_restricted_gy002_barred_donor"] == ["OSH2_DivGuard_ONullOnly"]

    # Full 10-scenario phi_inc sweep and maximum within-model mixing
    pr = rec["track2_v2_phi_sensitivity_replay"]
    assert pr["scenario_count"] == 10
    assert pr["all_pinned_parity_exact_zero_drift"] is True
    assert pr["all_scenarios_monotone_non_increasing"] is True
    assert pr["all_curve_shapes_verified"] is True
    assert pr["all_maximum_mixing_le_phi_inc_1p00"] is True

    e3_3 = pr["scenarios"]["E3_Earned_3Arm_Locked_ZD"]
    assert e3_3["phi_inc_grid"]["phi_0p00"]["modular_pct"] == 70.1852
    assert e3_3["phi_inc_grid"]["phi_0p25"]["modular_pct"] == 66.8938
    assert e3_3["phi_inc_grid"]["phi_0p50"]["modular_pct"] == 63.7079
    assert e3_3["phi_inc_grid"]["phi_0p75"]["modular_pct"] == 60.6331
    assert e3_3["phi_inc_grid"]["phi_1p00"]["modular_pct"] == 57.6754
    assert e3_3["delta_phi_inc_0p50_to_1p00_modular_pp"] == -6.0325
    assert e3_3["maximum_within_model_mixing"]["modular_pct"] == 56.9835
    assert e3_3["maximum_within_model_mixing"]["gap_below_phi_inc_1p00_modular_pp"] == -0.6919
    assert e3_3["curve_shape_classification"] == "SMOOTH_STRICTLY_CONVEX_IN_PHI_INC"

    e3_2 = pr["scenarios"]["E3_Earned_2Arm_noX_ZD"]
    assert e3_2["phi_inc_grid"]["phi_0p00"]["modular_pct"] == 66.1675
    assert e3_2["phi_inc_grid"]["phi_0p50"]["modular_pct"] == 61.8795
    assert e3_2["phi_inc_grid"]["phi_1p00"]["modular_pct"] == 57.5915
    assert e3_2["maximum_within_model_mixing"]["modular_pct"] == 56.9165
    assert e3_2["curve_shape_classification"] == "EXACT_AFFINE_LINEAR_IN_PHI_INC"

    e3_5 = pr["scenarios"]["E3_Staged_5Arm_FollowOn_ZD"]
    assert e3_5["phi_inc_grid"]["phi_0p00"]["modular_pct"] == 73.0917
    assert e3_5["phi_inc_grid"]["phi_0p50"]["modular_pct"] == 66.8688
    assert e3_5["phi_inc_grid"]["phi_1p00"]["modular_pct"] == 60.9968
    assert e3_5["delta_phi_inc_0p50_to_1p00_modular_pp"] == -5.8720
    assert e3_5["maximum_within_model_mixing"]["modular_pct"] == 57.0651
    assert e3_5["maximum_within_model_mixing"]["gap_below_phi_inc_1p00_modular_pp"] == -3.9317
    assert e3_5["maximum_within_model_mixing"]["delta_vs_phi_inc_0p50_modular_pp"] == -9.8036

    e3_4 = pr["scenarios"]["E3_Staged_4Arm_noX_ZD"]
    assert e3_4["phi_inc_grid"]["phi_0p50"]["modular_pct"] == 66.4919
    assert e3_4["maximum_within_model_mixing"]["modular_pct"] == 57.0802

    assert e3_2["nested_h1_h3_comonotone"]["modular_exact_pct"] == 56.45177093
    assert e3_3["nested_h1_h3_comonotone"]["modular_exact_pct"] == 56.50717600
    assert e3_4["nested_h1_h3_comonotone"]["modular_exact_pct"] == 56.56258108
    assert e3_5["nested_h1_h3_comonotone"]["modular_exact_pct"] == 56.56258108

    # Single-rounded locked delta check (eliminates 0.0001 pp double-rounding drift)
    assert pr["scenarios"]["E4_Earned_3Arm_Locked_ATG"]["delta_phi_inc_0p50_to_1p00_locked_pp"] == -4.4935
    assert pr["scenarios"]["E5_Earned_G28A_3Arm_ZD"]["delta_phi_inc_0p50_to_1p00_locked_pp"] == -5.1567
    assert pr["scenarios"]["E3_Staged_5Arm_FollowOn_ZD"]["delta_phi_inc_0p50_to_1p00_locked_pp"] == -5.5266

    # GY-042 audit & internal self-tests
    gy = rec["gy042_graveyard_audit"]
    assert gy["gy042_audit_verified"] is True
    assert gy["graveyard_total_count"] >= 42
    assert gy["graveyard_grid_count"] == 10
    assert gy["graveyard_off_grid_count"] >= 32
    dec_str = str(gy["parent_latest_update_decision_id"])
    assert dec_str.startswith("DEC-") and int(dec_str.split("-")[1]) >= 162
    assert gy["all_off_grid_ids_unique"] is True
    assert gy["gy042_severity_level"] == "WARN"
    assert rec["g48_02_paired_reporting_self_tests"]["all_passed"] is True
    assert rec["g48_02_paired_reporting_self_tests"]["total"] >= 39
    assert "-0.0" not in RECEIPT_PATH.read_text(encoding="utf-8")


def test_03_b_vs_ob_determinism_and_g48_02_cli_adversarial(tmp_path: Path) -> None:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    r_b = subprocess.run(
        [sys.executable, "-B", str(SCRIPT_PATH), "--check"],
        cwd=str(ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    r_ob = subprocess.run(
        [sys.executable, "-O", "-B", str(SCRIPT_PATH), "--check"],
        cwd=str(ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_b.returncode == 0, r_b.stderr
    assert r_ob.returncode == 0, r_ob.stderr
    assert r_b.stdout == r_ob.stdout

    mod = _load_mod()

    def _run_eval(payload_text: str, fname: str) -> subprocess.CompletedProcess:
        p = tmp_path / fname
        p.write_text(payload_text, encoding="utf-8")
        return subprocess.run(
            [sys.executable, "-O", "-B", str(SCRIPT_PATH), "--evaluate-g48-02-record", str(p)],
            cwd=str(ROOT),
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )

    # 1. Clean uniform Switch2_C passing bank
    rc_ok = _run_eval(json.dumps(mod._mk_ref_passing_record()), "good.json")
    assert rc_ok.returncode == 0, rc_ok.stderr
    out_ok = json.loads(rc_ok.stdout)
    assert out_ok["pass"] is True
    assert out_ok["release_authorizing"] is False
    assert out_ok["gy042_auto_revoked"] is False
    assert out_ok["gy042_revocation_candidate"] is True

    # 2. GY-002 forbidden CDK1_300 contingency rejected
    bad_cdk = mod._mk_ref_passing_record()
    bad_cdk["proposed_contingency_promoter"] = "CDK1_300"
    rc_cdk = _run_eval(json.dumps(bad_cdk), "bad_cdk.json")
    assert rc_cdk.returncode == 2
    assert json.loads(rc_cdk.stdout)["verdict"] == "REJECT_FORBIDDEN_CONTINGENCY_PROMOTER_GY002"

    # 3. Correlated co-silencing triggers EEF1A1_230_HARD_V2 contingency via CLI
    cosil = mod._mk_ref_passing_record()
    cosil["paired_clones"][0]["osh1a_switch1"]["scbeta_day60_retention_pct"] = 35.0
    cosil["paired_clones"][0]["osh2a_switch2"]["scbeta_day60_retention_pct"] = 38.0
    cosil["proposed_contingency_promoter"] = "EEF1A1_230_HARD_V2"
    rc_co = _run_eval(json.dumps(cosil), "cosil.json")
    assert rc_co.returncode == 2
    out_co = json.loads(rc_co.stdout)
    assert out_co["verdict"] == "FAIL_G48_02_CORRELATED_CO_SILENCING_TRIGGER_CONTINGENCY_EEF1A1"
    assert out_co["recommended_contingency_promoter"] == "EEF1A1_230_HARD_V2"
    assert out_co["proposed_contingency_promoter_validated"] is True

    # 4. Mixed mutually exclusive Switch2_C + Switch2_D bank fails closed via CLI
    mixed = mod._mk_ref_passing_record()
    mixed["paired_clones"][2]["osh2a_switch2"]["donor_id"] = "OSH2_Switch2_D_Cterm_DEVDGGSP"
    rc_mix = _run_eval(json.dumps(mixed), "mixed_cd.json")
    assert rc_mix.returncode == 2
    assert any("MIXED_MUTUALLY_EXCLUSIVE_OSH2A_CO_LEADS" in v for v in json.loads(rc_mix.stdout)["violations"])

    # 5. Strict JSON parser rejects duplicate keys and NaN via CLI
    rc_dup = _run_eval('{"bank_id": "A", "bank_id": "B"}', "dup.json")
    assert rc_dup.returncode != 0
    rc_nan = _run_eval('{"bank_id": "A", "g48_02_assay_day": NaN}', "nan.json")
    assert rc_nan.returncode != 0


def test_04_manifest_pins_registry_and_dec162_provenance() -> None:
    assert RECEIPT_PATH.is_file()
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    artifacts = manifest.get("artifacts", {})
    for rel in (
        "data/extracted/iip0080_shared_switch_promoter_phi_sensitivity_v0.9.1.json",
        "scripts/verify_iip0080_shared_switch_promoter_phi_sensitivity.py",
        "tests/test_iip0080_shared_switch_promoter_phi_sensitivity.py",
    ):
        assert rel in artifacts, f"Missing manifest pin for {rel}"
        assert artifacts[rel]["sha256"] == _sha256_file(ROOT / rel)

    reg = json.loads((ROOT / "data" / "protocols" / "blueprint_spec_registry.json").read_text(encoding="utf-8"))
    assert reg["counts"]["graveyard_total"] >= 42
    assert reg["counts"]["graveyard_offgrid"] >= 32
    assert any(item["id"] == "GY-042" and item["severity_level"] == "WARN" for item in reg["graveyard_catalog"])

    topo = json.loads((ROOT / "data" / "protocols" / "stage0_master_gate_topology_v0.9.1.json").read_text(encoding="utf-8"))
    assert "IIP-0080" in topo["community_iip_provenance_registry"]["merged_iips"]
    assert topo["release_wide_registry_invariants"]["graveyard_total_rules_exact"] >= 42

    if DECISIONS_LOG.exists():
        log_txt = DECISIONS_LOG.read_text(encoding="utf-8")
        assert "## DEC-162 —" in log_txt
        assert "IIP-0080" in log_txt
        assert "GY-042" in log_txt


def test_nested_hurdles_and_independent_inclusion_exclusion() -> None:
    mod = _load_mod()
    # Ties and endpoints must switch together, including at zero and one.
    assert mod._nested_hurdle([0.0, 0.25, 0.25, 1.0]) == {14: 0.25, 8: 0.75}

    receipt = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    scenarios = receipt["track2_v2_phi_sensitivity_replay"]["scenarios"]
    ws7, _ = mod._load_ws7_module(ROOT)
    inputs = ROOT / "data" / "extracted"
    earned = json.loads((inputs / "ws7_open80_receipt.json").read_text())["earned_track2_v2_iip0073_0076"]
    ws6 = ws7.ingest_and_verify_ws6_4a_json(inputs / "ws6_4a_openv3_results.json")
    h4 = ws6["recomputed_h4_distributions"]["4R_TwoGate_c4u0p960__model_1b_plus_4a"]
    for code, tier, group in mod.CANONICAL_SCENARIO_SPECS:
        sc = earned[tier][group][code]
        arms = list(sc["arm_marginals"].values())
        result = scenarios[code]["nested_h1_h3_comonotone"]
        n = len(arms)
        assert result["pairwise_minimum_checks_per_hurdle"] == n * (n - 1) // 2
        # In a nested law every subset intersection equals its smallest marginal.
        # Compute the union directly from those intersections, without success masks.
        recomputed = mod._nested_h1_h3_percentages(arms, h4)
        for mode, actual in zip(("modular", "locked"), recomputed):
            terms = []
            for subset in range(1, 1 << n):
                group_arms = [arm for i, arm in enumerate(arms) if subset & (1 << i)]
                p123 = math.prod(min(a[h] for a in group_arms) for h in ("h1", "h2", "h3"))
                access = [a["routes"] if mode == "modular" else [a["home"]] for a in group_arms]
                p4 = math.fsum(
                    weight for mask, weight in enumerate(h4["d_route"])
                    if all(any(mask & (1 << h4["routes"].index(r)) for r in allowed) for allowed in access)
                )
                terms.append((-1) ** (len(group_arms) + 1) * p123 * p4)
            assert abs(actual - 100 * math.fsum(terms)) < 1e-12, (code, mode)
            assert result[f"{mode}_exact_pct"] == round(actual, 8), (code, mode)


def test_staged_omir_gap_uses_unrounded_inputs() -> None:
    rows = _load_mod().replay_omir_gap_reporting(ROOT)
    expected = {
        "fixed_c4u0p950_baseline": (0.0321, 0.0180),
        "model_1a_conservative": (0.0324, 0.0182),
        "model_1b_central": (0.0324, 0.0182),
    }
    assert rows.keys() == expected.keys()
    changed = set()
    for model, gaps in expected.items():
        for key, gap in zip(("phi_0p25", "phi_0p50"), gaps):
            cell = rows[model][key]
            assert cell["abs_diff_pp"] == gap
            if cell["archived_ws7_abs_diff_pp"] != gap:
                changed.add((model, key))
    assert changed == {
        ("fixed_c4u0p950_baseline", "phi_0p50"),
        ("model_1b_central", "phi_0p25"),
        ("model_1b_central", "phi_0p50"),
    }
