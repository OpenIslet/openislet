#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Pytest CI regression suite for IIP-0083 / DEC-165 (100% offline, staging + post-fold-in path compatible)."""
from __future__ import annotations

import ast
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def _resolve_artifact(filename: str, repo_subdir: str) -> Path:
    sibling = HERE / filename
    if sibling.is_file():
        return sibling
    folded = HERE.parent / repo_subdir / filename
    if folded.is_file():
        return folded
    raise FileNotFoundError(f"Could not find {filename} in {HERE} or {HERE.parent / repo_subdir}")


SCRIPT_PATH = _resolve_artifact("verify_iip0083_cross_species_translation_traps_and_effector_priming.py", "scripts")
SNAPSHOT_PATH = _resolve_artifact("iip0083_uniprot_ortholog_sequences_v0.9.1.json", "data/extracted")
RECEIPT_PATH = _resolve_artifact("iip0083_cross_species_translation_traps_and_effector_priming_v0.9.1.json", "data/extracted")


def _load_mod():
    spec = importlib.util.spec_from_file_location("verify_kw_b_mod", str(SCRIPT_PATH))
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Failed to load {SCRIPT_PATH}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_zero_ast_assert_and_zero_bare_except():
    tree = ast.parse(SCRIPT_PATH.read_text(encoding="utf-8"))
    assert [n for n in ast.walk(tree) if isinstance(n, ast.Assert)] == []
    assert [n for n in ast.walk(tree) if isinstance(n, ast.ExceptHandler) and n.type is None] == []


def test_offline_cli_check_parity_b_and_ob():
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    for flags in (["-B"], ["-O", "-B"]):
        out = subprocess.check_output(
            [sys.executable, *flags, str(SCRIPT_PATH), "--snapshot", str(SNAPSHOT_PATH), "--check", str(RECEIPT_PATH)],
            env=env,
            text=True,
        )
        res = json.loads(out)
        assert res["status"] == "PASS"
        assert res["self_tests_passed"] == 84


def test_exact_62_aligned_2_hlae_landmarks_affine_and_ties():
    mod = _load_mod()
    seqs, meta = mod.load_and_verify_uniprot_snapshot(SNAPSHOT_PATH)
    assert meta["taxids_verified"] is True
    assert meta["total_accessions_verified"] == 58
    assert meta["canine_unreviewed_trembl_count"] == 18
    ca = mod.run_cross_species_audit(seqs)
    assert ca["total_proteins"] == 20
    assert ca["aligned_proteins_count"] == 19
    assert ca["unaligned_human_only_proteins_count"] == 1
    assert ca["alignment_method"]["unique_human_vs_nonhuman_alignments"] == 38
    assert ca["alignment_method"]["aligned_site_species_comparisons"] == 124
    assert ca["alignment_method"]["unassessed_comparator_slots"] == 4
    assert ca["aligned_sites_audited"] == 62
    assert ca["curated_human_hlae_tail_landmarks_count"] == 2
    assert ca["total_entries_audited"] == 64
    assert ca["alignment_derived_traps_detected"] == 13
    assert ca["alignment_traps_published_kinase_sites"] == 7
    assert ca["alignment_traps_exploratory_sequence_motifs"] == 6
    assert ca["conserved_aligned_sites_count"] == 49
    assert ca["conserved_published_canonical_direct_sites_sec3a"] == 17
    assert ca["conserved_published_ambiguous_localization_sites_sec3a_ambiguous"] == 1
    assert ca["conserved_sec3a_ambiguous_ids"] == ["PDX1:S66"]
    assert ca["conserved_cross_isoform_mapped_candidates_sec3a_isoform"] == 3
    assert ca["conserved_sec3a_isoform_ids"] == ["CASP8:S347", "BCL2L11:S104", "PTPN2:S52"]
    assert ca["conserved_cross_species_paralog_or_multi_site_mapped_candidates_sec3a_species_paralog_multi"] == 8
    assert ca["conserved_sec3a_species_paralog_multi_ids"] == [
        "BCL2L11:S77", "MAFA:T53", "MAFA:T57", "MAFA:S61", "MAFA:S65", "MAFA:T134", "MAFB:S70", "PDX1:T11",
    ]
    assert ca["conserved_exploratory_sequence_motifs_sec3b"] == 20
    assert len(ca["conserved_non_direct_mapped_site_provenance"]) == 12
    mapped_by_id = {f"{r['gene']}:{r['site']}": r for r in ca["conserved_non_direct_mapped_site_provenance"]}
    assert mapped_by_id["MAFA:T53"]["pmids"] == ["20208071", "21830322", "24442204"]
    assert mapped_by_id["MAFA:T57"]["pmids"] == ["15963504", "19407223", "20208071", "24442204"]
    assert mapped_by_id["MAFA:S61"]["pmids"] == ["20208071", "21830322"]
    assert mapped_by_id["MAFA:S65"]["pmids"] == ["20208071", "21830322", "23660596"]
    assert mapped_by_id["MAFA:T134"]["pmids"] == ["15963504", "19407223", "23660596"]
    assert mapped_by_id["MAFB:S70"]["pmids"] == ["18042454", "24442204", "25865493"]
    assert mapped_by_id["PDX1:T11"]["pmids"] == ["24633305"]
    assert mapped_by_id["PTPN2:S52"]["pmids"] == ["37000627"]
    assert mapped_by_id["PTPN2:S52"]["provenance_tier"] == "CROSS_ISOFORM_MAPPED_CANDIDATE"
    assert "MAFA:T57" not in ca["conserved_sec3a_ids"] and "MAFA:T134" not in ca["conserved_sec3a_ids"]
    assert ca["st_swaps"] == []

    # BIM O43521-1 vs O43521-2 deterministic 60-aa splice crosswalk verified
    bim = ca["bim_isoform_crosswalk"]
    assert bim["short_isoform"]["accession"] == "O43521-2"
    assert bim["short_isoform"]["aa_len"] == 138
    assert bim["splice_deletion_aa_len"] == 60
    assert bim["sites"]["S104_vs_S44"]["short_isoform_9mer"] == "PQDRSPAPM"
    assert bim["sites"]["T116_vs_T56"]["pmids"] == ["22742832", "12591950"]

    # CASP8 Q14790-1 vs Q14790-4 deterministic +17 aa catalytic-domain suffix crosswalk verified
    casp8_cw = ca["casp8_isoform_crosswalk"]
    assert casp8_cw["mapped_isoform"]["accession"] == "Q14790-4"
    assert casp8_cw["mapped_isoform"]["aa_len"] == 496
    assert casp8_cw["mapped_isoform"]["sequence_sha256"] == "7fcb36afe4921f198328fef145e10e3b05efae0cb055a2fa28c8d57d9921aa6f"
    assert casp8_cw["shared_catalytic_suffix_aa_len"] == 281
    assert casp8_cw["coordinate_offset_isoform4_minus_canonical"] == 17
    assert casp8_cw["sites"]["S347_vs_S364"]["canonical_9mer"] == "LKCPSLAGK"
    assert casp8_cw["sites"]["S347_vs_S364"]["mapped_isoform_9mer"] == "LKCPSLAGK"

    # PTPN2 P17706-1 (TC48) vs P17706-2 (TC45) deterministic 381-residue shared N-terminal sequence crosswalk verified
    ptpn2_cw = ca["ptpn2_isoform_crosswalk"]
    assert ptpn2_cw["canonical_isoform"]["accession"] == "P17706-1"
    assert ptpn2_cw["canonical_isoform"]["aa_len"] == 415
    assert ptpn2_cw["mapped_isoform"]["accession"] == "P17706-2"
    assert ptpn2_cw["mapped_isoform"]["aa_len"] == 387
    assert ptpn2_cw["mapped_isoform"]["sequence_sha256"] == "b8ef29fabf5c79b589545cb673dcddd6d523416cbf720ccf3451fd051a542804"
    assert ptpn2_cw["shared_n_terminal_sequence_aa_len"] == 381
    assert ptpn2_cw["coordinate_offset_tc45_minus_tc48"] == 0
    assert ptpn2_cw["sites"]["S52_vs_S52"]["canonical_9mer"] == "YRDVSPYDH"
    assert ptpn2_cw["sites"]["S52_vs_S52"]["mapped_isoform_9mer"] == "YRDVSPYDH"
    assert ptpn2_cw["sites"]["S52_vs_S52"]["provenance_tier"] == "CROSS_ISOFORM_MAPPED_CANDIDATE"
    assert ptpn2_cw["sites"]["S52_vs_S52"]["pmids"] == ["37000627"]

    # CASP9 S195 restored to PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE with Martin 2005 (15703181) + Serrano & Hardy 2018 (29352269)
    s195 = [r for r in ca["alignment_derived_traps"] if r["gene"] == "CASP9" and r["site"] == "S195"][0]
    assert s195["provenance_tier"] == "PUBLISHED_CANONICAL_ISOFORM_DIRECT_SITE"
    assert s195["pmids"] == ["15703181", "29352269"]

    # HLA-E landmarks labeled UNASSESSED_NO_PINNED_ORTHOLOG + RefSeq NM_005516.6 exon 7 verified
    assert ca["hlae_tail_coordinate_reconciliation"]["refseq_transcript_accession"] == "NM_005516.6"
    for lm in ca["curated_human_hlae_tail_landmarks"]:
        assert lm["provenance_tier"] == "CURATED_HUMAN_HLAE_TAIL_LANDMARK"
        assert lm["mouse_status"] == "UNASSESSED_NO_PINNED_ORTHOLOG"
        assert lm["dog_status"] == "UNASSESSED_NO_PINNED_ORTHOLOG"

    # Executable selected affine traces + exact affine optimal-tie enumeration
    aff = ca["affine_sensitivity_audit"]
    assert aff["all_broad_classifications_invariant"] is True
    assert aff["status_classification_mismatches_on_selected_traces"] == 0
    assert aff["mapped_target_position_mismatches_on_selected_traces"] == 0
    assert len(aff["affine_optimal_tie_ambiguities"]) == 2
    assert all(t["gene"] == "CASP8" and t["site"] == "S387" and t["species"] == "mouse" for t in aff["affine_optimal_tie_ambiguities"])
    tie_keys = {(t["gene"], t["site"], t["species"]) for t in ca["linear_optimal_tie_ambiguities"]}
    assert tie_keys == {("CASP8", "S387", "mouse"), ("CD274", "S283", "mouse")}


def test_plus1_proline_target_adjacency_with_intervening_gap():
    mod = _load_mod()
    # Target has 'A' inserted between S and P -> target sequence is MDLSAPQTR, NOT +1 P!
    _, st_ins, tpos_ins = mod.extract_aligned_site("MDLS-PQTR", "MDLSAPQTR", 4, True)
    assert st_ins == "MOTIF_LOST(+1P->A)"
    assert tpos_ins == 4
    # Target deletes human P -> next actual target residue is Q
    _, st_del, _ = mod.extract_aligned_site("MDLSPQTR", "MDLS-QTR", 4, True)
    assert st_del == "MOTIF_LOST(+1P->Q)"
    # Target sequence is contiguous SP across alignment gap -> CONSERVED
    _, st_keep, _ = mod.extract_aligned_site("MDLSP-TR", "MDLS-PTR", 4, True)
    assert st_keep == "CONSERVED"


def test_shadow_evaluator_topology_reconciled_gate51_nk_and_evidence_binding():
    mod = _load_mod()

    # 1. Open-S (Open Track) passes cleanly WITHOUT GATE-51 macrophage keys and with non-holding malformed supplemental warnings
    open_rec = mod._make_valid_open_record("Open-S")
    open_rec["host_effector_priming"]["optional_open_arm_macrophage_observation"] = "not_a_dict"
    res_open = mod.evaluate_preclinical_and_effector_record(open_rec)
    assert res_open["verdict"] == "PASS_SHADOW_ATTESTATION_COMPLETENESS_ONLY"
    assert res_open["gate51_macrophage_scope"] == "INAPPLICABLE_OPEN_TRACK_EXCLUDED_BY_TOPOLOGY"
    assert res_open["release_authorizing"] is False
    assert res_open["live_odds_delta_pp"] == 0.0
    assert res_open["supplemental_validation_warnings"] == ["INVALID_OPTIONAL_OPEN_ARM_MACROPHAGE_OBSERVATION_SCHEMA"]

    # 2. Legacy Design X (ISLET1_DESIGN_X_V080_REF) HOLDS without HLA-E comparator & carries shadow-extension GATE-51 basis;
    # Wave-6 ISLET1_DESIGN_X_V090 omits engineered HLA-E SCT and carries live GATE-51 basis
    dx80 = mod._make_valid_ref_record("X", "ISLET1_DESIGN_X_V080_REF")
    assert mod.evaluate_preclinical_and_effector_record(dx80)["gate51_scope_basis"] == "PROPOSED_SHADOW_EXTENSION_LEGACY_OR_CANDIDATE_VARIANT"
    del dx80["hlae_tail_comparator"]
    res_dx80 = mod.evaluate_preclinical_and_effector_record(dx80)
    assert res_dx80["verdict"] == "HOLD_SHADOW_TRANSLATION_OR_PRIMING_TRAP"
    assert "MISSING_HLAE_TAIL_COMPARATOR_ON_HLAE_PRODUCT" in res_dx80["reasons"]
    res_dx90 = mod.evaluate_preclinical_and_effector_record(mod._make_valid_ref_record("X", "ISLET1_DESIGN_X_V090"))
    assert res_dx90["verdict"] == "PASS_SHADOW_ATTESTATION_COMPLETENESS_ONLY"
    assert res_dx90["gate51_scope_basis"] == "LIVE_TOPOLOGY_GATE51_REFERENCE_PRODUCT"

    # 2b. Replicate-aware exact Student-t multiplier ([6, 10000]), SE [0.001, 3.0], symmetric supplied upper95, unrounded upper95, and mutually exclusive deferred NK state
    nk_t6 = mod._make_valid_open_record("Open-S")
    nk_t6["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = {
        **mod._make_valid_nk_mirror(7.0, 1.6),
        "obs_stage0_independent_lot_replicates_n": 6,
    }
    res_t6 = mod.evaluate_preclinical_and_effector_record(nk_t6)
    assert res_t6["verdict"] == "HOLD_SHADOW_TRANSLATION_OR_PRIMING_TRAP"
    assert res_t6["nk_uncertainty_regime"] == "ONE_SIDED_STUDENT_T_DF_5"
    assert any("BASELINE_IL12_IL18_SIRPA_LOW_NK_RECOMPUTED_UPPER95_GT_10PCT" in r for r in res_t6["reasons"])

    for n_ok, exp_reg in ((6, "ONE_SIDED_STUDENT_T_DF_5"), (10000, "ONE_SIDED_STUDENT_T_DF_9999")):
        nk_ok = mod._make_valid_open_record("Open-S")
        nk_ok["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = {
            **mod._make_valid_nk_mirror(6.0, 1.5),
            "obs_stage0_independent_lot_replicates_n": n_ok,
        }
        res_ok = mod.evaluate_preclinical_and_effector_record(nk_ok)
        assert res_ok["verdict"] == "PASS_SHADOW_ATTESTATION_COMPLETENESS_ONLY"
        assert res_ok["nk_uncertainty_regime"] == exp_reg

    for n_bad in (5, 10001, 10**100, True):
        nk_bad = mod._make_valid_open_record("Open-S")
        nk_bad["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = {
            **mod._make_valid_nk_mirror(6.0, 1.5),
            "obs_stage0_independent_lot_replicates_n": n_bad,
        }
        res_bad = mod.evaluate_preclinical_and_effector_record(nk_bad)
        assert res_bad["verdict"] == "HOLD_SHADOW_TRANSLATION_OR_PRIMING_TRAP"
        assert any("HOLD_NK_STAGE0_REPLICATES_OUT_OF_RANGE_6_TO_10000" in r for r in res_bad["reasons"])

    nk_se_ok = mod._make_valid_open_record("Open-S")
    nk_se_ok["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = mod._make_valid_nk_mirror(6.0, 0.001)
    assert mod.evaluate_preclinical_and_effector_record(nk_se_ok)["verdict"] == "PASS_SHADOW_ATTESTATION_COMPLETENESS_ONLY"

    for se_bad in (0.0, 0.0009, 3.0001):
        nk_sb = mod._make_valid_open_record("Open-S")
        nk_sb["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = mod._make_valid_nk_mirror(4.0, se_bad)
        res_sb = mod.evaluate_preclinical_and_effector_record(nk_sb)
        assert res_sb["verdict"] == "HOLD_SHADOW_TRANSLATION_OR_PRIMING_TRAP"
        assert any("HOLD_NK_SE_OUT_OF_FROZEN_RANGE_0P001_TO_3P0" in r for r in res_sb["reasons"])

    # Conservatively overstated supplied upper95 (9.5 vs recomputed 9.0, both <= 10.0) MUST HOLD symmetrically
    nk_over = mod._make_valid_open_record("Open-S")
    nk_over["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = {
        **mod._make_valid_nk_mirror(9.0 - mod.WETLAB_CONTRACT_CRIT_95_MULT * 1.0, 1.0),
        "obs_il12_il18_sirpa_low_nk_lysis_upper95": 9.5,
    }
    res_over = mod.evaluate_preclinical_and_effector_record(nk_over)
    assert res_over["verdict"] == "HOLD_SHADOW_TRANSLATION_OR_PRIMING_TRAP"
    assert any("HOLD_NK_SUPPLIED_UPPER95_MISMATCH" in r for r in res_over["reasons"])

    nk_unr = mod._make_valid_open_record("Open-S")
    nk_unr["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = mod._make_valid_nk_mirror(
        10.0 - mod.WETLAB_CONTRACT_CRIT_95_MULT * 1.0 + 0.0004, 1.0
    )
    res_unr = mod.evaluate_preclinical_and_effector_record(nk_unr)
    assert res_unr["verdict"] == "HOLD_SHADOW_TRANSLATION_OR_PRIMING_TRAP"

    nk_contra = mod._make_valid_open_record("Open-S")
    nk_contra["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = {
        "status": mod.NK_SHADOW_DEFERRED_STATUS,
        "obs_il12_il18_sirpa_low_nk_lysis_pct": 15.0,
    }
    res_contra = mod.evaluate_preclinical_and_effector_record(nk_contra)
    assert res_contra["verdict"] == "HOLD_SHADOW_TRANSLATION_OR_PRIMING_TRAP"
    assert any("HOLD:CONTRADICTORY_DEFERRED_NK_CONTAINS_MEASURED_FIELDS" in r for r in res_contra["reasons"])

    # 3. Invalid whitespace arm_id + non-bool string + missing evidence bindings
    res_ws = mod.evaluate_preclinical_and_effector_record({
        "arm_id": " O-miR-Open ",
        "switch_transgene_species": "human_exact_in_human_sc_islet",
        "extrapolates_rodent_or_canine_mhc_e_to_human_hla_e": "true",
        "extrapolates_adult_mouse_mafb_to_human": False,
        "host_effector_priming": {
            "il12_il18_sirpa_low_nk_shadow_mirror": mod._make_valid_nk_mirror(6.0, 1.0),
        },
    })
    assert res_ws["release_authorizing"] is False
    assert res_ws["live_odds_delta_pp"] == 0.0
    assert any("INVALID_OR_UNNORMALIZED_ARM_ID" in r for r in res_ws["reasons"])
    assert "MISSING_PRODUCT_VERSION" in res_ws["reasons"]
    assert "MISSING_EVIDENCE_RECEIPT_ID" in res_ws["reasons"]
    assert any("NON_BOOL:extrapolates_rodent_or_canine_mhc_e_to_human_hla_e" in r for r in res_ws["reasons"])

    # 4. Design A (Reference Track + HLA-E encoding) enforces GATE-51, NK SE/UCB/provenance mirror, and HLA-E comparator evidence ID
    res_a = mod.evaluate_preclinical_and_effector_record({
        "arm_id": "A",
        "product_version": "ISLET1_DESIGN_A_V080_REF",
        "evidence_receipt_id": "RCPT-A-01",
        "switch_transgene_species": "mouse_casp9_surrogate",
        "extrapolates_rodent_or_canine_mhc_e_to_human_hla_e": True,
        "extrapolates_adult_mouse_mafb_to_human": True,
        "host_effector_priming": {
            "gate51_macrophage_phagocytosis_criteria_preserved": False,
            "macrophage_m1_and_il12_il18_paired_with_m0": False,
            "il12_il18_sirpa_low_nk_shadow_mirror": {
                "status": "MEASURED",
                "cd94_blocked_sirpa_low_provenance": False,
                "obs_il12_il18_sirpa_low_nk_lysis_pct": 9.1,
                "obs_il12_il18_sirpa_low_nk_lysis_se": 3.2,
                "nk_assay_evidence_id": "NK-A-01",
            },
        },
        "hlae_tail_comparator": {
            "evaluated": True,
            "hypoxic_72h_1pct_o2_quantibrite_measured": False,
            "nkg2c_adaptive_nk_counter_screen_passed": False,
        },
    })
    assert "GATE51_ORDINARY_AND_C3B_PHAGOCYTOSIS_CRITERIA_NOT_PRESERVED" in res_a["reasons"]
    assert "MISSING_PRIMED_MACROPHAGE_CO_CULTURE_ON_GATE51_REFERENCE_ARM" in res_a["reasons"]
    assert "FALSE_CD94_BLOCKED_SIRPA_LOW_PROVENANCE" in res_a["reasons"]
    assert any("HOLD_NK_SE_OUT_OF_FROZEN_RANGE_0P001_TO_3P0" in r for r in res_a["reasons"])
    assert any("BASELINE_IL12_IL18_SIRPA_LOW_NK_RECOMPUTED_UPPER95_GT_10PCT" in r for r in res_a["reasons"])
    assert "MISSING_HLAE_TAIL_72H_HYPOXIC_QUANTIBRITE" in res_a["reasons"]
    assert "GY009_BLOCK_HLAE_TAIL_WITHOUT_NKG2C_COUNTER_SCREEN" in res_a["reasons"]
    assert "MISSING_GATE51_MACROPHAGE_ASSAY_EVIDENCE_ID" in res_a["reasons"]
    assert "MISSING_HLAE_COMPARATOR_CONSTRUCT_ID" in res_a["reasons"]
    assert "MISSING_HLAE_QUANTIBRITE_EVIDENCE_ID" in res_a["reasons"]
    assert "MISSING_HLAE_COMPARATOR_SAME_LOT_ID" in res_a["reasons"]
    assert len(res_a["reasons"]) == 14

    # 5. Blind-review hardening: GATE-52 cloak-free deferral block, float/null replicate rejection, contradictory 10% macrophage rejection
    onull_def = mod._make_valid_open_record("Open-N")
    onull_def["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"] = {"status": mod.NK_SHADOW_DEFERRED_STATUS}
    res_onull = mod.evaluate_preclinical_and_effector_record(onull_def)
    assert res_onull["verdict"] == "HOLD_SHADOW_TRANSLATION_OR_PRIMING_TRAP"
    assert "HOLD:GATE52_CLOAK_FREE_ARM_CANNOT_DEFER_NK_UNDER_IIP0081" in res_onull["reasons"]

    nk_float = mod._make_valid_open_record("Open-S")
    nk_float["host_effector_priming"]["il12_il18_sirpa_low_nk_shadow_mirror"]["obs_stage0_independent_lot_replicates_n"] = 10000.0 + 5e-10
    assert any("HOLD_NK_STAGE0_REPLICATES_OUT_OF_RANGE_6_TO_10000" in r for r in mod.evaluate_preclinical_and_effector_record(nk_float)["reasons"])

    mac_contra = mod._make_valid_ref_record("A")
    mac_contra["host_effector_priming"]["obs_ordinary_phagocytosis_pct"] = 10.0
    assert any("CONTRADICTORY_GATE51_MACROPHAGE_POINT_GT_5PCT" in r for r in mod.evaluate_preclinical_and_effector_record(mac_contra)["reasons"])
