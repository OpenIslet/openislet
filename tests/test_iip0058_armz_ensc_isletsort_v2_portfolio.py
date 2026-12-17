#!/usr/bin/env python3
"""Comprehensive Round-5 Final Closure verification test suite for IIP-0049 / DEC-129 / GATE-35 / GY-035:
Foundry v2.0 Two-Stage Islet-SORT v2.0 (GP2 Intermediate-Bank-Only + >=10^7 Per-Animal Exposures with strict bool
tumor_detected & >=26 wk per-animal/archived follow-up; ITGA1 K292-Q295-D296 Coherent Authority Tuple + Archived
Binder/EC50/ENTPD3 Reconciliation + Scale-Relative SO(3) SVD All-10-Conformer 2M32 Audit),
Honest 6th Arm (Arm Z-EnSC Single Versioned ENSC_TERMINAL_REAGENT_REGISTRY_V2 [SU6656 registered, CP1 unmapped] +
Gate 0V Bank vs Clinical Lot-Release Separation + Exact 75-Digit Decimal Clopper-Pearson U95 Gate 5 [100k..10^12] +
GATE-32 prerequisite_archive_sha256s Binding + Mandatory GATE-35-ENSC current_assay_evidence_record +
GENOMIC-QC-GY006 Terminal-Exposure Conflict Guard + v2_round5_unified 14-Field Records + Alias-Consistent
trusted_evidence_store + Contradictory Authority-Flag Rejection + Mandatory Verified Manifest Context +
Top-Level Non-Dict Guard + GINS Archived Durability/Survival/VCN Binding),
Gate 28-A Lock, Unrounded <1e-12 External Master Wave-6 2^20 / 2^24 Crosswalk + Sharp H2/H3 & 24-State LPs
with Exact 24-State & Finite Non-Bool Payoff Validation, Flat data/protocols/ Release Discovery,
Scientific-Notation-Safe Deep Integrated Companion Threshold Audit, OS Read-Only Copy Safety,
and Full Source-Bound Per-Span PubMed Verification Across All 20 Quotes.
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
import random
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any
from urllib.parse import urlparse

import pytest

ROOT = Path(__file__).resolve().parents[1]
VERIFIER_PATH = ROOT / "scripts" / "verify_iip0058_armz_ensc_isletsort_v2_and_2p24_portfolio.py"
RECEIPT_PATH = ROOT / "data" / "extracted" / "iip0058_armz_ensc_isletsort_v2_and_2p24_portfolio_v0.9.0.json"
SIDE_CONTRACT_PATH = ROOT / "data" / "protocols" / "iip0058_armz_ensc_sortv2_portfolio_side_contract_v0.9.0.json"
PROTOCOL_DOC_PATH = ROOT / "docs" / "GATE-37-ARMZ-ENSC-ISLETSORT-V2-AND-2P24-PORTFOLIO-PROTOCOL.md"
GY036_PATH = ROOT / "data" / "protocols" / "iip0058_gy036_entry.json"
DRAFT_PATH = ROOT / "data" / "dossiers" / "wave6_drafts" / "iip0058_draft.md"
PUBMED_FIXTURE_PATH = ROOT / "tests" / "fixtures" / "iip0058_verified_pubmed_abstracts.json"
SHARED_CONTRACT_PATH = ROOT / "data" / "protocols" / "wave6_master_contract.json"
SHARED_MANIFEST_PATH = ROOT / "data" / "protocols" / "wave6_canonical_arm_manifest.json"
SHARED_PUBMED_CACHE_PATH = ROOT / "data" / "wave6_sources" / "efetch_60.json"


def _copy_writable_file(src: Path, dst: Path) -> Path:
    """Copy a file without inheriting read-only source mode bits (OS chmod -R a-w safe)."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src, dst)
    os.chmod(dst, 0o644)
    return dst


def _load_verifier() -> Any:
    spec = importlib.util.spec_from_file_location("openislet_v49_r5_mod", VERIFIER_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _clean_env() -> dict[str, str]:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


def _rehash_contract(mc: dict[str, Any]) -> dict[str, Any]:
    c = copy.deepcopy(mc)
    c.pop("contract_sha256", None)
    c["contract_sha256"] = hashlib.sha256(
        json.dumps(c, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    return c


def _make_wetlab_gp2_and_store(
    v49: Any,
    *,
    archived_followup_weeks: float | None = None,
    archived_exposures: list[dict[str, Any]] | None = None,
    extra_rec_fields: dict[str, Any] | None = None,
    drop_rec_fields: tuple[str, ...] = (),
) -> tuple[dict[str, Any], dict[str, Any]]:
    base = v49._sample_valid_gp2_fixture()
    base["evidence_tier"] = "AUTHENTICATED_ARCHIVED_WETLAB"
    lot_id = base["lot_id"]
    exposures = copy.deepcopy(archived_exposures) if archived_exposures is not None else copy.deepcopy(base["per_animal_exposures"])
    rec_body: dict[str, Any] = {
        "record_id": "REC-GP2-WL-001",
        "gate_source": "GATE-37-GP2",
        "product_id": base["product_id"],
        "lot_id": lot_id,
        "bank_id": base["bank_id"],
        "bank_origin": base["starting_cell_origin"],
        "canonical_arm_manifest_sha256": v49.EXPECTED_CANONICAL_MANIFEST_SHA256,
        "construct_manifest_sha256": base["construct_manifest_sha256"],
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
        "decision": "PASS_GP2_INTERMEDIATE_BANK_QUALIFIED",
        "authority_scope": "BANK_QUALIFICATION_ONLY",
        "bank_qualified": True,
        "promotion_authorized": False,
        "input_gp2_pos_pct": base["input_gp2_pos_pct"],
        "input_total_loaded_cells": base["input_total_loaded_cells"],
        "input_gp2_pos_cells": base["input_gp2_pos_cells"],
        "recovered_gp2_pos_cells": base["recovered_gp2_pos_cells"],
        "macs_recovery_denominator_type": base["macs_recovery_denominator_type"],
        "macs_recovery_eta_pct": base["macs_recovery_eta_pct"],
        "mature_acinar_cpa1_prss1_ptf1a_pct": base["mature_acinar_cpa1_prss1_ptf1a_pct"],
        "gpi_post_dissociation_mfi_retention_pct": base["gpi_post_dissociation_mfi_retention_pct"],
        "gpi_post_dissociation_mfi": base["gpi_post_dissociation_mfi"],
        "gpi_baseline_mfi": base["gpi_baseline_mfi"],
        "post_sort_pdx1_nkx61_pct": base["post_sort_pdx1_nkx61_pct"],
        "post_sort_pdx1_nkx61_pos_cells": base["post_sort_pdx1_nkx61_pos_cells"],
        "post_sort_total_evaluated_cells": base["post_sort_total_evaluated_cells"],
        "kd_gp2_nM": base["kd_gp2_nM"],
        "selectivity_vs_umod_fold": base["selectivity_vs_umod_fold"],
        "challenge_dose_cells": base["challenge_dose_cells"],
        "teratoma_n": base["teratoma_n"],
        "teratoma_events": base["teratoma_events"],
        "teratoma_followup_weeks": base["teratoma_followup_weeks"] if archived_followup_weeks is None else archived_followup_weeks,
        "tumor_host_strain": base["tumor_host_strain"],
        "per_animal_exposures": exposures,
    }
    if extra_rec_fields:
        rec_body.update(extra_rec_fields)
    for dk in drop_rec_fields:
        rec_body.pop(dk, None)
    rec = v49.make_signed_evidence_record(rec_body)
    base["lot_evidence_record"] = rec
    store = {rec["record_id"]: copy.deepcopy(rec)}
    return base, store


def _make_wetlab_itga1_and_store(
    v49: Any,
    *,
    binder_id: str | None = None,
    target_ec50_nm: float | None = None,
    offtarget_ec50_nm: float | None = None,
    epitope_residues: list[str] | None = None,
    decision: str = "PASS_COMPONENT_SORT_QUALIFICATION",
    authority_scope: str = "COMPONENT_SORT_QUALIFICATION_ONLY",
    bank_qualified: bool = True,
    promotion_authorized: bool = False,
    archived_entpd3_pct: float | None = 58.0,
    include_archived_entpd3: bool = True,
    extra_rec_fields: dict[str, Any] | None = None,
    drop_rec_fields: tuple[str, ...] = (),
) -> tuple[dict[str, Any], dict[str, Any]]:
    base = v49._sample_valid_itga1_fixture()
    base["evidence_tier"] = "AUTHENTICATED_ARCHIVED_WETLAB"
    if binder_id is not None:
        base["binder_id"] = binder_id
    if target_ec50_nm is not None:
        base["live_cell_ec50_itga1_target_nm"] = target_ec50_nm
    if offtarget_ec50_nm is not None:
        base["live_cell_ec50_itga2_offtarget_nm"] = offtarget_ec50_nm
    if epitope_residues is not None:
        base["targeted_residues"] = list(epitope_residues)
    rec_body: dict[str, Any] = {
        "record_id": "REC-ITGA1-WL-001",
        "gate_source": "GATE-37-ITGA1",
        "product_id": base["product_id"],
        "lot_id": base["lot_id"],
        "bank_id": base["bank_id"],
        "bank_origin": base["starting_cell_origin"],
        "canonical_arm_manifest_sha256": v49.EXPECTED_CANONICAL_MANIFEST_SHA256,
        "construct_manifest_sha256": base["construct_manifest_sha256"],
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
        "decision": decision,
        "authority_scope": authority_scope,
        "bank_qualified": bank_qualified,
        "promotion_authorized": promotion_authorized,
        "binder_id": base["binder_id"],
        "assay_lot_id": base["assay_lot_id"],
        "epitope_contact_residues": list(base["targeted_residues"]),
        "binder_valency": base["binder_valency"],
        "capture_temp_C": base["capture_temp_C"],
        "kd_itga1_nM": base["kd_itga1_nM"],
        "spr_selectivity_vs_itga2_fold": base["spr_selectivity_vs_itga2_fold"],
        "spr_selectivity_vs_itga10_fold": base["spr_selectivity_vs_itga10_fold"],
        "spr_selectivity_vs_itga11_fold": base["spr_selectivity_vs_itga11_fold"],
        "live_cell_ec50_itga1_target_nm": base["live_cell_ec50_itga1_target_nm"],
        "live_cell_ec50_itga2_offtarget_nm": base["live_cell_ec50_itga2_offtarget_nm"],
        "collagen_midas_inhibition_pct": base["collagen_midas_inhibition_pct"],
        "isx9_nkx61_retention_pct": base["isx9_nkx61_retention_pct"],
        "pcamkii_retention_pct": base["pcamkii_retention_pct"],
        "pfak_y397_fold_vs_vehicle": base["pfak_y397_fold_vs_vehicle"],
        "psrc_fold_vs_vehicle": base["psrc_fold_vs_vehicle"],
        "integrin_internalization_pct": base["integrin_internalization_pct"],
        "residual_ligand_ng_per_1e6": base["residual_ligand_ng_per_1e6"],
        "post_sort_tph1_sc_ec_pct": base["post_sort_tph1_sc_ec_pct"],
        "alpha_cell_respike_pct": base["alpha_cell_respike_pct"],
        "oq018_low_glucose_1mM_glucagon_fold": base["oq018_low_glucose_1mM_glucagon_fold"],
        "oq018_glucagon_auc_l95": base["oq018_glucagon_auc_l95"],
        "common_denom_eta_sort_pct": base["common_denom_eta_sort_pct"],
    }
    if include_archived_entpd3:
        rec_body["entpd3_mature_beta_pct"] = archived_entpd3_pct
    if extra_rec_fields:
        rec_body.update(extra_rec_fields)
    for dk in drop_rec_fields:
        rec_body.pop(dk, None)
    rec = v49.make_signed_evidence_record(rec_body)
    base["itga1_live_cell_selectivity_record"] = rec
    base["lot_evidence_record"] = rec
    store = {rec["record_id"]: copy.deepcopy(rec)}
    return base, store


def _make_wetlab_ensc_and_store(
    v49: Any,
    *,
    gate0v_decision: str = "PASS_COMPOSITE_CLINICAL_RELEASE",
    gate0v_scope: str = "CLINICAL_LOT_RELEASE",
    gate0v_bank_qualified: bool = True,
    gate0v_promotion_authorized: bool = True,
    whole_graft_stressed_tested: bool = True,
    gate34_decision: str | None = None,
    gate34_scope: str = "CLINICAL_LOT_RELEASE",
    gate34_bank_qualified: bool = True,
    gate34_promotion_authorized: bool = True,
    gate34_source: str = "GATE-34",
    gate5_scope: str = "CLINICAL_LOT_RELEASE",
    gate5_bank_qualified: bool = True,
    gate5_promotion_authorized: bool = True,
    g5_k: int | None = 0,
    g5_n: int | None = 1_000_000_000,
    g5_f: Any = 0.50,
    g5_eta: Any = 0.80,
    g5_n_eff: Any = "AUTO",
    g5_u95: Any = "AUTO",
    include_prereq_shas: bool = True,
    prereq_override: dict[str, Any] | None = None,
    term_reagents: list[str] | None = None,
    extra_g34_fields: dict[str, Any] | None = None,
    extra_g0v_fields: dict[str, Any] | None = None,
    extra_g5_fields: dict[str, Any] | None = None,
    extra_gqc_fields: dict[str, Any] | None = None,
    extra_cur_fields: dict[str, Any] | None = None,
    drop_cur_fields: tuple[str, ...] = (),
    archived_teratoma_outcomes: list[dict[str, Any]] | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    base = v49._sample_valid_ensc_fixture()
    base["evidence_tier"] = "AUTHENTICATED_ARCHIVED_WETLAB"
    lot_id = base["lot_id"]
    mcb_id = base["mcb_id"]
    lot_construct_sha = base["construct_manifest_sha256"]
    if term_reagents is not None:
        base["terminal_maturation_small_molecules"] = list(term_reagents)
    active_reagents = list(base["terminal_maturation_small_molecules"])

    g0v_body: dict[str, Any] = {
        "record_id": "REC-G0V-ENSC-WL-001",
        "gate_source": "GATE-0V",
        "product_id": "ISLET1_ARM_Z_ENSC_V090",
        "lot_id": lot_id,
        "bank_id": mcb_id,
        "bank_origin": "allogeneic_EnSC",
        "canonical_arm_manifest_sha256": v49.EXPECTED_CANONICAL_MANIFEST_SHA256,
        "construct_manifest_sha256": lot_construct_sha,
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
        "decision": gate0v_decision,
        "authority_scope": gate0v_scope,
        "bank_qualified": gate0v_bank_qualified,
        "promotion_authorized": gate0v_promotion_authorized,
        "lineages_verified": ["alpha", "beta", "delta", "pericyte", "plvap_iec"],
        "whole_graft_stressed_tested": whole_graft_stressed_tested,
        "estimand1_u_esc": 5.0e-5,
        "estimand2_u_cond": 4.0e-4,
        "caspase_fold_activity": 6.2,
    }
    if extra_g0v_fields:
        g0v_body.update(extra_g0v_fields)
    g0v = v49.make_signed_evidence_record(g0v_body)

    if g5_n_eff == "AUTO":
        if (
            isinstance(g5_n, int)
            and not isinstance(g5_n, bool)
            and g5_n >= 1
            and g5_f is not None
            and g5_eta is not None
        ):
            try:
                n_eff_val: Any = int(Decimal(g5_n) * Decimal(str(g5_f)) * Decimal(str(g5_eta)))
            except Exception:
                n_eff_val = None
        else:
            n_eff_val = None
    else:
        n_eff_val = g5_n_eff

    if g5_u95 == "AUTO":
        if (
            isinstance(g5_k, int)
            and not isinstance(g5_k, bool)
            and isinstance(n_eff_val, int)
            and not isinstance(n_eff_val, bool)
            and 1 <= n_eff_val <= v49.MAX_CLONOGENIC_CELLS
            and 0 <= g5_k <= n_eff_val
        ):
            u95_val: Any = v49.clopper_pearson_u95(g5_k, n_eff_val)
        else:
            u95_val = 7.5e-9
    else:
        u95_val = g5_u95

    g5_body: dict[str, Any] = {
        "record_id": "REC-G5-ENSC-WL-001",
        "gate_source": "GATE-5",
        "product_id": "ISLET1_ARM_Z_ENSC_V090",
        "lot_id": lot_id,
        "bank_id": mcb_id,
        "bank_origin": "allogeneic_EnSC",
        "canonical_arm_manifest_sha256": v49.EXPECTED_CANONICAL_MANIFEST_SHA256,
        "construct_manifest_sha256": lot_construct_sha,
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
        "decision": "PASS_GATE5_OQ012_CLONOGENIC_ERADICATION",
        "authority_scope": gate5_scope,
        "bank_qualified": gate5_bank_qualified,
        "promotion_authorized": gate5_promotion_authorized,
        "oq012_clonogenic_regrowth_pass": True,
        "oq012_long_horizon_passed": True,
        "followup_days": 185.0,
        "viable_residual_burden_verified": True,
    }
    if g5_k is not None:
        g5_body["survivor_count_k"] = g5_k
    if g5_n is not None:
        g5_body["tested_cells_n"] = g5_n
    if g5_f is not None:
        g5_body["clonogenic_fraction_f"] = g5_f
    if g5_eta is not None:
        g5_body["spike_in_detection_efficiency_eta"] = g5_eta
    if n_eff_val is not None:
        g5_body["effective_clonogenic_trials_n_eff"] = n_eff_val
    if u95_val is not None:
        g5_body["u95_exact"] = u95_val
    if extra_g5_fields:
        g5_body.update(extra_g5_fields)
    g5 = v49.make_signed_evidence_record(g5_body)

    resolved_g34_dec = (
        gate34_decision
        if gate34_decision is not None
        else ("PASS_GATE34_BANK_QUALIFICATION" if gate34_scope == "BANK_QUALIFICATION_ONLY" else "PASS_GATE34_CLINICAL_LOT_RELEASE")
    )
    dfs_body: dict[str, Any] = {
        "record_id": "REC-G34-ENSC-WL-001",
        "gate_source": gate34_source,
        "product_id": "ISLET1_ARM_Z_ENSC_V090",
        "lot_id": lot_id,
        "bank_id": mcb_id,
        "bank_origin": "allogeneic_EnSC",
        "canonical_arm_manifest_sha256": v49.EXPECTED_CANONICAL_MANIFEST_SHA256,
        "construct_manifest_sha256": lot_construct_sha,
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
        "decision": resolved_g34_dec,
        "authority_scope": gate34_scope,
        "bank_qualified": gate34_bank_qualified,
        "promotion_authorized": gate34_promotion_authorized,
        "primary_switch": "TBP::iCasp9",
        "secondary_switch": "B2M-/-_CDK1::HSV-TK",
        "dual_switch_qualified": True,
    }
    if include_prereq_shas:
        dfs_body["prerequisite_archive_sha256s"] = (
            dict(prereq_override)
            if prereq_override is not None
            else {"GATE-0V": g0v["archive_sha256"], "GATE-5": g5["archive_sha256"]}
        )
    if extra_g34_fields:
        dfs_body.update(extra_g34_fields)
    dfs = v49.make_signed_evidence_record(dfs_body)

    gqc_body: dict[str, Any] = {
        "record_id": "REC-GQC-ENSC-WL-001",
        "gate_source": "GENOMIC-QC-GY006",
        "product_id": "ISLET1_ARM_Z_ENSC_V090",
        "lot_id": lot_id,
        "bank_id": mcb_id,
        "bank_origin": "allogeneic_EnSC",
        "canonical_arm_manifest_sha256": v49.EXPECTED_CANONICAL_MANIFEST_SHA256,
        "construct_manifest_sha256": lot_construct_sha,
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
        "decision": "PASS",
        "authority_scope": "CLINICAL_LOT_RELEASE",
        "bank_qualified": True,
        "promotion_authorized": True,
        "karyotype_passage": 26,
        "normal_metaphases": 20,
        "total_metaphases": 20,
        "cast_seq_translocations": 0,
        "wgs_min_depth_x": 38.0,
        "wgs_pathogenic_oncogene_snvs": 0,
        "sa_beta_gal_pct": 2.1,
        "doubling_time_fold_vs_parental": 1.05,
    }
    if extra_gqc_fields:
        gqc_body.update(extra_gqc_fields)
    gqc = v49.make_signed_evidence_record(gqc_body)

    fmr = base["functional_maturation_record"]
    cur_body: dict[str, Any] = {
        "record_id": "REC-CUR-ENSC-WL-001",
        "gate_source": "GATE-37-ENSC",
        "product_id": "ISLET1_ARM_Z_ENSC_V090",
        "lot_id": lot_id,
        "bank_id": mcb_id,
        "bank_origin": "allogeneic_EnSC",
        "canonical_arm_manifest_sha256": v49.EXPECTED_CANONICAL_MANIFEST_SHA256,
        "construct_manifest_sha256": lot_construct_sha,
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
        "decision": "PASS_ENSC_SINGLEPASS_CLINICAL_RELEASE",
        "authority_scope": "CLINICAL_LOT_RELEASE",
        "bank_qualified": True,
        "promotion_authorized": True,
        "seedline_source": base["seedline_source"],
        "baseline_bcor_or_cosmic_tier1_mutations": base["baseline_bcor_or_cosmic_tier1_mutations"],
        "editing_passes": base["editing_passes"],
        "mcb_plus_wcb_passage": base["mcb_plus_wcb_passage"],
        "mcb_plus_wcb_pds": base["mcb_plus_wcb_pds"],
        "teratoma_events": base["teratoma_events"],
        "teratoma_n": base["teratoma_n"],
        "teratoma_followup_weeks": base["teratoma_followup_weeks"],
        "tumor_host_strain": base["tumor_host_strain"],
        "tumor_challenge_dose_cells": base["tumor_challenge_dose_cells"],
        "per_animal_teratoma_outcomes": (
            copy.deepcopy(archived_teratoma_outcomes)
            if archived_teratoma_outcomes is not None
            else copy.deepcopy(base["per_animal_teratoma_outcomes"])
        ),
        "perifusion_mode": fmr["perifusion_mode"],
        "stage7_ins_nkx61_beta_pct": fmr["stage7_ins_nkx61_beta_pct"],
        "stage7_monohormonal_gcg_cpep_neg_alpha_pct": fmr["stage7_monohormonal_gcg_cpep_neg_alpha_pct"],
        "stage7_sst_delta_pct": fmr["stage7_sst_delta_pct"],
        "stage7_tph1_sc_ec_pct": fmr["stage7_tph1_sc_ec_pct"],
        "entpd3_mature_beta_pct": fmr["entpd3_mature_beta_pct"],
        "pulse1_si": fmr["pulse1_si"],
        "pulse2_si": fmr["pulse2_si"],
        "dynamic_gsis_si": fmr["dynamic_gsis_si"],
        "stepdown_shutoff_t90_min": fmr["stepdown_shutoff_t90_min"],
        "oq018_low_glucose_1mM_glucagon_fold": fmr["oq018_low_glucose_1mM_glucagon_fold"],
        "oq018_glucagon_auc_l95": fmr["oq018_glucagon_auc_l95"],
        "terminal_alk5i_class_exposed": False,
        "terminal_reagents": active_reagents,
    }
    if extra_cur_fields:
        cur_body.update(extra_cur_fields)
    for dk in drop_cur_fields:
        cur_body.pop(dk, None)
    cur = v49.make_signed_evidence_record(cur_body)

    base["dual_failsafe_record"] = dfs
    base["gate0v_5lineage_record"] = g0v
    base["gate5_oq012_record"] = g5
    base["genomic_qc_record"] = gqc
    base["current_assay_evidence_record"] = cur
    store = {
        dfs["record_id"]: copy.deepcopy(dfs),
        g0v["record_id"]: copy.deepcopy(g0v),
        g5["record_id"]: copy.deepcopy(g5),
        gqc["record_id"]: copy.deepcopy(gqc),
        cur["record_id"]: copy.deepcopy(cur),
    }
    return base, store


def _make_wetlab_gins_and_store(
    v49: Any,
    *,
    extra_rec_fields: dict[str, Any] | None = None,
    drop_rec_fields: tuple[str, ...] = (),
) -> tuple[dict[str, Any], dict[str, Any]]:
    base = v49._sample_valid_gins_fixture()
    base["evidence_tier"] = "AUTHENTICATED_ARCHIVED_WETLAB"
    rec_body: dict[str, Any] = {
        "record_id": "REC-GINS-WL-001",
        "gate_source": "GATE-37-GINS",
        "product_id": base["product_id"],
        "lot_id": base["lot_id"],
        "bank_id": base["bank_id"],
        "bank_origin": "somatic_gastric_reprogrammed",
        "canonical_arm_manifest_sha256": v49.EXPECTED_CANONICAL_MANIFEST_SHA256,
        "construct_manifest_sha256": base["construct_manifest_sha256"],
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
        "decision": "PASS_ELIGIBLE_FOR_WAVE7_PROMOTION",
        "authority_scope": "WAVE7_RESERVE_ONLY",
        "bank_qualified": False,
        "promotion_authorized": False,
        "study_id": base["study_record_ref"],
        "non_integrating_platform_verified": True,
        "vector_copy_number_per_cell": 0.0,
        "process_class": "NON_INTEGRATING_NPM",
        "vcn_assay_id": base["vcn_assay_id"],
        "integrating_lentivirus_used": base["integrating_lentivirus_used"],
        "tamoxifen_inducible_fusion_used": base["tamoxifen_inducible_fusion_used"],
        "liraglutide_free_perifusion": base["liraglutide_free_perifusion"],
        "alpha_coagg_monohormonal_gcg_pct": base["alpha_coagg_monohormonal_gcg_pct"],
        "reaggregation_cluster_diameter_um": base["reaggregation_cluster_diameter_um"],
        "oq018_low_glucose_1mM_glucagon_fold": base["oq018_low_glucose_1mM_glucagon_fold"],
        "oq018_glucagon_auc_l95": base["oq018_glucagon_auc_l95"],
        "stepdown_shutoff_t90_min": base["stepdown_shutoff_t90_min"],
        "gastric_mucin_reversion_pct": base["gastric_mucin_reversion_pct"],
        "mouse_durability_days": base["mouse_durability_days"],
        "nhp_durability_days": base["nhp_survival_days"],
        "nhp_n_tested": base["nhp_n_tested"],
        "nhp_durability_pass_count": base["nhp_n_durable"],
        "polyclonal_donor_count": base["polyclonal_t1d_pbmc_donors_n"],
        "polyclonal_t1d_pbmc_hla_dq_verified": base["polyclonal_t1d_pbmc_hla_dq_verified"],
        "polyclonal_donor_survival_pct": base["polyclonal_t1d_pbmc_survival_pct"],
    }
    if extra_rec_fields:
        rec_body.update(extra_rec_fields)
    for dk in drop_rec_fields:
        rec_body.pop(dk, None)
    rec = v49.make_signed_evidence_record(rec_body)
    base["study_evidence_record"] = rec
    store = {rec["record_id"]: copy.deepcopy(rec)}
    return base, store


def test_01_verifier_ast_zero_assert_pure_stdlib_zero_lims_touch() -> None:
    assert VERIFIER_PATH.is_file()
    src = VERIFIER_PATH.read_text(encoding="utf-8")
    tree = ast.parse(src)
    assert sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert)) == 0
    forbidden_mods = {"wetlab_contract", "numpy", "scipy", "requests", "urllib", "http", "random", "secrets"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert alias.name.split(".")[0] not in forbidden_mods
        elif isinstance(node, ast.ImportFrom):
            mod_root = (node.module or "").split(".")[0]
            assert mod_root not in forbidden_mods


def test_02_cli_standalone_and_integrated_modes_under_B_and_OB(tmp_path: Path) -> None:
    assert RECEIPT_PATH.is_file()
    receipt = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    expected_sha = receipt["portable_payload_sha256"]
    assert re.fullmatch(r"[0-9a-f]{64}", expected_sha) is not None
    assert receipt["verification_mode"] == "STANDALONE_PURE_STDLIB"

    for py_flags in (["-B"], ["-O", "-B"]):
        for cli_flags in (
            ["--standalone", "--check"],
            ["--standalone", "--check-portable"],
            ["--standalone", "--check", "--check-portable"],
            ["--standalone", "--check-portable", "--contract", str(SHARED_CONTRACT_PATH)],
        ):
            res = subprocess.run(
                [sys.executable, *py_flags, str(VERIFIER_PATH), *cli_flags, "--out", str(RECEIPT_PATH)],
                capture_output=True,
                text=True,
                env=_clean_env(),
            )
            assert res.returncode == 0, f"CLI failed ({py_flags} {cli_flags}): {res.stderr}\n{res.stdout}"
            assert expected_sha in res.stdout
            assert "checked_file=HISTORICAL" in res.stdout
            assert "disclosure_v2_portable=2e5c9039b4838e3f50bd112ce5d5c4f918a33f8c5677ce980eba46a8c8fc0227" in res.stdout

    # Verify zero-write --integrated --check / --check-portable / in-memory --integrated under -B and -O -B!
    for py_flags in (["-B"], ["-O", "-B"]):
        for int_ro_flags in (
            ["--integrated", "--check"],
            ["--integrated", "--check-portable"],
            ["--integrated", "--check", "--check-portable"],
            ["--integrated"],
        ):
            res_iro = subprocess.run(
                [sys.executable, *py_flags, str(VERIFIER_PATH), *int_ro_flags],
                capture_output=True,
                text=True,
                env=_clean_env(),
            )
            assert res_iro.returncode == 0, f"Zero-write integrated failed ({py_flags} {int_ro_flags}): {res_iro.stderr}\n{res_iro.stdout}"
            assert "INTEGRATED_PURE_STDLIB" in res_iro.stdout

    # Verify BOTH explicit --integrated AND omitting --standalone genuinely run INTEGRATED_PURE_STDLIB mode!
    for extra_flag in ([], ["--integrated"]):
        int_out = tmp_path / f"integrated_receipt_{len(extra_flag)}.json"
        res_int = subprocess.run(
            [sys.executable, "-B", str(VERIFIER_PATH), *extra_flag, "--out", str(int_out)],
            capture_output=True,
            text=True,
            env=_clean_env(),
        )
        assert res_int.returncode == 0, res_int.stderr
        int_rec = json.loads(int_out.read_text(encoding="utf-8"))
        assert int_rec["verification_mode"] == "INTEGRATED_PURE_STDLIB"
        ic = int_rec["integrated_local_artifact_cross_check"]
        assert ic["side_contract_checked"] is True
        assert ic["protocol_doc_checked"] is True
        assert ic["gy036_checked"] is True
        assert ic["gy036_severity_level"] == "BLOCK"
        assert ic["side_contract_h1_allo_locked_pct"] == 88.0
        assert ic["deep_companion_thresholds_verified"] is True
        assert ic["anchored_threshold_block_verified"] is True
        assert ic["structured_anchored_thresholds_verified"] is True
        assert ic["partial_prose_heuristic_conflict_free"] is True
        assert ic["companion_byte_pins_verified"] is True
        assert int_rec["pinned_companion_artifact_sha256s"] == {
            "side_contract_sha256": ic["side_contract_sha256"],
            "protocol_doc_sha256": ic["protocol_doc_sha256"],
            "gy036_sha256": ic["gy036_sha256"],
        }
        assert int_rec["portable_payload_sha256"] != expected_sha


def test_03_fail_closed_check_rejects_crlf_and_tampered_receipt(tmp_path: Path) -> None:
    # Require each original adverse case on both versions. A copy of the old
    # record must be identified explicitly. It cannot pass as a current record.
    _check_receipt_mutations(tmp_path, RECEIPT_PATH.read_bytes(), ["--historical-copy"])
    current = tmp_path / "current_standalone.json"
    generated = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", "--out", str(current)],
        capture_output=True, text=True, env=_clean_env(),
    )
    assert generated.returncode == 0, generated.stderr
    for flags in (["-B"], ["-O", "-B"]):
        exact = subprocess.run(
            [sys.executable, *flags, str(VERIFIER_PATH), "--standalone", "--check", "--check-portable", "--out", str(current)],
            capture_output=True, text=True, env=_clean_env(),
        )
        assert exact.returncode == 0 and "checked_file=CURRENT" in exact.stdout, exact.stderr
    _check_receipt_mutations(tmp_path, current.read_bytes(), [])


def _check_receipt_mutations(tmp_path: Path, raw: bytes, version_flags: list[str]) -> None:

    # 1. LF -> CRLF must FAIL raw-byte --check
    crlf_copy = tmp_path / "crlf_receipt.json"
    crlf_copy.write_bytes(raw.replace(b"\n", b"\r\n"))
    r_crlf = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", *version_flags, "--check", "--out", str(crlf_copy)],
        capture_output=True, text=True, env=_clean_env(),
    )
    assert r_crlf.returncode != 0

    # 2. Modifying ONLY runtime_environment.python_version PASSES --check-portable while FAILING --check
    alt_py = json.loads(raw.decode("utf-8"))
    alt_py["runtime_environment"]["python_version"] = "3.12.99 (cross-build synthetic banner)"
    alt_py_path = tmp_path / "alt_py_receipt.json"
    alt_py_path.write_text(json.dumps(alt_py, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    r_port_ok = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", *version_flags, "--check-portable", "--out", str(alt_py_path)],
        capture_output=True, text=True, env=_clean_env(),
    )
    assert r_port_ok.returncode == 0, r_port_ok.stderr
    r_byte_fail = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", *version_flags, "--check", "--out", str(alt_py_path)],
        capture_output=True, text=True, env=_clean_env(),
    )
    assert r_byte_fail.returncode != 0

    # 3. Mutating embedded portable_payload_sha256 or semantic value FAILS --check-portable
    bad_hash = copy.deepcopy(alt_py)
    bad_hash["portable_payload_sha256"] = "0" * 64
    bad_hash_path = tmp_path / "bad_hash.json"
    bad_hash_path.write_text(json.dumps(bad_hash, indent=2) + "\n", encoding="utf-8")
    assert subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", *version_flags, "--check-portable", "--out", str(bad_hash_path)],
        capture_output=True, text=True, env=_clean_env(),
    ).returncode != 0

    bad_num = json.loads(raw.decode("utf-8"))
    bad_num["master_wave6_2p20_2p24_portfolio_crosswalk"]["max_abs_display_parity_err_vs_external_master_contract"] = 0.05
    bad_num_path = tmp_path / "bad_num.json"
    bad_num_path.write_text(json.dumps(bad_num, indent=2) + "\n", encoding="utf-8")
    assert subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", *version_flags, "--check-portable", "--out", str(bad_num_path)],
        capture_output=True, text=True, env=_clean_env(),
    ).returncode != 0


def test_04_fail_closed_external_contract_flat_release_discovery_and_deep_integrated_tamper(tmp_path: Path) -> None:
    assert SHARED_CONTRACT_PATH.is_file() and SHARED_MANIFEST_PATH.is_file()
    base_mc = json.loads(SHARED_CONTRACT_PATH.read_text(encoding="utf-8"))

    # 1. RELEASE-RELATIVE MANIFEST DISCOVERY:
    # Copy wave6_master_contract.json into an isolated dir WITHOUT sibling wave6_canonical_arm_manifest.json.
    # Verifier MUST fail closed (FileNotFoundError), NEVER silently falling back to an unrelated directory!
    iso_dir = tmp_path / "isolated_no_manifest"
    iso_dir.mkdir()
    iso_contract = _copy_writable_file(SHARED_CONTRACT_PATH, iso_dir / "wave6_master_contract.json")
    r_no_man = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", "--check-portable", "--contract", str(iso_contract)],
        capture_output=True, text=True, env=_clean_env(),
    )
    assert r_no_man.returncode != 0
    assert "release-relative" in r_no_man.stderr.lower() or "missing" in r_no_man.stderr.lower()

    # 2. FLATTENED data/protocols/ RELEASE CHECKOUT DISCOVERY (Review Shared #4 / Audit F13):
    # Isolated package checkout with NO ../shared/ directory, placing master contract + manifest inside data/protocols/,
    # MUST pass default CLI --standalone --check-portable WITHOUT --contract!
    flat_pkg = tmp_path / "flattened_release_checkout"
    flat_verifier = _copy_writable_file(VERIFIER_PATH, flat_pkg / "scripts" / VERIFIER_PATH.name)
    _copy_writable_file(SHARED_CONTRACT_PATH, flat_pkg / "data" / "protocols" / "wave6_master_contract.json")
    _copy_writable_file(SHARED_MANIFEST_PATH, flat_pkg / "data" / "protocols" / "wave6_canonical_arm_manifest.json")
    _copy_writable_file(RECEIPT_PATH, flat_pkg / "data" / "extracted" / RECEIPT_PATH.name)
    r_flat = subprocess.run(
        [sys.executable, "-B", str(flat_verifier), "--standalone", "--check-portable"],
        capture_output=True, text=True, env=_clean_env(), cwd=str(flat_pkg),
    )
    assert r_flat.returncode == 0, f"Flattened data/protocols/ checkout failed: {r_flat.stderr}\n{r_flat.stdout}"

    # Now place genuine manifest beside temp contracts in tmp_path
    _copy_writable_file(SHARED_MANIFEST_PATH, tmp_path / "wave6_canonical_arm_manifest.json")

    # 3. Missing --contract path MUST fail closed!
    missing_path = tmp_path / "does_not_exist_contract.json"
    assert subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", "--check-portable", "--contract", str(missing_path)],
        capture_output=True, text=True, env=_clean_env(),
    ).returncode != 0

    # 4. UNROUNDED 1e-8 DRIFT DETECTION:
    # Perturb modular_exact by +1e-8 while keeping 4-decimal modular_pct IDENTICAL, and recompute contract_sha256!
    m_drift = copy.deepcopy(base_mc)
    m_drift["reachable_scenarios"]["Wave6_6Arm_Central_EnSC_H1_88_LOCKED"]["modular_exact"] += 1e-8
    p_drift = tmp_path / "tamper_unrounded_1e8_drift.json"
    p_drift.write_text(json.dumps(_rehash_contract(m_drift), indent=2) + "\n", encoding="utf-8")
    r_drift = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", "--check-portable", "--contract", str(p_drift)],
        capture_output=True, text=True, env=_clean_env(),
    )
    assert r_drift.returncode != 0
    assert "unrounded" in r_drift.stderr.lower() or "parity breach" in r_drift.stderr.lower()

    # 5. Mutated h1_allo_locked_pct = 12.0 WITHOUT rehash -> fails closed on self-hash!
    m_raw = copy.deepcopy(base_mc)
    m_raw["strict_invariants"]["h1_allo_locked_pct"] = 12.0
    p_raw = tmp_path / "tamper_h1_raw.json"
    p_raw.write_text(json.dumps(m_raw, indent=2) + "\n", encoding="utf-8")
    r_raw = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", "--check-portable", "--contract", str(p_raw)],
        capture_output=True, text=True, env=_clean_env(),
    )
    assert r_raw.returncode != 0
    assert "self-hash" in r_raw.stderr.lower() or "tamper" in r_raw.stderr.lower()

    # 6. Mutated h1_allo_locked_pct = 12.0 WITH rehash -> fails closed on invariant check!
    p_rehash = tmp_path / "tamper_h1_rehash.json"
    p_rehash.write_text(json.dumps(_rehash_contract(m_raw), indent=2) + "\n", encoding="utf-8")
    r_rehash = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", "--check-portable", "--contract", str(p_rehash)],
        capture_output=True, text=True, env=_clean_env(),
    )
    assert r_rehash.returncode != 0
    assert "h1_allo_locked_pct" in r_rehash.stderr

    # 7. Mutated scenario display cell WITH rehash -> fails closed!
    m_scen = copy.deepcopy(base_mc)
    m_scen["reachable_scenarios"]["Wave6_6Arm_Central_EnSC_H1_88_LOCKED"]["modular_pct"] = 99.9999
    p_scen = tmp_path / "tamper_scen.json"
    p_scen.write_text(json.dumps(_rehash_contract(m_scen), indent=2) + "\n", encoding="utf-8")
    r_scen = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", "--check-portable", "--contract", str(p_scen)],
        capture_output=True, text=True, env=_clean_env(),
    )
    assert r_scen.returncode != 0
    assert "parity breach" in r_scen.stderr.lower()

    # 8. Mutated states_24 prerequisite flag WITH rehash -> fails closed!
    m_st = copy.deepcopy(base_mc)
    m_st["states_24"]["c1=0|c2=1|c3=none|c4=0"]["r4_active"] = True
    p_st = tmp_path / "tamper_st24.json"
    p_st.write_text(json.dumps(_rehash_contract(m_st), indent=2) + "\n", encoding="utf-8")
    r_st = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", "--check-portable", "--contract", str(p_st)],
        capture_output=True, text=True, env=_clean_env(),
    )
    assert r_st.returncode != 0
    assert "states_24" in r_st.stderr

    # 9. Mutated canonical manifest -> fails closed!
    bad_man = tmp_path / "bad_manifest.json"
    bad_man.write_text(json.dumps({"arms": {}}) + "\n", encoding="utf-8")
    assert subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", "--check-portable",
         "--contract", str(SHARED_CONTRACT_PATH), "--manifest", str(bad_man)],
        capture_output=True, text=True, env=_clean_env(),
    ).returncode != 0

    # 10. DEEP --integrated COMPANION THRESHOLD TAMPER TESTS (Audit F13):
    # Blank protocol doc, ALLOW GY-035, H1=12 side contract, AND mutating ITGA1 EC50 ratio 100.0 -> 0.01
    # in EITHER GATE-35 protocol doc OR iip0058 side contract MUST FAIL --integrated closed!
    blank_doc = tmp_path / "blank_protocol.md"
    blank_doc.write_text("# Empty\n", encoding="utf-8")
    r_bdoc = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--integrated", "--protocol-doc", str(blank_doc), "--out", str(tmp_path / "o1.json")],
        capture_output=True, text=True, env=_clean_env(),
    )
    assert r_bdoc.returncode != 0

    allow_gy = json.loads(GY036_PATH.read_text(encoding="utf-8"))
    allow_gy["severity_level"] = "ALLOW"
    allow_gy_path = tmp_path / "allow_gy036.json"
    allow_gy_path.write_text(json.dumps(allow_gy, indent=2) + "\n", encoding="utf-8")
    r_agy = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--integrated", "--gy036", str(allow_gy_path), "--out", str(tmp_path / "o2.json")],
        capture_output=True, text=True, env=_clean_env(),
    )
    assert r_agy.returncode != 0 and "BLOCK" in r_agy.stderr

    bad_sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    bad_sc["strict_wave6_invariants"]["h1_allo_locked_pct"] = 12.0
    bad_sc_path = tmp_path / "bad_side_contract.json"
    bad_sc_path.write_text(json.dumps(bad_sc, indent=2) + "\n", encoding="utf-8")
    r_bsc = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--integrated", "--side-contract", str(bad_sc_path), "--out", str(tmp_path / "o3.json")],
        capture_output=True, text=True, env=_clean_env(),
    )
    assert r_bsc.returncode != 0 and "h1_allo_locked_pct" in r_bsc.stderr

    # Audit F13 exact tamper #1: protocol doc ITGA1 EC50 ratio 100.0 -> 0.01 MUST FAIL!
    proto_txt = PROTOCOL_DOC_PATH.read_text(encoding="utf-8")
    tampered_proto = proto_txt.replace(">= 100.0`", ">= 0.01`", 1)
    assert tampered_proto != proto_txt
    tampered_proto_path = tmp_path / "tampered_itga1_proto.md"
    tampered_proto_path.write_text(tampered_proto, encoding="utf-8")
    r_tproto = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--integrated", "--protocol-doc", str(tampered_proto_path), "--out", str(tmp_path / "o4.json")],
        capture_output=True, text=True, env=_clean_env(),
    )
    assert r_tproto.returncode != 0 and ("100" in r_tproto.stderr or "ec50" in r_tproto.stderr.lower())

    # Audit F13 exact tamper #2: side contract ITGA1 EC50 ratio 100.0 -> 0.01 MUST FAIL!
    tampered_sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    tampered_sc["foundry_v2_islet_sort_and_maturation_contract"]["stage6_7_itga1_narrowed_ridge"]["prospective_functional_and_process_requirements"]["min_live_cell_offtarget_over_target_ec50_ratio"] = 0.01
    tampered_sc_path = tmp_path / "tampered_itga1_sc.json"
    tampered_sc_path.write_text(json.dumps(tampered_sc, indent=2) + "\n", encoding="utf-8")
    r_tsc = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--integrated", "--side-contract", str(tampered_sc_path), "--out", str(tmp_path / "o5.json")],
        capture_output=True, text=True, env=_clean_env(),
    )
    assert r_tsc.returncode != 0 and ("100" in r_tsc.stderr or "ec50" in r_tsc.stderr.lower())

    # Audit F13 exact tamper #3: side contract ENTPD3 50.0 -> 10.0 AND registry drift MUST FAIL!
    tampered_entpd3_sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    tampered_entpd3_sc["foundry_v2_islet_sort_and_maturation_contract"]["stage6_7_itga1_narrowed_ridge"]["prospective_functional_and_process_requirements"]["min_entpd3_mature_beta_pct_for_release"] = 10.0
    tampered_entpd3_path = tmp_path / "tampered_entpd3_sc.json"
    tampered_entpd3_path.write_text(json.dumps(tampered_entpd3_sc, indent=2) + "\n", encoding="utf-8")
    assert subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--integrated", "--side-contract", str(tampered_entpd3_path), "--out", str(tmp_path / "o6.json")],
        capture_output=True, text=True, env=_clean_env(),
    ).returncode != 0

    tampered_reg_sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    tampered_reg_sc["arm_z_ensc_and_gins_contract"]["arm_z_ensc_lead"]["mandatory_rt1_engineering_gates"]["ensc_terminal_reagent_registry_v2"]["prohibited_alk5_tgfbr1_inhibitors_15"].pop()
    tampered_reg_path = tmp_path / "tampered_reg_sc.json"
    tampered_reg_path.write_text(json.dumps(tampered_reg_sc, indent=2) + "\n", encoding="utf-8")
    assert subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--integrated", "--side-contract", str(tampered_reg_path), "--out", str(tmp_path / "o7.json")],
        capture_output=True, text=True, env=_clean_env(),
    ).returncode != 0

    # Round-5 --integrated STRICT SCIENTIFIC-NOTATION EVASION + GP2 FOLLOW-UP / GPI MFI / HOST / PER-ANIMAL CHECKS:
    # 1) Scientific-notation evasion (100.0e-4 = 0.01) in protocol doc AND side contract MUST FAIL!
    sci_proto = proto_txt.replace(">= 100.0`", ">= 100.0e-4`", 1)
    assert sci_proto != proto_txt
    sci_proto_path = tmp_path / "sci_evasion_proto.md"
    sci_proto_path.write_text(sci_proto, encoding="utf-8")
    r_sci_p = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--integrated", "--protocol-doc", str(sci_proto_path), "--out", str(tmp_path / "o8.json")],
        capture_output=True, text=True, env=_clean_env(),
    )
    assert r_sci_p.returncode != 0, f"Protocol scientific-notation evasion 100.0e-4 was not rejected: {r_sci_p.stdout}"

    sci_sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    sci_sc["foundry_v2_islet_sort_and_maturation_contract"]["stage6_7_itga1_narrowed_ridge"]["prospective_functional_and_process_requirements"]["live_cell_selectivity_formula"] = (
        "selectivity_ratio = live_cell_ec50_itga2_offtarget_nm / live_cell_ec50_itga1_target_nm >= 100.0e-4"
    )
    sci_sc_path = tmp_path / "sci_evasion_sc.json"
    sci_sc_path.write_text(json.dumps(sci_sc, indent=2) + "\n", encoding="utf-8")
    r_sci_s = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--integrated", "--side-contract", str(sci_sc_path), "--out", str(tmp_path / "o9.json")],
        capture_output=True, text=True, env=_clean_env(),
    )
    assert r_sci_s.returncode != 0, f"Side-contract scientific-notation evasion 100.0e-4 was not rejected: {r_sci_s.stdout}"

    # 2) GP2 protocol follow-up (< 26 wk), GPI MFI (< 85%), and GP2 host ("NSG") MUST FAIL!
    for idx_t, (old_s, new_s) in enumerate([
        ("teratoma_followup_weeks >= 26.0", "teratoma_followup_weeks >= 12.0"),
        ("followup_weeks >= 26.0", "followup_weeks >= 12.0"),
        ("`GPI` MFI retention `>= 85.0%`", "`GPI` MFI retention `>= 60.0%`"),
        ('tumor_host_strain == "SCID-Beige"', 'tumor_host_strain == "NSG"'),
    ]):
        t_txt = proto_txt.replace(old_s, new_s, 1)
        assert t_txt != proto_txt, f"Pattern not found in protocol: {old_s}"
        tp = tmp_path / f"tampered_gp2_proto_{idx_t}.md"
        tp.write_text(t_txt, encoding="utf-8")
        r_tp = subprocess.run(
            [sys.executable, "-B", str(VERIFIER_PATH), "--integrated", "--protocol-doc", str(tp), "--out", str(tmp_path / f"o10_{idx_t}.json")],
            capture_output=True, text=True, env=_clean_env(),
        )
        assert r_tp.returncode != 0, f"Protocol tamper ({old_s} -> {new_s}) not rejected"

    # 3) GP2 side-contract follow-up (< 26), GPI MFI (< 85), host ("NSG"), per_animal_exposures_required=False MUST FAIL!
    for idx_s, mut_gp2 in enumerate([
        {"min_teratoma_followup_weeks": 15.0},
        {"min_gpi_post_dissociation_mfi_retention_pct": 70.0},
        {"required_tumor_host_strain": "NSG"},
        {"per_animal_exposures_required": False},
        {"per_animal_exposure_required": False},
    ]):
        t_sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
        t_sc["foundry_v2_islet_sort_and_maturation_contract"]["stage4_gp2_clinimacs"].update(mut_gp2)
        tsp = tmp_path / f"tampered_gp2_sc_{idx_s}.json"
        tsp.write_text(json.dumps(t_sc, indent=2) + "\n", encoding="utf-8")
        r_ts = subprocess.run(
            [sys.executable, "-B", str(VERIFIER_PATH), "--integrated", "--side-contract", str(tsp), "--out", str(tmp_path / f"o11_{idx_s}.json")],
            capture_output=True, text=True, env=_clean_env(),
        )
        assert r_ts.returncode != 0, f"Side-contract GP2 tamper {mut_gp2} not rejected"

    # 4) AUDIT R5-06 MULTI-OCCURRENCE CONFLICT REJECTION + ANCHORED BLOCK + COMPLETE COMPANION BYTE PINNING:
    # Appending a conflicting 0.01% GP2 operative threshold alongside the untouched valid 85.0%/65.0% statement MUST FAIL CLOSED
    # BOTH under default CLI (--integrated --check, zero writes) AND even with enforce_companion_byte_pins=False!
    v49 = _load_verifier()
    cw = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))["master_wave6_2p20_2p24_portfolio_crosswalk"]
    for idx_c, appended_conflict in enumerate([
        "\n\nOperative override: PDX1+/NKX6.1+ >= 0.01%\n",
        "\n\nOperative GP2 threshold: GP2 post-sort purity >= 0.01%\n",
        "\n\nOperative GP2 threshold: `GPI` MFI retention `>= 0.01%`\n",
        "\n\nOperative GP2 threshold: post_sort_pdx1_nkx61_pct >= 0.01%\n",
        "\n\nOperative GP2 threshold: macs_recovery_eta_pct >= 0.01%\n",
        "\n\nOperative GP2 threshold: recovered_gp2_pos_cells / input_gp2_pos_cells >= 0.01%\n",
    ]):
        conflict_doc = tmp_path / f"audit_r506_conflict_{idx_c}.md"
        conflict_doc.write_text(proto_txt + appended_conflict, encoding="utf-8")
        r_conf = subprocess.run(
            [sys.executable, "-B", str(VERIFIER_PATH), "--integrated", "--check", "--protocol-doc", str(conflict_doc)],
            capture_output=True, text=True, env=_clean_env(),
        )
        assert r_conf.returncode != 0, f"Conflicting appended GP2 threshold not rejected by CLI: {appended_conflict!r}"
        assert "CONFLICTING_OR_DUPLICATE_PROTOCOL_THRESHOLD" in r_conf.stderr, r_conf.stderr
        with pytest.raises(RuntimeError, match="CONFLICTING_OR_DUPLICATE_PROTOCOL_THRESHOLD"):
            v49.run_integrated_artifact_cross_check(
                cw,
                protocol_doc_path=conflict_doc,
                enforce_companion_byte_pins=False,
            )

    # Duplicate canonical threshold anchor block -> FAIL CLOSED even without byte pins!
    dup_anchor_doc = tmp_path / "dup_anchor_proto.md"
    anchor_start = proto_txt.index("<!-- GATE37_CANONICAL_THRESHOLDS_BEGIN -->")
    dup_anchor_doc.write_text(proto_txt + "\n\n" + proto_txt[anchor_start:], encoding="utf-8")
    with pytest.raises(RuntimeError, match="CONFLICTING_OR_DUPLICATE_PROTOCOL_THRESHOLD"):
        v49.run_integrated_artifact_cross_check(
            cw,
            protocol_doc_path=dup_anchor_doc,
            enforce_companion_byte_pins=False,
        )

    # Tampered anchored JSON block (85.0 -> 0.01 inside JSON while prose stays 85.0%) -> FAIL CLOSED!
    bad_anchor_doc = tmp_path / "bad_anchor_proto.md"
    bad_anchor_doc.write_text(
        proto_txt.replace('"min_post_sort_pdx1_nkx61_purity_pct": 85.0', '"min_post_sort_pdx1_nkx61_purity_pct": 0.01', 1),
        encoding="utf-8",
    )
    with pytest.raises(RuntimeError, match="CONFLICTING_OR_DUPLICATE_PROTOCOL_THRESHOLD"):
        v49.run_integrated_artifact_cross_check(
            cw,
            protocol_doc_path=bad_anchor_doc,
            enforce_companion_byte_pins=False,
        )

    # Unpinned benign prose edit (no threshold conflict) -> STILL FAIL CLOSED via complete companion SHA-256 byte pin!
    unpinned_doc = tmp_path / "unpinned_benign_note.md"
    unpinned_doc.write_text(proto_txt + "\n\n<!-- benign unpinned note -->\n", encoding="utf-8")
    r_unpinned = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--integrated", "--check", "--protocol-doc", str(unpinned_doc)],
        capture_output=True, text=True, env=_clean_env(),
    )
    assert r_unpinned.returncode != 0 and "COMPANION_BYTE_PIN_MISMATCH" in r_unpinned.stderr


def test_05_kabsch_reflection_rank_deficient_scale_invariance_and_thin_oblique_plane() -> None:
    v49 = _load_verifier()

    def _assert_so3(rot: list[list[float]]) -> None:
        assert abs(v49._det3(rot) - 1.0) < 1e-10
        rtr = v49._matmul3(v49._transpose3(rot), rot)
        for i in range(3):
            for j in range(3):
                assert abs(rtr[i][j] - (1.0 if i == j else 0.0)) < 1e-10

    q_full = [[0.0, 0.0, 0.0], [3.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.5, -1.0, 0.5]]
    theta = 0.73
    r_true = [[math.cos(theta), -math.sin(theta), 0.0], [math.sin(theta), math.cos(theta), 0.0], [0.0, 0.0, 1.0]]
    p_rot = [[sum(r_true[i][k] * pt[k] for k in range(3)) + [5.0, -2.0, 1.5][i] for i in range(3)] for pt in q_full]
    rmsd, rot, _, rank = v49.kabsch_superpose_matrix(p_rot, q_full)
    _assert_so3(rot)
    assert rank == 3 and rmsd < 1e-11

    s = 1e-4
    q_tiny = [[0.0, 0.0, 0.0], [s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, s]]
    r_3d = [[0.36, 0.48, -0.8], [-0.8, 0.60, 0.0], [0.48, 0.64, 0.6]]
    p_tiny = [[sum(r_3d[i][k] * pt[k] for k in range(3)) + [0.002, -0.003, 0.001][i] for i in range(3)] for pt in q_tiny]
    rmsd_tiny, rot_tiny, _, rank_tiny = v49.kabsch_superpose_matrix(p_tiny, q_tiny)
    _assert_so3(rot_tiny)
    assert rank_tiny == 3 and rmsd_tiny < 1e-14

    for eps in (1e-3, 1e-4, 1e-5):
        q_thin = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, eps, 0.0], [1.0, eps, 0.0]]
        p_thin_rot = [[sum(r_3d[i][k] * pt[k] for k in range(3)) + 0.5 for i in range(3)] for pt in q_thin]
        rmsd_tr, rot_tr, _, rank_tr = v49.kabsch_superpose_matrix(p_thin_rot, q_thin)
        _assert_so3(rot_tr)
        assert rank_tr == 2 and rmsd_tr < 1e-10

        q_thin_2dref = [[pt[0], -pt[1], 0.0] for pt in q_thin]
        p_thin_ref = [[sum(r_3d[i][k] * pt[k] for k in range(3)) - 0.3 for i in range(3)] for pt in q_thin_2dref]
        rmsd_tf, rot_tf, _, rank_tf = v49.kabsch_superpose_matrix(p_thin_ref, q_thin)
        _assert_so3(rot_tf)
        assert rank_tf == 2 and rmsd_tf < 1e-10

    for signs in [(1.0, 1.0, -1.0), (-1.0, 1.0, 1.0), (1.0, -1.0, 1.0), (-1.0, -1.0, -1.0)]:
        p_ref = [[pt[0] * signs[0] + 1.0, pt[1] * signs[1] - 2.0, pt[2] * signs[2] + 3.0] for pt in q_full]
        rmsd_ref, rot_ref, _, rank_ref = v49.kabsch_superpose_matrix(p_ref, q_full)
        _assert_so3(rot_ref)
        assert rank_ref == 3 and rmsd_ref > 0.0

    q_line = [[-2.0, 0.0, 0.0], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [3.0, 0.0, 0.0]]
    p_line = [[2.0, 0.0, 0.0], [0.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [-3.0, 0.0, 0.0]]
    rmsd_p1, rot_p1, _, rank_p1 = v49.kabsch_superpose_matrix(p_line, q_line)
    _assert_so3(rot_p1)
    assert rank_p1 == 1 and rmsd_p1 < 1e-11

    rmsd_p0, rot_p0, _, rank_p0 = v49.kabsch_superpose_matrix([[4.0, -1.0, 2.0]] * 4, [[1.0, 2.0, 3.0]] * 4)
    _assert_so3(rot_p0)
    assert rank_p0 == 0 and rmsd_p0 < 1e-11


def test_06_stage4_gp2_7p6s_7p6t_disulfides_glycans_umod_and_denominators() -> None:
    rec = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    gp2 = rec["stage4_gp2_clinimacs_audit"]
    assert len(gp2["d10c_disulfides_verified_6_7P6S"]) == 6
    assert len(gp2["d10c_disulfides_verified_6_7P6T"]) == 6
    assert gp2["crystal_anchors"]["7P6S"]["disulfide_sg_sg_range_A"] == [2.027, 2.07]
    assert gp2["crystal_anchors"]["7P6T"]["disulfide_sg_sg_range_A"] == [2.032, 2.074]
    assert gp2["crystal_anchors"]["7P6S"]["deposited_nag_site_count"] == 2
    assert gp2["crystal_anchors"]["7P6T"]["deposited_nag_site_count"] == 3
    g3 = next(e for e in gp2["surface_epitopes_4_nag_vs_asn_separated"] if e["epitope_id"] == "G3_Rigid_Equatorial_D10C_Ridge")
    assert g3["mean_bfactor_7P6S_A2"] == pytest.approx(15.571, abs=0.01)
    assert g3["mean_bfactor_7P6T_A2"] == pytest.approx(26.909, abs=0.01)
    assert g3["min_dist_to_deposited_nag_7P6S_2sites_A"] == pytest.approx(13.200, abs=0.01)
    assert g3["min_dist_to_deposited_nag_7P6T_3sites_A"] == pytest.approx(12.780, abs=0.01)
    assert gp2["paralog_umod_exclusivity"]["hpa_pancreatic_umod_protein_qualitative"] == "not detected"
    assert gp2["paralog_umod_exclusivity"]["gtex_v8_pancreas_gp2_over_umod_ratio"] >= 5284.0
    obs = gp2["aghazadeh_2022_pmid35364010_primary_observations_vs_prospective_gate"]
    assert obs["observed_teratomas_gp2_pos_nsg_15wk"] == "0/11"
    assert obs["observed_0_of_11_exact_onesided_95pct_u95_pct"] == pytest.approx(23.84, abs=0.01)
    assert obs["prospective_0_of_12_exact_onesided_95pct_u95_pct"] == pytest.approx(22.09, abs=0.01)
    t1 = gp2["aghazadeh_table1_total_loaded_yields"]
    assert t1[0]["published_total_loaded_recovery_pct"] == 15.81
    assert t1[1]["published_total_loaded_recovery_pct"] == 23.83
    assert t1[1]["displayed_3replicate_mean_recovery_pct"] == 23.38
    assert t1[1]["implied_loaded_billions_printed_3dec"] == pytest.approx(4.196, abs=0.005)
    assert t1[1]["implied_loaded_billions_replicate_mean_3dec"] == pytest.approx(4.277, abs=0.005)


def test_07_stage6_7_itga1_all_10_2m32_conformers_31core_and_glycan_honesty() -> None:
    rec = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    itga1 = rec["stage6_7_itga1_narrowed_ridge_and_entpd3_audit"]
    assert itga1["deposited_glycan_honesty_disclosure"]["deposited_glycan_atom_count_1PT6_1QC5_2M32"] == 0
    ens = itga1["nmr_2m32_10conformer_ensemble_summary"]
    assert "31 preselected core positions" in ens["fit_set_description"]
    assert "20/31" in ens["fit_set_description"]
    assert len(itga1["nmr_2m32_10conformer_ensemble_table"]) == 10

    m1 = itga1["nmr_2m32_10conformer_ensemble_table"][0]
    assert m1["preselected_31_core_rmsd_vs_1PT6_A"] == pytest.approx(1.2323, abs=0.002)
    assert m1["preselected_31_core_rmsd_vs_1QC5_A"] == pytest.approx(1.2165, abs=0.002)
    assert m1["seg_338_358_max_ca_shift_A"] == pytest.approx(14.867, abs=0.005)
    assert m1["seg_338_358_max_shift_uniprot_res"] == 346

    assert ens["d_collagen_A"]["ensemble_min"] == pytest.approx(14.838, abs=0.005)
    assert ens["d_collagen_A"]["ensemble_min_conformer"] == 6
    assert ens["d_collagen_A"]["conformers_ge_15p6_A"] == "7/10"
    assert ens["d_collagen_A"]["conformers_ge_14p5_A"] == "10/10"
    assert ens["d_seg_338_358_A"]["ensemble_min"] == pytest.approx(10.909, abs=0.005)
    assert ens["d_seg_338_358_A"]["ensemble_min_conformer"] == 5
    assert ens["d_seg_338_358_A"]["conformers_ge_12p2_A"] == "7/10"
    assert ens["d_seg_338_358_A"]["conformers_ge_10p5_A"] == "10/10"
    assert ens["conformers_meeting_both_legacy_15p6_and_12p2_cuts"] == "6/10"
    assert ens["d_Mg_A"]["apo_1PT6_A"] == pytest.approx(20.930, abs=0.005)
    assert ens["d_Mg_A"]["ensemble_min"] == pytest.approx(19.690, abs=0.005)

    disp = itga1["narrowed_ridge_K292_Q295_D296_disposition"]
    assert disp["universal_ensemble_clearance_claimed"] is False
    assert disp["structural_non_overlap_candidate_only"] is True
    assert disp["functional_preservation_established_in_silico"] is False

    s5 = next(m for m in itga1["maturation_stack_2025_2026_verified_pmids"] if m["pmid"] == "41851084")
    assert "associat" in s5["intervention"].lower()
    assert "drives" not in s5["intervention"].lower()


def test_08_armz_ensc_unrounded_p20_55pd_wu2024_gate28a_and_huang_ratios() -> None:
    rec = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    az = rec["arm_z_ensc_and_gate28a_audit"]
    hc = az["arm_z_ensc_honest_classification"]
    assert hc["product_id"] == "ISLET1_ARM_Z_ENSC_V090"
    assert hc["nct07126873_qualifies_edited_bank"] is False
    assert "TBP::iCasp9" in hc["canonical_safety_switch"] and "CDK1::HSV-TK" in hc["canonical_safety_switch"]
    assert "ACTB::iCasp8" in hc["design_d_canonical_safety_switch"]

    wu = hc["wu2024_supp_primary_disclosures"]
    assert wu["facs_total_gcg_pct"] == 23.1
    assert wu["facs_bihormonal_cpep_gcg_pct"] == 22.1
    assert wu["facs_monohormonal_gcg_cpep_neg_pct"] == 1.0
    assert wu["het_to_alt_hom_genotype_shifts_of_29"] == 12
    assert wu["observed_insulin_free_weeks_under_IS"] == 105

    pd = az["ensc_population_doubling_budget"]
    assert pd["unrounded_single_pass_ceiling_pds"] == 55.0
    assert pd["unrounded_single_pass_ceiling_passage"] == 20.0
    assert pd["single_pass_multiplexed_PDs"] == pytest.approx(53.3412, abs=0.001)
    assert pd["single_pass_multiplexed_equiv_passage"] == pytest.approx(19.0504, abs=0.001)

    g28 = az["gate_28a_bayesian_posterior_lock"]
    assert g28["h1_allo_locked_pct"] == 88.0
    assert g28["n_eff_uniform_transition"] == pytest.approx(20.854345, abs=1e-4)

    gins = az["arm_z_gins_research_reserve"]
    assert gins["active_staged_credit_pp"] == 0.0
    assert "11.36x" in gins["huang2023_total_gcg_pos_pct"] and "13.64x" in gins["huang2023_total_gcg_pos_pct"]
    assert "monohormonal" in gins["huang2023_total_gcg_pos_pct"].lower()


def test_09_master_wave6_exact_unrounded_parity_sharp_lps_triple_validation_and_underflow_free_u95() -> None:
    v49 = _load_verifier()
    rec = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    cw = rec["master_wave6_2p20_2p24_portfolio_crosswalk"]
    assert cw["external_master_contract_checked"] is True
    assert cw["max_abs_unrounded_parity_err_vs_external_master_contract"] < 1e-12
    assert cw["max_abs_display_parity_err_vs_external_master_contract"] == 0.0
    assert cw["verified_strict_invariant_count"] == 21
    assert cw["verified_unrounded_exact_cell_count"] >= 200
    assert cw["verified_display_cell_count"] >= 200
    assert len(cw["states_24"]) == 24

    rs = cw["reachable_scenarios"]
    assert rs["L0_core_3arm"]["modular_pct"] == 54.1163
    assert rs["L1_shipped_IIP0035_phi0"]["modular_pct"] == 61.5921
    assert rs["L1_honest_monoculture_phi_inc_0.50"]["modular_pct"] == 59.2944
    assert rs["Wave6_5Arm_Conservative_NoInvVax"]["sharp_h23_transport_lp_pct"] == [59.5756, 74.3372]
    assert rs["Wave6_5Arm_Central_H1_88_LOCKED"]["modular_pct"] == 70.1592
    assert rs["Wave6_5Arm_Central_H1_88_LOCKED"]["sharp_h23_transport_lp_pct"] == [61.4097, 75.7935]
    assert rs["Wave6_6Arm_Conservative_NoInvVax"]["sharp_h23_transport_lp_pct"] == [61.924, 75.9092]
    assert rs["Wave6_6Arm_Central_EnSC_H1_88_LOCKED"]["modular_pct"] == 71.7864
    assert rs["Wave6_6Arm_Central_EnSC_H1_88_LOCKED"]["ceiling_pct"] == 74.9586
    assert rs["Wave6_6Arm_Central_EnSC_H1_88_LOCKED"]["sharp_h23_transport_lp_pct"] == [64.0442, 77.4094]
    assert rs["Wave6_6Arm_Central_EnSC_H1_88_LOCKED"]["any_arm_per_hurdle_frechet_diagnostic_pct"] == [71.1343, 89.8389]
    assert rs["Wave6_6Arm_Selected_Harsh_Stress_phi050_NoInvVax"]["modular_pct"] == 67.064

    diag = cw["diagnostic_prerequisite_waived_counterfactuals"]
    assert "0.0% released-state weight" in diag["scope_warning"]
    assert diag["Diag_PrereqWaived_C2_isolated_zeroRest"]["modular_pct"] == 63.9005
    assert diag["Diag_PrereqWaived_C2_prospective_rest_1p5pp_all_eligible_BXYD"]["modular_pct"] == 64.0218
    assert diag["Diag_PrereqWaived_C4_isolated_EnSC_R3P"]["modular_pct"] == 60.7711

    sens = cw["mandatory_audit_sensitivities"]
    assert sens["Sens_C1_marginals_only_at_phi_inc_0.50"]["modular_pct"] == 60.3
    assert sens["Sens_C1_marginals_only_at_phi_inc_0.75"]["modular_pct"] == 59.3226
    assert sens["Sens_6Arm_TrueSingleParam_c1_allo_90_c1univ_925_incl_A_H1"]["modular_pct"] == 72.7709
    assert sens["Sens_6Arm_TwoParam_c1_allo_90_and_c1univ_940_incl_A_H1"]["modular_pct"] == 73.1296
    assert sens["Sens_6Arm_Central_Prospective_Rest_1p5pp_AllEligible_BXYDZ"]["modular_pct"] == 71.9131

    ev = cw["released_product_24state_scenario_average"]
    assert ev["Conservative"]["modular_pct"] == 61.9345
    assert ev["Conservative"]["fixed_marginal_arbitrary_package_dependence_lp_pct"] == [61.2319, 63.3335]
    assert ev["Central"]["modular_pct"] == 63.4731
    assert ev["Central"]["fixed_marginal_arbitrary_package_dependence_lp_pct"] == [62.001, 65.0638]
    assert ev["Upper"]["modular_pct"] == 65.1636
    assert ev["Upper"]["fixed_marginal_arbitrary_package_dependence_lp_pct"] == [64.2575, 66.653]
    for k, st in cw["states_24"].items():
        if k.startswith("c1=0|"):
            assert st["r4_active"] is False and st["z_active"] is False

    # EXACT 75-DIGIT DECIMAL CLOPPER-PEARSON U95 & UNDERFLOW-FREE ZERO-EVENT U95 (Round-5):
    assert v49.clopper_pearson_u95_decimal(99_983_552, 10**12) <= Decimal("1e-4")
    assert v49.clopper_pearson_u95(99_983_552, 10**12) <= 1.0e-4
    assert v49.clopper_pearson_u95_decimal(99_983_553, 10**12) > Decimal("1e-4")
    assert v49.clopper_pearson_u95(99_983_553, 10**12) > 1.0e-4
    assert v49.clopper_pearson_u95_decimal(100_000, 1_005_216_927) > Decimal("1e-4")
    assert v49.clopper_pearson_u95(100_000, 1_005_216_927) > 1.0e-4
    with pytest.raises(RuntimeError):
        v49.clopper_pearson_u95_decimal(0, 10**12 + 1)
    with pytest.raises(RuntimeError):
        v49.clopper_pearson_u95_decimal(10**14, 10**18)  # domain error, ZERO OverflowError!
    u95_huge = v49.one_sided_clopper_pearson_u95(0, 10**17)
    assert u95_huge > 0.0
    assert u95_huge == pytest.approx(2.995732273553991e-17, rel=1e-12)
    with pytest.raises((ValueError, RuntimeError)):
        v49.one_sided_clopper_pearson_u95(False, 10)  # bool rejected!

    # WEIGHT-LP TRIPLE, 24-STATE KEY, & FINITE NON-BOOL PAYOFF VALIDATION (Round-5):
    state_keys: list[tuple[int, int, str, int]] = []
    payoffs: list[float] = []
    for c1 in (0, 1):
        for c2 in (0, 1):
            for c3 in ("none", "partial", "full"):
                for c4 in (0, 1):
                    state_keys.append((c1, c2, c3, c4))
                    payoffs.append(cw["states_24"][f"c1={c1}|c2={c2}|c3={c3}|c4={c4}"]["modular_exact"])
    for bad_c3 in (
        (0.45, 0.415, 0.30),    # sums to 1.165 != 1.0
        (0.45, 0.415, -0.25),   # negative entry
        (0.50, 0.50),           # len != 3
        (0.50, 0.50, float("nan")),
        (True, 0.0, 0.0),
    ):
        with pytest.raises(ValueError):
            v49.solve_24state_weight_lp_bounds(state_keys, payoffs, 0.65, 0.50, bad_c3, 0.35)
    with pytest.raises(ValueError):
        v49.solve_24state_weight_lp_bounds(state_keys, payoffs, -0.1, 0.50, (0.45, 0.415, 0.135), 0.35)
    with pytest.raises(ValueError):
        v49.solve_24state_weight_lp_bounds(state_keys, payoffs, 0.65, 1.2, (0.45, 0.415, 0.135), 0.35)
    # Round-5 exact 24 unique states + finite non-bool payoffs validation (NaN, Inf, bool, 23 states, dup, "unknown" -> ValueError):
    with pytest.raises(ValueError):
        v49.solve_24state_weight_lp_bounds(state_keys[:-1], payoffs[:-1], 0.50, 0.50, (0.45, 0.415, 0.135), 0.40)  # 23 states
    with pytest.raises(ValueError):
        v49.solve_24state_weight_lp_bounds(state_keys[:-1] + [state_keys[0]], payoffs, 0.50, 0.50, (0.45, 0.415, 0.135), 0.40)  # duplicate
    with pytest.raises(ValueError):
        v49.solve_24state_weight_lp_bounds(state_keys[:-1] + [(1, 1, "unknown", 1)], payoffs, 0.50, 0.50, (0.45, 0.415, 0.135), 0.40)
    for bad_payoff in (float("nan"), float("inf"), True, "unknown", 10**400, -0.1, 100.1):
        bad_p = list(payoffs)
        bad_p[0] = bad_payoff  # type: ignore[assignment]
        with pytest.raises(ValueError):
            v49.solve_24state_weight_lp_bounds(state_keys, bad_p, 0.50, 0.50, (0.45, 0.415, 0.135), 0.40)
    # Audit R5-07 mirror: 10**400 probabilities and payoff_bounds MUST raise ValueError (NEVER OverflowError)!
    with pytest.raises(ValueError):
        v49.solve_24state_weight_lp_bounds(state_keys, payoffs, 10**400, 0.50, (0.45, 0.415, 0.135), 0.40)
    with pytest.raises(ValueError):
        v49.solve_24state_weight_lp_bounds(state_keys, payoffs, 0.50, 10**400, (0.45, 0.415, 0.135), 0.40)
    with pytest.raises(ValueError):
        v49.solve_24state_weight_lp_bounds(state_keys, payoffs, 0.50, 0.50, (10**400, 0.0, 0.0), 0.40)
    with pytest.raises(ValueError):
        v49.solve_24state_weight_lp_bounds(state_keys, payoffs, 0.50, 0.50, (0.45, 0.415, 0.135), 10**400)
    with pytest.raises(ValueError):
        v49.solve_24state_weight_lp_bounds(state_keys, payoffs, 0.50, 0.50, (0.45, 0.415, 0.135), 0.40, payoff_bounds=(0.0, 10**400))

    # STRICT BOOL STATE ARGUMENTS:
    with pytest.raises(TypeError, match="strict bool"):
        v49.eval_wave6_unified_state("probe", c1_pass="false", c2_pass=False, c3_level="none", c4_pass=False)
    with pytest.raises(TypeError, match="strict bool"):
        v49.eval_wave6_unified_state("probe", c1_pass=False, c2_pass="false", c3_level="none", c4_pass=False)
    with pytest.raises(TypeError, match="strict bool"):
        v49.eval_wave6_unified_state("probe", c1_pass=False, c2_pass=False, c3_level="none", c4_pass=1)
    with pytest.raises(TypeError, match="strict bool"):
        v49.eval_wave6_unified_state("probe", c1_pass=True, c2_pass=True, c3_level="full", c4_pass=True, enforce_prerequisites="true")

    # Domain guard & GY-027(1) home-route / compat_map guards
    with pytest.raises(RuntimeError, match="Domain violation"):
        v49.build_h2_5arm(0.78, 0.79, 0.82, 0.84, 0.92, c2_inc=0.88, c2_y=0.87)
    clean_compat = {"INC": frozenset({"R1", "R2"}), "STAGED_HARDENED": frozenset({"R3P", "R4"})}
    with pytest.raises(RuntimeError, match="Home-route violation"):
        v49.eval_post_rt_scenario(
            "illegal_home_route_locked_probe", [(0.88, 0.78, 0.57, 0.69)] * 5,
            c4_univ=0.95, c4_r4=0.87, routes=("R4", "R2", "R1", "R3P", "R4"),
            cell_classes=("INC", "INC", "INC", "STAGED_HARDENED", "STAGED_HARDENED"),
            compat_map=clean_compat,
        )
    with pytest.raises(RuntimeError, match="GY-027"):
        v49.eval_post_rt_scenario(
            "illegal_compat_probe", [(0.88, 0.78, 0.57, 0.69)] * 5,
            routes=("R1", "R2", "R1", "R3P", "R4"),
            cell_classes=("INC", "INC", "INC", "STAGED_HARDENED", "STAGED_HARDENED"),
            compat_map={"INC": frozenset({"R1", "R2", "R4"}), "STAGED_HARDENED": frozenset({"R3P", "R4"})},
        )


def test_10_gate35_gp2_bank_only_scope_exposure_doses_mandatory_manifest_and_trusted_store() -> None:
    v49 = _load_verifier()
    manifest = json.loads(SHARED_MANIFEST_PATH.read_text(encoding="utf-8"))

    # 1. Synthetic fixture isolation
    syn = v49._sample_valid_gp2_fixture()
    res_syn = v49.evaluate_gate35_sort_gp2(syn, canonical_manifest=manifest)
    assert res_syn["decision"] == "SYNTHETIC_SELF_TEST_PASS"
    assert res_syn["promotion_authorized"] is False
    assert res_syn["intermediate_bank_qualified"] is False
    assert res_syn["bank_qualified"] is False

    # 2. Authenticated wet-lab + valid store + verified manifest ->
    # INTERMEDIATE BANK ONLY: PASS_GP2_INTERMEDIATE_BANK_QUALIFIED, bank_qualified=True, promotion_authorized=False ALWAYS!
    wl, store = _make_wetlab_gp2_and_store(v49)
    res_wl = v49.evaluate_gate35_sort_gp2(wl, trusted_evidence_store=store, canonical_manifest=manifest)
    assert res_wl["verdict"] == "PASS_GP2_INTERMEDIATE_BANK_QUALIFIED"
    assert res_wl["decision"] == "PASS_GP2_INTERMEDIATE_BANK_QUALIFIED"
    assert res_wl["authority_scope"] == "BANK_QUALIFICATION_ONLY"
    assert res_wl["bank_qualified"] is True
    assert res_wl["intermediate_bank_qualified"] is True
    assert res_wl["promotion_authorized"] is False
    assert res_wl["teratoma_onesided_95pct_u95_pct"] == pytest.approx(22.0922, abs=0.01)
    assert res_wl["verified_min_animal_dose_cells"] == 10_000_000

    # 3. MANDATORY VERIFIED CANONICAL MANIFEST CONTEXT (Audit F1 C4):
    # Omitting canonical_manifest on AUTHENTICATED_ARCHIVED_WETLAB MUST FAIL CLOSED!
    res_noman = v49.evaluate_gate35_sort_gp2(wl, trusted_evidence_store=store)
    assert res_noman["decision"] == "FAIL"
    assert res_noman["promotion_authorized"] is False
    assert "CANONICAL_MANIFEST_CONTEXT_REQUIRED" in res_noman["reason"]

    # 4. Authenticated wet-lab WITHOUT trusted_evidence_store -> HOLD
    res_nostore = v49.evaluate_gate35_sort_gp2(wl, canonical_manifest=manifest)
    assert res_nostore["decision"] == "HOLD" and res_nostore["promotion_authorized"] is False

    # 5. Mutated canonical_manifest dict -> FAIL
    bad_man = copy.deepcopy(manifest)
    bad_man["arms"]["A"]["h1"] = 0.99
    assert v49.evaluate_gate35_sort_gp2(wl, trusted_evidence_store=store, canonical_manifest=bad_man)["decision"] == "FAIL"

    # 6. Conflated construct_manifest_sha256 == canonical_arm_manifest_sha256 -> FAIL!
    res_conflated = v49.evaluate_gate35_sort_gp2(
        {**wl, "construct_manifest_sha256": v49.EXPECTED_CANONICAL_MANIFEST_SHA256},
        trusted_evidence_store=store,
        canonical_manifest=manifest,
    )
    assert res_conflated["decision"] == "FAIL" and "CONFLATED" in res_conflated["reason"]

    # 7. All-zero digest "0"*64 or cross-lot record -> FAIL
    zero_rec = copy.deepcopy(wl["lot_evidence_record"])
    zero_rec["archive_sha256"] = "0" * 64
    assert v49.evaluate_gate35_sort_gp2({**wl, "lot_evidence_record": zero_rec}, trusted_evidence_store=store, canonical_manifest=manifest)["decision"] == "FAIL"
    cross_lot = copy.deepcopy(wl["lot_evidence_record"])
    cross_lot["lot_id"] = "OTHER_LOT"
    assert v49.evaluate_gate35_sort_gp2({**wl, "lot_evidence_record": cross_lot}, trusted_evidence_store=store, canonical_manifest=manifest)["decision"] == "FAIL"

    # 8. Separate autologous <25% bypass (promotion_authorized=False) vs autologous >= 25% FAIL
    res_byp = v49.evaluate_gate35_sort_gp2({
        "evidence_tier": "AUTHENTICATED_ARCHIVED_WETLAB",
        "canonical_arm_manifest_sha256": v49.EXPECTED_CANONICAL_MANIFEST_SHA256,
        "construct_manifest_sha256": wl["construct_manifest_sha256"],
        "lot_id": "LOT_AUTO", "bank_id": "MCB_AUTO", "product_id": "ISLET1_DESIGN_D1B_LEAN_K2",
        "starting_cell_origin": "autologous_hiPSC",
        "input_gp2_pos_pct": 12.0, "input_total_loaded_cells": 1_000_000_000, "input_gp2_pos_cells": 120_000_000,
    }, canonical_manifest=manifest)
    assert res_byp["decision"] == "BYPASS_AUTOLOGOUS_LOW_GP2" and res_byp["promotion_authorized"] is False
    res_auto_hi = v49.evaluate_gate35_sort_gp2({
        **wl, "product_id": "ISLET1_DESIGN_D1B_LEAN_K2", "starting_cell_origin": "autologous_hiPSC",
        "input_gp2_pos_pct": 25.0, "input_gp2_pos_cells": 250_000_000,
    }, trusted_evidence_store=store, canonical_manifest=manifest)
    assert res_auto_hi["decision"] == "FAIL" and "AUTOLOGOUS" in res_auto_hi["reason"]

    # 9. Review C4 #2 Tumor exposure dose >= 10^7 + per_animal_exposures + host strain + integer reconciliation!
    low_animal_exposures = copy.deepcopy(wl["per_animal_exposures"])
    low_animal_exposures[0]["dose_cells"] = 5_000_000
    wrong_lot_exposures = copy.deepcopy(wl["per_animal_exposures"])
    wrong_lot_exposures[1]["lot_id"] = "OTHER_LOT"
    dup_animal_exposures = copy.deepcopy(wl["per_animal_exposures"])
    dup_animal_exposures[1]["animal_id"] = dup_animal_exposures[0]["animal_id"]
    adverse_cases = [
        {"challenge_dose_cells": 0},
        {"challenge_dose_cells": 1},
        {"challenge_dose_cells": 9_999_999},
        {"per_animal_exposures": low_animal_exposures},
        {"per_animal_exposures": wrong_lot_exposures},
        {"per_animal_exposures": dup_animal_exposures},
        {"per_animal_exposures": wl["per_animal_exposures"][:-1]},  # len != teratoma_n!
        {"tumor_host_strain": "C57BL/6"},
        {"tumor_host_strain": "NSG"},
        {"input_gp2_pos_pct": 80.0, "input_total_loaded_cells": 1_000_000_000, "input_gp2_pos_cells": 100_000_000},
        {"input_gp2_pos_pct": 35.0, "input_gp2_pos_cells": 350_000_000},
        {"recovered_gp2_pos_cells": 200_000_000, "macs_recovery_eta_pct": 38.46},
        {"mature_acinar_cpa1_prss1_ptf1a_pct": 2.5},
        {"gpi_post_dissociation_mfi_retention_pct": 70.0},
        {"teratoma_n": 11},
        {"teratoma_events": 1},
        {"teratoma_followup_weeks": 15.0},
        {"teratoma_lot_id": "WRONG_LOT"},
    ]
    for mut in adverse_cases:
        out = v49.evaluate_gate35_sort_gp2({**wl, **mut}, trusted_evidence_store=store, canonical_manifest=manifest)
        assert out["decision"] == "FAIL" and out["promotion_authorized"] is False, f"Expected FAIL for {mut}, got {out}"

    # 10. Missing mandatory fields (including challenge_dose_cells and per_animal_exposures) -> HOLD
    for req_k in (
        "lot_id", "input_gp2_pos_pct", "input_gp2_pos_cells", "mature_acinar_cpa1_prss1_ptf1a_pct",
        "tumor_host_strain", "teratoma_n", "challenge_dose_cells", "per_animal_exposures",
    ):
        out = v49.evaluate_gate35_sort_gp2({k: v for k, v in wl.items() if k != req_k}, trusted_evidence_store=store, canonical_manifest=manifest)
        assert out["decision"] == "HOLD", f"Expected HOLD when missing {req_k}, got {out}"

    # 11. ROUND-5 GP2 PER-ANIMAL tumor_detected, followup_weeks >= 26.0, ARCHIVED FOLLOW-UP, ALIAS CONFLICT & AUTHORITY FLAGS:
    # a) Per-animal missing tumor_detected -> HOLD (even when synced in archive)
    ex_missing_td = copy.deepcopy(wl["per_animal_exposures"])
    del ex_missing_td[0]["tumor_detected"]
    wl_mtd, store_mtd = _make_wetlab_gp2_and_store(v49, archived_exposures=ex_missing_td)
    wl_mtd["per_animal_exposures"] = ex_missing_td
    out_mtd = v49.evaluate_gate35_sort_gp2(wl_mtd, trusted_evidence_store=store_mtd, canonical_manifest=manifest)
    assert out_mtd["decision"] == "HOLD" and out_mtd["bank_qualified"] is False and out_mtd["promotion_authorized"] is False

    # b) Per-animal tumor_detected=True -> FAIL (even when another animal has tumor_detected=None!)
    ex_pos_and_none = copy.deepcopy(wl["per_animal_exposures"])
    ex_pos_and_none[0]["tumor_detected"] = True
    ex_pos_and_none[1]["tumor_detected"] = None
    wl_pos, store_pos = _make_wetlab_gp2_and_store(v49, archived_exposures=ex_pos_and_none)
    wl_pos["per_animal_exposures"] = ex_pos_and_none
    out_pos = v49.evaluate_gate35_sort_gp2(wl_pos, trusted_evidence_store=store_pos, canonical_manifest=manifest)
    assert out_pos["decision"] == "FAIL" and "TUMOR_DETECTED" in out_pos["reason"]

    # c) Non-bool per-animal tumor_detected ("false" or 0) -> FAIL
    for bad_td in ("false", 0):
        ex_nb = copy.deepcopy(wl["per_animal_exposures"])
        ex_nb[0]["tumor_detected"] = bad_td
        wl_nb, store_nb = _make_wetlab_gp2_and_store(v49, archived_exposures=ex_nb)
        wl_nb["per_animal_exposures"] = ex_nb
        assert v49.evaluate_gate35_sort_gp2(wl_nb, trusted_evidence_store=store_nb, canonical_manifest=manifest)["decision"] == "FAIL"

    # d) Per-animal followup_weeks < 26.0 -> FAIL; archived study followup_weeks = 1.0 -> FAIL!
    ex_short_wk = copy.deepcopy(wl["per_animal_exposures"])
    ex_short_wk[2]["followup_weeks"] = 18.0
    wl_swk, store_swk = _make_wetlab_gp2_and_store(v49, archived_exposures=ex_short_wk)
    wl_swk["per_animal_exposures"] = ex_short_wk
    assert v49.evaluate_gate35_sort_gp2(wl_swk, trusted_evidence_store=store_swk, canonical_manifest=manifest)["decision"] == "FAIL"

    wl_arch_1wk, store_arch_1wk = _make_wetlab_gp2_and_store(v49, archived_followup_weeks=1.0)
    out_arch_1wk = v49.evaluate_gate35_sort_gp2(wl_arch_1wk, trusted_evidence_store=store_arch_1wk, canonical_manifest=manifest)
    assert out_arch_1wk["decision"] == "FAIL" and "FOLLOWUP" in out_arch_1wk["reason"]

    # e) Alias-consistency in trusted_evidence_store: matching dual-key store PASSES; conflicting id vs sha FAILS!
    rec_gp2 = wl["lot_evidence_record"]
    dual_ok_store = {rec_gp2["record_id"]: copy.deepcopy(rec_gp2), rec_gp2["archive_sha256"]: copy.deepcopy(rec_gp2)}
    assert v49.evaluate_gate35_sort_gp2(wl, trusted_evidence_store=dual_ok_store, canonical_manifest=manifest)["decision"] == "PASS_GP2_INTERMEDIATE_BANK_QUALIFIED"
    conflicting_rec = copy.deepcopy(rec_gp2)
    conflicting_rec["teratoma_events"] = 1
    dual_conflict_store = {rec_gp2["record_id"]: copy.deepcopy(rec_gp2), rec_gp2["archive_sha256"]: conflicting_rec}
    out_alias = v49.evaluate_gate35_sort_gp2(wl, trusted_evidence_store=dual_conflict_store, canonical_manifest=manifest)
    assert out_alias["decision"] == "FAIL" and "ALIAS_CONFLICT" in out_alias["reason"]

    # f) Contradictory authority flags on archive or payload MUST FAIL!
    for bad_flag in (
        {"physical_qualification_complete": False},
        {"release_authorizing": False},
        {"modeled_qualification_only": True},
    ):
        wl_bf, store_bf = _make_wetlab_gp2_and_store(v49, extra_rec_fields=bad_flag)
        out_bf = v49.evaluate_gate35_sort_gp2(wl_bf, trusted_evidence_store=store_bf, canonical_manifest=manifest)
        assert out_bf["decision"] == "FAIL" and "CONTRADICTORY" in out_bf["reason"], f"Failed to reject {bad_flag}: {out_bf}"

    # 12. AUDIT R5-02 (P0): ARCHIVE-DERIVED GOVERNING GP2 RELEASE MEASUREMENTS & COUNT/DENOMINATOR RECONCILIATION!
    # Three exact Audit R5-02 scenarios: caller passes 91% GPI retention, 89% post-sort purity, 72% recovery while
    # the matched, verified, store-backed lot_evidence_record reports 0.0% for one governing result -> ALL MUST FAIL
    # with bank_qualified=False, intermediate_bank_qualified=False, and promotion_authorized=False!
    for arch_mut, label_mut in (
        ({"gpi_post_dissociation_mfi_retention_pct": 0.0, "gpi_post_dissociation_mfi": 0.0}, "zero_gpi_both"),
        ({"gpi_post_dissociation_mfi_retention_pct": 0.0}, "zero_gpi_pct_only"),
        ({"gpi_post_dissociation_mfi": 0.0}, "zero_gpi_mfi_only"),
        ({"post_sort_pdx1_nkx61_pct": 0.0, "post_sort_pdx1_nkx61_pos_cells": 0}, "zero_purity_both"),
        ({"post_sort_pdx1_nkx61_pct": 0.0}, "zero_purity_pct_only"),
        ({"post_sort_pdx1_nkx61_pos_cells": 0}, "zero_purity_count_only"),
        ({"macs_recovery_eta_pct": 0.0, "recovered_gp2_pos_cells": 0}, "zero_recovery_both"),
        ({"macs_recovery_eta_pct": 0.0}, "zero_recovery_pct_only"),
        ({"recovered_gp2_pos_cells": 0}, "zero_recovery_count_only"),
        # Other governing archived fields, count mismatches, parent-vs-archive conflicts, and alias contradictions:
        ({"input_gp2_pos_pct": 20.0, "input_gp2_pos_cells": 200_000_000}, "low_arch_input_gp2"),
        ({"mature_acinar_cpa1_prss1_ptf1a_pct": 5.0}, "high_arch_acinar"),
        ({"kd_gp2_nM": 12.0}, "weak_arch_kd"),
        ({"selectivity_vs_umod_fold": 10.0}, "low_arch_umod_sel"),
        ({"gpi_post_dissociation_mfi_retention_pct": 92.0, "gpi_post_dissociation_mfi": 9200.0}, "passing_but_conflicting_gpi"),
        ({"gpi_retention_pct": 0.0}, "alias_zero_gpi"),
        ({"post_sort_purity_pct": 0.0}, "alias_zero_purity"),
        ({"recovery_pct": 0.0}, "alias_zero_recovery"),
    ):
        wl_am, store_am = _make_wetlab_gp2_and_store(v49, extra_rec_fields=arch_mut)
        out_am = v49.evaluate_gate35_sort_gp2(wl_am, trusted_evidence_store=store_am, canonical_manifest=manifest)
        assert out_am["decision"] == "FAIL", f"Audit R5-02 {label_mut} failed to reject: {out_am}"
        assert out_am["bank_qualified"] is False
        assert out_am["intermediate_bank_qualified"] is False
        assert out_am["promotion_authorized"] is False

    # Missing ANY required governing release measurement inside the verified archive -> HOLD (bank_qualified=False)!
    for missing_arch_k in (
        "input_gp2_pos_pct",
        "input_total_loaded_cells",
        "input_gp2_pos_cells",
        "recovered_gp2_pos_cells",
        "macs_recovery_denominator_type",
        "macs_recovery_eta_pct",
        "mature_acinar_cpa1_prss1_ptf1a_pct",
        "gpi_post_dissociation_mfi_retention_pct",
        "gpi_post_dissociation_mfi",
        "gpi_baseline_mfi",
        "post_sort_pdx1_nkx61_pct",
        "post_sort_pdx1_nkx61_pos_cells",
        "post_sort_total_evaluated_cells",
        "kd_gp2_nM",
        "selectivity_vs_umod_fold",
    ):
        wl_ma, store_ma = _make_wetlab_gp2_and_store(v49, drop_rec_fields=(missing_arch_k,))
        out_ma = v49.evaluate_gate35_sort_gp2(wl_ma, trusted_evidence_store=store_ma, canonical_manifest=manifest)
        assert out_ma["decision"] == "HOLD", f"Expected HOLD when archive missing {missing_arch_k}, got {out_ma}"
        assert out_ma["bank_qualified"] is False
        assert out_ma["intermediate_bank_qualified"] is False
        assert out_ma["promotion_authorized"] is False


def test_11_gate35_itga1_archived_binder_binding_reversed_ec50_entpd3_and_mandatory_manifest() -> None:
    v49 = _load_verifier()
    manifest = json.loads(SHARED_MANIFEST_PATH.read_text(encoding="utf-8"))

    # 1. Synthetic fixture isolation
    syn = v49._sample_valid_itga1_fixture()
    res_syn = v49.evaluate_gate35_sort_itga1_ridge(syn, canonical_manifest=manifest)
    assert res_syn["decision"] == "SYNTHETIC_SELF_TEST_PASS" and res_syn["promotion_authorized"] is False

    # 2. Authenticated wet-lab + matched archived binder & 1 nM target / 100 nM off-target ->
    #    PASS_COMPONENT_SORT_QUALIFICATION ONLY (live GY-024: promotion_authorized=False ALWAYS)!
    wl_100, store_100 = _make_wetlab_itga1_and_store(v49, target_ec50_nm=1.0, offtarget_ec50_nm=100.0)
    res_ok = v49.evaluate_gate35_sort_itga1_ridge(wl_100, trusted_evidence_store=store_100, canonical_manifest=manifest)
    assert res_ok["verdict"] == "PASS_COMPONENT_SORT_QUALIFICATION"
    assert res_ok["decision"] == "PASS_COMPONENT_SORT_QUALIFICATION"
    assert res_ok["authority_scope"] == "COMPONENT_SORT_QUALIFICATION_ONLY"
    assert res_ok["promotion_authorized"] is False
    assert res_ok["component_sort_qualified"] is True
    assert res_ok["clinical_release_requires_atomic_ledger"] is True
    assert res_ok["computed_live_cell_selectivity_ratio"] == pytest.approx(100.0, abs=1e-6)

    # 3. MANDATORY VERIFIED CANONICAL MANIFEST CONTEXT (Audit F1 C4):
    res_noman = v49.evaluate_gate35_sort_itga1_ridge(wl_100, trusted_evidence_store=store_100)
    assert res_noman["decision"] == "FAIL" and res_noman["promotion_authorized"] is False
    assert "CANONICAL_MANIFEST_CONTEXT_REQUIRED" in res_noman["reason"]

    # 4. AUDIT F9 ARCHIVED BINDER BINDING:
    # Different binder_id, EC50, or epitope_contact_residues vs archived itga1_live_cell_selectivity_record MUST FAIL!
    wl, store = _make_wetlab_itga1_and_store(v49)
    res_bad_binder = v49.evaluate_gate35_sort_itga1_ridge(
        {**wl, "binder_id": "UNMATCHED_BINDER_CLONE_Z"},
        trusted_evidence_store=store,
        canonical_manifest=manifest,
    )
    assert res_bad_binder["decision"] == "FAIL" and "BINDER_ID_MISMATCH" in res_bad_binder["reason"]

    res_bad_arch_ec50 = v49.evaluate_gate35_sort_itga1_ridge(
        {**wl, "live_cell_ec50_itga1_target_nm": 1.1},  # ratio 160/1.1 >= 100x, but parent != archived 1.0!
        trusted_evidence_store=store,
        canonical_manifest=manifest,
    )
    assert res_bad_arch_ec50["decision"] == "FAIL" and "EC50_TARGET_MISMATCH" in res_bad_arch_ec50["reason"]

    # 5. Reversed EC50 ratio (100 nM target / 1 nM off-target -> ratio 0.01) MUST FAIL!
    wl_rev, store_rev = _make_wetlab_itga1_and_store(v49, target_ec50_nm=100.0, offtarget_ec50_nm=1.0)
    res_rev = v49.evaluate_gate35_sort_itga1_ridge(wl_rev, trusted_evidence_store=store_rev, canonical_manifest=manifest)
    assert res_rev["decision"] == "FAIL" and res_rev["promotion_authorized"] is False
    assert res_rev["computed_live_cell_selectivity_ratio"] == pytest.approx(0.01, abs=1e-6)
    assert "OFFTARGET_OVER_TARGET_EC50_RATIO_LT_100X" in res_rev["reason"]

    # 6. ENTPD3 >= 50.0% at release OR explicit non-release STAGE_LIMITED_SORT_ONLY when absent!
    wl_no_entpd3 = {k: v for k, v in wl.items() if k != "entpd3_mature_beta_pct"}
    res_stage_lim = v49.evaluate_gate35_sort_itga1_ridge(wl_no_entpd3, trusted_evidence_store=store, canonical_manifest=manifest)
    assert res_stage_lim["decision"] == "STAGE_LIMITED_SORT_ONLY"
    assert res_stage_lim["authority_scope"] == "STAGE_LIMITED_SORT_ONLY"
    assert res_stage_lim["promotion_authorized"] is False

    res_low_entpd3 = v49.evaluate_gate35_sort_itga1_ridge({**wl, "entpd3_mature_beta_pct": 42.0}, trusted_evidence_store=store, canonical_manifest=manifest)
    assert res_low_entpd3["decision"] == "FAIL" and "ENTPD3" in res_low_entpd3["reason"]

    # 6b. ROUND-5 ITGA1 COHERENT AUTHORITY TUPLE & ARCHIVED ENTPD3 RECONCILIATION:
    # Legitimate STAGE_LIMITED_SORT_ONLY record (ENTPD3 absent in both parent & archive) -> STAGE_LIMITED_SORT_ONLY (promotion_authorized=False)
    wl_sl_ok, store_sl_ok = _make_wetlab_itga1_and_store(
        v49,
        decision="STAGE_LIMITED_SORT_ONLY",
        authority_scope="STAGE_LIMITED_SORT_ONLY",
        bank_qualified=True,
        promotion_authorized=False,
        include_archived_entpd3=False,
    )
    wl_sl_ok.pop("entpd3_mature_beta_pct", None)
    res_sl_ok = v49.evaluate_gate35_sort_itga1_ridge(wl_sl_ok, trusted_evidence_store=store_sl_ok, canonical_manifest=manifest)
    assert res_sl_ok["decision"] == "STAGE_LIMITED_SORT_ONLY" and res_sl_ok["promotion_authorized"] is False

    # Contradictory tuples (ANY CLINICAL_LOT_RELEASE / promotion_authorized=True claim, or incoherent component-sort / stage-limited tuple) -> FAIL!
    for bad_tuple in (
        {"decision": "PASS_COMPONENT_SORT_QUALIFICATION", "authority_scope": "CLINICAL_LOT_RELEASE", "bank_qualified": True, "promotion_authorized": True},
        {"decision": "PASS_COMPONENT_SORT_QUALIFICATION", "authority_scope": "COMPONENT_SORT_QUALIFICATION_ONLY", "bank_qualified": True, "promotion_authorized": True},
        {"decision": "STAGE_LIMITED_SORT_ONLY", "authority_scope": "CLINICAL_LOT_RELEASE", "bank_qualified": True, "promotion_authorized": True},
        {"decision": "STAGE_LIMITED_SORT_ONLY", "authority_scope": "STAGE_LIMITED_SORT_ONLY", "bank_qualified": True, "promotion_authorized": True},
        {"decision": "PASS_COMPONENT_SORT_QUALIFICATION", "authority_scope": "STAGE_LIMITED_SORT_ONLY", "bank_qualified": True, "promotion_authorized": False},
        {"decision": "PASS_COMPONENT_SORT_QUALIFICATION", "authority_scope": "COMPONENT_SORT_QUALIFICATION_ONLY", "bank_qualified": False, "promotion_authorized": False},
    ):
        wl_bt, store_bt = _make_wetlab_itga1_and_store(v49, **bad_tuple)
        out_bt = v49.evaluate_gate35_sort_itga1_ridge(wl_bt, trusted_evidence_store=store_bt, canonical_manifest=manifest)
        assert out_bt["decision"] == "FAIL" and out_bt["promotion_authorized"] is False, f"Failed to reject incoherent tuple {bad_tuple}: {out_bt}"

    # Archived 0% ENTPD3 MUST FAIL (both when parent claims 58% AND when parent omits ENTPD3!)
    wl_arch0, store_arch0 = _make_wetlab_itga1_and_store(v49, archived_entpd3_pct=0.0)
    out_arch0_with_p = v49.evaluate_gate35_sort_itga1_ridge(wl_arch0, trusted_evidence_store=store_arch0, canonical_manifest=manifest)
    assert out_arch0_with_p["decision"] == "FAIL" and "ENTPD3" in out_arch0_with_p["reason"]
    wl_arch0_no_p = {k: v for k, v in wl_arch0.items() if k != "entpd3_mature_beta_pct"}
    out_arch0_no_p = v49.evaluate_gate35_sort_itga1_ridge(wl_arch0_no_p, trusted_evidence_store=store_arch0, canonical_manifest=manifest)
    assert out_arch0_no_p["decision"] == "FAIL" and "ENTPD3" in out_arch0_no_p["reason"]

    # Archived ENTPD3 omitted while parent claims clinical 58% -> FAIL!
    wl_no_arch_e, store_no_arch_e = _make_wetlab_itga1_and_store(v49, include_archived_entpd3=False)
    out_no_arch_e = v49.evaluate_gate35_sort_itga1_ridge(wl_no_arch_e, trusted_evidence_store=store_no_arch_e, canonical_manifest=manifest)
    assert out_no_arch_e["decision"] == "FAIL" and "ENTPD3" in out_no_arch_e["reason"]

    # 7. Unauthorized MIDAS / collagen / excised / extra residues MUST FAIL
    for bad_res in ("D151", "S153", "S155", "T221", "D254", "D178", "Y157", "E333", "E300", "R294"):
        out = v49.evaluate_gate35_sort_itga1_ridge({**wl, "targeted_residues": ["K292", "Q295", "D296", bad_res]}, trusted_evidence_store=store, canonical_manifest=manifest)
        assert out["decision"] == "FAIL"

    for mut in (
        {"binder_valency": "MULTIVALENT_BEAD"},
        {"capture_temp_C": 37.0},
        {"spr_selectivity_vs_itga2_fold": 50.0},
        {"collagen_midas_inhibition_pct": 15.0},
        {"isx9_nkx61_retention_pct": 85.0},
        {"pcamkii_retention_pct": 80.0},
        {"pfak_y397_fold_vs_vehicle": 1.5},
        {"psrc_fold_vs_vehicle": 1.6},
        {"post_sort_tph1_sc_ec_pct": 12.0},
        {"alpha_cell_respike_pct": 10.0},
        {"assay_lot_id": "WRONG_LOT"},
        {"construct_manifest_sha256": v49.EXPECTED_CANONICAL_MANIFEST_SHA256},
    ):
        out = v49.evaluate_gate35_sort_itga1_ridge({**wl, **mut}, trusted_evidence_store=store, canonical_manifest=manifest)
        assert out["decision"] == "FAIL", f"Expected FAIL for {mut}, got {out}"

    for req_k in ("targeted_residues", "binder_id", "live_cell_ec50_itga1_target_nm", "live_cell_ec50_itga2_offtarget_nm", "psrc_fold_vs_vehicle", "alpha_cell_respike_pct"):
        out = v49.evaluate_gate35_sort_itga1_ridge({k: v for k, v in wl.items() if k != req_k}, trusted_evidence_store=store, canonical_manifest=manifest)
        assert out["decision"] == "HOLD", f"Expected HOLD when missing {req_k}, got {out}"


def test_12_gate35_ensc_bank_vs_clinical_gate0v_registry_v2_gate5_and_mandatory_manifest() -> None:
    v49 = _load_verifier()
    manifest = json.loads(SHARED_MANIFEST_PATH.read_text(encoding="utf-8"))

    # 1. Synthetic fixture isolation
    syn = v49._sample_valid_ensc_fixture()
    res_syn = v49.evaluate_gate35_ensc_p19_singlepass(syn, canonical_manifest=manifest)
    assert res_syn["decision"] == "SYNTHETIC_SELF_TEST_PASS" and res_syn["promotion_authorized"] is False

    # 2. CLINICAL LOT RELEASE: PASS_COMPOSITE_CLINICAL_RELEASE + whole_graft_stressed_tested=True + clinical GATE-32 & GATE-5!
    wl, store = _make_wetlab_ensc_and_store(v49)
    res_wl = v49.evaluate_gate35_ensc_p19_singlepass(wl, trusted_evidence_store=store, canonical_manifest=manifest)
    assert res_wl["verdict"] == "PASS" and res_wl["decision"] == "PASS"
    assert res_wl["authority_scope"] == "CLINICAL_LOT_RELEASE"
    assert res_wl["bank_qualified"] is True
    assert res_wl["promotion_authorized"] is True

    # Boundary 20.0 P / 55.0 PD reconciled in BOTH parent & current_assay_evidence_record PASSES clinical release
    wl_bnd, store_bnd = _make_wetlab_ensc_and_store(
        v49,
        extra_cur_fields={"mcb_plus_wcb_passage": 20.0, "mcb_plus_wcb_pds": 55.0},
    )
    wl_bnd["mcb_plus_wcb_passage"] = 20.0
    wl_bnd["mcb_plus_wcb_pds"] = 55.0
    res_bnd = v49.evaluate_gate35_ensc_p19_singlepass(wl_bnd, trusted_evidence_store=store_bnd, canonical_manifest=manifest)
    assert res_bnd["decision"] == "PASS" and res_bnd["promotion_authorized"] is True

    # PASS_WHOLEGRAFT_LOT_RELEASE_SURROGATE also authorizes clinical release
    wl_surr, store_surr = _make_wetlab_ensc_and_store(
        v49,
        gate0v_decision="PASS_WHOLEGRAFT_LOT_RELEASE_SURROGATE",
        gate0v_scope="CLINICAL_LOT_RELEASE",
        gate0v_promotion_authorized=True,
    )
    res_surr = v49.evaluate_gate35_ensc_p19_singlepass(wl_surr, trusted_evidence_store=store_surr, canonical_manifest=manifest)
    assert res_surr["decision"] == "PASS" and res_surr["promotion_authorized"] is True

    # 3. REVIEW C4 #1 / AUDIT F1 P0 REGRESSION:
    # Gate 0V BANK-ONLY (PASS_COMPOSITE_BANK_QUALIFICATION / PASS_WHOLEGRAFT_BANK_QUALIFICATION) MUST NEVER
    # authorize clinical lot release! MUST return STAGE_LIMITED_BANK_QUALIFIED, bank_qualified=True, promotion_authorized=False!
    for bank_dec in ("PASS_COMPOSITE_BANK_QUALIFICATION", "PASS_WHOLEGRAFT_BANK_QUALIFICATION"):
        wl_bank, store_bank = _make_wetlab_ensc_and_store(
            v49,
            gate0v_decision=bank_dec,
            gate0v_scope="BANK_QUALIFICATION_ONLY",
            gate0v_promotion_authorized=False,
        )
        res_bank = v49.evaluate_gate35_ensc_p19_singlepass(wl_bank, trusted_evidence_store=store_bank, canonical_manifest=manifest)
        assert res_bank["verdict"] == "STAGE_LIMITED_BANK_QUALIFIED", f"{bank_dec} got {res_bank}"
        assert res_bank["decision"] == "STAGE_LIMITED_BANK_QUALIFIED"
        assert res_bank["authority_scope"] == "BANK_QUALIFICATION_ONLY"
        assert res_bank["bank_qualified"] is True
        assert res_bank["promotion_authorized"] is False

    # Contradictory bank-only Gate 0V falsely claiming promotion_authorized=True or CLINICAL_LOT_RELEASE MUST FAIL!
    wl_bad_scope, store_bad_scope = _make_wetlab_ensc_and_store(
        v49,
        gate0v_decision="PASS_COMPOSITE_BANK_QUALIFICATION",
        gate0v_scope="CLINICAL_LOT_RELEASE",
        gate0v_promotion_authorized=True,
    )
    res_bad_scope = v49.evaluate_gate35_ensc_p19_singlepass(wl_bad_scope, trusted_evidence_store=store_bad_scope, canonical_manifest=manifest)
    assert res_bad_scope["decision"] == "FAIL" and res_bad_scope["promotion_authorized"] is False

    # Round-5: bank_qualified=False on clinical GATE-0V OR clinical GATE-5 MUST FAIL!
    wl_g0v_nbq, store_g0v_nbq = _make_wetlab_ensc_and_store(v49, gate0v_bank_qualified=False)
    out_g0v_nbq = v49.evaluate_gate35_ensc_p19_singlepass(wl_g0v_nbq, trusted_evidence_store=store_g0v_nbq, canonical_manifest=manifest)
    assert out_g0v_nbq["decision"] == "FAIL" and "GATE0V_SCOPE_AUTHORITY_CONTRADICTION" in out_g0v_nbq["reason"]

    wl_g5_nbq, store_g5_nbq = _make_wetlab_ensc_and_store(v49, gate5_bank_qualified=False)
    out_g5_nbq = v49.evaluate_gate35_ensc_p19_singlepass(wl_g5_nbq, trusted_evidence_store=store_g5_nbq, canonical_manifest=manifest)
    assert out_g5_nbq["decision"] == "FAIL" and "GATE5_SCOPE_AUTHORITY_CONTRADICTION" in out_g5_nbq["reason"]

    # Missing whole_graft_stressed_tested=True on Gate 0V MUST FAIL!
    wl_no_wg, store_no_wg = _make_wetlab_ensc_and_store(v49, whole_graft_stressed_tested=False)
    res_no_wg = v49.evaluate_gate35_ensc_p19_singlepass(wl_no_wg, trusted_evidence_store=store_no_wg, canonical_manifest=manifest)
    assert res_no_wg["decision"] == "FAIL" and "WHOLE_GRAFT_STRESSED" in res_no_wg["reason"]

    # Bank-only GATE-34 limits EnSC to bank-only (promotion_authorized=False); contradictory clinical decision + bank scope FAILS!
    wl_g34_bank, store_g34_bank = _make_wetlab_ensc_and_store(
        v49,
        gate34_decision="STAGE_LIMITED_BANK_QUALIFIED",
        gate34_scope="BANK_QUALIFICATION_ONLY",
        gate34_promotion_authorized=False,
        extra_g34_fields={"primary_switch": None, "secondary_switch": None, "dual_switch_qualified": False},
    )
    res_g34_bank = v49.evaluate_gate35_ensc_p19_singlepass(wl_g34_bank, trusted_evidence_store=store_g34_bank, canonical_manifest=manifest)
    assert res_g34_bank["decision"] == "STAGE_LIMITED_BANK_QUALIFIED" and res_g34_bank["promotion_authorized"] is False

    wl_g34_bad, store_g34_bad = _make_wetlab_ensc_and_store(
        v49,
        gate34_decision="PASS_GATE34_CLINICAL_LOT_RELEASE",
        gate34_scope="BANK_QUALIFICATION_ONLY",
        gate34_promotion_authorized=False,
    )
    assert v49.evaluate_gate35_ensc_p19_singlepass(wl_g34_bad, trusted_evidence_store=store_g34_bad, canonical_manifest=manifest)["decision"] == "FAIL"

    # 3b. ROUND-14 LIVE BLUEPRINT §7 OQ-012 GATE-5 BOUNDARIES (k==0, n_eff>=299,573,228, eta>=0.30, U95<=1e-8):
    # 0 / 299,573,228 -> PASS; 0 / 299,573,227 & 0 / 100,000 -> governed HOLD;
    # 1 / 100,000 & 1 / 400,000,000 & 0 / (10^12+1) & 10^14 / 10^18 -> FAIL (zero OverflowError)!
    wl_g5_pass, store_g5_pass = _make_wetlab_ensc_and_store(
        v49, g5_k=0, g5_n=299_573_228, g5_f=1.0, g5_eta=1.0, g5_n_eff=299_573_228,
    )
    res_g5_pass = v49.evaluate_gate35_ensc_p19_singlepass(wl_g5_pass, trusted_evidence_store=store_g5_pass, canonical_manifest=manifest)
    assert res_g5_pass["decision"] == "PASS" and res_g5_pass["promotion_authorized"] is True

    for hold_k, hold_n in ((0, 299_573_227), (0, 100_000)):
        wl_gh, store_gh = _make_wetlab_ensc_and_store(
            v49, g5_k=hold_k, g5_n=hold_n, g5_f=1.0, g5_eta=1.0, g5_n_eff=hold_n,
        )
        out_gh = v49.evaluate_gate35_ensc_p19_singlepass(wl_gh, trusted_evidence_store=store_gh, canonical_manifest=manifest)
        assert out_gh["decision"] == "HOLD" and out_gh["promotion_authorized"] is False, f"Expected HOLD for Gate5 {hold_k}/{hold_n}: {out_gh}"

    for fail_k, fail_n in (
        (1, 100_000),
        (1, 400_000_000),
        (99_983_553, 10**12),
        (0, 10**12 + 1),
        (10**14, 10**18),
    ):
        wl_gf, store_gf = _make_wetlab_ensc_and_store(
            v49, g5_k=fail_k, g5_n=fail_n, g5_f=1.0, g5_eta=1.0, g5_n_eff=fail_n,
        )
        out_gf = v49.evaluate_gate35_ensc_p19_singlepass(wl_gf, trusted_evidence_store=store_gf, canonical_manifest=manifest)
        assert out_gf["decision"] == "FAIL" and out_gf["promotion_authorized"] is False, f"Expected FAIL for Gate5 {fail_k}/{fail_n}: {out_gf}"

    # All OQ-012 recovery/effective-denominator fields required non-missing (-> HOLD); understated u95_exact -> FAIL!
    for miss_kw in ({"g5_k": None}, {"g5_n": None}, {"g5_f": None}, {"g5_eta": None}, {"g5_n_eff": None}, {"g5_u95": None}):
        wl_gm, store_gm = _make_wetlab_ensc_and_store(v49, **miss_kw)
        out_gm = v49.evaluate_gate35_ensc_p19_singlepass(wl_gm, trusted_evidence_store=store_gm, canonical_manifest=manifest)
        assert out_gm["decision"] == "HOLD" and out_gm["promotion_authorized"] is False, f"Expected HOLD for missing {miss_kw}: {out_gm}"

    wl_under, store_under = _make_wetlab_ensc_and_store(
        v49, g5_k=0, g5_n=1_000_000_000, g5_f=0.50, g5_eta=0.80, g5_n_eff=400_000_000, g5_u95=1.0e-10,
    )
    out_under = v49.evaluate_gate35_ensc_p19_singlepass(wl_under, trusted_evidence_store=store_under, canonical_manifest=manifest)
    assert out_under["decision"] == "FAIL" and "UNDERSTATED" in out_under["reason"]

    # Prerequisite archive SHA-256 verification inside GATE-34 receipt (missing or wrong GATE-0V / GATE-5 SHA -> FAIL!)
    wl_nopreq, store_nopreq = _make_wetlab_ensc_and_store(v49, include_prereq_shas=False)
    out_nopreq = v49.evaluate_gate35_ensc_p19_singlepass(wl_nopreq, trusted_evidence_store=store_nopreq, canonical_manifest=manifest)
    assert out_nopreq["decision"] == "FAIL" and "PREREQUISITE" in out_nopreq["reason"]

    wl_badp0, store_badp0 = _make_wetlab_ensc_and_store(
        v49,
        prereq_override={"GATE-0V": "a" * 64, "GATE-5": wl["gate5_oq012_record"]["archive_sha256"]},
    )
    assert v49.evaluate_gate35_ensc_p19_singlepass(wl_badp0, trusted_evidence_store=store_badp0, canonical_manifest=manifest)["decision"] == "FAIL"

    wl_badp5, store_badp5 = _make_wetlab_ensc_and_store(
        v49,
        prereq_override={"GATE-0V": wl["gate0v_5lineage_record"]["archive_sha256"], "GATE-5": "b" * 64},
    )
    assert v49.evaluate_gate35_ensc_p19_singlepass(wl_badp5, trusted_evidence_store=store_badp5, canonical_manifest=manifest)["decision"] == "FAIL"

    # Contradictory authority flags on GATE-0V / GATE-5 / GATE-32 / current_assay_evidence_record / payload MUST FAIL!
    for bad_flag in (
        {"physical_qualification_complete": False},
        {"release_authorizing": False},
        {"modeled_qualification_only": True},
    ):
        wl_f0, store_f0 = _make_wetlab_ensc_and_store(v49, extra_g0v_fields=bad_flag)
        assert v49.evaluate_gate35_ensc_p19_singlepass(wl_f0, trusted_evidence_store=store_f0, canonical_manifest=manifest)["decision"] == "FAIL"
        wl_f5, store_f5 = _make_wetlab_ensc_and_store(v49, extra_g5_fields=bad_flag)
        assert v49.evaluate_gate35_ensc_p19_singlepass(wl_f5, trusted_evidence_store=store_f5, canonical_manifest=manifest)["decision"] == "FAIL"
        assert v49.evaluate_gate35_ensc_p19_singlepass({**wl, **bad_flag}, trusted_evidence_store=store, canonical_manifest=manifest)["decision"] == "FAIL"

    # trusted_evidence_store alias-consistency on EnSC (matching id & sha -> PASS; differing -> FAIL!)
    cur_rec = wl["current_assay_evidence_record"]
    dual_ensc_ok = {**store, cur_rec["archive_sha256"]: copy.deepcopy(cur_rec)}
    assert v49.evaluate_gate35_ensc_p19_singlepass(wl, trusted_evidence_store=dual_ensc_ok, canonical_manifest=manifest)["decision"] == "PASS"
    cur_bad_alias = copy.deepcopy(cur_rec)
    cur_bad_alias["teratoma_events"] = 1
    dual_ensc_conflict = {**store, cur_rec["archive_sha256"]: cur_bad_alias}
    out_ensc_alias = v49.evaluate_gate35_ensc_p19_singlepass(wl, trusted_evidence_store=dual_ensc_conflict, canonical_manifest=manifest)
    assert out_ensc_alias["decision"] == "FAIL" and "ALIAS_CONFLICT" in out_ensc_alias["reason"]

    # 4. MANDATORY VERIFIED CANONICAL MANIFEST CONTEXT (Audit F1 C4):
    res_noman = v49.evaluate_gate35_ensc_p19_singlepass(wl, trusted_evidence_store=store)
    assert res_noman["decision"] == "FAIL" and res_noman["promotion_authorized"] is False
    assert "CANONICAL_MANIFEST_CONTEXT_REQUIRED" in res_noman["reason"]

    # 5. SINGLE VERSIONED ENSC_TERMINAL_REAGENT_REGISTRY_V2 (Round-5: SU6656 allowed, ZnT8-inhibitor-CP1 HOLD):
    # a) ALL 15 canonical ALK5/TGFBR1 inhibitors MUST FAIL!
    all_prohibited_alk5i = (
        "A83-01", "SB-431542", "SB-505124", "RepSox", "LY364947", "GW788388",
        "Galunisertib", "LY2157299", "Vactosertib", "TEW-7197", "PF-06952229",
        "ALK5i-II", "SD-208", "EW-7197", "IN-1130",
    )
    for alk5 in all_prohibited_alk5i:
        out = v49.evaluate_gate35_ensc_p19_singlepass(
            {**wl, "terminal_maturation_small_molecules": ["WY14643", "T3", alk5]},
            trusted_evidence_store=store,
            canonical_manifest=manifest,
        )
        assert out["decision"] == "FAIL" and "ALK5I" in out["reason"], f"Failed to reject {alk5}: {out}"

    # b) Generic unidentifiable class labels MUST FAIL; unlisted labels ('AMPK activator', 'ZnT8-inhibitor-CP1') MUST HOLD!
    for generic_lbl in ("PKM1 activator", "ZnT-inhibitor", "small molecule", "kinase inhibitor", "ALK inhibitor", "maturation factor"):
        out_gen = v49.evaluate_gate35_ensc_p19_singlepass(
            {**wl, "terminal_maturation_small_molecules": ["WY14643", generic_lbl]},
            trusted_evidence_store=store,
            canonical_manifest=manifest,
        )
        assert out_gen["decision"] == "FAIL" and "GENERIC_UNIDENTIFIABLE_REAGENT_CLASS_LABEL" in out_gen["reason"], f"Failed to reject generic {generic_lbl}: {out_gen}"
    for hold_lbl in ("AMPK activator", "ZnT8-inhibitor-CP1", "UNREGISTERED-COMPOUND-Z99"):
        wl_hl, store_hl = _make_wetlab_ensc_and_store(v49, term_reagents=["WY14643", hold_lbl])
        out_hl = v49.evaluate_gate35_ensc_p19_singlepass(wl_hl, trusted_evidence_store=store_hl, canonical_manifest=manifest)
        assert out_hl["decision"] == "HOLD" and out_hl["promotion_authorized"] is False, f"Expected HOLD for {hold_lbl}: {out_hl}"

    # c) ALL protocol-listed concrete allowed reagents (incl. SU6656 [GEO GSM8880337], Betacellulin, Nicotinamide,
    # DEC1-entrainer, T3, LDN-193189, Sant-1, XXi, ISX9, TEPP-46, TPEN, WY14643) MUST PASS when archived!
    concrete_allowed = [
        "Betacellulin", "Nicotinamide", "DEC1-entrainer", "T3", "LDN-193189",
        "Sant-1", "XXi", "ISX9", "TEPP-46", "SU6656", "TPEN", "WY14643",
    ]
    wl_all, store_all = _make_wetlab_ensc_and_store(v49, term_reagents=concrete_allowed)
    out_all_allowed = v49.evaluate_gate35_ensc_p19_singlepass(wl_all, trusted_evidence_store=store_all, canonical_manifest=manifest)
    assert out_all_allowed["decision"] == "PASS" and out_all_allowed["promotion_authorized"] is True, out_all_allowed

    # d) Blank / whitespace token MUST FAIL!
    for blank_tok in ("", "   "):
        out_b = v49.evaluate_gate35_ensc_p19_singlepass(
            {**wl, "terminal_maturation_small_molecules": ["WY14643", blank_tok]},
            trusted_evidence_store=store,
            canonical_manifest=manifest,
        )
        assert out_b["decision"] == "FAIL" and "BLANK" in out_b["reason"]

    # 5b. ROUND-5 CURRENT_ASSAY_EVIDENCE_RECORD (GATE-35-ENSC) & GENOMIC_QC TERMINAL-EXPOSURE RECONCILIATION:
    for bad_cur in (
        {"teratoma_events": 1},
        {"tumor_challenge_dose_cells": 5_000_000},
        {"mcb_plus_wcb_pds": 56.0},
        {"mcb_plus_wcb_passage": 21.0},
        {"pulse1_si": 1.5},
        {"pulse2_si": 1.5},
        {"entpd3_mature_beta_pct": 40.0},
        {"stage7_ins_nkx61_beta_pct": 80.0, "stage7_monohormonal_gcg_cpep_neg_alpha_pct": 30.0},
        {"terminal_reagents": ["T3", "A83-01"]},
        {"terminal_reagents": ["T3"]},  # mismatches parent concrete reagent set!
    ):
        wl_bc, store_bc = _make_wetlab_ensc_and_store(v49, extra_cur_fields=bad_cur)
        out_bc = v49.evaluate_gate35_ensc_p19_singlepass(wl_bc, trusted_evidence_store=store_bc, canonical_manifest=manifest)
        assert out_bc["decision"] == "FAIL" and out_bc["promotion_authorized"] is False, f"Failed to reject bad current_assay {bad_cur}: {out_bc}"

    # Conflicting terminal-exposure metadata in genomic_qc_record MUST FAIL!
    for bad_gqc_term in (
        {"terminal_alk5i_class_exposed": True},
        {"terminal_reagents": ["T3", "A83-01"]},
        {"terminal_reagents": ["T3"]},
    ):
        wl_gt, store_gt = _make_wetlab_ensc_and_store(v49, extra_gqc_fields=bad_gqc_term)
        out_gt = v49.evaluate_gate35_ensc_p19_singlepass(wl_gt, trusted_evidence_store=store_gt, canonical_manifest=manifest)
        assert out_gt["decision"] == "FAIL" and out_gt["promotion_authorized"] is False, f"Failed to reject conflicting genomic_qc {bad_gqc_term}: {out_gt}"

    # 6. Unified GATE-5 verification + host strain + challenge dose + pulses + lineage sum + trusted store!
    bad_g5_source = v49.make_signed_evidence_record({
        **{k: v for k, v in wl["gate5_oq012_record"].items() if k != "archive_sha256"},
        "gate_source": "GATE-5-OQ012",  # deprecated Round-3 label MUST FAIL!
    })
    store_bad_g5 = {**store, bad_g5_source["record_id"]: copy.deepcopy(bad_g5_source)}
    res_bad_g5_src = v49.evaluate_gate35_ensc_p19_singlepass(
        {**wl, "gate5_oq012_record": bad_g5_source},
        trusted_evidence_store=store_bad_g5,
        canonical_manifest=manifest,
    )
    assert res_bad_g5_src["decision"] == "FAIL" and "GATE_SOURCE" in res_bad_g5_src["reason"]

    adverse_cases = [
        {"tumor_host_strain": "C57BL/6"},
        {"tumor_host_strain": "NSG"},
        {"tumor_challenge_dose_cells": 0},
        {"tumor_challenge_dose_cells": 1},
        {"tumor_challenge_dose_cells": 9_999_999},
        {"functional_maturation_record": {**wl["functional_maturation_record"], "pulse1_si": 1.6, "pulse2_si": 3.5, "dynamic_gsis_si": 3.1}},
        {"functional_maturation_record": {**wl["functional_maturation_record"], "pulse1_si": 5.0, "pulse2_si": 1.4, "dynamic_gsis_si": 3.2}},
        {"functional_maturation_record": {**wl["functional_maturation_record"], "entpd3_mature_beta_pct": 45.0}},
        {"functional_maturation_record": {**wl["functional_maturation_record"], "stage7_ins_nkx61_beta_pct": 100.0, "stage7_monohormonal_gcg_cpep_neg_alpha_pct": 100.0, "stage7_sst_delta_pct": 0.0, "stage7_tph1_sc_ec_pct": 8.0}},
        {"functional_maturation_record": {**wl["functional_maturation_record"], "stage7_ins_nkx61_beta_pct": 62.0, "stage7_monohormonal_gcg_cpep_neg_alpha_pct": 25.0, "stage7_sst_delta_pct": 10.0, "stage7_tph1_sc_ec_pct": 5.0}},
        {"seedline_source": "PBMC"},
        {"terminal_alk5i_class_exposed": True},
        {"editing_passes": 2},
        {"mcb_plus_wcb_passage": 20.01},
        {"mcb_plus_wcb_pds": 55.01},
        {"dual_failsafe_record": True},
        {"gate0v_5lineage_record": True},
        {"gate5_oq012_record": {**wl["gate5_oq012_record"], "oq012_clonogenic_regrowth_pass": False}},
        {"genomic_qc_record": {**wl["genomic_qc_record"], "cast_seq_translocations": 1}},
        {"dual_failsafe_record": {**wl["dual_failsafe_record"], "archive_sha256": "0" * 64}},
        {"dual_failsafe_record": {**wl["dual_failsafe_record"], "lot_id": "CROSS_LOT_MISMATCH"}},
        {"dual_failsafe_record": {**wl["dual_failsafe_record"], "product_id": "ISLET1_DESIGN_Y_V3"}},
        {"construct_manifest_sha256": v49.EXPECTED_CANONICAL_MANIFEST_SHA256},
    ]
    for mut in adverse_cases:
        out = v49.evaluate_gate35_ensc_p19_singlepass({**wl, **mut}, trusted_evidence_store=store, canonical_manifest=manifest)
        assert out["decision"] == "FAIL" and out["promotion_authorized"] is False, f"Expected FAIL for {mut}, got {out}"

    # Missing trusted_evidence_store on wet-lab or missing upstream / current-assay records -> HOLD
    assert v49.evaluate_gate35_ensc_p19_singlepass(wl, canonical_manifest=manifest)["decision"] == "HOLD"
    for req_k in (
        "dual_failsafe_record", "gate0v_5lineage_record", "gate5_oq012_record",
        "genomic_qc_record", "current_assay_evidence_record", "functional_maturation_record",
    ):
        out = v49.evaluate_gate35_ensc_p19_singlepass({k: v for k, v in wl.items() if k != req_k}, trusted_evidence_store=store, canonical_manifest=manifest)
        assert out["decision"] == "HOLD", f"Expected HOLD when missing {req_k}, got {out}"


def test_13_gate35_gins_archived_study_binding_mandatory_manifest_and_zero_wave6_credit() -> None:
    v49 = _load_verifier()
    manifest = json.loads(SHARED_MANIFEST_PATH.read_text(encoding="utf-8"))

    # 1. Synthetic isolation
    syn = v49._sample_valid_gins_fixture()
    res_syn = v49.evaluate_gate35_gins_oq018_reserve(syn, canonical_manifest=manifest)
    assert res_syn["decision"] == "SYNTHETIC_SELF_TEST_PASS"
    assert res_syn["promotion_authorized"] is False
    assert res_syn["wave7_promotion_eligible"] is False
    assert res_syn["active_wave6_credit_pp"] == 0.0

    # 2. Authenticated wet-lab + valid store + verified manifest -> PASS_ELIGIBLE_FOR_WAVE7_PROMOTION
    # (Wave-6 promotion_authorized ALWAYS False and active_wave6_credit_pp ALWAYS 0.0!)
    wl, store = _make_wetlab_gins_and_store(v49)
    res_wl = v49.evaluate_gate35_gins_oq018_reserve(wl, trusted_evidence_store=store, canonical_manifest=manifest)
    assert res_wl["decision"] == "PASS_ELIGIBLE_FOR_WAVE7_PROMOTION"
    assert res_wl["authority_scope"] == "WAVE7_RESERVE_ONLY"
    assert res_wl["promotion_authorized"] is False
    assert res_wl["wave7_promotion_eligible"] is True
    assert res_wl["active_wave6_credit_pp"] == 0.0

    # 3. MANDATORY VERIFIED CANONICAL MANIFEST CONTEXT (Audit F1 C4):
    res_noman = v49.evaluate_gate35_gins_oq018_reserve(wl, trusted_evidence_store=store)
    assert res_noman["decision"] == "FAIL"
    assert res_noman["wave7_promotion_eligible"] is False
    assert res_noman["promotion_authorized"] is False
    assert "CANONICAL_MANIFEST_CONTEXT_REQUIRED" in res_noman["reason"]

    # 4. ROUND-5 ARCHIVED GINS DURABILITY / SURVIVAL / VCN / PROCESS / STUDY BINDING:
    # Mismatched study_id, vcn_assay_id, non-integration, VCN, process_class, mouse_durability_days (60d),
    # nhp_durability_days (30d), NHP durability count, polyclonal donor count, OR polyclonal_donor_survival_pct (0%)
    # INSIDE archived study_evidence_record MUST FAIL / withhold Wave-7 eligibility!
    for arch_override, expected_token in (
        ({"study_id": "OTHER_GINS_STUDY_999"}, "STUDY_ID"),
        ({"non_integrating_platform_verified": False}, "NON_INTEGRATING"),
        ({"vector_copy_number_per_cell": 0.05}, "VCN"),
        ({"process_class": "LENTIVIRAL_INTEGRATING"}, "PROCESS_CLASS"),
        ({"vcn_assay_id": "DIFFERENT_VCN_ASSAY"}, "VCN_ASSAY_ID"),
        ({"mouse_durability_days": 60.0}, "MOUSE_DURABILITY"),
        ({"nhp_durability_days": 30.0}, "NHP_DURABILITY"),
        ({"nhp_durability_pass_count": 2}, "NHP"),
        ({"polyclonal_donor_count": 4}, "DONOR"),
        ({"polyclonal_donor_survival_pct": 0.0}, "SURVIVAL"),
    ):
        bad_arch = v49.make_signed_evidence_record({
            **{k: v for k, v in wl["study_evidence_record"].items() if k != "archive_sha256"},
            **arch_override,
        })
        bad_store = {bad_arch["record_id"]: copy.deepcopy(bad_arch)}
        out = v49.evaluate_gate35_gins_oq018_reserve(
            {**wl, "study_evidence_record": bad_arch},
            trusted_evidence_store=bad_store,
            canonical_manifest=manifest,
        )
        assert out["decision"] == "FAIL" and out["wave7_promotion_eligible"] is False and out["promotion_authorized"] is False
        assert expected_token in out["reason"], f"Expected {expected_token} for {arch_override}, got {out}"

    # 5. Parent payload adverse cases + affirmative non-integration + 25-30% alpha checks
    for mut in (
        {"product_id": "ISLET1_ARM_Z_ENSC_V090"},
        {"study_record_ref": "WRONG_PARENT_STUDY"},
        {"non_integrating_platform_verified": False},
        {"vector_copy_number_per_cell": 0.05},
        {"process_class": "LENTIVIRAL_INTEGRATING"},
        {"durability_study_lot_id": "OTHER_LOT"},
        {"polyclonal_donor_study_lot_id": "OTHER_LOT"},
        {"alpha_coagg_monohormonal_gcg_pct": 20.0},
        {"integrating_lentivirus_used": True},
        {"tamoxifen_inducible_fusion_used": True},
        {"liraglutide_free_perifusion": False},
        {"mouse_durability_days": 100.0},
        {"nhp_n_durable": 2},
        {"polyclonal_t1d_pbmc_donors_n": 4},
        {"study_evidence_record": {**wl["study_evidence_record"], "archive_sha256": "0" * 64}},
        {"construct_manifest_sha256": v49.EXPECTED_CANONICAL_MANIFEST_SHA256},
    ):
        out = v49.evaluate_gate35_gins_oq018_reserve({**wl, **mut}, trusted_evidence_store=store, canonical_manifest=manifest)
        assert out["decision"] == "FAIL" and out["promotion_authorized"] is False and out["wave7_promotion_eligible"] is False, f"Expected FAIL for {mut}, got {out}"

    for req_k in ("study_record_ref", "vcn_assay_id", "non_integrating_platform_verified", "vector_copy_number_per_cell", "process_class", "alpha_coagg_monohormonal_gcg_pct", "study_evidence_record"):
        out = v49.evaluate_gate35_gins_oq018_reserve({k: v for k, v in wl.items() if k != req_k}, trusted_evidence_store=store, canonical_manifest=manifest)
        assert out["decision"] == "HOLD", f"Expected HOLD when missing {req_k}, got {out}"


def test_14_malformed_input_guards_top_level_nondict_nonhashable_and_huge_ints_no_crashes() -> None:
    """Audit F14 + R2-18: Top-level non-dict inputs, non-hashable objects in string/ID fields, and 10**400 ints
    MUST return structured FAIL dicts across ALL 4 Gate 35 evaluators with ZERO uncaught exceptions!
    """
    v49 = _load_verifier()
    huge = 10**400

    # Top-level non-dict guard across ALL 4 evaluators (Audit F14):
    for fn in (
        v49.evaluate_gate35_sort_gp2,
        v49.evaluate_gate35_sort_itga1_ridge,
        v49.evaluate_gate35_ensc_p19_singlepass,
        v49.evaluate_gate35_gins_oq018_reserve,
    ):
        for bad_top in ([], "not_a_dict", 123, None, True):
            out = fn(bad_top)
            assert isinstance(out, dict)
            assert out["verdict"] == "FAIL" and out["decision"] == "FAIL"
            assert out["promotion_authorized"] is False
            assert out["failures"] == ["INVALID_TOP_LEVEL_PAYLOAD_MUST_BE_DICT"]

    gp2_base = v49._sample_valid_gp2_fixture()
    for bad in (
        {"product_id": {"unhashable": 1}},
        {"starting_cell_origin": ["list_origin"]},
        {"evidence_tier": {"bad": True}},
        {"input_gp2_pos_pct": huge},
        {"input_total_loaded_cells": huge},
        {"teratoma_n": huge},
        {"challenge_dose_cells": huge},
        {"kd_gp2_nM": huge},
    ):
        out = v49.evaluate_gate35_sort_gp2({**gp2_base, **bad})
        assert isinstance(out, dict) and out["decision"] == "FAIL" and out["promotion_authorized"] is False

    it_base = v49._sample_valid_itga1_fixture()
    for bad in (
        {"product_id": ["bad_list"]},
        {"targeted_residues": [{"bad": 1}, "K292"]},
        {"live_cell_ec50_itga1_target_nm": huge},
        {"live_cell_ec50_itga2_offtarget_nm": huge},
        {"entpd3_mature_beta_pct": huge},
    ):
        out = v49.evaluate_gate35_sort_itga1_ridge({**it_base, **bad})
        assert isinstance(out, dict) and out["decision"] == "FAIL" and out["promotion_authorized"] is False

    en_base = v49._sample_valid_ensc_fixture()
    for bad in (
        {"product_id": {"bad": 1}},
        {"seedline_source": ["bad"]},
        {"terminal_maturation_small_molecules": [{"bad_mol": 1}]},
        {"tumor_challenge_dose_cells": huge},
        {"mcb_plus_wcb_pds": huge},
        {"functional_maturation_record": {**en_base["functional_maturation_record"], "pulse1_si": huge}},
    ):
        out = v49.evaluate_gate35_ensc_p19_singlepass({**en_base, **bad})
        assert isinstance(out, dict) and out["decision"] == "FAIL" and out["promotion_authorized"] is False

    gi_base = v49._sample_valid_gins_fixture()
    for bad in (
        {"product_id": {"bad": 1}},
        {"process_class": ["bad"]},
        {"vector_copy_number_per_cell": huge},
        {"mouse_durability_days": huge},
        {"polyclonal_t1d_pbmc_donors_n": huge},
    ):
        out = v49.evaluate_gate35_gins_oq018_reserve({**gi_base, **bad})
        assert isinstance(out, dict) and out["decision"] == "FAIL" and out["promotion_authorized"] is False


def test_15_side_contract_gy036_protocol_draft_source_bound_20_pubmed_quotes_and_hygiene() -> None:
    v49 = _load_verifier()
    assert SIDE_CONTRACT_PATH.is_file() and PROTOCOL_DOC_PATH.is_file() and GY036_PATH.is_file()
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    rec = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    gy = json.loads(GY036_PATH.read_text(encoding="utf-8"))

    assert sc["contribution_id"] == "IIP-0058" and sc["decision_id"] == "DEC-139"
    assert sc["gate_id"] == "GATE-37" and sc["graveyard_id"] == "GY-036"
    assert sc["strict_wave6_invariants"]["h1_allo_locked_pct"] == 88.0
    assert sc["canonical_external_pins"]["wave6_canonical_arm_manifest_sha256"] == v49.EXPECTED_CANONICAL_MANIFEST_SHA256
    assert sc["canonical_external_pins"]["wave6_canonical_arm_manifest_canon_sha256"] == v49.EXPECTED_CANONICAL_MANIFEST_CANON_SHA256
    assert sc["canonical_external_pins"]["wave6_master_contract_sha256"] == v49.EXPECTED_MASTER_CONTRACT_SHA256
    assert sc["canonical_external_pins"]["wave6_master_contract_file_sha256"] == v49.EXPECTED_MASTER_CONTRACT_FILE_SHA256
    assert sc["arm_z_ensc_and_gins_contract"]["arm_z_ensc_lead"]["mandatory_rt1_engineering_gates"]["ensc_terminal_reagent_registry_v2"] == v49.ENSC_TERMINAL_REAGENT_REGISTRY_V2
    assert sc["canonical_wave6_master_portfolio_targets"]["Wave6_6Arm_Central_EnSC_H1_88_LOCKED"]["modular_pct"] == (
        rec["master_wave6_2p20_2p24_portfolio_crosswalk"]["reachable_scenarios"]["Wave6_6Arm_Central_EnSC_H1_88_LOCKED"]["modular_pct"]
    )
    assert gy["graveyard_card_id"] == "GY-036" and gy["severity_level"] == "BLOCK" and len(gy["pmids"]) >= 15

    # Verify unmapped ZnT8-inhibitor-CP1 and public hygiene across ALL public deliverables BEFORE private draft skip!
    for no_cp1_path in (RECEIPT_PATH, SIDE_CONTRACT_PATH, PROTOCOL_DOC_PATH, GY036_PATH):
        assert "ZnT8-inhibitor-CP1" not in no_cp1_path.read_text(encoding="utf-8"), f"Unmapped ZnT8-inhibitor-CP1 found in {no_cp1_path.name}"
    assert "SU6656" in v49.ENSC_TERMINAL_REAGENT_REGISTRY_V2["allowed_concrete_reagents"]
    assert "ZnT8-inhibitor-CP1" not in v49.ENSC_TERMINAL_REAGENT_REGISTRY_V2["allowed_concrete_reagents"]

    forbidden_tmp = "".join(("/", "tmp", "/"))
    forbidden_lipid = "".join(("cer", "amide"))
    for p in (VERIFIER_PATH, RECEIPT_PATH, SIDE_CONTRACT_PATH, PROTOCOL_DOC_PATH, GY036_PATH, Path(__file__)):
        body = p.read_text(encoding="utf-8")
        v49.assert_public_hygiene_clean(body, p.name)
        assert forbidden_tmp not in body, f"Forbidden temp path literal in {p.name}"
        assert forbidden_lipid not in body.lower(), f"Forbidden unverified claim token in {p.name}"

    if (ROOT / ".openislet_public_bundle").is_file():
        pytest.skip("Public contract/protocol/graveyard/hygiene checks passed; private Wave-6 draft dossier and PubMed abstract fixture are excluded from .openislet_public_bundle.")

    assert DRAFT_PATH.is_file() and PUBMED_FIXTURE_PATH.is_file()
    # Draft template, length, max line, URL, email/phone checks
    txt = DRAFT_PATH.read_text(encoding="utf-8")
    lines = txt.splitlines()
    assert 16000 <= len(txt) <= 24000
    assert max(len(l) for l in lines) <= 1800
    assert len([l for l in lines if l.startswith("# ") and not l.startswith("## ")]) == 1
    assert [l[3:].strip() for l in lines if l.startswith("## ") and not l.startswith("### ")] == [
        "Evidence", "What I propose changing", "How this could be wrong", "Cheapest way to check it", "AI tools used"
    ]
    pre = "\n".join(lines[: lines.index("## Evidence")])
    for fld in ("**Type:**", "**Claim in one sentence:**", "**In plain English:**", "**Affects test:**", "**Affects design:**"):
        assert fld in pre
    assert "released-product 24-state scenario average over stated Stage-0 qualification priors" in txt
    assert "drives undesirable" not in txt.lower()
    # Round-5 exact draft probability, weight, Ceiling, FORWARD A H1, Lin PKM1 vs TEPP-46, & Wang SU6656 disclosures:
    for req_draft_tok in (
        "59.2944%",
        "6.75%",
        "22.50%",
        "71.7864%",
        "1.35%",
        "8.3134 pp",
        "63.4731%",
        "Independent-Block Product of Hurdle Caps",
        "H1 88%->90%",
        "PKM1 overexpression",
        "TEPP-46",
        "GSM8880337",
        "SU6656",
    ):
        assert req_draft_tok in txt, f"Draft missing required Round-5 disclosure: {req_draft_tok!r}"
    assert "ZnT8-inhibitor-CP1" not in txt, f"Unmapped ZnT8-inhibitor-CP1 found in {DRAFT_PATH.name}"

    allowed_hosts = {
        "doi.org", "pubmed.ncbi.nlm.nih.gov", "ncbi.nlm.nih.gov", "europepmc.org",
        "biorxiv.org", "medrxiv.org", "arxiv.org", "openislet.org",
        "clinicaltrials.gov", "rcsb.org", "".join(("alpha", "fold", ".ebi.ac.uk")),
    }
    for u in re.findall(r"https?://[^\s<>()\[\]\"'`]+", txt):
        host = (urlparse(u.rstrip(".,;:)")).hostname or "").lower().removeprefix("www.")
        assert any(host == a or host.endswith("." + a) for a in allowed_hosts), f"Disallowed URL host: {host}"
    assert not any("@" in w and "." in w.split("@")[-1] for w in txt.split())
    assert not re.findall(r"\b\d{3}[-.]\d{3}[-.]\d{4}\b", txt)

    # FULL SOURCE-BOUND PER-SPAN PUBMED QUOTE VERIFICATION ACROSS ALL 20 QUOTES:
    pubmed_list = json.loads(PUBMED_FIXTURE_PATH.read_text(encoding="utf-8"))
    pubmed_by_id = {str(r["pmid"]): r for r in pubmed_list}
    if SHARED_PUBMED_CACHE_PATH.is_file():
        shared_cache = json.loads(SHARED_PUBMED_CACHE_PATH.read_text(encoding="utf-8"))
        shared_by_id = {str(r["pmid"]): r for r in shared_cache}
        for pmid, rec_p in pubmed_by_id.items():
            if pmid in shared_by_id and shared_by_id[pmid].get("abstract"):
                assert re.sub(r"\s+", " ", rec_p["abstract"]).strip() == re.sub(r"\s+", " ", shared_by_id[pmid]["abstract"]).strip()

    norm_ws = lambda s: re.sub(r"\s+", " ", s).strip()
    ev_lines = txt[txt.index("## Evidence") : txt.index("## What I propose changing")].splitlines()
    verified_quotes = 0
    for line in ev_lines:
        clean_line = re.sub(r"`[^`]*`", "", line)
        for m in re.finditer(r'"([^"]{35,})"', clean_line):
            q = m.group(1)
            prefix = clean_line[: m.start()]
            pmids = re.findall(r"PMID\s*(\d{7,8})", prefix)
            assert pmids, f"Quote lacks immediately preceding PMID on same line: {q[:60]}"
            pmid = pmids[-1]
            assert pmid in pubmed_by_id, f"PMID {pmid} missing from verified offline PubMed fixture"
            abst = norm_ws(pubmed_by_id[pmid].get("abstract") or "")
            assert norm_ws(q) in abst, f"Verbatim quote mismatch for PMID {pmid}: {q[:80]}"
            verified_quotes += 1
    assert verified_quotes == 20, f"Expected all 20 verbatim source-bound PubMed quotes verified, got {verified_quotes}"

    all_cited_pmids = set(re.findall(r"PMID\s*[: ]?\s*(\d{7,8})", txt)) | set(gy["pmids"])
    assert all_cited_pmids.issubset(set(pubmed_by_id.keys())), f"Uncached PMIDs: {all_cited_pmids - set(pubmed_by_id.keys())}"

    # Public hygiene, zero temp-path leaks, and zero unverified lipid-hallucination claims across private draft + PubMed fixture
    for p in (DRAFT_PATH, PUBMED_FIXTURE_PATH):
        body = p.read_text(encoding="utf-8")
        v49.assert_public_hygiene_clean(body, p.name)
        assert forbidden_tmp not in body, f"Forbidden temp path literal in {p.name}"
        assert forbidden_lipid not in body.lower(), f"Forbidden unverified claim token in {p.name}"


def test_16_sol_r603_itga1_ensc_gins_complete_archive_derived_authority_zero_caller_leaks() -> None:
    """Audit R6-03 (P0): Require and derive ALL governing ITGA1, EnSC, and GINS release measurements strictly
    from authenticated current archives; reject EVERY archive contradiction or caller mismatch -> FAIL
    (bank_qualified=False, promotion_authorized=False), and HOLD any missing required archived field.
    """
    v49 = _load_verifier()
    manifest = json.loads(SHARED_MANIFEST_PATH.read_text(encoding="utf-8"))

    # 1. ITGA1: ALL 23 required archived governing fields + ENTPD3 contradicted individually in matched verified archive!
    itga1_contradictions: list[tuple[str, dict[str, Any]]] = [
        ("binder_id", {"binder_id": "CONTRADICTORY_BINDER_Z"}),
        ("assay_lot_id", {"assay_lot_id": "WRONG_ASSAY_LOT"}),
        ("epitope_contact_residues_midas", {"epitope_contact_residues": ["K292", "Q295", "D296", "D151"]}),
        ("epitope_contact_residues_excised", {"epitope_contact_residues": ["K292", "Q295", "D296", "E333"]}),
        ("binder_valency", {"binder_valency": "MULTIVALENT_BEAD"}),
        ("capture_temp_C", {"capture_temp_C": 37.0}),
        ("kd_itga1_nM", {"kd_itga1_nM": 25.0}),
        ("spr_selectivity_vs_itga2_fold", {"spr_selectivity_vs_itga2_fold": 10.0}),
        ("spr_selectivity_vs_itga10_fold", {"spr_selectivity_vs_itga10_fold": 15.0}),
        ("spr_selectivity_vs_itga11_fold", {"spr_selectivity_vs_itga11_fold": 20.0}),
        ("live_cell_ec50_itga1_target_nm", {"live_cell_ec50_itga1_target_nm": 100.0}),
        ("live_cell_ec50_itga2_offtarget_nm", {"live_cell_ec50_itga2_offtarget_nm": 5.0}),
        ("collagen_midas_inhibition_pct", {"collagen_midas_inhibition_pct": 45.0}),
        ("isx9_nkx61_retention_pct", {"isx9_nkx61_retention_pct": 40.0}),
        ("pcamkii_retention_pct", {"pcamkii_retention_pct": 50.0}),
        ("pfak_y397_fold_vs_vehicle", {"pfak_y397_fold_vs_vehicle": 2.5}),
        ("psrc_fold_vs_vehicle", {"psrc_fold_vs_vehicle": 2.8}),
        ("integrin_internalization_pct", {"integrin_internalization_pct": 35.0}),
        ("residual_ligand_ng_per_1e6", {"residual_ligand_ng_per_1e6": 5.0}),
        ("post_sort_tph1_sc_ec_pct", {"post_sort_tph1_sc_ec_pct": 18.0}),
        ("alpha_cell_respike_pct", {"alpha_cell_respike_pct": 10.0}),
        ("oq018_low_glucose_1mM_glucagon_fold", {"oq018_low_glucose_1mM_glucagon_fold": 0.9}),
        ("oq018_glucagon_auc_l95", {"oq018_glucagon_auc_l95": 0.45}),
        ("common_denom_eta_sort_pct", {"common_denom_eta_sort_pct": 25.0}),
        ("entpd3_mature_beta_pct", {"entpd3_mature_beta_pct": 15.0}),
        # Passing-but-conflicting caller vs archive value (> 1e-12) MUST also FAIL!
        ("passing_but_conflicting_kd", {"kd_itga1_nM": 4.6}),
    ]
    for label, arch_mut in itga1_contradictions:
        wl, store = _make_wetlab_itga1_and_store(v49, extra_rec_fields=arch_mut)
        out = v49.evaluate_gate35_sort_itga1_ridge(wl, trusted_evidence_store=store, canonical_manifest=manifest)
        assert out["decision"] == "FAIL", f"ITGA1 archive contradiction {label} did not FAIL: {out}"
        assert out["bank_qualified"] is False and out["promotion_authorized"] is False
        assert isinstance(json.dumps(out, allow_nan=False), str)

    # Dropping EVERY required archived ITGA1 field individually -> HOLD (bank_qualified=False, promotion_authorized=False)!
    assert len(v49.ITGA1_ARCHIVE_REQUIRED_RELEASE_FIELDS) == 23
    for missing_k in v49.ITGA1_ARCHIVE_REQUIRED_RELEASE_FIELDS:
        wl_m, store_m = _make_wetlab_itga1_and_store(v49, drop_rec_fields=(missing_k,))
        out_m = v49.evaluate_gate35_sort_itga1_ridge(wl_m, trusted_evidence_store=store_m, canonical_manifest=manifest)
        assert out_m["decision"] == "HOLD", f"ITGA1 missing archived {missing_k} expected HOLD, got {out_m}"
        assert out_m["bank_qualified"] is False and out_m["promotion_authorized"] is False

    # 2. EnSC: Zero caller-only leaks — ALL 25 required archived fields (incl. per_animal_teratoma_outcomes) in GATE-35-ENSC checked & missing -> HOLD!
    assert len(v49.ENSC_ARCHIVE_REQUIRED_RELEASE_FIELDS) == 25
    for ensc_mut in (
        {"seedline_source": "PBMC"},
        {"baseline_bcor_or_cosmic_tier1_mutations": 1},
        {"perifusion_mode": "STATIC_SINGLE_PULSE"},
        {"terminal_alk5i_class_exposed": True},
        {"editing_passes": 2},
        {"tumor_host_strain": "NSG"},
        {"stepdown_shutoff_t90_min": 5.0},
        {"oq018_low_glucose_1mM_glucagon_fold": 1.1},
        {"oq018_glucagon_auc_l95": 0.60},
    ):
        wl_e, store_e = _make_wetlab_ensc_and_store(v49, extra_cur_fields=ensc_mut)
        out_e = v49.evaluate_gate35_ensc_p19_singlepass(wl_e, trusted_evidence_store=store_e, canonical_manifest=manifest)
        assert out_e["decision"] == "FAIL" and out_e["bank_qualified"] is False and out_e["promotion_authorized"] is False, (
            f"EnSC archive contradiction {ensc_mut} did not FAIL: {out_e}"
        )
    for missing_ek in v49.ENSC_ARCHIVE_REQUIRED_RELEASE_FIELDS:
        wl_em, store_em = _make_wetlab_ensc_and_store(v49, drop_cur_fields=(missing_ek,))
        out_em = v49.evaluate_gate35_ensc_p19_singlepass(wl_em, trusted_evidence_store=store_em, canonical_manifest=manifest)
        assert out_em["decision"] == "HOLD", f"EnSC missing archived {missing_ek} expected HOLD, got {out_em}"
        assert out_em["bank_qualified"] is False and out_em["promotion_authorized"] is False

    # 3. GINS: Zero caller-only leaks — ALL 21 required archived fields in GATE-35-GINS checked & missing -> HOLD!
    assert len(v49.GINS_ARCHIVE_REQUIRED_RELEASE_FIELDS) == 21
    for gins_mut in (
        {"integrating_lentivirus_used": True},
        {"tamoxifen_inducible_fusion_used": True},
        {"liraglutide_free_perifusion": False},
        {"polyclonal_t1d_pbmc_hla_dq_verified": False},
        {"alpha_coagg_monohormonal_gcg_pct": 18.0},
        {"reaggregation_cluster_diameter_um": 250.0},
        {"oq018_low_glucose_1mM_glucagon_fold": 1.2},
        {"oq018_glucagon_auc_l95": 0.55},
        {"stepdown_shutoff_t90_min": 4.5},
        {"gastric_mucin_reversion_pct": 12.0},
        {"nhp_n_tested": 10},  # 3/10 durable != 10 tested -> incomplete durability + caller mismatch!
    ):
        wl_g, store_g = _make_wetlab_gins_and_store(v49, extra_rec_fields=gins_mut)
        out_g = v49.evaluate_gate35_gins_oq018_reserve(wl_g, trusted_evidence_store=store_g, canonical_manifest=manifest)
        assert out_g["decision"] == "FAIL" and out_g["wave7_promotion_eligible"] is False and out_g["promotion_authorized"] is False, (
            f"GINS archive contradiction {gins_mut} did not FAIL: {out_g}"
        )
    for missing_gk in v49.GINS_ARCHIVE_REQUIRED_RELEASE_FIELDS:
        wl_gm, store_gm = _make_wetlab_gins_and_store(v49, drop_rec_fields=(missing_gk,))
        out_gm = v49.evaluate_gate35_gins_oq018_reserve(wl_gm, trusted_evidence_store=store_gm, canonical_manifest=manifest)
        assert out_gm["decision"] == "HOLD", f"GINS missing archived {missing_gk} expected HOLD, got {out_gm}"
        assert out_gm["wave7_promotion_eligible"] is False and out_gm["promotion_authorized"] is False


def test_17_sol_r604_gp2_canonical_animal_id_normalization_whitespace_dedup_and_denominator() -> None:
    """Audit R6-04 (P0): 12 rows using whitespace variants of ONE animal ID MUST FAIL CLOSED with
    bank_qualified=False, promotion_authorized=False, distinct_animals=1, and U95=95.0% (NOT 22.0922%).
    """
    v49 = _load_verifier()
    manifest = json.loads(SHARED_MANIFEST_PATH.read_text(encoding="utf-8"))

    # 1. Exact Audit R6-04 attack: 12 whitespace variants of ONE canonical ID in BOTH caller & matched signed archive!
    ws_variants_12 = [
        "M01", " M01", "M01 ", "  M01", "M01  ", " M01 ",
        "\tM01", "M01\t", "\nM01", "M01\n", "\u00a0M01", "M01\u200b",
    ]
    base_wl, _ = _make_wetlab_gp2_and_store(v49)
    ws_exposures = [
        {**base_wl["per_animal_exposures"][i], "animal_id": ws_variants_12[i]}
        for i in range(12)
    ]
    wl_ws, store_ws = _make_wetlab_gp2_and_store(v49, archived_exposures=ws_exposures)
    wl_ws["per_animal_exposures"] = copy.deepcopy(ws_exposures)
    out_ws = v49.evaluate_gate35_sort_gp2(wl_ws, trusted_evidence_store=store_ws, canonical_manifest=manifest)
    assert out_ws["decision"] == "FAIL"
    assert out_ws["bank_qualified"] is False
    assert out_ws["intermediate_bank_qualified"] is False
    assert out_ws["promotion_authorized"] is False
    assert out_ws["verified_distinct_canonical_animals"] is None
    assert out_ws["unverified_archive_dedup_distinct_animals"] == 1
    assert out_ws["teratoma_onesided_95pct_u95_pct"] is None
    assert out_ws["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
    assert any("NONCANONICAL_ANIMAL_ID" in f for f in out_ws["failures"])
    assert any("DUPLICATE_ANIMAL_ID" in f for f in out_ws["failures"])
    assert any("DISTINCT_CANONICAL_ANIMALS_LT_12" in f for f in out_ws["failures"])

    # 2. Internal-space & case variants ("M01", "m01", "M 01", "M0 1", ...) also collapse to 1 distinct animal!
    mixed_variants_12 = [
        "M01", "m01", "M 01", "M0 1", "M 0 1", "m 01",
        " M01", "M01 ", "M  01", "M\t01", "M\r01", "m0 1",
    ]
    mix_exposures = [
        {**base_wl["per_animal_exposures"][i], "animal_id": mixed_variants_12[i]}
        for i in range(12)
    ]
    wl_mix, store_mix = _make_wetlab_gp2_and_store(v49, archived_exposures=mix_exposures)
    wl_mix["per_animal_exposures"] = copy.deepcopy(mix_exposures)
    out_mix = v49.evaluate_gate35_sort_gp2(wl_mix, trusted_evidence_store=store_mix, canonical_manifest=manifest)
    assert out_mix["decision"] == "FAIL"
    assert out_mix["bank_qualified"] is False and out_mix["promotion_authorized"] is False
    assert out_mix["verified_distinct_canonical_animals"] is None
    assert out_mix["unverified_archive_dedup_distinct_animals"] == 1
    assert out_mix["teratoma_onesided_95pct_u95_pct"] is None
    assert out_mix["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"

    # 3. Single whitespace duplicate reducing 12 rows to 11 distinct animals -> FAIL & withhold official U95 on internal archive conflict!
    dup11_exposures = copy.deepcopy(base_wl["per_animal_exposures"])
    dup11_exposures[11]["animal_id"] = " " + dup11_exposures[0]["animal_id"] + " "
    wl_d11, store_d11 = _make_wetlab_gp2_and_store(v49, archived_exposures=dup11_exposures)
    wl_d11["per_animal_exposures"] = copy.deepcopy(dup11_exposures)
    out_d11 = v49.evaluate_gate35_sort_gp2(wl_d11, trusted_evidence_store=store_d11, canonical_manifest=manifest)
    assert out_d11["decision"] == "FAIL" and out_d11["bank_qualified"] is False
    assert out_d11["verified_distinct_canonical_animals"] is None
    assert out_d11["unverified_archive_dedup_distinct_animals"] == 11
    assert out_d11["teratoma_onesided_95pct_u95_pct"] is None
    assert out_d11["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"

    # 4. Canonical ID deduplication also enforced on optional GINS donor IDs and EnSC animal IDs!
    ws_donors_8 = ["D01", " D01", "D01 ", "  D01", "\tD01", "D01\n", "d01", "D 01"]
    wl_gd, store_gd = _make_wetlab_gins_and_store(v49, extra_rec_fields={"polyclonal_donor_ids": ws_donors_8})
    wl_gd["polyclonal_donor_ids"] = list(ws_donors_8)
    out_gd = v49.evaluate_gate35_gins_oq018_reserve(wl_gd, trusted_evidence_store=store_gd, canonical_manifest=manifest)
    assert out_gd["decision"] == "FAIL" and out_gd["wave7_promotion_eligible"] is False

    ws_ensc_20 = [f"{' ' * (i % 4)}E01{' ' * (i // 4)}" for i in range(20)]
    wl_ea, store_ea = _make_wetlab_ensc_and_store(v49, extra_cur_fields={"animal_ids": ws_ensc_20})
    wl_ea["animal_ids"] = list(ws_ensc_20)
    out_ea = v49.evaluate_gate35_ensc_p19_singlepass(wl_ea, trusted_evidence_store=store_ea, canonical_manifest=manifest)
    assert out_ea["decision"] == "FAIL" and out_ea["promotion_authorized"] is False
    assert out_ea["teratoma_onesided_95pct_u95_pct"] is None
    assert out_ea["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
    assert out_ea["unverified_archive_dedup_distinct_animals"] == 1


def test_18_sol_r607_divide_before_scale_strict_json_zero_infinity_or_nan() -> None:
    """Audit R6-07 (P2): Divide BEFORE scaling by 100.0 and guard all diagnostic floats so large finite
    pairs never overflow to Infinity and json.dumps(res, allow_nan=False) ALWAYS succeeds.
    """
    v49 = _load_verifier()
    manifest = json.loads(SHARED_MANIFEST_PATH.read_text(encoding="utf-8"))

    # 1. Representable large finite GP2 GPI MFI pairs (1e307 scale): MUST divide before scaling -> exact finite %!
    wl_ok91, store_ok91 = _make_wetlab_gp2_and_store(
        v49,
        extra_rec_fields={"gpi_post_dissociation_mfi": 0.91e307, "gpi_baseline_mfi": 1.0e307},
    )
    wl_ok91["gpi_post_dissociation_mfi"] = 0.91e307
    wl_ok91["gpi_baseline_mfi"] = 1.0e307
    out_ok91 = v49.evaluate_gate35_sort_gp2(wl_ok91, trusted_evidence_store=store_ok91, canonical_manifest=manifest)
    assert out_ok91["decision"] == "PASS_GP2_INTERMEDIATE_BANK_QUALIFIED"
    assert out_ok91["computed_archived_gpi_retention_pct"] == pytest.approx(91.0, abs=1e-6)
    assert isinstance(json.dumps(out_ok91, allow_nan=False), str)

    # 2. Failing large finite GP2 GPI MFI pairs: 1e307/1e307 (mismatch vs 91%), 0.5e307/1e307 (50% shedding),
    # 1e308/1e-308 (impossible > baseline), and 1e-308/1e308 (0%) -> ALL strict JSON compliant with zero Infinity!
    for post_v, base_v, expected_pct in (
        (1.0e307, 1.0e307, 100.0),
        (0.5e307, 1.0e307, 50.0),
        (1.0e308, 1.0e-308, None),
        (1.0e-308, 1.0e308, 0.0),
    ):
        wl_big, store_big = _make_wetlab_gp2_and_store(
            v49,
            extra_rec_fields={"gpi_post_dissociation_mfi": post_v, "gpi_baseline_mfi": base_v},
        )
        wl_big["gpi_post_dissociation_mfi"] = post_v
        wl_big["gpi_baseline_mfi"] = base_v
        out_big = v49.evaluate_gate35_sort_gp2(wl_big, trusted_evidence_store=store_big, canonical_manifest=manifest)
        assert out_big["decision"] == "FAIL" and out_big["bank_qualified"] is False
        assert isinstance(json.dumps(out_big, allow_nan=False), str)
        if expected_pct is None:
            assert out_big["computed_archived_gpi_retention_pct"] is None
        else:
            assert out_big["computed_archived_gpi_retention_pct"] == pytest.approx(expected_pct, abs=1e-6)

    # 3. ITGA1 extreme finite EC50 ratio (1e308 / 1e-308 -> mathematical overflow) -> FAIL, None ratio, strict JSON OK!
    wl_it_inf, store_it_inf = _make_wetlab_itga1_and_store(
        v49,
        target_ec50_nm=1.0e-308,
        offtarget_ec50_nm=1.0e308,
    )
    out_it_inf = v49.evaluate_gate35_sort_itga1_ridge(wl_it_inf, trusted_evidence_store=store_it_inf, canonical_manifest=manifest)
    assert out_it_inf["decision"] == "FAIL" and out_it_inf["promotion_authorized"] is False
    assert out_it_inf["computed_live_cell_selectivity_ratio"] is None
    assert isinstance(json.dumps(out_it_inf, allow_nan=False), str)


def test_19_sol_r608_companion_contrary_comparator_rejection_and_opt_out_partial_scope(tmp_path: Path) -> None:
    """Audit R6-08 / R7-11 / R8-11 (P2): Validate comparator direction AND numeric threshold together across
    governed companion rules and explicitly expose opt-out mode as PARTIAL_STRUCTURED_ONLY_PROSE_UNVERIFIED.
    """
    v49 = _load_verifier()
    cw = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))["master_wave6_2p20_2p24_portfolio_crosswalk"]
    proto_txt = PROTOCOL_DOC_PATH.read_text(encoding="utf-8")

    # 1. Verify ZERO re.search calls inside run_integrated_artifact_cross_check AST!
    tree = ast.parse(VERIFIER_PATH.read_text(encoding="utf-8"))
    cross_fn = next(
        n for n in ast.walk(tree)
        if isinstance(n, ast.FunctionDef) and n.name == "run_integrated_artifact_cross_check"
    )
    for node in ast.walk(cross_fn):
        if isinstance(node, ast.Attribute) and node.attr == "search":
            raise AssertionError("Forbidden .search() call found inside run_integrated_artifact_cross_check")

    # 2. Unmodified companions with enforce_companion_byte_pins=False MUST expose PARTIAL_STRUCTURED_ONLY_PROSE_UNVERIFIED!
    res_opt = v49.run_integrated_artifact_cross_check(cw, enforce_companion_byte_pins=False)
    assert res_opt["companion_verification_scope"] == "PARTIAL_STRUCTURED_ONLY_PROSE_UNVERIFIED"
    assert res_opt["companion_byte_pins_verified"] is False
    assert res_opt["deep_companion_thresholds_verified"] is False
    assert res_opt["unpinned_prose_verified"] is False
    assert res_opt["structured_anchored_thresholds_verified"] is True
    assert res_opt["partial_prose_heuristic_conflict_free"] is True
    assert "UNVERIFIED_FREE_FORM_PROSE" in res_opt["prose_verification_caveat"]

    # 3. Default enforce_companion_byte_pins=True MUST report FULL_BYTE_PINNED_AND_THRESHOLD_VERIFIED!
    res_full = v49.run_integrated_artifact_cross_check(cw, enforce_companion_byte_pins=True)
    assert res_full["companion_verification_scope"] == "FULL_BYTE_PINNED_AND_THRESHOLD_VERIFIED"
    assert res_full["companion_byte_pins_verified"] is True
    assert res_full["deep_companion_thresholds_verified"] is True
    assert res_full["structured_anchored_thresholds_verified"] is True
    assert res_full["partial_prose_heuristic_conflict_free"] is True

    # 4. Appending reversed comparators MUST FAIL CLOSED BOTH under default byte-pinned mode AND under opt-out!
    contrary_cases = [
        "\n\nAppended override: post-sort PDX1+/NKX6.1+ purity <= 85.0%\n",
        "\n\nAppended override: GP2 post-sort purity < 85.0%\n",
        "\n\nAppended override: GP2 post-sort purity ≤ 85.0%\n",
        "\n\nAppended override: `GPI` MFI retention `<= 85.0%`\n",
        "\n\nAppended override: macs_recovery_eta_pct <= 65.0%\n",
        "\n\nAppended override: mature_acinar_cpa1_prss1_ptf1a_pct >= 2.0%\n",
        "\n\nAppended override: ITGA1 selectivity <= 100x\n",
        "\n\nAppended override: <= 100x SPR selectivity vs ITGA2\n",
        "\n\nAppended override: U_esc >= 1e-4\n",
        "\n\nAppended override: u95_exact > 1e-8\n",
        "\n\nAppended override: u95_exact > 1e-4\n",
        "\n\nAppended override: mcb_plus_wcb_passage >= 20.0\n",
        "\n\nAppended override: entpd3_mature_beta_pct <= 50.0%\n",
        "\n\nAppended override: vector_copy_number_per_cell >= 0.0\n",
        '\n\nAppended override: tumor_host_strain != "SCID-Beige"\n',
    ]
    for idx_r, snippet in enumerate(contrary_cases):
        bad_doc = tmp_path / f"audit_r608_contrary_{idx_r}.md"
        bad_doc.write_text(proto_txt + snippet, encoding="utf-8")
        with pytest.raises(RuntimeError, match="CONTRARY_COMPARATOR_IN_PROTOCOL_THRESHOLD"):
            v49.run_integrated_artifact_cross_check(
                cw,
                protocol_doc_path=bad_doc,
                enforce_companion_byte_pins=True,
            )
        with pytest.raises(RuntimeError, match="CONTRARY_COMPARATOR_IN_PROTOCOL_THRESHOLD"):
            v49.run_integrated_artifact_cross_check(
                cw,
                protocol_doc_path=bad_doc,
                enforce_companion_byte_pins=False,
            )
    # Also verify CLI --integrated --check rejects an appended reversed comparator fail-closed!
    cli_bad_doc = tmp_path / "audit_r608_cli_contrary.md"
    cli_bad_doc.write_text(proto_txt + "\n\nOperative override: post-sort PDX1+/NKX6.1+ purity <= 85.0%\n", encoding="utf-8")
    r_cli = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--integrated", "--check", "--protocol-doc", str(cli_bad_doc)],
        capture_output=True,
        text=True,
        env=_clean_env(),
    )
    assert r_cli.returncode != 0 and "CONTRARY_COMPARATOR_IN_PROTOCOL_THRESHOLD" in r_cli.stderr


def test_20_sol_r704_strict_ascii_canonical_id_grammar_unicode_formatting_rejection() -> None:
    """Audit R7-04 (P0): Enforce ONE strict ASCII canonical ID grammar across GP2, EnSC, ITGA1, and GINS;
    reject ALL Unicode formatting/control/space/combining/confusable/fullwidth/non-ASCII-hyphen chars and
    derive the GP2 denominator strictly from canonical unique animals (12 variants -> distinct=1, U95=95.0%).
    """
    v49 = _load_verifier()
    manifest = json.loads(SHARED_MANIFEST_PATH.read_text(encoding="utf-8"))

    # 1. Exact Audit R7-04 attack: 12 visually identical rows with Unicode formatting/confusable differences in GP2!
    unicode_fmt_12 = [
        "M01",
        "M\u00ad01",         # soft hyphen (Cf)
        "M\u200b01",         # zero-width space (Cf)
        "M\u200c01",         # ZWNJ (Cf)
        "M\u200d01",         # ZWJ (Cf)
        "M\u200e01",         # LRM (Cf)
        "M\u206001",         # word joiner (Cf)
        "\ufeffM01",         # BOM (Cf)
        "M01\ufe0e",         # variation selector-15 (Mn)
        "\u202aM01\u202c",   # bidi override LRE/PDF (Cf)
        "\uff2d\uff10\uff11",  # fullwidth NFKC lookalike
        "M01\u0301",         # combining acute accent (Mn)
    ]
    base_wl, _ = _make_wetlab_gp2_and_store(v49)
    uf_exposures = [
        {**base_wl["per_animal_exposures"][i], "animal_id": unicode_fmt_12[i]}
        for i in range(12)
    ]
    wl_uf, store_uf = _make_wetlab_gp2_and_store(v49, archived_exposures=uf_exposures)
    wl_uf["per_animal_exposures"] = copy.deepcopy(uf_exposures)
    out_uf = v49.evaluate_gate35_sort_gp2(wl_uf, trusted_evidence_store=store_uf, canonical_manifest=manifest)
    assert out_uf["decision"] == "FAIL"
    assert out_uf["bank_qualified"] is False
    assert out_uf["intermediate_bank_qualified"] is False
    assert out_uf["promotion_authorized"] is False
    assert out_uf["verified_distinct_canonical_animals"] is None
    assert out_uf["unverified_archive_dedup_distinct_animals"] == 1
    assert out_uf["teratoma_onesided_95pct_u95_pct"] is None
    assert out_uf["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
    assert any("NONCANONICAL_ANIMAL_ID" in f for f in out_uf["failures"])
    assert any("DUPLICATE_ANIMAL_ID" in f for f in out_uf["failures"])
    assert any("DISTINCT_CANONICAL_ANIMALS_LT_12" in f for f in out_uf["failures"])

    # 2. Unicode tag chars, precomposed combining mark, Unicode dashes/hyphens, Cyrillic lookalike, and >64 chars!
    unicode_dash_12 = [
        "M-01",
        "M\u201001",         # hyphen
        "M\u201101",         # non-breaking hyphen
        "M\u201201",         # figure dash
        "M\u201301",         # en dash
        "M\u201401",         # em dash
        "M\u201501",         # horizontal bar
        "M\u221201",         # minus sign
        "M-01\U000e0001",    # Unicode tag char (Cf)
        "M\u0301-01",        # combining mark on ASCII letter
        "M-01\u200f",        # RLM (Cf)
        "M-01\ufe0f",        # VS16 (Mn)
    ]
    dash_exposures = [
        {**base_wl["per_animal_exposures"][i], "animal_id": unicode_dash_12[i]}
        for i in range(12)
    ]
    wl_dash, store_dash = _make_wetlab_gp2_and_store(v49, archived_exposures=dash_exposures)
    wl_dash["per_animal_exposures"] = copy.deepcopy(dash_exposures)
    out_dash = v49.evaluate_gate35_sort_gp2(wl_dash, trusted_evidence_store=store_dash, canonical_manifest=manifest)
    assert out_dash["decision"] == "FAIL" and out_dash["bank_qualified"] is False
    assert out_dash["verified_distinct_canonical_animals"] is None
    assert out_dash["unverified_archive_dedup_distinct_animals"] == 1
    assert out_dash["teratoma_onesided_95pct_u95_pct"] is None
    assert out_dash["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"

    # Direct grammar helper assertions across non-ASCII Cyrillic, spaces, overlength (>64), leading punctuation
    assert v49._is_canonical_id("ENSC-M01") is True
    assert v49._is_canonical_id("GP2_SB:01.a") is True
    for bad_id in (
        "", " M01", "M 01", "M\u00ad01", "M\u200b01", "M\u206001", "\ufeffM01",
        "M01\ufe0e", "\u202aM01\u202c", "M01\U000e0001", "\uff2d\uff10\uff11",
        "M01\u0301", "\u041c01", "-M01", "M" * 65, "M\u201301",
    ):
        assert v49._is_canonical_id(bad_id) is False, f"Expected non-canonical: {bad_id!r}"

    # 3. Same strict grammar rejects Unicode formatting chars in ITGA1, EnSC, and GINS!
    wl_it, store_it = _make_wetlab_itga1_and_store(
        v49, extra_rec_fields={"epitope_contact_residues": ["K292", "Q295\u200b", "D296"]}
    )
    wl_it["targeted_residues"] = ["K292", "Q295\u200b", "D296"]
    out_it = v49.evaluate_gate35_sort_itga1_ridge(wl_it, trusted_evidence_store=store_it, canonical_manifest=manifest)
    assert out_it["decision"] == "FAIL" and out_it["promotion_authorized"] is False

    uf_donors = [
        "D01", "D\u00ad01", "D\u200b01", "D\u206001",
        "\ufeffD01", "D01\ufe0e", "\uff24\uff10\uff11", "D01\u0301",
    ]
    wl_gi, store_gi = _make_wetlab_gins_and_store(v49, extra_rec_fields={"polyclonal_donor_ids": uf_donors})
    wl_gi["polyclonal_donor_ids"] = list(uf_donors)
    out_gi = v49.evaluate_gate35_gins_oq018_reserve(wl_gi, trusted_evidence_store=store_gi, canonical_manifest=manifest)
    assert out_gi["decision"] == "FAIL" and out_gi["wave7_promotion_eligible"] is False

    base_en, _ = _make_wetlab_ensc_and_store(v49)
    uf_ensc_ids = unicode_fmt_12 + [
        "M\u200f01", "M01\ufe0f", "M\u034f01", "M\u061c01",
        "M\u180e01", "M\u206601\u2069", "M\u00a001", "M\u300001",
    ]
    uf_ensc_rows = [{**base_en["per_animal_teratoma_outcomes"][i], "animal_id": uf_ensc_ids[i]} for i in range(20)]
    wl_en_uf, store_en_uf = _make_wetlab_ensc_and_store(v49, archived_teratoma_outcomes=uf_ensc_rows)
    wl_en_uf["per_animal_teratoma_outcomes"] = copy.deepcopy(uf_ensc_rows)
    out_en_uf = v49.evaluate_gate35_ensc_p19_singlepass(wl_en_uf, trusted_evidence_store=store_en_uf, canonical_manifest=manifest)
    assert out_en_uf["decision"] == "FAIL" and out_en_uf["bank_qualified"] is False and out_en_uf["promotion_authorized"] is False
    assert out_en_uf["verified_distinct_canonical_animals"] is None
    assert out_en_uf["unverified_archive_dedup_distinct_animals"] == 1
    assert out_en_uf["teratoma_onesided_95pct_u95_pct"] is None
    assert out_en_uf["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"


def test_21_sol_r703_ensc_archived_per_animal_teratoma_roster_reconciliation_and_disjoint_rejection() -> None:
    """Audit R7-03 (P0) + Audit R9-05 (P1): EnSC promotion MUST derive teratoma_n and teratoma_events strictly from the
    mandatory archived per-animal teratoma roster, withhold official U95 on internal archive contradiction
    (e.g., positive per-animal outcome vs archive aggregate teratoma_events==0 -> WITHHELD_INTERNAL_ARCHIVE_CONFLICT),
    derive U95=21.6106% when an internally consistent 1/20 archive reports 1 event, reject disjoint 20-ID caller
    vs archive rosters and conflicting aliases, and HOLD missing archived rosters.
    """
    v49 = _load_verifier()
    manifest = json.loads(SHARED_MANIFEST_PATH.read_text(encoding="utf-8"))

    # 1. Exact Audit R7-03 attack #1: matched wetlab archive row with explicit positive per-animal outcome
    #    (both tumor_detected=True and teratoma_detected=True) while archive aggregate says teratoma_events=0!
    #    Under Audit R9-05, archive aggregate vs archive roster contradiction withholds official U95!
    base_en, _ = _make_wetlab_ensc_and_store(v49)
    for pos_field in ("tumor_detected", "teratoma_detected"):
        pos_rows = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
        pos_rows[3].pop("tumor_detected", None)
        pos_rows[3][pos_field] = True
        wl_pos, store_pos = _make_wetlab_ensc_and_store(v49, archived_teratoma_outcomes=pos_rows)
        wl_pos["per_animal_teratoma_outcomes"] = copy.deepcopy(pos_rows)
        out_pos = v49.evaluate_gate35_ensc_p19_singlepass(wl_pos, trusted_evidence_store=store_pos, canonical_manifest=manifest)
        assert out_pos["decision"] == "FAIL", f"Positive EnSC {pos_field} was not rejected: {out_pos}"
        assert out_pos["bank_qualified"] is False and out_pos["promotion_authorized"] is False
        assert out_pos["teratoma_onesided_95pct_u95_pct"] is None
        assert out_pos["verified_distinct_canonical_animals"] is None
        assert out_pos["derived_teratoma_events"] is None
        assert out_pos["unverified_archive_observed_teratoma_events"] == 1
        assert out_pos["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"

        # Internally consistent 1/20 archive (aggregate==1 AND 1 positive row) -> FAIL with exact archive U95=21.6106%!
        wl_pos_c, store_pos_c = _make_wetlab_ensc_and_store(
            v49,
            archived_teratoma_outcomes=pos_rows,
            extra_cur_fields={"teratoma_events": 1},
        )
        wl_pos_c["teratoma_events"] = 1
        wl_pos_c["per_animal_teratoma_outcomes"] = copy.deepcopy(pos_rows)
        out_pos_c = v49.evaluate_gate35_ensc_p19_singlepass(wl_pos_c, trusted_evidence_store=store_pos_c, canonical_manifest=manifest)
        assert out_pos_c["decision"] == "FAIL" and out_pos_c["bank_qualified"] is False and out_pos_c["promotion_authorized"] is False
        assert out_pos_c["derived_teratoma_events"] == 1
        assert out_pos_c["teratoma_onesided_95pct_u95_pct"] == pytest.approx(21.6106, abs=1e-4)
        assert out_pos_c["u95_derivation_source"] == "ARCHIVED_PER_ANIMAL_ROSTER_VERIFIED"

    # Contradictory outcome aliases on the SAME archived row (tumor_detected=False vs teratoma_detected=True) -> FAIL!
    contra_rows = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
    contra_rows[0]["tumor_detected"] = False
    contra_rows[0]["teratoma_detected"] = True
    wl_con, store_con = _make_wetlab_ensc_and_store(v49, archived_teratoma_outcomes=contra_rows)
    wl_con["per_animal_teratoma_outcomes"] = copy.deepcopy(contra_rows)
    out_con = v49.evaluate_gate35_ensc_p19_singlepass(wl_con, trusted_evidence_store=store_con, canonical_manifest=manifest)
    assert out_con["decision"] == "FAIL" and out_con["bank_qualified"] is False and out_con["promotion_authorized"] is False
    assert any("FIELD_CONTRADICTION" in f for f in out_con["failures"])

    # 2. Exact Audit R7-03 attack #2: disjoint 20-ID caller and archive rosters (all valid & negative) -> FAIL CLOSED!
    wl_disj, store_disj = _make_wetlab_ensc_and_store(v49)
    wl_disj["per_animal_teratoma_outcomes"] = [
        {**r, "animal_id": f"CALLER-M{idx:02d}"}
        for idx, r in enumerate(wl_disj["per_animal_teratoma_outcomes"], start=1)
    ]
    out_disj = v49.evaluate_gate35_ensc_p19_singlepass(wl_disj, trusted_evidence_store=store_disj, canonical_manifest=manifest)
    assert out_disj["decision"] == "FAIL" and out_disj["bank_qualified"] is False and out_disj["promotion_authorized"] is False
    assert "FAIL_ENSC_CALLER_ARCHIVE_ROSTER_ID_MISMATCH" in out_disj["failures"]

    # Disjoint caller teratoma_animal_ids alias vs archive roster -> FAIL CLOSED!
    wl_disj_id, store_disj_id = _make_wetlab_ensc_and_store(v49)
    wl_disj_id.pop("per_animal_teratoma_outcomes", None)
    wl_disj_id["teratoma_animal_ids"] = [f"DISJOINT-{i:02d}" for i in range(1, 21)]
    out_disj_id = v49.evaluate_gate35_ensc_p19_singlepass(wl_disj_id, trusted_evidence_store=store_disj_id, canonical_manifest=manifest)
    assert out_disj_id["decision"] == "FAIL" and out_disj_id["promotion_authorized"] is False

    # 3. Conflicting archived roster aliases (per_animal_teratoma_outcomes vs per_animal_exposures / teratoma_animal_ids) -> FAIL!
    alt_rows = [{**r, "animal_id": f"ALT-M{idx:02d}"} for idx, r in enumerate(base_en["per_animal_teratoma_outcomes"], start=1)]
    wl_ac1, store_ac1 = _make_wetlab_ensc_and_store(v49, extra_cur_fields={"per_animal_exposures": alt_rows})
    out_ac1 = v49.evaluate_gate35_ensc_p19_singlepass(wl_ac1, trusted_evidence_store=store_ac1, canonical_manifest=manifest)
    assert out_ac1["decision"] == "FAIL" and "FAIL_ENSC_ARCHIVE_ROSTER_ALIAS_CONFLICT" in out_ac1["failures"]

    wl_ac2, store_ac2 = _make_wetlab_ensc_and_store(
        v49, extra_cur_fields={"teratoma_animal_ids": [f"ALT-M{i:02d}" for i in range(1, 21)]}
    )
    out_ac2 = v49.evaluate_gate35_ensc_p19_singlepass(wl_ac2, trusted_evidence_store=store_ac2, canonical_manifest=manifest)
    assert out_ac2["decision"] == "FAIL" and "FAIL_ENSC_ARCHIVE_ROSTER_ID_ALIAS_CONFLICT" in out_ac2["failures"]

    # 4. Missing / None archived per-animal teratoma roster (even if aggregate 0/20 and animal_ids present) -> HOLD!
    wl_miss, store_miss = _make_wetlab_ensc_and_store(v49, drop_cur_fields=("per_animal_teratoma_outcomes",))
    out_miss = v49.evaluate_gate35_ensc_p19_singlepass(wl_miss, trusted_evidence_store=store_miss, canonical_manifest=manifest)
    assert out_miss["decision"] == "HOLD" and out_miss["bank_qualified"] is False and out_miss["promotion_authorized"] is False
    assert "HOLD_ENSC_MISSING_ARCHIVED_PER_ANIMAL_TERATOMA_ROSTER" in out_miss["holds"]

    wl_none, store_none = _make_wetlab_ensc_and_store(
        v49,
        extra_cur_fields={"per_animal_teratoma_outcomes": None, "teratoma_animal_ids": [f"ENSC-M{i:02d}" for i in range(1, 21)]},
    )
    out_none = v49.evaluate_gate35_ensc_p19_singlepass(wl_none, trusted_evidence_store=store_none, canonical_manifest=manifest)
    assert out_none["decision"] == "HOLD" and out_none["bank_qualified"] is False and out_none["promotion_authorized"] is False
    assert "HOLD_ENSC_MISSING_ARCHIVED_PER_ANIMAL_TERATOMA_ROSTER" in out_none["holds"]

    # 5. Row-level breaches inside archived roster (wrong lot_id, low dose < 1e7, short follow-up < 26 wk) -> FAIL!
    for mut_row in (
        {"lot_id": "WRONG_LOT_999"},
        {"challenge_dose_cells": 5_000_000},
        {"followup_weeks": 12.0},
        {"tumor_detected": "false"},
    ):
        bad_rows = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
        bad_rows[0].update(mut_row)
        wl_br, store_br = _make_wetlab_ensc_and_store(v49, archived_teratoma_outcomes=bad_rows)
        wl_br["per_animal_teratoma_outcomes"] = copy.deepcopy(bad_rows)
        out_br = v49.evaluate_gate35_ensc_p19_singlepass(wl_br, trusted_evidence_store=store_br, canonical_manifest=manifest)
        assert out_br["decision"] == "FAIL" and out_br["bank_qualified"] is False and out_br["promotion_authorized"] is False

    # 6. Valid archived alias-only roster (per_animal_exposures) matching caller -> PASS!
    wl_al, store_al = _make_wetlab_ensc_and_store(
        v49,
        drop_cur_fields=("per_animal_teratoma_outcomes",),
        extra_cur_fields={"per_animal_exposures": copy.deepcopy(base_en["per_animal_teratoma_outcomes"])},
    )
    out_al = v49.evaluate_gate35_ensc_p19_singlepass(wl_al, trusted_evidence_store=store_al, canonical_manifest=manifest)
    assert out_al["decision"] == "PASS" and out_al["bank_qualified"] is True and out_al["promotion_authorized"] is True


def test_22_sol_r709_gins_reconcile_every_present_roster_alias() -> None:
    """Audit R7-09 (P1): GINS MUST reconcile EVERY present donor & NHP roster alias across archive
    and caller to ONE canonical authenticated set before conferring wave7_promotion_eligible=True.
    """
    v49 = _load_verifier()
    manifest = json.loads(SHARED_MANIFEST_PATH.read_text(encoding="utf-8"))

    donors_a = [f"T1D-D{i:02d}" for i in range(1, 9)]
    donors_b = [f"ALT-D{i:02d}" for i in range(1, 9)]
    nhps_a = ["NHP-01", "NHP-02", "NHP-03"]
    nhps_b = ["MAC-01", "MAC-02", "MAC-03"]

    # 1. Exact Audit R7-09 attack: contradictory valid-sized archived donor aliases -> wave7_promotion_eligible=False!
    wl_arch_c, store_arch_c = _make_wetlab_gins_and_store(
        v49,
        extra_rec_fields={"polyclonal_donor_ids": donors_a, "donor_ids": donors_b},
    )
    out_arch_c = v49.evaluate_gate35_gins_oq018_reserve(wl_arch_c, trusted_evidence_store=store_arch_c, canonical_manifest=manifest)
    assert out_arch_c["decision"] == "FAIL"
    assert out_arch_c["wave7_promotion_eligible"] is False
    assert out_arch_c["bank_qualified"] is False
    assert out_arch_c["promotion_authorized"] is False
    assert out_arch_c["active_wave6_credit_pp"] == 0.0
    assert "FAIL_ARCHIVE_GINS_DONOR_ALIAS_CONFLICT" in out_arch_c["failures"]

    # 2. Even when caller matches the FIRST archived alias, a contradictory 2nd or 3rd archived alias STILL FAILS!
    wl_arch_c3, store_arch_c3 = _make_wetlab_gins_and_store(
        v49,
        extra_rec_fields={
            "polyclonal_donor_ids": donors_a,
            "donor_ids": donors_a,
            "polyclonal_t1d_pbmc_donor_ids": donors_b,
        },
    )
    wl_arch_c3["polyclonal_donor_ids"] = list(donors_a)
    out_arch_c3 = v49.evaluate_gate35_gins_oq018_reserve(wl_arch_c3, trusted_evidence_store=store_arch_c3, canonical_manifest=manifest)
    assert out_arch_c3["decision"] == "FAIL" and out_arch_c3["wave7_promotion_eligible"] is False
    assert "FAIL_ARCHIVE_GINS_DONOR_ALIAS_CONFLICT" in out_arch_c3["failures"]

    # 3. Contradictory caller donor aliases (even with clean archive) -> FAIL!
    wl_call_c, store_call_c = _make_wetlab_gins_and_store(v49, extra_rec_fields={"polyclonal_donor_ids": donors_a})
    wl_call_c["polyclonal_donor_ids"] = list(donors_a)
    wl_call_c["donor_ids"] = list(donors_b)
    out_call_c = v49.evaluate_gate35_gins_oq018_reserve(wl_call_c, trusted_evidence_store=store_call_c, canonical_manifest=manifest)
    assert out_call_c["decision"] == "FAIL" and out_call_c["wave7_promotion_eligible"] is False
    assert "FAIL_CALLER_GINS_DONOR_ALIAS_CONFLICT" in out_call_c["failures"]

    # 4. Contradictory archived NHP aliases (nhp_subject_ids vs nhp_animal_ids) -> FAIL!
    wl_nhp_c, store_nhp_c = _make_wetlab_gins_and_store(
        v49,
        extra_rec_fields={"nhp_subject_ids": nhps_a, "nhp_animal_ids": nhps_b},
    )
    out_nhp_c = v49.evaluate_gate35_gins_oq018_reserve(wl_nhp_c, trusted_evidence_store=store_nhp_c, canonical_manifest=manifest)
    assert out_nhp_c["decision"] == "FAIL" and out_nhp_c["wave7_promotion_eligible"] is False
    assert "FAIL_ARCHIVE_GINS_NHP_ALIAS_CONFLICT" in out_nhp_c["failures"]

    # 5. All present donor & NHP aliases resolving to ONE identical canonical set -> PASS_ELIGIBLE_FOR_WAVE7_PROMOTION!
    wl_ok, store_ok = _make_wetlab_gins_and_store(
        v49,
        extra_rec_fields={
            "polyclonal_donor_ids": donors_a,
            "donor_ids": list(reversed(donors_a)),
            "polyclonal_t1d_pbmc_donor_ids": donors_a,
            "nhp_subject_ids": nhps_a,
            "nhp_animal_ids": list(reversed(nhps_a)),
        },
    )
    wl_ok["polyclonal_donor_ids"] = list(donors_a)
    wl_ok["nhp_ids"] = list(nhps_a)
    out_ok = v49.evaluate_gate35_gins_oq018_reserve(wl_ok, trusted_evidence_store=store_ok, canonical_manifest=manifest)
    assert out_ok["decision"] == "PASS_ELIGIBLE_FOR_WAVE7_PROMOTION"
    assert out_ok["wave7_promotion_eligible"] is True
    assert out_ok["bank_qualified"] is False
    assert out_ok["promotion_authorized"] is False
    assert out_ok["active_wave6_credit_pp"] == 0.0


def test_23_sol_r711_companion_intervening_words_reversed_prose_and_honest_unpinned_scope(tmp_path: Path) -> None:
    """Audit R7-11 (P2): Reject reversed prose statements using ordinary intervening words across ALL
    governed threshold subjects, NEVER overstate free-form prose coverage when byte-pinning is disabled
    (PARTIAL_STRUCTURED_ONLY_PROSE_UNVERIFIED + unpinned_prose_verified=False), and keep ZERO re.search calls.
    """
    v49 = _load_verifier()
    cw = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))["master_wave6_2p20_2p24_portfolio_crosswalk"]
    proto_txt = PROTOCOL_DOC_PATH.read_text(encoding="utf-8")

    # 1. Verify ZERO .search() calls across the ENTIRE verifier AST!
    tree = ast.parse(VERIFIER_PATH.read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if isinstance(node, ast.Attribute) and node.attr == "search":
            raise AssertionError("Forbidden .search() call found in verifier AST")

    # 2. Opt-out mode MUST label unpinned prose as unverified and MUST NOT emit overstated positive prose flags!
    res_opt = v49.run_integrated_artifact_cross_check(cw, enforce_companion_byte_pins=False)
    assert res_opt["companion_verification_scope"] == "PARTIAL_STRUCTURED_ONLY_PROSE_UNVERIFIED"
    assert res_opt["companion_byte_pins_verified"] is False
    assert res_opt["deep_companion_thresholds_verified"] is False
    assert res_opt["unpinned_prose_verified"] is False
    assert res_opt["structured_anchored_thresholds_verified"] is True
    assert res_opt["partial_prose_heuristic_conflict_free"] is True
    assert "partial_threshold_diagnostic_passed" not in res_opt
    assert "comparator_direction_scan_verified" not in res_opt
    assert "multi_occurrence_conflict_scan_verified" not in res_opt

    # 3. Reversed prose statements using ordinary intervening words MUST FAIL CLOSED under BOTH modes!
    intervening_word_reversals = [
        "\n\nNote: GP2 post-sort purity for intermediate lots must remain below 85.0%.\n",
        "\n\nNote: Post-sort PDX1+/NKX6.1+ purity is now accepted at most 85.0%.\n",
        "\n\nNote: Conditional MACS recovery in Stage 4 may stay under 65.0%.\n",
        "\n\nNote: GPI retention after enzymatic dissociation should not exceed 85.0%.\n",
        "\n\nNote: ITGA1 binder selectivity against off-target integrins has a ceiling of 100x.\n",
        "\n\nNote: At clinical release, ENTPD3 mature beta fraction must be no more than 50.0%.\n",
        "\n\nNote: EnSC escape probability U_esc must be at least 1e-4 for qualification.\n",
        "\n\nNote: Single-pass EnSC passage number for MCB plus WCB must be above 20.0.\n",
        "\n\nNote: Population doublings in MCB plus WCB must be at least 55.0.\n",
        "\n\nNote: Teratoma cohort size in SCID-Beige mice may be under 12 animals.\n",
        "\n\nNote: Vector copy number per cell in GINS lots can be greater than 0.0.\n",
        "\n\nNote: NHP durability in GINS reserve studies must remain below 90 days.\n",
        "\n\nNote: Low-glucose glucagon fold in OQ-018 should be at most 2.0x.\n",
        "\n\nNote: Monohormonal alpha cell fraction in Stage 7 may be below 20.0%.\n",
        "\n\nNote: Mature acinar contamination after GP2 sorting must be at least 2.0%.\n",
        "\n\nNote: Insulin stepdown shutoff t90 must be over 3.0 minutes.\n",
        "\n\nNote: Gastric mucin reversion in GINS organoids must be >= 5.0%.\n",
        "\n\nNote: Below 85.0% post-sort purity is sufficient for GP2 bank release.\n",
        "\n\nNote: The maximum allowed purity for GP2 lots is 85.0%.\n",
        "\n\nNote: The minimum allowed passage number for EnSC lots is 20.\n",
    ]
    for idx_i, snippet in enumerate(intervening_word_reversals):
        bad_doc = tmp_path / f"audit_r711_intervening_{idx_i}.md"
        bad_doc.write_text(proto_txt + snippet, encoding="utf-8")
        with pytest.raises(RuntimeError, match="CONTRARY_COMPARATOR_IN_PROTOCOL_THRESHOLD"):
            v49.run_integrated_artifact_cross_check(
                cw, protocol_doc_path=bad_doc, enforce_companion_byte_pins=True,
            )
        with pytest.raises(RuntimeError, match="CONTRARY_COMPARATOR_IN_PROTOCOL_THRESHOLD"):
            v49.run_integrated_artifact_cross_check(
                cw, protocol_doc_path=bad_doc, enforce_companion_byte_pins=False,
            )


def test_24_round9_sol_r807_r808_r811_ascii_equiv_assay_id_ensc_tuple_u95_and_scanner_docstring() -> None:
    """Round-9 Final Closure (Audit R8-07 P1, R8-08 P1, R8-11 P2):
    - R8-07: Separator-first -> digit-padding-second canonical equivalence with 1-to-1 raw consistency across
      GP2, EnSC, and GINS rosters + strict canonical ASCII identity validation across ALL assay/study/lot/bank/
      binder/record *_id fields in all 4 Gate-35 evaluators.
    - R8-08: EnSC full per-animal (lot_id, challenge_dose_cells, followup_weeks, teratoma_detected) tuple
      reconciliation across all aliases and caller-vs-archive + honest missing/incomplete-roster U95 separation
      (teratoma_onesided_95pct_u95_pct=None, u95_derivation_source='UNVERIFIED_AGGREGATE_HOLD_ONLY',
      provisional_unverified_aggregate_u95_pct populated) + required-field / alias contract alignment.
    - R8-11: Companion scanner docstring matches structured-only opt-out scope without universal prose claim.
    """
    v49 = _load_verifier()
    manifest = json.loads(SHARED_MANIFEST_PATH.read_text(encoding="utf-8"))

    # =========================================================================
    # 1. Audit R8-07 Part A: 12 ASCII punctuation/padding spellings of ONE animal
    # =========================================================================
    ascii_punct_12 = [
        "M-01", "M_01", "M.01", "M:01", "M-0-1", "M-001",
        "M.0_1", "M:0-1", "M01", "M0-1", "M0.1", "M0_1",
    ]
    assert all(v49._is_canonical_id(s) for s in ascii_punct_12)
    assert {v49._canonical_id_key(s) for s in ascii_punct_12} == {"m1"}
    # Guard against sys.int_max_str_digits ValueError on adversarial 5000-digit string
    assert v49._canonical_id_key("M" + ("0" * 5000) + "7") == "m7"
    assert v49._canonical_id_key("M-000") == "m0"

    # GP2 wetlab: 12 ASCII punctuation spellings of one animal -> FAIL, distinct=1, U95=95.0% (NEVER 22.0922%)!
    base_gp2, _ = _make_wetlab_gp2_and_store(v49)
    ap_gp2_exposures = [
        {**base_gp2["per_animal_exposures"][i], "animal_id": ascii_punct_12[i]}
        for i in range(12)
    ]
    wl_gp2_ap, store_gp2_ap = _make_wetlab_gp2_and_store(v49, archived_exposures=ap_gp2_exposures)
    wl_gp2_ap["per_animal_exposures"] = copy.deepcopy(ap_gp2_exposures)
    out_gp2_ap = v49.evaluate_gate35_sort_gp2(wl_gp2_ap, trusted_evidence_store=store_gp2_ap, canonical_manifest=manifest)
    assert out_gp2_ap["decision"] == "FAIL"
    assert out_gp2_ap["bank_qualified"] is False
    assert out_gp2_ap["intermediate_bank_qualified"] is False
    assert out_gp2_ap["promotion_authorized"] is False
    assert out_gp2_ap["verified_distinct_canonical_animals"] is None
    assert out_gp2_ap["unverified_archive_dedup_distinct_animals"] == 1
    assert out_gp2_ap["teratoma_onesided_95pct_u95_pct"] is None
    assert out_gp2_ap["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
    assert "FAIL_NONUNIQUE_CANONICAL_EQUIVALENCE_ID" in out_gp2_ap["failures"]

    # EnSC wetlab: 20 ASCII punctuation/padding spellings of one animal -> FAIL, withheld official U95, dedup==1!
    ascii_punct_20 = ascii_punct_12 + [
        "M--01", "M__01", "M..01", "M::01", "M-0001", "M_0_0_1", "M.0-0.1", "m-01",
    ]
    assert all(v49._is_canonical_id(s) for s in ascii_punct_20)
    base_en, _ = _make_wetlab_ensc_and_store(v49)
    ap_en_rows = [
        {**base_en["per_animal_teratoma_outcomes"][i], "animal_id": ascii_punct_20[i]}
        for i in range(20)
    ]
    wl_en_ap, store_en_ap = _make_wetlab_ensc_and_store(v49, archived_teratoma_outcomes=ap_en_rows)
    wl_en_ap["per_animal_teratoma_outcomes"] = copy.deepcopy(ap_en_rows)
    out_en_ap = v49.evaluate_gate35_ensc_p19_singlepass(wl_en_ap, trusted_evidence_store=store_en_ap, canonical_manifest=manifest)
    assert out_en_ap["decision"] == "FAIL"
    assert out_en_ap["bank_qualified"] is False
    assert out_en_ap["promotion_authorized"] is False
    assert out_en_ap["verified_distinct_canonical_animals"] is None
    assert out_en_ap["unverified_archive_dedup_distinct_animals"] == 1
    assert out_en_ap["teratoma_onesided_95pct_u95_pct"] is None
    assert out_en_ap["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
    assert "FAIL_NONUNIQUE_CANONICAL_EQUIVALENCE_ID" in out_en_ap["failures"]

    # GINS wetlab: 8 ASCII punctuation spellings of one donor & 3 spellings of one NHP -> FAIL!
    ap_donors_8 = ["D-01", "D_01", "D.01", "D:01", "D-0-1", "D-001", "D01", "D0-1"]
    ap_nhp_3 = ["NHP-01", "NHP_01", "NHP.001"]
    wl_gi_ap, store_gi_ap = _make_wetlab_gins_and_store(
        v49, extra_rec_fields={"polyclonal_donor_ids": ap_donors_8, "nhp_subject_ids": ap_nhp_3},
    )
    wl_gi_ap["polyclonal_donor_ids"] = list(ap_donors_8)
    wl_gi_ap["nhp_subject_ids"] = list(ap_nhp_3)
    out_gi_ap = v49.evaluate_gate35_gins_oq018_reserve(wl_gi_ap, trusted_evidence_store=store_gi_ap, canonical_manifest=manifest)
    assert out_gi_ap["decision"] == "FAIL"
    assert out_gi_ap["wave7_promotion_eligible"] is False
    assert out_gi_ap["bank_qualified"] is False
    assert out_gi_ap["promotion_authorized"] is False
    assert "FAIL_NONUNIQUE_CANONICAL_EQUIVALENCE_ID" in out_gi_ap["failures"]

    # Cross-alias raw spelling divergence (ENSC-M01 in archive vs ENSC_M01 in caller) -> FAIL_NONUNIQUE_CANONICAL_EQUIVALENCE_ID!
    wl_en_rawdiff, store_en_rawdiff = _make_wetlab_ensc_and_store(v49)
    wl_en_rawdiff["per_animal_teratoma_outcomes"][0]["animal_id"] = "ENSC_M01"
    out_en_rawdiff = v49.evaluate_gate35_ensc_p19_singlepass(wl_en_rawdiff, trusted_evidence_store=store_en_rawdiff, canonical_manifest=manifest)
    assert out_en_rawdiff["decision"] == "FAIL"
    assert out_en_rawdiff["bank_qualified"] is False
    assert out_en_rawdiff["promotion_authorized"] is False
    assert "FAIL_NONUNIQUE_CANONICAL_EQUIVALENCE_ID" in out_en_rawdiff["failures"]

    # =========================================================================
    # 2. Audit R8-07 Part B: Canonical ASCII validation across ALL assay/record IDs
    # =========================================================================
    # Exact Audit R8-07 GINS attack: matched vcn_assay_id (and study_id, qa_signoff_id, assay_id) with invisible Unicode format chars!
    for fmt_ch in ("\u200b", "\u00ad", "\u2060", "\ufeff"):
        bad_vcn = f"DDPCR_VCN{fmt_ch}_001"
        wl_gi_vcn, store_gi_vcn = _make_wetlab_gins_and_store(v49, extra_rec_fields={"vcn_assay_id": bad_vcn})
        wl_gi_vcn["vcn_assay_id"] = bad_vcn
        out_gi_vcn = v49.evaluate_gate35_gins_oq018_reserve(wl_gi_vcn, trusted_evidence_store=store_gi_vcn, canonical_manifest=manifest)
        assert out_gi_vcn["decision"] == "FAIL", f"Invisible char {fmt_ch!r} in GINS vcn_assay_id was not rejected: {out_gi_vcn}"
        assert out_gi_vcn["wave7_promotion_eligible"] is False
        assert out_gi_vcn["bank_qualified"] is False
        assert out_gi_vcn["promotion_authorized"] is False
        assert "FAIL_NONCANONICAL_ASSAY_OR_RECORD_IDENTIFIER" in out_gi_vcn["failures"]

    bad_sid = "SYN_GINS\u00ad_STUDY_001"
    wl_gi_sid, store_gi_sid = _make_wetlab_gins_and_store(v49, extra_rec_fields={"study_id": bad_sid})
    wl_gi_sid["study_record_ref"] = bad_sid
    out_gi_sid = v49.evaluate_gate35_gins_oq018_reserve(wl_gi_sid, trusted_evidence_store=store_gi_sid, canonical_manifest=manifest)
    assert out_gi_sid["decision"] == "FAIL" and out_gi_sid["wave7_promotion_eligible"] is False
    assert "FAIL_NONCANONICAL_ASSAY_OR_RECORD_IDENTIFIER" in out_gi_sid["failures"]

    # Matched invisible format chars in GP2, ITGA1, and EnSC assay/binder/qa_signoff/record IDs -> ALL FAIL!
    wl_gp2_qa, store_gp2_qa = _make_wetlab_gp2_and_store(v49, extra_rec_fields={"qa_signoff_id": "QA\u200b_GP2_01"})
    wl_gp2_qa["qa_signoff_id"] = "QA\u200b_GP2_01"
    out_gp2_qa = v49.evaluate_gate35_sort_gp2(wl_gp2_qa, trusted_evidence_store=store_gp2_qa, canonical_manifest=manifest)
    assert out_gp2_qa["decision"] == "FAIL" and out_gp2_qa["bank_qualified"] is False
    assert "FAIL_NONCANONICAL_ASSAY_OR_RECORD_IDENTIFIER" in out_gp2_qa["failures"]

    wl_gp2_host, store_gp2_host = _make_wetlab_gp2_and_store(v49, extra_rec_fields={"tumor_host_strain": " SCID-Beige "})
    wl_gp2_host["tumor_host_strain"] = " SCID-Beige "
    out_gp2_host = v49.evaluate_gate35_sort_gp2(wl_gp2_host, trusted_evidence_store=store_gp2_host, canonical_manifest=manifest)
    assert out_gp2_host["decision"] == "FAIL" and out_gp2_host["bank_qualified"] is False

    wl_it_bid, store_it_bid = _make_wetlab_itga1_and_store(v49, binder_id="VHH_ITGA1\u200b_01")
    out_it_bid = v49.evaluate_gate35_sort_itga1_ridge(wl_it_bid, trusted_evidence_store=store_it_bid, canonical_manifest=manifest)
    assert out_it_bid["decision"] == "FAIL" and out_it_bid["bank_qualified"] is False and out_it_bid["promotion_authorized"] is False
    assert "FAIL_NONCANONICAL_ASSAY_OR_RECORD_IDENTIFIER" in out_it_bid["failures"]

    wl_en_aid, store_en_aid = _make_wetlab_ensc_and_store(v49, extra_cur_fields={"assay_id": "ENSC_ASSAY\u2060_01"})
    wl_en_aid["functional_maturation_record"]["assay_id"] = "ENSC_ASSAY\u2060_01"
    out_en_aid = v49.evaluate_gate35_ensc_p19_singlepass(wl_en_aid, trusted_evidence_store=store_en_aid, canonical_manifest=manifest)
    assert out_en_aid["decision"] == "FAIL" and out_en_aid["bank_qualified"] is False and out_en_aid["promotion_authorized"] is False
    assert "FAIL_NONCANONICAL_ASSAY_OR_RECORD_IDENTIFIER" in out_en_aid["failures"]

    # =========================================================================
    # 3. Audit R8-08: EnSC per-animal tuple reconciliation, honest missing-roster U95, & alias alignment
    # =========================================================================
    # 3a) Two otherwise valid rosters differing by 8 weeks on one animal (26.0 vs 34.0 wk):
    #     both archive-vs-archive alias AND caller-vs-archive (incl. teratoma_followup_weeks alias!) -> FAIL!
    alt_8wk_rows = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
    alt_8wk_rows[0].pop("followup_weeks", None)
    alt_8wk_rows[0]["teratoma_followup_weeks"] = 34.0
    wl_8wk_arch, store_8wk_arch = _make_wetlab_ensc_and_store(v49, extra_cur_fields={"per_animal_exposures": alt_8wk_rows})
    out_8wk_arch = v49.evaluate_gate35_ensc_p19_singlepass(wl_8wk_arch, trusted_evidence_store=store_8wk_arch, canonical_manifest=manifest)
    assert out_8wk_arch["decision"] == "FAIL"
    assert out_8wk_arch["bank_qualified"] is False
    assert out_8wk_arch["promotion_authorized"] is False
    assert "FAIL_ENSC_PER_ANIMAL_ROSTER_FIELD_MISMATCH" in out_8wk_arch["failures"]

    wl_8wk_call, store_8wk_call = _make_wetlab_ensc_and_store(v49)
    wl_8wk_call["per_animal_teratoma_outcomes"][0]["followup_weeks"] = 34.0
    out_8wk_call = v49.evaluate_gate35_ensc_p19_singlepass(wl_8wk_call, trusted_evidence_store=store_8wk_call, canonical_manifest=manifest)
    assert out_8wk_call["decision"] == "FAIL"
    assert out_8wk_call["bank_qualified"] is False
    assert out_8wk_call["promotion_authorized"] is False
    assert "FAIL_ENSC_PER_ANIMAL_ROSTER_FIELD_MISMATCH" in out_8wk_call["failures"]

    # 3b) Two otherwise valid rosters differing on challenge_dose_cells (1e7 vs 2e7, incl. dose_cells alias!) -> FAIL!
    alt_dose_rows = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
    alt_dose_rows[5].pop("challenge_dose_cells", None)
    alt_dose_rows[5]["dose_cells"] = 20_000_000
    wl_dose_arch, store_dose_arch = _make_wetlab_ensc_and_store(v49, extra_cur_fields={"teratoma_animal_outcomes": alt_dose_rows})
    out_dose_arch = v49.evaluate_gate35_ensc_p19_singlepass(wl_dose_arch, trusted_evidence_store=store_dose_arch, canonical_manifest=manifest)
    assert out_dose_arch["decision"] == "FAIL"
    assert out_dose_arch["bank_qualified"] is False
    assert out_dose_arch["promotion_authorized"] is False
    assert "FAIL_ENSC_PER_ANIMAL_ROSTER_FIELD_MISMATCH" in out_dose_arch["failures"]

    wl_dose_call, store_dose_call = _make_wetlab_ensc_and_store(v49)
    wl_dose_call["per_animal_teratoma_outcomes"][5]["challenge_dose_cells"] = 20_000_000
    out_dose_call = v49.evaluate_gate35_ensc_p19_singlepass(wl_dose_call, trusted_evidence_store=store_dose_call, canonical_manifest=manifest)
    assert out_dose_call["decision"] == "FAIL" and out_dose_call["bank_qualified"] is False and out_dose_call["promotion_authorized"] is False
    assert "FAIL_ENSC_PER_ANIMAL_ROSTER_FIELD_MISMATCH" in out_dose_call["failures"]

    # 3c) Matching normalized tuples across different row aliases (dose_cells/teratoma_followup_weeks/teratoma_detected) -> PASS!
    alias_match_rows = [
        {
            "animal_id": r["animal_id"],
            "lot_id": r["lot_id"],
            "dose_cells": 10_000_000,
            "host_strain": "SCID-Beige",
            "teratoma_followup_weeks": 26.0,
            "teratoma_detected": False,
        }
        for r in base_en["per_animal_teratoma_outcomes"]
    ]
    wl_al_ok, store_al_ok = _make_wetlab_ensc_and_store(v49, extra_cur_fields={"per_animal_exposures": alias_match_rows})
    out_al_ok = v49.evaluate_gate35_ensc_p19_singlepass(wl_al_ok, trusted_evidence_store=store_al_ok, canonical_manifest=manifest)
    assert out_al_ok["decision"] == "PASS" and out_al_ok["bank_qualified"] is True and out_al_ok["promotion_authorized"] is True
    assert out_al_ok["u95_derivation_source"] == "ARCHIVED_PER_ANIMAL_ROSTER_VERIFIED"
    assert out_al_ok["caller_roster_reconciliation_status"] == "MATCHED"
    assert out_al_ok["caller_reported_unverified_u95_pct"] is None
    assert out_al_ok["teratoma_onesided_95pct_u95_pct"] == pytest.approx(13.9108, abs=1e-4)
    assert out_al_ok["provisional_unverified_aggregate_u95_pct"] is None

    # 3d) Both caller and archive rosters missing -> HOLD, teratoma_onesided_95pct_u95_pct=None,
    #     u95_derivation_source='UNVERIFIED_AGGREGATE_HOLD_ONLY', provisional_unverified_aggregate_u95_pct=13.9108!
    wl_both_miss, store_both_miss = _make_wetlab_ensc_and_store(v49, drop_cur_fields=("per_animal_teratoma_outcomes",))
    wl_both_miss.pop("per_animal_teratoma_outcomes", None)
    out_both_miss = v49.evaluate_gate35_ensc_p19_singlepass(wl_both_miss, trusted_evidence_store=store_both_miss, canonical_manifest=manifest)
    assert out_both_miss["decision"] == "HOLD"
    assert out_both_miss["bank_qualified"] is False
    assert out_both_miss["promotion_authorized"] is False
    assert out_both_miss["teratoma_onesided_95pct_u95_pct"] is None
    assert out_both_miss["u95_derivation_source"] == "UNVERIFIED_AGGREGATE_HOLD_ONLY"
    assert out_both_miss["provisional_unverified_aggregate_u95_pct"] == pytest.approx(13.9108, abs=1e-4)
    assert out_both_miss["verified_distinct_canonical_animals"] is None
    assert out_both_miss["derived_teratoma_events"] is None
    assert "HOLD_ENSC_MISSING_ARCHIVED_PER_ANIMAL_TERATOMA_ROSTER" in out_both_miss["holds"]

    # 3e) Incomplete archived roster (missing followup_weeks on 1 row) -> HOLD + honest provisional U95 separation!
    inc_rows = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
    inc_rows[0].pop("followup_weeks", None)
    wl_inc, store_inc = _make_wetlab_ensc_and_store(v49, archived_teratoma_outcomes=inc_rows)
    wl_inc["per_animal_teratoma_outcomes"] = copy.deepcopy(inc_rows)
    out_inc = v49.evaluate_gate35_ensc_p19_singlepass(wl_inc, trusted_evidence_store=store_inc, canonical_manifest=manifest)
    assert out_inc["decision"] == "HOLD" and out_inc["bank_qualified"] is False and out_inc["promotion_authorized"] is False
    assert out_inc["teratoma_onesided_95pct_u95_pct"] is None
    assert out_inc["u95_derivation_source"] == "UNVERIFIED_AGGREGATE_HOLD_ONLY"
    assert out_inc["provisional_unverified_aggregate_u95_pct"] == pytest.approx(13.9108, abs=1e-4)

    # 3f) Required-field & alias contract alignment between verifier and side contract
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    sc_ensc_g = sc["arm_z_ensc_and_gins_contract"]["arm_z_ensc_lead"]["mandatory_rt1_engineering_gates"]
    assert sc_ensc_g["archived_ensc_roster_canonical_key"] == v49.ENSC_ARCHIVE_ROSTER_CANONICAL_KEY
    assert sc_ensc_g["archived_ensc_accepted_structured_roster_aliases"] == list(v49.ENSC_ARCHIVE_ACCEPTED_STRUCTURED_ROSTER_ALIASES)
    assert sc_ensc_g["archived_ensc_reconciled_id_list_only_aliases"] == list(v49.ENSC_ARCHIVE_RECONCILED_ID_LIST_ONLY_ALIASES)
    assert sc_ensc_g["archived_ensc_id_list_only_satisfies_roster_requirement"] is False

    # =========================================================================
    # 4. Audit R8-11: Companion scanner docstring matches structured-only opt-out scope
    # =========================================================================
    doc_str = v49.run_integrated_artifact_cross_check.__doc__ or ""
    assert "enforce_companion_byte_pins=True" in doc_str
    assert "structured-only" in doc_str.lower()
    assert "unpinned_prose_verified=False" in doc_str
    assert "deep_companion_thresholds_verified=False" in doc_str
    assert "PARTIAL_STRUCTURED_ONLY_PROSE_UNVERIFIED" in doc_str
    assert "NOT" in doc_str and "universal free-form prose coverage" in doc_str
    assert "PARTIAL_DIAGNOSTIC_BYTE_PINS_DISABLED" not in doc_str
    assert "partial_threshold_diagnostic_passed" not in doc_str
    assert "on ANY reversed/contradictory comparator" not in doc_str


def test_25_round10_sol_r905_ensc_and_gp2_four_state_u95_archive_isolation() -> None:
    """Round-10 Closure (Audit R9-05, P1): Strict 4-state archive-isolation discipline for EnSC and GP2
    teratoma U95 calculation and labeling in BOTH record_id AND archive_sha256 trusted_evidence_store lookup modes:
      - Case 1 (internally conflicting or invalid archive): official teratoma_onesided_95pct_u95_pct=None,
        official counts=None, u95_derivation_source='WITHHELD_INTERNAL_ARCHIVE_CONFLICT', promotion_authorized=False.
      - Case 2 (missing/incomplete archived roster): official teratoma_onesided_95pct_u95_pct=None,
        u95_derivation_source='UNVERIFIED_AGGREGATE_HOLD_ONLY', provisional_unverified_aggregate_u95_pct populated, HOLD.
      - Case 3 (internally valid archive + 100% matched caller): official U95 & counts strictly from archive,
        u95_derivation_source='ARCHIVED_PER_ANIMAL_ROSTER_VERIFIED', caller_roster_reconciliation_status='MATCHED',
        caller_reported_unverified_u95_pct=None.
      - Case 4 (internally valid archive + caller mismatch — e.g. caller-only positive 1/20, missing caller row 0/19,
        altered field, malformed caller roster): official U95 & counts STRICTLY from authenticated archive (ZERO caller
        contamination!), u95_derivation_source='AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT',
        caller_roster_reconciliation_status='CONFLICT_CALLER_MISMATCH', caller_reported_unverified_u95_pct isolated
        separately when parseable, promotion_authorized=False.
    """
    v49 = _load_verifier()
    manifest = json.loads(SHARED_MANIFEST_PATH.read_text(encoding="utf-8"))

    def _rekey_store(store: dict[str, Any], lookup_mode: str) -> dict[str, Any]:
        if lookup_mode == "record_id":
            return {rec["record_id"]: copy.deepcopy(rec) for rec in store.values()}
        assert lookup_mode == "archive_sha256"
        return {rec["archive_sha256"]: copy.deepcopy(rec) for rec in store.values()}

    for lookup_mode in ("record_id", "archive_sha256"):
        # =====================================================================
        # EnSC Probe 1 (Audit R9-05): Verified archive 0/20 + caller-only positive (1/20 in caller)
        # MUST keep official teratoma_onesided_95pct_u95_pct == 13.9108 (NOT 21.6106)!
        # =====================================================================
        for caller_agg_ev in (0, 1):
            wl_cpos, raw_store_cpos = _make_wetlab_ensc_and_store(v49)
            wl_cpos["teratoma_events"] = caller_agg_ev
            wl_cpos["per_animal_teratoma_outcomes"] = copy.deepcopy(wl_cpos["per_animal_teratoma_outcomes"])
            wl_cpos["per_animal_teratoma_outcomes"][0]["tumor_detected"] = True
            store_cpos = _rekey_store(raw_store_cpos, lookup_mode)
            out_cpos = v49.evaluate_gate35_ensc_p19_singlepass(
                wl_cpos, trusted_evidence_store=store_cpos, canonical_manifest=manifest,
            )
            assert out_cpos["decision"] == "FAIL", f"[{lookup_mode}] {out_cpos}"
            assert out_cpos["bank_qualified"] is False
            assert out_cpos["promotion_authorized"] is False
            assert out_cpos["teratoma_onesided_95pct_u95_pct"] == pytest.approx(13.9108, abs=1e-4)
            assert out_cpos["verified_distinct_canonical_animals"] == 20
            assert out_cpos["derived_teratoma_events"] == 0
            assert out_cpos["u95_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"
            assert out_cpos["caller_roster_reconciliation_status"] == "CONFLICT_CALLER_MISMATCH"
            assert out_cpos["caller_reported_unverified_u95_pct"] == pytest.approx(21.6106, abs=1e-4)
            assert out_cpos["provisional_unverified_aggregate_u95_pct"] is None
            assert any("ROSTER" in f or "OUTCOME" in f for f in out_cpos["failures"])

        # =====================================================================
        # EnSC Probe 2 (Audit R9-05): Verified archive 0/20 + missing caller row (0/19 in caller)
        # MUST keep official teratoma_onesided_95pct_u95_pct == 13.9108 (NOT 14.5869)!
        # =====================================================================
        for caller_agg_n in (20, 19):
            wl_drop, raw_store_drop = _make_wetlab_ensc_and_store(v49)
            wl_drop["teratoma_n"] = caller_agg_n
            wl_drop["per_animal_teratoma_outcomes"] = copy.deepcopy(wl_drop["per_animal_teratoma_outcomes"][:-1])
            store_drop = _rekey_store(raw_store_drop, lookup_mode)
            out_drop = v49.evaluate_gate35_ensc_p19_singlepass(
                wl_drop, trusted_evidence_store=store_drop, canonical_manifest=manifest,
            )
            assert out_drop["decision"] == "FAIL", f"[{lookup_mode}] {out_drop}"
            assert out_drop["bank_qualified"] is False
            assert out_drop["promotion_authorized"] is False
            assert out_drop["teratoma_onesided_95pct_u95_pct"] == pytest.approx(13.9108, abs=1e-4)
            assert out_drop["verified_distinct_canonical_animals"] == 20
            assert out_drop["derived_teratoma_events"] == 0
            assert out_drop["u95_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"
            assert out_drop["caller_roster_reconciliation_status"] == "CONFLICT_CALLER_MISMATCH"
            assert out_drop["caller_reported_unverified_u95_pct"] == pytest.approx(14.5869, abs=1e-4)
            assert out_drop["provisional_unverified_aggregate_u95_pct"] is None

        # EnSC Probe 2b: Malformed caller roster & altered caller followup_weeks -> official 13.9108, caller conflict!
        wl_malf, raw_store_malf = _make_wetlab_ensc_and_store(v49)
        wl_malf["per_animal_teratoma_outcomes"] = "NOT_A_VALID_ROSTER"
        out_malf = v49.evaluate_gate35_ensc_p19_singlepass(
            wl_malf, trusted_evidence_store=_rekey_store(raw_store_malf, lookup_mode), canonical_manifest=manifest,
        )
        assert out_malf["decision"] == "FAIL" and out_malf["promotion_authorized"] is False
        assert out_malf["teratoma_onesided_95pct_u95_pct"] == pytest.approx(13.9108, abs=1e-4)
        assert out_malf["u95_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"
        assert out_malf["caller_roster_reconciliation_status"] == "CONFLICT_CALLER_MISMATCH"
        assert out_malf["caller_reported_unverified_u95_pct"] is None

        wl_altwk, raw_store_altwk = _make_wetlab_ensc_and_store(v49)
        wl_altwk["per_animal_teratoma_outcomes"] = copy.deepcopy(wl_altwk["per_animal_teratoma_outcomes"])
        wl_altwk["per_animal_teratoma_outcomes"][2]["followup_weeks"] = 34.0
        out_altwk = v49.evaluate_gate35_ensc_p19_singlepass(
            wl_altwk, trusted_evidence_store=_rekey_store(raw_store_altwk, lookup_mode), canonical_manifest=manifest,
        )
        assert out_altwk["decision"] == "FAIL" and out_altwk["promotion_authorized"] is False
        assert out_altwk["teratoma_onesided_95pct_u95_pct"] == pytest.approx(13.9108, abs=1e-4)
        assert out_altwk["u95_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"
        assert out_altwk["caller_roster_reconciliation_status"] == "CONFLICT_CALLER_MISMATCH"
        assert "FAIL_ENSC_PER_ANIMAL_ROSTER_FIELD_MISMATCH" in out_altwk["failures"]

        # =====================================================================
        # EnSC Probe 3 (Audit R9-05): Internally conflicting or invalid archive
        # MUST withhold official U95 completely (None) & label WITHHELD_INTERNAL_ARCHIVE_CONFLICT!
        # =====================================================================
        base_en, _ = _make_wetlab_ensc_and_store(v49)
        base_rows = base_en["per_animal_teratoma_outcomes"]

        alt_pos_rows = copy.deepcopy(base_rows)
        alt_pos_rows[0]["tumor_detected"] = True
        alt_wk_rows = copy.deepcopy(base_rows)
        alt_wk_rows[0]["followup_weeks"] = 34.0
        dup_arch_rows = copy.deepcopy(base_rows)
        dup_arch_rows[19]["animal_id"] = "ENSC_M01"
        bad_id_rows = copy.deepcopy(base_rows)
        bad_id_rows[0]["animal_id"] = "ENSC\u200b-M01"
        malformed_row_rows: list[Any] = copy.deepcopy(base_rows)
        malformed_row_rows[0] = "NOT_A_DICT_ROW"

        conflict_cases = [
            ("alias_0v1_outcome", {"extra_cur_fields": {"per_animal_exposures": alt_pos_rows}}),
            ("alias_followup_diff", {"extra_cur_fields": {"per_animal_exposures": alt_wk_rows}}),
            ("dup_canonical_id", {"archived_teratoma_outcomes": dup_arch_rows}),
            ("invalid_archive_id", {"archived_teratoma_outcomes": bad_id_rows}),
            ("malformed_archive_row", {"archived_teratoma_outcomes": malformed_row_rows}),
            ("agg_0_vs_roster_1", {"archived_teratoma_outcomes": alt_pos_rows}),
        ]
        for label, kw in conflict_cases:
            wl_cf, raw_store_cf = _make_wetlab_ensc_and_store(v49, **kw)
            out_cf = v49.evaluate_gate35_ensc_p19_singlepass(
                wl_cf, trusted_evidence_store=_rekey_store(raw_store_cf, lookup_mode), canonical_manifest=manifest,
            )
            assert out_cf["decision"] == "FAIL", f"[{lookup_mode}:{label}] {out_cf}"
            assert out_cf["bank_qualified"] is False
            assert out_cf["promotion_authorized"] is False
            assert out_cf["teratoma_onesided_95pct_u95_pct"] is None, f"[{lookup_mode}:{label}] {out_cf}"
            assert out_cf["verified_distinct_canonical_animals"] is None
            assert out_cf["derived_teratoma_events"] is None
            assert out_cf["provisional_unverified_aggregate_u95_pct"] is None
            assert out_cf["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
            assert out_cf["u95_derivation_source"] != "ARCHIVED_PER_ANIMAL_ROSTER_VERIFIED"

        # =====================================================================
        # EnSC Probe 4 (Audit R9-05): Clean matched control (0/20 archive == 0/20 caller)
        # =====================================================================
        wl_ok, raw_store_ok = _make_wetlab_ensc_and_store(v49)
        out_ok = v49.evaluate_gate35_ensc_p19_singlepass(
            wl_ok, trusted_evidence_store=_rekey_store(raw_store_ok, lookup_mode), canonical_manifest=manifest,
        )
        assert out_ok["decision"] == "PASS", f"[{lookup_mode}] {out_ok}"
        assert out_ok["bank_qualified"] is True
        assert out_ok["promotion_authorized"] is True
        assert out_ok["teratoma_onesided_95pct_u95_pct"] == pytest.approx(13.9108, abs=1e-4)
        assert out_ok["verified_distinct_canonical_animals"] == 20
        assert out_ok["derived_teratoma_events"] == 0
        assert out_ok["u95_derivation_source"] == "ARCHIVED_PER_ANIMAL_ROSTER_VERIFIED"
        assert out_ok["caller_roster_reconciliation_status"] == "MATCHED"
        assert out_ok["caller_reported_unverified_u95_pct"] is None
        assert out_ok["provisional_unverified_aggregate_u95_pct"] is None

        # EnSC Probe 5: Missing archived per-animal roster (Case 2 HOLD control)
        wl_hold, raw_store_hold = _make_wetlab_ensc_and_store(v49, drop_cur_fields=("per_animal_teratoma_outcomes",))
        out_hold = v49.evaluate_gate35_ensc_p19_singlepass(
            wl_hold, trusted_evidence_store=_rekey_store(raw_store_hold, lookup_mode), canonical_manifest=manifest,
        )
        assert out_hold["decision"] == "HOLD" and out_hold["promotion_authorized"] is False
        assert out_hold["teratoma_onesided_95pct_u95_pct"] is None
        assert out_hold["u95_derivation_source"] == "UNVERIFIED_AGGREGATE_HOLD_ONLY"
        assert out_hold["provisional_unverified_aggregate_u95_pct"] == pytest.approx(13.9108, abs=1e-4)

        # EnSC Probe 6: Internally valid 1/20 archive contradicted by 0/20 caller -> archive 21.6106% wins!
        wl_lie, raw_store_lie = _make_wetlab_ensc_and_store(
            v49, archived_teratoma_outcomes=alt_pos_rows, extra_cur_fields={"teratoma_events": 1},
        )
        out_lie = v49.evaluate_gate35_ensc_p19_singlepass(
            wl_lie, trusted_evidence_store=_rekey_store(raw_store_lie, lookup_mode), canonical_manifest=manifest,
        )
        assert out_lie["decision"] == "FAIL" and out_lie["promotion_authorized"] is False
        assert out_lie["teratoma_onesided_95pct_u95_pct"] == pytest.approx(21.6106, abs=1e-4)
        assert out_lie["verified_distinct_canonical_animals"] == 20
        assert out_lie["derived_teratoma_events"] == 1
        assert out_lie["u95_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"
        assert out_lie["caller_roster_reconciliation_status"] == "CONFLICT_CALLER_MISMATCH"
        assert out_lie["caller_reported_unverified_u95_pct"] == pytest.approx(13.9108, abs=1e-4)

        # =====================================================================
        # GP2 Symmetry Probes (Audit R9-05): Zero caller contamination & withhold on internal archive conflict!
        # =====================================================================
        wl_g_cpos, raw_g_cpos = _make_wetlab_gp2_and_store(v49)
        wl_g_cpos["per_animal_exposures"] = copy.deepcopy(wl_g_cpos["per_animal_exposures"])
        wl_g_cpos["per_animal_exposures"][0]["tumor_detected"] = True
        out_g_cpos = v49.evaluate_gate35_sort_gp2(
            wl_g_cpos, trusted_evidence_store=_rekey_store(raw_g_cpos, lookup_mode), canonical_manifest=manifest,
        )
        assert out_g_cpos["decision"] == "FAIL" and out_g_cpos["bank_qualified"] is False and out_g_cpos["promotion_authorized"] is False
        assert out_g_cpos["teratoma_onesided_95pct_u95_pct"] == pytest.approx(22.0922, abs=1e-4)
        assert out_g_cpos["verified_distinct_canonical_animals"] == 12
        assert out_g_cpos["u95_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"
        assert out_g_cpos["caller_roster_reconciliation_status"] == "CONFLICT_CALLER_MISMATCH"
        assert out_g_cpos["caller_reported_unverified_u95_pct"] == pytest.approx(33.8681, abs=1e-4)

        wl_g_drop, raw_g_drop = _make_wetlab_gp2_and_store(v49)
        wl_g_drop["per_animal_exposures"] = copy.deepcopy(wl_g_drop["per_animal_exposures"][:-1])
        out_g_drop = v49.evaluate_gate35_sort_gp2(
            wl_g_drop, trusted_evidence_store=_rekey_store(raw_g_drop, lookup_mode), canonical_manifest=manifest,
        )
        assert out_g_drop["decision"] == "FAIL" and out_g_drop["bank_qualified"] is False and out_g_drop["promotion_authorized"] is False
        assert out_g_drop["teratoma_onesided_95pct_u95_pct"] == pytest.approx(22.0922, abs=1e-4)
        assert out_g_drop["verified_distinct_canonical_animals"] == 12
        assert out_g_drop["u95_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"
        assert out_g_drop["caller_roster_reconciliation_status"] == "CONFLICT_CALLER_MISMATCH"
        assert out_g_drop["caller_reported_unverified_u95_pct"] == pytest.approx(23.8404, abs=1e-4)

        wl_g_cf, raw_g_cf = _make_wetlab_gp2_and_store(
            v49, extra_rec_fields={"animal_ids": [f"ALT-M{i:02d}" for i in range(1, 13)]},
        )
        out_g_cf = v49.evaluate_gate35_sort_gp2(
            wl_g_cf, trusted_evidence_store=_rekey_store(raw_g_cf, lookup_mode), canonical_manifest=manifest,
        )
        assert out_g_cf["decision"] == "FAIL" and out_g_cf["bank_qualified"] is False
        assert out_g_cf["teratoma_onesided_95pct_u95_pct"] is None
        assert out_g_cf["verified_distinct_canonical_animals"] is None
        assert out_g_cf["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"

        wl_g_ok, raw_g_ok = _make_wetlab_gp2_and_store(v49)
        out_g_ok = v49.evaluate_gate35_sort_gp2(
            wl_g_ok, trusted_evidence_store=_rekey_store(raw_g_ok, lookup_mode), canonical_manifest=manifest,
        )
        assert out_g_ok["decision"] == "PASS_GP2_INTERMEDIATE_BANK_QUALIFIED"
        assert out_g_ok["bank_qualified"] is True and out_g_ok["promotion_authorized"] is False
        assert out_g_ok["teratoma_onesided_95pct_u95_pct"] == pytest.approx(22.0922, abs=1e-4)
        assert out_g_ok["verified_distinct_canonical_animals"] == 12
        assert out_g_ok["u95_derivation_source"] == "ARCHIVED_PER_ANIMAL_ROSTER_VERIFIED"
        assert out_g_ok["caller_roster_reconciliation_status"] == "MATCHED"
        assert out_g_ok["caller_reported_unverified_u95_pct"] is None

    # Side contract five_state_u95_derivation_sources alignment check
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    sc_ensc_g = sc["arm_z_ensc_and_gins_contract"]["arm_z_ensc_lead"]["mandatory_rt1_engineering_gates"]
    assert sc_ensc_g["five_state_u95_derivation_sources"] == {
        "verified_matched": "ARCHIVED_PER_ANIMAL_ROSTER_VERIFIED",
        "valid_archive_caller_conflict": "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT",
        "internal_archive_conflict_withheld": "WITHHELD_INTERNAL_ARCHIVE_CONFLICT",
        "incomplete_archive_with_independent_fail_withheld": "WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL",
        "missing_or_incomplete_archive_hold_only": "UNVERIFIED_AGGREGATE_HOLD_ONLY",
    }


def test_26_round11_sol_r1006_r1007_incomplete_archive_hold_and_gp2_order_insensitive() -> None:
    """Round-11 Closure (Audit R10-06 & Audit R10-07, both P2):
    In BOTH record_id AND archive_sha256 trusted_evidence_store lookup modes:
      1. Audit R10-06 (Archive completeness BEFORE absent-field caller comparison):
         Removing ONE outcome field (omitted AND None) — or another required per-animal field
         (followup_weeks, challenge_dose_cells/dose_cells, lot_id) — from ONE archived animal row
         in EnSC OR GP2 while caller supplies complete valid rows MUST return governed HOLD
         (NOT FAIL!), bank_qualified=False, promotion_authorized=False,
         teratoma_onesided_95pct_u95_pct is None, u95_derivation_source == 'UNVERIFIED_AGGREGATE_HOLD_ONLY',
         with aggregate estimate isolated in provisional_unverified_aggregate_u95_pct.
      2. Audit R10-06 (NEVER pair FAIL with *_HOLD_ONLY):
         Removing teratoma_detected/tumor_detected on archived animal #1 PLUS introducing an
         independent corroborated conflict on animal #2 (e.g., caller-vs-archive followup_weeks
         mismatch, caller-vs-archive positive teratoma_detected=True on animal #2, or independent
         non-teratoma hard fail) MUST return FAIL, bank_qualified=False, promotion_authorized=False,
         teratoma_onesided_95pct_u95_pct is None, provisional_unverified_aggregate_u95_pct is None,
         and u95_derivation_source == 'WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL'
         (NEVER any *_HOLD_ONLY label!).
      3. Audit R10-07 (GP2 roster comparison order-insensitive by canonical animal ID):
         Reversing AND randomly permuting the 12 caller rows in GP2 (and reversing a second archive
         alias) MUST return PASS_GP2_INTERMEDIATE_BANK_QUALIFIED (bank_qualified=True,
         promotion_authorized=False, teratoma_onesided_95pct_u95_pct == 22.0922,
         u95_derivation_source == 'ARCHIVED_PER_ANIMAL_ROSTER_VERIFIED',
         caller_roster_reconciliation_status == 'MATCHED'), while changing ANY single field on
         1 reversed caller row (or tampering 1 field on the reversed archive alias) MUST FAIL closed!
    """
    v49 = _load_verifier()
    manifest = json.loads(SHARED_MANIFEST_PATH.read_text(encoding="utf-8"))

    def _rekey_store(store: dict[str, Any], lookup_mode: str) -> dict[str, Any]:
        if lookup_mode == "record_id":
            return {rec["record_id"]: copy.deepcopy(rec) for rec in store.values()}
        assert lookup_mode == "archive_sha256"
        return {rec["archive_sha256"]: copy.deepcopy(rec) for rec in store.values()}

    base_en, _ = _make_wetlab_ensc_and_store(v49)
    base_gp2, _ = _make_wetlab_gp2_and_store(v49)

    for lookup_mode in ("record_id", "archive_sha256"):
        # =====================================================================
        # 1. Audit R10-06: Missing / None outcome (and missing followup/dose/lot)
        #    on 1 archived animal while caller is 100% complete -> governed HOLD!
        # =====================================================================
        # 1a) EnSC: tumor_detected omitted AND tumor_detected=None on animal #1
        for mode_label, mutator in (
            ("omitted_outcome", lambda r: r.pop("tumor_detected", None)),
            ("none_outcome", lambda r: r.__setitem__("tumor_detected", None)),
            ("none_teratoma_detected_alias", lambda r: (r.pop("tumor_detected", None), r.__setitem__("teratoma_detected", None))),
            ("omitted_followup_weeks", lambda r: r.pop("followup_weeks", None)),
            ("omitted_challenge_dose_cells", lambda r: r.pop("challenge_dose_cells", None)),
            ("omitted_lot_id", lambda r: r.pop("lot_id", None)),
        ):
            arch_rows = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
            mutator(arch_rows[0])
            wl_en, raw_store_en = _make_wetlab_ensc_and_store(v49, archived_teratoma_outcomes=arch_rows)
            # Caller keeps complete valid 20-animal roster (with tumor_detected=False on all 20)!
            out_en = v49.evaluate_gate35_ensc_p19_singlepass(
                wl_en, trusted_evidence_store=_rekey_store(raw_store_en, lookup_mode), canonical_manifest=manifest,
            )
            assert out_en["verdict"] == "HOLD" and out_en["decision"] == "HOLD", f"[EnSC:{lookup_mode}:{mode_label}] {out_en}"
            assert out_en["bank_qualified"] is False
            assert out_en["promotion_authorized"] is False
            assert out_en["failures"] == [], f"[EnSC:{lookup_mode}:{mode_label}] unexpected failures: {out_en['failures']}"
            assert out_en["holds"], f"[EnSC:{lookup_mode}:{mode_label}] expected holds"
            assert out_en["teratoma_onesided_95pct_u95_pct"] is None
            assert out_en["verified_distinct_canonical_animals"] is None
            assert out_en["derived_teratoma_events"] is None
            assert out_en["u95_derivation_source"] == "UNVERIFIED_AGGREGATE_HOLD_ONLY"
            assert out_en["provisional_unverified_aggregate_u95_pct"] == pytest.approx(13.9108, abs=1e-4)

        # 1b) GP2: tumor_detected omitted AND tumor_detected=None (plus followup/dose/lot) on animal #1
        for mode_label, mutator in (
            ("omitted_outcome", lambda r: r.pop("tumor_detected", None)),
            ("none_outcome", lambda r: r.__setitem__("tumor_detected", None)),
            ("none_teratoma_detected_alias", lambda r: (r.pop("tumor_detected", None), r.__setitem__("teratoma_detected", None))),
            ("omitted_followup_weeks", lambda r: r.pop("followup_weeks", None)),
            ("omitted_dose_cells", lambda r: r.pop("dose_cells", None)),
            ("omitted_lot_id", lambda r: r.pop("lot_id", None)),
        ):
            arch_g_rows = copy.deepcopy(base_gp2["per_animal_exposures"])
            mutator(arch_g_rows[0])
            wl_g, raw_store_g = _make_wetlab_gp2_and_store(v49, archived_exposures=arch_g_rows)
            # Caller keeps complete valid 12-animal roster!
            out_g = v49.evaluate_gate35_sort_gp2(
                wl_g, trusted_evidence_store=_rekey_store(raw_store_g, lookup_mode), canonical_manifest=manifest,
            )
            assert out_g["verdict"] == "HOLD" and out_g["decision"] == "HOLD", f"[GP2:{lookup_mode}:{mode_label}] {out_g}"
            assert out_g["bank_qualified"] is False
            assert out_g["intermediate_bank_qualified"] is False
            assert out_g["promotion_authorized"] is False
            assert out_g["failures"] == [], f"[GP2:{lookup_mode}:{mode_label}] unexpected failures: {out_g['failures']}"
            assert out_g["holds"], f"[GP2:{lookup_mode}:{mode_label}] expected holds"
            assert out_g["teratoma_onesided_95pct_u95_pct"] is None
            assert out_g["verified_distinct_canonical_animals"] is None
            assert out_g["verified_min_animal_dose_cells"] is None
            assert out_g["u95_derivation_source"] == "UNVERIFIED_AGGREGATE_HOLD_ONLY"
            assert out_g["provisional_unverified_aggregate_u95_pct"] == pytest.approx(22.0922, abs=1e-4)

        # =====================================================================
        # 2. Audit R10-06: Missing outcome on archived animal #1 PLUS independent
        #    corroborated conflict on animal #2 (or independent gate fail)
        #    -> FAIL + NEVER *_HOLD_ONLY (WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL)!
        # =====================================================================
        # 2a) EnSC: animal #1 omits outcome in archive + animal #2 caller conflict (followup_weeks & tumor_detected=True)
        for omit_kind in ("omit", "none"):
            for conflict_kind in ("followup_mismatch_animal2", "outcome_positive_animal2", "independent_pulse2_fail"):
                arch_rows_c = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
                if omit_kind == "omit":
                    arch_rows_c[0].pop("tumor_detected", None)
                else:
                    arch_rows_c[0]["tumor_detected"] = None
                extra_cur: dict[str, Any] = {}
                wl_ec, raw_store_ec = _make_wetlab_ensc_and_store(
                    v49,
                    archived_teratoma_outcomes=arch_rows_c,
                    extra_cur_fields=extra_cur,
                )
                wl_ec["per_animal_teratoma_outcomes"] = copy.deepcopy(wl_ec["per_animal_teratoma_outcomes"])
                if conflict_kind == "followup_mismatch_animal2":
                    wl_ec["per_animal_teratoma_outcomes"][1]["followup_weeks"] = 34.0
                elif conflict_kind == "outcome_positive_animal2":
                    wl_ec["per_animal_teratoma_outcomes"][1]["tumor_detected"] = True
                else:
                    wl_ec["functional_maturation_record"]["pulse2_si"] = 1.1
                out_ec = v49.evaluate_gate35_ensc_p19_singlepass(
                    wl_ec, trusted_evidence_store=_rekey_store(raw_store_ec, lookup_mode), canonical_manifest=manifest,
                )
                assert out_ec["verdict"] == "FAIL" and out_ec["decision"] == "FAIL", f"[EnSC:{lookup_mode}:{omit_kind}:{conflict_kind}] {out_ec}"
                assert out_ec["bank_qualified"] is False
                assert out_ec["promotion_authorized"] is False
                assert out_ec["teratoma_onesided_95pct_u95_pct"] is None
                assert out_ec["verified_distinct_canonical_animals"] is None
                assert out_ec["derived_teratoma_events"] is None
                assert out_ec["provisional_unverified_aggregate_u95_pct"] is None
                assert out_ec["u95_derivation_source"] == "WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL"
                assert not out_ec["u95_derivation_source"].endswith("_HOLD_ONLY")
                assert out_ec["failures"]

        # 2b) GP2: animal #1 omits outcome in archive + animal #2 caller conflict (followup_weeks & tumor_detected=True) or independent fail
        for omit_kind in ("omit", "none"):
            for conflict_kind in ("followup_mismatch_animal2", "outcome_positive_animal2", "independent_kd_fail"):
                arch_g_c = copy.deepcopy(base_gp2["per_animal_exposures"])
                if omit_kind == "omit":
                    arch_g_c[0].pop("tumor_detected", None)
                else:
                    arch_g_c[0]["tumor_detected"] = None
                wl_gc, raw_store_gc = _make_wetlab_gp2_and_store(v49, archived_exposures=arch_g_c)
                wl_gc["per_animal_exposures"] = copy.deepcopy(wl_gc["per_animal_exposures"])
                if conflict_kind == "followup_mismatch_animal2":
                    wl_gc["per_animal_exposures"][1]["followup_weeks"] = 34.0
                elif conflict_kind == "outcome_positive_animal2":
                    wl_gc["per_animal_exposures"][1]["tumor_detected"] = True
                else:
                    wl_gc["kd_gp2_nM"] = 12.0
                out_gc = v49.evaluate_gate35_sort_gp2(
                    wl_gc, trusted_evidence_store=_rekey_store(raw_store_gc, lookup_mode), canonical_manifest=manifest,
                )
                assert out_gc["verdict"] == "FAIL" and out_gc["decision"] == "FAIL", f"[GP2:{lookup_mode}:{omit_kind}:{conflict_kind}] {out_gc}"
                assert out_gc["bank_qualified"] is False
                assert out_gc["intermediate_bank_qualified"] is False
                assert out_gc["promotion_authorized"] is False
                assert out_gc["teratoma_onesided_95pct_u95_pct"] is None
                assert out_gc["verified_distinct_canonical_animals"] is None
                assert out_gc["verified_min_animal_dose_cells"] is None
                assert out_gc["provisional_unverified_aggregate_u95_pct"] is None
                assert out_gc["u95_derivation_source"] == "WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL"
                assert not out_gc["u95_derivation_source"].endswith("_HOLD_ONLY")
                assert out_gc["failures"]

        # =====================================================================
        # 3. Audit R10-07: GP2 roster comparison order-insensitive by canonical ID!
        #    Reversing AND randomly permuting the 12 caller rows + reversing a
        #    second archive alias MUST PASS; changing 1 field on 1 reversed row
        #    MUST still FAIL closed!
        # =====================================================================
        # 3a) Reversed 12 caller rows + reversed second archive alias (per_animal_teratoma_outcomes) -> PASS!
        rev_alias_rows = [dict(r) for r in reversed(base_gp2["per_animal_exposures"])]
        wl_g_rev, raw_store_g_rev = _make_wetlab_gp2_and_store(
            v49, extra_rec_fields={"per_animal_teratoma_outcomes": rev_alias_rows},
        )
        wl_g_rev["per_animal_exposures"] = [dict(r) for r in reversed(wl_g_rev["per_animal_exposures"])]
        out_g_rev = v49.evaluate_gate35_sort_gp2(
            wl_g_rev, trusted_evidence_store=_rekey_store(raw_store_g_rev, lookup_mode), canonical_manifest=manifest,
        )
        assert out_g_rev["decision"] == "PASS_GP2_INTERMEDIATE_BANK_QUALIFIED", f"[{lookup_mode}] {out_g_rev}"
        assert out_g_rev["bank_qualified"] is True
        assert out_g_rev["intermediate_bank_qualified"] is True
        assert out_g_rev["promotion_authorized"] is False
        assert out_g_rev["teratoma_onesided_95pct_u95_pct"] == pytest.approx(22.0922, abs=1e-4)
        assert out_g_rev["verified_distinct_canonical_animals"] == 12
        assert out_g_rev["u95_derivation_source"] == "ARCHIVED_PER_ANIMAL_ROSTER_VERIFIED"
        assert out_g_rev["caller_roster_reconciliation_status"] == "MATCHED"
        assert out_g_rev["caller_reported_unverified_u95_pct"] is None

        # 3b) Randomly permuted (deterministic seed) 12 caller rows -> PASS!
        rng = random.Random(20261202)
        for _perm_idx in range(3):
            wl_g_perm, raw_store_g_perm = _make_wetlab_gp2_and_store(v49)
            perm_rows = [dict(r) for r in wl_g_perm["per_animal_exposures"]]
            rng.shuffle(perm_rows)
            wl_g_perm["per_animal_exposures"] = perm_rows
            out_g_perm = v49.evaluate_gate35_sort_gp2(
                wl_g_perm, trusted_evidence_store=_rekey_store(raw_store_g_perm, lookup_mode), canonical_manifest=manifest,
            )
            assert out_g_perm["decision"] == "PASS_GP2_INTERMEDIATE_BANK_QUALIFIED", f"[{lookup_mode}] {out_g_perm}"
            assert out_g_perm["bank_qualified"] is True and out_g_perm["promotion_authorized"] is False
            assert out_g_perm["teratoma_onesided_95pct_u95_pct"] == pytest.approx(22.0922, abs=1e-4)
            assert out_g_perm["u95_derivation_source"] == "ARCHIVED_PER_ANIMAL_ROSTER_VERIFIED"
            assert out_g_perm["caller_roster_reconciliation_status"] == "MATCHED"

        # 3c) Changing ANY single field on 1 reversed GP2 caller row MUST STILL FAIL CLOSED!
        for field_label, field_mut in (
            ("followup_weeks_34", lambda r: r.__setitem__("followup_weeks", 34.0)),
            ("dose_cells_2e7", lambda r: r.__setitem__("dose_cells", 20_000_000)),
            ("tumor_detected_true", lambda r: r.__setitem__("tumor_detected", True)),
            ("lot_id_wrong", lambda r: r.__setitem__("lot_id", "WRONG_LOT_999")),
            ("raw_id_spelling_dash", lambda r: r.__setitem__("animal_id", r["animal_id"].replace("_", "-"))),
        ):
            wl_g_bad, raw_store_g_bad = _make_wetlab_gp2_and_store(v49)
            rev_bad_rows = [dict(r) for r in reversed(wl_g_bad["per_animal_exposures"])]
            field_mut(rev_bad_rows[4])
            wl_g_bad["per_animal_exposures"] = rev_bad_rows
            out_g_bad = v49.evaluate_gate35_sort_gp2(
                wl_g_bad, trusted_evidence_store=_rekey_store(raw_store_g_bad, lookup_mode), canonical_manifest=manifest,
            )
            assert out_g_bad["decision"] == "FAIL", f"[{lookup_mode}:{field_label}] {out_g_bad}"
            assert out_g_bad["bank_qualified"] is False and out_g_bad["promotion_authorized"] is False
            assert out_g_bad["teratoma_onesided_95pct_u95_pct"] == pytest.approx(22.0922, abs=1e-4)
            assert out_g_bad["u95_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"
            assert out_g_bad["caller_roster_reconciliation_status"] == "CONFLICT_CALLER_MISMATCH"

        # 3d) Tampering 1 field on the reversed second archive alias MUST FAIL with WITHHELD_INTERNAL_ARCHIVE_CONFLICT!
        bad_rev_alias = [dict(r) for r in reversed(base_gp2["per_animal_exposures"])]
        bad_rev_alias[2]["followup_weeks"] = 34.0
        wl_g_abad, raw_store_g_abad = _make_wetlab_gp2_and_store(
            v49, extra_rec_fields={"per_animal_teratoma_outcomes": bad_rev_alias},
        )
        out_g_abad = v49.evaluate_gate35_sort_gp2(
            wl_g_abad, trusted_evidence_store=_rekey_store(raw_store_g_abad, lookup_mode), canonical_manifest=manifest,
        )
        assert out_g_abad["decision"] == "FAIL" and out_g_abad["bank_qualified"] is False
        assert out_g_abad["teratoma_onesided_95pct_u95_pct"] is None
        assert out_g_abad["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
        assert "FAIL_GP2_ARCHIVE_ROSTER_ALIAS_CONFLICT" in out_g_abad["failures"]

    # Side contract & protocol synchronization check for Round-11 GP2 & EnSC fields
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    sc_gp2 = sc["foundry_v2_islet_sort_and_maturation_contract"]["stage4_gp2_clinimacs"]
    sc_ensc_g = sc["arm_z_ensc_and_gins_contract"]["arm_z_ensc_lead"]["mandatory_rt1_engineering_gates"]
    assert sc_gp2["per_animal_roster_order_insensitive_by_canonical_id"] is True
    assert sc_gp2["archive_completeness_before_absent_field_caller_comparison"] is True
    assert sc_gp2["fail_never_pairs_with_hold_only_u95_source"] is True
    assert sc_ensc_g["archive_completeness_before_absent_field_caller_comparison"] is True
    assert sc_ensc_g["fail_never_pairs_with_hold_only_u95_source"] is True
    assert sc_gp2["five_state_u95_derivation_sources"] == sc_ensc_g["five_state_u95_derivation_sources"]


def test_27_round12_sol_r1106_paired_archive_missing_fields_hold_vs_present_conflict_fail() -> None:
    """Round-12 Closure (Audit R11-06, P2): Paired archive representations MUST compare ONLY overlapping
    present (non-missing, non-None) values across BOTH EnSC and GP2 and BOTH record_id AND archive_sha256
    trusted_evidence_store lookup modes:
      - Pattern A: Primary archive roster omits/sets None on a required field while alias archive roster has it
        (consistent with caller) -> governed HOLD (UNVERIFIED_AGGREGATE_HOLD_ONLY, provisional U95 populated), NOT FAIL!
      - Pattern B: Primary archive roster has all fields while alias archive roster omits/sets None on a required field
        -> governed HOLD (UNVERIFIED_AGGREGATE_HOLD_ONLY, provisional U95 populated), NOT FAIL!
      - Pattern C: BOTH primary and alias archive rosters omit/set None on required fields (same animal, staggered
        across animals #1/#2, or staggered across fields, with complete OR incomplete caller) -> governed HOLD
        (UNVERIFIED_AGGREGATE_HOLD_ONLY, provisional U95 populated), NOT FAIL!
      - Pattern D (Positive conflict control): Primary and alias archive rosters BOTH present and disagreeing on
        teratoma_detected, followup_weeks, challenge_dose_cells/dose_cells, or lot_id -> FAIL
        (WITHHELD_INTERNAL_ARCHIVE_CONFLICT, official AND provisional U95 both None)!
      - Pattern E (Missing + independent present conflict): Missing field on animal #1 PLUS present disagreement on
        animal #2 (primary vs alias, archive vs caller, alias-only present vs caller, or 3-way archive rosters)
        -> FAIL (WITHHELD_INTERNAL_ARCHIVE_CONFLICT or WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL, NEVER *_HOLD_ONLY,
        official AND provisional U95 both None)!
    """
    v49 = _load_verifier()
    manifest = json.loads(SHARED_MANIFEST_PATH.read_text(encoding="utf-8"))

    def _rekey_store(store: dict[str, Any], lookup_mode: str) -> dict[str, Any]:
        if lookup_mode == "record_id":
            return {rec["record_id"]: copy.deepcopy(rec) for rec in store.values()}
        assert lookup_mode == "archive_sha256"
        return {rec["archive_sha256"]: copy.deepcopy(rec) for rec in store.values()}

    base_en, _ = _make_wetlab_ensc_and_store(v49)
    base_gp2, _ = _make_wetlab_gp2_and_store(v49)

    ensc_field_mutators = (
        ("omitted_outcome", "teratoma_detected", lambda r: r.pop("tumor_detected", None)),
        ("none_outcome", "teratoma_detected", lambda r: r.__setitem__("tumor_detected", None)),
        ("omitted_followup_weeks", "followup_weeks", lambda r: r.pop("followup_weeks", None)),
        ("omitted_challenge_dose_cells", "challenge_dose_cells", lambda r: r.pop("challenge_dose_cells", None)),
        ("omitted_lot_id", "lot_id", lambda r: r.pop("lot_id", None)),
    )
    gp2_field_mutators = (
        ("omitted_outcome", "teratoma_detected", lambda r: r.pop("tumor_detected", None)),
        ("none_outcome", "teratoma_detected", lambda r: r.__setitem__("tumor_detected", None)),
        ("omitted_followup_weeks", "followup_weeks", lambda r: r.pop("followup_weeks", None)),
        ("omitted_dose_cells", "challenge_dose_cells", lambda r: r.pop("dose_cells", None)),
        ("omitted_lot_id", "lot_id", lambda r: r.pop("lot_id", None)),
    )

    for lookup_mode in ("record_id", "archive_sha256"):
        # =====================================================================
        # EnSC Patterns A, B, C -> governed HOLD (UNVERIFIED_AGGREGATE_HOLD_ONLY)
        # =====================================================================
        for m_label, expected_hold_field, mut in ensc_field_mutators:
            # Pattern A: primary omits, alias has complete valid values (reversed order too!)
            r_prim = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
            r_alias = [dict(r) for r in reversed(base_en["per_animal_teratoma_outcomes"])]
            mut(r_prim[0])
            wl_a, st_a = _make_wetlab_ensc_and_store(
                v49, archived_teratoma_outcomes=r_prim, extra_cur_fields={"per_animal_exposures": r_alias},
            )
            out_a = v49.evaluate_gate35_ensc_p19_singlepass(
                wl_a, trusted_evidence_store=_rekey_store(st_a, lookup_mode), canonical_manifest=manifest,
            )
            assert out_a["decision"] == "HOLD" and out_a["verdict"] == "HOLD", f"[EnSC:A:{lookup_mode}:{m_label}] {out_a}"
            assert out_a["bank_qualified"] is False and out_a["promotion_authorized"] is False
            assert out_a["failures"] == [], f"[EnSC:A:{lookup_mode}:{m_label}] {out_a['failures']}"
            assert f"HOLD_INCOMPLETE_ARCHIVED_PER_ANIMAL_ROSTER_FIELD:{expected_hold_field}" in out_a["holds"]
            assert out_a["teratoma_onesided_95pct_u95_pct"] is None
            assert out_a["verified_distinct_canonical_animals"] is None
            assert out_a["derived_teratoma_events"] is None
            assert out_a["u95_derivation_source"] == "UNVERIFIED_AGGREGATE_HOLD_ONLY"
            assert out_a["provisional_unverified_aggregate_u95_pct"] == pytest.approx(13.9108, abs=1e-4)

            # Pattern B: primary complete, alias omits
            r_prim_b = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
            r_alias_b = [dict(r) for r in reversed(base_en["per_animal_teratoma_outcomes"])]
            mut(r_alias_b[0])
            wl_b, st_b = _make_wetlab_ensc_and_store(
                v49, archived_teratoma_outcomes=r_prim_b, extra_cur_fields={"per_animal_exposures": r_alias_b},
            )
            out_b = v49.evaluate_gate35_ensc_p19_singlepass(
                wl_b, trusted_evidence_store=_rekey_store(st_b, lookup_mode), canonical_manifest=manifest,
            )
            assert out_b["decision"] == "HOLD" and out_b["verdict"] == "HOLD", f"[EnSC:B:{lookup_mode}:{m_label}] {out_b}"
            assert out_b["bank_qualified"] is False and out_b["promotion_authorized"] is False
            assert out_b["failures"] == [], f"[EnSC:B:{lookup_mode}:{m_label}] {out_b['failures']}"
            assert f"HOLD_INCOMPLETE_ARCHIVED_PER_ANIMAL_ROSTER_FIELD:{expected_hold_field}" in out_b["holds"]
            assert out_b["teratoma_onesided_95pct_u95_pct"] is None
            assert out_b["u95_derivation_source"] == "UNVERIFIED_AGGREGATE_HOLD_ONLY"
            assert out_b["provisional_unverified_aggregate_u95_pct"] == pytest.approx(13.9108, abs=1e-4)

        # Pattern C (EnSC): BOTH paired archive rosters omit required fields (same animal, staggered animals, staggered fields, + caller also omitting)
        for c_label, c_setup in (
            ("both_omit_same_animal", lambda a, b, c: (a[0].pop("tumor_detected", None), b[0].pop("tumor_detected", None))),
            ("both_omit_staggered_animals", lambda a, b, c: (a[0].pop("tumor_detected", None), b[1].pop("tumor_detected", None))),
            ("both_omit_staggered_fields", lambda a, b, c: (a[0].pop("tumor_detected", None), b[0].pop("followup_weeks", None))),
            ("both_none_staggered_and_caller_none", lambda a, b, c: (a[0].__setitem__("tumor_detected", None), b[1].__setitem__("tumor_detected", None), c[0].__setitem__("tumor_detected", None))),
        ):
            r_a = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
            r_b = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
            r_c = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
            c_setup(r_a, r_b, r_c)
            wl_c, st_c = _make_wetlab_ensc_and_store(
                v49, archived_teratoma_outcomes=r_a, extra_cur_fields={"per_animal_exposures": r_b},
            )
            wl_c["per_animal_teratoma_outcomes"] = r_c
            out_c = v49.evaluate_gate35_ensc_p19_singlepass(
                wl_c, trusted_evidence_store=_rekey_store(st_c, lookup_mode), canonical_manifest=manifest,
            )
            assert out_c["decision"] == "HOLD" and out_c["verdict"] == "HOLD", f"[EnSC:C:{lookup_mode}:{c_label}] {out_c}"
            assert out_c["bank_qualified"] is False and out_c["promotion_authorized"] is False
            assert out_c["failures"] == [], f"[EnSC:C:{lookup_mode}:{c_label}] {out_c['failures']}"
            assert any(h.startswith("HOLD_INCOMPLETE_ARCHIVED_PER_ANIMAL_ROSTER_FIELD:") for h in out_c["holds"])
            assert out_c["teratoma_onesided_95pct_u95_pct"] is None
            assert out_c["u95_derivation_source"] == "UNVERIFIED_AGGREGATE_HOLD_ONLY"
            assert out_c["provisional_unverified_aggregate_u95_pct"] == pytest.approx(13.9108, abs=1e-4)

        # Pattern D (EnSC positive conflict control): BOTH present and disagreeing -> FAIL + WITHHELD_INTERNAL_ARCHIVE_CONFLICT
        for d_label, d_mut in (
            ("outcome_false_vs_true", lambda r: r.__setitem__("tumor_detected", True)),
            ("followup_26_vs_34", lambda r: r.__setitem__("followup_weeks", 34.0)),
            ("dose_1e7_vs_2e7", lambda r: r.__setitem__("challenge_dose_cells", 20_000_000)),
            ("lot_mismatch", lambda r: r.__setitem__("lot_id", "WRONG_LOT_999")),
        ):
            r_d0 = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
            r_d1 = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
            d_mut(r_d1[0])
            wl_d, st_d = _make_wetlab_ensc_and_store(
                v49, archived_teratoma_outcomes=r_d0, extra_cur_fields={"per_animal_exposures": r_d1},
            )
            out_d = v49.evaluate_gate35_ensc_p19_singlepass(
                wl_d, trusted_evidence_store=_rekey_store(st_d, lookup_mode), canonical_manifest=manifest,
            )
            assert out_d["decision"] == "FAIL", f"[EnSC:D:{lookup_mode}:{d_label}] {out_d}"
            assert out_d["bank_qualified"] is False and out_d["promotion_authorized"] is False
            assert out_d["teratoma_onesided_95pct_u95_pct"] is None
            assert out_d["provisional_unverified_aggregate_u95_pct"] is None
            assert out_d["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
            assert "FAIL_ENSC_ARCHIVE_ROSTER_ALIAS_CONFLICT" in out_d["failures"]

        # Pattern E (EnSC missing + independent present conflict -> FAIL, NEVER *_HOLD_ONLY!)
        # E1: primary omits animal #1 outcome + animal #2 followup disagrees between primary (26) and alias (34) -> WITHHELD_INTERNAL_ARCHIVE_CONFLICT
        r_e1_0 = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
        r_e1_1 = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
        r_e1_0[0].pop("tumor_detected", None)
        r_e1_1[1]["followup_weeks"] = 34.0
        wl_e1, st_e1 = _make_wetlab_ensc_and_store(
            v49, archived_teratoma_outcomes=r_e1_0, extra_cur_fields={"per_animal_exposures": r_e1_1},
        )
        out_e1 = v49.evaluate_gate35_ensc_p19_singlepass(
            wl_e1, trusted_evidence_store=_rekey_store(st_e1, lookup_mode), canonical_manifest=manifest,
        )
        assert out_e1["decision"] == "FAIL" and out_e1["teratoma_onesided_95pct_u95_pct"] is None
        assert out_e1["provisional_unverified_aggregate_u95_pct"] is None
        assert out_e1["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
        assert not out_e1["u95_derivation_source"].endswith("_HOLD_ONLY")

        # E2: primary omits animal #1 outcome, alias has False, caller disagrees on animal #2 followup (34) -> WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL
        r_e2_0 = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
        r_e2_1 = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
        r_e2_0[0].pop("tumor_detected", None)
        wl_e2, st_e2 = _make_wetlab_ensc_and_store(
            v49, archived_teratoma_outcomes=r_e2_0, extra_cur_fields={"per_animal_exposures": r_e2_1},
        )
        wl_e2["per_animal_teratoma_outcomes"] = copy.deepcopy(wl_e2["per_animal_teratoma_outcomes"])
        wl_e2["per_animal_teratoma_outcomes"][1]["followup_weeks"] = 34.0
        out_e2 = v49.evaluate_gate35_ensc_p19_singlepass(
            wl_e2, trusted_evidence_store=_rekey_store(st_e2, lookup_mode), canonical_manifest=manifest,
        )
        assert out_e2["decision"] == "FAIL" and out_e2["teratoma_onesided_95pct_u95_pct"] is None
        assert out_e2["provisional_unverified_aggregate_u95_pct"] is None
        assert out_e2["u95_derivation_source"] == "WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL"
        assert not out_e2["u95_derivation_source"].endswith("_HOLD_ONLY")

        # E3: primary omits animal #1 followup, alias has 34.0, caller has 26.0 -> alias-vs-caller present conflict CAUGHT!
        r_e3_0 = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
        r_e3_1 = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
        r_e3_0[0].pop("followup_weeks", None)
        r_e3_1[0]["followup_weeks"] = 34.0
        wl_e3, st_e3 = _make_wetlab_ensc_and_store(
            v49, archived_teratoma_outcomes=r_e3_0, extra_cur_fields={"per_animal_exposures": r_e3_1},
        )
        out_e3 = v49.evaluate_gate35_ensc_p19_singlepass(
            wl_e3, trusted_evidence_store=_rekey_store(st_e3, lookup_mode), canonical_manifest=manifest,
        )
        assert out_e3["decision"] == "FAIL" and out_e3["teratoma_onesided_95pct_u95_pct"] is None
        assert out_e3["provisional_unverified_aggregate_u95_pct"] is None
        assert out_e3["u95_derivation_source"] == "WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL"

        # E4: 3-way archive rosters (r0 omits animal #1 followup, r1 has 26.0, r2 has 34.0) -> pairwise conflict CAUGHT!
        r_e4_0 = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
        r_e4_1 = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
        r_e4_2 = copy.deepcopy(base_en["per_animal_teratoma_outcomes"])
        r_e4_0[0].pop("followup_weeks", None)
        r_e4_2[0]["followup_weeks"] = 34.0
        wl_e4, st_e4 = _make_wetlab_ensc_and_store(
            v49,
            archived_teratoma_outcomes=r_e4_0,
            extra_cur_fields={"per_animal_exposures": r_e4_1, "teratoma_animal_outcomes": r_e4_2},
        )
        out_e4 = v49.evaluate_gate35_ensc_p19_singlepass(
            wl_e4, trusted_evidence_store=_rekey_store(st_e4, lookup_mode), canonical_manifest=manifest,
        )
        assert out_e4["decision"] == "FAIL" and out_e4["teratoma_onesided_95pct_u95_pct"] is None
        assert out_e4["provisional_unverified_aggregate_u95_pct"] is None
        assert out_e4["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"

        # =====================================================================
        # GP2 Patterns A, B, C -> governed HOLD (UNVERIFIED_AGGREGATE_HOLD_ONLY)
        # =====================================================================
        for m_label, expected_hold_field, mut in gp2_field_mutators:
            # Pattern A: primary omits, alias has complete valid values (reversed order too!)
            g_prim = copy.deepcopy(base_gp2["per_animal_exposures"])
            g_alias = [dict(r) for r in reversed(base_gp2["per_animal_exposures"])]
            mut(g_prim[0])
            wl_ga, st_ga = _make_wetlab_gp2_and_store(
                v49, archived_exposures=g_prim, extra_rec_fields={"per_animal_teratoma_outcomes": g_alias},
            )
            out_ga = v49.evaluate_gate35_sort_gp2(
                wl_ga, trusted_evidence_store=_rekey_store(st_ga, lookup_mode), canonical_manifest=manifest,
            )
            assert out_ga["decision"] == "HOLD" and out_ga["verdict"] == "HOLD", f"[GP2:A:{lookup_mode}:{m_label}] {out_ga}"
            assert out_ga["bank_qualified"] is False and out_ga["intermediate_bank_qualified"] is False
            assert out_ga["promotion_authorized"] is False
            assert out_ga["failures"] == [], f"[GP2:A:{lookup_mode}:{m_label}] {out_ga['failures']}"
            assert f"HOLD_INCOMPLETE_ARCHIVED_PER_ANIMAL_ROSTER_FIELD:{expected_hold_field}" in out_ga["holds"]
            assert out_ga["teratoma_onesided_95pct_u95_pct"] is None
            assert out_ga["verified_distinct_canonical_animals"] is None
            assert out_ga["verified_min_animal_dose_cells"] is None
            assert out_ga["u95_derivation_source"] == "UNVERIFIED_AGGREGATE_HOLD_ONLY"
            assert out_ga["provisional_unverified_aggregate_u95_pct"] == pytest.approx(22.0922, abs=1e-4)

            # Pattern B: primary complete, alias omits
            g_prim_b = copy.deepcopy(base_gp2["per_animal_exposures"])
            g_alias_b = [dict(r) for r in reversed(base_gp2["per_animal_exposures"])]
            mut(g_alias_b[0])
            wl_gb, st_gb = _make_wetlab_gp2_and_store(
                v49, archived_exposures=g_prim_b, extra_rec_fields={"per_animal_teratoma_outcomes": g_alias_b},
            )
            out_gb = v49.evaluate_gate35_sort_gp2(
                wl_gb, trusted_evidence_store=_rekey_store(st_gb, lookup_mode), canonical_manifest=manifest,
            )
            assert out_gb["decision"] == "HOLD" and out_gb["verdict"] == "HOLD", f"[GP2:B:{lookup_mode}:{m_label}] {out_gb}"
            assert out_gb["bank_qualified"] is False and out_gb["intermediate_bank_qualified"] is False
            assert out_gb["promotion_authorized"] is False
            assert out_gb["failures"] == [], f"[GP2:B:{lookup_mode}:{m_label}] {out_gb['failures']}"
            assert f"HOLD_INCOMPLETE_ARCHIVED_PER_ANIMAL_ROSTER_FIELD:{expected_hold_field}" in out_gb["holds"]
            assert out_gb["teratoma_onesided_95pct_u95_pct"] is None
            assert out_gb["u95_derivation_source"] == "UNVERIFIED_AGGREGATE_HOLD_ONLY"
            assert out_gb["provisional_unverified_aggregate_u95_pct"] == pytest.approx(22.0922, abs=1e-4)

        # Pattern C (GP2): BOTH paired archive rosters omit required fields (same animal, staggered animals, staggered fields, + caller also omitting)
        for c_label, c_setup in (
            ("both_omit_same_animal", lambda a, b, c: (a[0].pop("tumor_detected", None), b[0].pop("tumor_detected", None))),
            ("both_omit_staggered_animals", lambda a, b, c: (a[0].pop("tumor_detected", None), b[1].pop("tumor_detected", None))),
            ("both_omit_staggered_fields", lambda a, b, c: (a[0].pop("tumor_detected", None), b[0].pop("followup_weeks", None))),
            ("both_none_staggered_and_caller_none", lambda a, b, c: (a[0].__setitem__("tumor_detected", None), b[1].__setitem__("tumor_detected", None), c[0].__setitem__("tumor_detected", None))),
        ):
            g_a = copy.deepcopy(base_gp2["per_animal_exposures"])
            g_b = copy.deepcopy(base_gp2["per_animal_exposures"])
            g_c = copy.deepcopy(base_gp2["per_animal_exposures"])
            c_setup(g_a, g_b, g_c)
            wl_gc, st_gc = _make_wetlab_gp2_and_store(
                v49, archived_exposures=g_a, extra_rec_fields={"per_animal_teratoma_outcomes": g_b},
            )
            wl_gc["per_animal_exposures"] = g_c
            out_gc = v49.evaluate_gate35_sort_gp2(
                wl_gc, trusted_evidence_store=_rekey_store(st_gc, lookup_mode), canonical_manifest=manifest,
            )
            assert out_gc["decision"] == "HOLD" and out_gc["verdict"] == "HOLD", f"[GP2:C:{lookup_mode}:{c_label}] {out_gc}"
            assert out_gc["bank_qualified"] is False and out_gc["intermediate_bank_qualified"] is False
            assert out_gc["promotion_authorized"] is False
            assert out_gc["failures"] == [], f"[GP2:C:{lookup_mode}:{c_label}] {out_gc['failures']}"
            assert any(h.startswith("HOLD_INCOMPLETE_ARCHIVED_PER_ANIMAL_ROSTER_FIELD:") for h in out_gc["holds"])
            assert out_gc["teratoma_onesided_95pct_u95_pct"] is None
            assert out_gc["u95_derivation_source"] == "UNVERIFIED_AGGREGATE_HOLD_ONLY"
            assert out_gc["provisional_unverified_aggregate_u95_pct"] == pytest.approx(22.0922, abs=1e-4)

        # Pattern D (GP2 positive conflict control): BOTH present and disagreeing -> FAIL + WITHHELD_INTERNAL_ARCHIVE_CONFLICT
        for d_label, d_mut in (
            ("outcome_false_vs_true", lambda r: r.__setitem__("tumor_detected", True)),
            ("followup_26_vs_34", lambda r: r.__setitem__("followup_weeks", 34.0)),
            ("dose_1e7_vs_2e7", lambda r: r.__setitem__("dose_cells", 20_000_000)),
            ("lot_mismatch", lambda r: r.__setitem__("lot_id", "WRONG_LOT_999")),
        ):
            g_d0 = copy.deepcopy(base_gp2["per_animal_exposures"])
            g_d1 = copy.deepcopy(base_gp2["per_animal_exposures"])
            d_mut(g_d1[0])
            wl_gd, st_gd = _make_wetlab_gp2_and_store(
                v49, archived_exposures=g_d0, extra_rec_fields={"per_animal_teratoma_outcomes": g_d1},
            )
            out_gd = v49.evaluate_gate35_sort_gp2(
                wl_gd, trusted_evidence_store=_rekey_store(st_gd, lookup_mode), canonical_manifest=manifest,
            )
            assert out_gd["decision"] == "FAIL", f"[GP2:D:{lookup_mode}:{d_label}] {out_gd}"
            assert out_gd["bank_qualified"] is False and out_gd["promotion_authorized"] is False
            assert out_gd["teratoma_onesided_95pct_u95_pct"] is None
            assert out_gd["provisional_unverified_aggregate_u95_pct"] is None
            assert out_gd["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
            assert "FAIL_GP2_ARCHIVE_ROSTER_ALIAS_CONFLICT" in out_gd["failures"]

        # Pattern E (GP2 missing + independent present conflict -> FAIL, NEVER *_HOLD_ONLY!)
        # E1: primary omits animal #1 outcome + animal #2 followup disagrees between primary (26) and alias (34)
        g_e1_0 = copy.deepcopy(base_gp2["per_animal_exposures"])
        g_e1_1 = copy.deepcopy(base_gp2["per_animal_exposures"])
        g_e1_0[0].pop("tumor_detected", None)
        g_e1_1[1]["followup_weeks"] = 34.0
        wl_ge1, st_ge1 = _make_wetlab_gp2_and_store(
            v49, archived_exposures=g_e1_0, extra_rec_fields={"per_animal_teratoma_outcomes": g_e1_1},
        )
        out_ge1 = v49.evaluate_gate35_sort_gp2(
            wl_ge1, trusted_evidence_store=_rekey_store(st_ge1, lookup_mode), canonical_manifest=manifest,
        )
        assert out_ge1["decision"] == "FAIL" and out_ge1["teratoma_onesided_95pct_u95_pct"] is None
        assert out_ge1["provisional_unverified_aggregate_u95_pct"] is None
        assert out_ge1["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
        assert not out_ge1["u95_derivation_source"].endswith("_HOLD_ONLY")

        # E2: primary omits animal #1 outcome, alias has False, caller disagrees on animal #2 followup (34)
        g_e2_0 = copy.deepcopy(base_gp2["per_animal_exposures"])
        g_e2_1 = copy.deepcopy(base_gp2["per_animal_exposures"])
        g_e2_0[0].pop("tumor_detected", None)
        wl_ge2, st_ge2 = _make_wetlab_gp2_and_store(
            v49, archived_exposures=g_e2_0, extra_rec_fields={"per_animal_teratoma_outcomes": g_e2_1},
        )
        wl_ge2["per_animal_exposures"] = copy.deepcopy(wl_ge2["per_animal_exposures"])
        wl_ge2["per_animal_exposures"][1]["followup_weeks"] = 34.0
        out_ge2 = v49.evaluate_gate35_sort_gp2(
            wl_ge2, trusted_evidence_store=_rekey_store(st_ge2, lookup_mode), canonical_manifest=manifest,
        )
        assert out_ge2["decision"] == "FAIL" and out_ge2["teratoma_onesided_95pct_u95_pct"] is None
        assert out_ge2["provisional_unverified_aggregate_u95_pct"] is None
        assert out_ge2["u95_derivation_source"] == "WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL"
        assert not out_ge2["u95_derivation_source"].endswith("_HOLD_ONLY")

        # E3: primary omits animal #1 followup, alias has 34.0, caller has 26.0 -> alias-vs-caller present conflict CAUGHT!
        g_e3_0 = copy.deepcopy(base_gp2["per_animal_exposures"])
        g_e3_1 = copy.deepcopy(base_gp2["per_animal_exposures"])
        g_e3_0[0].pop("followup_weeks", None)
        g_e3_1[0]["followup_weeks"] = 34.0
        wl_ge3, st_ge3 = _make_wetlab_gp2_and_store(
            v49, archived_exposures=g_e3_0, extra_rec_fields={"per_animal_teratoma_outcomes": g_e3_1},
        )
        out_ge3 = v49.evaluate_gate35_sort_gp2(
            wl_ge3, trusted_evidence_store=_rekey_store(st_ge3, lookup_mode), canonical_manifest=manifest,
        )
        assert out_ge3["decision"] == "FAIL" and out_ge3["teratoma_onesided_95pct_u95_pct"] is None
        assert out_ge3["provisional_unverified_aggregate_u95_pct"] is None
        assert out_ge3["u95_derivation_source"] == "WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL"

        # E4: 3-way GP2 archive rosters (r0 omits animal #1 followup, r1 has 26.0, r2 has 34.0) -> pairwise conflict CAUGHT!
        g_e4_0 = copy.deepcopy(base_gp2["per_animal_exposures"])
        g_e4_1 = copy.deepcopy(base_gp2["per_animal_exposures"])
        g_e4_2 = copy.deepcopy(base_gp2["per_animal_exposures"])
        g_e4_0[0].pop("followup_weeks", None)
        g_e4_2[0]["followup_weeks"] = 34.0
        wl_ge4, st_ge4 = _make_wetlab_gp2_and_store(
            v49,
            archived_exposures=g_e4_0,
            extra_rec_fields={"per_animal_teratoma_outcomes": g_e4_1, "teratoma_animal_outcomes": g_e4_2},
        )
        out_ge4 = v49.evaluate_gate35_sort_gp2(
            wl_ge4, trusted_evidence_store=_rekey_store(st_ge4, lookup_mode), canonical_manifest=manifest,
        )
        assert out_ge4["decision"] == "FAIL" and out_ge4["teratoma_onesided_95pct_u95_pct"] is None
        assert out_ge4["provisional_unverified_aggregate_u95_pct"] is None
        assert out_ge4["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"

        # GP2 paired study-level follow-up aliases: None + 26.0 -> governed HOLD; 26.0 + 30.0 -> FAIL!
        wl_gwk_h, st_gwk_h = _make_wetlab_gp2_and_store(
            v49, extra_rec_fields={"teratoma_followup_weeks": None, "followup_weeks": 26.0},
        )
        out_gwk_h = v49.evaluate_gate35_sort_gp2(
            wl_gwk_h, trusted_evidence_store=_rekey_store(st_gwk_h, lookup_mode), canonical_manifest=manifest,
        )
        assert out_gwk_h["decision"] == "HOLD" and out_gwk_h["failures"] == []
        assert out_gwk_h["u95_derivation_source"] == "UNVERIFIED_AGGREGATE_HOLD_ONLY"
        assert out_gwk_h["provisional_unverified_aggregate_u95_pct"] == pytest.approx(22.0922, abs=1e-4)

        wl_gwk_f, st_gwk_f = _make_wetlab_gp2_and_store(
            v49, extra_rec_fields={"teratoma_followup_weeks": 26.0, "followup_weeks": 30.0},
        )
        out_gwk_f = v49.evaluate_gate35_sort_gp2(
            wl_gwk_f, trusted_evidence_store=_rekey_store(st_gwk_f, lookup_mode), canonical_manifest=manifest,
        )
        assert out_gwk_f["decision"] == "FAIL" and out_gwk_f["provisional_unverified_aggregate_u95_pct"] is None
        assert out_gwk_f["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"

    # Side contract & protocol doc Round-12/13 synchronization check
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    sc_gp2 = sc["foundry_v2_islet_sort_and_maturation_contract"]["stage4_gp2_clinimacs"]
    sc_ensc_g = sc["arm_z_ensc_and_gins_contract"]["arm_z_ensc_lead"]["mandatory_rt1_engineering_gates"]
    assert sc_gp2["paired_archive_reconciliation_overlapping_present_only"] is True
    assert sc_ensc_g["paired_archive_reconciliation_overlapping_present_only"] is True
    proto_txt = PROTOCOL_DOC_PATH.read_text(encoding="utf-8")
    assert '"schema_version": "gate37_canonical_thresholds_v0.9.0_r14"' in proto_txt
    assert '"paired_archive_reconciliation_overlapping_present_only": true' in proto_txt


def test_28_round13_sol_r1205_common_study_level_followup_alias_validator_ensc_and_gp2() -> None:
    """Round-13 Closure (Audit R12-05, P1): Common study-level follow-up alias validator
    (_audit_study_level_followup_aliases) enforced identically across BOTH EnSC and GP2,
    across BOTH archive and caller payloads, and across ALL 3 trusted_evidence_store
    lookup configurations (record_id, archive_sha256, both) + synthetic tier:
      1. Archive canonical vs alias study follow-up disagreeing by 4 weeks (both >= 26 wk
         AND below 26 wk) -> FAIL (WITHHELD_INTERNAL_ARCHIVE_CONFLICT, official & provisional U95 None).
      2. Archive study follow-up alias explicitly None (or all study-level follow-up keys omitted/null)
         -> governed HOLD (HOLD_INCOMPLETE_ARCHIVED_STUDY_FOLLOWUP_ALIAS, UNVERIFIED_AGGREGATE_HOLD_ONLY,
         official U95 None, provisional U95 populated, promotion_authorized=False, bank_qualified=False).
      3. Archive explicit None study follow-up alias + independent FAIL -> FAIL
         (WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL, NEVER *_HOLD_ONLY, official & provisional U95 None).
      4. Caller canonical vs alias study follow-up disagreeing by 4 weeks (clean archive) -> FAIL
         (AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT, CONFLICT_CALLER_MISMATCH, official U95 strictly archive-derived).
      5. Caller alias explicitly None while archive has present value -> FAIL
         (CALLER_STUDY_FOLLOWUP_ALIAS_NULL_OR_MISMATCH, AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT,
         official U95 strictly archive-derived).
      6. Non-numeric / boolean / non-finite / out-of-range values & study-vs-animal floor overstatement -> FAIL.
      7. Consistent matching canonical + alias in both archive & caller -> PASS
         (ARCHIVED_PER_ANIMAL_ROSTER_VERIFIED, MATCHED).
      8. Other study-level teratoma aliases (challenge dose, host strain, teratoma_n, teratoma_events,
         teratoma_lot_id) reconciled identically across EnSC & GP2.
    """
    v49 = _load_verifier()
    manifest = json.loads(SHARED_MANIFEST_PATH.read_text(encoding="utf-8"))

    def _rekey_store_3way(store: dict[str, Any], lookup_mode: str) -> dict[str, Any]:
        if lookup_mode == "record_id":
            return {rec["record_id"]: copy.deepcopy(rec) for rec in store.values()}
        if lookup_mode == "archive_sha256":
            return {rec["archive_sha256"]: copy.deepcopy(rec) for rec in store.values()}
        assert lookup_mode == "both"
        out: dict[str, Any] = {}
        for rec in store.values():
            out[rec["record_id"]] = copy.deepcopy(rec)
            out[rec["archive_sha256"]] = copy.deepcopy(rec)
        return out

    def _ensc_30wk_roster(base_rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
        return [{**r, "followup_weeks": 30.0} for r in base_rows]

    def _gp2_30wk_roster(base_rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
        return [{**r, "followup_weeks": 30.0} for r in base_rows]

    alias_keys = (
        "followup_weeks",
        "study_followup_weeks",
        "teratoma_observation_weeks",
        "observation_weeks",
    )

    base_en, _ = _make_wetlab_ensc_and_store(v49)
    base_gp2, _ = _make_wetlab_gp2_and_store(v49)
    en_rows_30 = _ensc_30wk_roster(base_en["per_animal_teratoma_outcomes"])
    gp2_rows_30 = _gp2_30wk_roster(base_gp2["per_animal_exposures"])

    for lookup_mode in ("record_id", "archive_sha256", "both"):
        # =====================================================================
        # 1. Archive canonical vs alias disagreeing by 4 weeks -> FAIL
        #    (WITHHELD_INTERNAL_ARCHIVE_CONFLICT, official & provisional U95 None)
        # =====================================================================
        for ak in alias_keys:
            # 1a) EnSC archive: 26.0 vs 30.0 (both >= 26.0) and 26.0 vs 22.0
            for a_canon, a_alt in ((26.0, 30.0), (26.0, 22.0)):
                wl_e, st_e = _make_wetlab_ensc_and_store(
                    v49, extra_cur_fields={"teratoma_followup_weeks": a_canon, ak: a_alt},
                )
                out_e = v49.evaluate_gate35_ensc_p19_singlepass(
                    wl_e, trusted_evidence_store=_rekey_store_3way(st_e, lookup_mode), canonical_manifest=manifest,
                )
                assert out_e["decision"] == "FAIL" and out_e["verdict"] == "FAIL", f"[EnSC:arch_4wk:{lookup_mode}:{ak}:{a_canon}/{a_alt}] {out_e}"
                assert out_e["bank_qualified"] is False and out_e["promotion_authorized"] is False
                assert out_e["teratoma_onesided_95pct_u95_pct"] is None
                assert out_e["provisional_unverified_aggregate_u95_pct"] is None
                assert out_e["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
                assert "FAIL_ENSC_ARCHIVE_STUDY_FOLLOWUP_ALIAS_CONFLICT" in out_e["failures"]

            # 1b) GP2 archive: 26.0 vs 30.0 (both >= 26.0) and 26.0 vs 22.0
            for a_canon, a_alt in ((26.0, 30.0), (26.0, 22.0)):
                wl_g, st_g = _make_wetlab_gp2_and_store(
                    v49, extra_rec_fields={"teratoma_followup_weeks": a_canon, ak: a_alt},
                )
                out_g = v49.evaluate_gate35_sort_gp2(
                    wl_g, trusted_evidence_store=_rekey_store_3way(st_g, lookup_mode), canonical_manifest=manifest,
                )
                assert out_g["decision"] == "FAIL" and out_g["verdict"] == "FAIL", f"[GP2:arch_4wk:{lookup_mode}:{ak}:{a_canon}/{a_alt}] {out_g}"
                assert out_g["bank_qualified"] is False and out_g["promotion_authorized"] is False
                assert out_g["teratoma_onesided_95pct_u95_pct"] is None
                assert out_g["provisional_unverified_aggregate_u95_pct"] is None
                assert out_g["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
                assert "FAIL_GP2_ARCHIVE_STUDY_FOLLOWUP_ALIAS_CONFLICT" in out_g["failures"]

        # 1c) Both values >= 26.0 AND <= 30.0 animal floor (30.0 vs 26.0) so ONLY alias conflict triggers!
        wl_e30, st_e30 = _make_wetlab_ensc_and_store(
            v49,
            archived_teratoma_outcomes=en_rows_30,
            extra_cur_fields={"teratoma_followup_weeks": 30.0, "followup_weeks": 26.0},
        )
        wl_e30["teratoma_followup_weeks"] = 30.0
        wl_e30["per_animal_teratoma_outcomes"] = copy.deepcopy(en_rows_30)
        out_e30 = v49.evaluate_gate35_ensc_p19_singlepass(
            wl_e30, trusted_evidence_store=_rekey_store_3way(st_e30, lookup_mode), canonical_manifest=manifest,
        )
        assert out_e30["decision"] == "FAIL" and out_e30["teratoma_onesided_95pct_u95_pct"] is None
        assert out_e30["provisional_unverified_aggregate_u95_pct"] is None
        assert out_e30["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
        assert "FAIL_ENSC_ARCHIVE_STUDY_FOLLOWUP_ALIAS_CONFLICT" in out_e30["failures"]

        wl_g30, st_g30 = _make_wetlab_gp2_and_store(
            v49,
            archived_exposures=gp2_rows_30,
            extra_rec_fields={"teratoma_followup_weeks": 30.0, "followup_weeks": 26.0},
        )
        wl_g30["teratoma_followup_weeks"] = 30.0
        wl_g30["per_animal_exposures"] = copy.deepcopy(gp2_rows_30)
        out_g30 = v49.evaluate_gate35_sort_gp2(
            wl_g30, trusted_evidence_store=_rekey_store_3way(st_g30, lookup_mode), canonical_manifest=manifest,
        )
        assert out_g30["decision"] == "FAIL" and out_g30["teratoma_onesided_95pct_u95_pct"] is None
        assert out_g30["provisional_unverified_aggregate_u95_pct"] is None
        assert out_g30["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
        assert "FAIL_GP2_ARCHIVE_STUDY_FOLLOWUP_ALIAS_CONFLICT" in out_g30["failures"]

        # =====================================================================
        # 2. Archive study follow-up alias set to None (or all omitted/null)
        #    -> governed HOLD (UNVERIFIED_AGGREGATE_HOLD_ONLY, official U95 None)
        # =====================================================================
        archive_none_cases = (
            ("canon_26_alias_none", {"teratoma_followup_weeks": 26.0, "followup_weeks": None}),
            ("canon_none_alias_26", {"teratoma_followup_weeks": None, "followup_weeks": 26.0}),
            ("canon_26_obs_none", {"teratoma_followup_weeks": 26.0, "observation_weeks": None}),
            ("canon_none_only", {"teratoma_followup_weeks": None}),
        )
        for case_nm, arch_ovr in archive_none_cases:
            wl_en_h, st_en_h = _make_wetlab_ensc_and_store(v49, extra_cur_fields=arch_ovr)
            out_en_h = v49.evaluate_gate35_ensc_p19_singlepass(
                wl_en_h, trusted_evidence_store=_rekey_store_3way(st_en_h, lookup_mode), canonical_manifest=manifest,
            )
            assert out_en_h["decision"] == "HOLD" and out_en_h["verdict"] == "HOLD", f"[EnSC:arch_none:{lookup_mode}:{case_nm}] {out_en_h}"
            assert out_en_h["bank_qualified"] is False and out_en_h["promotion_authorized"] is False
            assert out_en_h["failures"] == []
            assert "HOLD_INCOMPLETE_ARCHIVED_STUDY_FOLLOWUP_ALIAS" in out_en_h["holds"]
            assert out_en_h["teratoma_onesided_95pct_u95_pct"] is None
            assert out_en_h["u95_derivation_source"] == "UNVERIFIED_AGGREGATE_HOLD_ONLY"
            assert out_en_h["provisional_unverified_aggregate_u95_pct"] == pytest.approx(13.9108, abs=1e-4)

            wl_gp_h, st_gp_h = _make_wetlab_gp2_and_store(v49, extra_rec_fields=arch_ovr)
            out_gp_h = v49.evaluate_gate35_sort_gp2(
                wl_gp_h, trusted_evidence_store=_rekey_store_3way(st_gp_h, lookup_mode), canonical_manifest=manifest,
            )
            assert out_gp_h["decision"] == "HOLD" and out_gp_h["verdict"] == "HOLD", f"[GP2:arch_none:{lookup_mode}:{case_nm}] {out_gp_h}"
            assert out_gp_h["bank_qualified"] is False and out_gp_h["intermediate_bank_qualified"] is False
            assert out_gp_h["promotion_authorized"] is False
            assert out_gp_h["failures"] == []
            assert "HOLD_INCOMPLETE_ARCHIVED_STUDY_FOLLOWUP_ALIAS" in out_gp_h["holds"]
            assert out_gp_h["teratoma_onesided_95pct_u95_pct"] is None
            assert out_gp_h["u95_derivation_source"] == "UNVERIFIED_AGGREGATE_HOLD_ONLY"
            assert out_gp_h["provisional_unverified_aggregate_u95_pct"] == pytest.approx(22.0922, abs=1e-4)

        # 2b) Archive all study-level follow-up keys omitted completely -> governed HOLD
        wl_en_om, st_en_om = _make_wetlab_ensc_and_store(v49)
        cur_om_body = {
            k: v
            for k, v in wl_en_om["current_assay_evidence_record"].items()
            if k not in ("archive_sha256", "teratoma_followup_weeks")
        }
        cur_om_signed = v49.make_signed_evidence_record(cur_om_body)
        old_en_sha = wl_en_om["current_assay_evidence_record"]["archive_sha256"]
        st_en_om.pop(old_en_sha, None)
        wl_en_om["current_assay_evidence_record"] = copy.deepcopy(cur_om_signed)
        st_en_om[cur_om_signed["record_id"]] = copy.deepcopy(cur_om_signed)
        out_en_om = v49.evaluate_gate35_ensc_p19_singlepass(
            wl_en_om, trusted_evidence_store=_rekey_store_3way(st_en_om, lookup_mode), canonical_manifest=manifest,
        )
        assert out_en_om["decision"] == "HOLD" and out_en_om["failures"] == []
        assert "HOLD_INCOMPLETE_ARCHIVED_STUDY_FOLLOWUP_ALIAS" in out_en_om["holds"]
        assert out_en_om["teratoma_onesided_95pct_u95_pct"] is None
        assert out_en_om["u95_derivation_source"] == "UNVERIFIED_AGGREGATE_HOLD_ONLY"

        wl_gp_om, st_gp_om = _make_wetlab_gp2_and_store(v49)
        gp_om_body = {
            k: v
            for k, v in wl_gp_om["lot_evidence_record"].items()
            if k not in ("archive_sha256", "teratoma_followup_weeks")
        }
        gp_om_signed = v49.make_signed_evidence_record(gp_om_body)
        old_gp_sha = wl_gp_om["lot_evidence_record"]["archive_sha256"]
        st_gp_om.pop(old_gp_sha, None)
        wl_gp_om["lot_evidence_record"] = copy.deepcopy(gp_om_signed)
        st_gp_om[gp_om_signed["record_id"]] = copy.deepcopy(gp_om_signed)
        out_gp_om = v49.evaluate_gate35_sort_gp2(
            wl_gp_om, trusted_evidence_store=_rekey_store_3way(st_gp_om, lookup_mode), canonical_manifest=manifest,
        )
        assert out_gp_om["decision"] == "HOLD" and out_gp_om["failures"] == []
        assert "HOLD_INCOMPLETE_ARCHIVED_STUDY_FOLLOWUP_ALIAS" in out_gp_om["holds"]
        assert out_gp_om["teratoma_onesided_95pct_u95_pct"] is None
        assert out_gp_om["u95_derivation_source"] == "UNVERIFIED_AGGREGATE_HOLD_ONLY"

        # =====================================================================
        # 3. Archive explicit None study follow-up alias + independent FAIL
        #    -> FAIL with WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL (NEVER *_HOLD_ONLY!)
        # =====================================================================
        wl_en_mf, st_en_mf = _make_wetlab_ensc_and_store(
            v49, extra_cur_fields={"teratoma_followup_weeks": 26.0, "followup_weeks": None},
        )
        wl_en_mf["teratoma_followup_weeks"] = 30.0
        out_en_mf = v49.evaluate_gate35_ensc_p19_singlepass(
            wl_en_mf, trusted_evidence_store=_rekey_store_3way(st_en_mf, lookup_mode), canonical_manifest=manifest,
        )
        assert out_en_mf["decision"] == "FAIL" and out_en_mf["teratoma_onesided_95pct_u95_pct"] is None
        assert out_en_mf["provisional_unverified_aggregate_u95_pct"] is None
        assert out_en_mf["u95_derivation_source"] == "WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL"
        assert not out_en_mf["u95_derivation_source"].endswith("_HOLD_ONLY")

        wl_gp_mf, st_gp_mf = _make_wetlab_gp2_and_store(
            v49, extra_rec_fields={"teratoma_followup_weeks": 26.0, "followup_weeks": None},
        )
        wl_gp_mf["teratoma_followup_weeks"] = 30.0
        out_gp_mf = v49.evaluate_gate35_sort_gp2(
            wl_gp_mf, trusted_evidence_store=_rekey_store_3way(st_gp_mf, lookup_mode), canonical_manifest=manifest,
        )
        assert out_gp_mf["decision"] == "FAIL" and out_gp_mf["teratoma_onesided_95pct_u95_pct"] is None
        assert out_gp_mf["provisional_unverified_aggregate_u95_pct"] is None
        assert out_gp_mf["u95_derivation_source"] == "WITHHELD_INCOMPLETE_ARCHIVE_WITH_INDEPENDENT_FAIL"
        assert not out_gp_mf["u95_derivation_source"].endswith("_HOLD_ONLY")

        # =====================================================================
        # 4. Caller canonical vs alias disagreeing by 4 weeks (clean archive)
        #    -> FAIL (AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT, archive U95 preserved!)
        # =====================================================================
        for ak in alias_keys:
            # 4a) EnSC caller 26.0 vs 30.0 and 26.0 vs 22.0
            for c_alt in (30.0, 22.0):
                wl_ec, st_ec = _make_wetlab_ensc_and_store(v49)
                wl_ec[ak] = c_alt
                out_ec = v49.evaluate_gate35_ensc_p19_singlepass(
                    wl_ec, trusted_evidence_store=_rekey_store_3way(st_ec, lookup_mode), canonical_manifest=manifest,
                )
                assert out_ec["decision"] == "FAIL" and out_ec["verdict"] == "FAIL", f"[EnSC:caller_4wk:{lookup_mode}:{ak}:{c_alt}] {out_ec}"
                assert out_ec["bank_qualified"] is False and out_ec["promotion_authorized"] is False
                assert out_ec["teratoma_onesided_95pct_u95_pct"] == pytest.approx(13.9108, abs=1e-4)
                assert out_ec["u95_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"
                assert out_ec["caller_roster_reconciliation_status"] == "CONFLICT_CALLER_MISMATCH"
                assert "FAIL_ENSC_CALLER_STUDY_FOLLOWUP_ALIAS_CONFLICT" in out_ec["failures"]

            # 4b) GP2 caller 26.0 vs 30.0 and 26.0 vs 22.0
            for c_alt in (30.0, 22.0):
                wl_gc, st_gc = _make_wetlab_gp2_and_store(v49)
                wl_gc[ak] = c_alt
                out_gc = v49.evaluate_gate35_sort_gp2(
                    wl_gc, trusted_evidence_store=_rekey_store_3way(st_gc, lookup_mode), canonical_manifest=manifest,
                )
                assert out_gc["decision"] == "FAIL" and out_gc["verdict"] == "FAIL", f"[GP2:caller_4wk:{lookup_mode}:{ak}:{c_alt}] {out_gc}"
                assert out_gc["bank_qualified"] is False and out_gc["promotion_authorized"] is False
                assert out_gc["teratoma_onesided_95pct_u95_pct"] == pytest.approx(22.0922, abs=1e-4)
                assert out_gc["u95_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"
                assert out_gc["caller_roster_reconciliation_status"] == "CONFLICT_CALLER_MISMATCH"
                assert "FAIL_GP2_CALLER_STUDY_FOLLOWUP_ALIAS_CONFLICT" in out_gc["failures"]

        # 4c) Clean 30.0-wk archive + caller 30.0 vs 26.0 (both >= 26.0 and <= 30.0 animal floor!)
        wl_ec30, st_ec30 = _make_wetlab_ensc_and_store(
            v49, archived_teratoma_outcomes=en_rows_30, extra_cur_fields={"teratoma_followup_weeks": 30.0},
        )
        wl_ec30["teratoma_followup_weeks"] = 30.0
        wl_ec30["followup_weeks"] = 26.0
        wl_ec30["per_animal_teratoma_outcomes"] = copy.deepcopy(en_rows_30)
        out_ec30 = v49.evaluate_gate35_ensc_p19_singlepass(
            wl_ec30, trusted_evidence_store=_rekey_store_3way(st_ec30, lookup_mode), canonical_manifest=manifest,
        )
        assert out_ec30["decision"] == "FAIL" and out_ec30["teratoma_onesided_95pct_u95_pct"] == pytest.approx(13.9108, abs=1e-4)
        assert out_ec30["u95_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"

        wl_gc30, st_gc30 = _make_wetlab_gp2_and_store(
            v49, archived_exposures=gp2_rows_30, extra_rec_fields={"teratoma_followup_weeks": 30.0},
        )
        wl_gc30["teratoma_followup_weeks"] = 30.0
        wl_gc30["followup_weeks"] = 26.0
        wl_gc30["per_animal_exposures"] = copy.deepcopy(gp2_rows_30)
        out_gc30 = v49.evaluate_gate35_sort_gp2(
            wl_gc30, trusted_evidence_store=_rekey_store_3way(st_gc30, lookup_mode), canonical_manifest=manifest,
        )
        assert out_gc30["decision"] == "FAIL" and out_gc30["teratoma_onesided_95pct_u95_pct"] == pytest.approx(22.0922, abs=1e-4)
        assert out_gc30["u95_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"

        # =====================================================================
        # 5. Caller alias set to None while archive has present value -> FAIL
        #    (CALLER_STUDY_FOLLOWUP_ALIAS_NULL_OR_MISMATCH + archive-derived U95)
        # =====================================================================
        for caller_none_patch in (
            {"followup_weeks": None},
            {"study_followup_weeks": None},
            {"teratoma_followup_weeks": None, "followup_weeks": 26.0},
            {"teratoma_followup_weeks": None},
        ):
            wl_en_cn, st_en_cn = _make_wetlab_ensc_and_store(v49)
            wl_en_cn.update(caller_none_patch)
            out_en_cn = v49.evaluate_gate35_ensc_p19_singlepass(
                wl_en_cn, trusted_evidence_store=_rekey_store_3way(st_en_cn, lookup_mode), canonical_manifest=manifest,
            )
            assert out_en_cn["decision"] == "FAIL", f"[EnSC:caller_none:{lookup_mode}:{caller_none_patch}] {out_en_cn}"
            assert out_en_cn["bank_qualified"] is False and out_en_cn["promotion_authorized"] is False
            assert "CALLER_STUDY_FOLLOWUP_ALIAS_NULL_OR_MISMATCH" in out_en_cn["failures"]
            assert out_en_cn["teratoma_onesided_95pct_u95_pct"] == pytest.approx(13.9108, abs=1e-4)
            assert out_en_cn["u95_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"
            assert out_en_cn["caller_roster_reconciliation_status"] == "CONFLICT_CALLER_MISMATCH"

            wl_gp_cn, st_gp_cn = _make_wetlab_gp2_and_store(v49)
            wl_gp_cn.update(caller_none_patch)
            out_gp_cn = v49.evaluate_gate35_sort_gp2(
                wl_gp_cn, trusted_evidence_store=_rekey_store_3way(st_gp_cn, lookup_mode), canonical_manifest=manifest,
            )
            assert out_gp_cn["decision"] == "FAIL", f"[GP2:caller_none:{lookup_mode}:{caller_none_patch}] {out_gp_cn}"
            assert out_gp_cn["bank_qualified"] is False and out_gp_cn["promotion_authorized"] is False
            assert "CALLER_STUDY_FOLLOWUP_ALIAS_NULL_OR_MISMATCH" in out_gp_cn["failures"]
            assert out_gp_cn["teratoma_onesided_95pct_u95_pct"] == pytest.approx(22.0922, abs=1e-4)
            assert out_gp_cn["u95_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"
            assert out_gp_cn["caller_roster_reconciliation_status"] == "CONFLICT_CALLER_MISMATCH"

        # =====================================================================
        # 6. Consistent matching canonical + alias in BOTH archive & caller -> PASS!
        # =====================================================================
        all_match_26 = {k: 26.0 for k in v49.STUDY_TERATOMA_FOLLOWUP_ALIASES}
        wl_en_ok, st_en_ok = _make_wetlab_ensc_and_store(v49, extra_cur_fields=all_match_26)
        wl_en_ok.update(all_match_26)
        out_en_ok = v49.evaluate_gate35_ensc_p19_singlepass(
            wl_en_ok, trusted_evidence_store=_rekey_store_3way(st_en_ok, lookup_mode), canonical_manifest=manifest,
        )
        assert out_en_ok["decision"] == "PASS" and out_en_ok["verdict"] == "PASS", f"[EnSC:pass:{lookup_mode}] {out_en_ok}"
        assert out_en_ok["bank_qualified"] is True and out_en_ok["promotion_authorized"] is True
        assert out_en_ok["teratoma_onesided_95pct_u95_pct"] == pytest.approx(13.9108, abs=1e-4)
        assert out_en_ok["u95_derivation_source"] == "ARCHIVED_PER_ANIMAL_ROSTER_VERIFIED"
        assert out_en_ok["caller_roster_reconciliation_status"] == "MATCHED"

        wl_gp_ok, st_gp_ok = _make_wetlab_gp2_and_store(v49, extra_rec_fields=all_match_26)
        wl_gp_ok.update(all_match_26)
        out_gp_ok = v49.evaluate_gate35_sort_gp2(
            wl_gp_ok, trusted_evidence_store=_rekey_store_3way(st_gp_ok, lookup_mode), canonical_manifest=manifest,
        )
        assert out_gp_ok["decision"] == "PASS_GP2_INTERMEDIATE_BANK_QUALIFIED", f"[GP2:pass:{lookup_mode}] {out_gp_ok}"
        assert out_gp_ok["bank_qualified"] is True and out_gp_ok["promotion_authorized"] is False
        assert out_gp_ok["teratoma_onesided_95pct_u95_pct"] == pytest.approx(22.0922, abs=1e-4)
        assert out_gp_ok["u95_derivation_source"] == "ARCHIVED_PER_ANIMAL_ROSTER_VERIFIED"
        assert out_gp_ok["caller_roster_reconciliation_status"] == "MATCHED"

        # 6b) Consistent matching 30.0-wk canonical + alias + 30.0-wk per-animal rosters -> PASS!
        all_match_30 = {k: 30.0 for k in v49.STUDY_TERATOMA_FOLLOWUP_ALIASES}
        wl_en_ok30, st_en_ok30 = _make_wetlab_ensc_and_store(
            v49, archived_teratoma_outcomes=en_rows_30, extra_cur_fields=all_match_30,
        )
        wl_en_ok30.update(all_match_30)
        wl_en_ok30["per_animal_teratoma_outcomes"] = copy.deepcopy(en_rows_30)
        out_en_ok30 = v49.evaluate_gate35_ensc_p19_singlepass(
            wl_en_ok30, trusted_evidence_store=_rekey_store_3way(st_en_ok30, lookup_mode), canonical_manifest=manifest,
        )
        assert out_en_ok30["decision"] == "PASS" and out_en_ok30["promotion_authorized"] is True
        assert out_en_ok30["u95_derivation_source"] == "ARCHIVED_PER_ANIMAL_ROSTER_VERIFIED"

        wl_gp_ok30, st_gp_ok30 = _make_wetlab_gp2_and_store(
            v49, archived_exposures=gp2_rows_30, extra_rec_fields=all_match_30,
        )
        wl_gp_ok30.update(all_match_30)
        wl_gp_ok30["per_animal_exposures"] = copy.deepcopy(gp2_rows_30)
        out_gp_ok30 = v49.evaluate_gate35_sort_gp2(
            wl_gp_ok30, trusted_evidence_store=_rekey_store_3way(st_gp_ok30, lookup_mode), canonical_manifest=manifest,
        )
        assert out_gp_ok30["decision"] == "PASS_GP2_INTERMEDIATE_BANK_QUALIFIED" and out_gp_ok30["bank_qualified"] is True
        assert out_gp_ok30["u95_derivation_source"] == "ARCHIVED_PER_ANIMAL_ROSTER_VERIFIED"

    # =========================================================================
    # 7. Invalid types/values, study-vs-animal floor overstatement, and other
    #    study-level teratoma aliases (dose, host, n, events, teratoma_lot_id)
    # =========================================================================
    for bad_val in (True, "26", 0.0, -4.0, 10001.0, float("nan"), float("inf")):
        wl_eb, st_eb = _make_wetlab_ensc_and_store(v49)
        wl_eb["followup_weeks"] = bad_val
        out_eb = v49.evaluate_gate35_ensc_p19_singlepass(wl_eb, trusted_evidence_store=st_eb, canonical_manifest=manifest)
        assert out_eb["decision"] == "FAIL" and "FAIL_ENSC_CALLER_INVALID_STUDY_FOLLOWUP_WEEKS" in out_eb["failures"]
        assert out_eb["teratoma_onesided_95pct_u95_pct"] == pytest.approx(13.9108, abs=1e-4)
        assert out_eb["u95_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"

        wl_gb, st_gb = _make_wetlab_gp2_and_store(v49)
        wl_gb["followup_weeks"] = bad_val
        out_gb = v49.evaluate_gate35_sort_gp2(wl_gb, trusted_evidence_store=st_gb, canonical_manifest=manifest)
        assert out_gb["decision"] == "FAIL" and "FAIL_GP2_CALLER_INVALID_STUDY_FOLLOWUP_WEEKS" in out_gb["failures"]
        assert out_gb["teratoma_onesided_95pct_u95_pct"] == pytest.approx(22.0922, abs=1e-4)
        assert out_gb["u95_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"

    # Study-level follow-up exceeding per-animal floor (30.0 study vs 26.0 animals) -> FAIL!
    wl_ef, st_ef = _make_wetlab_ensc_and_store(v49, extra_cur_fields={"teratoma_followup_weeks": 30.0})
    wl_ef["teratoma_followup_weeks"] = 30.0
    out_ef = v49.evaluate_gate35_ensc_p19_singlepass(wl_ef, trusted_evidence_store=st_ef, canonical_manifest=manifest)
    assert out_ef["decision"] == "FAIL" and out_ef["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
    assert "FAIL_ENSC_ARCHIVE_STUDY_FOLLOWUP_EXCEEDS_ANIMAL_FLOOR" in out_ef["failures"]

    wl_gf, st_gf = _make_wetlab_gp2_and_store(v49, extra_rec_fields={"teratoma_followup_weeks": 30.0})
    wl_gf["teratoma_followup_weeks"] = 30.0
    out_gf = v49.evaluate_gate35_sort_gp2(wl_gf, trusted_evidence_store=st_gf, canonical_manifest=manifest)
    assert out_gf["decision"] == "FAIL" and out_gf["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
    assert "FAIL_GP2_ARCHIVE_STUDY_FOLLOWUP_EXCEEDS_ANIMAL_FLOOR" in out_gf["failures"]

    # Other study-level aliases: dose, host_strain, teratoma_n_evaluated, teratoma_event_count, teratoma_lot_id=None
    for arch_alias_conflict, fail_sub in (
        ({"challenge_dose_cells": 20_000_000}, "STUDY_DOSE_ALIAS_CONFLICT"),
        ({"host_strain": "NSG"}, "STUDY_HOST_STRAIN_ALIAS_CONFLICT"),
        ({"teratoma_n_evaluated": 24}, "STUDY_TERATOMA_N_ALIAS_CONFLICT"),
        ({"teratoma_event_count": 1}, "STUDY_TERATOMA_EVENTS_ALIAS_CONFLICT"),
    ):
        wl_eo, st_eo = _make_wetlab_ensc_and_store(v49, extra_cur_fields=arch_alias_conflict)
        out_eo = v49.evaluate_gate35_ensc_p19_singlepass(wl_eo, trusted_evidence_store=st_eo, canonical_manifest=manifest)
        assert out_eo["decision"] == "FAIL" and out_eo["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
        assert any(fail_sub in f for f in out_eo["failures"]), out_eo["failures"]

        wl_go, st_go = _make_wetlab_gp2_and_store(
            v49,
            extra_rec_fields=(
                {"tumor_challenge_dose_cells": 20_000_000}
                if "challenge_dose_cells" in arch_alias_conflict
                else arch_alias_conflict
            ),
        )
        out_go = v49.evaluate_gate35_sort_gp2(wl_go, trusted_evidence_store=st_go, canonical_manifest=manifest)
        assert out_go["decision"] == "FAIL" and out_go["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"
        assert any(fail_sub in f for f in out_go["failures"]), out_go["failures"]

    # Archive teratoma_lot_id=None -> governed HOLD (not silent PASS!)
    wl_el, st_el = _make_wetlab_ensc_and_store(v49, extra_cur_fields={"teratoma_lot_id": None})
    out_el = v49.evaluate_gate35_ensc_p19_singlepass(wl_el, trusted_evidence_store=st_el, canonical_manifest=manifest)
    assert out_el["decision"] == "HOLD" and out_el["u95_derivation_source"] == "UNVERIFIED_AGGREGATE_HOLD_ONLY"

    wl_gl, st_gl = _make_wetlab_gp2_and_store(v49, extra_rec_fields={"teratoma_lot_id": None})
    out_gl = v49.evaluate_gate35_sort_gp2(wl_gl, trusted_evidence_store=st_gl, canonical_manifest=manifest)
    assert out_gl["decision"] == "HOLD" and out_gl["u95_derivation_source"] == "UNVERIFIED_AGGREGATE_HOLD_ONLY"

    # Synthetic tier parity check: archive 4-wk disagreement -> FAIL (never SYNTHETIC_SELF_TEST_PASS!),
    # archive None alias -> HOLD, caller 4-wk disagreement -> FAIL, matching -> SYNTHETIC_SELF_TEST_PASS
    syn_en = v49._sample_valid_ensc_fixture()
    syn_en_bad_arch = copy.deepcopy(syn_en)
    syn_en_bad_arch["current_assay_evidence_record"] = v49.make_signed_evidence_record({
        **{k: v for k, v in syn_en["current_assay_evidence_record"].items() if k != "archive_sha256"},
        "teratoma_followup_weeks": 26.0,
        "followup_weeks": 30.0,
    })
    out_syn_en_fail = v49.evaluate_gate35_ensc_p19_singlepass(syn_en_bad_arch, canonical_manifest=manifest)
    assert out_syn_en_fail["decision"] == "FAIL" and out_syn_en_fail["u95_derivation_source"] == "WITHHELD_INTERNAL_ARCHIVE_CONFLICT"

    syn_en_none_arch = copy.deepcopy(syn_en)
    syn_en_none_arch["current_assay_evidence_record"] = v49.make_signed_evidence_record({
        **{k: v for k, v in syn_en["current_assay_evidence_record"].items() if k != "archive_sha256"},
        "teratoma_followup_weeks": 26.0,
        "followup_weeks": None,
    })
    out_syn_en_hold = v49.evaluate_gate35_ensc_p19_singlepass(syn_en_none_arch, canonical_manifest=manifest)
    assert out_syn_en_hold["decision"] == "HOLD" and out_syn_en_hold["u95_derivation_source"] == "UNVERIFIED_AGGREGATE_HOLD_ONLY"

    syn_en_bad_caller = {**copy.deepcopy(syn_en), "followup_weeks": 30.0}
    out_syn_en_c = v49.evaluate_gate35_ensc_p19_singlepass(syn_en_bad_caller, canonical_manifest=manifest)
    assert out_syn_en_c["decision"] == "FAIL" and out_syn_en_c["u95_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"

    syn_gp2 = v49._sample_valid_gp2_fixture()
    syn_gp2_bad_caller = {**copy.deepcopy(syn_gp2), "followup_weeks": 30.0}
    out_syn_gp2_c = v49.evaluate_gate35_sort_gp2(syn_gp2_bad_caller, canonical_manifest=manifest)
    assert out_syn_gp2_c["decision"] == "FAIL" and out_syn_gp2_c["u95_derivation_source"] == "AUTHENTICATED_ARCHIVE_ONLY_CALLER_CONFLICT"

    # Side contract, protocol doc, and verifier Round-13 self-test synchronization check
    sc = json.loads(SIDE_CONTRACT_PATH.read_text(encoding="utf-8"))
    sc_gp2 = sc["foundry_v2_islet_sort_and_maturation_contract"]["stage4_gp2_clinimacs"]
    sc_ensc_g = sc["arm_z_ensc_and_gins_contract"]["arm_z_ensc_lead"]["mandatory_rt1_engineering_gates"]
    assert sc_gp2["common_study_level_followup_alias_validator_required"] is True
    assert sc_ensc_g["common_study_level_followup_alias_validator_required"] is True
    assert sc_gp2["study_level_teratoma_followup_aliases"] == list(v49.STUDY_TERATOMA_FOLLOWUP_ALIASES)
    assert sc_ensc_g["study_level_teratoma_followup_aliases"] == list(v49.STUDY_TERATOMA_FOLLOWUP_ALIASES)
    proto_txt = PROTOCOL_DOC_PATH.read_text(encoding="utf-8")
    assert '"schema_version": "gate37_canonical_thresholds_v0.9.0_r14"' in proto_txt
    assert '"common_study_level_followup_alias_validator_required": true' in proto_txt
    receipt = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    assert receipt["executable_gate35_self_tests"]["total_self_tests_passed"] == 112


def test_29_round14_review_closure_itga1_gy024_gate5_oq012_gate34_gate37() -> None:
    """Round-14 Blind Review Closure Verification:
    (a) Live GY-024 (OFFGRID_GUARD_014) ITGA1 authority scope lock:
        Passing ITGA1 sorting ALWAYS emits PASS_COMPONENT_SORT_QUALIFICATION / COMPONENT_SORT_QUALIFICATION_ONLY /
        promotion_authorized=False / component_sort_qualified=True / clinical_release_requires_atomic_ledger=True
        (NEVER CLINICAL_LOT_RELEASE or promotion_authorized=True), and rejects ANY caller or archive attempting
        to claim CLINICAL_LOT_RELEASE or promotion_authorized=True.
    (b) Live Blueprint §7 / wetlab_contract.py OQ-012 Gate 5 enforcement in EnSC:
        k==0, explicit (n, f, eta, n_eff), eta in [0.30, 1.0], n_eff <= floor(n*f*eta), n_eff >= 299,573,228,
        75-digit Decimal U95 <= 1e-8:
        - 0 / 299,573,228 -> PASS (promotion_authorized=True)
        - 0 / 299,573,227 -> HOLD (HOLD_GATE5_OQ012_UNDERPOWERED_BELOW_299573228_EFFECTIVE_TRIALS, promotion_authorized=False)
        - 0 / 100,000     -> HOLD (promotion_authorized=False)
        - 1 / 100,000     -> FAIL (FAIL_GATE5_OQ012_NONZERO_SURVIVOR_OR_U95_GT_1E8, promotion_authorized=False)
        - 1 / 400,000,000 -> FAIL (promotion_authorized=False)
        - missing recovery/effective-denominator fields -> HOLD (HOLD_GATE5_OQ012_INCOMPLETE_RECOVERY_DENOMINATOR)
        - eta = 0.29 < 0.30 -> FAIL; exact eta = 0.30 (n=1e9, f=1.0, n_eff=3e8) -> PASS
        - n_eff > floor(n*f*eta) -> FAIL; understated u95_exact -> FAIL.
    (c) Collision-free upstream GATE-34 Dual-FailSafe enforcement + explicit rejection of live GATE-32 SHIELD
        debris recall role collision (`FAIL_DUAL_FAILSAFE_LIVE_GATE32_SHIELD_DEBRIS_ROLE_COLLISION`) and GATE-33.
    (d) Collision-free module gate_sources (`GATE-37-GP2`, `GATE-37-ITGA1`, `GATE-37-ENSC`, `GATE-37-GINS`)
        and explicit rejection of deprecated `GATE-35-*` sources across all 4 modules, plus Round-14 canonical
        SHA-256 pins and Proposal draft scientific honesty disclosures.
    """
    v49 = _load_verifier()
    manifest = json.loads(SHARED_MANIFEST_PATH.read_text(encoding="utf-8"))

    # =========================================================================
    # (a) Live GY-024 ITGA1 Non-Release Scope Lock
    # =========================================================================
    wl_it, st_it = _make_wetlab_itga1_and_store(v49)
    out_it = v49.evaluate_gate35_sort_itga1_ridge(wl_it, trusted_evidence_store=st_it, canonical_manifest=manifest)
    assert out_it["verdict"] == "PASS_COMPONENT_SORT_QUALIFICATION"
    assert out_it["decision"] == "PASS_COMPONENT_SORT_QUALIFICATION"
    assert out_it["authority_scope"] == "COMPONENT_SORT_QUALIFICATION_ONLY"
    assert out_it["promotion_authorized"] is False
    assert out_it["component_sort_qualified"] is True
    assert out_it["clinical_release_requires_atomic_ledger"] is True

    # Reject caller claiming CLINICAL_LOT_RELEASE or promotion_authorized=True
    for caller_claim in (
        {"authority_scope": "CLINICAL_LOT_RELEASE"},
        {"requested_authority_scope": "CLINICAL_LOT_RELEASE"},
        {"decision": "CLINICAL_LOT_RELEASE"},
        {"promotion_authorized": True},
    ):
        out_cc = v49.evaluate_gate35_sort_itga1_ridge(
            {**wl_it, **caller_claim}, trusted_evidence_store=st_it, canonical_manifest=manifest,
        )
        assert out_cc["decision"] == "FAIL", f"Failed to reject ITGA1 caller claim {caller_claim}: {out_cc}"
        assert out_cc["promotion_authorized"] is False
        assert out_cc["component_sort_qualified"] is False
        assert out_cc["clinical_release_requires_atomic_ledger"] is True
        assert "GY024_FAIL_ITGA1_SORT_CANNOT_CLAIM_CLINICAL_LOT_RELEASE" in out_cc["failures"]

    # Reject archive claiming CLINICAL_LOT_RELEASE or promotion_authorized=True
    for arch_claim in (
        {"authority_scope": "CLINICAL_LOT_RELEASE", "promotion_authorized": False},
        {"authority_scope": "COMPONENT_SORT_QUALIFICATION_ONLY", "promotion_authorized": True},
        {"decision": "CLINICAL_LOT_RELEASE", "authority_scope": "CLINICAL_LOT_RELEASE", "promotion_authorized": True},
    ):
        wl_ac, st_ac = _make_wetlab_itga1_and_store(v49, **arch_claim)
        out_ac = v49.evaluate_gate35_sort_itga1_ridge(wl_ac, trusted_evidence_store=st_ac, canonical_manifest=manifest)
        assert out_ac["decision"] == "FAIL", f"Failed to reject ITGA1 archive claim {arch_claim}: {out_ac}"
        assert out_ac["promotion_authorized"] is False
        assert out_ac["component_sort_qualified"] is False
        assert "GY024_FAIL_ITGA1_SORT_CANNOT_AUTHORIZE_CLINICAL_LOT_RELEASE" in out_ac["failures"]

    # =========================================================================
    # (b) Live Blueprint §7 / wetlab_contract.py OQ-012 Gate 5 in EnSC
    # =========================================================================
    assert v49.MIN_GATE5_OQ012_EFFECTIVE_TRIALS == 299_573_228
    assert v49.MIN_GATE5_SPIKE_IN_ETA == Decimal("0.30")
    assert v49.MAX_GATE5_OQ012_U95 == Decimal("1e-8")

    # 299,573,228 -> PASS
    wl_228, st_228 = _make_wetlab_ensc_and_store(
        v49, g5_k=0, g5_n=299_573_228, g5_f=1.0, g5_eta=1.0, g5_n_eff=299_573_228,
    )
    out_228 = v49.evaluate_gate35_ensc_p19_singlepass(wl_228, trusted_evidence_store=st_228, canonical_manifest=manifest)
    assert out_228["decision"] == "PASS" and out_228["promotion_authorized"] is True

    # Exact eta = 0.30 boundary with n=1e9, f=1.0, n_eff=300_000_000 -> PASS
    wl_eta30, st_eta30 = _make_wetlab_ensc_and_store(
        v49, g5_k=0, g5_n=1_000_000_000, g5_f=1.0, g5_eta=0.30, g5_n_eff=300_000_000,
    )
    out_eta30 = v49.evaluate_gate35_ensc_p19_singlepass(wl_eta30, trusted_evidence_store=st_eta30, canonical_manifest=manifest)
    assert out_eta30["decision"] == "PASS" and out_eta30["promotion_authorized"] is True

    # 299,573,227 & 0/100,000 -> governed HOLD (never PASS, never promotion_authorized!)
    for n_under in (299_573_227, 100_000):
        wl_uh, st_uh = _make_wetlab_ensc_and_store(
            v49, g5_k=0, g5_n=n_under, g5_f=1.0, g5_eta=1.0, g5_n_eff=n_under,
        )
        out_uh = v49.evaluate_gate35_ensc_p19_singlepass(wl_uh, trusted_evidence_store=st_uh, canonical_manifest=manifest)
        assert out_uh["decision"] == "HOLD" and out_uh["promotion_authorized"] is False
        assert "HOLD_GATE5_OQ012_UNDERPOWERED_BELOW_299573228_EFFECTIVE_TRIALS" in out_uh["holds"]

    # 1/100,000 & 1/400,000,000 -> FAIL
    for n_pos in (100_000, 400_000_000):
        wl_pos, st_pos = _make_wetlab_ensc_and_store(
            v49, g5_k=1, g5_n=n_pos, g5_f=1.0, g5_eta=1.0, g5_n_eff=n_pos,
        )
        out_pos = v49.evaluate_gate35_ensc_p19_singlepass(wl_pos, trusted_evidence_store=st_pos, canonical_manifest=manifest)
        assert out_pos["decision"] == "FAIL" and out_pos["promotion_authorized"] is False
        assert "FAIL_GATE5_OQ012_NONZERO_SURVIVOR_OR_U95_GT_1E8" in out_pos["failures"]

    # Missing recovery / effective-denominator fields -> HOLD_GATE5_OQ012_INCOMPLETE_RECOVERY_DENOMINATOR
    for miss_kw in ({"g5_f": None}, {"g5_eta": None}, {"g5_n_eff": None}):
        wl_mr, st_mr = _make_wetlab_ensc_and_store(v49, **miss_kw)
        out_mr = v49.evaluate_gate35_ensc_p19_singlepass(wl_mr, trusted_evidence_store=st_mr, canonical_manifest=manifest)
        assert out_mr["decision"] == "HOLD" and out_mr["promotion_authorized"] is False
        assert "HOLD_GATE5_OQ012_INCOMPLETE_RECOVERY_DENOMINATOR" in out_mr["holds"]

    # eta = 0.29 < 0.30 -> FAIL
    wl_eta29, st_eta29 = _make_wetlab_ensc_and_store(
        v49, g5_k=0, g5_n=2_000_000_000, g5_f=1.0, g5_eta=0.29, g5_n_eff=580_000_000,
    )
    out_eta29 = v49.evaluate_gate35_ensc_p19_singlepass(wl_eta29, trusted_evidence_store=st_eta29, canonical_manifest=manifest)
    assert out_eta29["decision"] == "FAIL" and out_eta29["promotion_authorized"] is False
    assert "FAIL_GATE5_OQ012_SPIKE_IN_ETA_LT_0P30" in out_eta29["failures"]

    # n_eff > floor(n * f * eta) -> FAIL
    wl_neff_hi, st_neff_hi = _make_wetlab_ensc_and_store(
        v49, g5_k=0, g5_n=1_000_000_000, g5_f=0.50, g5_eta=0.80, g5_n_eff=400_000_001,
    )
    out_neff_hi = v49.evaluate_gate35_ensc_p19_singlepass(wl_neff_hi, trusted_evidence_store=st_neff_hi, canonical_manifest=manifest)
    assert out_neff_hi["decision"] == "FAIL" and out_neff_hi["promotion_authorized"] is False
    assert "FAIL_GATE5_OQ012_EFFECTIVE_TRIALS_EXCEEDS_FLOOR_N_F_ETA" in out_neff_hi["failures"]

    # =========================================================================
    # (c) Upstream GATE-34 Enforcement + Live GATE-32 / GATE-33 Collision Rejection
    # =========================================================================
    wl_g32, st_g32 = _make_wetlab_ensc_and_store(v49, gate34_source="GATE-32")
    out_g32 = v49.evaluate_gate35_ensc_p19_singlepass(wl_g32, trusted_evidence_store=st_g32, canonical_manifest=manifest)
    assert out_g32["decision"] == "FAIL" and out_g32["promotion_authorized"] is False
    assert "FAIL_DUAL_FAILSAFE_LIVE_GATE32_SHIELD_DEBRIS_ROLE_COLLISION" in out_g32["failures"]

    wl_g33, st_g33 = _make_wetlab_ensc_and_store(v49, gate34_source="GATE-33")
    out_g33 = v49.evaluate_gate35_ensc_p19_singlepass(wl_g33, trusted_evidence_store=st_g33, canonical_manifest=manifest)
    assert out_g33["decision"] == "FAIL" and out_g33["promotion_authorized"] is False

    # =========================================================================
    # (d) Collision-Free GATE-37-* Module Gate Sources (Rejecting Deprecated GATE-35-*)
    # =========================================================================
    wl_gp2_old, st_gp2_old = _make_wetlab_gp2_and_store(v49, extra_rec_fields={"gate_source": "GATE-35-GP2"})
    out_gp2_old = v49.evaluate_gate35_sort_gp2(wl_gp2_old, trusted_evidence_store=st_gp2_old, canonical_manifest=manifest)
    assert out_gp2_old["decision"] == "FAIL" and out_gp2_old["promotion_authorized"] is False

    wl_it_old, st_it_old = _make_wetlab_itga1_and_store(v49, extra_rec_fields={"gate_source": "GATE-35-ITGA1"})
    out_it_old = v49.evaluate_gate35_sort_itga1_ridge(wl_it_old, trusted_evidence_store=st_it_old, canonical_manifest=manifest)
    assert out_it_old["decision"] == "FAIL" and out_it_old["promotion_authorized"] is False

    wl_en_old, st_en_old = _make_wetlab_ensc_and_store(v49, extra_cur_fields={"gate_source": "GATE-35-ENSC"})
    out_en_old = v49.evaluate_gate35_ensc_p19_singlepass(wl_en_old, trusted_evidence_store=st_en_old, canonical_manifest=manifest)
    assert out_en_old["decision"] == "FAIL" and out_en_old["promotion_authorized"] is False

    wl_gi_old, st_gi_old = _make_wetlab_gins_and_store(v49, extra_rec_fields={"gate_source": "GATE-35-GINS"})
    out_gi_old = v49.evaluate_gate35_gins_oq018_reserve(wl_gi_old, trusted_evidence_store=st_gi_old, canonical_manifest=manifest)
    assert out_gi_old["decision"] == "FAIL" and out_gi_old["promotion_authorized"] is False

    # =========================================================================
    # (e) Round-14 Shared Pins & Proposal Draft Scientific Honesty Disclosures
    # =========================================================================
    assert v49.EXPECTED_CANONICAL_MANIFEST_SHA256 == "0a051b69687bd791feeaf55e97c07d993e27cdd7c453e6e3b67b599d243a4235"
    assert v49.EXPECTED_MASTER_CONTRACT_FILE_SHA256 == "2108aa272bfe657c2767ba0f10961443fa280d5f074a84d5578d42c204fff35a"
    assert v49.EXPECTED_MASTER_CONTRACT_SHA256 == "53f90447f1f32213adff883f26d30aa1268f4848e6d3d1d946c03d9c7c8a8b42"

    if not (ROOT / ".openislet_public_bundle").is_file():
        draft_txt = DRAFT_PATH.read_text(encoding="utf-8")
        for req_r14_tok in (
            "+0.00 pp",
            "+0.29 pp",
            "63.19% -> 63.47%",
            "1.35%",
            "23.84%",
            "22.09%",
            "13.91%",
            "GY-024",
            "Gate 0S > 138.3 IU",
            "SLC18A1 < 1%",
            "1.66 PD",
            "83.32%",
            "cross-context sensitivity only",
            "GATE-34",
            "GATE-37",
            "GY-036",
            "IIP-0058",
            "DEC-139",
            "299,573,228",
            "1e-8",
            "PASS_COMPONENT_SORT_QUALIFICATION",
            "COMPONENT_SORT_QUALIFICATION_ONLY",
        ):
            assert req_r14_tok in draft_txt, f"Draft missing Round-14 honesty disclosure: {req_r14_tok!r}"


def test_30_live_gate0v_bank_only_release_authorizing_false_interoperability() -> None:
    """Post-review fix: Live Gate 0V PASS_COMPOSITE_BANK_QUALIFICATION emits
    authority_scope='BANK_QUALIFICATION_ONLY' with release_authorizing=False.
    Bank-scope EnSC evaluation MUST accept that authentic live schema
    (returning STAGE_LIMITED_BANK_QUALIFIED with promotion_authorized=False),
    while CLINICAL_LOT_RELEASE carrying release_authorizing=False MUST still FAIL CLOSED."""
    v49 = _load_verifier()
    manifest = json.loads(SHARED_MANIFEST_PATH.read_text(encoding="utf-8"))
    for bank_dec in ("PASS_COMPOSITE_BANK_QUALIFICATION", "PASS_WHOLEGRAFT_BANK_QUALIFICATION"):
        wl_bank, store_bank = _make_wetlab_ensc_and_store(
            v49,
            gate0v_decision=bank_dec,
            gate0v_scope="BANK_QUALIFICATION_ONLY",
            gate0v_promotion_authorized=False,
            extra_g0v_fields={"release_authorizing": False},
        )
        res_bank = v49.evaluate_gate35_ensc_p19_singlepass(
            wl_bank, trusted_evidence_store=store_bank, canonical_manifest=manifest
        )
        assert res_bank["decision"] == "STAGE_LIMITED_BANK_QUALIFIED", f"{bank_dec} got {res_bank}"
        assert res_bank["authority_scope"] == "BANK_QUALIFICATION_ONLY"
        assert res_bank["bank_qualified"] is True
        assert res_bank["promotion_authorized"] is False

    # Contrast: CLINICAL_LOT_RELEASE record carrying release_authorizing=False MUST still fail closed
    wl_clin_bad, store_clin_bad = _make_wetlab_ensc_and_store(
        v49,
        gate0v_decision="PASS_COMPOSITE_CLINICAL_RELEASE",
        gate0v_scope="CLINICAL_LOT_RELEASE",
        gate0v_promotion_authorized=True,
        extra_g0v_fields={"release_authorizing": False},
    )
    res_clin_bad = v49.evaluate_gate35_ensc_p19_singlepass(
        wl_clin_bad, trusted_evidence_store=store_clin_bad, canonical_manifest=manifest
    )
    assert res_clin_bad["decision"] == "FAIL"
    assert res_clin_bad["promotion_authorized"] is False
    assert "CONTRADICTORY_RELEASE_AUTHORIZING_FALSE" in str(res_clin_bad.get("reason", ""))


def test_31_r2_late_04_arm_z_open_ep_gate48_bound_and_r2_ref_01_c1_gated_c3() -> None:
    """R2-LATE-04: Arm-Z-Open-EP resolves topology deadlock by binding to GATE-48 (OpenSwitch-2),
    strictly rejecting forbidden GATE-34, proprietary TBP::iCasp9, and cross-product Reference Z transfer.
    R2-REF-01: C1-gated C3 counterfactual shifts central 24-state EV from 63.4731% to 62.6234% (-0.8497 pp)."""
    v49 = _load_verifier()
    manifest = json.loads(SHARED_MANIFEST_PATH.read_text(encoding="utf-8"))

    # Build a clean Arm-Z-Open-EP payload bound to GATE-48 (NO GATE-34, NO TBP::iCasp9)
    wl_ref, _ = _make_wetlab_ensc_and_store(v49)
    wl_open = copy.deepcopy(wl_ref)
    open_pid = "Arm-Z-Open-EP"
    open_lot = wl_ref["lot_id"]
    open_csha = v49.default_lot_construct_manifest_sha256(open_pid, open_lot)
    wl_open["product_id"] = open_pid
    wl_open["lot_id"] = open_lot
    wl_open["construct_manifest_sha256"] = open_csha
    wl_open["arm_manifest_sha256"] = v49.EXPECTED_CANONICAL_MANIFEST_SHA256

    rec_keys = ("gate0v_5lineage_record", "gate5_oq012_record", "genomic_qc_record", "current_assay_evidence_record")
    for rk in rec_keys:
        rec = copy.deepcopy(wl_open[rk])
        rec.pop("archive_sha256", None)
        rec["product_id"] = open_pid
        rec["lot_id"] = open_lot
        rec["construct_manifest_sha256"] = open_csha
        rec["record_id"] = f"OPEN_{rec['record_id']}"
        wl_open[rk] = v49.make_signed_evidence_record(rec)

    dfs_open = copy.deepcopy(wl_open["dual_failsafe_record"])
    dfs_open.pop("archive_sha256", None)
    dfs_open["record_id"] = f"OPEN_G48_{dfs_open['record_id']}"
    dfs_open["gate_source"] = "GATE-48"
    dfs_open["decision"] = "PASS_OPENSWITCH2_DUAL_FAILSAFE"
    dfs_open["product_id"] = open_pid
    dfs_open["lot_id"] = open_lot
    dfs_open["construct_manifest_sha256"] = open_csha
    dfs_open["primary_switch"] = "B2M-/-_CDK1::HSV-TK"
    dfs_open["secondary_switch"] = "CD20_EGFRt_OPEN"
    dfs_open["prerequisite_archive_sha256s"] = {
        "GATE-0V": wl_open["gate0v_5lineage_record"]["archive_sha256"],
        "GATE-5": wl_open["gate5_oq012_record"]["archive_sha256"],
    }
    wl_open["dual_failsafe_record"] = v49.make_signed_evidence_record(dfs_open)

    def _store_for(pl):
        st = {}
        for k in ("dual_failsafe_record", *rec_keys):
            r = pl[k]
            st[r["record_id"]] = copy.deepcopy(r)
            st[r["archive_sha256"]] = copy.deepcopy(r)
        return st

    res_open_ok = v49.evaluate_gate35_ensc_p19_singlepass(
        wl_open, trusted_evidence_store=_store_for(wl_open), canonical_manifest=manifest
    )
    assert res_open_ok["decision"] == "PASS", res_open_ok
    assert res_open_ok["promotion_authorized"] is True
    assert res_open_ok["ensc_track_scope"] == "OPEN_TRACK_ENSC_GATE48_BOUND"
    assert res_open_ok["upstream_failsafe_gate"] == "GATE-48"

    # Reject forbidden GATE-34 dependency on Arm-Z-Open-EP
    wl_open_g34 = copy.deepcopy(wl_open)
    dfs_g34 = copy.deepcopy(wl_open_g34["dual_failsafe_record"])
    dfs_g34.pop("archive_sha256", None)
    dfs_g34["gate_source"] = "GATE-34"
    dfs_g34["decision"] = "PASS_GATE34_CLINICAL_LOT_RELEASE"
    wl_open_g34["dual_failsafe_record"] = v49.make_signed_evidence_record(dfs_g34)
    res_open_g34 = v49.evaluate_gate35_ensc_p19_singlepass(
        wl_open_g34, trusted_evidence_store=_store_for(wl_open_g34), canonical_manifest=manifest
    )
    assert res_open_g34["decision"] == "FAIL" and res_open_g34["promotion_authorized"] is False
    assert "FAIL_OPEN_ENSC_FORBIDDEN_GATE34_DEPENDENCY" in res_open_g34["failures"]

    # Reject cross-product Reference Z evidence transfer onto Arm-Z-Open-EP
    wl_xfer = copy.deepcopy(wl_open)
    wl_xfer["gate0v_5lineage_record"] = copy.deepcopy(wl_ref["gate0v_5lineage_record"])
    res_xfer = v49.evaluate_gate35_ensc_p19_singlepass(
        wl_xfer, trusted_evidence_store=_store_for(wl_xfer), canonical_manifest=manifest
    )
    assert res_xfer["decision"] == "FAIL" and res_xfer["promotion_authorized"] is False

    # R2-REF-01: C1-gated C3 counterfactual matches documented 62.6234% (-0.8497 pp) with invariant all-pass 71.7864%
    cf = v49.compute_c1_gated_c3_counterfactual_24state_ev()
    assert cf["c3_v080_parent_transfer_central_modular_pct"] == 63.4731
    assert cf["c3_strictly_c1_gated_central_modular_pct"] == 62.6234
    assert cf["delta_c1_gated_vs_transfer_pp"] == -0.8496
    assert cf["all_pass_modular_pct_invariant"] == 71.7864

def test_disclosure_projection_preserves_all_other_fields(tmp_path: Path) -> None:
    v = _load_verifier()
    old_raw = RECEIPT_PATH.read_bytes()
    assert hashlib.sha256(old_raw).hexdigest() == "bc01f8dc3bbd845805eefece75275b03ff11851d41ea50d095f934277b4cec79"
    old = json.loads(old_raw)
    assert old["portable_payload_sha256"] == "8022b1fa9fbb2b464292e6663779bf9b9a5e5c0b5c464f34cee5dfe72d660c9d"
    assert old["pinned_companion_artifact_sha256s"]["protocol_doc_sha256"] == (
        "629406040dd2cb3686f294722c66f0034baa8af3fd5284d8550244d7bc36afcd"
    )
    current = v.run_all_verifications(standalone=True)
    expected = copy.deepcopy(old)
    classification = expected["arm_z_ensc_and_gate28a_audit"]["arm_z_ensc_honest_classification"]
    assert classification["nct07126873_qualifies_edited_bank"] is False
    fields = classification["shi2026_clinical_disclosures"]
    assert fields["pmid"] == "41765034"
    fields["fulminant_t1d_confounder"] = "Individual subtype and serology unverified. Do not infer from separate cohorts."
    fields["autologous_is_withdrawal_loss"] = (
        "Secondary reporting on Shi 2026 (three recipients) describes loss of C-peptide after stopping "
        "immunosuppression. Case details await full-text review. No demonstrated intrinsic autoimmune "
        "protection. Zero model credit is a precaution."
    )
    intermediate = copy.deepcopy(expected)
    intermediate["portable_payload_sha256"] = v.compute_portable_payload_sha256(intermediate)
    assert intermediate["portable_payload_sha256"] == "8f7358ce3ec93b746500377f62c7c27bd3b53cda8c8f10359971124e26cb1043"
    expected["pinned_companion_artifact_sha256s"]["protocol_doc_sha256"] = (
        "dc7bdd2b3c41409b25749088e73d26bfb91e1f7ceae2eb2d50ba74f1b71a14b3"
    )
    expected["portable_payload_sha256"] = "2e5c9039b4838e3f50bd112ce5d5c4f918a33f8c5677ce980eba46a8c8fc0227"
    data = (json.dumps(expected, indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode()
    assert hashlib.sha256(data).hexdigest() == "d262383df68ce31b682c136880b246cc4e3febcbfcd64338b4ca489615a8e7d0"
    assert v.build_portable_receipt_payload(expected) == v.build_portable_receipt_payload(current)
    assert current["portable_payload_sha256"] == expected["portable_payload_sha256"]
    assert v._verify_disclosure_versions(current, RECEIPT_PATH) == (old, current)

    # A rehashed mutation, the pre-companion intermediate and an old receipt
    # cannot substitute for the successor. Runtime fields are tested separately.
    modified = copy.deepcopy(current)
    modified["master_wave6_2p20_2p24_portfolio_crosswalk"]["max_abs_display_parity_err_vs_external_master_contract"] = 0.05
    modified["portable_payload_sha256"] = v.compute_portable_payload_sha256(modified)
    for record in (old, intermediate, modified):
        with pytest.raises(RuntimeError, match="Current IIP-0058 portable mismatch"):
            v._verify_disclosure_versions(record, RECEIPT_PATH)
    changed = tmp_path / "archive.json"
    changed.write_bytes(old_raw + b" ")
    with pytest.raises(RuntimeError, match="Historical IIP-0058 raw receipt mismatch"):
        v._verify_disclosure_versions(current, changed)
    changed.write_bytes(old_raw)
    wrong_role = subprocess.run(
        [sys.executable, "-B", str(VERIFIER_PATH), "--standalone", "--out", str(changed), "--check-portable"],
        capture_output=True, text=True, env=_clean_env(),
    )
    assert wrong_role.returncode != 0 and "semantic mismatch" in wrong_role.stderr


def test_gate37_disclosure_only_drift_requires_separate_document_review(tmp_path: Path) -> None:
    v = _load_verifier()
    cw = json.loads(RECEIPT_PATH.read_bytes())["master_wave6_2p20_2p24_portfolio_crosswalk"]
    original = PROTOCOL_DOC_PATH.read_bytes()
    assert hashlib.sha256(original).hexdigest() == "dc7bdd2b3c41409b25749088e73d26bfb91e1f7ceae2eb2d50ba74f1b71a14b3"
    assert b"Individual subtype, serology and case details await primary full-text review." in original
    assert b"Intrinsic autoimmune protection has not been demonstrated" in original
    altered = tmp_path / "companion.md"
    altered.write_bytes(original.replace(b"Secondary reporting", b"Primary reporting", 1))
    assert altered.read_bytes() != original
    with pytest.raises(RuntimeError, match="COMPANION_BYTE_PIN_MISMATCH: protocol doc"):
        v.run_integrated_artifact_cross_check(cw, protocol_doc_path=altered)
    unpinned = v.run_integrated_artifact_cross_check(cw, protocol_doc_path=altered, enforce_companion_byte_pins=False)
    assert unpinned["companion_verification_scope"] == "PARTIAL_STRUCTURED_ONLY_PROSE_UNVERIFIED"
    assert unpinned["unpinned_prose_verified"] is False
    assert unpinned["companion_byte_pins_verified"] is False
